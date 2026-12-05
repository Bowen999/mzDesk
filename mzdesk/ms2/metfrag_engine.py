"""MetFrag engine for the MS2 fragment-explanation page.

Runs the bundled MetFrag CLI (mzdesk/lib/MetFragCommandLine-2.5.2.jar) on ONE user-supplied
candidate structure and maps MetFrag's explained peaks back onto the user's peak list
(ion formula, theoretical m/z, mass error, neutral loss, fragment structure).

The shared peak-list parser ``parse_spectrum`` lives in mzdesk/shared/spectrum.py and is
re-exported here. Also builds the stick-spectrum Plotly figure (on mzdesk/shared/ms2_plot.py); the web
page adds the hover card with the fragment structure (web/src/components/Figure.tsx).
"""
import base64
import math
import re
import subprocess
import tempfile
import time
from functools import lru_cache
from pathlib import Path

import plotly.graph_objects as go
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.MolStandardize import rdMolStandardize

from mzdesk.local import paths
from mzdesk.shared import depict, ms2_plot
from mzdesk.shared.spectrum import parse_spectrum  # noqa: F401  re-exported for callers of the engine

RDLogger.DisableLog('rdApp.*')

JAR = Path(__file__).parent.parent / "lib" / "MetFragCommandLine-2.5.2.jar"
# Keep the server's own timeout below the online nginx proxy_read_timeout (300 s); otherwise
# nginx returns HTML 504 before the runner can return its JSON 502 and tool log.
METFRAG_TIMEOUT_S = 280


# --------------------------------------------------------------------------
# Masses, formulas, adducts
# --------------------------------------------------------------------------
# Monoisotopic (most abundant isotope) masses.
ATOMIC = {'C': 12.0, 'H': 1.00782503, 'O': 15.99491462, 'P': 30.97376199, 'N': 14.0030740,
          'S': 31.9720707, 'F': 18.99840322, 'Cl': 34.96885268, 'Br': 78.9183376,
          'I': 126.904473, 'Na': 22.98976928, 'K': 38.96370649, 'Si': 27.9769265,
          'B': 11.0093054, 'Se': 79.9165218, 'D': 2.01410178}
ELECTRON = 0.000548579909

# PrecursorIonMode codes are MetFrag's adduct nominal masses (Constants.ADDUCT_NOMINAL_MASSES);
# "shift" = m/z(ion) - M (electron mass included); "delta" = ion composition minus M;
# "native" = True for adducts directly supported by MetFrag 2.5.2, False for proxy-mode adducts.
ADDUCTS = {
    "[M-H]-":       {"mode": -1, "positive": False, "native": True,  "shift": -1.0072764,  "delta": {"H": -1}},
    "[M+Cl]-":      {"mode": 35, "positive": False, "native": True,  "shift": 34.9694011,  "delta": {"Cl": 1}},
    "[M+HCOO]-":    {"mode": 45, "positive": False, "native": True,  "shift": 44.9982010,  "delta": {"C": 1, "H": 1, "O": 2}},
    "[M+CH3COO]-":  {"mode": 59, "positive": False, "native": True,  "shift": 59.0138510,  "delta": {"C": 2, "H": 3, "O": 2}},
    "[M+Na-2H]-":   {"mode": 21, "positive": False, "native": True,  "shift": 20.9746678,  "delta": {"Na": 1, "H": -2}},
    "[M-CH3]-":     {"mode": -1, "positive": False, "native": False, "shift": -15.0229265, "delta": {"C": -1, "H": -3}},
    "[M+H]+":       {"mode":  1, "positive": True,  "native": True,  "shift":  1.0072764,  "delta": {"H": 1}},
    "[M+Na]+":      {"mode": 23, "positive": True,  "native": True,  "shift": 22.9892214,  "delta": {"Na": 1}},
    "[M+NH4]+":     {"mode": 18, "positive": True,  "native": True,  "shift": 18.0338254,  "delta": {"N": 1, "H": 4}},
    "[M+K]+":       {"mode": 39, "positive": True,  "native": True,  "shift": 38.9631578,  "delta": {"K": 1}},
    # [M]+ : the drawn structure IS the observed ion (permanently charged cation, or a
    # radical cation from a neutral molecule). run_metfrag drops the electron shift when the
    # input already carries the charge, because RDKit's ExactMolWt accounts for it.
    "[M]+":         {"mode":  0, "positive": True,  "native": True,  "shift": -ELECTRON,   "delta": {}},
    "[M+H-H2O]+":   {"mode":  1, "positive": True,  "native": False, "shift": -17.0032882, "delta": {"H": -1, "O": -1}},
    "[M+H-2H2O]+":  {"mode":  1, "positive": True,  "native": False, "shift": -35.0138529, "delta": {"H": -3, "O": -2}},
    "[M+C3H10N]+":  {"mode":  1, "positive": True,  "native": False, "shift":  60.0807757, "delta": {"C": 3, "H": 10, "N": 1}},
    "[M+2Na-H]+":   {"mode": 23, "positive": True,  "native": False, "shift":  44.9711650, "delta": {"Na": 2, "H": -1}},
}

# Adduct groups MetFrag may append to a fragment ion (Constants.ADDUCT_NAMES) use plain
# formulas except acetonitrile.
_GROUP_ALIASES = {"ACN": {"C": 2, "H": 3, "N": 1}}


def _element_mass(el):
    mass = ATOMIC.get(el)
    if mass is None:
        try:
            mass = Chem.GetPeriodicTable().GetMostCommonIsotopeMass(el)
        except Exception:
            mass = 0.0
    return mass


def _formula_counts(formula):
    """'C18H33O2' -> {'C': 18, 'H': 33, 'O': 2} (no brackets / charges)."""
    counts = {}
    for el, n in re.findall(r'([A-Z][a-z]?)(\d*)', formula or ""):
        counts[el] = counts.get(el, 0) + (int(n) if n else 1)
    return counts


def _add_counts(counts, delta, factor=1):
    out = dict(counts)
    for el, n in delta.items():
        out[el] = out.get(el, 0) + factor * n
    return out


def decode_metfrag_ion(s):
    """Decode a MetFrag fragment-ion string -> (ion element counts, H shift inside the brackets).

    MetFrag writes '[' + fragment formula + H shift + ']' + adduct + charge sign, e.g.
    '[C3H7O4P+H]-', '[C18H33O2-H]-H-', '[C2H4O4P+H]+Na+', '[C39H73O8P]+Na+', '[C10H20O2]+2ACN+H+'.
    The H shift ('+H', '+2H', '-H', '-2H') and every adduct group (-H, +H, +NH4, +Na, +K, +Cl,
    +HCOO, +CH3COO, -2H, -2H+Na, -2H+K, +CH3OH+H, +ACN+H, +ACN+Na, +2ACN+H) are folded into
    the returned composition, which is therefore the composition of the detected ion.
    """
    m = re.match(r'\s*\[([^\]]+)\](.*)$', s or "")
    if not m:
        return {}, 0
    inner, tail = m.group(1).strip(), m.group(2).strip()
    im = re.match(r'^(.*?)([+-])(\d*)H$', inner)
    hshift = 0
    if im and im.group(1):
        inner = im.group(1)
        hshift = (1 if im.group(2) == '+' else -1) * (int(im.group(3)) if im.group(3) else 1)
    counts = _add_counts(_formula_counts(inner), {'H': hshift})
    if tail and tail[-1] in '+-':
        tail = tail[:-1]                                   # trailing charge sign
    for sign, mult, name in re.findall(r'([+-])(\d*)([A-Za-z][A-Za-z0-9]*)', tail):
        group = _GROUP_ALIASES.get(name) or _formula_counts(name)
        counts = _add_counts(counts, group, (1 if sign == '+' else -1) * (int(mult) if mult else 1))
    return counts, hshift


def ion_mz(counts, positive):
    """m/z of a singly-charged ion. Cation: -1 electron; anion: +1 electron."""
    mass = sum(_element_mass(el) * n for el, n in counts.items())
    return mass + (-ELECTRON if positive else ELECTRON)


def formula_str(counts):
    """Hill-order formula string (C, H, then alphabetical) — same convention as RDKit's CalcMolFormula."""
    els = [el for el, n in counts.items() if n]
    if 'C' in els:
        order = ['C'] + (['H'] if 'H' in els else []) + sorted(e for e in els if e not in ('C', 'H'))
    else:
        order = sorted(els)
    return ''.join(el + (str(counts[el]) if counts[el] != 1 else '') for el in order)


# --------------------------------------------------------------------------
# Structure rendering
# --------------------------------------------------------------------------
def _parse_frag_mol(smi):
    """Best-effort RDKit parse of a (possibly artifact-laden) MetFrag fragment SMILES."""
    if not smi:
        return None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        m = Chem.MolFromSmiles(smi, sanitize=False)
        if m is None:
            return None
        try:
            m.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(m, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^
                             Chem.SanitizeFlags.SANITIZE_PROPERTIES ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE)
        except Exception:
            pass
    return m


def render_frag_png(smi, size=(240, 170)):
    """Best-effort 2D depiction of a (possibly artifact-laden) MetFrag fragment SMILES -> base64 PNG str."""
    m = _parse_frag_mol(smi)
    if m is None:
        return ""
    try:
        d = depict.style(rdMolDraw2D.MolDraw2DCairo(*size))
        rdMolDraw2D.PrepareAndDrawMolecule(d, m)
        d.FinishDrawing()
        return base64.b64encode(d.GetDrawingText()).decode()
    except Exception:
        return ""


def render_frag_svg(smi, size=(520, 300)):
    """Best-effort 2D SVG depiction of a fragment SMILES (transparent, styled for light & dark themes via <ThemedSvg>)."""
    m = _parse_frag_mol(smi)
    if m is None:
        return ""
    try:
        d = depict.svg_drawer(*size)
        rdMolDraw2D.PrepareAndDrawMolecule(d, m)
        d.FinishDrawing()
        return d.GetDrawingText()
    except Exception:
        return ""


# --------------------------------------------------------------------------
# Input structure / precursor
# --------------------------------------------------------------------------
def _prepare_molecule(smiles, allow_charge=False):
    """Parse the candidate structure -> (mol, dropped_smiles, None) or (None, dropped, error).

    A salt / mixture keeps its largest fragment (heavy atoms, then exact mass) and the dropped
    parts are returned so the caller can say what was ignored. Unless ``allow_charge`` (the
    [M]+ adduct, where the drawn structure is itself the ion) the structure is neutralised and
    a remaining net charge is an error — MetFrag adds the adduct itself.
    """
    smiles = (smiles or "").strip()
    if not smiles:
        return None, [], "Enter the SMILES of the candidate structure."
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, [], "Invalid SMILES string. Please check the structure."
    dropped = []
    frags = Chem.GetMolFrags(mol, asMols=True)
    if len(frags) > 1:
        ranked = sorted(frags, key=lambda f: (f.GetNumHeavyAtoms(), Descriptors.ExactMolWt(f)),
                        reverse=True)
        mol = ranked[0]
        dropped = [Chem.MolToSmiles(f) for f in ranked[1:]]
    if not allow_charge:
        try:
            mol = rdMolStandardize.Uncharger().uncharge(mol)
        except Exception:
            pass
        charge = Chem.GetFormalCharge(mol)
        if charge != 0:
            return None, dropped, (
                f"The input structure carries a net charge that could not be neutralized "
                f"(net {charge:+d}). Provide the NEUTRAL molecule's SMILES — MetFrag adds the "
                "adduct itself — or pick the [M]+ adduct if the molecule is permanently charged.")
    return mol, dropped, None


def _adduct_shift(add, mol):
    """m/z(ion) - ExactMolWt(structure). Zero for [M]+ of an already-charged structure:
    RDKit's exact mass has the missing electron accounted for already."""
    if add["mode"] == 0 and Chem.GetFormalCharge(mol) > 0:
        return 0.0
    return add["shift"]


def _ion_counts(formula, adduct):
    """Ion element counts for ``formula`` + ``adduct``, or None when any count is negative (or all zero)."""
    counts = _add_counts(_formula_counts(formula), ADDUCTS[adduct]["delta"])
    if any(n < 0 for n in counts.values()) or not any(n > 0 for n in counts.values()):
        return None
    return counts


def precursor_info(smiles, adduct):
    """Neutral formula / theoretical precursor m/z of a structure for an adduct (no MetFrag run).

    Returns {"error": str|None, "formula", "mono_mass", "theo_mz", "ion_formula"}.
    """
    return dict(_precursor_info(smiles, adduct))


@lru_cache(maxsize=32)
def _precursor_info(smiles, adduct):
    if adduct not in ADDUCTS:
        return {"error": f"Unsupported adduct {adduct!r}.", "dropped": []}
    mol, dropped, err = _prepare_molecule(smiles, allow_charge=(adduct == "[M]+"))
    if mol is None:
        return {"error": err, "dropped": dropped}
    formula = rdMolDescriptors.CalcMolFormula(mol)
    ion_counts = _ion_counts(formula, adduct)
    if ion_counts is None:
        return {"error": f"Structure ({formula}) cannot form {adduct}.", "dropped": dropped}
    mono = Descriptors.ExactMolWt(mol)
    add = ADDUCTS[adduct]
    return {"error": None, "formula": formula, "mono_mass": mono, "dropped": dropped,
            "theo_mz": mono + _adduct_shift(add, mol),
            "ion_formula": formula_str(ion_counts)}


# --------------------------------------------------------------------------
# MetFrag run
# --------------------------------------------------------------------------
class MetFragError(RuntimeError):
    """MetFrag could not be run or failed; ``log`` holds the tail of its console output."""

    def __init__(self, message, log=""):
        super().__init__(message)
        self.log = log


def _psv_mapping(field):
    out = {}
    for entry in (field or "").split(";"):
        k, sep, v = entry.partition(":")
        if not sep:
            continue
        try:
            out[float(k)] = v.strip()
        except ValueError:
            continue
    return out


# 'mz:value' entry, and a complete MetFrag ion string such as '[C18H33O2-H]-H-' / '[C2H4O4P+H]+Na+'.
_PSV_ENTRY = re.compile(r'^\d+(?:\.\d+)?(?:[eE][-+]?\d+)?:\S')
_PSV_ION = re.compile(r'^\[[^\[\]]+\](?:[+-]\d*[A-Za-z][A-Za-z0-9]*)*[+-]$')


def parse_metfrag_psv(psv_path):
    """Parse MetFrag's FragmentSmilesPSV output (first candidate row).

    Returns (formulas, smiles): dicts keyed by explained peak m/z (float) -> MetFrag ion-formula
    string (FormulasOfExplPeaks) / fragment SMILES (SmilesOfExplPeaks). Both are empty when
    MetFrag explained nothing or returned no candidate.

    Columns are recognised by content, not by header name: MetFrag 2.5.2 writes one more data
    field than there are header names (everything after 'Identifier' is shifted by one).
    The formula column is the field whose every entry is 'mz:<ion string>'; the SMILES column
    is the first other field made of 'mz:value' entries.
    """
    lines = [ln for ln in Path(psv_path).read_text(encoding='utf-8').splitlines() if ln.strip()]
    if len(lines) < 2:
        return {}, {}
    formulas, smiles = {}, {}
    for field in lines[1].split('|'):
        entries = [e.strip() for e in field.split(';') if e.strip()]
        if not entries or not all(_PSV_ENTRY.match(e) for e in entries):
            continue
        mapping = _psv_mapping(field)
        if all(_PSV_ION.match(v) for v in mapping.values()):
            formulas = formulas or mapping
        else:
            smiles = smiles or mapping
    return formulas, smiles


def _nearest_key(keys, mz, tol=1e-4):
    """Explained-peak key (MetFrag echoes the m/z we wrote, 5 dp) closest to mz within tol."""
    best, best_d = None, tol
    for k in keys:
        d = abs(k - mz)
        if d <= best_d:
            best, best_d = k, d
    return best


DEFAULT_SPECTRUM = """139.00977 3
152.99622 24
168.04965 3
279.22757 48
280.2258 27
281.24707 1101
282.24652 24
283.26199 14
491.25638 10
509.2948 17
599.81622 3
713.46429 10
773.53589 416"""


_DUAL_PASS_ADDUCTS = frozenset({"[M+NH4]+", "[M+Na]+", "[M+K]+", "[M+2Na-H]+"})
_INTACT_MH_ADDUCTS = frozenset({"[M+NH4]+", "[M+C3H10N]+"})
_ADDUCT_TAG_RE = {
    "[M+NH4]+":   re.compile(r'\+\d*NH4(?=[+-]|$)'),
    "[M+Na]+":    re.compile(r'\+\d*Na(?=[+-]|$)'),
    "[M+K]+":     re.compile(r'\+\d*K(?=[+-]|$)'),
    "[M+2Na-H]+": re.compile(r'\+\d*Na(?=[+-]|$)'),
}
_CHOLINE_QUAT = Chem.MolFromSmarts("[N+;X4]([CH3])([CH3])[CH3]")
_ANIONIC_PO = Chem.MolFromSmarts("[O-;X1;H0]P")
_ANIONIC_O = Chem.MolFromSmarts("[O-;X1;H0][P,C,S]")


def _demethylate_choline_zwitterion(mol):
    """In-silico N-demethylation + O-protonation (M -> M - CH2) for choline zwitterions (PC/LPC/SM/CAR).

    Returns a neutral RDKit Mol whose [M'-H]- ion is exact [M-CH3]-, or None when the structure
    is not a neutral trimethylammonium zwitterion.
    """
    work = Chem.RemoveHs(mol)
    q_matches = work.GetSubstructMatches(_CHOLINE_QUAT)
    if not q_matches:
        return None
    o_matches = work.GetSubstructMatches(_ANIONIC_PO) or work.GetSubstructMatches(_ANIONIC_O)
    o_idx = next((o for o, nbr in o_matches if work.GetAtomWithIdx(nbr).GetFormalCharge() == 0), None)
    if o_idx is None:
        return None
    n_idx, c1, _, _ = q_matches[0]
    try:
        rw = Chem.RWMol(work)
        for idx in (n_idx, o_idx):
            atom = rw.GetAtomWithIdx(idx)
            atom.SetFormalCharge(0)
            atom.SetNoImplicit(False)
            atom.SetNumExplicitHs(0)
        rw.RemoveAtom(c1)
        out = rw.GetMol()
        Chem.SanitizeMol(out)
        if Chem.GetFormalCharge(out) != 0 or len(Chem.GetMolFrags(out)) != 1:
            return None
        if _formula_counts(rdMolDescriptors.CalcMolFormula(out)) != _add_counts(
            _formula_counts(rdMolDescriptors.CalcMolFormula(mol)), {"C": -1, "H": -2}
        ):
            return None
        return out
    except Exception:
        return None


def _proxy_warning(adduct, *, demethylated=False):
    """User-facing warning for non-native proxy adducts, or None for native MetFrag adducts."""
    if adduct == "[M+H-H2O]+":
        return (
            "MetFrag does not natively support [M+H-H2O]+; peaks below the dehydrated precursor "
            "were annotated in [M+H]+ proxy mode (fragment structures do not enforce the prior "
            "in-source H2O loss).")
    if adduct == "[M+H-2H2O]+":
        return (
            "MetFrag does not natively support [M+H-2H2O]+; peaks below the dehydrated precursor "
            "were annotated in [M+H]+ proxy mode (fragment structures do not enforce the prior "
            "in-source 2H2O loss).")
    if adduct == "[M+C3H10N]+":
        return (
            "MetFrag does not natively support [M+C3H10N]+; peaks below [M+H]+ were annotated in "
            "[M+H]+ proxy mode after neutral C3H9N loss (adduct-retaining ions and [C3H10N]+ at "
            "m/z 60.0808 are not generated by MetFrag).")
    if adduct == "[M+2Na-H]+":
        return (
            "MetFrag does not natively support [M+2Na-H]+; peaks below the precursor were "
            "annotated in [M+Na]+ / [M+H]+ proxy mode (disodiated +2Na-H fragment ions are "
            "outside MetFrag's native adduct set).")
    if adduct == "[M-CH3]-":
        if demethylated:
            return (
                "MetFrag does not natively support [M-CH3]-; the quaternary trimethylammonium "
                "group was demethylated in silico and peaks below the precursor were annotated "
                "in [M-H]- mode.")
        return (
            "MetFrag does not natively support [M-CH3]-; peaks below the precursor were annotated "
            "in [M-H]- proxy mode (fragment structures do not enforce the prior methyl loss).")
    return None


def _retains_precursor_adduct(metfrag_ion, adduct):
    """True when MetFrag's ion string retains the precursor's +NH4, +Na or +K adduct outside brackets."""
    pat = _ADDUCT_TAG_RE.get(adduct)
    if pat is None:
        return False
    m = re.match(r'\s*\[[^\]]+\](.*)$', metfrag_ion or "")
    return bool(m and pat.search(m.group(1)))


def _is_loose_adduct_hit(hit, tol_ppm):
    """True when a primary adduct-retaining hit exceeds the relative ppm bar (low-m/z tol_abs bleed)."""
    ppm = hit.get("ppm") if hit else None
    return ppm is not None and abs(ppm) > max(tol_ppm, 8.0)


def _decode_metfrag_hit(mz, ion, frag_smiles, positive):
    """Decode one MetFrag peak match into formula, theoretical m/z, ppm error, and H-shift."""
    counts, hshift = decode_metfrag_ion(ion)
    calc = ion_mz(counts, positive) if counts else None
    ppm = ((mz - calc) / calc * 1e6) if calc else None
    return {
        "metfrag_ion": ion,
        "ion_formula": formula_str(counts) if counts else ion,
        "calc_mz": calc,
        "ppm": ppm,
        "hshift": hshift,
        "smiles": frag_smiles,
    }


def _prefer_mh_hit(adduct, mz, primary_hit, mh_hit, tol_abs, tol_ppm):
    """Decide whether a companion [M+H]+ (mode=1) hit should fill or override a primary [M+NH4]+/[M+Na]+/[M+K]+/[M+2Na-H]+ hit."""
    if mh_hit is None:
        return False
    if primary_hit is None:
        if adduct == "[M+NH4]+":
            return True
        if adduct in ("[M+Na]+", "[M+K]+", "[M+2Na-H]+"):
            calc, ppm = mh_hit["calc_mz"], mh_hit["ppm"]
            if calc is None or ppm is None:
                return False
            eff_ppm = min(tol_ppm, 5.0) if tol_ppm > 0 else 5.0
            max_da = min(tol_abs + calc * min(tol_ppm, 5.0) / 1e6, 0.005)
            return abs(ppm) <= eff_ppm and abs(mz - calc) <= max_da
        return False
    if _retains_precursor_adduct(primary_hit["metfrag_ion"], adduct):
        if not _is_loose_adduct_hit(primary_hit, tol_ppm):
            return False
        calc, h_ppm = mh_hit["calc_mz"], mh_hit["ppm"]
        if calc is None or h_ppm is None:
            return False
        eff_ppm = min(tol_ppm, 2.0) if tol_ppm > 0 else 2.0
        max_da = min(tol_abs + calc * eff_ppm / 1e6, 0.002)
        return abs(h_ppm) <= eff_ppm and abs(mz - calc) <= max_da
    p_ppm, h_ppm = primary_hit["ppm"], mh_hit["ppm"]
    if h_ppm is None:
        return False
    if p_ppm is None:
        return True
    if adduct == "[M+NH4]+":
        if abs(h_ppm) + 0.5 < abs(p_ppm) or (abs(h_ppm) <= 0.5 and abs(p_ppm) > 1.0):
            return True
        return mh_hit["ion_formula"] == primary_hit["ion_formula"] and abs(mh_hit["hshift"]) < abs(primary_hit["hshift"])
    if adduct in ("[M+Na]+", "[M+K]+", "[M+2Na-H]+"):
        if abs(h_ppm) + 0.25 < abs(p_ppm) or (abs(h_ppm) <= 1.0 and abs(h_ppm) < abs(p_ppm)):
            return True
        return mh_hit["ion_formula"] == primary_hit["ion_formula"] and abs(mh_hit["hshift"]) < abs(primary_hit["hshift"])
    return False


def _exec_metfrag_pass(java, tmp, candidate_path, peaks_subset, metfrag_formula, mode, positive,
                       tree_depth, tol_abs, tol_ppm, timeout_s, sample_name="sample"):
    """Run one MetFrag CLI invocation inside ``tmp`` and return (n_rows, formulas, smiles_dict)."""
    peaks_path = tmp / f"peaks_{sample_name}.txt"
    with open(peaks_path, "w") as f:
        for mz, inten in peaks_subset:
            f.write(f"{mz:.5f} {inten:.10g}\n")
    param_path = tmp / f"param_{sample_name}.txt"
    params = [
        f"PeakListPath = {peaks_path}",
        "MetFragDatabaseType = LocalCSV",
        f"LocalDatabasePath = {candidate_path}",
        f"NeutralPrecursorMolecularFormula = {metfrag_formula}",
        f"PrecursorIonMode = {mode}",
        f"IsPositiveIonMode = {positive}",
        "MetFragCandidateWriter = FragmentSmilesPSV",
        f"SampleName = {sample_name}",
        f"ResultsPath = {tmp / 'results'}",
        f"MaximumTreeDepth = {tree_depth}",
        f"FragmentPeakMatchAbsoluteMassDeviation = {tol_abs}",
        f"FragmentPeakMatchRelativeMassDeviation = {tol_ppm}",
        "DatabaseSearchRelativeMassDeviation = 10",
        "MetFragPreProcessingCandidateFilter = UnconnectedCompoundFilter",
    ]
    with open(param_path, "w") as f:
        f.write("\n".join(params))
    try:
        proc = subprocess.run(
            [java, "-jar", str(JAR), str(param_path)],
            capture_output=True, text=True, timeout=timeout_s)
    except FileNotFoundError:
        raise MetFragError("Java was not found on PATH — MetFrag needs a Java 8+ runtime.") from None
    except subprocess.TimeoutExpired:
        raise MetFragError(
            f"MetFrag timed out after {timeout_s:g} s — try a lower tree depth.") from None
    log = ((proc.stdout or "") + (proc.stderr or "")).strip()
    if proc.returncode != 0:
        raise MetFragError(f"MetFrag failed (exit code {proc.returncode}).", log[-4000:])
    psv_path = tmp / "results" / f"{sample_name}.psv"
    if not psv_path.exists():
        raise MetFragError("MetFrag finished without writing a result file.", log[-4000:])
    n_rows = sum(1 for ln in psv_path.read_text(encoding="utf-8").splitlines() if ln.strip())
    formulas, smiles_dict = parse_metfrag_psv(psv_path)
    return n_rows, formulas, smiles_dict


def run_metfrag(smiles, peaks, adduct, precursor_mz, tree_depth, tol_abs, tol_ppm, *, timeout_s=METFRAG_TIMEOUT_S, progress=None):
    """Run MetFrag on one candidate and return per-peak annotations.

    ``progress(fraction, text)``, if given, is called before MetFrag starts (0.06), before an optional
    protonated companion pass for [M+NH4]+/[M+Na]+/[M+K]+/[M+2Na-H]+ (0.35), when fragmentation
    finishes (0.60) and while the fragment structures are drawn (0.60-0.80); the fragment view
    (fragment_view.py) takes the rest.

    ``precursor_mz`` is the measured precursor (None = use the theoretical m/z of the
    structure + adduct); it is used for neutral losses and a mismatch warning. MetFrag
    itself only receives the neutral formula and the ion mode. A peak is matched with
    MetFrag's own rule |Δm| <= tol_abs + tol_ppm·m/z·1e-6.

    For [M+NH4]+, [M+Na]+, [M+K]+ and [M+2Na-H]+, MetFrag 2.5.2 tests only the primary adduct and
    adduct-free [Frag]+ (0-e, not +H-e), which misses depth-0 [M+H]+ (for [M+NH4]+) and depth-1
    [Frag+H]+H+ protonated ions (or misassigns them to loose/adduct-free formulas). A sequential
    companion [M+H]+ (mode=1) pass is therefore run ONLY on the subset of non-precursor peaks below
    [M+H]+ left unannotated, matched adduct-free, or matched only via low-m/z tol_abs bleed in pass 1
    (zero extra peak JVM memory, skipped when no such peaks exist).

    Non-native proxy adducts ([M+H-H2O]+, [M+H-2H2O]+, [M+C3H10N]+, [M+2Na-H]+, [M-CH3]-) restrict
    the peaks passed to MetFrag to below the active precursor (or below [M+H]+ for [M+C3H10N]+) and
    attach a proxy-mode warning. For [M-CH3]- on neutral choline zwitterions (PC/LPC/SM/CAR), one
    N-methyl is removed and the anionic oxygen neutralized in silico so MetFrag's [M'-H]- ion matches
    the exact [M-CH3]- precursor.
    """
    if adduct not in ADDUCTS:
        raise ValueError(f"Unsupported adduct {adduct!r}.")
    peaks = [(float(mz), float(i)) for mz, i in peaks
             if math.isfinite(mz) and math.isfinite(i) and mz > 0 and i > 0]
    if not peaks:
        raise ValueError("No valid peaks found in the spectrum. Check the peak list format.")
    mol, dropped, err = _prepare_molecule(smiles, allow_charge=(adduct == "[M]+"))
    if mol is None:
        raise ValueError(err)
    neutral_smiles = Chem.MolToSmiles(mol)
    mol_formula = rdMolDescriptors.CalcMolFormula(mol)
    ion_counts = _ion_counts(mol_formula, adduct)
    if ion_counts is None:
        raise ValueError(f"Structure ({mol_formula}) cannot form {adduct}.")
    mono_mass = Descriptors.ExactMolWt(mol)
    add = ADDUCTS[adduct]
    positive = add["positive"]
    theo_mz = mono_mass + _adduct_shift(add, mol)
    ion_formula = formula_str(ion_counts)

    frag_mol = mol
    demethylated = False
    if adduct == "[M-CH3]-":
        dm = _demethylate_choline_zwitterion(mol)
        if dm is not None:
            frag_mol = dm
            demethylated = True
    frag_smiles_cand = Chem.MolToSmiles(frag_mol)
    frag_inchi = Chem.MolToInchi(frag_mol)
    frag_inchikey = Chem.InchiToInchiKey(frag_inchi) if frag_inchi else ""
    frag_formula = rdMolDescriptors.CalcMolFormula(frag_mol)
    metfrag_formula = re.sub(r"[+-]\d*$", "", frag_formula)    # MetFrag rejects a formula with a charge sign ("C5H14NO+" of a permanent cation)
    frag_mono_mass = Descriptors.ExactMolWt(frag_mol)

    precursor_given = precursor_mz is not None and precursor_mz != ""
    precursor_mz = float(precursor_mz) if precursor_given else theo_mz
    warnings = []
    if dropped:
        warnings.append(
            f"The SMILES contained {len(dropped) + 1} disconnected parts; only the largest was "
            f"annotated. Ignored: {', '.join(dropped)}.")
    if precursor_given and abs(precursor_mz - theo_mz) > 0.5:
        warnings.append(
            f"Precursor m/z {precursor_mz:.4f} does not match the structure's {adduct} m/z "
            f"{theo_mz:.4f} (Δ {precursor_mz - theo_mz:+.3f} Da). "
            "Check the SMILES, adduct or precursor value.")
    proxy_warn = _proxy_warning(adduct, demethylated=demethylated)
    if proxy_warn:
        warnings.append(proxy_warn)

    tick = progress or (lambda fraction, text: None)
    if not JAR.exists():
        raise MetFragError(f"MetFrag JAR not found at {JAR}.")
    java = paths.find_java()          # `java` on PATH, else the runtime of the jdk4py package
    if java is None:
        raise MetFragError("Java was not found on PATH (and the jdk4py package is not installed) — MetFrag needs a Java 8+ runtime.")

    tol_prec = tol_abs + theo_mz * tol_ppm / 1e6        # MetFrag's peak window (absolute + relative)
    dual_pass = adduct in _DUAL_PASS_ADDUCTS
    need_mh = dual_pass or adduct in _INTACT_MH_ADDUCTS
    mh_add = ADDUCTS["[M+H]+"] if need_mh else None
    theo_mh = (mono_mass + _adduct_shift(mh_add, mol)) if need_mh else None
    tol_mh = (tol_abs + theo_mh * tol_ppm / 1e6) if need_mh else 0.0
    mh_ion_formula = formula_str(_add_counts(_formula_counts(mol_formula), mh_add["delta"])) if need_mh else ""
    neutral_formula = re.sub(r"[+-]\d*$", "", mol_formula)
    mh_metfrag_ion = f"[{neutral_formula}]+H+" if need_mh else ""

    if not add["native"]:
        cutoff = (theo_mh - tol_mh) if adduct == "[M+C3H10N]+" else (theo_mz - tol_prec)
        pass1_peaks = [(mz, inten) for mz, inten in peaks if mz < cutoff]
    else:
        pass1_peaks = peaks

    t0 = time.monotonic()
    mh_formulas, mh_smiles_dict = {}, {}
    if not pass1_peaks:
        n_rows, formulas, smiles_dict = 2, {}, {}
        keys = []
    else:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            (tmp / "results").mkdir(exist_ok=True)
            candidate_path = tmp / "candidate.csv"
            with open(candidate_path, "w") as f:
                f.write('"Identifier","InChI","MonoisotopicMass","MolecularFormula","SMILES","InChIKey","CompoundName"\n')
                f.write(f'"candidate","{frag_inchi}","{frag_mono_mass:.6f}","{metfrag_formula}","{frag_smiles_cand}","{frag_inchikey}","candidate"\n')
            tick(0.06, "MetFrag is fragmenting the structure")
            n_rows, formulas, smiles_dict = _exec_metfrag_pass(
                java, tmp, candidate_path, pass1_peaks, metfrag_formula, add["mode"], positive,
                tree_depth, tol_abs, tol_ppm, timeout_s, sample_name="sample")
            keys = sorted(formulas)
            if dual_pass and n_rows >= 2:
                rescue_peaks = []
                for mz, inten in pass1_peaks:
                    if abs(mz - theo_mz) <= tol_prec:
                        continue
                    if mz >= theo_mh - tol_mh:
                        # Intact [M+H]+ (for [M+NH4]+) is handled directly; peaks >= [M+H]+ cannot be protonated fragments.
                        continue
                    key = _nearest_key(keys, mz)
                    if key is None or not _retains_precursor_adduct(formulas[key], adduct):
                        rescue_peaks.append((mz, inten))
                    elif _is_loose_adduct_hit(_decode_metfrag_hit(mz, formulas[key], "", positive), tol_ppm):
                        rescue_peaks.append((mz, inten))
                if rescue_peaks:
                    remaining_s = timeout_s - (time.monotonic() - t0)
                    if remaining_s > 1.0:
                        tick(0.35, "Checking protonated fragments")
                        try:
                            _, mh_formulas, mh_smiles_dict = _exec_metfrag_pass(
                                java, tmp, candidate_path, rescue_peaks, metfrag_formula,
                                mh_add["mode"], True, tree_depth, tol_abs, tol_ppm,
                                remaining_s, sample_name="sample_mh")
                        except MetFragError:
                            mh_formulas, mh_smiles_dict = {}, {}
    if n_rows < 2:
        warnings.append("MetFrag returned no result for this structure, so no fragment could be "
                        "annotated.")

    tick(0.60, "Matching peaks to fragments")
    max_inten = max(i for _, i in peaks)
    mh_keys = sorted(mh_formulas)
    precursor_png = None
    precursor_svg = None
    annotation = []
    for done, (mz, inten) in enumerate(peaks, 1):
        if done % 25 == 0:
            tick(0.60 + 0.20 * done / len(peaks), "Drawing fragment structures")
        row = {"mz": mz, "intensity": inten, "rel": inten / max_inten * 100.0,
               "annotated": False, "kind": "", "ion_formula": "", "metfrag_ion": "",
               "calc_mz": None, "ppm": None, "nl": None, "smiles": "", "b64": "", "svg": ""}
        if abs(mz - theo_mz) <= tol_prec:
            if precursor_png is None:
                precursor_png = render_frag_png(neutral_smiles)
                precursor_svg = render_frag_svg(neutral_smiles)
            row.update(annotated=True, kind="precursor", ion_formula=ion_formula,
                       calc_mz=theo_mz, ppm=(mz - theo_mz) / theo_mz * 1e6, nl=0.0,
                       smiles=neutral_smiles, b64=precursor_png, svg=precursor_svg)
        elif adduct in _INTACT_MH_ADDUCTS and abs(mz - theo_mh) <= tol_mh:
            if precursor_png is None:
                precursor_png = render_frag_png(neutral_smiles)
                precursor_svg = render_frag_svg(neutral_smiles)
            row.update(annotated=True, kind="fragment", metfrag_ion=mh_metfrag_ion,
                       ion_formula=mh_ion_formula, calc_mz=theo_mh,
                       ppm=(mz - theo_mh) / theo_mh * 1e6, nl=precursor_mz - mz,
                       smiles=neutral_smiles, b64=precursor_png, svg=precursor_svg)
        else:
            key = _nearest_key(keys, mz)
            primary_hit = _decode_metfrag_hit(mz, formulas[key], smiles_dict.get(key, ""), positive) if key is not None else None
            hit = primary_hit
            if mh_keys and (
                primary_hit is None
                or not _retains_precursor_adduct(primary_hit["metfrag_ion"], adduct)
                or _is_loose_adduct_hit(primary_hit, tol_ppm)
            ):
                mh_key = _nearest_key(mh_keys, mz)
                mh_hit = _decode_metfrag_hit(mz, mh_formulas[mh_key], mh_smiles_dict.get(mh_key, ""), True) if mh_key is not None else None
                if _prefer_mh_hit(adduct, mz, primary_hit, mh_hit, tol_abs, tol_ppm):
                    hit = mh_hit
            if hit is not None:
                frag_smiles = hit["smiles"]
                row.update(annotated=True, kind="fragment", metfrag_ion=hit["metfrag_ion"],
                           ion_formula=hit["ion_formula"], calc_mz=hit["calc_mz"],
                           ppm=hit["ppm"], nl=precursor_mz - mz, smiles=frag_smiles,
                           b64=render_frag_png(frag_smiles), svg=render_frag_svg(frag_smiles))
        annotation.append(row)
    return {
        "mol_formula": mol_formula, "mono_mass": mono_mass, "ion_formula": ion_formula,
        "adduct": adduct, "theo_precursor_mz": theo_mz,
        "precursor_mz": precursor_mz, "precursor_given": precursor_given,
        "positive": positive, "tree_depth": tree_depth, "tol_abs": tol_abs, "tol_ppm": tol_ppm, "scored": n_rows >= 2,
        "annotation": annotation, "warnings": warnings,
        "warning": warnings[0] if warnings else None}


# --------------------------------------------------------------------------
# Stick spectrum (Plotly)
# --------------------------------------------------------------------------
Y_FLOOR = 1.6      # sticks start slightly below 0 % so even tiny peaks stay visible above the axis line
Y_TOP = 116.0      # headroom for the m/z labels above the base peak


def build_figure(result, height=ms2_plot.HEIGHT):
    """Stick spectrum: dark = annotated, light = unannotated, dotted line = theoretical precursor.

    Built from the shared MS2 plot helpers (mzdesk/shared/ms2_plot.py); an invisible marker per peak
    (trace 'peaks', customdata = peak index) drives the hover card in hovermode 'x'.
    """
    ann = result["annotation"]
    fig = go.Figure()
    if not ann:
        return fig
    theo = result.get("theo_precursor_mz") or result.get("precursor_mz")
    xs = [a["mz"] for a in ann]
    x_range = ms2_plot.mz_range(xs + ([theo] if theo else []))

    width = ms2_plot.stick_px(xs, x_range)
    for name, color, rows in (("unannotated", ms2_plot.LIGHT, [a for a in ann if not a["annotated"]]),
                              ("annotated", ms2_plot.DARK, [a for a in ann if a["annotated"]])):
        if rows:
            fig.add_trace(ms2_plot.stick_trace([a["mz"] for a in rows], [a["rel"] for a in rows], color, name, y0=-Y_FLOOR, width=width))
    fig.add_trace(ms2_plot.hover_markers(xs, [a["rel"] for a in ann]))

    shapes, annotations = [], []
    if theo and x_range[0] <= theo <= x_range[1]:
        # dotted marker above the precursor peak (and its m/z label) — or full height if absent
        prec_rel = max((a["rel"] for a in ann if a["kind"] == "precursor"), default=None)
        y_start = -Y_FLOOR if prec_rel is None else prec_rel + 9.0
        if Y_TOP - y_start >= 0.1 * Y_TOP:          # no stub between a tall precursor peak and the top
            shapes.append(ms2_plot.precursor_line(theo, y_start, Y_TOP))
        annotations.append(ms2_plot.precursor_label(
            theo, f"precursor {result.get('adduct', '')} {theo:.4f}".replace("  ", " "), x_range))
    fig.update_layout(**ms2_plot.base_layout(
        height, x_range=x_range, y_range=[-Y_FLOOR, Y_TOP], y_title="Relative intensity (%)",
        shapes=shapes, annotations=annotations, yaxis=ms2_plot.percent_ticks()))
    return fig


def _clean(v, nd):
    return None if v is None or not math.isfinite(v) else round(float(v), nd)
