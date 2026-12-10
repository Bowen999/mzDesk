"""BUDDY molecular formula annotation engine (Structure Annotation tab).

Wraps `msbuddy` (Xing et al., Nat. Methods 2023) to provide:
  - top-5 molecular formula candidates for a precursor m/z (+ optional MS¹
    isotope pattern, MS² spectrum, retention time, adduct);
  - per-peak MS² fragment-formula explanation for ANY chosen formula via
    `msbuddy.assign_subformula` (the subformula enumeration BUDDY uses
    internally, applied here to the raw user peak list);
  - the theoretical ion m/z of a formula + adduct (consistency checks, mass errors);
  - the interactive MS² fragment-formula figure.

Works with msbuddy 0.3 and 1.0 (1.0 changed read_formula and the top-level exports; see read_formula below).
msbuddy 0.3.9 behaviour relied upon (checked against the installed source):
  - `annotate_formula` drops precursors outside 1 < m/z < 1500 ("No data loaded.");
  - `timeout_secs` is only enforced in parallel (batch) mode, single queries run untimed;
  - retention time is metadata only (seconds); it is not an ML feature;
  - `FormulaResult.mass_error_ppm` is (theoretical - observed) / observed; this module
    reports the conventional (observed - theoretical) / theoretical, like the MS² tab;
  - `assign_subformula` never explains the intact precursor ion (its neutral loss is
    empty), so peaks at the precursor m/z are matched here directly;
  - `Msbuddy` is a process-wide singleton that holds the query data, so runs are serialised.

The heavy msbuddy calls are cached (functools.lru_cache, so their arguments must be hashable:
peak lists as tuples of (mz, intensity) tuples); callers get a copy they may change.
"""
import copy
import math
import threading
from functools import lru_cache

import numpy as np
import plotly.graph_objects as go
from mzdesk.ms1 import adduct_math
from mzdesk.shared import ms2_plot, openmp
from mzdesk.shared.spectrum import parse_spectrum  # shared peak-list parser
from msbuddy import Msbuddy, MsbuddyConfig, assign_subformula
from msbuddy.base import Adduct, MetaFeature, Spectrum, check_adduct
# msbuddy 1.0 no longer exports form_arr_to_str at the top level; msbuddy.utils has it in 0.3 and 1.0
from msbuddy.utils import form_arr_to_str
from msbuddy.utils import read_formula as _buddy_read_formula

ADDUCTS_POSITIVE = ["[M+H]+", "[M+Na]+", "[M+NH4]+", "[M+K]+", "[M+H-H2O]+"]
ADDUCTS_NEGATIVE = ["[M-H]-", "[M+Cl]-", "[M+HCOO]-", "[M+CH3COO]-", "[M+Br]-"]

# instrument -> (ms1 tol ppm, ms2 tol ppm), per msbuddy defaults
INSTRUMENT_TOLS = {"orbitrap": (5, 10), "qtof": (10, 20), "fticr": (2, 5)}


def _tolerances(ms_instr):
    """(ms1_tol, ms2_tol) in ppm of `ms_instr`: a preset name (unknown name -> msbuddy's own defaults) or an explicit (ms1_tol, ms2_tol) pair."""
    if isinstance(ms_instr, str):
        return INSTRUMENT_TOLS.get(ms_instr, (5, 10))
    ms1_tol, ms2_tol = ms_instr
    return float(ms1_tol), float(ms2_tol)


MAX_CANDIDATES = 5
MAX_AUTO_CANDIDATES = 10

# msbuddy only annotates precursors with 1 < m/z < 1500
PRECURSOR_MZ_RANGE = (1.0, 1500.0)

# BUDDY's MS1 isotope window above the monoisotopic M0 peak (M+1 to M+4)
ISOTOPE_WINDOW_MIN_DA = 0.5
ISOTOPE_WINDOW_MAX_DA = 4.5

# msbuddy's element order with AME2020/IUPAC monoisotopic masses from adduct_math (single source of truth)
_ALPHABET = ("C", "H", "Br", "Cl", "F", "I", "K", "N", "Na", "O", "P", "S")
_MONO = np.array([adduct_math.mono_mass(el) for el in _ALPHABET], dtype=float)
_ELECTRON = adduct_math.ELECTRON

# Msbuddy is a singleton holding the loaded query: one annotation at a time;
# keep one engine instance so init_db() and ML models are loaded only once.
_BUDDY_LOCK = threading.Lock()
_BUDDY_ENGINE = None


def default_adduct(positive):
    """Adduct BUDDY assumes when the Adduct input is left on Auto."""
    return "[M+H]+" if positive else "[M-H]-"


def parse_peak_list(text):
    """Parse a peak list into a sorted [(mz, intensity), ...] list.

    Delegates to the shared MS² parser, then enforces the cross-tab contract
    (finite values, m/z > 0, intensity > 0) before anything reaches msbuddy.
    """
    return [(float(mz), float(inten)) for mz, inten in parse_spectrum(text)
            if math.isfinite(mz) and math.isfinite(inten) and mz > 0 and inten > 0]


def read_formula(formula_str):
    """Element counts of a formula as a 12-element array in msbuddy's element order, or None.

    msbuddy 0.3 returns that array (None when it cannot parse the formula); msbuddy 1.0 returns
    an {element: count} dict and raises ValueError instead. Both come out here as the 0.3 form.
    """
    try:
        parsed = _buddy_read_formula(formula_str)
    except Exception:
        return None
    if parsed is None:
        return None
    if isinstance(parsed, dict):
        return np.array([parsed.get(element, 0) for element in _ALPHABET], dtype=np.int16)
    return np.asarray(parsed)


def _safe_read_formula(formula_str):
    """msbuddy's formula parser, hardened for live validation of arbitrary user text.

    read_formula() raises (OverflowError) on huge element counts, silently wraps counts
    that overflow its int16 array, and returns an all-zero array for strings with no
    recognisable element ("**bold**"), so guard all three here.
    """
    s = (formula_str or "").strip()
    if not s or len(s) > 200:
        return None
    try:
        arr = read_formula(s)
    except Exception:
        return None
    if arr is None:
        return None
    arr = np.asarray(arr)
    return None if (arr < 0).any() or not arr.any() else arr


def formula_is_valid(formula_str):
    """True if the string parses as a CHNOPSFClBrINaK formula understood by msbuddy."""
    return _safe_read_formula(formula_str) is not None


def _parse_adduct(adduct):
    """msbuddy Adduct for a parseable adduct string (e.g. '[M+H]+'), else None."""
    if not adduct:
        return None
    try:
        ok, pos_mode = check_adduct(adduct)
        return Adduct(adduct, pos_mode, report_invalid=True) if ok else None
    except Exception:  # msbuddy raises ValueError / TypeError on malformed strings
        return None


def ion_composition(formula, adduct):
    """(element counts in msbuddy order, charge) of neutral `formula` observed as `adduct`.

    Returns (None, None) if the formula or adduct cannot be parsed, or if the adduct
    removes atoms the formula does not have (e.g. [M-H]- of a formula without H).
    """
    arr = _safe_read_formula(formula)
    ion = _parse_adduct(adduct)
    if arr is None or ion is None:
        return None, None
    counts = (np.asarray(arr, dtype=np.int64) * int(ion.m)
              + np.asarray(ion.net_formula.array, dtype=np.int64))
    if (counts < 0).any():
        return None, None
    return counts, int(ion.charge)


def _mz_from_counts(counts, charge):
    return (float(np.dot(np.asarray(counts, dtype=float), _MONO)) - charge * _ELECTRON) / abs(charge)


def ion_mz(formula, adduct):
    """Theoretical m/z of neutral `formula` observed as `adduct` (None if either is invalid)."""
    counts, charge = ion_composition(formula, adduct)
    return None if counts is None else _mz_from_counts(counts, charge)


def ion_mz_and_formula(formula, adduct):
    """(theoretical m/z, ion formula with the charge sign) of neutral `formula` as `adduct`; (None, None) if the adduct does not apply.

    Unlike ion_mz this also handles [M]+ / [M]-: msbuddy reads [M]+ as [M+H]+, so the radical / permanent ion is done here.
    The ion formula carries only the sign (a doubly charged adduct is still written "+" / "-").
    """
    if adduct in ("[M]+", "[M]-"):
        arr = _safe_read_formula(formula)
        if arr is None:
            return None, None
        charge = 1 if adduct == "[M]+" else -1
        return _mz_from_counts(arr, charge), form_arr_to_str(np.asarray(arr, dtype=np.int16)) + adduct[-1]
    counts, charge = ion_composition(formula, adduct)
    if counts is None:
        return None, None
    return _mz_from_counts(counts, charge), form_arr_to_str(counts.astype(np.int16)) + ("+" if charge > 0 else "-")


@lru_cache(maxsize=None)
def _adduct_terms(adduct):
    """(M 的个数, 加合物净增质量 Da, 电荷)；认不出的加合物返回 None。[M]+ / [M]- 在这里单独处理（msbuddy 会把 [M]+ 读成 [M+H]+）。"""
    if adduct in ("[M]+", "[M]-"):
        return 1, 0.0, (1 if adduct == "[M]+" else -1)
    ion = _parse_adduct(adduct)
    if ion is None:
        return None
    return int(ion.m), float(np.dot(np.asarray(ion.net_formula.array, dtype=float), _MONO)), int(ion.charge)


def ion_mz_from_mass(mass, adduct):
    """m/z of the ion that the species of monoisotopic `mass` (Da) forms as `adduct`; None for an unknown adduct.

    Same arithmetic as ion_mz and adduct_math, so a mass taken from a database (PubChem sums the atom masses and never subtracts the electron,
    also for a permanent cation like choline) gives the very m/z the Theoretical m/z page shows for that formula.
    """
    return adduct_math.ion_mz_from_mass(mass, adduct)


def mass_from_ion_mz(mz, adduct):
    """Inverse of ion_mz_from_mass: monoisotopic mass (Da) whose `adduct` ion has m/z `mz`; None for an unknown adduct."""
    return adduct_math.mass_from_ion_mz(mz, adduct)


def ppm_error(observed, theoretical):
    """Conventional mass error (observed - theoretical) / theoretical, in ppm."""
    return adduct_math.ppm_error(observed, theoretical)


def _float(value):
    return None if value is None else float(value)


def _with_mass_error(candidates, precursor_mz, adduct):
    for cand in candidates:
        theo = ion_mz(cand["formula"], adduct)
        cand["mz_theo"] = theo
        cand["ppm"] = None if theo is None else ppm_error(precursor_mz, theo)
    return candidates


def ms1_has_isotope_pattern(ms1_peaks, precursor_mz, ms1_tol_ppm):
    """(True, "") when ms1_peaks holds a precursor peak within ms1_tol_ppm and at least one
    isotope peak in BUDDY's M+1..M+4 window (0.5 to 4.5 Da above the strongest M0 peak);
    else (False, reason). Empty ms1_peaks -> (False, "").
    """
    peaks = [(float(mz), float(inten)) for mz, inten in (ms1_peaks or ())
             if math.isfinite(mz) and math.isfinite(inten) and mz > 0 and inten > 0]
    if not peaks:
        return False, ""
    if len(peaks) < 2:
        return False, "The MS1 list has a single peak; an isotope pattern needs at least two, so MS1 is not used."
    precursor_mz = float(precursor_mz)
    tol = float(ms1_tol_ppm)
    window = precursor_mz * tol * 1e-6
    m0_candidates = [(mz, inten) for mz, inten in peaks if abs(mz - precursor_mz) <= window]
    if not m0_candidates:
        return False, f"The MS1 list has no peak within {tol:g} ppm of the precursor m/z, so MS1 is not used."
    m0_mz, _ = max(m0_candidates, key=lambda p: (p[1], -abs(p[0] - precursor_mz)))
    if not any(ISOTOPE_WINDOW_MIN_DA <= mz - m0_mz <= ISOTOPE_WINDOW_MAX_DA for mz, _ in peaks):
        return False, "The MS1 list has no isotope peak above the precursor (M+1 to M+4), so MS1 is not used."
    return True, ""


def _run_buddy(mf, config):
    """Run one MetaFeature through the process-wide Msbuddy singleton with clean teardown."""
    global _BUDDY_ENGINE
    with _BUDDY_LOCK:
        if _BUDDY_ENGINE is None:
            _BUDDY_ENGINE = Msbuddy(config)
        else:
            _BUDDY_ENGINE.config = config
        engine = _BUDDY_ENGINE
        try:
            engine.add_data([mf])
            engine.annotate_formula()
            return engine.data[0]
        finally:
            engine.clear_data()


def annotate_formula(precursor_mz, positive, adduct, rt, formula_input,
                     ms2_peaks, ms1_peaks, ms_instr="orbitrap", halogen=False):
    """Run BUDDY annotation for one query.

    Parameters map 1:1 to the tab inputs; ``ms2_peaks`` / ``ms1_peaks`` are
    tuples of (mz, intensity) pairs (or empty tuples); ``adduct=None`` means Auto
    ([M+H]+ / [M-H]-); ``rt`` is in seconds and stored as metadata only.
    ``ms_instr`` is a preset in INSTRUMENT_TOLS, or an explicit (ms1_tol, ms2_tol) pair in ppm
    for a tolerance no preset covers (the pair is part of the cache key). If
    ``formula_input`` is a non-empty formula string it is used as the sole
    candidate and BUDDY's ML ranking is skipped entirely.

    Returns a dict:
      candidates  : [{rank, formula, prob, normed_prob, fdr, isotope_sim, mz_theo, ppm}]
      adduct_used : adduct the candidates refer to
      from_input  : bool
      ms1_used    : MS¹ isotope peaks msbuddy matched to the precursor (0 = pattern unused,
                    None = not applicable)
    Raises ValueError for precursors outside msbuddy's supported m/z range.
    """
    return copy.deepcopy(_annotate_formula(precursor_mz, positive, adduct, rt, formula_input,
                                           tuple(map(tuple, ms2_peaks)), tuple(map(tuple, ms1_peaks)),
                                           ms_instr if isinstance(ms_instr, str) else tuple(float(t) for t in ms_instr), halogen))


@lru_cache(maxsize=128)
def _annotate_formula(precursor_mz, positive, adduct, rt, formula_input,
                      ms2_peaks, ms1_peaks, ms_instr, halogen):
    adduct_used = adduct or default_adduct(positive)
    if formula_input:
        cands = [{"rank": 1, "formula": formula_input, "prob": None,
                  "normed_prob": None, "fdr": None, "isotope_sim": None}]
        return {"candidates": _with_mass_error(cands, precursor_mz, adduct_used),
                "adduct_used": adduct_used, "from_input": True, "ms1_used": None}

    lo, hi = PRECURSOR_MZ_RANGE
    if not lo < float(precursor_mz) < hi:
        raise ValueError(f"BUDDY supports precursor m/z between {lo:.0f} and {hi:.0f}.")

    def _spectrum(peaks):
        if not peaks:
            return None
        return Spectrum(mz_array=np.array([p[0] for p in peaks], dtype=float),
                        int_array=np.array([p[1] for p in peaks], dtype=float))

    # An MS¹ list without M0 plus at least one M+1..M+4 isotope peak cannot contribute isotope
    # similarity, yet msbuddy would still switch to its "with MS1" model and collapse probabilities.
    ms1_tol_ppm = _tolerances(ms_instr)[0]
    if ms1_peaks and not ms1_has_isotope_pattern(ms1_peaks, float(precursor_mz), ms1_tol_ppm)[0]:
        ms1_peaks = ()

    mf = MetaFeature(
        identifier=0,
        mz=float(precursor_mz),
        charge=1 if positive else -1,
        rt=(float(rt) if rt is not None else None),
        adduct=adduct,
        ms1=_spectrum(ms1_peaks),
        ms2=_spectrum(ms2_peaks),
    )
    openmp.ensure_lightgbm()                # macOS: BUDDY's LightGBM model needs libomp (mzdesk/shared/openmp.py)
    if isinstance(ms_instr, str):
        config = MsbuddyConfig(ms_instr=ms_instr, halogen=bool(halogen))
    else:                                   # no preset: msbuddy takes the tolerances as given (ppm)
        config = MsbuddyConfig(ms_instr=None, ppm=True, ms1_tol=ms1_tol_ppm, ms2_tol=_tolerances(ms_instr)[1], halogen=bool(halogen))
    meta = _run_buddy(mf, config)
    # If msbuddy matched only M0 (no M+1 inside its isotope bin), re-run MS1-free so the ML model does not collapse.
    if ms1_peaks and (meta.ms1_processed is None or len(meta.ms1_processed) < 2):
        mf_no_ms1 = MetaFeature(
            identifier=0,
            mz=float(precursor_mz),
            charge=1 if positive else -1,
            rt=(float(rt) if rt is not None else None),
            adduct=adduct,
            ms1=None,
            ms2=_spectrum(ms2_peaks),
        )
        meta = _run_buddy(mf_no_ms1, config)

    cands = []
    for i, cand in enumerate(list(meta.candidate_formula_list or [])[:MAX_CANDIDATES]):
        cands.append({
            "rank": i + 1,
            "formula": str(cand.formula),
            "prob": _float(cand.estimated_prob),
            "normed_prob": _float(cand.normed_estimated_prob),
            "fdr": _float(cand.estimated_fdr),
            "isotope_sim": _float(cand.ms1_isotope_similarity),
        })
    adduct_used = str(meta.adduct.string)
    return {
        "candidates": _with_mass_error(cands, precursor_mz, adduct_used),
        "adduct_used": adduct_used,
        "from_input": False,
        "ms1_used": len(meta.ms1_processed) if meta.ms1_processed is not None else 0,
    }


def annotate_formula_auto(precursor_mz, positive, ms2_peaks=(), ms1_peaks=(),
                          ms_instr="orbitrap", halogen=False):
    """Evaluate all BUDDY adducts of the polarity and return merged, ranked candidates.

    Uses `mzdesk.annotation.adduct_step` priors, MS2 diagnostic signals (when `ms2_peaks`
    is present), BUDDY probability, MS1 isotope similarity, and `mass_error_factor` so
    adduct ties such as [M+H]+ vs [M+NH4]+ / [M+H-H2O]+ are resolved scientifically.

    Returns a dict:
      candidates        : up to MAX_AUTO_CANDIDATES (10) merged candidates:
                          [{rank, adduct, formula, prob, normed_prob, fdr, isotope_sim,
                            mz_theo, ppm, combined_score}]
      adduct_used       : adduct of the top candidate (or best-scoring adduct)
      from_input        : False
      ms1_used          : MS¹ isotope peaks matched for the winning adduct (0 = unused)
      ms1_note          : explanation if MS¹ was provided but unusable, else ""
      adducts_evaluated : per-adduct summary in adduct-score order
    Raises ValueError for precursors outside msbuddy's supported m/z range.
    """
    lo, hi = PRECURSOR_MZ_RANGE
    mz = float(precursor_mz)
    if not lo < mz < hi:
        raise ValueError(f"BUDDY supports precursor m/z between {lo:.0f} and {hi:.0f}.")

    from mzdesk.annotation import adduct_step

    ms2_tuple = tuple((float(m), float(i)) for m, i in (ms2_peaks or ())
                      if math.isfinite(m) and math.isfinite(i) and m > 0 and i > 0)
    ms1_raw = tuple((float(m), float(i)) for m, i in (ms1_peaks or ())
                    if math.isfinite(m) and math.isfinite(i) and m > 0 and i > 0)
    ms1_tol_ppm = _tolerances(ms_instr)[0]
    ms1_ok, ms1_note = ms1_has_isotope_pattern(ms1_raw, mz, ms1_tol_ppm)
    ms1_tuple = ms1_raw if ms1_ok else ()
    instr_key = ms_instr if isinstance(ms_instr, str) else tuple(float(t) for t in ms_instr)

    pool = list(ADDUCTS_POSITIVE if positive else ADDUCTS_NEGATIVE)
    per_adduct = {}
    buddy_fits = {}
    for ad in pool:
        res = annotate_formula(mz, positive, ad, None, "", ms2_tuple, ms1_tuple, instr_key, halogen)
        per_adduct[ad] = res
        cands = res["candidates"]
        if cands:
            best = max(cands, key=lambda c: (c["prob"] or 0.0) * adduct_step.mass_error_factor(c["ppm"], ms1_tol_ppm))
            buddy_fits[ad] = {
                "formula": best["formula"],
                "prob": best["prob"],
                "ppm": best["ppm"],
                "isotope_sim": best["isotope_sim"],
                "mass_factor": adduct_step.mass_error_factor(best["ppm"], ms1_tol_ppm),
                "note": "",
            }
        else:
            buddy_fits[ad] = {
                "formula": None,
                "prob": 0.0,
                "ppm": None,
                "isotope_sim": None,
                "mass_factor": None,
                "note": f"BUDDY found no formula within {ms1_tol_ppm:g} ppm",
            }

    adduct_result = adduct_step.score_adducts(mz, positive, list(ms2_tuple), candidates=pool, buddy_fits=buddy_fits)
    hyp_by_adduct = {h.adduct: h for h in adduct_result.hypotheses}
    priors = adduct_step.prior_shares(pool)

    scored = []
    for ad in pool:
        hyp = hyp_by_adduct[ad]
        prior = priors[ad]
        ms2_f = hyp.evidence["ms2"]["factor"] if ms2_tuple else 1.0
        for cand in per_adduct[ad]["candidates"]:
            prob = cand["prob"] if cand["prob"] is not None else 0.0
            mass_f = adduct_step.mass_error_factor(cand["ppm"], ms1_tol_ppm)
            iso_f = adduct_step.isotope_factor(cand["isotope_sim"])
            combined = prior * ms2_f * prob * mass_f * iso_f
            scored.append((
                -combined,
                -hyp.score,
                -mass_f,
                cand["rank"],
                {
                    "adduct": ad,
                    "formula": cand["formula"],
                    "prob": cand["prob"],
                    "normed_prob": cand["normed_prob"],
                    "fdr": cand["fdr"],
                    "isotope_sim": cand["isotope_sim"],
                    "mz_theo": cand["mz_theo"],
                    "ppm": cand["ppm"],
                    "combined_score": combined,
                },
            ))
    scored.sort(key=lambda item: item[:4])
    merged = []
    for rank, item in enumerate(scored[:MAX_AUTO_CANDIDATES], start=1):
        entry = dict(item[4])
        entry["rank"] = rank
        merged.append(entry)

    adduct_used = merged[0]["adduct"] if merged else (
        adduct_result.hypotheses[0].adduct if adduct_result.hypotheses else default_adduct(positive)
    )
    ms1_used = per_adduct[adduct_used]["ms1_used"] if adduct_used in per_adduct else 0
    if ms1_raw and not ms1_used and not ms1_note:
        ms1_note = "The MS1 list had no isotope peaks matched by BUDDY, so MS1 was not used."

    adducts_evaluated = []
    for h in adduct_result.hypotheses:
        fit = buddy_fits[h.adduct]
        adducts_evaluated.append({
            "adduct": h.adduct,
            "score": h.score,
            "rank": h.rank,
            "prior": h.prior,
            "ms2_factor": h.ms2_factor,
            "formula_factor": h.formula_factor,
            "isotope_factor": h.isotope_factor,
            "mass_factor": h.mass_factor,
            "n_candidates": len(per_adduct[h.adduct]["candidates"]),
            "top_formula": fit["formula"],
            "top_prob": fit["prob"],
            "top_ppm": fit["ppm"],
            "isotope_sim": fit["isotope_sim"],
        })

    return {
        "candidates": merged,
        "adduct_used": adduct_used,
        "from_input": False,
        "ms1_used": ms1_used,
        "ms1_note": ms1_note,
        "adducts_evaluated": adducts_evaluated,
    }


@lru_cache(maxsize=1024)
def _counts_from_formula(formula):
    """{'C': 8, 'H': 10, ...} from a Hill-style formula string (charge signs ignored)."""
    counts, el, num = {}, "", ""
    for ch in (formula or "") + "|":
        if ch.isupper() or ch == "|":
            if el:
                counts[el] = counts.get(el, 0) + (int(num) if num else 1)
            el, num = ("" if ch == "|" else ch), ""
        elif ch.islower():
            el += ch
        elif ch.isdigit():
            num += ch
    return counts


def _is_even_electron(ion_formula):
    """True when a singly charged ion of this composition is even-electron.

    2·RDBE = 2C - (H + halogens + Na + K) + (N + P) + 2 is odd for even-electron ions of either
    polarity and even for odd-electron (radical) ions. CID fragments are almost always
    even-electron, so those are preferred when several compositions fit one peak.
    """
    c = _counts_from_formula(ion_formula)
    monovalent = (c.get("H", 0) + c.get("F", 0) + c.get("Cl", 0) + c.get("Br", 0)
                  + c.get("I", 0) + c.get("Na", 0) + c.get("K", 0))
    return (2 * c.get("C", 0) - monovalent + c.get("N", 0) + c.get("P", 0)) % 2 == 1


def explain_fragments(ms2_mz_tuple, precursor_formula, adduct, ms2_tol_ppm=10.0,
                      dbe_cutoff=-0.5):
    """Assign fragment-ion formulas to raw MS² peaks for one precursor formula.

    Returns {peak_index: {"formula": str, "ppm": float, "precursor": bool,
                          "nl_formula": str, "alternatives": [(formula, ppm), ...]}} for explained peaks.
    ppm = (observed - theoretical) / theoretical. When several subformulas fit within
    the tolerance, even-electron compositions are preferred and the smallest |ppm| wins
    among them; the rest are listed as alternatives. Peaks at the precursor m/z are
    matched to the intact precursor ion. dbe_cutoff defaults to -0.5 so saturated
    even-electron ions (e.g. phosphocholine C5H15NO4P+, RDBE = -0.5) are retained.
    """
    return copy.deepcopy(_explain_fragments(tuple(ms2_mz_tuple), precursor_formula, adduct,
                                            float(ms2_tol_ppm), float(dbe_cutoff)))


@lru_cache(maxsize=128)
def _explain_fragments(ms2_mz_tuple, precursor_formula, adduct, ms2_tol_ppm, dbe_cutoff):
    mzs = [float(m) for m in ms2_mz_tuple]
    counts, charge = ion_composition(precursor_formula, adduct)
    if not mzs or counts is None:
        return {}
    tol = float(ms2_tol_ppm)

    explained = {}
    precursor_ion = form_arr_to_str(counts.astype(np.int16))
    precursor_theo = _mz_from_counts(counts, charge)
    for k, mz in enumerate(mzs):
        err = ppm_error(mz, precursor_theo)
        if abs(err) <= tol:
            explained[k] = {"formula": precursor_ion, "ppm": err,
                            "precursor": True, "nl_formula": "", "alternatives": []}

    results = assign_subformula(mzs, precursor_formula.strip(), adduct,
                                ms2_tol=tol, ppm=True, dbe_cutoff=float(dbe_cutoff))
    for res in results or []:
        k = int(res.idx)
        if k in explained or not res.subform_list:
            continue
        fits = []
        for sub in res.subform_list:
            sub_counts = read_formula(str(sub.formula))
            if sub_counts is not None:
                fits.append((str(sub.formula),
                             ppm_error(mzs[k], _mz_from_counts(sub_counts, charge)),
                             sub_counts))
        if fits:
            fits.sort(key=lambda fit: (not _is_even_electron(fit[0]), abs(fit[1])))
            best_formula, best_ppm, best_counts = fits[0]
            nl_counts = counts - np.asarray(best_counts, dtype=np.int64)
            nl_formula = ("" if (nl_counts < 0).any() or not nl_counts.any()
                          else form_arr_to_str(nl_counts.astype(np.int16)))
            explained[k] = {"formula": best_formula, "ppm": best_ppm,
                            "precursor": False, "nl_formula": nl_formula,
                            "alternatives": [(f, p) for f, p, _ in fits[1:]]}
    return explained


def build_annotation_rows(peaks, explained, precursor_mz=None):
    """Merge raw peaks with explain_fragments output into display rows."""
    max_inten = max((i for _, i in peaks), default=0.0) or 1.0
    rows = []
    for idx, (mz, inten) in enumerate(peaks):
        hit = explained.get(idx)
        nl = None
        if precursor_mz is not None and mz <= precursor_mz + 0.02:
            nl = max(precursor_mz - mz, 0.0)   # peaks above the precursor have no neutral loss
        rows.append({
            "mz": mz,
            "intensity": inten,
            "rel": inten / max_inten * 100.0,
            "annotated": hit is not None,
            "formula": hit["formula"] if hit else "",
            "ppm": hit["ppm"] if hit else None,
            "precursor": bool(hit and hit["precursor"]),
            "alternatives": [f for f, _ in hit["alternatives"]] if hit else [],
            "nl": nl,
            "nl_formula": hit.get("nl_formula", "") if hit else "",
        })
    return rows


def _fmt_ppm(value):
    rounded = 0.0 if abs(value) < 0.05 else float(value)
    return f"{rounded:+.1f} ppm"


def build_figure_with_cards(rows, precursor_mz=None, adduct="", height=ms2_plot.HEIGHT):
    """Unified MS² fragment-formula stick spectrum -> (fig, cards) for Figure.tsx.

    Explained peaks are drawn in ms2_plot.DARK, unexplained in ms2_plot.LIGHT;
    each peak gets a PeakCard dict driving Figure.tsx's hover card and dynamic
    collision-free peakLabels (showing m/z + fragment formula on explained peaks).
    """
    fig = go.Figure()
    if not rows:
        return fig, []
    xs = [r["mz"] for r in rows]
    ys = [r["rel"] for r in rows]
    x_range = ms2_plot.mz_range(xs + ([precursor_mz] if precursor_mz else []))
    y_top = 100.0 * ms2_plot.HEADROOM
    width = ms2_plot.stick_px(xs, x_range)

    for name, color, group in (("unexplained", ms2_plot.LIGHT, [r for r in rows if not r["annotated"]]),
                               ("explained", ms2_plot.DARK, [r for r in rows if r["annotated"]])):
        if group:
            fig.add_trace(ms2_plot.stick_trace(
                [r["mz"] for r in group], [r["rel"] for r in group], color, name, y0=0.0, width=width))
    fig.add_trace(ms2_plot.hover_markers(xs, ys))

    shapes, annotations = [], []
    if precursor_mz and x_range[0] <= precursor_mz <= x_range[1]:
        prec = [r for r in rows if r["precursor"]]
        y_start = 0.0 if not prec else max(prec, key=lambda r: r["rel"])["rel"] + 0.08 * y_top
        if y_top - y_start >= 0.1 * y_top:
            shapes.append(ms2_plot.precursor_line(precursor_mz, y_start, y_top))
        label_text = f"precursor {adduct} {precursor_mz:.4f}".replace("  ", " ")
        annotations.append(ms2_plot.precursor_label(precursor_mz, label_text, x_range))

    fig.update_layout(**ms2_plot.base_layout(
        height, x_range=x_range, y_range=[0.0, y_top], y_title="Relative intensity (%)",
        shapes=shapes, annotations=annotations, yaxis=ms2_plot.percent_ticks()))

    cards = []
    for r in rows:
        annotated = bool(r["annotated"])
        is_prec = bool(r["precursor"])
        kind = "Precursor ion" if is_prec else ("Annotated fragment" if annotated else "Unexplained peak")
        card_rows = []
        if annotated:
            card_rows.append(["Fragment formula", r["formula"]])
            if r["ppm"] is not None:
                card_rows.append(["Mass error", _fmt_ppm(r["ppm"])])
            card_rows.append(["Rel. intensity", f"{r['rel']:.1f} %"])
            nl, nl_form = r.get("nl"), r.get("nl_formula") or ""
            if not is_prec and (nl is not None or nl_form):
                if nl is not None and nl_form:
                    card_rows.append(["Neutral loss", f"{nl:.4f} ({nl_form})"])
                elif nl is not None:
                    card_rows.append(["Neutral loss", f"{nl:.4f}"])
                else:
                    card_rows.append(["Neutral loss", nl_form])
            alts = r.get("alternatives") or []
            if alts:
                alt_text = ", ".join(alts[:3]) + (f" +{len(alts) - 3} more" if len(alts) > 3 else "")
                card_rows.append(["Other fits", alt_text])
        else:
            card_rows.append(["Rel. intensity", f"{r['rel']:.1f} %"])
            if r.get("nl") is not None:
                card_rows.append(["Neutral loss", f"{r['nl']:.4f}"])
            card_rows.append(["Status", "No fragment formula within tolerance"])
        card = {"mz": r["mz"], "rel": r["rel"], "on": annotated, "kind": kind, "rows": card_rows}
        if annotated and r["formula"]:
            card["label"] = f"{r['mz']:.4f}<br>{r['formula']}"
        cards.append(card)
    return fig, cards


def build_figure(rows, precursor_mz=None, adduct="", dark=None, light=None,
                 ink=None, muted=None, grid=None, highlight=None, height=ms2_plot.HEIGHT):
    """MS² stick spectrum figure (backward-compatible wrapper over build_figure_with_cards)."""
    fig, _ = build_figure_with_cards(rows, precursor_mz=precursor_mz, adduct=adduct, height=height)
    return fig
