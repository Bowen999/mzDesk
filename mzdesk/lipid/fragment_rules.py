"""Exact-mass lipid MS/MS diagnostic and tail-chain fragment annotation rules.

Derived from LipidMatch v3.0.0 (GarrettLab-UF) and extended to cover mzDesk's lipid classes,
recomputed from exact IUPAC monoisotopic atomic masses (fixing known LipidMatch CSV offsets
and copy-paste bugs: PC_neg_CHO2 1-electron offset, LPI_neg_minH ethanolamine copy-paste,
PS_neg_minH/PA_neg_minH spurious 224.069, PG_H 1H error, PS_Na 185/283 mismatch, SM_neg_HCO2
4.7 mDa M-CH3 offset, LPC_Na malformed column).

For a given normalized lipid (mzdesk.lipid_name_map.normalize output), ion polarity, adduct,
precursor m/z, and tolerance (tol_abs + theo_mz * tol_ppm * 1e-6), annotates observed MS2 peaks:
  - Diagnostic fragments (role="diagnostic"):
      * Class-specific headgroup ions and precursor headgroup neutral losses.
      * Universal glycerophospholipid phosphate backbone ions (PO3- 78.95905, H2PO4- 96.96962,
        G3P-H2O 152.99583) marked with generic_backbone=True.
  - Tail chain fragments across ALL chemically feasible chains of the class (LibAllTails C4-C36,
    206 chains, bounded by the input lipid's total carbon, double-bond, and oxygen composition):
      * Input lipid's own chains -> role="tail_input", is_input_chain=True.
      * Other feasible class chains -> role="tail_other", is_input_chain=False.
      * Ether (O-/P-) chains are searched ONLY for ether lipid classes.
      * Oxidized (;O / ;O2) chains are searched ONLY for oxidized lipid classes (plus FAHFA HFA
        and hydroxy-acyl sphingolipids).
      * Sphingoid LCBs (m / d / t) are searched ONLY for sphingolipids, gated by O-level to avoid
        exact isomer collisions such as [t18:0 - 2H2O + H]+ == [d18:1 - H2O + H]+ (282.27914),
        while sum-level O>=3 multi-chain sphingolipids allow both t-LCB and d-LCB + FA;O.
"""
from __future__ import annotations

import re
from functools import lru_cache

from mzdesk.lipid_name_map.contract import load_vocab

# --------------------------------------------------------------------------
# Exact IUPAC monoisotopic atomic masses
# --------------------------------------------------------------------------
ATOMIC = {
    "C": 12.0,
    "H": 1.00782503223,
    "O": 15.99491461957,
    "N": 14.00307400443,
    "P": 30.97376199842,
    "S": 31.9720711744,
    "Na": 22.9897692820,
    "K": 38.9637064864,
    "Cl": 34.968852682,
}
ELECTRON = 0.000548579909
_CH2 = ATOMIC["C"] + 2 * ATOMIC["H"]          # 14.01565006446
_H2 = 2 * ATOMIC["H"]                         # 2.01565006446
_O = ATOMIC["O"]                              # 15.99491461957
_H2O = 2 * ATOMIC["H"] + ATOMIC["O"]          # 18.01056468403
_NH3 = ATOMIC["N"] + 3 * ATOMIC["H"]          # 17.02654910112

_FORMULA_RE = re.compile(r"([A-Z][a-z]?)(\d*)")

# Adduct shifts (exact monoisotopic shifts relative to neutral M)
ADDUCT_SHIFTS = {
    "[M+H]+":      ATOMIC["H"] - ELECTRON,
    "[M+Na]+":     ATOMIC["Na"] - ELECTRON,
    "[M+NH4]+":    ATOMIC["N"] + 4 * ATOMIC["H"] - ELECTRON,
    "[M+K]+":      ATOMIC["K"] - ELECTRON,
    "[M]+":        -ELECTRON,
    "[M+H-H2O]+":  ATOMIC["H"] - _H2O - ELECTRON,
    "[M+H-2H2O]+": ATOMIC["H"] - 2 * _H2O - ELECTRON,
    "[M+C3H10N]+": 3 * ATOMIC["C"] + 10 * ATOMIC["H"] + ATOMIC["N"] - ELECTRON,
    "[M+2Na-H]+":  2 * ATOMIC["Na"] - ATOMIC["H"] - ELECTRON,
    "[M-H]-":      -ATOMIC["H"] + ELECTRON,
    "[M+Cl]-":     ATOMIC["Cl"] + ELECTRON,
    "[M+HCOO]-":   ATOMIC["C"] + ATOMIC["H"] + 2 * ATOMIC["O"] + ELECTRON,
    "[M+CH3COO]-": 2 * ATOMIC["C"] + 3 * ATOMIC["H"] + 2 * ATOMIC["O"] + ELECTRON,
    "[M-CH3]-":    -(ATOMIC["C"] + 3 * ATOMIC["H"]) + ELECTRON,
    "[M+Na-2H]-":  ATOMIC["Na"] - 2 * ATOMIC["H"] + ELECTRON,
}


def parse_formula(formula: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for el, n in _FORMULA_RE.findall(formula):
        counts[el] = counts.get(el, 0) + (int(n) if n else 1)
    return counts


def neutral_mass(formula: str | dict[str, int]) -> float:
    counts = parse_formula(formula) if isinstance(formula, str) else formula
    return sum(ATOMIC[el] * n for el, n in counts.items() if n)


def ion_mz(formula: str | dict[str, int], positive: bool) -> float:
    return neutral_mass(formula) + (-ELECTRON if positive else ELECTRON)


def hill_formula(counts: dict[str, int], charge: str = "") -> str:
    els = [el for el, n in counts.items() if n]
    if "C" in els:
        order = ["C"] + (["H"] if "H" in els else []) + sorted(e for e in els if e not in ("C", "H"))
    else:
        order = sorted(els)
    body = "".join(f"{el}{counts[el] if counts[el] != 1 else ''}" for el in order)
    return body + charge


def _add(base: dict[str, int], **delta: int) -> dict[str, int]:
    out = dict(base)
    for k, v in delta.items():
        nv = out.get(k, 0) + v
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


# --------------------------------------------------------------------------
# Full LibAllTails chain catalogs
# --------------------------------------------------------------------------
# Exact 206-chain catalog from LipidMatch PC_H_LibAllTails.csv:
# C in 4..36, DB in 0..min(6, (C - 1) // 2).
ALL_ACYL_CHAINS: tuple[tuple[int, int], ...] = tuple(
    (c, db)
    for c in range(4, 37)
    for db in range(0, min(6, (c - 1) // 2) + 1)
)

# Ether chains (searched ONLY when the input class is an ether lipid)
ALL_ALKYL_CHAINS: tuple[tuple[int, int], ...] = tuple(
    (c, db)
    for c in range(12, 27)
    for db in range(0, min(4, (c - 1) // 2) + 1)
)
# Plasmenyl P-C:DB_display (vinyl double bond is implicit in P-; total DB = DB_display + 1)
ALL_PLASMENYL_CHAINS: tuple[tuple[int, int], ...] = tuple(
    (c, db)
    for c in range(12, 27)
    for db in range(0, min(4, (c - 2) // 2) + 1)
)

# Sphingoid long-chain bases (searched ONLY for sphingolipids)
ALL_LCB_M_CHAINS: tuple[tuple[int, int], ...] = tuple(
    (c, db)
    for c in range(14, 23)
    for db in range(0, 3)
)
ALL_LCB_D_CHAINS: tuple[tuple[int, int], ...] = tuple(
    (c, db)
    for c in range(12, 27)
    for db in range(0, 3 if c not in (18, 20) else 4)
)
ALL_LCB_T_CHAINS: tuple[tuple[int, int], ...] = tuple(
    (c, db)
    for c in range(14, 25)
    for db in range(0, 3)
)

# Oxidized chains (searched ONLY when input lipid is oxidized or FAHFA)
ALL_OX_CHAINS: tuple[tuple[int, int], ...] = tuple(
    (c, db)
    for c in range(8, 25)
    for db in range(0, min(6, (c - 1) // 2) + 1)
)


# --------------------------------------------------------------------------
# Chain mass & formula primitives
# --------------------------------------------------------------------------
def _fa_counts(c: int, db: int, n_o: int = 0) -> dict[str, int]:
    """Neutral fatty acid RCOOH: C_c H_{2c-2db} O_{2+n_o}."""
    return {"C": c, "H": 2 * c - 2 * db, "O": 2 + n_o}


def _ketene_mass(c: int, db: int, n_o: int = 0) -> float:
    return neutral_mass(_fa_counts(c, db, n_o)) - _H2O


def _fa_mass(c: int, db: int, n_o: int = 0) -> float:
    return neutral_mass(_fa_counts(c, db, n_o))


def _chain_str(c: int, db: int, *, ether: str = "", n_o: int = 0, lcb: str = "") -> str:
    if lcb:
        return f"{lcb}{c}:{db}"
    prefix = f"{ether}-" if ether in ("O", "P") else ""
    ox = "" if n_o <= 0 else (";O" if n_o == 1 else f";O{n_o}")
    return f"{prefix}{c}:{db}{ox}"


# --------------------------------------------------------------------------
# Universal glycerophospholipid phosphate backbone diagnostics (neg mode)
# --------------------------------------------------------------------------
def _diag_ion(label: str, name: str, formula: str, positive: bool, *, generic_backbone: bool = False) -> dict:
    sign = "+" if positive else "-"
    counts = parse_formula(formula)
    return {
        "kind": "ion",
        "label": label,
        "name": name,
        "ion_type": "Phosphate backbone" if generic_backbone else "Headgroup ion",
        "formula": hill_formula(counts, sign),
        "theo_mz": ion_mz(counts, positive),
        "generic_backbone": generic_backbone,
    }


def _diag_nl(label: str, name: str, nl_formula: str, *, nl_extra: float = 0.0, ion_type: str = "Headgroup NL") -> dict:
    return {
        "kind": "nl",
        "label": label,
        "name": name,
        "ion_type": ion_type,
        "nl_formula": nl_formula,
        "nl_mass": (neutral_mass(nl_formula) if nl_formula else 0.0) + nl_extra,
        "generic_backbone": False,
    }


UNIVERSAL_PL_NEG = (
    _diag_ion("PO3-", "PO3- (Phosphate)", "PO3", False, generic_backbone=True),
    _diag_ion("H2PO4-", "H2PO4- (Phosphate)", "H2PO4", False, generic_backbone=True),
    _diag_ion("G3P-H2O", "G3P - H2O (Phosphate backbone)", "C3H6O5P", False, generic_backbone=True),
)

# Negative adduct loss mass to reach [M-CH3]- (PC/SM/LPC) or [M-H]- (Cer/MGDG/DGDG)
_NEG_ADDUCT_TO_M_MINUS_CH3 = {
    "[M+HCOO]-":   ("CH3+HCOO", neutral_mass("C2H4O2")),        # 60.02113
    "[M+CH3COO]-": ("CH3+CH3COO", neutral_mass("C3H6O2")),      # 74.03678
    "[M+Cl]-":     ("CH3Cl", neutral_mass("CH3Cl")),            # 49.99233
    "[M-CH3]-":    ("", 0.0),                                   # already demethylated
}
_NEG_ADDUCT_TO_M_MINUS_H = {
    "[M+HCOO]-":   ("HCOOH", neutral_mass("CH2O2")),            # 46.00548
    "[M+CH3COO]-": ("CH3COOH", neutral_mass("C2H4O2")),         # 60.02113
    "[M+Cl]-":     ("HCl", neutral_mass("HCl")),                # 35.97668
    "[M-H]-":      ("", 0.0),
}
_NEG_ADDUCT_TO_CHOLINE_LOSS = {
    "[M+HCOO]-":   ("Choline+HCOO", neutral_mass("C6H13NO2")),    # 131.09463
    "[M+CH3COO]-": ("Choline+CH3COO", neutral_mass("C7H15NO2")),  # 145.11028
    "[M+Cl]-":     ("Choline+Cl", neutral_mass("C5H12NCl")),      # 121.06583
    "[M-CH3]-":    ("Choline-CH3", neutral_mass("C4H9N")),        # 71.07350
}


def _pos_prec_tag(adduct: str) -> str:
    """Display prefix for positive precursor neutral losses (e.g. '[M+H', '[M+K', '[M+H-H2O')."""
    if adduct.endswith("]+"):
        return adduct[:-2]
    return "[M+H"


def _neg_prec_tag(adduct: str) -> str:
    """Display prefix for negative precursor neutral losses ('[M+Na-2H' or '[M-H')."""
    return "[M+Na-2H" if adduct == "[M+Na-2H]-" else "[M-H"


# --------------------------------------------------------------------------
# Class family mapping & capability check
# --------------------------------------------------------------------------
# Exact neutral amino-acid formulas (for all 22 ST-<AA> and 17 FA-<AA>/Tau conjugates)
_AA_FORMULAS: dict[str, tuple[str, str]] = {
    "Ala": ("Alanine", "C3H7NO2"),
    "Arg": ("Arginine", "C6H14N4O2"),
    "Asn": ("Asparagine", "C4H8N2O3"),
    "Asp": ("Aspartic acid", "C4H7NO4"),
    "Cit": ("Citrulline", "C6H13N3O3"),
    "Cys": ("Cysteine", "C3H7NO2S"),
    "Gln": ("Glutamine", "C5H10N2O3"),
    "Glu": ("Glutamic acid", "C5H9NO4"),
    "Gly": ("Glycine", "C2H5NO2"),
    "His": ("Histidine", "C6H9N3O2"),
    "Lys": ("Lysine", "C6H14N2O2"),
    "Met": ("Methionine", "C5H11NO2S"),
    "Orn": ("Ornithine", "C5H12N2O2"),
    "Phe": ("Phenylalanine", "C9H11NO2"),
    "Pro": ("Proline", "C5H9NO2"),
    "Ser": ("Serine", "C3H7NO3"),
    "Tau": ("Taurine", "C2H7NO3S"),
    "Thr": ("Threonine", "C4H9NO3"),
    "Trp": ("Tryptophan", "C11H12N2O2"),
    "Tyr": ("Tyrosine", "C9H11NO3"),
    "Val": ("Valine", "C5H11NO2"),
    "Xle": ("Leucine/Isoleucine", "C6H13NO2"),
}
_FA_AA_CLASSES = frozenset(
    f"FA-{aa}" for aa in ("Ala", "Arg", "Asn", "Gln", "Glu", "His", "Lys", "Met", "Phe", "Pro", "Ser", "Tau", "Thr", "Trp", "Tyr", "Val", "Xle")
)
_ST_AA_CLASSES = frozenset(f"ST-{aa}" for aa in _AA_FORMULAS)

# Classes with defined diagnostic and/or tail fragment rules
SUPPORTED_CLASSES = frozenset({
    # Glycerophospholipids (diacyl, lyso, ether, head variants)
    "PC", "PC-lyso", "PC-ether", "PC-ether-lyso",
    "PE", "PE-lyso", "PE-ether", "PE-ether-lyso", "PE-me", "PE-me2", "PE-nacyl", "PE-nacyl-lyso", "PE-nacyl-lyso2",
    "PE-ether-nacyl", "PE-ether-nacyl-lyso", "PE-Hex", "PE-Hex-ether",
    "PG", "PG-lyso", "PG-ether", "PG-ether-lyso", "PG-phos",
    "PI", "PI-lyso", "PI-ether", "PI-ether-lyso", "PI-phos", "PI-phos2", "PI-phos3",
    "PI-Hex", "PI-Hex-lyso", "PI-Hex2", "PI-Hex2-lyso", "PI-Hex3", "PI-Hex3-lyso",
    "PI-Hex4", "PI-Hex4-lyso", "PI-Hex5", "PI-Hex5-lyso", "PI-Hex6", "PI-Hex6-lyso",
    "PI-Hex2-oacyl", "PI-Hex2-oacyl2",
    "PS", "PS-lyso", "PS-ether", "PS-ether-lyso", "PS-nacyl", "PS-nacyl-lyso",
    "PA", "PA-lyso", "PA-ether", "PA-ether-lyso", "PA-OMe", "PA-OEt", "PA-phos", "PA-Hex", "PA-Hex-lyso", "PA-Hex-ac",
    "PT", "PnC", "PnE", "CDP-DAG", "CPA",
    "CL", "CL-lyso", "CL-lyso2",
    "BMP", "BMP-oacyl",
    # Neutral glycerolipids
    "TG", "TG-ether", "TG-oacyl", "TG-oacyl2", "DG", "DG-ether", "MG", "MG-ether",
    # Glycoglycerolipids
    "DG-Hex", "DG-Hex-ether", "MG-Hex", "DG-Hex-sulf-ether",
    "DG-Hex2", "DG-Hex2-ether", "MG-Hex2",
    "DG-sq", "MG-sq", "MG-sq-ether",
    "DG-HexA", "DG-HexA-oacyl",
    # Betaine lipids
    "DGTS", "DGTS-lyso", "DGTA", "DGCC", "DGCC-lyso",
    # Sphingolipids & sulfonolipids
    "SM", "SM-lyso", "SM-oacyl", "SL",
    "Cer", "Cer-Hex", "Cer-Hex2", "Cer-Hex-sulf", "Cer-phos", "Cer-phos-etn",
    "Cer-Ins-phos", "Cer-Hex-Ins-phos", "Cer-Hex-Ins2-phos2", "Cer-Hex2-NeuAc", "Cer-oacyl", "Cer-oacyl2", "Cer-Hex-oacyl",
    "SPB", "SPB-phos",
    # Sterols, bile acids & ST-amino acid conjugates
    "ST-oacyl", "ST-oacyl2", "ST", "ST-sulf", "ST-Hex", "ST-Gly-sulf", "ST-Tau-sulf",
    *_ST_AA_CLASSES,
    # Fatty acyls, acyl conjugates, prenols, waxes
    "CoA", "AMP", "VAE", "CAR", "FAHFA", "FA", "FA-amide", "FA-etn",
    "FA-Gly-oacyl", "FA-GlySer-oacyl", "FA-Orn-oacyl",
    "FA-GSH", "FA-SCys", "FA-SCysGly",
    *_FA_AA_CLASSES,
    "WE", "CoQ",
})

SPHINGO_CLASSES = frozenset({
    "SM", "SM-lyso", "SM-oacyl",
    "Cer", "Cer-Hex", "Cer-Hex2", "Cer-Hex-sulf", "Cer-phos", "Cer-phos-etn",
    "Cer-Ins-phos", "Cer-Hex-Ins-phos", "Cer-Hex-Ins2-phos2", "Cer-Hex2-NeuAc", "Cer-oacyl", "Cer-oacyl2", "Cer-Hex-oacyl",
    "SPB", "SPB-phos",
})

GLYCEROPHOSPHO_BASES = frozenset({"PC", "PE", "PG", "PI", "PS", "PA", "PT", "PnC", "PnE", "CDP", "CPA", "CL", "BMP"})


def has_rules(lipid: dict | None) -> bool:
    """True when the normalized lipid belongs to a class covered by diagnostic/tail rules."""
    if not lipid or lipid.get("status") != "ok":
        return False
    cf = lipid.get("class_full") or ""
    if cf in SUPPORTED_CLASSES:
        return True
    # Also support multi-hexose/ganglioside Cer-Hex* classes via Cer-Hex/NeuAc rules
    if cf.startswith("Cer-Hex"):
        return True
    return False


def theoretical_neutral_mass(lipid: dict | None) -> float | None:
    """Exact neutral monoisotopic mass from LIPID+ class_head_mass + sum(C, DB, O) (works even without 2D templates)."""
    if not lipid or lipid.get("status") != "ok":
        return None
    cf = lipid.get("class_full") or ""
    sm = (lipid.get("meta") or {}).get("sum") or {}
    if "C" not in sm or "DB" not in sm:
        return None
    head = (load_vocab().get("class_head_mass") or {}).get(cf)
    if head is None:
        if cf == "CoQ":
            head = -4.0 * ATOMIC["H"]
        else:
            return None
    c, db, o = int(sm["C"]), int(sm["DB"]), int(sm.get("O", 0))
    return head + c * _CH2 - db * _H2 + o * _O


def theoretical_precursor_mz(lipid: dict | None, adduct: str) -> float | None:
    """Theoretical m/z for a normalized lipid + adduct without requiring a 2D structure."""
    nm = theoretical_neutral_mass(lipid)
    shift = ADDUCT_SHIFTS.get(adduct)
    if nm is None or shift is None:
        return None
    return nm + shift


# --------------------------------------------------------------------------
# Input lipid parsing helpers
# --------------------------------------------------------------------------
def _parse_input_context(lipid: dict) -> dict:
    """Extract normalized class, modifiers, ether kind, oxidation state, sum composition, and input chains."""
    cf = lipid.get("class_full") or ""
    parts = cf.split("-")
    base = parts[0]
    mods = set(parts[1:])
    meta = lipid.get("meta") or {}
    sm = meta.get("sum") or {}
    raw_chains = meta.get("chains") or []
    is_sphingo = cf in SPHINGO_CLASSES or cf.startswith("Cer-Hex")
    is_ether = "ether" in mods
    is_lyso = ("lyso" in mods or "lyso2" in mods or cf in (
        "MG", "MG-Hex", "MG-Hex2", "MG-sq", "MG-sq-ether", "MG-ether",
        "CAR", "CoA", "AMP", "VAE", "CPA", "FA", "FA-amide", "FA-etn", "FA-GSH", "FA-SCys", "FA-SCysGly",
        "SPB", "SPB-phos",
    ) or cf in _FA_AA_CLASSES)

    # Determine specific ether kind ("O", "P", or "both" when unspecified)
    ether_kind = ""
    if is_ether:
        el = meta.get("ether_linkage") or ""
        chain_ethers = {c.get("ether") for c in raw_chains if c.get("ether") in ("O", "P")}
        if el in ("O", "P"):
            ether_kind = el
        elif len(chain_ethers) == 1:
            ether_kind = next(iter(chain_ethers))
        else:
            ether_kind = "both"

    # Determine oxidation state for non-sphingolipid/non-FAHFA/non-sterol classes
    sum_o = int(sm.get("O", 0)) if sm else 0
    is_oxidized = (not is_sphingo) and base not in ("FAHFA", "ST", "CoQ") and sum_o > 0

    # Parse input chains into structured keys
    # Acyl: ("acyl", C, DB, n_o)
    # Ether: ("O", C, DB, 0) or ("P", C, DB_display, 0)
    # Sphingoid LCB: ("m"|"d"|"t", C, DB)
    # FAHFA HFA: ("hfa", C, DB, 1)
    input_acyl: set[tuple[int, int, int]] = set()
    input_ether: set[tuple[str, int, int]] = set()
    input_lcb: set[tuple[str, int, int]] = set()
    input_hfa: set[tuple[int, int]] = set()
    lcb_o_counts: set[int] = {2}  # default dihydroxy (d)
    sphingo_max_acyl_o = 0
    sterol_c: int | None = None
    sterol_db: int | None = None

    if is_sphingo:
        # Identify sphingoid base(s) by OH>=2 / O>=2 (or single chain for SPB/LSM, or 1-OH chain for 1-deoxy sum_o==1)
        lcb_indices = set()
        if cf in ("SPB", "SPB-phos", "SM-lyso"):
            lcb_indices = set(range(len(raw_chains)))
        else:
            for idx, ch in enumerate(raw_chains):
                toks = ch.get("toks") or {}
                oh = toks.get("OH", 0) + toks.get("O", 0)
                if oh >= 2:
                    lcb_indices.add(idx)
            # 1-deoxy sphingolipids (sum_o == 1, e.g. Cer 18:1;O/16:0): the single OH==1 chain is the m-LCB
            if not lcb_indices and raw_chains and sum_o == 1:
                one_oh = [
                    idx for idx, ch in enumerate(raw_chains)
                    if ((ch.get("toks") or {}).get("OH", 0) + (ch.get("toks") or {}).get("O", 0)) == 1
                ]
                if len(one_oh) == 1:
                    lcb_indices.add(one_oh[0])
        for idx, ch in enumerate(raw_chains):
            c, db = int(ch["C"]), int(ch["DB"])
            toks = ch.get("toks") or {}
            n_o = toks.get("OH", 0) + toks.get("O", 0) + toks.get("oxo", 0) + toks.get("Ep", 0) + 2 * toks.get("OOH", 0)
            if idx in lcb_indices:
                kind = "t" if n_o >= 3 else ("m" if n_o == 1 else "d")
                input_lcb.add((kind, c, db))
            else:
                input_acyl.add((c, db, n_o))

        if input_lcb:
            lcb_o_counts = {3 if k == "t" else (1 if k == "m" else 2) for k, _, _ in input_lcb}
        elif sum_o == 1:
            lcb_o_counts = {1}
        elif sum_o >= 3:
            # Single-chain SPB/LSM carry all oxygens on the LCB (t); multi-chain sum-level O>=3
            # can be either phytoceramide (t-LCB + FA) or hydroxy-acyl ceramide (d-LCB + FA;O, e.g. Cer-AS)
            lcb_o_counts = {3} if cf in ("SPB", "SPB-phos", "SM-lyso") else {2, 3}
        else:
            lcb_o_counts = {2}

        if cf not in ("SPB", "SPB-phos", "SM-lyso"):
            rem_o = max(0, sum_o - min(lcb_o_counts)) if sum_o > 0 else 0
            explicit_acyl_o = max((no for _, _, no in input_acyl), default=0)
            sphingo_max_acyl_o = max(rem_o, explicit_acyl_o)
    elif cf in ("FAHFA", "FA-Gly-oacyl", "FA-GlySer-oacyl", "FA-Orn-oacyl"):
        for ch in raw_chains:
            c, db = int(ch["C"]), int(ch["DB"])
            toks = ch.get("toks") or {}
            n_o = toks.get("OH", 0) + toks.get("O", 0)
            if n_o >= 1:
                input_hfa.add((c, db))
            else:
                input_acyl.add((c, db, 0))
    elif cf == "ST-oacyl":
        # ST-oacyl chains: [sterol (C27:1;OH), fatty acyl (C18:1)]
        for ch in raw_chains:
            c, db = int(ch["C"]), int(ch["DB"])
            toks = ch.get("toks") or {}
            if not toks and not (c == 27 and db == 1):
                input_acyl.add((c, db, 0))
            else:
                sterol_c, sterol_db = c, db
        if len(raw_chains) == 2 and not input_acyl:
            # Edge case: e.g. CE 27:1 (pick the chain without sterol OH)
            acyl_ch = next((ch for ch in raw_chains if not (ch.get("toks") or {})), raw_chains[0])
            input_acyl.add((int(acyl_ch["C"]), int(acyl_ch["DB"]), 0))
            other_ch = next((ch for ch in raw_chains if ch is not acyl_ch), None)
            if other_ch is not None:
                sterol_c, sterol_db = int(other_ch["C"]), int(other_ch["DB"])
    else:
        for ch in raw_chains:
            c, db = int(ch["C"]), int(ch["DB"])
            eth = ch.get("ether") or ""
            toks = ch.get("toks") or {}
            n_o = toks.get("OH", 0) + toks.get("O", 0) + toks.get("oxo", 0) + toks.get("Ep", 0) + 2 * toks.get("OOH", 0)
            if eth == "P":
                # normalize() includes the vinyl DB inside ch["DB"]; display DB = db - 1
                input_ether.add(("P", c, max(0, db - 1)))
            elif eth == "O":
                input_ether.add(("O", c, db))
            else:
                input_acyl.add((c, db, n_o))
        # When sum_o > 0 at L2 with unassigned oxygen (e.g. PC 16:0_18:1;O -> sum O=1, chain toks={}),
        # both chains could carry the oxygen, so include (c, db, sum_o) as oxidized input candidates too
        if is_oxidized and raw_chains and not any(no > 0 for _, _, no in input_acyl):
            for c, db, _ in list(input_acyl):
                input_acyl.add((c, db, sum_o))

    num_chains = (load_vocab().get("class_to_numchain") or {}).get(cf, 2)
    return {
        "cf": cf,
        "base": base,
        "mods": mods,
        "is_sphingo": is_sphingo,
        "is_ether": is_ether,
        "ether_kind": ether_kind,
        "is_lyso": is_lyso,
        "is_oxidized": is_oxidized,
        "sum_c": int(sm["C"]) if "C" in sm else None,
        "sum_db": int(sm["DB"]) if "DB" in sm else None,
        "sum_o": sum_o,
        "num_chains": num_chains,
        "has_explicit_chains": bool(raw_chains),
        "input_acyl": input_acyl,
        "input_ether": input_ether,
        "input_lcb": input_lcb,
        "input_hfa": input_hfa,
        "lcb_o_count": max(lcb_o_counts),
        "lcb_o_counts": lcb_o_counts,
        "sphingo_max_acyl_o": sphingo_max_acyl_o,
        "sterol_c": sterol_c,
        "sterol_db": sterol_db,
    }


# --------------------------------------------------------------------------
# Diagnostic rules per (class, polarity, adduct)
# --------------------------------------------------------------------------
def _diagnostic_rules(ctx: dict, positive: bool, adduct: str) -> list[dict]:
    cf, base, mods = ctx["cf"], ctx["base"], ctx["mods"]
    is_lyso = ctx["is_lyso"]
    ptag = _pos_prec_tag(adduct)
    ntag = _neg_prec_tag(adduct)
    rules: list[dict] = []

    # ---- PC / LPC / PC-ether / PC-ether-lyso
    if base == "PC":
        if positive:
            if adduct == "[M+Na]+":
                rules += [
                    _diag_ion("PC+Na head", "Cyclo-1,2-ethanediol phosphate + Na", "C2H5O4NaP", True),
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_nl("-TMA", "[M+Na - N(CH3)3]+", "C3H9N"),
                    _diag_nl("-PC head", "[M+Na - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-NaPC", "[M+Na - Na-Phosphocholine]+", "C5H13NO4PNa"),
                ]
            elif adduct == "[M+K]+":
                rules += [
                    _diag_ion("PC+K head", "Cyclo-1,2-ethanediol phosphate + K", "C2H5O4KP", True),
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_ion("Choline", "Choline ion", "C5H14NO", True),
                    _diag_ion("Choline-H2O", "Dehydrocholine ion", "C5H12N", True),
                    _diag_nl("-TMA", "[M+K - N(CH3)3]+", "C3H9N"),
                    _diag_nl("-PC head", "[M+K - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-KPC", "[M+K - K-Phosphocholine]+", "C5H13NO4PK"),
                ]
                if is_lyso:
                    rules += [
                        _diag_ion("GPC+K", "Glycerophosphocholine + K", "C8H20NO6KP", True),
                        _diag_ion("GPC-H2O+K", "Glycerophosphocholine - H2O + K", "C8H18NO5KP", True),
                        _diag_ion("C2H6O4P+", "Cyclic ethylene phosphate", "C2H6O4P", True),
                    ]
            elif adduct == "[M+2Na-H]+":
                rules += [
                    _diag_ion("PC+Na head", "Cyclo-1,2-ethanediol phosphate + Na", "C2H5O4NaP", True),
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_ion("Choline", "Choline ion", "C5H14NO", True),
                    _diag_ion("Choline-H2O", "Dehydrocholine ion", "C5H12N", True),
                    _diag_ion("PC+2Na-H", "Phosphocholine + 2Na - H", "C5H13NNa2O4P", True),
                    _diag_ion("PC+H2O+2Na-H", "Choline + Na2HPO4 [C5H15NNa2O5P]+", "C5H15NNa2O5P", True),
                    _diag_ion("PC+2H2O+2Na-H", "Choline + Na2HPO4 + H2O [C5H17NNa2O6P]+", "C5H17NNa2O6P", True),
                    _diag_nl("-TMA", "[M+2Na-H - N(CH3)3]+", "C3H9N"),
                    _diag_nl("-Choline", "[M+2Na-H - Choline]+", "C5H13NO"),
                    _diag_nl("-PC head", "[M+2Na-H - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-NaPC", "[M+2Na-H - Na-Phosphocholine]+", "C5H13NO4PNa"),
                    _diag_nl("-Na2PC", "[M+2Na-H - Na2-Phosphocholine]+", "C5H12NO4PNa2"),
                ]
                if is_lyso:
                    rules += [
                        _diag_ion("GPC+2Na-H", "Glycerophosphocholine + 2Na - H", "C8H19NNa2O6P", True),
                        _diag_ion("GPC-H2O+2Na-H", "Glycerophosphocholine - H2O + 2Na - H", "C8H17NNa2O5P", True),
                        _diag_ion("GPC-TMA+2Na-H", "Glycerophosphocholine - TMA + 2Na - H", "C5H10Na2O6P", True),
                    ]
            elif adduct in ("[M+H-H2O]+", "[M+H-2H2O]+"):
                rules += [
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_ion("Choline", "Choline ion", "C5H14NO", True),
                    _diag_ion("Choline-H2O", "Dehydrocholine ion", "C5H12N", True),
                    _diag_ion("C2H6O4P+", "Cyclic ethylene phosphate", "C2H6O4P", True),
                    _diag_nl("-PC head", f"{ptag} - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-TMA", f"{ptag} - N(CH3)3]+", "C3H9N"),
                ]
                if is_lyso and adduct == "[M+H-H2O]+":
                    rules += [
                        _diag_ion("GPC-H2O", "Glycerophosphocholine - H2O [GPC-H2O+H]+", "C8H19NO5P", True),
                        _diag_ion("GPC-TMA-H2O", "Glycerophosphocholine - TMA - H2O", "C5H10O5P", True),
                        _diag_ion("GPC-TMA-2H2O", "Glycerophosphocholine - TMA - 2H2O", "C5H8O4P", True),
                    ]
            elif adduct == "[M+C3H10N]+":
                rules += [
                    _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_ion("Choline", "Choline ion", "C5H14NO", True),
                    _diag_ion("Choline-H2O", "Dehydrocholine ion", "C5H12N", True),
                    _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                    _diag_nl("-PC head", "[M+C3H10N - Phosphocholine]+", "C5H14NO4P"),
                ]
            else:  # [M+H]+ (or [M+NH4]+/[M]+ fallback)
                rules += [
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_ion("Choline", "Choline ion", "C5H14NO", True),
                    _diag_ion("Choline-H2O", "Dehydrocholine ion", "C5H12N", True),
                    _diag_ion("C2H6O4P+", "Cyclic ethylene phosphate", "C2H6O4P", True),
                    _diag_nl("-PC head", f"{ptag} - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-TMA", f"{ptag} - N(CH3)3]+", "C3H9N"),
                ]
                if is_lyso:
                    rules += [
                        _diag_ion("GPC+H", "Glycerophosphocholine [GPC+H]+", "C8H21NO6P", True),
                        _diag_ion("GPC-H2O", "Glycerophosphocholine - H2O [GPC-H2O+H]+", "C8H19NO5P", True),
                        _diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"),
                    ]
        else:
            rules += [
                _diag_ion("PC-CH3", "Phosphocholine - CH3", "C4H11NO4P", False),
                _diag_ion("GPC-CH3-H2O", "Glycerophosphocholine - CH3 - H2O", "C7H15NO5P", False),
                _diag_ion("GPC-CH3", "Glycerophosphocholine - CH3", "C7H17NO6P", False),
                _diag_ion("C2H4O4P-", "Cyclic ethylene phosphate", "C2H4O4P", False),
                *UNIVERSAL_PL_NEG,
            ]
            if adduct in _NEG_ADDUCT_TO_M_MINUS_CH3:
                tag, nl_m = _NEG_ADDUCT_TO_M_MINUS_CH3[adduct]
                if nl_m > 0:
                    rules.append(_diag_nl("[M-CH3]-", f"[M - CH3]- (loss of {tag})", "", nl_extra=nl_m))
            if adduct in _NEG_ADDUCT_TO_CHOLINE_LOSS:
                tag, nl_m = _NEG_ADDUCT_TO_CHOLINE_LOSS[adduct]
                rules.append(_diag_nl("-Choline", f"Loss of {tag}", "", nl_extra=nl_m))

    # ---- PE / LPE / PE-ether / PE-me (MMPE) / PE-me2 (DMPE) / PE-nacyl (NAPE)
    elif base == "PE":
        if "me" in mods:
            if positive:
                rules += [
                    _diag_ion("MMPE head", "Phospho-N-methylethanolamine", "C3H11NO4P", True),
                    _diag_nl("-MMPE head", f"{ptag} - Phospho-N-methylethanolamine]+", "C3H10NO4P"),
                ]
            else:
                rules += [
                    _diag_ion("MMPE-P", "N-methylethanolamine phosphate", "C3H9NO4P", False),
                    _diag_ion("G-MMPE-H2O", "Glycerophospho-N-methylethanolamine - H2O", "C6H13NO5P", False),
                    *UNIVERSAL_PL_NEG,
                ]
        elif "me2" in mods:
            if positive:
                rules += [
                    _diag_ion("DMPE head", "Phospho-N,N-dimethylethanolamine", "C4H13NO4P", True),
                    _diag_nl("-DMPE head", f"{ptag} - Phospho-N,N-dimethylethanolamine]+", "C4H12NO4P"),
                ]
            else:
                rules += [
                    _diag_ion("DMPE-P", "N,N-dimethylethanolamine phosphate", "C4H11NO4P", False),
                    _diag_ion("G-DMPE-H2O", "Glycerophospho-N,N-dimethylethanolamine - H2O", "C7H15NO5P", False),
                    *UNIVERSAL_PL_NEG,
                ]
        else:
            if positive:
                if adduct == "[M+Na]+":
                    rules += [
                        _diag_ion("PE+Na head", "Phosphoethanolamine + Na", "C2H8NO4NaP", True),
                        _diag_ion("PE head", "Phosphoethanolamine headgroup", "C2H9NO4P", True),
                        _diag_nl("-C2H5N", "[M+Na - Aziridine]+", "C2H5N"),
                        _diag_nl("-PE head", "[M+Na - Phosphoethanolamine]+", "C2H8NO4P"),
                        _diag_nl("-NaPE", "[M+Na - Na-Phosphoethanolamine]+", "C2H7NO4PNa"),
                    ]
                elif adduct == "[M+K]+":
                    rules += [
                        _diag_ion("PE+K head", "Phosphoethanolamine + K", "C2H8NO4KP", True),
                        _diag_ion("PE head", "Phosphoethanolamine headgroup", "C2H9NO4P", True),
                        _diag_nl("-C2H5N", "[M+K - Aziridine]+", "C2H5N"),
                        _diag_nl("-Ethanolamine", "[M+K - Ethanolamine]+", "C2H7NO"),
                        _diag_nl("-PE head", "[M+K - Phosphoethanolamine]+", "C2H8NO4P"),
                        _diag_nl("-KPE", "[M+K - K-Phosphoethanolamine]+", "C2H7NO4PK"),
                    ]
                elif adduct == "[M+2Na-H]+":
                    rules += [
                        _diag_ion("PE+2Na-H head", "Phosphoethanolamine + 2Na - H", "C2H7NNa2O4P", True),
                        _diag_ion("PE-H2O+2Na-H", "Phosphoethanolamine - H2O + 2Na - H", "C2H5NNa2O3P", True),
                        _diag_ion("PE+Na head", "Phosphoethanolamine + Na", "C2H8NO4NaP", True),
                        _diag_ion("PE head", "Phosphoethanolamine headgroup", "C2H9NO4P", True),
                        _diag_nl("-C2H5N", "[M+2Na-H - Aziridine]+", "C2H5N"),
                        _diag_nl("-Ethanolamine", "[M+2Na-H - Ethanolamine]+", "C2H7NO"),
                        _diag_nl("-PE head", "[M+2Na-H - Phosphoethanolamine]+", "C2H8NO4P"),
                        _diag_nl("-NaPE", "[M+2Na-H - Na-Phosphoethanolamine]+", "C2H7NO4PNa"),
                        _diag_nl("-Na2PE", "[M+2Na-H - Na2-Phosphoethanolamine]+", "C2H6NO4PNa2"),
                    ]
                else:
                    if adduct == "[M+C3H10N]+":
                        rules += [
                            _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                            _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                        ]
                    rules += [
                        _diag_ion("PE head", "Phosphoethanolamine headgroup", "C2H9NO4P", True),
                        _diag_nl("-PE head", f"{ptag} - Phosphoethanolamine]+", "C2H8NO4P"),
                    ]
                    if is_lyso:
                        if adduct not in ("[M+H-H2O]+", "[M+H-2H2O]+"):
                            rules.append(_diag_ion("GPE+H", "Glycerophosphoethanolamine [GPE+H]+", "C5H15NO6P", True))
                        rules.append(_diag_ion("GPE-H2O", "Glycerophosphoethanolamine - H2O", "C5H13NO5P", True))
            else:
                rules += [
                    _diag_ion("GPE-H2O", "Glycerophosphoethanolamine - H2O", "C5H11NO5P", False),
                    _diag_ion("EthP", "Ethanolamine phosphate", "C2H7NO4P", False),
                    _diag_ion("EthP-H2O", "Ethanolamine phosphate - H2O", "C2H5NO3P", False),
                    _diag_ion("GPE-H", "Glycerophosphoethanolamine", "C5H13NO6P", False),
                    *UNIVERSAL_PL_NEG,
                ]
                if adduct == "[M+Na-2H]-":
                    rules.append(_diag_ion("NaHPO4-", "Sodiated phosphate [NaHPO4]-", "HNaO4P", False, generic_backbone=True))

    # ---- PG / LPG / PG-ether / BMP / HBMP
    elif base in ("PG", "BMP"):
        if positive:
            if adduct == "[M+NH4]+":
                rules += [
                    _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                    _diag_nl("-NH3-G3P", "[M+NH4 - NH3 - Glycerol-3-P]+ ([DAG-H2O+H]+)", "C3H12NO6P"),
                    _diag_nl("-NH3-G3P+H2O", "[M+NH4 - NH3 - (G3P-H2O)]+ ([DAG+H]+)", "C3H10NO5P"),
                ]
            elif adduct == "[M+C3H10N]+":
                rules += [
                    _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                    _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                    _diag_nl("-C3H9N-G3P", "[M+C3H10N - C3H9N - Glycerol-3-P]+ ([DAG-H2O+H]+)", "C6H18NO6P"),
                ]
            elif adduct == "[M+Na]+":
                rules += [
                    _diag_ion("G3P+Na", "Glycerol-3-phosphate + Na", "C3H9O6NaP", True),
                    _diag_ion("G3P-H2O+Na", "Cyclic glycerophosphate + Na", "C3H7O5NaP", True),
                    _diag_nl("-Glycerol", "[M+Na - Glycerol]+", "C3H6O2"),
                    _diag_nl("-G3P", "[M+Na - Glycerol-3-P]+ ([DAG-H2O+Na]+)", "C3H9O6P"),
                    _diag_nl("-NaG3P", "[M+Na - Na-Glycerol-3-P]+ ([DAG-H2O+H]+)", "C3H8O6PNa"),
                ]
            elif adduct == "[M+K]+":
                rules += [
                    _diag_ion("G3P+K", "Glycerol-3-phosphate + K", "C3H9O6KP", True),
                    _diag_ion("G3P-H2O+K", "Cyclic glycerophosphate + K", "C3H7O5KP", True),
                    _diag_nl("-Glycerol", "[M+K - Glycerol]+", "C3H6O2"),
                    _diag_nl("-G3P", "[M+K - Glycerol-3-P]+ ([DAG-H2O+K]+)", "C3H9O6P"),
                    _diag_nl("-KG3P", "[M+K - K-Glycerol-3-P]+ ([DAG-H2O+H]+)", "C3H8O6PK"),
                ]
            elif adduct == "[M+2Na-H]+":
                rules += [
                    _diag_ion("G3P+2Na-H", "Glycerol-3-phosphate + 2Na - H", "C3H8Na2O6P", True),
                    _diag_ion("G3P-H2O+2Na-H", "Cyclic glycerophosphate + 2Na - H", "C3H6Na2O5P", True),
                    _diag_ion("G3P+Na", "Glycerol-3-phosphate + Na", "C3H9O6NaP", True),
                    _diag_ion("G3P-H2O+Na", "Cyclic glycerophosphate + Na", "C3H7O5NaP", True),
                    _diag_nl("-Glycerol", "[M+2Na-H - Glycerol]+", "C3H6O2"),
                    _diag_nl("-G3P", "[M+2Na-H - Glycerol-3-P]+", "C3H9O6P"),
                    _diag_nl("-NaG3P", "[M+2Na-H - Na-Glycerol-3-P]+ ([DAG-H2O+Na]+)", "C3H8O6PNa"),
                    _diag_nl("-Na2G3P", "[M+2Na-H - Na2-Glycerol-3-P]+ ([DAG-H2O+H]+)", "C3H7O6PNa2"),
                ]
            else:
                rules += [
                    _diag_nl("-G3P", f"{ptag} - Glycerol-3-P]+ ([DAG-H2O+H]+)", "C3H9O6P"),
                ]
        else:
            rules += [
                _diag_ion("GPG-H", "Glycerophosphoglycerol", "C6H14O8P", False),
                _diag_ion("GPG-H2O", "Glycerophosphoglycerol - H2O", "C6H12O7P", False),
                _diag_ion("GPG-2H2O", "Glycerophosphoglycerol - 2H2O", "C6H10O6P", False),
                _diag_ion("G3P", "Glycerol-3-phosphate", "C3H8O6P", False),
                _diag_nl("-Glycerol", f"{ntag} - Glycerol]-", "C3H6O2"),
                *UNIVERSAL_PL_NEG,
            ]
            if adduct == "[M+Na-2H]-":
                rules += [
                    _diag_ion("GPG-2H+Na", "Sodiated glycerophosphoglycerol", "C6H13NaO8P", False),
                    _diag_ion("G3P-2H+Na", "Sodiated glycerol-3-phosphate", "C3H7NaO6P", False),
                    _diag_ion("NaHPO4-", "Sodiated phosphate [NaHPO4]-", "HNaO4P", False, generic_backbone=True),
                    _diag_nl("-NaGlycerol", "[M+Na-2H - Na-Glycerol]- ([PA-H]-)", "C3H5O2Na"),
                ]
            if "phos" in mods:
                rules += [
                    _diag_ion("HP2O6-", "Pyrophosphate [HP2O6]-", "HO6P2", False, generic_backbone=True),
                    _diag_nl("-HPO3", f"{ntag} - HPO3]-", "HPO3"),
                    _diag_nl("-H3PO4", f"{ntag} - H3PO4]-", "H3PO4"),
                ]

    # ---- PI / LPI / PI-ether / PIP / PIP2 / PIP3
    elif base == "PI":
        if positive:
            if adduct == "[M+NH4]+":
                rules += [
                    _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                    _diag_nl("-NH3-InsP", "[M+NH4 - NH3 - Inositol-P]+", "C6H16NO9P"),
                ]
            elif adduct == "[M+C3H10N]+":
                rules += [
                    _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                    _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                    _diag_nl("-C3H9N-InsP", "[M+C3H10N - C3H9N - Inositol-P]+", "C9H22NO9P"),
                ]
            elif adduct == "[M+Na]+":
                rules += [
                    _diag_ion("InsP+Na", "Inositol phosphate + Na", "C6H13O9NaP", True),
                    _diag_ion("InsP-H2O+Na", "Cyclic inositol phosphate + Na", "C6H11O8NaP", True),
                    _diag_ion("Ins+Na", "Inositol + Na", "C6H12O6Na", True),
                    _diag_nl("-Inositol", "[M+Na - Inositol]+", "C6H10O5"),
                    _diag_nl("-InsP", "[M+Na - Inositol-P]+ ([DAG-H2O+Na]+)", "C6H13O9P"),
                    _diag_nl("-NaInsP", "[M+Na - Na-Inositol-P]+ ([DAG-H2O+H]+)", "C6H12O9PNa"),
                ]
            elif adduct == "[M+K]+":
                rules += [
                    _diag_ion("InsP+K", "Inositol phosphate + K", "C6H13O9KP", True),
                    _diag_ion("InsP-H2O+K", "Cyclic inositol phosphate + K", "C6H11O8KP", True),
                    _diag_ion("Ins+K", "Inositol + K", "C6H12O6K", True),
                    _diag_nl("-Inositol", "[M+K - Inositol]+", "C6H10O5"),
                    _diag_nl("-InsP", "[M+K - Inositol-P]+ ([DAG-H2O+K]+)", "C6H13O9P"),
                    _diag_nl("-KInsP", "[M+K - K-Inositol-P]+ ([DAG-H2O+H]+)", "C6H12O9PK"),
                ]
            elif adduct == "[M+2Na-H]+":
                rules += [
                    _diag_ion("InsP+2Na-H", "Inositol phosphate + 2Na - H", "C6H12Na2O9P", True),
                    _diag_ion("InsP-H2O+2Na-H", "Cyclic inositol phosphate + 2Na - H", "C6H10Na2O8P", True),
                    _diag_ion("InsP+Na", "Inositol phosphate + Na", "C6H13O9NaP", True),
                    _diag_ion("InsP-H2O+Na", "Cyclic inositol phosphate + Na", "C6H11O8NaP", True),
                    _diag_ion("Ins+Na", "Inositol + Na", "C6H12O6Na", True),
                    _diag_nl("-Inositol", "[M+2Na-H - Inositol]+", "C6H10O5"),
                    _diag_nl("-InsP", "[M+2Na-H - Inositol-P]+", "C6H13O9P"),
                    _diag_nl("-NaInsP", "[M+2Na-H - Na-Inositol-P]+ ([DAG-H2O+Na]+)", "C6H12O9PNa"),
                    _diag_nl("-Na2InsP", "[M+2Na-H - Na2-Inositol-P]+ ([DAG-H2O+H]+)", "C6H11O9PNa2"),
                ]
            else:
                rules.append(_diag_nl("-InsP", f"{ptag} - Inositol-P]+", "C6H13O9P"))
        else:
            rules += [
                _diag_ion("InsP", "Cyclic inositol phosphate", "C6H10O8P", False),
                _diag_ion("InsP-H2O", "Inositol phosphate - H2O", "C6H8O7P", False),
                _diag_ion("InsP-2H2O", "Inositol phosphate - 2H2O", "C6H6O6P", False),
                _diag_ion("GPI-H2O", "Glycerophosphoinositol - H2O", "C9H16O10P", False),
                _diag_ion("GPI-2H2O", "Glycerophosphoinositol - 2H2O", "C9H14O9P", False),
                _diag_ion("GPI-H", "Glycerophosphoinositol", "C9H18O11P", False),
                _diag_nl("-Inositol", f"{ntag} - Inositol]-", "C6H10O5"),
                *UNIVERSAL_PL_NEG,
            ]
            if adduct == "[M+Na-2H]-":
                rules += [
                    _diag_ion("InsP-2H+Na", "Sodiated cyclic inositol phosphate", "C6H9NaO8P", False),
                    _diag_ion("GPI-2H+Na", "Sodiated glycerophosphoinositol", "C9H17NaO11P", False),
                    _diag_ion("NaHPO4-", "Sodiated phosphate [NaHPO4]-", "HNaO4P", False, generic_backbone=True),
                    _diag_nl("-NaInositol", "[M+Na-2H - Na-Inositol]- ([PA-H]-)", "C6H9O5Na"),
                ]
            if mods & {"phos", "phos2", "phos3"}:
                rules += [
                    _diag_ion("InsP2", "Inositol bisphosphate", "C6H11O11P2", False),
                    _diag_ion("InsP2-H2O", "Inositol bisphosphate - H2O", "C6H9O10P2", False),
                    _diag_nl("-HPO3", f"{ntag} - HPO3]-", "HPO3"),
                    _diag_nl("-H3PO4", f"{ntag} - H3PO4]-", "H3PO4"),
                ]
                if adduct == "[M+Na-2H]-":
                    rules.append(_diag_nl("-NaPO3", "[M+Na-2H - NaPO3]-", "NaO3P"))
            if mods & {"phos2", "phos3"}:
                rules.append(_diag_ion("InsP3", "Inositol trisphosphate", "C6H12O14P3", False))
            if any(m.startswith("Hex") for m in mods):
                rules += [
                    _diag_ion("Man-InsP", "Mannosyl-inositol phosphate [C12H20O13P]-", "C12H20O13P", False),
                    _diag_ion("Man-InsP-H2O", "Mannosyl-inositol phosphate - H2O [C12H18O12P]-", "C12H18O12P", False),
                    _diag_nl("-Hex", f"{ntag} - Hexose]-", "C6H10O5"),
                ]

    # ---- PS / LPS / PS-ether
    elif base == "PS":
        if positive:
            if adduct == "[M+Na]+":
                rules += [
                    _diag_ion("PS+Na head", "Phosphoserine + Na", "C3H8NO6NaP", True),
                    _diag_nl("-Serine", "[M+Na - Serine]+", "C3H5NO2"),
                    _diag_nl("-PS head", "[M+Na - Phosphoserine]+", "C3H8NO6P"),
                    _diag_nl("-NaPS", "[M+Na - Na-Phosphoserine]+", "C3H7NO6PNa"),
                ]
            elif adduct == "[M+K]+":
                rules += [
                    _diag_ion("PS+K head", "Phosphoserine + K", "C3H8NO6KP", True),
                    _diag_nl("-Serine", "[M+K - Serine]+", "C3H5NO2"),
                    _diag_nl("-PS head", "[M+K - Phosphoserine]+", "C3H8NO6P"),
                    _diag_nl("-KPS", "[M+K - K-Phosphoserine]+", "C3H7NO6PK"),
                ]
            elif adduct == "[M+2Na-H]+":
                rules += [
                    _diag_ion("PS+2Na-H head", "Phosphoserine + 2Na - H", "C3H7NNa2O6P", True),
                    _diag_ion("PS+Na head", "Phosphoserine + Na", "C3H8NO6NaP", True),
                    _diag_nl("-Serine", "[M+2Na-H - Serine]+", "C3H5NO2"),
                    _diag_nl("-NaSerine", "[M+2Na-H - Na-Serine]+ ([PA+Na]+)", "C3H4NO2Na"),
                    _diag_nl("-PS head", "[M+2Na-H - Phosphoserine]+", "C3H8NO6P"),
                    _diag_nl("-NaPS", "[M+2Na-H - Na-Phosphoserine]+ ([DAG-H2O+Na]+)", "C3H7NO6PNa"),
                    _diag_nl("-Na2PS", "[M+2Na-H - Na2-Phosphoserine]+ ([DAG-H2O+H]+)", "C3H6NO6PNa2"),
                ]
            else:
                rules.append(_diag_nl("-PS head", f"{ptag} - Phosphoserine]+", "C3H8NO6P"))
        else:
            rules += [
                _diag_nl("-Serine", f"{ntag} - Serine]-", "C3H5NO2"),
                _diag_ion("G3P", "Glycerol-3-phosphate", "C3H8O6P", False),
                *UNIVERSAL_PL_NEG,
            ]
            if adduct == "[M+Na-2H]-":
                rules += [
                    _diag_ion("NaHPO4-", "Sodiated phosphate [NaHPO4]-", "HNaO4P", False, generic_backbone=True),
                    _diag_nl("-NaSerine", "[M+Na-2H - Na-Serine]- ([PA-H]-)", "C3H4NO2Na"),
                ]

    # ---- PA / LPA / PA-ether / PMeOH (PA-OMe) / PEtOH (PA-OEt)
    elif base == "PA":
        if "OMe" in mods:
            if positive:
                rules.append(_diag_ion("PMeOH head", "Glycerophosphomethanol - H2O", "C4H10O5P", True))
                if adduct == "[M+NH4]+":
                    rules += [
                        _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                        _diag_nl("-NH3-PMeOH", "[M+NH4 - NH3 - Methylphosphate]+", "CH8NO4P"),
                    ]
                elif adduct == "[M+Na]+":
                    rules += [
                        _diag_nl("-PMeOH", "[M+Na - Methylphosphate]+ ([DAG-H2O+Na]+)", "CH5O4P"),
                        _diag_nl("-NaPMeOH", "[M+Na - Na-Methylphosphate]+ ([DAG-H2O+H]+)", "CH4O4PNa"),
                    ]
                elif adduct == "[M+K]+":
                    rules += [
                        _diag_nl("-PMeOH", "[M+K - Methylphosphate]+ ([DAG-H2O+K]+)", "CH5O4P"),
                        _diag_nl("-KPMeOH", "[M+K - K-Methylphosphate]+ ([DAG-H2O+H]+)", "CH4O4PK"),
                    ]
                elif adduct == "[M+2Na-H]+":
                    rules += [
                        _diag_nl("-PMeOH", "[M+2Na-H - Methylphosphate]+", "CH5O4P"),
                        _diag_nl("-NaPMeOH", "[M+2Na-H - Na-Methylphosphate]+ ([DAG-H2O+Na]+)", "CH4O4PNa"),
                        _diag_nl("-Na2PMeOH", "[M+2Na-H - Na2-Methylphosphate]+ ([DAG-H2O+H]+)", "CH3O4PNa2"),
                    ]
                else:
                    rules.append(_diag_nl("-PMeOH", f"{ptag} - Methylphosphate]+", "CH5O4P"))
            else:
                rules += [
                    _diag_ion("GPMeOH-H2O", "Glycerophosphomethanol - H2O", "C4H8O5P", False),
                    _diag_ion("MePO4", "Methylphosphate", "CH4O4P", False),
                    *UNIVERSAL_PL_NEG,
                ]
                if adduct == "[M+Na-2H]-":
                    rules.append(_diag_ion("NaHPO4-", "Sodiated phosphate [NaHPO4]-", "HNaO4P", False, generic_backbone=True))
        elif "OEt" in mods:
            if positive:
                rules.append(_diag_ion("PEtOH head", "Glycerophosphoethanol - H2O", "C5H12O5P", True))
                if adduct == "[M+NH4]+":
                    rules += [
                        _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                        _diag_nl("-NH3-PEtOH", "[M+NH4 - NH3 - Ethylphosphate]+", "C2H10NO4P"),
                    ]
                elif adduct == "[M+Na]+":
                    rules += [
                        _diag_nl("-PEtOH", "[M+Na - Ethylphosphate]+ ([DAG-H2O+Na]+)", "C2H7O4P"),
                        _diag_nl("-NaPEtOH", "[M+Na - Na-Ethylphosphate]+ ([DAG-H2O+H]+)", "C2H6O4PNa"),
                    ]
                elif adduct == "[M+K]+":
                    rules += [
                        _diag_nl("-PEtOH", "[M+K - Ethylphosphate]+ ([DAG-H2O+K]+)", "C2H7O4P"),
                        _diag_nl("-KPEtOH", "[M+K - K-Ethylphosphate]+ ([DAG-H2O+H]+)", "C2H6O4PK"),
                    ]
                elif adduct == "[M+2Na-H]+":
                    rules += [
                        _diag_nl("-PEtOH", "[M+2Na-H - Ethylphosphate]+", "C2H7O4P"),
                        _diag_nl("-NaPEtOH", "[M+2Na-H - Na-Ethylphosphate]+ ([DAG-H2O+Na]+)", "C2H6O4PNa"),
                        _diag_nl("-Na2PEtOH", "[M+2Na-H - Na2-Ethylphosphate]+ ([DAG-H2O+H]+)", "C2H5O4PNa2"),
                    ]
                else:
                    rules.append(_diag_nl("-PEtOH", f"{ptag} - Ethylphosphate]+", "C2H7O4P"))
            else:
                rules += [
                    _diag_ion("GPEtOH-H2O", "Glycerophosphoethanol - H2O", "C5H10O5P", False),
                    _diag_ion("EtPO4", "Ethylphosphate", "C2H6O4P", False),
                    *UNIVERSAL_PL_NEG,
                ]
                if adduct == "[M+Na-2H]-":
                    rules.append(_diag_ion("NaHPO4-", "Sodiated phosphate [NaHPO4]-", "HNaO4P", False, generic_backbone=True))
        else:
            if positive:
                if adduct == "[M+NH4]+":
                    rules += [
                        _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                        _diag_nl("-NH3-H3PO4", "[M+NH4 - NH3 - H3PO4]+", "H6NO4P"),
                    ]
                elif adduct == "[M+Na]+":
                    rules += [
                        _diag_ion("H3PO4+Na", "Phosphoric acid + Na", "H3O4NaP", True),
                        _diag_ion("G3P-H2O+Na", "Cyclic glycerophosphate + Na", "C3H7O5NaP", True),
                        _diag_nl("-H3PO4", "[M+Na - H3PO4]+ ([DAG-H2O+Na]+)", "H3PO4"),
                        _diag_nl("-NaH2PO4", "[M+Na - NaH2PO4]+ ([DAG-H2O+H]+)", "H2O4PNa"),
                    ]
                elif adduct == "[M+K]+":
                    rules += [
                        _diag_ion("H3PO4+K", "Phosphoric acid + K", "H3O4KP", True),
                        _diag_ion("G3P-H2O+K", "Cyclic glycerophosphate + K", "C3H7O5KP", True),
                        _diag_nl("-H3PO4", "[M+K - H3PO4]+ ([DAG-H2O+K]+)", "H3PO4"),
                        _diag_nl("-KH2PO4", "[M+K - KH2PO4]+ ([DAG-H2O+H]+)", "H2O4PK"),
                    ]
                elif adduct == "[M+2Na-H]+":
                    rules += [
                        _diag_ion("H3PO4+2Na-H", "Phosphoric acid + 2Na - H", "H2Na2O4P", True),
                        _diag_ion("H3PO4+Na", "Phosphoric acid + Na", "H3O4NaP", True),
                        _diag_ion("G3P-H2O+2Na-H", "Cyclic glycerophosphate + 2Na - H", "C3H6Na2O5P", True),
                        _diag_ion("G3P-H2O+Na", "Cyclic glycerophosphate + Na", "C3H7O5NaP", True),
                        _diag_nl("-H3PO4", "[M+2Na-H - H3PO4]+", "H3PO4"),
                        _diag_nl("-NaH2PO4", "[M+2Na-H - NaH2PO4]+ ([DAG-H2O+Na]+)", "H2O4PNa"),
                        _diag_nl("-Na2HPO4", "[M+2Na-H - Na2HPO4]+ ([DAG-H2O+H]+)", "HO4PNa2"),
                    ]
                else:
                    rules.append(_diag_nl("-H3PO4", f"{ptag} - H3PO4]+", "H3PO4"))
            else:
                rules += [
                    _diag_ion("G3P", "Glycerol-3-phosphate", "C3H8O6P", False),
                    *UNIVERSAL_PL_NEG,
                ]
                if adduct == "[M+Na-2H]-":
                    rules.append(_diag_ion("NaHPO4-", "Sodiated phosphate [NaHPO4]-", "HNaO4P", False, generic_backbone=True))
            if "phos" in mods:
                if positive:
                    rules += [
                        _diag_nl("-HPO3", f"{ptag} - HPO3]+", "HPO3"),
                        _diag_nl("-H4P2O7", f"{ptag} - Pyrophosphoric acid]+", "H4O7P2"),
                    ]
                else:
                    rules += [
                        _diag_ion("HP2O6-", "Pyrophosphate [HP2O6]-", "HO6P2", False, generic_backbone=True),
                        _diag_ion("H3P2O7-", "Dihydrogen pyrophosphate [H3P2O7]-", "H3O7P2", False),
                        _diag_nl("-HPO3", f"{ntag} - HPO3]-", "HPO3"),
                        _diag_nl("-H3PO4", f"{ntag} - H3PO4]-", "H3PO4"),
                    ]
            elif "Hex" in mods:
                if positive:
                    rules.append(_diag_nl("-Hex", f"{ptag} - Hexose]+", "C6H10O5"))
                else:
                    rules += [
                        _diag_ion("GlcP-H2O", "Cyclic hexose phosphate [C6H10O8P]-", "C6H10O8P", False),
                        _diag_nl("-Hex", f"{ntag} - Hexose]-", "C6H10O5"),
                    ]

    # ---- PT (Phosphatidylthreonine), PnC, PnE, CDP-DAG, CPA
    elif base == "PT":
        if positive:
            rules += [
                _diag_nl("-Threonine", f"{ptag} - Threonine]+", "C4H7NO2"),
                _diag_nl("-PT head", f"{ptag} - Phosphothreonine]+", "C4H10NO6P"),
            ]
        else:
            rules += [
                _diag_nl("-Threonine", f"{ntag} - Threonine]-", "C4H7NO2"),
                _diag_ion("G3P", "Glycerol-3-phosphate", "C3H8O6P", False),
                *UNIVERSAL_PL_NEG,
            ]
    elif base == "PnC":
        if positive:
            rules += [
                _diag_ion("PnC head", "Phosphonocholine headgroup [C5H15NO3P]+", "C5H15NO3P", True),
                _diag_ion("Choline-H2O", "Dehydrocholine ion [C5H12N]+", "C5H12N", True),
                _diag_nl("-TMA", f"{ptag} - N(CH3)3]+", "C3H9N"),
                _diag_nl("-PnC head", f"{ptag} - Phosphonocholine]+", "C5H14NO3P"),
            ]
        else:
            rules += [
                _diag_ion("PnC-CH3", "Phosphonocholine - CH3 [C4H11NO3P]-", "C4H11NO3P", False),
                *UNIVERSAL_PL_NEG,
            ]
    elif base == "PnE":
        if positive:
            rules += [
                _diag_ion("PnE head", "Phosphonoethanolamine headgroup [C2H9NO3P]+", "C2H9NO3P", True),
                _diag_nl("-PnE head", f"{ptag} - Phosphonoethanolamine]+", "C2H8NO3P"),
            ]
        else:
            rules += [
                _diag_ion("PnE-H", "2-Aminoethylphosphonate [C2H7NO3P]-", "C2H7NO3P", False),
                *UNIVERSAL_PL_NEG,
            ]
    elif cf == "CDP-DAG":
        if positive:
            rules += [
                _diag_ion("CMP+H", "Cytidine monophosphate [CMP+H]+", "C9H15N3O8P", True),
                _diag_ion("CDP+H", "Cytidine diphosphate [CDP+H]+", "C9H16N3O11P2", True),
                _diag_ion("Cytosine+H", "Cytosine [C4H6N3O]+", "C4H6N3O", True),
                _diag_nl("-CMP", f"{ptag} - CMP]+", "C9H14N3O8P"),
                _diag_nl("-CDP", f"{ptag} - CDP]+", "C9H15N3O11P2"),
            ]
        else:
            rules += [
                _diag_ion("CMP-H", "Cytidine monophosphate [CMP-H]-", "C9H13N3O8P", False),
                _diag_ion("CDP-H", "Cytidine diphosphate [CDP-H]-", "C9H14N3O11P2", False),
                _diag_ion("HP2O6-", "Pyrophosphate [HP2O6]-", "HO6P2", False, generic_backbone=True),
                *UNIVERSAL_PL_NEG,
            ]
    elif cf == "CPA":
        if not positive:
            rules += [*UNIVERSAL_PL_NEG]

    # ---- CL / MLCL / DLCL
    elif base == "CL":
        if not positive:
            rules += [
                _diag_ion("G3P", "Glycerol-3-phosphate", "C3H8O6P", False),
                *UNIVERSAL_PL_NEG,
            ]
            if adduct == "[M+Na-2H]-":
                rules.append(_diag_ion("NaHPO4-", "Sodiated phosphate [NaHPO4]-", "HNaO4P", False, generic_backbone=True))

    # ---- Glycoglycerolipids: MGDG, DGDG, SQDG, GlcADG
    elif cf in ("DG-Hex", "DG-Hex-ether", "MG-Hex"):
        if positive:
            if adduct == "[M+NH4]+":
                rules += [
                    _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                    _diag_nl("-NH3-Hex", "[M+NH4 - NH3 - Hexose]+", "C6H13NO5"),
                    _diag_nl("-NH3-Hex-H2O", "[M+NH4 - NH3 - Hexose - H2O]+", "C6H15NO6"),
                ]
            elif adduct == "[M+C3H10N]+":
                rules += [
                    _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                    _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                    _diag_nl("-C3H9N-Hex", "[M+C3H10N - C3H9N - Hexose]+", "C9H19NO5"),
                    _diag_nl("-C3H9N-Hex-H2O", "[M+C3H10N - C3H9N - Hexose - H2O]+", "C9H21NO6"),
                ]
            elif adduct == "[M+Na]+":
                rules.append(_diag_ion("Gly-Hex+Na", "Glycerol-hexose + Na", "C9H16O6Na", True))
            elif adduct == "[M+K]+":
                rules += [
                    _diag_ion("Gly-Hex+K", "Glycerol-hexose + K", "C9H16O6K", True),
                    _diag_ion("Hex+K", "Hexose + K", "C6H12O6K", True),
                    _diag_nl("-Hex", "[M+K - Hexose]+", "C6H10O5"),
                    _diag_nl("-Hex-H2O", "[M+K - Hexose - H2O]+", "C6H12O6"),
                    _diag_nl("-KHex", "[M+K - K-Hexose]+ ([DAG-H2O+H]+)", "C6H11O6K"),
                ]
            else:
                rules += [
                    _diag_nl("-Hex", f"{ptag} - Hexose]+", "C6H10O5"),
                    _diag_nl("-Hex-H2O", f"{ptag} - Hexose - H2O]+", "C6H12O6"),
                ]
        else:
            rules += [
                _diag_ion("Gly-Hex", "Glycerol-hexose", "C9H17O8", False),
                _diag_ion("Gly-Hex-H2O", "Glycerol-hexose - H2O", "C9H15O7", False),
            ]
            if adduct in _NEG_ADDUCT_TO_M_MINUS_H and _NEG_ADDUCT_TO_M_MINUS_H[adduct][1] > 0:
                tag, nl_m = _NEG_ADDUCT_TO_M_MINUS_H[adduct]
                rules.append(_diag_nl("[M-H]-", f"[M-H]- (loss of {tag})", "", nl_extra=nl_m))

    elif cf in ("DG-Hex2", "DG-Hex2-ether", "MG-Hex2"):
        if positive:
            if adduct == "[M+NH4]+":
                rules += [
                    _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                    _diag_nl("-NH3-Hex2", "[M+NH4 - NH3 - Dihexose]+", "C12H23NO10"),
                    _diag_nl("-NH3-Hex2-H2O", "[M+NH4 - NH3 - Dihexose - H2O]+", "C12H25NO11"),
                ]
            elif adduct == "[M+C3H10N]+":
                rules += [
                    _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                    _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                    _diag_nl("-C3H9N-Hex2", "[M+C3H10N - C3H9N - Dihexose]+", "C15H29NO10"),
                    _diag_nl("-C3H9N-Hex2-H2O", "[M+C3H10N - C3H9N - Dihexose - H2O]+", "C15H31NO11"),
                ]
            elif adduct == "[M+Na]+":
                rules += [
                    _diag_ion("Hex2+Na", "Dihexose + Na", "C12H22O11Na", True),
                    _diag_ion("Hex2-H2O+Na", "Dihexose - H2O + Na", "C12H20O10Na", True),
                    _diag_ion("Gly-Hex2-H2O+Na", "Glycerol-dihexose - H2O + Na", "C15H26O12Na", True),
                    _diag_ion("Gly-Hex2-2H2O+Na", "Glycerol-dihexose - 2H2O + Na", "C15H24O11Na", True),
                    _diag_ion("Hex+Na", "Hexose + Na", "C6H12O6Na", True),
                    _diag_nl("-Hex", "[M+Na - Hexose]+", "C6H10O5"),
                    _diag_nl("-Hex2", "[M+Na - Dihexose]+ ([DAG+Na]+)", "C12H20O10"),
                    _diag_nl("-Hex2-H2O", "[M+Na - Dihexose - H2O]+ ([DAG-H2O+Na]+)", "C12H22O11"),
                    _diag_nl("-NaHex2", "[M+Na - Na-Dihexose]+ ([DAG-H2O+H]+)", "C12H21O11Na"),
                ]
            elif adduct == "[M+K]+":
                rules += [
                    _diag_ion("Hex2+K", "Dihexose + K", "C12H22O11K", True),
                    _diag_ion("Hex2-H2O+K", "Dihexose - H2O + K", "C12H20O10K", True),
                    _diag_ion("Gly-Hex2-H2O+K", "Glycerol-dihexose - H2O + K", "C15H26O12K", True),
                    _diag_ion("Gly-Hex2-2H2O+K", "Glycerol-dihexose - 2H2O + K", "C15H24O11K", True),
                    _diag_ion("Hex+K", "Hexose + K", "C6H12O6K", True),
                    _diag_nl("-Hex", "[M+K - Hexose]+", "C6H10O5"),
                    _diag_nl("-Hex2", "[M+K - Dihexose]+ ([DAG+K]+)", "C12H20O10"),
                    _diag_nl("-Hex2-H2O", "[M+K - Dihexose - H2O]+ ([DAG-H2O+K]+)", "C12H22O11"),
                    _diag_nl("-KHex2", "[M+K - K-Dihexose]+ ([DAG-H2O+H]+)", "C12H21O11K"),
                ]
            else:
                rules += [
                    _diag_nl("-Hex2", f"{ptag} - Dihexose]+", "C12H20O10"),
                    _diag_nl("-Hex2-H2O", f"{ptag} - Dihexose - H2O]+", "C12H22O11"),
                ]
        else:
            rules += [
                _diag_ion("Gly-Hex2", "Glycerol-dihexose", "C15H27O13", False),
                _diag_ion("Gly-Hex2-H2O", "Glycerol-dihexose - H2O", "C15H25O12", False),
                _diag_ion("Gly-Hex2-2H2O", "Glycerol-dihexose - 2H2O", "C15H23O11", False),
            ]
            if adduct in _NEG_ADDUCT_TO_M_MINUS_H and _NEG_ADDUCT_TO_M_MINUS_H[adduct][1] > 0:
                tag, nl_m = _NEG_ADDUCT_TO_M_MINUS_H[adduct]
                rules.append(_diag_nl("[M-H]-", f"[M-H]- (loss of {tag})", "", nl_extra=nl_m))

    elif cf == "DG-Hex-sulf-ether":
        if positive:
            rules += [
                _diag_nl("-SO3", f"{ptag} - SO3]+", "O3S"),
                _diag_nl("-Hex-SO3", f"{ptag} - Hexose - SO3]+", "C6H10O8S"),
            ]
        else:
            rules += [
                _diag_ion("HSO4-", "Bisulfate [HSO4]-", "HO4S", False),
                _diag_ion("Hex-SO4", "Sulfated hexose [C6H9O8S]-", "C6H9O8S", False),
                _diag_ion("Hex-SO4+H2O", "Sulfated hexose + H2O [C6H11O9S]-", "C6H11O9S", False),
            ]

    elif cf in ("DG-sq", "MG-sq", "MG-sq-ether"):
        if positive:
            if adduct == "[M+NH4]+":
                rules += [
                    _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                    _diag_nl("-NH3-SQ", "[M+NH4 - NH3 - Sulfoquinovose]+", "C6H13NO7S"),
                    _diag_nl("-NH3-SQ-H2O", "[M+NH4 - NH3 - Sulfoquinovose - H2O]+", "C6H15NO8S"),
                ]
            elif adduct == "[M+C3H10N]+":
                rules += [
                    _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                    _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                ]
            else:
                rules.append(_diag_nl("-SQ", f"{ptag} - Sulfoquinovose]+", "C6H10O7S"))
        else:
            rules += [
                _diag_ion("SQ head", "Sulfoquinovose [C6H9O7S]-", "C6H9O7S", False),
                _diag_ion("HSO3-", "Bisulfite [HSO3]-", "HO3S", False),
            ]

    elif cf in ("DG-HexA", "DG-HexA-oacyl"):
        if positive:
            if adduct == "[M+NH4]+":
                rules += [
                    _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                    _diag_nl("-NH3-HexA", "[M+NH4 - NH3 - Hexuronic acid]+", "C6H11NO6"),
                    _diag_nl("-NH3-HexA-H2O", "[M+NH4 - NH3 - Hexuronic acid - H2O]+", "C6H13NO7"),
                ]
            elif adduct == "[M+C3H10N]+":
                rules += [
                    _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                    _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                ]
            else:
                rules.append(_diag_nl("-HexA", f"{ptag} - Hexuronic acid]+", "C6H8O6"))
        else:
            rules += [
                _diag_ion("GlcA", "Glucuronate [C6H9O7]-", "C6H9O7", False),
                _diag_ion("GlcA-H2O", "Glucuronate - H2O [C6H7O6]-", "C6H7O6", False),
                _diag_ion("Gly-GlcA-H2O", "Glycerol-glucuronate - H2O [C9H13O8]-", "C9H13O8", False),
            ]

    # ---- Betaine lipids: DGTS, DGTA, DGCC
    elif base in ("DGTS", "DGTA"):
        if positive:
            rules += [
                _diag_ion("DGTS+Gly", "Glyceryl-trimethylhomoserine [C10H22NO5]+", "C10H22NO5", True),
                _diag_ion("DGTS+Gly-H2O", "Glyceryl-trimethylhomoserine - H2O [C10H20NO4]+", "C10H20NO4", True),
                _diag_ion("DGTS head", "Trimethylhomoserine headgroup [C7H14NO2]+", "C7H14NO2", True),
                _diag_ion("TMA", "Trimethylamine radical cation [C3H9N]+.", "C3H9N", True),
                _diag_nl("-C6H13NO2", f"{ptag} - C6H13NO2]+", "C6H13NO2"),
                _diag_nl("-C5H11NO2", f"{ptag} - C5H11NO2]+", "C5H11NO2"),
            ]
            if adduct not in ("[M+H-H2O]+", "[M+H-2H2O]+"):
                rules.append(_diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"))
    elif base == "DGCC":
        if positive:
            rules += [
                _diag_ion("DGCC+Gly", "DGCC headgroup + glycerol [C10H22NO6]+", "C10H22NO6", True),
                _diag_ion("Choline", "Choline ion [C5H14NO]+", "C5H14NO", True),
                _diag_nl("-TMA", f"{ptag} - N(CH3)3]+", "C3H9N"),
            ]

    # ---- Neutral glycerolipids: TG, DG, MG
    elif base == "TG":
        if positive and adduct == "[M+NH4]+":
            rules.append(_diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"))
        elif positive and adduct == "[M+C3H10N]+":
            rules += [
                _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
            ]

    elif base in ("DG", "MG"):
        if positive and adduct == "[M+NH4]+":
            rules += [
                _diag_nl("-NH3", "[M+NH4 - NH3]+ ([M+H]+)", "NH3"),
                _diag_nl("-NH3-H2O", "[M+NH4 - NH3 - H2O]+", "H5NO"),
            ]
        elif positive and adduct == "[M+C3H10N]+":
            rules += [
                _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                _diag_nl("-C3H9N-H2O", "[M+C3H10N - C3H9N - H2O]+", "C3H11NO"),
            ]
        elif positive and adduct in ("[M+H]+", "[M+K]+"):
            rules.append(_diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"))

    # ---- SM / LSM
    elif base == "SM":
        if positive:
            if adduct == "[M+Na]+":
                rules += [
                    _diag_ion("PC+Na head", "Cyclo-1,2-ethanediol phosphate + Na", "C2H5O4NaP", True),
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_nl("-TMA", "[M+Na - N(CH3)3]+", "C3H9N"),
                    _diag_nl("-PC head", "[M+Na - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-NaPC", "[M+Na - Na-Phosphocholine]+", "C5H13NO4PNa"),
                ]
            elif adduct == "[M+K]+":
                rules += [
                    _diag_ion("PC+K head", "Cyclo-1,2-ethanediol phosphate + K", "C2H5O4KP", True),
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_ion("Choline", "Choline ion", "C5H14NO", True),
                    _diag_ion("Choline-H2O", "Dehydrocholine ion [C5H12N]+", "C5H12N", True),
                    _diag_nl("-TMA", "[M+K - N(CH3)3]+", "C3H9N"),
                    _diag_nl("-PC head", "[M+K - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-KPC", "[M+K - K-Phosphocholine]+", "C5H13NO4PK"),
                ]
            elif adduct == "[M+2Na-H]+":
                rules += [
                    _diag_ion("PC+Na head", "Cyclo-1,2-ethanediol phosphate + Na", "C2H5O4NaP", True),
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_ion("Choline", "Choline ion", "C5H14NO", True),
                    _diag_ion("Choline-H2O", "Dehydrocholine ion [C5H12N]+", "C5H12N", True),
                    _diag_ion("PC+2Na-H", "Phosphocholine + 2Na - H", "C5H13NNa2O4P", True),
                    _diag_ion("PC+H2O+2Na-H", "Choline + Na2HPO4 [C5H15NNa2O5P]+", "C5H15NNa2O5P", True),
                    _diag_ion("PC+2H2O+2Na-H", "Choline + Na2HPO4 + H2O [C5H17NNa2O6P]+", "C5H17NNa2O6P", True),
                    _diag_nl("-TMA", "[M+2Na-H - N(CH3)3]+", "C3H9N"),
                    _diag_nl("-Choline", "[M+2Na-H - Choline]+", "C5H13NO"),
                    _diag_nl("-PC head", "[M+2Na-H - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-NaPC", "[M+2Na-H - Na-Phosphocholine]+", "C5H13NO4PNa"),
                    _diag_nl("-Na2PC", "[M+2Na-H - Na2-Phosphocholine]+", "C5H12NO4PNa2"),
                ]
            elif adduct in ("[M+H-H2O]+", "[M+H-2H2O]+"):
                rules += [
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_ion("Choline", "Choline ion", "C5H14NO", True),
                    _diag_ion("Choline-H2O", "Dehydrocholine ion [C5H12N]+", "C5H12N", True),
                    _diag_ion("C2H6O4P+", "Cyclic ethylene phosphate", "C2H6O4P", True),
                    _diag_nl("-PC head", f"{ptag} - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-TMA", f"{ptag} - N(CH3)3]+", "C3H9N"),
                ]
                if adduct == "[M+H-H2O]+":
                    rules.append(_diag_nl("-PC-H2O", "[M+H-H2O - Phosphocholine - H2O]+", "C5H16NO5P"))
            else:
                rules += [
                    _diag_ion("PC head", "Phosphocholine headgroup", "C5H15NO4P", True),
                    _diag_ion("Choline-H2O", "Dehydrocholine ion [C5H12N]+", "C5H12N", True),
                    _diag_nl("-PC head", f"{ptag} - Phosphocholine]+", "C5H14NO4P"),
                    _diag_nl("-PC-H2O", f"{ptag} - Phosphocholine - H2O]+", "C5H16NO5P"),
                    _diag_nl("-TMA", f"{ptag} - N(CH3)3]+", "C3H9N"),
                ]
                if is_lyso:
                    rules.append(_diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"))
        else:
            rules += [
                _diag_ion("PC-CH3", "Phosphocholine - CH3", "C4H11NO4P", False),
                _diag_ion("C2H4O4P-", "Cyclic ethylene phosphate", "C2H4O4P", False),
                _diag_ion("PO3-", "PO3- (Phosphate)", "PO3", False, generic_backbone=True),
            ]
            if adduct in _NEG_ADDUCT_TO_M_MINUS_CH3:
                tag, nl_m = _NEG_ADDUCT_TO_M_MINUS_CH3[adduct]
                if nl_m > 0:
                    rules.append(_diag_nl("[M-CH3]-", f"[M - CH3]- (loss of {tag})", "", nl_extra=nl_m))

    # ---- Cer / HexCer / Hex2Cer / SHexCer / CerP / GM3 / Cer-phos-etn / IPC
    elif base == "Cer":
        if positive:
            if cf == "Cer" or cf == "Cer-oacyl":
                if adduct == "[M+H-H2O]+":
                    rules.append(_diag_nl("-H2O", "[M+H-H2O - H2O]+ ([M+H - 2H2O]+)", "H2O"))
                    if ctx["sum_o"] >= 3:
                        rules.append(_diag_nl("-2H2O", "[M+H-H2O - 2H2O]+ ([M+H - 3H2O]+)", "H4O2"))
                elif adduct == "[M+H-2H2O]+":
                    if ctx["sum_o"] >= 3:
                        rules.append(_diag_nl("-H2O", "[M+H-2H2O - H2O]+ ([M+H - 3H2O]+)", "H2O"))
                else:
                    rules.append(_diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"))
                    if ctx["sum_o"] >= 2:
                        rules.append(_diag_nl("-2H2O", f"{ptag} - 2H2O]+", "H4O2"))
            elif cf == "Cer-phos":
                if adduct != "[M+H-2H2O]+":
                    rules.append(_diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"))
                rules += [
                    _diag_nl("-HPO3", f"{ptag} - HPO3]+", "HPO3"),
                    _diag_nl("-H3PO4", f"{ptag} - H3PO4]+", "H3PO4"),
                    _diag_nl("-H3PO4-H2O", f"{ptag} - H3PO4 - H2O]+", "H5O5P"),
                ]
            elif cf == "Cer-phos-etn":
                if adduct == "[M+K]+":
                    rules += [
                        _diag_ion("PE+K head", "Phosphoethanolamine + K", "C2H8NO4KP", True),
                        _diag_ion("PE head", "Phosphoethanolamine headgroup", "C2H9NO4P", True),
                        _diag_nl("-PE head", "[M+K - Phosphoethanolamine]+", "C2H8NO4P"),
                        _diag_nl("-KPE", "[M+K - K-Phosphoethanolamine]+", "C2H7NO4PK"),
                    ]
                else:
                    rules += [
                        _diag_ion("PE head", "Phosphoethanolamine headgroup", "C2H9NO4P", True),
                        _diag_nl("-PE head", f"{ptag} - Phosphoethanolamine]+", "C2H8NO4P"),
                    ]
            elif cf == "Cer-Hex-sulf":
                rules += [
                    _diag_nl("-SO3", f"{ptag} - SO3]+", "O3S"),
                    _diag_nl("-H2SO4", f"{ptag} - H2SO4]+", "H2O4S"),
                    _diag_nl("-Hex-SO3", f"{ptag} - Hexose - SO3]+", "C6H10O8S"),
                    _diag_nl("-Hex-H2SO4", f"{ptag} - Hexose - H2SO4]+", "C6H12O9S"),
                    _diag_nl("-Hex-H2SO4-H2O", f"{ptag} - Hexose - H2SO4 - H2O]+", "C6H14O10S"),
                ]
            elif "NeuAc" in mods:
                rules += [
                    _diag_ion("NeuAc+H", "Sialic acid [NeuAc+H]+", "C11H18NO8", True),
                    _diag_ion("NeuAc-H2O", "Sialic acid - H2O [C11H16NO7]+", "C11H16NO7", True),
                    _diag_nl("-NeuAc", f"{ptag} - NeuAc]+", "C11H17NO8"),
                ]
            elif "Hex2" in mods:
                if adduct == "[M+K]+":
                    rules += [
                        _diag_ion("Hex2+K", "Dihexose + K", "C12H22O11K", True),
                        _diag_ion("Hex+K", "Hexose + K", "C6H12O6K", True),
                        _diag_nl("-Hex", "[M+K - Hexose]+", "C6H10O5"),
                        _diag_nl("-Hex2", "[M+K - Dihexose]+", "C12H20O10"),
                        _diag_nl("-Hex2-H2O", "[M+K - Dihexose - H2O]+", "C12H22O11"),
                    ]
                elif adduct == "[M+H-2H2O]+":
                    rules += [
                        _diag_nl("-Hex", "[M+H-2H2O - Hexose]+", "C6H10O5"),
                        _diag_nl("-Hex2", "[M+H-2H2O - Dihexose]+", "C12H20O10"),
                    ]
                else:
                    rules += [
                        _diag_nl("-Hex", f"{ptag} - Hexose]+", "C6H10O5"),
                        _diag_nl("-Hex2", f"{ptag} - Dihexose]+", "C12H20O10"),
                        _diag_nl("-Hex2-H2O", f"{ptag} - Dihexose - H2O]+", "C12H22O11"),
                    ]
            elif "Hex" in mods:
                if adduct == "[M+K]+":
                    rules += [
                        _diag_ion("Hex+K", "Hexose + K", "C6H12O6K", True),
                        _diag_nl("-Hex", "[M+K - Hexose]+", "C6H10O5"),
                        _diag_nl("-Hex-H2O", "[M+K - Hexose - H2O]+", "C6H12O6"),
                    ]
                elif adduct == "[M+H-H2O]+":
                    rules += [
                        _diag_nl("-Hex", "[M+H-H2O - Hexose]+", "C6H10O5"),
                        _diag_nl("-Hex-H2O", "[M+H-H2O - Hexose - H2O]+", "C6H12O6"),
                    ]
                elif adduct == "[M+H-2H2O]+":
                    rules.append(_diag_nl("-Hex", "[M+H-2H2O - Hexose]+", "C6H10O5"))
                else:
                    rules += [
                        _diag_nl("-Hex", f"{ptag} - Hexose]+", "C6H10O5"),
                        _diag_nl("-Hex-H2O", f"{ptag} - Hexose - H2O]+", "C6H12O6"),
                        _diag_nl("-Hex-2H2O", f"{ptag} - Hexose - 2H2O]+", "C6H14O7"),
                    ]
        else:
            adduct_tag, adduct_nl = _NEG_ADDUCT_TO_M_MINUS_H.get(adduct, ("", 0.0))
            if adduct_nl > 0:
                rules.append(_diag_nl("[M-H]-", f"[M-H]- (loss of {adduct_tag})", "", nl_extra=adduct_nl))
            if cf == "Cer":
                rules += [
                    _diag_nl("-H2O", f"{ntag} - H2O]-", "H2O", nl_extra=adduct_nl),
                    _diag_nl("-CH2O", f"{ntag} - CH2O]-", "CH2O", nl_extra=adduct_nl),
                    _diag_nl("-CH4O", f"{ntag} - CH4O]-", "CH4O", nl_extra=adduct_nl),
                ]
            elif cf == "Cer-phos":
                rules += [
                    _diag_ion("H2PO4-", "H2PO4- (Phosphate)", "H2PO4", False, generic_backbone=True),
                    _diag_ion("PO3-", "PO3- (Phosphate)", "PO3", False, generic_backbone=True),
                    _diag_nl("-H2O", f"{ntag} - H2O]-", "H2O", nl_extra=adduct_nl),
                ]
            elif cf == "Cer-phos-etn":
                rules += [
                    _diag_ion("EthP", "Ethanolamine phosphate", "C2H7NO4P", False),
                    _diag_ion("PO3-", "PO3- (Phosphate)", "PO3", False, generic_backbone=True),
                ]
            elif cf in ("Cer-Ins-phos", "Cer-Hex-Ins-phos", "Cer-Hex-Ins2-phos2"):
                rules += [
                    _diag_ion("InsP", "Cyclic inositol phosphate", "C6H10O8P", False),
                    _diag_ion("InsP-H2O", "Inositol phosphate - H2O", "C6H8O7P", False),
                    _diag_ion("PO3-", "PO3- (Phosphate)", "PO3", False, generic_backbone=True),
                ]
            elif cf == "Cer-Hex-sulf":
                rules += [
                    _diag_ion("HSO4-", "Bisulfate [HSO4]-", "HO4S", False),
                    _diag_ion("Hex-SO4", "Sulfated hexose [C6H9O8S]-", "C6H9O8S", False),
                    _diag_ion("Hex-SO4+H2O", "Sulfated hexose + H2O [C6H11O9S]-", "C6H11O9S", False),
                ]
            elif "NeuAc" in mods:
                rules += [
                    _diag_ion("NeuAc-H", "Sialic acid [NeuAc-H]-", "C11H16NO8", False),
                    _diag_ion("C3H3O3-", "Sialic acid fragment [C3H3O3]-", "C3H3O3", False),
                    _diag_nl("-NeuAc", f"{ntag} - NeuAc]-", "C11H17NO8", nl_extra=adduct_nl),
                ]
            elif "Hex" in mods or "Hex2" in mods:
                rules += [
                    _diag_ion("Hex-H", "Hexose [C6H11O6]-", "C6H11O6", False),
                    _diag_nl("-Hex", f"{ntag} - Hexose]-", "C6H10O5", nl_extra=adduct_nl),
                ]

    # ---- SPB / S1P
    elif base == "SPB":
        if positive:
            if adduct == "[M+H-H2O]+":
                rules += [
                    _diag_nl("-H2O", "[M+H-H2O - H2O]+ ([M+H - 2H2O]+)", "H2O"),
                    _diag_nl("-CH2O", "[M+H-H2O - CH2O]+", "CH2O"),
                ]
            elif adduct != "[M+H-2H2O]+":
                rules.append(_diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"))
                if ctx["sum_o"] >= 2:
                    rules += [
                        _diag_nl("-2H2O", f"{ptag} - 2H2O]+", "H4O2"),
                        _diag_nl("-H2O-CH2O", f"{ptag} - H2O - CH2O]+", "CH4O2"),
                    ]
            if "phos" in mods:
                rules += [
                    _diag_nl("-HPO3", f"{ptag} - HPO3]+", "HPO3"),
                    _diag_nl("-H3PO4", f"{ptag} - H3PO4]+", "H3PO4"),
                ]
        elif "phos" in mods:
            rules += [
                _diag_ion("H2PO4-", "H2PO4- (Phosphate)", "H2PO4", False, generic_backbone=True),
                _diag_ion("PO3-", "PO3- (Phosphate)", "PO3", False, generic_backbone=True),
            ]

    # ---- CE / Cholesterol / Bile Acids
    elif base == "ST":
        if cf in ("ST-oacyl", "ST"):
            if positive:
                rules += [
                    _diag_ion("Cholestadiene", "Cholesterol backbone [C27H45]+", "C27H45", True),
                    _diag_ion("Sterol C13H19+", "Sterol ring fragment [C13H19]+", "C13H19", True),
                    _diag_ion("Sterol C12H17+", "Sterol ring fragment [C12H17]+", "C12H17", True),
                    _diag_ion("Sterol C12H15+", "Sterol ring fragment [C12H15]+", "C12H15", True),
                    _diag_ion("Sterol C11H15+", "Sterol ring fragment [C11H15]+", "C11H15", True),
                    _diag_ion("Sterol C11H13+", "Sterol ring fragment [C11H13]+", "C11H13", True),
                    _diag_ion("Sterol C10H15+", "Sterol ring fragment [C10H15]+", "C10H15", True),
                    _diag_ion("Sterol C10H13+", "Sterol ring fragment [C10H13]+", "C10H13", True),
                    _diag_ion("Sterol C9H15+", "Sterol ring fragment [C9H15]+", "C9H15", True),
                    _diag_ion("Sterol C9H13+", "Sterol ring fragment [C9H13]+", "C9H13", True),
                    _diag_ion("Sterol C8H13+", "Sterol ring fragment [C8H13]+", "C8H13", True),
                ]
                if cf == "ST":
                    rules += [
                        _diag_ion("Sterol C7H11+", "Sterol ring fragment [C7H11]+", "C7H11", True),
                        _diag_ion("Sterol C6H9+", "Sterol ring fragment [C6H9]+", "C6H9", True),
                    ]
                if adduct == "[M+C3H10N]+":
                    rules += [
                        _diag_ion("C3H10N+", "Alkylammonium adduct ion [C3H10N]+", "C3H10N", True),
                        _diag_nl("-C3H9N", "[M+C3H10N - C3H9N]+ ([M+H]+)", "C3H9N"),
                    ]
                if cf == "ST":
                    if adduct == "[M+NH4]+":
                        rules.append(_diag_nl("-NH3-H2O", "[M+NH4 - NH3 - H2O]+", "H5NO"))
                    elif adduct == "[M+C3H10N]+":
                        rules.append(_diag_nl("-C3H9N-H2O", "[M+C3H10N - C3H9N - H2O]+", "C3H11NO"))
                    elif adduct == "[M+H-H2O]+":
                        if ctx["sum_o"] >= 2:
                            rules.append(_diag_nl("-H2O", "[M+H-H2O - H2O]+ ([M+H - 2H2O]+)", "H2O"))
                    elif adduct != "[M+H-2H2O]+":
                        rules.append(_diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"))
        elif cf == "ST-Gly" and not positive:
            rules += [
                _diag_ion("Glycine-H", "Glycine anion [C2H4NO2]-", "C2H4NO2", False),
                _diag_nl("-H2O", f"{ntag} - H2O]-", "H2O"),
                _diag_nl("-CO2", f"{ntag} - CO2]-", "CO2"),
                _diag_nl("-CO2-H2O", f"{ntag} - CO2 - H2O]-", "CH2O3"),
            ]
        elif cf == "ST-Tau" and not positive:
            rules += [
                _diag_ion("Taurine-H", "Taurine anion [C2H6NO3S]-", "C2H6NO3S", False),
                _diag_ion("C2H3O3S-", "Vinylsulfonate [C2H3O3S]-", "C2H3O3S", False),
                _diag_ion("SO3-", "Sulfite radical anion [SO3]-.", "O3S", False),
                _diag_nl("-H2O", f"{ntag} - H2O]-", "H2O"),
            ]
        elif cf in _ST_AA_CLASSES or cf in ("ST-Gly-sulf", "ST-Tau-sulf"):
            aa = "Gly" if cf == "ST-Gly-sulf" else ("Tau" if cf == "ST-Tau-sulf" else cf.split("-", 1)[1])
            aa_name, aa_f = _AA_FORMULAS[aa]
            aa_c = parse_formula(aa_f)
            is_sulf = cf in ("ST-Gly-sulf", "ST-Tau-sulf")
            if positive:
                rules += [
                    _diag_ion(f"{aa}+H", f"{aa_name} [{aa}+H]+", hill_formula(_add(aa_c, H=1)), True),
                    _diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"),
                    _diag_nl("-2H2O", f"{ptag} - 2H2O]+", "H4O2"),
                    _diag_nl(f"-{aa}", f"{ptag} - {aa_name}]+", aa_f),
                    _diag_nl(f"-{aa}-H2O", f"{ptag} - {aa_name} - H2O]+", hill_formula(_add(aa_c, H=2, O=1))),
                    _diag_nl(f"-{aa}-2H2O", f"{ptag} - {aa_name} - 2H2O]+", hill_formula(_add(aa_c, H=4, O=2))),
                ]
                if ctx["sum_o"] >= 5:
                    rules.append(_diag_nl("-3H2O", f"{ptag} - 3H2O]+", "H6O3"))
                if aa != "Tau" and aa_c.get("C", 0) >= 2 and aa_c.get("O", 0) >= 2:
                    imm = _add(aa_c, C=-1, H=-1, O=-2)
                    if imm.get("C", 0) >= 1 and imm.get("H", 0) >= 1:
                        rules.append(_diag_ion(f"{aa} immonium", f"{aa_name} immonium ion", hill_formula(imm), True))
                if is_sulf:
                    rules += [
                        _diag_nl("-SO3", f"{ptag} - SO3]+", "O3S"),
                        _diag_nl("-H2SO4", f"{ptag} - H2SO4]+", "H2O4S"),
                    ]
            else:
                rules += [
                    _diag_ion(f"{aa_name}-H", f"{aa_name} anion [{hill_formula(_add(aa_c, H=-1))}]-", hill_formula(_add(aa_c, H=-1)), False),
                    _diag_nl("-H2O", f"{ntag} - H2O]-", "H2O"),
                    _diag_nl("-CO2", f"{ntag} - CO2]-", "CO2"),
                    _diag_nl(f"-{aa}+H2O", f"{ntag} - {aa_name} residue]- ([BileAcid-H]-)", hill_formula(_add(aa_c, H=-2, O=-1))),
                ]
                if aa == "Tau":
                    rules += [
                        _diag_ion("C2H3O3S-", "Vinylsulfonate [C2H3O3S]-", "C2H3O3S", False),
                        _diag_ion("SO3-", "Sulfite radical anion [SO3]-.", "O3S", False),
                    ]
                if is_sulf:
                    rules += [
                        _diag_ion("HSO4-", "Bisulfate [HSO4]-", "HO4S", False),
                        _diag_ion("SO3-", "Sulfite radical anion [SO3]-.", "O3S", False),
                        _diag_nl("-SO3", f"{ntag} - SO3]-", "O3S"),
                    ]
        elif cf == "ST-sulf":
            if positive:
                rules += [
                    _diag_nl("-SO3", f"{ptag} - SO3]+", "O3S"),
                    _diag_nl("-H2SO4", f"{ptag} - H2SO4]+", "H2O4S"),
                ]
            else:
                rules += [
                    _diag_ion("HSO4-", "Bisulfate [HSO4]-", "HO4S", False),
                    _diag_ion("SO3-", "Sulfite radical anion [SO3]-.", "O3S", False),
                    _diag_nl("-SO3", f"{ntag} - SO3]-", "O3S"),
                ]
        elif cf == "ST-Hex":
            if positive:
                rules += [
                    _diag_nl("-Hex", f"{ptag} - Hexose]+", "C6H10O5"),
                    _diag_nl("-Hex-H2O", f"{ptag} - Hexose - H2O]+", "C6H12O6"),
                ]
            else:
                rules += [
                    _diag_ion("Hex-H", "Hexose [C6H11O6]-", "C6H11O6", False),
                    _diag_nl("-Hex", f"{ntag} - Hexose]-", "C6H10O5"),
                ]

    # ---- Acyl-CoA (CoA)
    elif cf == "CoA":
        if positive:
            rules += [
                _diag_nl("-507 (CoA)", f"{ptag} - 3'-P-ADP]+ (Acyl-pantetheine)", "C10H16N5O13P3"),
                _diag_ion("3'-P-AMP+H", "3'-Phospho-AMP [C10H16N5O10P2]+", "C10H16N5O10P2", True),
                _diag_ion("AMP-H2O+H", "Adenosine monophosphate - H2O [C10H13N5O6P]+", "C10H13N5O6P", True),
                _diag_ion("Pantetheine+", "Dehydropantetheine [C11H21N2O3S]+", "C11H21N2O3S", True),
                _diag_ion("Adenine+H", "Adenine [C5H6N5]+", "C5H6N5", True),
            ]
        else:
            rules += [
                _diag_ion("3'-P-AMP-H2O", "3'-Phospho-AMP - H2O [C10H12N5O9P2]-", "C10H12N5O9P2", False),
                _diag_ion("3'-P-AMP-H", "3'-Phospho-AMP [C10H14N5O10P2]-", "C10H14N5O10P2", False),
                _diag_ion("AMP-H2O-H", "AMP - H2O [C10H11N5O6P]-", "C10H11N5O6P", False),
                _diag_ion("HP2O6-", "Pyrophosphate [HP2O6]-", "HO6P2", False, generic_backbone=True),
                _diag_ion("H2PO4-", "H2PO4- (Phosphate)", "H2PO4", False, generic_backbone=True),
                _diag_ion("PO3-", "PO3- (Phosphate)", "PO3", False, generic_backbone=True),
                _diag_nl("-HPO3", f"{ntag} - HPO3]-", "HPO3"),
            ]

    # ---- Acyl-AMP (AMP)
    elif cf == "AMP":
        if positive:
            rules += [
                _diag_ion("AMP+H", "Adenosine monophosphate [AMP+H]+", "C10H15N5O7P", True),
                _diag_ion("AMP-H2O+H", "AMP - H2O [C10H13N5O6P]+", "C10H13N5O6P", True),
                _diag_ion("Adenine+H", "Adenine [C5H6N5]+", "C5H6N5", True),
                _diag_nl("-AMP", f"{ptag} - AMP]+", "C10H14N5O7P"),
            ]
        else:
            rules += [
                _diag_ion("AMP-H", "Adenosine monophosphate [AMP-H]-", "C10H13N5O7P", False),
                _diag_ion("Adenine-H", "Adenine [C5H4N5]-", "C5H4N5", False),
                _diag_ion("H2PO4-", "H2PO4- (Phosphate)", "H2PO4", False, generic_backbone=True),
                _diag_ion("PO3-", "PO3- (Phosphate)", "PO3", False, generic_backbone=True),
            ]

    # ---- Retinyl esters (VAE)
    elif cf == "VAE":
        if positive:
            rules += [
                _diag_ion("Anhydroretinol+", "Anhydroretinol [C20H29]+", "C20H29", True),
            ]

    # ---- Sulfonolipids (SL / capnine)
    elif cf == "SL":
        if positive:
            rules += [
                _diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"),
                _diag_nl("-SO3", f"{ptag} - SO3]+", "O3S"),
                _diag_nl("-H2SO3", f"{ptag} - H2SO3]+", "H2O3S"),
            ]
        else:
            rules += [
                _diag_ion("HSO3-", "Bisulfite [HSO3]-", "HO3S", False),
                _diag_ion("SO3-", "Sulfite radical anion [SO3]-.", "O3S", False),
                _diag_ion("C2H3O3S-", "Vinylsulfonate [C2H3O3S]-", "C2H3O3S", False),
            ]

    # ---- Acylcarnitines (CAR)
    elif base == "CAR":
        if positive:
            rules += [
                _diag_ion("Carnitine core", "Acylcarnitine core [C4H5O2]+", "C4H5O2", True),
                _diag_ion("Carnitine-H2O", "Carnitine - H2O [C7H14NO2]+", "C7H14NO2", True),
                _diag_ion("TMA+H", "Trimethylammonium [C3H10N]+", "C3H10N", True),
                _diag_nl("-TMA", f"{ptag} - N(CH3)3]+", "C3H9N"),
            ]

    # ---- FA / FA-amide / FA-etn / FA-<AA> / FA-*-oacyl / Cysteinyl leukotrienes
    elif base == "FA":
        if cf == "FA":
            if not positive:
                rules += [
                    _diag_nl("-H2O", f"{ntag} - H2O]-", "H2O"),
                    _diag_nl("-CO2", f"{ntag} - CO2]-", "CO2"),
                ]
        elif cf == "FA-etn":
            if positive:
                rules += [
                    _diag_ion("Ethanolamine+H", "Ethanolamine [C2H8NO]+", "C2H8NO", True),
                    _diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"),
                    _diag_nl("-Ethanolamine", f"{ptag} - Ethanolamine]+", "C2H7NO"),
                ]
        elif cf == "FA-amide":
            if positive:
                rules += [
                    _diag_nl("-NH3", f"{ptag} - NH3]+", "NH3"),
                    _diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"),
                ]
        elif cf in _FA_AA_CLASSES:
            aa = cf.split("-", 1)[1]
            aa_name, aa_f = _AA_FORMULAS[aa]
            aa_c = parse_formula(aa_f)
            if positive:
                rules += [
                    _diag_ion(f"{aa}+H", f"{aa_name} [{aa}+H]+", hill_formula(_add(aa_c, H=1)), True),
                    _diag_nl("-H2O", f"{ptag} - H2O]+", "H2O"),
                    _diag_nl(f"-{aa}", f"{ptag} - {aa_name}]+", aa_f),
                ]
                if aa != "Tau" and aa_c.get("C", 0) >= 2 and aa_c.get("O", 0) >= 2:
                    imm = _add(aa_c, C=-1, H=-1, O=-2)
                    if imm.get("C", 0) >= 1 and imm.get("H", 0) >= 1:
                        rules.append(_diag_ion(f"{aa} immonium", f"{aa_name} immonium ion", hill_formula(imm), True))
            else:
                rules += [
                    _diag_ion(f"{aa_name}-H", f"{aa_name} anion [{hill_formula(_add(aa_c, H=-1))}]-", hill_formula(_add(aa_c, H=-1)), False),
                    _diag_nl("-H2O", f"{ntag} - H2O]-", "H2O"),
                    _diag_nl("-CO2", f"{ntag} - CO2]-", "CO2"),
                ]
                if aa == "Tau":
                    rules += [
                        _diag_ion("C2H3O3S-", "Vinylsulfonate [C2H3O3S]-", "C2H3O3S", False),
                        _diag_ion("SO3-", "Sulfite radical anion [SO3]-.", "O3S", False),
                    ]
        elif cf == "FA-Orn-oacyl":
            if positive:
                rules += [
                    _diag_ion("Orn+H", "Ornithine [C5H13N2O2]+", "C5H13N2O2", True),
                    _diag_ion("Orn-H2O+H", "3-Aminopiperidin-2-one [C5H11N2O]+", "C5H11N2O", True),
                    _diag_ion("Orn-NH3+H", "Ornithine - NH3 [C5H10NO2]+", "C5H10NO2", True),
                ]
            else:
                rules.append(_diag_ion("Orn-H", "Ornithine anion [C5H11N2O2]-", "C5H11N2O2", False))
        elif cf == "FA-Gly-oacyl":
            if positive:
                rules.append(_diag_ion("Gly+H", "Glycine [C2H6NO2]+", "C2H6NO2", True))
            else:
                rules.append(_diag_ion("Glycine-H", "Glycine anion [C2H4NO2]-", "C2H4NO2", False))
        elif cf == "FA-GlySer-oacyl":
            if positive:
                rules += [
                    _diag_ion("GlySer+H", "Glycylserine [C5H11N2O4]+", "C5H11N2O4", True),
                    _diag_ion("Ser+H", "Serine [C3H8NO3]+", "C3H8NO3", True),
                    _diag_ion("Gly+H", "Glycine [C2H6NO2]+", "C2H6NO2", True),
                ]
            else:
                rules += [
                    _diag_ion("GlySer-H", "Glycylserine anion [C5H9N2O4]-", "C5H9N2O4", False),
                    _diag_ion("Ser-H", "Serine anion [C3H6NO3]-", "C3H6NO3", False),
                ]
        elif cf == "FA-GSH":
            if positive:
                rules += [
                    _diag_ion("GSH+H", "Glutathione [C10H18N3O6S]+", "C10H18N3O6S", True),
                    _diag_nl("-PyroGlu", f"{ptag} - Pyroglutamic acid]+", "C5H7NO3"),
                    _diag_nl("-Gly", f"{ptag} - Glycine]+", "C2H5NO2"),
                ]
            else:
                rules += [
                    _diag_ion("GSH-H", "Glutathione anion [C10H16N3O6S]-", "C10H16N3O6S", False),
                    _diag_ion("PyroGlu-H", "Pyroglutamate [C5H6NO3]-", "C5H6NO3", False),
                    _diag_ion("CysGly-H", "Cysteinylglycine anion [C5H9N2O3S]-", "C5H9N2O3S", False),
                ]
        elif cf == "FA-SCysGly":
            if positive:
                rules += [
                    _diag_ion("CysGly+H", "Cysteinylglycine [C5H11N2O3S]+", "C5H11N2O3S", True),
                    _diag_nl("-Gly", f"{ptag} - Glycine]+", "C2H5NO2"),
                ]
            else:
                rules.append(_diag_ion("CysGly-H", "Cysteinylglycine anion [C5H9N2O3S]-", "C5H9N2O3S", False))
        elif cf == "FA-SCys":
            if positive:
                rules += [
                    _diag_ion("Cys+H", "Cysteine [C3H8NO2S]+", "C3H8NO2S", True),
                    _diag_nl("-Cys", f"{ptag} - Cysteine]+", "C3H7NO2S"),
                ]
            else:
                rules.append(_diag_ion("Cys-H", "Cysteine anion [C3H6NO2S]-", "C3H6NO2S", False))

    # ---- FAHFA
    elif cf == "FAHFA":
        if not positive and adduct == "[M+Na-2H]-":
            rules += [
                _diag_nl("-H2O", "[M+Na-2H - H2O]-", "H2O"),
                _diag_nl("-CO2", "[M+Na-2H - CO2]-", "CO2"),
            ]

    # ---- CoQ
    elif base == "CoQ":
        if positive:
            rules += [
                _diag_ion("Ubiquinone head", "Ubiquinone ring [C10H13O4]+", "C10H13O4", True),
                _diag_ion("Prenyl C11H17+", "Isoprenoid fragment [C11H17]+", "C11H17", True),
                _diag_ion("Prenyl C8H13+", "Isoprenoid fragment [C8H13]+", "C8H13", True),
            ]

    return rules


# --------------------------------------------------------------------------
# Tail fragment candidate generation (chain-intrinsic + precursor NL)
# --------------------------------------------------------------------------
def _chain_feasible(
    ctx: dict,
    c: int,
    db: int,
    n_o: int = 0,
    *,
    is_lcb: bool = False,
    ether_kind: str = "",
) -> bool:
    """True when chain (c, db, n_o) is chemically feasible within the input lipid's total C/DB/O bounds."""
    sum_c, sum_db, sum_o = ctx["sum_c"], ctx["sum_db"], ctx["sum_o"]
    nch = ctx["num_chains"]
    cf = ctx["cf"]
    db_tot = db + (1 if ether_kind == "P" else 0)

    if sum_c is not None:
        if nch == 1:
            if c != sum_c:
                return False
        elif cf == "ST-oacyl":
            sterol_c = ctx.get("sterol_c")
            if sterol_c is not None:
                if c != sum_c - sterol_c:
                    return False
            elif c > sum_c - 24:
                return False
        else:
            min_rem = 2 * (nch - 1)
            if ctx["is_sphingo"] and not is_lcb and nch == 2:
                min_rem = max(min_rem, 8)
            if c > sum_c - min_rem:
                return False

    if sum_db is not None:
        if nch == 1:
            if db_tot != sum_db:
                return False
        elif cf == "ST-oacyl":
            sterol_db = ctx.get("sterol_db")
            max_db = max(0, sum_db - sterol_db) if sterol_db is not None else sum_db
            if db_tot > max_db:
                return False
        else:
            max_db = sum_db - 1 if (ctx["ether_kind"] == "P" and not ether_kind) else sum_db
            if db_tot > max_db:
                return False

    if sum_o is not None:
        if is_lcb:
            if nch == 1:
                if n_o != sum_o:
                    return False
            elif n_o > sum_o:
                return False
        elif ctx["is_sphingo"]:
            if n_o > ctx.get("sphingo_max_acyl_o", 0):
                return False
        elif cf == "ST-oacyl":
            if n_o > max(0, sum_o - 1):
                return False
        elif cf != "FAHFA":
            if nch == 1:
                if n_o != sum_o:
                    return False
            elif n_o > sum_o:
                return False

    return True


def _acyl_candidates(ctx: dict) -> list[tuple[int, int, int]]:
    """All feasible candidate acyl chains (C, DB, n_o) for this lipid class, always including input chains."""
    seen: set[tuple[int, int, int]] = set()
    out: list[tuple[int, int, int]] = []

    def add(c: int, db: int, n_o: int = 0, *, force: bool = False):
        k = (c, db, n_o)
        if k in seen or c < 2 or db < 0:
            return
        if not force and not _chain_feasible(ctx, c, db, n_o):
            return
        seen.add(k)
        out.append(k)

    # Always include input acyl chains first
    for c, db, n_o in sorted(ctx["input_acyl"]):
        add(c, db, n_o, force=True)
    # Full 206-chain LibAllTails acyl catalog, bounded by precursor C/DB/O
    for c, db in ALL_ACYL_CHAINS:
        add(c, db, 0)
    # Oxidized acyl chains when the input lipid is oxidized or a hydroxy-acyl sphingolipid (e.g. Cer-AS / L1 Cer;O3)
    if ctx["is_oxidized"]:
        for c, db in ALL_OX_CHAINS:
            add(c, db, 1)
            if ctx["sum_o"] >= 2:
                add(c, db, 2)
    elif ctx["is_sphingo"] and ctx.get("sphingo_max_acyl_o", 0) >= 1:
        for c, db in ALL_OX_CHAINS:
            add(c, db, 1)
            if ctx["sphingo_max_acyl_o"] >= 2:
                add(c, db, 2)
    return out


def _ether_candidates(ctx: dict) -> list[tuple[str, int, int]]:
    """Feasible ether chains (ether_kind 'O'|'P', C, DB_display) — ONLY for ether lipid classes."""
    if not ctx["is_ether"]:
        return []
    seen: set[tuple[str, int, int]] = set()
    out: list[tuple[str, int, int]] = []

    def add(kind: str, c: int, db: int, *, force: bool = False):
        k = (kind, c, db)
        if k in seen or c < 4 or db < 0:
            return
        if not force and not _chain_feasible(ctx, c, db, 0, ether_kind=kind):
            return
        seen.add(k)
        out.append(k)

    for kind, c, db in sorted(ctx["input_ether"]):
        add(kind, c, db, force=True)
    ek = ctx["ether_kind"]
    if ek in ("O", "both"):
        for c, db in ALL_ALKYL_CHAINS:
            add("O", c, db)
    if ek == "P":
        for c, db in ALL_PLASMENYL_CHAINS:
            add("P", c, db)
    return out


def _lcb_candidates(ctx: dict) -> list[tuple[str, int, int]]:
    """Feasible sphingoid base chains ('m'|'d'|'t', C, DB) — ONLY for sphingolipids, gated by O-level."""
    if not ctx["is_sphingo"]:
        return []
    seen: set[tuple[str, int, int]] = set()
    out: list[tuple[str, int, int]] = []

    def add(kind: str, c: int, db: int, *, force: bool = False):
        k = (kind, c, db)
        if k in seen or c < 8 or db < 0:
            return
        n_o = 3 if kind == "t" else (1 if kind == "m" else 2)
        if not force and not _chain_feasible(ctx, c, db, n_o, is_lcb=True):
            return
        seen.add(k)
        out.append(k)

    for kind, c, db in sorted(ctx["input_lcb"]):
        add(kind, c, db, force=True)
    o_counts = ctx.get("lcb_o_counts") or {ctx["lcb_o_count"]}
    if 1 in o_counts:
        for c, db in ALL_LCB_M_CHAINS:
            add("m", c, db)
    if 2 in o_counts:
        for c, db in ALL_LCB_D_CHAINS:
            add("d", c, db)
    if 3 in o_counts:
        for c, db in ALL_LCB_T_CHAINS:
            add("t", c, db)
    return out


def _nl_feasible(ctx: dict, c: int, db: int, n_o: int = 0) -> bool:
    """Chemically feasible neutral loss of a chain from a multi-chain precursor."""
    if ctx["num_chains"] < 2:
        return False
    return _chain_feasible(ctx, c, db, n_o)


def _chain_intrinsic_tail_ions(ctx: dict, positive: bool, adduct: str) -> list[dict]:
    """Generate all chain-intrinsic tail ions for this lipid class across all valid class chains.

    Each returned item: {theo_mz, chain, is_input, ion_type, name, formula, is_nl=False}.
    """
    cf, base, mods = ctx["cf"], ctx["base"], ctx["mods"]
    is_lyso = ctx["is_lyso"]
    items: list[dict] = []

    def add_ion(chain: str, is_input: bool, ion_type: str, name: str, counts: dict[str, int], pos: bool, *, is_lcb: bool = False):
        sign = "+" if pos else "-"
        item = {
            "theo_mz": ion_mz(counts, pos),
            "chain": chain,
            "is_input": is_input,
            "ion_type": ion_type,
            "name": name,
            "formula": hill_formula(counts, sign),
            "is_nl": False,
        }
        if is_lcb:
            item["_is_lcb"] = True
        items.append(item)

    # ---- Sphingolipids (LCB + N-acyl chains)
    if ctx["is_sphingo"]:
        lcbs = _lcb_candidates(ctx)
        for kind, c, db in lcbs:
            ch_label = _chain_str(c, db, lcb=kind)
            is_in = (kind, c, db) in ctx["input_lcb"]
            n_o = 3 if kind == "t" else (1 if kind == "m" else 2)
            # Neutral sphingoid base: C_c H_{2c-2db+3} N O_{n_o}
            sph = {"C": c, "H": 2 * c - 2 * db + 3, "N": 1, "O": n_o}
            if positive:
                if kind == "m":
                    add_ion(ch_label, is_in, "[Sph+H]+", f"{ch_label} [Sph+H]+", _add(sph, H=1), True, is_lcb=True)
                    add_ion(ch_label, is_in, "[Sph-H2O+H]+", f"{ch_label} [Sph-H2O+H]+", _add(sph, H=-1, O=-1), True, is_lcb=True)
                elif kind == "t":
                    add_ion(ch_label, is_in, "[Sph+H]+", f"{ch_label} [Sph+H]+", _add(sph, H=1), True, is_lcb=True)
                    add_ion(ch_label, is_in, "[Sph-H2O+H]+", f"{ch_label} [Sph-H2O+H]+", _add(sph, H=-1, O=-1), True, is_lcb=True)
                    add_ion(ch_label, is_in, "[Sph-2H2O+H]+", f"{ch_label} [Sph-2H2O+H]+", _add(sph, H=-3, O=-2), True, is_lcb=True)
                    add_ion(ch_label, is_in, "[Sph-3H2O+H]+", f"{ch_label} [Sph-3H2O+H]+", _add(sph, H=-5, O=-3), True, is_lcb=True)
                    add_ion(ch_label, is_in, "[Sph-CH4O2+H]+", f"{ch_label} [Sph-H2O-CH2O+H]+", _add(sph, C=-1, H=-3, O=-2), True, is_lcb=True)
                else:
                    add_ion(ch_label, is_in, "[Sph-H2O+H]+", f"{ch_label} [Sph-H2O+H]+", _add(sph, H=-1, O=-1), True, is_lcb=True)
                    add_ion(ch_label, is_in, "[Sph-2H2O+H]+", f"{ch_label} [Sph-2H2O+H]+", _add(sph, H=-3, O=-2), True, is_lcb=True)
                    add_ion(ch_label, is_in, "[Sph-CH4O2+H]+", f"{ch_label} [Sph-H2O-CH2O+H]+", _add(sph, C=-1, H=-3, O=-2), True, is_lcb=True)
            elif base == "SM":
                # [LSM(LCB) - CH3]- = Sph + C4H9NO3P - H2O = C_{c+4} H_{2c-2db+12} N2 O_{n_o+3} P-
                add_ion(ch_label, is_in, "[LSM-CH3]-", f"[LSM({ch_label})-CH3]-", _add(sph, C=4, H=9, N=1, O=3, P=1), False, is_lcb=True)

        # N-acyl fatty chain ions for Cer / HexCer / SM (not SPB / LSM which have no N-acyl)
        if cf not in ("SPB", "SPB-phos", "SM-lyso"):
            for c, db, n_o in _acyl_candidates(ctx):
                ch_label = _chain_str(c, db, n_o=n_o)
                is_in = (c, db, n_o) in ctx["input_acyl"]
                fa = _fa_counts(c, db, n_o)
                if positive:
                    # Fatty acid amide [RCONH2 + H]+ = C_c H_{2c-2db+2} N O_{1+n_o}+
                    add_ion(ch_label, is_in, "[FAA+H]+", f"FA {ch_label} amide [FAA+H]+", _add(fa, H=2, N=1, O=-1), True)
                else:
                    # Carboxylate [RCOO]- (observed in SM neg & Cer neg)
                    add_ion(ch_label, is_in, "[RCOO]-", f"FA {ch_label} [RCOO]-", _add(fa, H=-1), False)
                    if base == "Cer":
                        # Classic Hsu & Turk negative Ceramide N-acyl ions:
                        # [FAA - H]- (U ion)      = C_c H_{2c-2db} N O_{1+n_o}-     (16:0 -> 254.24894)
                        # [FA+C2H2NO - H]- (S ion)= C_{c+2} H_{2c-2db+2} N O_{2+n_o}- (16:0 -> 296.25950, 12:0 -> 240.19690)
                        # [FA+C2H2N - H]- (V ion) = C_{c+2} H_{2c-2db+2} N O_{1+n_o}- (16:0 -> 280.26459, 12:0 -> 224.20199)
                        add_ion(ch_label, is_in, "[FAA-H]-", f"FA {ch_label} amide [FAA-H]-", _add(fa, N=1, O=-1), False)
                        add_ion(ch_label, is_in, "[FA+C2H2NO-H]-", f"FA {ch_label} [FA+C2H2NO-H]- (S ion)", _add(fa, C=2, H=2, N=1), False)
                        add_ion(ch_label, is_in, "[FA+C2H2N-H]-", f"FA {ch_label} [FA+C2H2N-H]- (V ion)", _add(fa, C=2, H=2, N=1, O=-1), False)
        return items

    # ---- FAHFA & 2-chain bacterial lipoamino acids (esterified FA + hydroxy-FA)
    if cf in ("FAHFA", "FA-Gly-oacyl", "FA-GlySer-oacyl", "FA-Orn-oacyl"):
        for c, db, n_o in _acyl_candidates(ctx):
            if n_o != 0:
                continue
            ch_label = _chain_str(c, db)
            is_in = (c, db, 0) in ctx["input_acyl"]
            fa = _fa_counts(c, db, 0)
            if not positive:
                add_ion(ch_label, is_in, "[FA-H]-", f"FA {ch_label} [RCOO]-", _add(fa, H=-1), False)
            elif cf != "FAHFA":
                add_ion(ch_label, is_in, "[RCO]+", f"FA {ch_label} acylium [RCO]+", _add(fa, H=-1, O=-1), True)
        if not positive:
            # Hydroxy-FA chains [HFA-H]- (bounded by precursor C/DB)
            hfa_set = set(ctx["input_hfa"]) | {
                (c, db) for c, db in ALL_OX_CHAINS if _chain_feasible(ctx, c, db, 1)
            }
            for c, db in sorted(hfa_set):
                ch_label = _chain_str(c, db, n_o=1)
                is_in = (c, db) in ctx["input_hfa"]
                hfa = _fa_counts(c, db, 1)
                add_ion(ch_label, is_in, "[HFA-H]-", f"HFA {ch_label} [HFA-H]-", _add(hfa, H=-1), False)
                if is_in:
                    add_ion(ch_label, True, "[HFA-H-H2O]-", f"HFA {ch_label} [HFA-H-H2O]-", _add(hfa, H=-3, O=-1), False)
        return items

    # ---- Acyl-CoA (CoA)
    if cf == "CoA":
        for c, db, n_o in _acyl_candidates(ctx):
            ch_label = _chain_str(c, db, n_o=n_o)
            is_in = (c, db, n_o) in ctx["input_acyl"]
            fa = _fa_counts(c, db, n_o)
            if positive:
                # Acyl-pantetheine ion [M+H - 507]+ = RCO-S-CH2CH2NHCOCH2CH2NHCOCH(OH)C(CH3)2CH2+ = C_{c+11} H_{2c-2db+19} N2 O_{4+n_o} S+
                add_ion(ch_label, is_in, "[Acyl-Pantetheine]+", f"FA {ch_label} acyl-pantetheine [M+H-507]+",
                        _add(fa, C=11, H=19, N=2, O=2, S=1), True)
                add_ion(ch_label, is_in, "[RCO]+", f"FA {ch_label} acylium [RCO]+", _add(fa, H=-1, O=-1), True)
            else:
                add_ion(ch_label, is_in, "[RCOO]-", f"FA {ch_label} [RCOO]-", _add(fa, H=-1), False)
        return items

    # ---- Acyl-AMP (AMP), Retinyl ester (VAE), Wax ester (WE)
    if cf in ("AMP", "VAE", "WE"):
        for c, db, n_o in _acyl_candidates(ctx):
            ch_label = _chain_str(c, db, n_o=n_o)
            is_in = (c, db, n_o) in ctx["input_acyl"]
            fa = _fa_counts(c, db, n_o)
            if positive:
                add_ion(ch_label, is_in, "[RCO]+", f"FA {ch_label} acylium [RCO]+", _add(fa, H=-1, O=-1), True)
                if cf == "WE":
                    add_ion(ch_label, is_in, "[RCOOH2]+", f"FA {ch_label} [RCOOH2]+", _add(fa, H=1), True)
                    add_ion(ch_label, is_in, "[RCO-H2O]+", f"FA {ch_label} [RCO-H2O]+", _add(fa, H=-3, O=-2), True)
            elif cf == "AMP":
                add_ion(ch_label, is_in, "[RCOO]-", f"FA {ch_label} [RCOO]-", _add(fa, H=-1), False)
        return items

    # ---- Sulfonolipids (SL / capnine)
    if cf == "SL":
        for c, db, n_o in _acyl_candidates(ctx):
            ch_label = _chain_str(c, db, n_o=n_o)
            is_in = (c, db, n_o) in ctx["input_acyl"]
            fa = _fa_counts(c, db, n_o)
            if positive:
                add_ion(ch_label, is_in, "[FAA+H]+", f"FA {ch_label} amide [FAA+H]+", _add(fa, H=2, N=1, O=-1), True)
                add_ion(ch_label, is_in, "[RCO]+", f"FA {ch_label} acylium [RCO]+", _add(fa, H=-1, O=-1), True)
            else:
                add_ion(ch_label, is_in, "[RCOO]-", f"FA {ch_label} [RCOO]-", _add(fa, H=-1), False)
        return items

    # ---- Free Fatty Acids (FA) & N-acyl amides/ethanolamines/amino acids
    if base == "FA":
        for c, db, n_o in _acyl_candidates(ctx):
            ch_label = _chain_str(c, db, n_o=n_o)
            is_in = (c, db, n_o) in ctx["input_acyl"]
            fa = _fa_counts(c, db, n_o)
            if not positive:
                add_ion(ch_label, is_in, "[RCOO]-", f"FA {ch_label} [RCOO]-", _add(fa, H=-1), False)
            elif cf != "FA":
                add_ion(ch_label, is_in, "[RCO]+", f"FA {ch_label} acylium [RCO]+", _add(fa, H=-1, O=-1), True)
                if cf in ("FA-etn", "FA-amide") or cf in _FA_AA_CLASSES:
                    add_ion(ch_label, is_in, "[FAA+H]+", f"FA {ch_label} amide [FAA+H]+", _add(fa, H=2, N=1, O=-1), True)
        return items

    # ---- Acylcarnitines (CAR)
    if base == "CAR":
        if positive:
            for c, db, n_o in _acyl_candidates(ctx):
                ch_label = _chain_str(c, db, n_o=n_o)
                is_in = (c, db, n_o) in ctx["input_acyl"]
                fa = _fa_counts(c, db, n_o)
                add_ion(ch_label, is_in, "[RCO]+", f"FA {ch_label} acylium [RCO]+", _add(fa, H=-1, O=-1), True)
        return items

    # ---- Sterol Esters (CE = ST-oacyl)
    if cf == "ST-oacyl":
        if positive:
            for c, db, n_o in _acyl_candidates(ctx):
                ch_label = _chain_str(c, db, n_o=n_o)
                is_in = (c, db, n_o) in ctx["input_acyl"]
                fa = _fa_counts(c, db, n_o)
                add_ion(ch_label, is_in, "[RCO]+", f"FA {ch_label} acylium [RCO]+", _add(fa, H=-1, O=-1), True)
        return items

    # ---- Acyl chains for Glycerophospholipids, Glycerolipids, Glycoglycerolipids, Betaines
    acyls = _acyl_candidates(ctx)
    has_acyl_chain = not (is_lyso and ctx["is_ether"])  # ether-lyso has ONLY an ether chain, no ester acyl chain
    if has_acyl_chain and base not in ("ST", "CoQ"):
        for c, db, n_o in acyls:
            ch_label = _chain_str(c, db, n_o=n_o)
            is_in = (c, db, n_o) in ctx["input_acyl"]
            fa = _fa_counts(c, db, n_o)

            if not positive:
                # Carboxylate [RCOO]- across all neg glycerophospholipids, glycoglycerolipids, HBMP, CL
                if base in GLYCEROPHOSPHO_BASES or base in ("DG", "MG") and (mods & {"Hex", "Hex2", "sq", "HexA"}):
                    add_ion(ch_label, is_in, "[RCOO]-", f"FA {ch_label} [RCOO]-", _add(fa, H=-1), False)
                    if n_o > 0 and is_in:
                        add_ion(ch_label, True, "[RCOO-H2O]-", f"FA {ch_label} [RCOO-H2O]-", _add(fa, H=-3, O=-1), False)

                # Single-tail Lyso / monoacyl headgroup ions retaining tail X (diacyl/tetraacyl classes)
                if not is_lyso:
                    if base == "PC" and not ctx["is_ether"]:
                        # [LPC(X)-CH3]- = C_{c+7} H_{2c-2db+15} N O_{7+n_o} P-
                        add_ion(ch_label, is_in, "[LPC-CH3]-", f"[LPC({ch_label})-CH3]-", _add(fa, C=7, H=15, N=1, O=5, P=1), False)
                        add_ion(ch_label, is_in, "[LPC-CH3-H2O]-", f"[LPC({ch_label})-CH3-H2O]-", _add(fa, C=7, H=13, N=1, O=4, P=1), False)
                    elif base == "PE" and not ctx["is_ether"] and not (mods & {"me", "me2", "nacyl"}):
                        # [LPE(X)-H]- = C_{c+5} H_{2c-2db+11} N O_{7+n_o} P-
                        add_ion(ch_label, is_in, "[LPE-H]-", f"[LPE({ch_label})-H]-", _add(fa, C=5, H=11, N=1, O=5, P=1), False)
                        add_ion(ch_label, is_in, "[LPE-H-H2O]-", f"[LPE({ch_label})-H-H2O]-", _add(fa, C=5, H=9, N=1, O=4, P=1), False)
                    elif base in ("PG", "BMP") and not ctx["is_ether"]:
                        # [LPG(X)-H]- = C_{c+6} H_{2c-2db+12} O_{9+n_o} P- and [LPA(X)-H]- after glycerol loss
                        add_ion(ch_label, is_in, "[LPG-H]-", f"[LPG({ch_label})-H]-", _add(fa, C=6, H=12, O=7, P=1), False)
                        add_ion(ch_label, is_in, "[LPG-H-H2O]-", f"[LPG({ch_label})-H-H2O]-", _add(fa, C=6, H=10, O=6, P=1), False)
                        add_ion(ch_label, is_in, "[LPA-H]-", f"[LPA({ch_label})-H]-", _add(fa, C=3, H=6, O=5, P=1), False)
                        add_ion(ch_label, is_in, "[LPA-H-H2O]-", f"[LPA({ch_label})-H-H2O]-", _add(fa, C=3, H=4, O=4, P=1), False)
                    elif base == "PI" and not ctx["is_ether"] and not (mods & {"phos", "phos2", "phos3"}):
                        add_ion(ch_label, is_in, "[LPI-H]-", f"[LPI({ch_label})-H]-", _add(fa, C=9, H=16, O=10, P=1), False)
                        add_ion(ch_label, is_in, "[LPI-H-H2O]-", f"[LPI({ch_label})-H-H2O]-", _add(fa, C=9, H=14, O=9, P=1), False)
                        add_ion(ch_label, is_in, "[LPA-H]-", f"[LPA({ch_label})-H]-", _add(fa, C=3, H=6, O=5, P=1), False)
                        add_ion(ch_label, is_in, "[LPA-H-H2O]-", f"[LPA({ch_label})-H-H2O]-", _add(fa, C=3, H=4, O=4, P=1), False)
                    elif base in ("PS", "PA", "PT", "CDP") and not ctx["is_ether"] and not (mods & {"OMe", "OEt"}):
                        add_ion(ch_label, is_in, "[LPA-H]-", f"[LPA({ch_label})-H]-", _add(fa, C=3, H=6, O=5, P=1), False)
                        add_ion(ch_label, is_in, "[LPA-H-H2O]-", f"[LPA({ch_label})-H-H2O]-", _add(fa, C=3, H=4, O=4, P=1), False)
                    elif base == "CL":
                        # CL characteristic monoacylglycerol phosphate ions: SN+C3H6PO4 = [LPA(X)-H-H2O]-
                        add_ion(ch_label, is_in, "[LPA-H-H2O]-", f"FA {ch_label} [SN+C3H6PO4]-", _add(fa, C=3, H=4, O=4, P=1), False)
                        add_ion(ch_label, is_in, "[LPA-H]-", f"FA {ch_label} [LPA-H]-", _add(fa, C=3, H=6, O=5, P=1), False)
                    elif cf == "DG-sq":
                        # SQMG_SN-H2O-H = C_{c+9} H_{2c-2db+13} O10 S-
                        add_ion(ch_label, is_in, "[SQMG-H-H2O]-", f"[SQMG({ch_label})-H-H2O]-", _add(fa, C=9, H=13, O=8, S=1), False)
                        add_ion(ch_label, is_in, "[SQMG-H]-", f"[SQMG({ch_label})-H]-", _add(fa, C=9, H=15, O=9, S=1), False)
                    elif cf == "DG-HexA":
                        add_ion(ch_label, is_in, "[M-H-FA]-", f"[GlcAMG({ch_label})-H-H2O]-", _add(fa, C=9, H=11, O=7), False)
                        add_ion(ch_label, is_in, "[GlcAMG-H]-", f"[GlcAMG({ch_label})-H]-", _add(fa, C=9, H=13, O=8), False)
            else:
                # Positive-mode chain-intrinsic acyl ions (including [M+Na]+ and [M+NH4]+)
                # [RCOO+58]+ = [RCO+74]+ = [SN+C3H4O2+H]+ = C_{c+3} H_{2c-2db+5} O_{3+n_o}+
                if base in ("PC", "PE", "PG", "PI", "PS", "PA", "PT", "PnC", "PnE", "CDP", "CPA", "BMP", "CL", "TG", "DG", "MG", "DGTS", "DGTA", "DGCC"):
                    add_ion(ch_label, is_in, "[RCOO+58]+", f"FA {ch_label} [RCOO+58]+", _add(fa, C=3, H=5, O=1), True)
                if base in ("PE", "PG", "PI", "PS", "PA", "PT", "PnC", "PnE", "CDP", "CPA", "TG", "DG", "MG", "CL", "BMP", "DGTS", "DGTA", "DGCC") or ctx["is_ether"]:
                    add_ion(ch_label, is_in, "[RCO]+", f"FA {ch_label} acylium [RCO]+", _add(fa, H=-1, O=-1), True)
                if base in ("TG", "DG"):
                    add_ion(ch_label, is_in, "[RCOO+58-H2O]+", f"FA {ch_label} [RCO+74-H2O]+", _add(fa, C=3, H=3), True)
                if base == "DG" or (base == "TG" and adduct == "[M+H-H2O]+" and (is_in or c >= 14)):
                    add_ion(ch_label, is_in, "[RCO-H2O]+", f"FA {ch_label} [RCO-H2O]+", _add(fa, H=-3, O=-2), True)
                # Single-tail LPC(X)+H and LPC(X)+H-H2O in positive [M+H]+ / [M+H-H2O]+ PC / ether-PC / LPC
                if base == "PC" and adduct == "[M+H]+":
                    if not is_lyso:
                        add_ion(ch_label, is_in, "LPC+H", f"[LPC({ch_label})+H]+", _add(fa, C=8, H=19, N=1, O=5, P=1), True)
                        add_ion(ch_label, is_in, "LPC+H-H2O", f"[LPC({ch_label})+H-H2O]+", _add(fa, C=8, H=17, N=1, O=4, P=1), True)
                    else:
                        # For LPC, other LPC(X)+H-H2O ions can appear for co-eluting LPCs
                        add_ion(ch_label, is_in, "LPC+H-H2O", f"[LPC({ch_label})+H-H2O]+", _add(fa, C=8, H=17, N=1, O=4, P=1), True)
                elif base == "PC" and adduct == "[M+H-H2O]+":
                    add_ion(ch_label, is_in, "LPC+H-H2O", f"[LPC({ch_label})+H-H2O]+", _add(fa, C=8, H=17, N=1, O=4, P=1), True)

    # ---- Ether chains (O- / P-) — ONLY for ether lipid classes
    if ctx["is_ether"]:
        for eth_kind, c, db_disp in _ether_candidates(ctx):
            ch_label = _chain_str(c, db_disp, ether=eth_kind)
            is_in = (eth_kind, c, db_disp) in ctx["input_ether"]
            db_tot = db_disp + (1 if eth_kind == "P" else 0)
            # Neutral alcohol ROH: C_c H_{2c-2db_tot+2} O
            if not positive:
                # Plasmenyl alkenyl oxide [R1-O]- = C_c H_{2c-2db_tot+1} O- (e.g. P-16:0 -> C16H31O- = 239.23804)
                if eth_kind == "P":
                    add_ion(ch_label, is_in, "[RO]-", f"Plasmenyl {ch_label} [RO]-", {"C": c, "H": 2 * c - 2 * db_tot + 1, "O": 1}, False)
                if not is_lyso:
                    if base == "PC":
                        # [LPC(ether X)-CH3]- = C_{c+7} H_{2c-2db_tot+17} N O6 P-
                        add_ion(ch_label, is_in, "[LPC-CH3]-", f"[LPC({ch_label})-CH3]-",
                                {"C": c + 7, "H": 2 * c - 2 * db_tot + 17, "N": 1, "O": 6, "P": 1}, False)
                    elif base == "PE":
                        # [LPE(ether X)-H]- = C_{c+5} H_{2c-2db_tot+13} N O6 P-
                        add_ion(ch_label, is_in, "[LPE-H]-", f"[LPE({ch_label})-H]-",
                                {"C": c + 5, "H": 2 * c - 2 * db_tot + 13, "N": 1, "O": 6, "P": 1}, False)
                    elif base in ("PS", "PA"):
                        add_ion(ch_label, is_in, "[LPA-H]-", f"[LPA({ch_label})-H]-",
                                {"C": c + 3, "H": 2 * c - 2 * db_tot + 8, "O": 6, "P": 1}, False)
            elif adduct == "[M+H]+" and base == "PC" and not is_lyso:
                # [LPC(ether X)+H]+ = C_{c+8} H_{2c-2db_tot+21} N O6 P+
                add_ion(ch_label, is_in, "LPC+H", f"[LPC({ch_label})+H]+",
                        {"C": c + 8, "H": 2 * c - 2 * db_tot + 21, "N": 1, "O": 6, "P": 1}, True)

    return items


def _precursor_nl_tail_ions(ctx: dict, positive: bool, adduct: str, precursor_mz: float | None) -> list[dict]:
    """Generate precursor-dependent neutral-loss tail ions (chemically feasible losses only)."""
    if precursor_mz is None or ctx["num_chains"] < 2:
        return []
    cf, base, mods = ctx["cf"], ctx["base"], ctx["mods"]
    items: list[dict] = []

    def add_nl(chain: str, is_input: bool, ion_type: str, name: str, loss_mass: float):
        mz = precursor_mz - loss_mass
        if mz <= 40.0:
            return
        items.append({
            "theo_mz": mz,
            "chain": chain,
            "is_input": is_input,
            "ion_type": ion_type,
            "name": name,
            "formula": "",
            "is_nl": True,
        })

    # Acyl chain neutral losses
    ptag = _pos_prec_tag(adduct)
    ntag = _neg_prec_tag(adduct)
    is_na_neg = adduct == "[M+Na-2H]-"
    tma = neutral_mass("C3H9N")
    aziridine = neutral_mass("C2H5N")
    serine = neutral_mass("C3H5NO2")
    na_serine = neutral_mass("C3H4NO2Na")
    glycerol = neutral_mass("C3H6O2")
    inositol = neutral_mass("C6H10O5")
    insp = neutral_mass("C6H13O9P")

    for c, db, n_o in _acyl_candidates(ctx):
        if not _nl_feasible(ctx, c, db, n_o):
            continue
        ch_label = _chain_str(c, db, n_o=n_o)
        is_in = (c, db, n_o) in ctx["input_acyl"]
        fa_m = _fa_mass(c, db, n_o)
        ket_m = _ketene_mass(c, db, n_o)
        fa_na = fa_m - ATOMIC["H"] + ATOMIC["Na"]
        fa_k = fa_m - ATOMIC["H"] + ATOMIC["K"]

        if positive:
            if base == "PC":
                if adduct in ("[M+H]+", "[M+H-H2O]+", "[M+H-2H2O]+"):
                    add_nl(ch_label, is_in, "NL ketene", f"{ptag} - {ch_label} ketene]+", ket_m)
                    add_nl(ch_label, is_in, "NL RCOOH", f"{ptag} - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOOH+TMA", f"{ptag} - {ch_label} FA - TMA]+", fa_m + tma)
                elif adduct == "[M+Na]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+Na - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOOH+TMA", f"[M+Na - {ch_label} FA - TMA]+", fa_m + tma)
                elif adduct == "[M+K]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+K - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOOH+TMA", f"[M+K - {ch_label} FA - TMA]+", fa_m + tma)
                    add_nl(ch_label, is_in, "NL RCOOK", f"[M+K - {ch_label} FA-K]+", fa_k)
                elif adduct == "[M+2Na-H]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+2Na-H - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+2Na-H - {ch_label} FA-Na]+", fa_na)
                    add_nl(ch_label, is_in, "NL RCOOH+TMA", f"[M+2Na-H - {ch_label} FA - TMA]+", fa_m + tma)
            elif base == "PE":
                if adduct == "[M+Na]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+Na - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL 43+RCOOH", f"[M+Na - C2H5N - {ch_label} FA]+", aziridine + fa_m)
                elif adduct == "[M+K]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+K - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL 43+RCOOH", f"[M+K - C2H5N - {ch_label} FA]+", aziridine + fa_m)
                    add_nl(ch_label, is_in, "NL RCOOK", f"[M+K - {ch_label} FA-K]+", fa_k)
                elif adduct == "[M+2Na-H]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+2Na-H - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+2Na-H - {ch_label} FA-Na]+", fa_na)
                    add_nl(ch_label, is_in, "NL 43+RCOOH", f"[M+2Na-H - C2H5N - {ch_label} FA]+", aziridine + fa_m)
                elif adduct in ("[M+H]+", "[M+H-H2O]+", "[M+H-2H2O]+"):
                    add_nl(ch_label, is_in, "NL ketene", f"{ptag} - {ch_label} ketene]+", ket_m)
                    add_nl(ch_label, is_in, "NL RCOOH", f"{ptag} - {ch_label} FA]+", fa_m)
            elif base == "PS":
                if adduct == "[M+Na]+":
                    add_nl(ch_label, is_in, "NL Ser+RCOOH", f"[M+Na - Serine - {ch_label} FA]+", serine + fa_m)
                elif adduct == "[M+K]+":
                    add_nl(ch_label, is_in, "NL Ser+RCOOH", f"[M+K - Serine - {ch_label} FA]+", serine + fa_m)
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+K - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOOK", f"[M+K - {ch_label} FA-K]+", fa_k)
                elif adduct == "[M+2Na-H]+":
                    add_nl(ch_label, is_in, "NL Ser+RCOOH", f"[M+2Na-H - Serine - {ch_label} FA]+", serine + fa_m)
                    add_nl(ch_label, is_in, "NL NaSer+RCOOH", f"[M+2Na-H - Na-Serine - {ch_label} FA]+", na_serine + fa_m)
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+2Na-H - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+2Na-H - {ch_label} FA-Na]+", fa_na)
                else:
                    add_nl(ch_label, is_in, "NL ketene", f"{ptag} - {ch_label} ketene]+", ket_m)
                    add_nl(ch_label, is_in, "NL RCOOH", f"{ptag} - {ch_label} FA]+", fa_m)
            elif base in ("PG", "PA", "BMP"):
                if adduct == "[M+NH4]+":
                    add_nl(ch_label, is_in, "NL NH3+RCOOH", f"[M+NH4 - NH3 - {ch_label} FA]+", _NH3 + fa_m)
                elif adduct == "[M+C3H10N]+":
                    add_nl(ch_label, is_in, "NL C3H9N+RCOOH", f"[M+C3H10N - C3H9N - {ch_label} FA]+", tma + fa_m)
                elif adduct == "[M+Na]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+Na - {ch_label} FA]+", fa_m)
                elif adduct == "[M+K]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+K - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOOK", f"[M+K - {ch_label} FA-K]+", fa_k)
                elif adduct == "[M+2Na-H]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+2Na-H - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+2Na-H - {ch_label} FA-Na]+", fa_na)
                else:
                    add_nl(ch_label, is_in, "NL RCOOH", f"{ptag} - {ch_label} FA]+", fa_m)
            elif base == "PI":
                if adduct == "[M+NH4]+":
                    add_nl(ch_label, is_in, "NL NH3+RCOOH", f"[M+NH4 - NH3 - {ch_label} FA]+", _NH3 + fa_m)
                    add_nl(ch_label, is_in, "NL NH3+InsP+RCOOH", f"[M+NH4 - NH3 - InsP - {ch_label} FA]+", _NH3 + insp + fa_m)
                elif adduct == "[M+C3H10N]+":
                    add_nl(ch_label, is_in, "NL C3H9N+RCOOH", f"[M+C3H10N - C3H9N - {ch_label} FA]+", tma + fa_m)
                    add_nl(ch_label, is_in, "NL C3H9N+InsP+RCOOH", f"[M+C3H10N - C3H9N - InsP - {ch_label} FA]+", tma + insp + fa_m)
                elif adduct == "[M+Na]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+Na - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL Ins+RCOOH", f"[M+Na - Inositol - {ch_label} FA]+", inositol + fa_m)
                elif adduct == "[M+K]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+K - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL Ins+RCOOH", f"[M+K - Inositol - {ch_label} FA]+", inositol + fa_m)
                    add_nl(ch_label, is_in, "NL RCOOK", f"[M+K - {ch_label} FA-K]+", fa_k)
                elif adduct == "[M+2Na-H]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+2Na-H - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+2Na-H - {ch_label} FA-Na]+", fa_na)
                    add_nl(ch_label, is_in, "NL Ins+RCOOH", f"[M+2Na-H - Inositol - {ch_label} FA]+", inositol + fa_m)
                else:
                    add_nl(ch_label, is_in, "NL RCOOH", f"{ptag} - {ch_label} FA]+", fa_m)
            elif base in ("TG", "DG"):
                if adduct == "[M+NH4]+":
                    add_nl(ch_label, is_in, "NL NH3+RCOOH", f"[M+NH4 - NH3 - {ch_label} FA]+", _NH3 + fa_m)
                elif adduct == "[M+C3H10N]+":
                    add_nl(ch_label, is_in, "NL C3H9N+RCOOH", f"[M+C3H10N - C3H9N - {ch_label} FA]+", tma + fa_m)
                elif adduct == "[M+Na]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+Na - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+Na - {ch_label} FA-Na]+", fa_na)
                elif adduct == "[M+K]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+K - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOOK", f"[M+K - {ch_label} FA-K]+", fa_k)
                elif adduct == "[M+2Na-H]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+2Na-H - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+2Na-H - {ch_label} FA-Na]+", fa_na)
                elif adduct in ("[M+H-H2O]+", "[M+H-2H2O]+"):
                    add_nl(ch_label, is_in, "NL ketene", f"{ptag} - {ch_label} ketene]+", ket_m)
                    add_nl(ch_label, is_in, "NL RCOOH", f"{ptag} - {ch_label} FA]+", fa_m)
                else:
                    add_nl(ch_label, is_in, "NL RCOOH", f"{ptag} - {ch_label} FA]+", fa_m)
            elif base in ("DGTS", "DGTA", "DGCC"):
                add_nl(ch_label, is_in, "NL ketene", f"{ptag} - {ch_label} ketene]+", ket_m)
                add_nl(ch_label, is_in, "NL RCOOH", f"{ptag} - {ch_label} FA]+", fa_m)
            elif cf in ("DG-Hex", "DG-Hex2", "DG-sq", "DG-HexA", "DG-Hex-ether", "DG-Hex2-ether"):
                if adduct == "[M+NH4]+":
                    add_nl(ch_label, is_in, "NL NH3+RCOOH", f"[M+NH4 - NH3 - {ch_label} FA]+", _NH3 + fa_m)
                elif adduct == "[M+C3H10N]+":
                    add_nl(ch_label, is_in, "NL C3H9N+RCOOH", f"[M+C3H10N - C3H9N - {ch_label} FA]+", tma + fa_m)
                elif adduct == "[M+Na]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+Na - {ch_label} FA]+", fa_m)
                elif adduct == "[M+K]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+K - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOOK", f"[M+K - {ch_label} FA-K]+", fa_k)
                elif adduct == "[M+2Na-H]+":
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M+2Na-H - {ch_label} FA]+", fa_m)
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+2Na-H - {ch_label} FA-Na]+", fa_na)
                else:
                    add_nl(ch_label, is_in, "NL RCOOH", f"{ptag} - {ch_label} FA]+", fa_m)
            elif base == "SM" and adduct in ("[M+H]+", "[M+H-H2O]+", "[M+H-2H2O]+", "[M+K]+", "[M+2Na-H]+"):
                add_nl(ch_label, is_in, "NL ketene", f"{ptag} - {ch_label} ketene]+", ket_m)
        else:
            if base == "PC":
                if adduct in _NEG_ADDUCT_TO_M_MINUS_CH3:
                    _, m_ch3_nl = _NEG_ADDUCT_TO_M_MINUS_CH3[adduct]
                    add_nl(ch_label, is_in, "NL ketene", f"[M-CH3 - {ch_label} ketene]-", m_ch3_nl + ket_m)
                    add_nl(ch_label, is_in, "NL RCOOH", f"[M-CH3 - {ch_label} FA]-", m_ch3_nl + fa_m)
                if adduct in _NEG_ADDUCT_TO_CHOLINE_LOSS:
                    _, chol_nl = _NEG_ADDUCT_TO_CHOLINE_LOSS[adduct]
                    add_nl(ch_label, is_in, "NL RCOOH+Choline", f"[M - Choline - {ch_label} FA]-", chol_nl + fa_m)
            elif base == "PE":
                add_nl(ch_label, is_in, "NL ketene", f"{ntag} - {ch_label} ketene]-", ket_m)
                add_nl(ch_label, is_in, "NL RCOOH", f"{ntag} - {ch_label} FA]-", fa_m)
                if is_na_neg:
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+Na-2H - {ch_label} FA-Na]-", fa_na)
            elif base in ("PG", "BMP"):
                add_nl(ch_label, is_in, "NL ketene", f"{ntag} - {ch_label} ketene]-", ket_m)
                add_nl(ch_label, is_in, "NL RCOOH", f"{ntag} - {ch_label} FA]-", fa_m)
                add_nl(ch_label, is_in, "NL ketene+Gly", f"{ntag} - Glycerol - {ch_label} ketene]-", glycerol + ket_m)
                add_nl(ch_label, is_in, "NL RCOOH+Gly", f"{ntag} - Glycerol - {ch_label} FA]-", glycerol + fa_m)
                if is_na_neg:
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+Na-2H - {ch_label} FA-Na]-", fa_na)
                    add_nl(ch_label, is_in, "NL RCOONa+Gly", f"[M+Na-2H - Glycerol - {ch_label} FA-Na]-", glycerol + fa_na)
            elif base == "PI":
                add_nl(ch_label, is_in, "NL ketene", f"{ntag} - {ch_label} ketene]-", ket_m)
                add_nl(ch_label, is_in, "NL RCOOH", f"{ntag} - {ch_label} FA]-", fa_m)
                add_nl(ch_label, is_in, "NL ketene+Ins", f"{ntag} - Inositol - {ch_label} ketene]-", inositol + ket_m)
                add_nl(ch_label, is_in, "NL RCOOH+Ins", f"{ntag} - Inositol - {ch_label} FA]-", inositol + fa_m)
                if is_na_neg:
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+Na-2H - {ch_label} FA-Na]-", fa_na)
                    add_nl(ch_label, is_in, "NL RCOONa+Ins", f"[M+Na-2H - Inositol - {ch_label} FA-Na]-", inositol + fa_na)
            elif base == "PS":
                add_nl(ch_label, is_in, "NL Ser+ketene", f"{ntag} - Serine - {ch_label} ketene]-", serine + ket_m)
                add_nl(ch_label, is_in, "NL Ser+RCOOH", f"{ntag} - Serine - {ch_label} FA]-", serine + fa_m)
                add_nl(ch_label, is_in, "NL RCOOH", f"{ntag} - {ch_label} FA]-", fa_m)
                if is_na_neg:
                    add_nl(ch_label, is_in, "NL Ser+RCOONa", f"[M+Na-2H - Serine - {ch_label} FA-Na]-", serine + fa_na)
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+Na-2H - {ch_label} FA-Na]-", fa_na)
            elif base in ("PA", "CL", "CDP", "PnC", "PnE"):
                add_nl(ch_label, is_in, "NL ketene", f"{ntag} - {ch_label} ketene]-", ket_m)
                add_nl(ch_label, is_in, "NL RCOOH", f"{ntag} - {ch_label} FA]-", fa_m)
                if is_na_neg:
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+Na-2H - {ch_label} FA-Na]-", fa_na)
            elif base == "PT":
                thr = neutral_mass("C4H7NO2")
                add_nl(ch_label, is_in, "NL Thr+ketene", f"{ntag} - Threonine - {ch_label} ketene]-", thr + ket_m)
                add_nl(ch_label, is_in, "NL Thr+RCOOH", f"{ntag} - Threonine - {ch_label} FA]-", thr + fa_m)
                add_nl(ch_label, is_in, "NL RCOOH", f"{ntag} - {ch_label} FA]-", fa_m)
            elif cf in ("FA-Gly-oacyl", "FA-GlySer-oacyl", "FA-Orn-oacyl") and n_o == 0:
                add_nl(ch_label, is_in, "NL RCOOH", f"{ntag} - {ch_label} FA]-", fa_m)
            elif cf == "FAHFA" and is_na_neg and n_o == 0:
                add_nl(ch_label, is_in, "NL RCOOH", f"[M+Na-2H - {ch_label} FA]-", fa_m)
                add_nl(ch_label, is_in, "NL RCOONa", f"[M+Na-2H - {ch_label} FA-Na]-", fa_na)
            elif cf in ("DG-Hex", "DG-Hex2", "DG-sq", "DG-HexA", "DG-Hex-ether", "DG-Hex2-ether"):
                _, add_nl_m = _NEG_ADDUCT_TO_M_MINUS_H.get(adduct, ("", 0.0))
                add_nl(ch_label, is_in, "NL ketene", f"{ntag} - {ch_label} ketene]-", add_nl_m + ket_m)
                add_nl(ch_label, is_in, "NL RCOOH", f"{ntag} - {ch_label} FA]-", add_nl_m + fa_m)
                if is_na_neg:
                    add_nl(ch_label, is_in, "NL RCOONa", f"[M+Na-2H - {ch_label} FA-Na]-", fa_na)
            elif base == "SM" and adduct in _NEG_ADDUCT_TO_M_MINUS_CH3:
                _, m_ch3_nl = _NEG_ADDUCT_TO_M_MINUS_CH3[adduct]
                add_nl(ch_label, is_in, "NL ketene", f"[M-CH3 - {ch_label} ketene]-", m_ch3_nl + ket_m)
            elif base == "Cer" and cf in ("Cer-phos", "Cer-Hex-sulf"):
                add_nl(ch_label, is_in, "NL ketene", f"{ntag} - {ch_label} ketene]-", ket_m)
                add_nl(ch_label, is_in, "NL ketene+H2O", f"{ntag} - {ch_label} ketene - H2O]-", ket_m + _H2O)

    return items


# --------------------------------------------------------------------------
# Main annotation engine
# --------------------------------------------------------------------------
def _tol(theo_mz: float, tol_abs: float, tol_ppm: float) -> float:
    """MetFrag's combined peak tolerance rule: tol_abs + theo_mz * tol_ppm * 1e-6."""
    return tol_abs + theo_mz * tol_ppm * 1e-6


def _is_even_chain(chain: str) -> bool:
    m = re.search(r"(\d+):", chain or "")
    return bool(m) and (int(m.group(1)) % 2 == 0)


_SPH_ION_PRIO = {
    "[Sph-2H2O+H]+": 0,
    "[Sph-H2O+H]+": 1,
    "[Sph-CH4O2+H]+": 1,
    "[Sph-3H2O+H]+": 2,
    "[Sph+H]+": 3,
}


def _sort_key(ann: dict) -> tuple:
    role = ann["role"]
    if role == "diagnostic":
        rank = 0 if not ann.get("generic_backbone") else 1
    elif role == "tail_input":
        rank = 2
    else:
        rank = 3
    # Prefer chain-intrinsic ions over precursor NLs; prefer intact ions over -H2O dehydration ions
    # (unless a sphingoid LCB ion is corroborated by a companion LCB ion elsewhere in the spectrum);
    # prefer corroborated LCB ions, smaller mass error, even carbon, and primary LCB ions on exact ties.
    is_nl = 1 if ann.get("_is_nl") else 0
    lcb_supported = bool(ann.get("_lcb_supported"))
    ion_type = ann.get("ion_type") or ""
    is_dehyd = 0 if lcb_supported else (1 if "-H2O" in ion_type else 0)
    lcb_sup_rank = 0 if lcb_supported else 1
    sph_prio = _SPH_ION_PRIO.get(ion_type, 3) if ann.get("_is_lcb") else 3
    return (
        rank, is_nl, is_dehyd, lcb_sup_rank,
        round(abs(ann["err_ppm"]), 2),
        0 if _is_even_chain(ann.get("chain", "")) else 1,
        sph_prio,
        ann["label"],
    )


def _dedupe_and_clean(matches: list[dict], max_other_tails: int = 4) -> list[dict]:
    """Deduplicate 2-chain duality & identical matches on a single peak, sort by priority, strip private keys."""
    if not matches:
        return []
    # 1. Collapse identical (role, chain, theo_mz rounded 4dp) when one is chain-intrinsic and one is NL for the SAME chain
    #    (e.g. symmetric PC 14:0_14:0: LPC(14:0)+H and [M+H - 14:0 ketene]+).
    by_chain: dict[tuple[str, str], list[dict]] = {}
    others: list[dict] = []
    for m in matches:
        if m["role"] in ("tail_input", "tail_other") and m.get("chain"):
            by_chain.setdefault((m["role"], m["chain"]), []).append(m)
        else:
            others.append(m)

    merged = list(others)
    for (_, _ch), group in by_chain.items():
        group.sort(key=lambda x: (1 if x.get("_is_nl") else 0, abs(x["err_ppm"])))
        kept: list[dict] = []
        for g in group:
            dup = next((k for k in kept if abs(k["theo_mz"] - g["theo_mz"]) < 5e-4), None)
            if dup is None:
                kept.append(dict(g))
            elif dup.get("_is_nl") != g.get("_is_nl") and g["name"] not in dup["name"]:
                dup["name"] = f"{dup['name']} / {g['name']}"
        merged.extend(kept)

    # Deduplicate diagnostics with identical label or near-identical theo_mz + name
    deduped: list[dict] = []
    seen_diag: set[tuple[str, float]] = set()
    for m in merged:
        if m["role"] == "diagnostic":
            key = (m["label"], round(m["theo_mz"], 4))
            if key in seen_diag:
                continue
            seen_diag.add(key)
        deduped.append(m)

    deduped.sort(key=_sort_key)

    # Cap excess tail_other matches per peak (keeps UI crisp even at wide tolerances)
    out: list[dict] = []
    other_count = 0
    for m in deduped:
        if m["role"] == "tail_other":
            if other_count >= max_other_tails:
                continue
            other_count += 1
        clean = {k: v for k, v in m.items() if not k.startswith("_")}
        out.append(clean)
    return out


def annotate_peaks(
    peaks: list[tuple[float, float]] | list[dict],
    lipid: dict | None,
    *,
    positive: bool,
    adduct: str,
    precursor_mz: float | None = None,
    tol_abs: float = 0.002,
    tol_ppm: float = 10.0,
) -> list[list[dict]]:
    """Annotate observed MS2 peaks with exact-mass Diagnostic and Tail Chain rules.

    Args:
        peaks: list of (mz, intensity) tuples or annotation dicts containing "mz".
        lipid: normalized lipid dict from mzdesk.lipid_name_map.normalize() (or None -> no matches).
        positive: True for Positive ion mode, False for Negative.
        adduct: adduct string (e.g. "[M+H]+", "[M+HCOO]-", "[M-H]-").
        precursor_mz: measured or theoretical precursor m/z (for precursor-dependent neutral losses).
        tol_abs: absolute mass tolerance in Da.
        tol_ppm: relative mass tolerance in ppm.

    Returns:
        List of annotation lists, one per input peak (same length & order as ``peaks``).
        Each annotation dict follows the PeakCard.annotations contract:
        {role, label, name, chain?, is_input_chain?, generic_backbone?, ion_type, formula?, theo_mz, err_ppm}.
    """
    n_peaks = len(peaks)
    if not n_peaks or not has_rules(lipid):
        return [[] for _ in range(n_peaks)]

    mzs = [float(p["mz"] if isinstance(p, dict) else p[0]) for p in peaks]
    ctx = _parse_input_context(lipid)
    has_input_chains = bool(ctx["input_acyl"] or ctx["input_ether"] or ctx["input_lcb"] or ctx["input_hfa"])
    prec = precursor_mz if precursor_mz is not None else theoretical_precursor_mz(lipid, adduct)

    # Precompute all diagnostic candidate ions
    diag_candidates: list[dict] = []
    for r in _diagnostic_rules(ctx, positive, adduct):
        if r["kind"] == "ion":
            theo = r["theo_mz"]
            formula = r["formula"]
        else:
            if prec is None:
                continue
            theo = prec - r["nl_mass"]
            if theo <= 40.0:
                continue
            formula = ""
        diag_candidates.append({
            "theo_mz": theo,
            "label": r["label"],
            "name": r["name"],
            "ion_type": r["ion_type"],
            "formula": formula,
            "generic_backbone": bool(r.get("generic_backbone")),
            "_is_nl": r["kind"] == "nl",
        })

    # Precompute all tail candidates (chain-intrinsic + feasible precursor NLs)
    tail_candidates = (
        _chain_intrinsic_tail_ions(ctx, positive, adduct)
        + _precursor_nl_tail_ions(ctx, positive, adduct, prec)
    )

    # Sort candidates by theo_mz for fast binary-search matching
    import bisect

    diag_candidates.sort(key=lambda d: d["theo_mz"])
    diag_mzs = [d["theo_mz"] for d in diag_candidates]

    tail_candidates.sort(key=lambda d: d["theo_mz"])
    tail_mzs = [d["theo_mz"] for d in tail_candidates]

    raw_matches: list[list[dict]] = []
    for obs_mz in mzs:
        # Don't annotate the intact precursor itself as a fragment
        if prec is not None and abs(obs_mz - prec) <= _tol(prec, tol_abs, tol_ppm):
            raw_matches.append([])
            continue

        win = _tol(obs_mz, tol_abs, tol_ppm) + 1e-4  # generous bracket, exact check per theo_mz
        matches: list[dict] = []

        # Match diagnostics
        lo = bisect.bisect_left(diag_mzs, obs_mz - win)
        hi = bisect.bisect_right(diag_mzs, obs_mz + win)
        for d in diag_candidates[lo:hi]:
            theo = d["theo_mz"]
            if abs(obs_mz - theo) <= _tol(theo, tol_abs, tol_ppm):
                err_ppm = (obs_mz - theo) / theo * 1e6
                entry = {
                    "role": "diagnostic",
                    "label": d["label"],
                    "name": d["name"],
                    "ion_type": d["ion_type"],
                    "theo_mz": round(theo, 5),
                    "err_ppm": round(err_ppm, 2),
                    "_is_nl": d["_is_nl"],
                }
                if d["formula"]:
                    entry["formula"] = d["formula"]
                if d["generic_backbone"]:
                    entry["generic_backbone"] = True
                matches.append(entry)

        # Match tail chains
        lo = bisect.bisect_left(tail_mzs, obs_mz - win)
        hi = bisect.bisect_right(tail_mzs, obs_mz + win)
        for t in tail_candidates[lo:hi]:
            theo = t["theo_mz"]
            if abs(obs_mz - theo) <= _tol(theo, tol_abs, tol_ppm):
                err_ppm = (obs_mz - theo) / theo * 1e6
                is_in = bool(t["is_input"])
                role = "tail_input" if is_in else "tail_other"
                ch = t["chain"]
                entry = {
                    "role": role,
                    "label": ch if (is_in or not has_input_chains) else f"{ch} (other)",
                    "name": t["name"],
                    "chain": ch,
                    "is_input_chain": is_in,
                    "ion_type": t["ion_type"],
                    "theo_mz": round(theo, 5),
                    "err_ppm": round(err_ppm, 2),
                    "_is_nl": t["is_nl"],
                }
                if t.get("_is_lcb"):
                    entry["_is_lcb"] = True
                if t["formula"]:
                    entry["formula"] = t["formula"]
                matches.append(entry)

        raw_matches.append(matches)

    # Mark sphingoid LCB matches corroborated by a distinct companion LCB peak in the same spectrum
    # (e.g. d18:1 [Sph-2H2O+H]+ 264.2686 corroborates d18:1 [Sph-H2O+H]+ 282.2791 over FA 18:1 amide,
    # while uncorroborated d20:0 312.3261 stays below FA 20:0 amide).
    if ctx["is_sphingo"] and positive:
        lcb_peaks: dict[tuple[str, str], set[int]] = {}
        for idx, ms in enumerate(raw_matches):
            for m in ms:
                if m.get("_is_lcb") and m.get("chain"):
                    lcb_peaks.setdefault((m["chain"], m["ion_type"]), set()).add(idx)

        def _has_other(chain: str, ion_types: tuple[str, ...], cur_idx: int) -> bool:
            return any(p != cur_idx for it in ion_types for p in lcb_peaks.get((chain, it), ()))

        for idx, ms in enumerate(raw_matches):
            for m in ms:
                if not m.get("_is_lcb") or not m.get("chain"):
                    continue
                ch, it = m["chain"], m["ion_type"]
                if ch.startswith("d"):
                    companions = ("[Sph-H2O+H]+", "[Sph-CH4O2+H]+") if it == "[Sph-2H2O+H]+" else ("[Sph-2H2O+H]+",)
                elif ch.startswith("t"):
                    companions = ("[Sph-2H2O+H]+", "[Sph-3H2O+H]+", "[Sph+H]+") if it == "[Sph-H2O+H]+" else ("[Sph-H2O+H]+", "[Sph+H]+")
                else:  # m (1-deoxy)
                    companions = ("[Sph+H]+",) if it == "[Sph-H2O+H]+" else ("[Sph-H2O+H]+",)
                if _has_other(ch, companions, idx):
                    m["_lcb_supported"] = True

    return [_dedupe_and_clean(ms) for ms in raw_matches]
