"""Single source of truth for molecular formula and adduct arithmetic across MS1.

Zero heavy dependencies at import time (pure stdlib): common organic / MS elements use exact
AME2020/IUPAC monoisotopic masses matching IsoSpecPy.PeriodicTbl, and all remaining elements
of the periodic table are loaded lazily from IsoSpecPy.PeriodicTbl on first lookup.

Conventions:
  - Monoisotopic mass of an element = mass of its most abundant natural isotope
    (11B, 79Br, 35Cl, 12C, 1H, ...), matching IsoSpecPy and PubChem.
  - Ion m/z = (sum(mono_mass(el) * count) - z * ELECTRON) / |z|.
  - Isotope labels (D, T, [13C], ...) and zero-count elements (C0) are rejected with ValueError.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from functools import lru_cache

ELECTRON = 0.00054857990946
ISOTOPE_LABELS = {"D", "T"}
MAX_ATOMS = 3000

# IsoSpecPy internal pseudo-symbols (electron, negative electron, proton) are not chemical elements.
_NON_ELEMENTS = frozenset({"E", "Me", "Pn"})

# Exact most-abundant-isotope masses from IsoSpecPy.PeriodicTbl (AME2020/IUPAC), so common
# formulas and adducts do not even need to import IsoSpecPy.
_FALLBACK_MONO: dict[str, float] = {
    "C": 12.0,
    "H": 1.00782503227,
    "N": 14.0030740042,
    "O": 15.9949146202,
    "P": 30.9737619986,
    "S": 31.9720711741,
    "F": 18.9984031637,
    "Cl": 34.96885273,
    "Br": 78.9183381,
    "I": 126.904473,
    "Na": 22.989769282,
    "K": 38.963706493,
    "B": 11.0093053,
    "Si": 27.9769265353,
    "Li": 7.016003443,
}

# Named solvent / additive aliases used in mass-spectrometry adduct strings.
_ADDUCT_ALIASES: dict[str, str] = {
    "ACN": "C2H3N",
    "CH3CN": "C2H3N",
    "FA": "CH2O2",
    "HCOO": "CHO2",
    "Hac": "C2H4O2",
    "HAc": "C2H4O2",
    "AcOH": "C2H4O2",
    "CH3COO": "C2H3O2",
    "Ac": "C2H3O2",
    "OAc": "C2H3O2",
    "MeOH": "CH4O",
    "CH3OH": "CH4O",
    "DMSO": "C2H6OS",
    "IsoProp": "C3H8O",
    "IPA": "C3H8O",
    "TFA": "C2HF3O2",
}

_FORMULA_SYNTAX_RE = re.compile(r"^(?:[A-Z][a-z]?\d*)+$")
_ELEMENT_TOKEN_RE = re.compile(r"([A-Z][a-z]?)(\d*)")
# Charge suffixes with an explicit delimiter (space or ^) accept both '2+' and '+2'.
_DELIM_NUM_SIGN_RE = re.compile(r"(?:\s+|\^)(\d*)([+-])$")
_DELIM_SIGN_NUM_RE = re.compile(r"(?:\s+|\^)([+-])(\d*)$")
# Undelimited trailing charge only parses sign-first ([+-]\d*), so 'O2+' keeps '2' on O2.
_TRAIL_SIGN_NUM_RE = re.compile(r"([+-])(\d*)$")

_ADDUCT_OUTER_RE = re.compile(r"^\[(\d*)M([^\]]*)\](\d*)([+-])$")
_ADDUCT_TERMS_RE = re.compile(r"^(?:[+-][A-Za-z0-9]+)+$")
_ADDUCT_TERM_RE = re.compile(r"([+-])([A-Za-z0-9]+)")
_ADDUCT_COEFF_RE = re.compile(r"^(\d*)([A-Za-z][A-Za-z0-9]*)$")


@lru_cache(maxsize=1)
def _periodic_mono_table() -> dict[str, float]:
    """Lazily load the full most-abundant-isotope mass table from IsoSpecPy.PeriodicTbl."""
    table = dict(_FALLBACK_MONO)
    try:
        from IsoSpecPy import PeriodicTbl
    except ImportError:
        return table
    masses = PeriodicTbl.symbol_to_masses
    probs = PeriodicTbl.symbol_to_probs
    for sym, sym_masses in masses.items():
        if sym in ISOTOPE_LABELS or sym in _NON_ELEMENTS:
            continue
        sym_probs = probs[sym]
        if not sym_masses or not sym_probs:
            continue
        best = max(range(len(sym_probs)), key=sym_probs.__getitem__)
        table[sym] = float(sym_masses[best])
    return table


def _is_known_element(element: str) -> bool:
    if element in ISOTOPE_LABELS or element in _NON_ELEMENTS:
        return False
    if element in _FALLBACK_MONO:
        return True
    return element in _periodic_mono_table()


@lru_cache(maxsize=None)
def mono_mass(element: str) -> float:
    """Monoisotopic mass (most abundant natural isotope, Da) of ``element``."""
    if element in ISOTOPE_LABELS or element in _NON_ELEMENTS:
        raise ValueError(f"Unknown element or isotope label {element!r}.")
    mass = _FALLBACK_MONO.get(element)
    if mass is not None:
        return mass
    table = _periodic_mono_table()
    if element not in table:
        raise ValueError(f"Unknown element or isotope label {element!r}.")
    return table[element]


def parse_formula(
    formula: str,
    *,
    allow_charge: bool = True,
    max_atoms: int = MAX_ATOMS,
) -> tuple[dict[str, int], int]:
    """Parse a plain chemical formula into ``({element: count}, charge)``.

    Supports repeated elements (e.g. ``CH3COOH`` -> ``{'C': 2, 'H': 4, 'O': 2}``) and, when
    ``allow_charge=True``, trailing charge notation: ``+``, ``-``, ``+2``, ``-2``, `` 2+``,
    ``^2+``, `` 2-``, ``^2-``. Never steals an element count (``C8H10N4O2+`` -> ``O2`` with
    charge ``+1``). Rejects zero-count elements (``C0``), isotope labels (``D``, ``T``,
    ``[13C]``), unknown elements, empty formulas, and formulas exceeding ``max_atoms``.
    """
    if not isinstance(formula, str):
        raise ValueError(f"Invalid formula {formula!r}.")
    s = formula.strip()
    if not s:
        raise ValueError("Empty formula.")

    charge = 0
    if allow_charge:
        m = _DELIM_NUM_SIGN_RE.search(s)
        if m:
            mag_str, sign = m.group(1), m.group(2)
            mag = int(mag_str) if mag_str else 1
            if mag <= 0:
                raise ValueError(f"Invalid charge in formula {formula!r}.")
            charge = mag if sign == "+" else -mag
            s = s[:m.start()]
        else:
            m = _DELIM_SIGN_NUM_RE.search(s) or _TRAIL_SIGN_NUM_RE.search(s)
            if m:
                sign, mag_str = m.group(1), m.group(2)
                mag = int(mag_str) if mag_str else 1
                if mag <= 0:
                    raise ValueError(f"Invalid charge in formula {formula!r}.")
                charge = mag if sign == "+" else -mag
                s = s[:m.start()]

    if not s:
        raise ValueError("Empty formula.")
    if not _FORMULA_SYNTAX_RE.fullmatch(s):
        raise ValueError(
            f"Cannot read the formula {formula!r}. Use plain element symbols and counts, "
            "e.g. C8H10N4O2 (no isotope labels)."
        )

    counts: dict[str, int] = {}
    for el, n_str in _ELEMENT_TOKEN_RE.findall(s):
        if n_str:
            n = int(n_str)
            if n <= 0:
                raise ValueError(
                    f"Formula {formula!r} must have positive atom counts (got {n} for {el!r})."
                )
        else:
            n = 1
        if not _is_known_element(el):
            raise ValueError(
                f"Unknown element or isotope label {el!r} in {formula!r}. "
                "Isotope labels such as D are not supported."
            )
        counts[el] = counts.get(el, 0) + n

    total = sum(counts.values())
    if total <= 0:
        raise ValueError("Empty formula.")
    if max_atoms is not None and total > max_atoms:
        raise ValueError(f"{formula!r} has too many atoms for an isotope pattern (limit {max_atoms}).")
    return counts, charge


def format_formula(counts: dict[str, int], charge: int = 0) -> str:
    """Format element counts in Hill order (C, H first then alphabetical) with charge suffix.

    Charge suffix: ``0 -> ""``, ``+1 -> "+"``, ``-1 -> "-"``, ``+2 -> " 2+"``, ``-2 -> " 2-"``.
    """
    pos_counts: dict[str, int] = {}
    for el, n in counts.items():
        if n < 0:
            raise ValueError(f"Negative atom count for {el!r}: {n}.")
        if n > 0:
            pos_counts[el] = n
    order = [e for e in ("C", "H") if e in pos_counts] + sorted(
        e for e in pos_counts if e not in ("C", "H")
    )
    body = "".join(f"{e}{pos_counts[e] if pos_counts[e] != 1 else ''}" for e in order)
    if charge == 0:
        return body
    if charge == 1:
        return body + "+"
    if charge == -1:
        return body + "-"
    return f"{body} {abs(charge)}{'+' if charge > 0 else '-'}"


@dataclass(frozen=True)
class AdductSpec:
    """Parsed MS adduct specification."""

    name: str
    mult: int
    delta: dict[str, int]
    charge: int
    delta_mass: float


@lru_cache(maxsize=256)
def _parse_adduct_cached(s: str) -> AdductSpec | None:
    m = _ADDUCT_OUTER_RE.fullmatch(s)
    if not m:
        return None
    m_str, terms_str, z_str, sign = m.groups()
    mult = int(m_str) if m_str else 1
    z_mag = int(z_str) if z_str else 1
    if mult <= 0 or z_mag <= 0:
        return None
    charge = z_mag if sign == "+" else -z_mag

    delta: dict[str, int] = {}
    if terms_str:
        if not _ADDUCT_TERMS_RE.fullmatch(terms_str):
            return None
        for op, body in _ADDUCT_TERM_RE.findall(terms_str):
            cm = _ADDUCT_COEFF_RE.fullmatch(body)
            if not cm:
                return None
            coeff_str, species = cm.groups()
            coeff = int(coeff_str) if coeff_str else 1
            if coeff <= 0:
                return None
            species_formula = _ADDUCT_ALIASES.get(species, species)
            try:
                sp_counts, _ = parse_formula(species_formula, allow_charge=False)
            except ValueError:
                return None
            sign_val = 1 if op == "+" else -1
            for el, count in sp_counts.items():
                delta[el] = delta.get(el, 0) + sign_val * coeff * count
        delta = {el: n for el, n in delta.items() if n != 0}

    delta_mass = sum(mono_mass(el) * n for el, n in delta.items())
    return AdductSpec(name=s, mult=mult, delta=delta, charge=charge, delta_mass=delta_mass)


def parse_adduct(adduct: str) -> AdductSpec | None:
    """Parse an adduct notation such as ``[M+H]+``, ``[2M+Na]+``, ``[M+ACN+H]+``, ``[M+2H]2+``,
    ``[M]+``, ``[M]2-``, returning an ``AdductSpec`` or ``None`` if invalid."""
    if not isinstance(adduct, str):
        return None
    s = adduct.strip()
    if not s:
        return None
    return _parse_adduct_cached(s)


def ion_composition(formula: str, adduct: str) -> tuple[dict[str, int], int]:
    """Return ``(ion_counts, charge)`` for neutral/parent ``formula`` observed as ``adduct``.

    Raises ``ValueError`` if the formula or adduct is invalid, if the adduct removes atoms
    the formula lacks, if no atoms remain, or if the resulting ion exceeds ``MAX_ATOMS``.
    """
    counts, _ = parse_formula(formula)
    spec = parse_adduct(adduct)
    if spec is None:
        raise ValueError(f"Unknown adduct {adduct}.")
    ion_counts = {el: n * spec.mult for el, n in counts.items()}
    for el, n in spec.delta.items():
        ion_counts[el] = ion_counts.get(el, 0) + n
    if any(n < 0 for n in ion_counts.values()):
        raise ValueError(
            f"{formula} cannot form {adduct} (the adduct removes atoms the formula does not have)."
        )
    ion_counts = {el: n for el, n in ion_counts.items() if n > 0}
    if not ion_counts:
        raise ValueError(f"{formula} cannot form {adduct} (no atoms remain in the ion).")
    if sum(ion_counts.values()) > MAX_ATOMS:
        raise ValueError(
            f"{formula} as {adduct} has too many atoms for an isotope pattern (limit {MAX_ATOMS})."
        )
    return ion_counts, spec.charge


def can_form_adduct(formula: str, adduct: str, *, charge: int = 0) -> bool:
    """True iff ``formula`` (with optional intrinsic ``charge``) can validly form ``adduct``.

    Permanently charged species (``charge != 0`` or charged formula) only match intact
    ``[M]+`` / ``[M]-`` / ``[M]2+`` / ``[M]2-`` / ... of the exact same charge.
    """
    spec = parse_adduct(adduct)
    if spec is None:
        return False
    try:
        _, parsed_charge = parse_formula(formula)
    except ValueError:
        return False
    eff_charge = charge if charge != 0 else parsed_charge
    if eff_charge != 0:
        if spec.mult != 1 or spec.delta or spec.charge != eff_charge:
            return False
    try:
        ion_composition(formula, adduct)
    except ValueError:
        return False
    return True


def ion_mz_and_formula(formula: str, adduct: str) -> tuple[float, str]:
    """Return ``(monoisotopic_mz, formatted_ion_formula)`` for ``formula`` as ``adduct``."""
    counts, z = ion_composition(formula, adduct)
    mass = sum(mono_mass(el) * n for el, n in counts.items())
    return (mass - z * ELECTRON) / abs(z), format_formula(counts, z)


def ion_mz_from_mass(mass: float, adduct: str) -> float | None:
    """Theoretical m/z of an ion formed from monoisotopic ``mass`` (Da) as ``adduct``, or ``None``."""
    spec = parse_adduct(adduct)
    if spec is None:
        return None
    return (spec.mult * float(mass) + spec.delta_mass - spec.charge * ELECTRON) / abs(spec.charge)


def mass_from_ion_mz(mz: float, adduct: str) -> float | None:
    """Inverse of ``ion_mz_from_mass``: neutral monoisotopic mass (Da) for ion ``mz`` as ``adduct``."""
    spec = parse_adduct(adduct)
    if spec is None:
        return None
    return (float(mz) * abs(spec.charge) + spec.charge * ELECTRON - spec.delta_mass) / spec.mult


def ppm_error(observed: float, theoretical: float) -> float:
    """Conventional mass error ``(observed - theoretical) / theoretical`` in ppm."""
    return (observed - theoretical) / theoretical * 1e6
