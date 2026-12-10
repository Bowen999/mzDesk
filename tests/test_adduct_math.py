"""Unit tests for mzdesk.ms1.adduct_math: pure-stdlib formula & adduct arithmetic."""
from __future__ import annotations

import subprocess
import sys

import pytest

from mzdesk import spec
from mzdesk.ms1 import adduct_math as am


# ---------------------------------------------------------------- cold import
def test_cold_import_is_pure_stdlib_without_msbuddy_or_isospecpy():
    """Importing adduct_math and computing common organic ions never pulls in msbuddy or IsoSpecPy."""
    script = (
        "import sys\n"
        "import mzdesk.ms1.adduct_math as am\n"
        "for heavy in ('msbuddy', 'IsoSpecPy', 'rdkit', 'numpy'):\n"
        "    assert heavy not in sys.modules, f'{heavy} imported at module load'\n"
        "mz, ion_f = am.ion_mz_and_formula('C8H10N4O2', '[M+H]+')\n"
        "assert abs(mz - 195.087652) < 1e-5 and ion_f == 'C8H11N4O2+'\n"
        "am.ion_mz_and_formula('C14H10BNO3', '[M-H]-')\n"
        "am.ion_mz_and_formula('C4H12Si', '[M+Na]+')\n"
        "assert 'msbuddy' not in sys.modules\n"
        "assert 'IsoSpecPy' not in sys.modules\n"
        "# Non-fallback elements load IsoSpecPy lazily and still never touch msbuddy\n"
        "se_mz, se_f = am.ion_mz_and_formula('C5H11NO2Se', '[M+H]+')\n"
        "assert se_mz > 197.0 and se_f == 'C5H12NO2Se+'\n"
        "assert 'msbuddy' not in sys.modules\n"
    )
    proc = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stderr or proc.stdout


def test_mono_mass_matches_isospecpy_most_abundant_isotope():
    from IsoSpecPy import PeriodicTbl

    for el in ("C", "H", "N", "O", "P", "S", "F", "Cl", "Br", "I", "Na", "K", "B", "Si", "Li", "Se", "Fe", "Zn"):
        masses = PeriodicTbl.symbol_to_masses[el]
        probs = PeriodicTbl.symbol_to_probs[el]
        expected = float(masses[max(range(len(probs)), key=probs.__getitem__)])
        assert am.mono_mass(el) == pytest.approx(expected, abs=1e-12), el

    for bad in ("D", "T", "E", "Me", "Pn", "Xx", ""):
        with pytest.raises(ValueError):
            am.mono_mass(bad)


# ---------------------------------------------------------------- parse_formula
@pytest.mark.parametrize(
    "raw, expected_counts, expected_charge",
    [
        ("C8H10N4O2", {"C": 8, "H": 10, "N": 4, "O": 2}, 0),
        ("  C8H10N4O2  ", {"C": 8, "H": 10, "N": 4, "O": 2}, 0),
        ("CH3COOH", {"C": 2, "H": 4, "O": 2}, 0),
        ("CH3CH2OH", {"C": 2, "H": 6, "O": 1}, 0),
        ("CO", {"C": 1, "O": 1}, 0),
        ("HCl", {"H": 1, "Cl": 1}, 0),
        ("NaCl", {"Na": 1, "Cl": 1}, 0),
        ("C14H10BNO3", {"C": 14, "H": 10, "B": 1, "N": 1, "O": 3}, 0),
        ("C4H12Si", {"C": 4, "H": 12, "Si": 1}, 0),
        ("C5H11NO2Se", {"C": 5, "H": 11, "N": 1, "O": 2, "Se": 1}, 0),
        # Charged formulas
        ("C5H14NO+", {"C": 5, "H": 14, "N": 1, "O": 1}, 1),
        ("C2H3O2-", {"C": 2, "H": 3, "O": 2}, -1),
        ("C8H10N4O2+", {"C": 8, "H": 10, "N": 4, "O": 2}, 1),   # keeps '2' on O2
        ("C12H14N2+2", {"C": 12, "H": 14, "N": 2}, 2),
        ("SO4-2", {"S": 1, "O": 4}, -2),
        ("SO4 2-", {"S": 1, "O": 4}, -2),
        ("SO4^2-", {"S": 1, "O": 4}, -2),
        ("SO4 -2", {"S": 1, "O": 4}, -2),
        ("SO4^-2", {"S": 1, "O": 4}, -2),
        ("C8H12N4O2 2+", {"C": 8, "H": 12, "N": 4, "O": 2}, 2),
        ("C8H12N4O2^2+", {"C": 8, "H": 12, "N": 4, "O": 2}, 2),
    ],
)
def test_parse_formula_valid(raw, expected_counts, expected_charge):
    counts, charge = am.parse_formula(raw)
    assert counts == expected_counts and charge == expected_charge


@pytest.mark.parametrize(
    "bad",
    [
        "C0",
        "C0H4",
        "H2O0",
        "C6H5D",
        "C6H5T",
        "[13C]H4",
        "Xx2",
        "Me",
        "E",
        "Pn",
        "C6H5E",
        "",
        "   ",
        "+",
        "2+",
        "SO4 0-",
        "SO4+0",
        "C3001",
    ],
)
def test_parse_formula_rejects_invalid(bad):
    with pytest.raises(ValueError):
        am.parse_formula(bad)


def test_parse_formula_options_and_types():
    with pytest.raises(ValueError):
        am.parse_formula("C5H14NO+", allow_charge=False)
    with pytest.raises(ValueError):
        am.parse_formula("SO4 2-", allow_charge=False)
    with pytest.raises(ValueError):
        am.parse_formula("C12H22O11", max_atoms=10)
    with pytest.raises(ValueError):
        am.parse_formula(None)  # type: ignore[arg-type]


# ---------------------------------------------------------------- format_formula
@pytest.mark.parametrize(
    "counts, z, expected",
    [
        ({"O": 2, "N": 4, "H": 10, "C": 8}, 0, "C8H10N4O2"),
        ({"C": 8, "H": 11, "N": 4, "O": 2}, 1, "C8H11N4O2+"),
        ({"C": 8, "H": 9, "N": 4, "O": 2}, -1, "C8H9N4O2-"),
        ({"C": 8, "H": 12, "N": 4, "O": 2}, 2, "C8H12N4O2 2+"),
        ({"C": 8, "H": 8, "N": 4, "O": 2}, -2, "C8H8N4O2 2-"),
        ({"S": 1, "O": 4}, -2, "O4S 2-"),
        ({"H": 1, "Cl": 1}, 0, "HCl"),
        ({"C": 1, "H": 4, "O": 0}, 0, "CH4"),
    ],
)
def test_format_formula_and_round_trip(counts, z, expected):
    formatted = am.format_formula(counts, z)
    assert formatted == expected
    nonzero = {el: n for el, n in counts.items() if n > 0}
    assert am.parse_formula(formatted) == (nonzero, z)


def test_format_formula_rejects_negative_counts():
    with pytest.raises(ValueError):
        am.format_formula({"C": 1, "H": -1}, 0)


# ---------------------------------------------------------------- adducts & m/z arithmetic
def _neutral_mass(formula: str) -> float:
    counts, _ = am.parse_formula(formula)
    return sum(am.mono_mass(el) * n for el, n in counts.items())


ALL_MASTER_ADDUCTS = spec.ADDUCTS_POS[1:] + spec.ADDUCTS_NEG[1:]


@pytest.mark.parametrize(
    "adduct, mult, delta, charge",
    [
        ("[M+H]+", 1, {"H": 1}, 1),
        ("[M+Na]+", 1, {"Na": 1}, 1),
        ("[M+K]+", 1, {"K": 1}, 1),
        ("[M+NH4]+", 1, {"N": 1, "H": 4}, 1),
        ("[M]+", 1, {}, 1),
        ("[M+H-H2O]+", 1, {"H": -1, "O": -1}, 1),
        ("[M+H-2H2O]+", 1, {"H": -3, "O": -2}, 1),
        ("[M+ACN+H]+", 1, {"C": 2, "H": 4, "N": 1}, 1),
        ("[2M+H]+", 2, {"H": 1}, 1),
        ("[M+2H]2+", 1, {"H": 2}, 2),
        ("[M-H]-", 1, {"H": -1}, -1),
        ("[M+Cl]-", 1, {"Cl": 1}, -1),
        ("[M+HCOO]-", 1, {"C": 1, "H": 1, "O": 2}, -1),
        ("[M+FA-H]-", 1, {"C": 1, "H": 1, "O": 2}, -1),
        ("[M+CH3COO]-", 1, {"C": 2, "H": 3, "O": 2}, -1),
        ("[M]-", 1, {}, -1),
        ("[M-H-H2O]-", 1, {"H": -3, "O": -1}, -1),
        ("[M-H-CO2]-", 1, {"C": -1, "H": -1, "O": -2}, -1),
        ("[2M-H]-", 2, {"H": -1}, -1),
        ("[M-2H]2-", 1, {"H": -2}, -2),
    ],
)
def test_parse_adduct_specs(adduct, mult, delta, charge):
    parsed = am.parse_adduct(adduct)
    assert parsed is not None
    assert (parsed.name, parsed.mult, parsed.delta, parsed.charge) == (adduct, mult, delta, charge)
    expected_delta_mass = sum(am.mono_mass(el) * n for el, n in delta.items())
    assert parsed.delta_mass == pytest.approx(expected_delta_mass, abs=1e-12)


@pytest.mark.parametrize("adduct", ALL_MASTER_ADDUCTS)
def test_all_master_adducts_composition_mz_and_inverse_round_trip(adduct):
    """Glucose (C6H12O6) can form every positive and negative master-list adduct."""
    formula = "C6H12O6"
    m_neutral = _neutral_mass(formula)
    parsed = am.parse_adduct(adduct)
    assert parsed is not None

    counts, z = am.ion_composition(formula, adduct)
    assert z == parsed.charge

    mz_formula, ion_str = am.ion_mz_and_formula(formula, adduct)
    assert ion_str == am.format_formula(counts, z)
    assert am.parse_formula(ion_str) == (counts, z)

    mz_mass = am.ion_mz_from_mass(m_neutral, adduct)
    expected = (parsed.mult * m_neutral + parsed.delta_mass - z * am.ELECTRON) / abs(z)
    assert mz_formula == pytest.approx(expected, abs=1e-12)
    assert mz_mass == pytest.approx(expected, abs=1e-12)
    assert am.mass_from_ion_mz(mz_mass, adduct) == pytest.approx(m_neutral, abs=1e-12)


@pytest.mark.parametrize(
    "formula, adduct, expected_ion_formula",
    [
        ("C8H10N4O2", "[M+H]+", "C8H11N4O2+"),
        ("C8H10N4O2", "[M]-", "C8H10N4O2-"),
        ("C8H10N4O2", "[M+2H]2+", "C8H12N4O2 2+"),
        ("C6H12O6", "[M-2H]2-", "C6H10O6 2-"),
        ("C8H10N4O2", "[M+ACN+H]+", "C10H14N5O2+"),
        ("C6H12O6", "[M+H-2H2O]+", "C6H9O4+"),
        ("C6H12O6", "[M-H-CO2]-", "C5H11O4-"),
        ("C8H10N4O2", "[2M+H]+", "C16H21N8O4+"),
        ("C8H10N4O2", "[2M-H]-", "C16H19N8O4-"),
    ],
)
def test_specific_ion_formulas(formula, adduct, expected_ion_formula):
    mz, ion_str = am.ion_mz_and_formula(formula, adduct)
    assert ion_str == expected_ion_formula
    assert mz == pytest.approx(am.ion_mz_from_mass(_neutral_mass(formula), adduct), abs=1e-12)


@pytest.mark.parametrize(
    "formula, adduct, expected_ion_formula",
    [
        ("C14H10BNO3", "[M+H]+", "C14H11BNO3+"),
        ("C14H10BNO3", "[M-H]-", "C14H9BNO3-"),
        ("C4H12Si", "[M+H]+", "C4H13Si+"),
        ("C4H12Si", "[M]+", "C4H12Si+"),
        ("C5H11NO2Se", "[M+H]+", "C5H12NO2Se+"),
        ("C5H11NO2Se", "[M-H]-", "C5H10NO2Se-"),
    ],
)
def test_all_element_support_b_si_se(formula, adduct, expected_ion_formula):
    mz, ion_str = am.ion_mz_and_formula(formula, adduct)
    assert ion_str == expected_ion_formula
    m_neutral = _neutral_mass(formula)
    assert mz == pytest.approx(am.ion_mz_from_mass(m_neutral, adduct), abs=1e-12)
    assert am.mass_from_ion_mz(mz, adduct) == pytest.approx(m_neutral, abs=1e-12)


@pytest.mark.parametrize("bad", ["", "   ", "Auto", "M+H", "[M+Xx]+", "[0M+H]+", "[M+H]0+", "[M+0H]+", "[M+D]+", None])
def test_invalid_adducts(bad):
    assert am.parse_adduct(bad) is None
    assert am.ion_mz_from_mass(194.080376, bad) is None
    assert am.mass_from_ion_mz(195.087652, bad) is None
    with pytest.raises(ValueError):
        am.ion_composition("C8H10N4O2", bad)
    with pytest.raises(ValueError):
        am.ion_mz_and_formula("C8H10N4O2", bad)


def test_ion_composition_errors():
    with pytest.raises(ValueError, match="removes atoms"):
        am.ion_composition("C10H14", "[M+H-H2O]+")
    with pytest.raises(ValueError, match="no atoms remain"):
        am.ion_composition("H", "[M-H]-")
    with pytest.raises(ValueError, match="too many atoms"):
        am.ion_composition("C1600", "[2M+H]+")


# ---------------------------------------------------------------- can_form_adduct & ppm_error
@pytest.mark.parametrize(
    "formula, adduct, charge, expected",
    [
        ("C10H14", "[M+H-H2O]+", 0, False),
        ("C6Cl6", "[M-H]-", 0, False),
        ("C12H14N2", "[M]+", 2, False),
        ("C12H14N2", "[M]2+", 2, True),
        ("C2H3O2", "[M]-", -1, True),
        ("C2H3O2", "[M-H]-", -1, False),
        ("C2H3O2", "[M]+", -1, False),
        # Intrinsic charge parsed from the formula string
        ("C5H14NO+", "[M]+", 0, True),
        ("C5H14NO+", "[M+H]+", 0, False),
        ("C2H3O2-", "[M]-", 0, True),
        ("C2H3O2-", "[M-H]-", 0, False),
        ("SO4 2-", "[M]2-", 0, True),
        ("SO4 2-", "[M]-", 0, False),
        # Neutral formulas and invalid inputs
        ("C8H10N4O2", "[M+H]+", 0, True),
        ("C6H12O6", "[M+H-2H2O]+", 0, True),
        ("H", "[M-H]-", 0, False),
        ("Xx2", "[M+H]+", 0, False),
        ("C8H10N4O2", "not-an-adduct", 0, False),
    ],
)
def test_can_form_adduct(formula, adduct, charge, expected):
    assert am.can_form_adduct(formula, adduct, charge=charge) is expected


def test_ppm_error():
    assert am.ppm_error(200.0, 200.0) == 0.0
    assert am.ppm_error(200.002, 200.0) == pytest.approx(10.0, abs=1e-9)
    assert am.ppm_error(199.999, 200.0) == pytest.approx(-5.0, abs=1e-9)
