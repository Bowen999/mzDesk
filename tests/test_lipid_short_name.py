"""Lipid Short Name 页：拷进来的 lipid_name_map（版本、和源包逐项一致、数据文件、没有绝对导入）、runner 输出、示意结构（分子式、手性、高亮、SVG）、错误输入。

和源包的对照用固定的 golden 文件（tests/fixtures/lipid/name_map_golden.json，由源包 0.4.0 生成，421 个名字），不依赖仓库外的路径。
示意结构的 golden（illustration_golden.json）是当前代码的输出，防止画法被无意改动；改画法时重新生成。
分子式有独立的参照：reference_formulas.json 是 LIPID+ 参考表里已知结构的分子式（按 L1 名），画出的结构必须同分子式；画出来之前还有一道按"类常数 + 总量"的核对。
"""
import json
import re
import time
import xml.dom.minidom
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from rdkit import Chem
from rdkit.Chem import AllChem, rdCIPLabeler
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from mzdesk import spec
from mzdesk.api import verdicts
from mzdesk.api.app import app
from mzdesk.api.common import InputError
from mzdesk.api.runners import RUNNERS
from mzdesk.api.runners import lipid as lipid_page
from mzdesk.api.runners.lipid import run_lipid_short_name
from mzdesk.lipid import draw, structure as ls, texts
from mzdesk.lipid_name_map import __version__ as NAME_MAP_VERSION, contract, lm, normalize, reasons

HERE = Path(__file__).parent
GOLDEN = json.loads((HERE / "fixtures/lipid/name_map_golden.json").read_text(encoding="utf-8"))
ILLUSTRATIONS = json.loads((HERE / "fixtures/lipid/illustration_golden.json").read_text(encoding="utf-8"))
ILLUSTRATIONS_ASSUMPTIONS = [a for v in ILLUSTRATIONS.values() for a in v.get("assumptions", [])]
REFERENCE_FORMULAS = json.loads((HERE / "fixtures/lipid/reference_formulas.json").read_text(encoding="utf-8"))
PACKAGE = Path(ls.__file__).resolve().parents[1] / "lipid_name_map"
client = TestClient(app)


def canon(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def run(name):
    return run_lipid_short_name({"name": name})["outputs"]


def cip(mol):
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    return [a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")], [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")]


# ---------------------------------------------------------------- the copied package
def test_vendored_package_version_and_location():
    assert NAME_MAP_VERSION == "0.4.0"
    assert (PACKAGE / "__init__.py").is_file() and (PACKAGE / "VENDORED.md").is_file()
    assert "mzdesk" in str(PACKAGE) and PACKAGE.name == "lipid_name_map"


def test_vendored_package_matches_the_source_package_on_golden_names():
    assert GOLDEN["version"] == "0.4.0" and len(GOLDEN["results"]) >= 200
    wrong = []
    for want in GOLDEN["results"]:
        got = normalize(want["input"])
        for key, value in want.items():
            if got[key] != value:
                wrong.append((want["input"], key, got[key], value))
    assert not wrong, wrong[:10]


def test_golden_covers_every_status_and_level():
    statuses = {r["status"] for r in GOLDEN["results"]}
    levels = {r["level"] for r in GOLDEN["results"]}
    assert statuses == {"ok", "rejected", "unsupported"} and levels == {0, 1, 2, 3}


def test_vendored_package_has_no_absolute_self_import_and_finds_its_data():
    """Relative imports only (a vendored copy must not need a top-level lipid_name_map), and every data file is inside the package."""
    absolute = re.compile(r"^\s*(?:from|import)\s+lipid_name_map\b", re.M)
    offenders = [str(p.relative_to(PACKAGE)) for p in PACKAGE.rglob("*.py") if absolute.search(p.read_text(encoding="utf-8"))]
    assert not offenders, offenders
    data = [p for p in (PACKAGE / "data").rglob("*") if p.is_file()]
    assert len(data) >= 19 and {p.suffix for p in data} == {".csv", ".json"}
    for module_path in (lm.CSV_PATH, contract.VOCAB_PATH):
        assert PACKAGE in module_path.parents and module_path.is_file()


def test_package_data_pattern_covers_the_data_files():
    text = (HERE.parent / "pyproject.toml").read_text(encoding="utf-8")
    assert '"lipid_name_map/data/**/*"' in text


# ---------------------------------------------------------------- names and texts
def test_every_reason_code_and_flag_has_a_sentence():
    for name in ("PC 16:0/18:1", "SM 34:1;O2", "Cer 18:1;O2/24:0", "TG 52:3", "FA 20:4;OH", "CE 18:1", "CoQ9", "ST 24:1;O4;Phe"):
        normalize(name)                                  # loads every family, which registers its flags
    assert set(reasons.REASONS) <= set(texts.REASON_TEXT), set(reasons.REASONS) - set(texts.REASON_TEXT)
    assert set(contract.all_flags()) <= set(texts.FLAG_TEXT), set(contract.all_flags()) - set(texts.FLAG_TEXT)
    assert set(lm.LM_REASONS) <= set(texts.LM_REASON_TEXT), set(lm.LM_REASONS) - set(texts.LM_REASON_TEXT)
    assert all(t.endswith(".") and len(t) < 110 for t in [*texts.REASON_TEXT.values(), *texts.FLAG_TEXT.values(), *texts.LM_REASON_TEXT.values()])


@pytest.mark.parametrize("name, plus, maps", [
    ("PC 16:0/18:1", {"L1": "PC 34:1", "L2": "PC 16:0_18:1", "L3": "PC 16:0_18:1"}, {"Species": "PC 34:1", "Molecular species": "PC 16:0_18:1", "Structural species": "PC 16:0/18:1"}),
    ("PC 34:1", {"L1": "PC 34:1"}, {"Species": "PC 34:1"}),
    ("LPC 18:1", {"L1": "PC-lyso 18:1", "L2": "PC-lyso 18:1", "L3": "PC-lyso 18:1"}, {"Species": "LPC 18:1", "Molecular species": "LPC 18:1"}),
    ("PE P-18:0/20:4", {"L1": "PE-ether 38:5", "L2": "PE-ether 18:1_20:4", "L3": "PE-ether O-18:1;P_20:4"}, {"Species": "PE O-38:5", "Molecular species": "PE P-18:0_20:4", "Structural species": "PE P-18:0/20:4"}),
    ("PE O-18:0_16:1", {"L1": "PE-ether 34:1", "L2": "PE-ether 16:1_18:0", "L3": "PE-ether O-18:0_16:1"}, {"Species": "PE O-34:1", "Molecular species": "PE O-18:0_16:1"}),
    ("Cer(d18:1/24:0)", {"L1": "Cer 42:1;O2", "L2": "Cer 18:1_24:0;(O2)", "L3": "Cer 18:1;OH2_24:0"}, {"Species": "Cer 42:1;O2", "Molecular species": "Cer 18:1;O2/24:0"}),
    ("Cer 24:0_18:1;OH2", {"L1": "Cer 42:1;O2", "L2": "Cer 18:1_24:0;(O2)", "L3": "Cer 18:1;OH2_24:0"}, {"Species": "Cer 42:1;O2", "Molecular species": "Cer 18:1;O2/24:0"}),
    ("SM 34:1;O2", {"L1": "SM 34:1;O2"}, {"Species": "SM 34:1;O2"}),
    ("TG 52:3", {"L1": "TG 52:3"}, {"Species": "TG 52:3"}),
    ("CE 18:1", {"L1": "ST-oacyl 45:2;O", "L2": "ST-oacyl 18:1_27:1;(O)", "L3": "ST-oacyl 18:1_27:1;OH"}, {"Species": "CE 18:1", "Molecular species": "CE 18:1"}),
    ("SE 27:1/18:1", {"L1": "ST-oacyl 45:2;O", "L2": "ST-oacyl 18:1_27:1;(O)", "L3": "ST-oacyl 18:1_27:1;OH"}, {"Species": "SE 27:1/18:1", "Molecular species": "SE 27:1/18:1"}),
    ("FA 20:4;OH", {"L1": "FA 20:4;O", "L2": "FA 20:4;(O)", "L3": "FA 20:4;OH"}, {"Species": "FA 20:4;O", "Molecular species": "FA 20:4;O"}),
    ("ST 27:1;O", {"L1": "ST 27:1;O", "L2": "ST 27:1;(O)"}, {"Species": "ST 27:1;O"}),
])
def test_runner_names(name, plus, maps):
    o = run(name)
    assert o["lipid_plus"]["values"] == plus
    got = {k: (v["value"] if isinstance(v, dict) else v) for k, v in o["lipid_maps"]["values"].items()}
    assert {k: v for k, v in got.items() if v != "—"} == maps
    for label in ("Species", "Molecular species"):          # a blank LIPID MAPS name says why in its "?"
        if label not in maps:
            assert o["lipid_maps"]["values"][label]["value"] == "—" and o["lipid_maps"]["values"][label]["help"]


@pytest.mark.parametrize("name, want_l2, want_l3", [
    ("PC 18:1_16:0", "PC 16:0_18:1", "PC 16:0_18:1"),
    ("PC 18:2_18:0", "PC 18:0_18:2", "PC 18:0_18:2"),
    ("TG 18:2_16:0_18:1", "TG 16:0_18:1_18:2", "TG 16:0_18:1_18:2"),
    ("PC 18:1;OH_18:1", "PC 18:1_18:1;(O)", "PC 18:1_18:1;OH"),
    ("PC 18:1;OH2_18:1;OH", "PC 18:1_18:1;(O3)", "PC 18:1;OH_18:1;OH2"),
    ("PC 18:1;COOH_18:1;OH", "PC 18:1_18:1;(O3)", "PC 18:1;OH_18:1;COOH"),
    ("PC 18:1;OH3_18:1;OH;oxo", "PC 18:1_18:1;(O5)", "PC 18:1;OH;oxo_18:1;OH3"),
    ("PC 18:1;OH;oxo_18:1;OH2", "PC 18:1_18:1;(O4)", "PC 18:1;OH2_18:1;OH;oxo"),
    ("PC O-18:1/18:1", "PC-ether 18:1_18:1", "PC-ether O-18:1_18:1"),
    ("PE O-18:0_16:1", "PE-ether 16:1_18:0", "PE-ether O-18:0_16:1"),
    ("PE-ether 18:0_16:1", "PE-ether 16:1_18:0", ""),
    ("TG 16:0;5O(FA 16:0)/16:0/16:0", "TG-oacyl 16:0_16:0_16:0_16:0;(O)", "TG-oacyl 16:0_16:0_16:0_16:0;OH"),
])
def test_lipid_plus_chain_order_matches_lipid_maps_ascending_logic(name, want_l2, want_l3):
    from mzdesk.lipid_name_map.nosn import to_nosn

    r = normalize(name)
    assert r["status"] == "ok" and r["L2"] == want_l2 and r["L3"] == want_l3
    assert to_nosn(r["L2"]) == r["L2"]
    if r["L3"]:
        assert to_nosn(r["L3"]) == r["L3"]


def test_runner_blocks_match_the_spec():
    m = next(m for m in spec.MODULES if m["id"] == "lipid_short_name")
    ids = [b["id"] for b in m["outputs"]]
    assert ids == ["lipid_plus", "lipid_maps", "structure", "cxsmiles", "no_structure", "assumptions", "flags"]
    assert m["live"] and m["subgroup"] == "molecular" and m["example"] == {"name": "PC 16:0/18:1"} and not m.get("network")
    assert [f["id"] for f in m["inputs"]] == ["name"] and m["inputs"][0]["type"] == "text" and m["inputs"][0]["required"]
    assert all(b.get("style") == "metric" for b in m["outputs"] if b["type"] == "cards")
    assert "lipid_short_name" in RUNNERS
    for name in ("PC 16:0/18:1", "ST 27:1;O"):                       # structure and cxsmiles are left out when there is nothing to show
        assert set(run(name)) >= {b for b in ids if b not in ("structure", "cxsmiles")}


def test_names_without_a_drawing_say_so_in_one_line():
    for name in ("Cer-Hex4 34:1;O2", "Cer-Hex4-HexNAc2-Fuc-NeuAc 34:1;O2", "Cer-Hex5-HexNAc3-Fuc2 34:1;O2"):
        o = run(name)
        assert "structure" not in o, name
        assert o["no_structure"]["items"] == ["No illustrative structure for this lipid class."], name
        assert o["assumptions"]["items"] == []


def test_flags_are_listed_with_a_short_meaning():
    """English sentences only (no internal code), and nothing the "?" of a blank LIPID MAPS card already says."""
    assert run("PC 16:0/18:1")["flags"]["items"] == []
    assert run("PC 34:1")["flags"]["items"] == []                     # sum_only: the "—" of Molecular species explains it
    assert run("PC 34:1")["lipid_maps"]["values"]["Molecular species"]["help"] == "The name gives only the sum composition."
    assert run("PC 16:0/18:1 [M+H]+")["flags"]["items"] == ["Adduct removed from the name."]
    ce = run("CE 18:1")["flags"]["items"]
    assert "Class read from an alias." in ce and len(ce) == 4
    assert run("FAHFA 36:1;O2")["flags"]["items"] == ["Only the sum composition is given."]       # its "—" says something else (O-acyl class), so the flag stays


def test_flags_never_show_an_internal_code():
    sentences = set(texts.FLAG_TEXT.values())
    for want in GOLDEN["results"]:
        if want["status"] != "ok":
            continue
        for line in run_lipid_short_name({"name": want["input"]})["outputs"]["flags"]["items"]:
            assert line in sentences and not re.match(r"^[a-zA-Z_]+: ", line), (want["input"], line)


def test_a_flag_said_by_a_blank_card_is_not_repeated():
    r = normalize("PE P-36:3")
    assert r["meta"]["lm"]["molecular"] == "sum_only" and "sum_only" in r["flags"]
    assert "Only the sum composition is given." not in run("PE P-36:3")["flags"]["items"]
    assert run("PE P-36:3")["flags"]["items"] == ["P- chain: the vinyl C=C counts in the double bonds."]


def test_the_example_adduct_and_spacing_are_accepted():
    assert run("  PC 16:0/18:1  ")["lipid_plus"]["values"]["L1"] == "PC 34:1"
    assert run("PC(16:0/18:1)+H")["lipid_maps"]["values"]["Molecular species"] == "PC 16:0_18:1"


COMMON_NAMES = "Common names are not supported. Use a shorthand such as PC 16:0/18:1."


@pytest.mark.parametrize("name, fragment", [
    ("Phosphatidylcholine", COMMON_NAMES),
    ("palmitic acid", COMMON_NAMES),
    ("POPC", COMMON_NAMES),
    ("PGE2", COMMON_NAMES),
    ("oleic acid", COMMON_NAMES),
    ("cholesterol", COMMON_NAMES),
    ("PC", COMMON_NAMES),
    ("α-linolenic acid", COMMON_NAMES),
    ("palmitic acid (16:0)", "Common and long class names are not accepted"),      # has a chain composition: the package's own sentence
    ("oleic acid, 18:1", "Common and long class names are not accepted"),
    ("", "Enter a lipid name."),
    ("   ", "Enter a lipid name."),
    ("12345", "database ID or a number"),
    ("16:0_16:0", "Chains only"),
    ("lysoPC 18:1", "Unknown class name."),
    ("PC-d7 16:0/18:1", "Isotope-labelled"),
    ("PC 16:0/18:1/20:4/22:6", "number of chains"),
])
def test_rejected_names_give_a_readable_reason(name, fragment):
    with pytest.raises(InputError) as exc:
        run_lipid_short_name({"name": name})
    assert fragment in str(exc.value)
    r = client.post("/api/modules/lipid_short_name/run", json={"name": name})
    assert r.status_code == 400 and fragment in r.json()["detail"]


def test_missing_or_odd_input_is_a_400_not_a_500():
    for payload in ({}, {"name": None}, {"name": 12345}, {"name": ["PC 34:1"]}, {"name": "x" * 5000}, {"name": "PC 34:1\u0000"}):
        r = client.post("/api/modules/lipid_short_name/run", json=payload)
        assert r.status_code in (200, 400), (payload, r.status_code, r.text[:200])


def test_every_golden_name_runs_without_a_server_error():
    """The golden names include rejected, unsupported and every level: the page answers each with 200 or a 400 reason, never a 500."""
    drawn = 0
    for want in GOLDEN["results"]:
        if want["status"] != "ok":
            with pytest.raises(InputError):
                run_lipid_short_name({"name": want["input"]})
            continue
        try:                                               # the drawing code itself must only ever refuse with Unsupported
            ls.illustrate(want["input"])
            drawn += 1
        except ls.Unsupported:
            pass
    assert drawn > 60


def test_the_page_answers_a_spread_of_golden_names():
    ok = [w for w in GOLDEN["results"] if w["status"] == "ok"][::7]
    assert len(ok) >= 40
    for want in ok:
        out = run_lipid_short_name({"name": want["input"]})["outputs"]
        assert out["lipid_plus"]["values"]["L1"] == want["L1"] and ("structure" in out) != bool(out["no_structure"]["items"]), want["input"]


def test_example_through_the_api_gives_a_verdict_and_a_drawing():
    r = client.post("/api/modules/lipid_short_name/run", json=next(m for m in spec.MODULES if m["id"] == "lipid_short_name")["example"])
    body = r.json()
    assert r.status_code == 200 and body["status"] == "ok"
    assert body["verdict"] == "<b>PC 16:0_18:1</b> in LIPID+ and LIPID MAPS."
    assert body["outputs"]["structure"]["svg"].lstrip().startswith("<?xml") and "<svg" in body["outputs"]["structure"]["svg"]


def test_verdict_wording():
    assert verdicts.build("lipid_short_name", {}, run("PC 34:1")) == "<b>PC 34:1</b> in LIPID+ and LIPID MAPS."
    assert verdicts.build("lipid_short_name", {}, run("PC 16:0/18:1")) == "<b>PC 16:0_18:1</b> in LIPID+ and LIPID MAPS."
    assert verdicts.build("lipid_short_name", {}, run("Cer(d18:1/24:0)")) == "<b>Cer 18:1;OH2_24:0</b> in LIPID+, <b>Cer 18:1;O2/24:0</b> in LIPID MAPS."
    assert verdicts.build("lipid_short_name", {}, {}) is None


# ---------------------------------------------------------------- illustrative structures: formulas
KNOWN_FORMULAS = [
    ("PC 16:0/18:1", "C42H82NO8P"),                  # POPC
    ("PE 16:0/18:1", "C39H76NO8P"),
    ("PS 16:0/18:1", "C40H76NO10P"),
    ("PG 16:0/18:1", "C40H77O10P"),
    ("PI 16:0/18:1", "C43H81O13P"),
    ("PA 16:0/18:1", "C37H71O8P"),
    ("LPC 18:1", "C26H52NO7P"),
    ("LPE 18:1", "C23H46NO7P"),
    ("PE P-18:0/20:4", "C43H78NO7P"),
    ("PC O-16:0/18:1", "C42H84NO7P"),
    ("DG 16:0/18:1", "C37H70O5"),
    ("MG 18:1", "C21H40O4"),
    ("TG 52:3", "C55H100O6"),
    ("TG 16:0_18:1_18:2", "C55H100O6"),
    ("CL 18:2_18:2_18:2_18:2", "C81H142O17P2"),
    ("Cer(d18:1/24:0)", "C42H83NO3"),
    ("Cer 42:1;O2", "C42H83NO3"),
    ("SM d18:1/16:0", "C39H79N2O6P"),
    ("SM 34:1;O2", "C39H79N2O6P"),
    ("HexCer d18:1/16:0", "C40H77NO8"),
    ("SPB 18:1;O2", "C18H37NO2"),
    ("SPB 18:0;O3", "C18H39NO3"),
    ("CE 18:1", "C45H78O2"),
    ("FA 20:4", "C20H32O2"),
    ("FA 20:4;OH", "C20H32O3"),
    ("FOH 18:1", "C18H36O"),
    ("CAR 16:0", "C23H45NO4"),
    ("FAHFA 16:0_18:0;OH", "C34H66O4"),
]


@pytest.mark.parametrize("name, formula", KNOWN_FORMULAS)
def test_illustration_formula_matches_the_known_molecule(name, formula):
    ill = ls.illustrate(name)
    assert ill.formula == formula
    assert CalcMolFormula(Chem.MolFromSmiles(ill.smiles)) == formula


@pytest.mark.parametrize("sum_name, chain_name", [
    ("PC 34:1", "PC 16:0/18:1"), ("PE 38:4", "PE 18:0/20:4"), ("TG 52:3", "TG 16:0/18:1/18:2"), ("Cer 42:1;O2", "Cer d18:1/24:0"), ("SM 34:1;O2", "SM d18:1/16:0"),
    ("PC-lyso 18:1", "PC-lyso 18:1"), ("DG 34:1", "DG 16:0/18:1"), ("PE-ether 38:5", "PE P-18:0/20:4"), ("CE 18:1", "SE 27:1/18:1"), ("CL 72:8", "CL 18:2_18:2_18:2_18:2"),
])
def test_a_sum_name_and_its_chain_name_draw_the_same_formula(sum_name, chain_name):
    assert ls.illustrate(sum_name).formula == ls.illustrate(chain_name).formula


def test_drawn_formula_equals_the_known_structure_of_the_same_l1_name():
    """Independent of structure.py: the formula of a LIPID+ reference structure with this L1 name (446 names, all drawable classes, with and without ;O)."""
    drawn, wrong = 0, []
    for name, formula in REFERENCE_FORMULAS.items():
        try:
            ill = ls.illustrate(name)
        except ls.Unsupported:
            continue
        drawn += 1
        if ill.formula != formula:
            wrong.append((name, ill.formula, formula))
    assert drawn > 400 and not wrong, wrong[:10]


def test_expected_elements_are_class_constant_plus_the_sum():
    r = normalize("PC 34:1")
    assert ls.expected_elements(r) == dict(C=42, H=82, N=1, O=8, P=1, S=0)
    assert ls.expected_elements(normalize("PE P-18:0/20:4")) == dict(C=43, H=78, N=1, O=7, P=1, S=0)          # ether: H +2, O -1; the P- vinyl C=C is in the DB
    assert ls.expected_elements(normalize("CL 72:8;O4")) == dict(C=81, H=142, N=0, O=21, P=2, S=0)           # each ;O is one oxygen
    assert ls.expected_elements(normalize("ST 27:1;O")) == dict(C=27, H=46, N=0, O=1, P=0, S=0)
    assert ls.expected_elements(normalize("Cer-Hex4 34:1;O2")) is None                                        # a giant-glycan class without a constant
    for name in ("Cer 42:1;O2", "SM 34:1;O2", "TG 52:3", "FAHFA 34:0;O", "CE 18:1", "CAR 16:0", "HexCer 34:1;O2", "FA 20:4;OH"):
        r = normalize(name)
        assert ls.expected_elements(r) == ls.drawn_elements(ls.illustrate(r).mol), name


def test_a_drawing_that_disagrees_with_the_name_is_refused(monkeypatch):
    """The gate itself: whatever build() returns, the atoms have to add up to the name."""
    real = ls.build
    monkeypatch.setattr(ls, "build", lambda r, raw=None: ("CCCCCCCC(=O)OC", [], False))
    with pytest.raises(ls.Unsupported, match="does not match"):
        ls.illustrate("PC 16:0/18:1")
    monkeypatch.setattr(ls, "build", real)
    assert ls.illustrate("PC 16:0/18:1").formula == "C42H82NO8P"


@pytest.mark.parametrize("name", [
    "Cer 16:0_18:1;O",        # one untyped O: the sphingoid base was drawn as d type (two OH), one oxygen too many
    "DG O-16:1", "PC 4:1", "FA 2:1", "PA 2:1", "TG 3:2",      # the chain is too short for its C=C: the C=C used to be dropped silently
])
def test_a_name_that_cannot_be_drawn_to_its_formula_gets_no_drawing(name):
    with pytest.raises(ls.Unsupported):
        ls.illustrate(name)
    o = run(name)
    assert "structure" not in o and o["no_structure"]["items"] == ["No illustrative structure for this name."] and o["assumptions"]["items"] == []
    assert o["lipid_plus"]["values"]["L1"]                                 # the names are still the answer


@pytest.mark.parametrize("name, l1", [
    ("FA 17:0(15Me)", "FA 17:0"),            # was drawn as the straight C17 acid (C17H34O2); the real molecule has one more carbon
    ("FA iso-17:0", "FA 17:0"),
    ("FA anteiso-17:0", "FA 17:0"),
    ("FA 16:0(2Me)", "FA 16:0"),
    ("PC 16:0/17:0(15Me)", "PC 33:0"),
])
def test_a_methyl_branched_chain_gets_no_drawing_and_says_why(name, l1):
    """A straight chain would be a different molecule, so the page names the lipid but does not draw it. The names are unchanged."""
    with pytest.raises(ls.BranchedChain):
        ls.illustrate(name)
    r = client.post("/api/modules/lipid_short_name/run", json={"name": name})
    assert r.status_code == 200
    o = r.json()["outputs"]
    assert "structure" not in o and o["no_structure"]["items"] == ["Branched chain: structure not drawn."]
    assert o["assumptions"]["items"] == []
    assert o["lipid_plus"]["values"]["L1"] == l1 and run(name) == o


METHYL_FLAG = "Methyl branch carbon not counted at the sum level."
ISO_FLAG = "Branch type (iso/anteiso) not kept at the sum level."


@pytest.mark.parametrize("name, lines", [
    ("FA 17:0(15Me)", [METHYL_FLAG]),                  # positional methyl: the CH3 is not in L1
    ("FA 16:0(2Me)", [METHYL_FLAG]),
    ("FA 17:0-15me", [METHYL_FLAG]),
    ("FA iso-17:0", [ISO_FLAG]),                       # iso / anteiso: the carbon count already holds the branch carbon, the branch type is what is lost
    ("FA anteiso-17:0", [ISO_FLAG]),
    ("PC 16:0/iso-17:0", [ISO_FLAG]),
    ("PC iso-16:0/17:0(15Me)", [METHYL_FLAG, ISO_FLAG]),     # one of each, on two chains
    ("PC 16:0/17:0(15Me) [M+H]+", ["Adduct removed from the name.", METHYL_FLAG]),
])
def test_the_branch_flag_says_what_the_name_lost(name, lines):
    assert run(name)["flags"]["items"] == lines


@pytest.mark.parametrize("name", ["PC 34:1", "PC 16:0/18:1", "TG 52:2", "PE P-18:0/20:4", "Cer 18:1;O2/16:0"])
def test_common_unbranched_lipids_are_still_drawn(name):
    o = run(name)
    assert "structure" in o and o["no_structure"]["items"] == []
    assert ls.illustrate(name).formula


@pytest.mark.parametrize("name, formula", [
    ("CL 72:8;O4", "C81H142O21P2"),         # used to lose all 4 oxygens
    ("CL 18:2_18:2_18:2_18:2;O", "C81H142O18P2"),
    ("CE 18:2;O", "C45H76O3"),
    ("FAHFA 36:1;O2", "C36H68O5"),
    ("FAHFA 16:0_18:0;O2", "C34H66O5"),
    ("TG 52:3;O", "C55H100O7"),
    ("FA 20:4;O2", "C20H32O4"),
])
def test_untyped_oxygen_is_drawn_as_oh_and_the_formula_still_matches(name, formula):
    ill = ls.illustrate(name)
    assert ill.formula == formula
    assert "Untyped O drawn as OH" in ill.assumptions
    assert ill.mol.HasSubstructMatch(Chem.MolFromSmarts("[CX4][OX2H1]"))
    assert "Untyped O drawn as OH" in run(name)["assumptions"]["items"]


def test_sterol_ester_with_two_sterol_like_chains_takes_the_one_with_the_oh():
    """CE 28:2 = 28:2 acyl + cholesterol (the class implies cholesterol), not a campesterol-type 28:2 sterol with a 27:1 acyl chain."""
    ill = ls.illustrate("CE 28:2")
    assert ill.formula == "C55H96O2"
    cholesteryl = ls.illustrate("SE 27:1/28:2")
    assert ill.smiles == cholesteryl.smiles
    assert ill.mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)O[C@H]1CC[C@@]2(C)C(=CC[C@H]3[C@@H]4CC[C@H]([C@H](C)CCCC(C)C)[C@@]4(C)CC[C@@H]32)C1"))
    r = normalize("CE 28:2")
    assert [(c["C"], c["DB"], c["toks"]) for c in r["meta"]["chains"]] == [(27, 1, {"OH": 1}), (28, 2, {})]
    # both chains look like sterols: the OH marks the sterol; with no OH, 27:1 (cholesterol) wins over the others
    assert ls.illustrate("SE 28:2/28:2").formula == "C56H96O2"
    assert ls.illustrate("CE 29:1").formula == "C56H100O2" and ls.illustrate("CE 29:1").smiles == ls.illustrate("SE 27:1/29:1").smiles
    assert ls.illustrate("CE 27:1").formula == "C54H96O2"
    assert ls.illustrate("SE 18:1/27:1").smiles == ls.illustrate("SE 27:1/18:1").smiles
    assert ls.illustrate("SE 29:1/28:1").formula == "C57H102O2"          # the 29:1 carries the OH: it is the sterol


def test_illustrations_match_the_stored_golden():
    for name, want in ILLUSTRATIONS.items():
        try:
            got = ls.illustrate(name)
        except ls.Unsupported as exc:
            assert want == {"error": type(exc).__name__}, name
            continue
        assert (got.smiles, got.formula, got.assumptions) == (want["smiles"], want["formula"], want["assumptions"]), name
        assert (len(got.db_atoms), len(got.fg_atoms), len(got.split_atoms)) == (want["db"], want["fg"], want["split"]), name


# ---------------------------------------------------------------- illustrative structures: stereochemistry
def test_popc_and_dopg_equal_the_pubchem_structures_used_elsewhere_in_mzdesk():
    assert ls.illustrate("PC 16:0/18:1").smiles == canon(spec.EXAMPLE_STRUCTURES["POPC"])
    assert ls.illustrate("PG 18:1_18:1").smiles == canon(spec.EXAMPLE_STRUCTURES["DOPG"])


def test_cholesteryl_oleate_equals_cholesterol_esterified():
    """The sterol skeleton is checked centre by centre against the cholesterol SMILES the app already uses (PubChem)."""
    oleate = spec.CHOLESTEROL.replace("(C4)O)", "(C4)OC(=O)CCCCCCC/C=C\\CCCCCCCC)")
    assert oleate != spec.CHOLESTEROL
    assert ls.illustrate("CE 18:1").smiles == canon(oleate) == ls.illustrate("SE 27:1/18:1").smiles
    # the other sterol side chains share the skeleton and the side-chain start; only the carbon and C=C counts differ
    for name, formula in (("SE 28:1/18:1", "C46H80O2"), ("SE 29:1/16:0", "C45H80O2"), ("SE 29:2/18:2", "C47H78O2"), ("SE 27:2/18:1", "C45H76O2")):
        assert ls.illustrate(name).formula == formula


def test_tg_has_the_natural_sn_configuration():
    """Derived from the PubChem POPC SMILES: the same glycerol atom order with an acyl in place of the phosphocholine."""
    popc = spec.EXAMPLE_STRUCTURES["POPC"]
    head = "P(=O)([O-])OCC[N+](C)(C)C"
    assert head in popc
    tg = popc.replace("OP(=O)([O-])OCC[N+](C)(C)C", "OC(=O)CCCCCCC/C=C\\C/C=C\\CCCCC")
    assert tg.count("C(=O)") == 3
    assert ls.illustrate("TG 16:0_18:1_18:2").smiles == canon(tg)


def test_natural_configurations_by_cip():
    assert cip(ls.illustrate("PC 16:0/18:1").mol)[0] == ["R"]                       # glycerol C2 of sn-glycerophospholipids
    assert cip(ls.illustrate("PS 16:0_18:1").mol)[0] == ["R", "S"]                   # + L-serine
    centres, bonds = cip(ls.illustrate("Cer(d18:1/24:0)").mol)
    assert sorted(centres) == ["R", "S"] and bonds == ["E"]                          # (2S,3R,4E)
    sm_centres, sm_bonds = cip(ls.illustrate("SM 34:1;O2").mol)
    assert sorted(sm_centres) == ["R", "S"] and sm_bonds == ["E"]
    assert sorted(cip(ls.illustrate("SPB 18:0;OH3").mol)[0]) == ["R", "S", "S"]       # phytosphingosine (2S,3S,4R)


def test_cardiolipin_outer_glycerols_have_the_same_configuration():
    centres, _ = cip(ls.illustrate("CL 18:2_18:2_18:2_18:2").mol)
    assert centres == ["R", "R"]


def test_c_c_double_bonds_are_cis_except_the_sphingoid_base():
    for name, z, e in (("PC 16:0/18:1", 1, 0), ("FA 20:4", 4, 0), ("Cer(d18:1/24:0)", 0, 1), ("PE P-18:0/20:4", 5, 0)):
        _, bonds = cip(ls.illustrate(name).mol)
        assert (bonds.count("Z"), bonds.count("E")) == (z, e), name


# ---------------------------------------------------------------- illustrative structures: what is flagged as guessed
def atoms_symbols(ill, atoms):
    return sorted({ill.mol.GetAtomWithIdx(i).GetSymbol() for i in atoms})


def test_guessed_parts_are_flagged():
    exact = ls.illustrate("PC 16:0/18:1")                      # chains known, the position of the C=C is not
    assert len(exact.db_atoms) == 2 and exact.fg_atoms == [] and exact.split_atoms == []
    assert exact.assumptions == []                             # the C=C guess is in the key under the drawing; the sn order is the name's
    total = ls.illustrate("PC 34:1")                           # only the sum: the chains are a default split
    assert len(total.split_atoms) == 34 and atoms_symbols(total, total.split_atoms) == ["C"]      # every chain carbon, nothing of the head group
    assert total.assumptions == ["sn positions assumed: sn-1 16:0, sn-2 18:1"]       # the split is in the key too
    hete = ls.illustrate("FA 20:4;OH")
    assert atoms_symbols(hete, hete.fg_atoms) == ["C", "O"] and len(hete.db_atoms) == 8
    assert hete.assumptions == ["Group positions assumed"]
    assert ls.illustrate("PC 16:0_16:0").db_atoms == [] and ls.illustrate("PC 16:0_16:0").assumptions == []


def test_assumptions_do_not_repeat_the_colour_key():
    """"C=C positions assumed" and "Chains split by default rule" are the key labels under the drawing; they are not listed again."""
    key_labels = {label for _, _, label in draw.KEY}
    assert "C=C positions assumed" not in key_labels and not any(a in ("C=C positions assumed", "Chains split by default rule") for a in ILLUSTRATIONS_ASSUMPTIONS)
    for name in ("PC 34:1", "TG 52:3", "CL 72:8", "FA 20:4", "Cer 42:1;O2", "CE 18:1"):
        assert not set(ls.illustrate(name).assumptions) & {"C=C positions assumed", "Chains split by default rule"}, name
    assert run("PC 16:0/18:1")["assumptions"]["items"] == []                     # nothing to say: the block is not shown (web Outputs.tsx hides an empty notes block)


def test_plasmalogen_vinyl_ether_is_not_a_guess():
    ill = ls.illustrate("PE P-18:0/20:4")
    assert len(ill.db_atoms) == 8                              # the four C=C of 20:4 only; the vinyl C=C of P-18:0 is given by the name
    assert ill.mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2]O[CH]=[CH][CH2]"))
    assert "Ether chain drawn as O-alkyl" not in ill.assumptions and not sn_notes(ill.assumptions)


def test_a_sum_level_plasmalogen_is_drawn_as_a_vinyl_ether():
    """PE P-36:3 (ether_linkage P): the O-CH=CH- is given by the name, so it is neither "O-alkyl" nor a guessed C=C."""
    r = normalize("PE P-36:3")
    assert r["level"] == 1 and r["meta"]["ether_linkage"] == "P"
    ill = ls.illustrate("PE P-36:3")
    assert ill.mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2]O[CH]=[CH][CH2]"))
    assert ill.formula == "C41H76NO7P" == ls.illustrate("PE P-16:0/20:3").formula          # C41, 4 C=C in the label: the vinyl one + 3
    assert ill.assumptions == [] and len(ill.db_atoms) == 6                                  # the 3 C=C of the acyl chain only
    assert len(ill.split_atoms) == 36
    for name, formula in (("PC P-34:1", "C42H82NO7P"), ("LPE P-16:0", "C21H44NO6P"), ("PE P-34:2", "C39H74NO7P")):
        d = ls.illustrate(name)
        assert d.formula == formula and d.mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2]O[CH]=[CH]")), name
    assert "Ether chain drawn as O-alkyl" in ls.illustrate("PE-ether 36:3").assumptions       # linkage unknown: still O-alkyl


def test_ether_class_without_linkage_says_it_is_drawn_as_o_alkyl():
    assert "Ether chain drawn as O-alkyl" in ls.illustrate("PE-ether 34:2").assumptions
    assert "Ether chain drawn as O-alkyl" not in ls.illustrate("PC O-16:0/18:1").assumptions


def sn_notes(assumptions):
    return [a for a in assumptions if a.startswith("sn ")]


def test_sn_note_only_when_the_chains_differ():
    assert not sn_notes(ls.illustrate("PC 16:0_16:0").assumptions)
    assert sn_notes(ls.illustrate("PC 16:0_18:1").assumptions) == ["sn positions assumed: sn-1 16:0, sn-2 18:1"]
    assert sn_notes(ls.illustrate("LPC 18:1").assumptions) == ["sn positions assumed: sn-1 18:1"]


@pytest.mark.parametrize("name, note", [
    ("PC 18:2_18:0", "sn positions assumed: sn-1 18:0, sn-2 18:2"),          # fewer C=C first: which chain is where is said in words
    ("PC 18:0_18:2", "sn positions assumed: sn-1 18:0, sn-2 18:2"),
    ("PC 34:1", "sn positions assumed: sn-1 16:0, sn-2 18:1"),
    ("TG 18:2_16:0_18:1", "sn positions assumed: sn-1 16:0, sn-2 18:1, sn-3 18:2"),
    ("DG 18:1_16:0", "sn positions assumed: sn-1 16:0, sn-2 18:1"),
    ("TG O-16:0_18:2_18:1", "sn positions assumed: sn-1 O-16:0, sn-2 18:1, sn-3 18:2"),
    ("CL 16:0_18:1_18:1_18:1", "sn positions assumed: sn-1 16:0, sn-2 18:1, sn-1' 18:1, sn-2' 18:1"),
])
def test_the_sn_assumption_says_which_chain_is_where(name, note):
    assert sn_notes(ls.illustrate(name).assumptions) == [note]
    assert note in run(name)["assumptions"]["items"]


@pytest.mark.parametrize("name, note", [
    ("PC 16:0/18:1", None),                      # the name gives sn-1 / sn-2 and the drawing has them that way: nothing to say
    ("PC 18:1/16:0", None),                      # a given order is drawn as written (sn-1 18:1, sn-2 16:0)
    ("PC(18:1/16:0)", None),
    ("PC 16:0_18:1", "sn positions assumed: sn-1 16:0, sn-2 18:1"),    # no order in the name
    ("PC 34:1", "sn positions assumed: sn-1 16:0, sn-2 18:1"),
    ("TG 16:0/18:1/18:2", None),
    ("TG 18:1/16:0/18:1", None),
    ("TG 18:2/16:0/18:1", None),
    ("DG 16:0/18:1/0:0", None),
    ("DG 18:1/16:0/0:0", "sn order in the name is not used"),      # a 0:0 placeholder: the order is not used
    ("LPC 18:1/0:0", None),
    ("LPC 0:0/18:1", "sn order in the name is not used"),
    ("MG 0:0/18:1/0:0", "sn order in the name is not used"),
    ("PC 16:0/16:0", None),
    ("PC O-16:0/18:1", None),
    ("PC 18:1/O-16:0", "sn order in the name is not used"),      # the ether chain is always drawn at sn-1
    ("PE P-18:0/20:4", None),
    ("PE 20:4/P-18:0", "sn order in the name is not used"),
    ("CL 18:2_18:2_18:2_18:2", None),
    ("CL 16:0_18:1_18:1_18:1", "sn positions assumed: sn-1 16:0, sn-2 18:1, sn-1' 18:1, sn-2' 18:1"),
    ("PC 18:0;12OH/18:0", None),                 # the same C:DB, one chain with an OH: the order is followed (the OH chain at sn-1)
    ("PC 18:0/18:0;12OH", None),
    ("TG 16:0/18:1(9Z);12OH/18:1(9Z)", None),
    ("PC 16:0/O-16:0", "sn order in the name is not used"),       # the same C:DB, but the ether chain written at sn-2 is drawn at sn-1
    ("DG 16:0/O-16:0", "sn order in the name is not used"),
    ("CL 14:0/18:0/18:0/18:0", "sn positions assumed: sn-1 14:0, sn-2 18:0, sn-1' 18:0, sn-2' 18:0"),     # which chain of a glycerol is at sn-1
    ("CL 16:0/16:0/18:0/18:0", None),
    ("PC 16:0/18:1 | PC 18:1/16:0", "sn positions assumed: sn-1 16:0, sn-2 18:1"),         # the aliases give opposite orders: no order
])
def test_sn_order_given_by_a_slash_is_reported_as_used_or_not(name, note):
    notes = sn_notes(ls.illustrate(name).assumptions)
    assert notes == ([note] if note else []), name
    assert sn_notes(run(name)["assumptions"]["items"]) == notes          # the page passes the typed text on


def sn_chain_lengths(smiles):
    """(C of the acyl on the glycerol C2, C of the acyl on a glycerol CH2) of a glycerolipid drawing: sn-2 and the sn-1 / sn-3 side."""
    mol = Chem.MolFromSmiles(smiles)
    acyl_c = lambda carbonyl, o: sum(1 for i in Chem.GetMolFrags(Chem.FragmentOnBonds(mol, [mol.GetBondBetweenAtoms(carbonyl, o).GetIdx()], addDummies=False), asMols=False)
                                     if carbonyl in i for a in i if mol.GetAtomWithIdx(a).GetSymbol() == "C")
    out = {}
    for pat, tag in (("[CX3](=O)O[CH1](CO)CO", "sn2"), ("[CX3](=O)O[CH2][CH1](O)CO", "sn1")):
        m = mol.GetSubstructMatches(Chem.MolFromSmarts(pat))
        out[tag] = sorted(acyl_c(x[0], x[2]) for x in m)
    return out


def test_a_given_slash_order_is_the_drawn_order():
    """PC 18:1/16:0 = 18:1 at sn-1, 16:0 at sn-2: the mirror of PC 16:0/18:1, not the default sort."""
    a, b = ls.illustrate("PC 18:1/16:0"), ls.illustrate("PC 16:0/18:1")
    assert a.smiles != b.smiles and a.formula == b.formula
    assert sn_chain_lengths(a.smiles) == {"sn2": [16], "sn1": [18]}
    assert sn_chain_lengths(b.smiles) == {"sn2": [18], "sn1": [16]}
    assert sn_notes(a.assumptions) == [] == sn_notes(b.assumptions)
    assert ls.illustrate("PC 18:1_16:0").smiles == b.smiles           # an underscore name has no order: the default sort
    assert ls.illustrate("PC(18:1/16:0)").smiles == a.smiles
    t = ls.illustrate("TG 18:2/16:0/18:1")                              # sn-1 18:2, sn-2 16:0, sn-3 18:1
    assert sn_chain_lengths(t.smiles)["sn2"] == [16] and t.smiles != ls.illustrate("TG 18:1/16:0/18:2").smiles
    assert ls.illustrate("DG 18:1/16:0").smiles != ls.illustrate("DG 16:0/18:1").smiles and sn_notes(ls.illustrate("DG 18:1/16:0").assumptions) == []
    pe = ls.illustrate("PE 20:4/18:0")
    assert sn_chain_lengths(pe.smiles) == {"sn2": [18], "sn1": [20]}


def test_a_given_order_that_breaks_the_ether_rule_or_has_a_placeholder_keeps_the_default_drawing():
    assert ls.illustrate("PC 18:1/O-16:0").smiles == ls.illustrate("PC O-16:0/18:1").smiles
    assert ls.illustrate("DG 18:1/16:0/0:0").smiles == ls.illustrate("DG 16:0_18:1").smiles
    assert ls.illustrate("LPC 0:0/18:1").smiles == ls.illustrate("LPC 18:1").smiles
    assert ls.illustrate("PC O-16:0/18:1").smiles != ls.illustrate("PC O-16:0/18:1;OH").smiles            # the ether name still draws


def test_ether_name_with_a_slash_draws_the_ether_chain_at_sn1():
    ill = ls.illustrate("PC O-16:0/18:1")
    assert ill.mol.HasSubstructMatch(Chem.MolFromSmarts("[CH3]CCCCCCCCCCCCCC[CH2]O[CH2][CH](OC(=O)C)[CH2]OP"))         # O-C16 on sn-1, the acyl on sn-2, the head group on sn-3
    assert sn_notes(ill.assumptions) == []


def chain_by_sn(ill):
    """{"sn-1": (C, O, ether), ...}: carbons and oxygens of the chain on each labelled glycerol carbon (the ester C=O oxygen not counted)."""
    mol, out = ill.mol, {}
    for idx, label in ill.sn_atoms:
        o = next(n for n in mol.GetAtomWithIdx(idx).GetNeighbors() if n.GetSymbol() == "O")
        first = next(n for n in o.GetNeighbors() if n.GetIdx() != idx)
        seen, todo = {first.GetIdx()}, [first.GetIdx()]
        while todo:
            for n in mol.GetAtomWithIdx(todo.pop()).GetNeighbors():
                if n.GetIdx() not in seen and n.GetIdx() != o.GetIdx():
                    seen.add(n.GetIdx())
                    todo.append(n.GetIdx())
        acyl = any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(first).GetSymbol() == "O" for b in first.GetBonds())
        symbols = [mol.GetAtomWithIdx(i).GetSymbol() for i in seen]
        out[label] = (symbols.count("C"), symbols.count("O") - acyl, not acyl)
    return out


def oh_chains(ill):
    return sorted(label for label, (_, n_o, _) in chain_by_sn(ill).items() if n_o)


@pytest.mark.parametrize("name, mirror, oh_at, mirror_oh_at", [
    ("PC 18:0;12OH/18:0", "PC 18:0/18:0;12OH", "sn-1", "sn-2"),
    ("PC 16:0;OH/16:0", "PC 16:0/16:0;OH", "sn-1", "sn-2"),
    ("TG 16:0/18:1(9Z);12OH/18:1(9Z)", "TG 16:0/18:1(9Z)/18:1(9Z);12OH", "sn-2", "sn-3"),
    ("DG 16:0;OH/16:0", "DG 16:0/16:0;OH", "sn-1", "sn-2"),
    ("PC 18:0;O/18:0", "PC 18:0/18:0;O", "sn-1", "sn-2"),          # an untyped O is drawn as OH on the chain the name writes it on
])
def test_a_slash_order_is_followed_when_the_chains_differ_only_in_oxygens(name, mirror, oh_at, mirror_oh_at):
    """C:DB alone does not tell the chains apart (PC 18:0;12OH/18:0 has 18:0 twice): the chain with the OH is drawn where the name writes it,
    and the two spellings are two molecules. The name version follows the same order (no sn labels)."""
    a, b = ls.illustrate(name), ls.illustrate(mirror)
    assert a.smiles != b.smiles and a.formula == b.formula
    assert oh_chains(a) == [oh_at] and oh_chains(b) == [mirror_oh_at]
    assert not sn_notes(a.assumptions) and not sn_notes(b.assumptions) and not a.sn_assumed
    fa, fb = (run(n)["cxsmiles"]["formats"].get("From the name") for n in (name, mirror))
    assert (fa is None and fb is None) or (fa != fb and "$" not in fa + fb)
    if a.assumptions == []:
        assert fa == a.smiles                                     # fully given: the name version is the drawing


@pytest.mark.parametrize("name", ["PC 16:0/O-16:0", "DG 16:0/O-16:0", "CL 18:0;OH/18:0/18:0;OH/18:0", "NAPE 16:0/16:0/O-16:0", "PC-P 16:0;OH/18:1"])
def test_a_slash_order_the_drawing_cannot_follow_is_said(name):
    """The drawn chains have the written C:DB in the written order, but not the written chains (the ether chain written at sn-2, the OH chains
    written on two glycerols, an ether chain as the N-acyl, the OH on the other chain): the drawing says the order is not used."""
    ill = ls.illustrate(name)
    assert "sn order in the name is not used" in ill.assumptions and ill.sn_assumed
    assert run(name)["cxsmiles"]["formats"].get("From the name") is None


def test_the_n_acyl_chain_is_the_last_written_chain_even_when_only_oxygens_tell_it_apart():
    n_acyl_oh = Chem.MolFromSmarts("[OX2H][CX4]C(=O)N")
    a, b = ls.illustrate("NAPE 18:0;OH/18:0/18:0"), ls.illustrate("NAPE 18:0/18:0/18:0;OH")
    assert not a.mol.HasSubstructMatch(n_acyl_oh) and oh_chains(a) == ["sn-1"] and not sn_notes(a.assumptions)
    assert b.mol.HasSubstructMatch(n_acyl_oh) and oh_chains(b) == [] and not sn_notes(b.assumptions)


N_ACYL_OH = Chem.MolFromSmarts("[OX2H][CX4]C(=O)N")


@pytest.mark.parametrize("name", ["LNAPE 16:0;O_16:0", "LNAPE 16:0;O/16:0", "LNAPE 16:0;oxo_16:0", "NAPE 16:0;O/0:0/16:0",
                                  "NAPE 16:0;O_P-18:0_16:0", "NAPE 16:0_16:0;O_16:0"])
def test_an_untyped_o_written_on_an_o_acyl_chain_is_not_drawn_on_the_n_acyl_chain(name):
    """The N-acyl chain is taken from the written chains only when the drawing follows the / order; otherwise (lyso, _, a 0:0 slot, an ether
    chain) the N-acyl chain and the untyped O are placed as in 1.2.12, and the O written on an O-acyl chain stays on an O-acyl chain."""
    ill = ls.illustrate(name)
    assert not ill.mol.HasSubstructMatch(N_ACYL_OH) and oh_chains(ill), (ill.smiles, ill.assumptions)


@pytest.mark.parametrize("name, n_acyl_oh, oh_at", [
    ("NAPE 16:0;O/16:0/16:0", False, ["sn-1"]), ("NAPE 16:0/16:0;O/16:0", False, ["sn-2"]), ("NAPE 16:0/16:0/16:0;O", True, []),
    ("LNAPE 18:1(9Z);O_18:1(11Z)", False, ["sn-1"]), ("LNAPE 18:1(11Z)_18:1(9Z);O", True, []),        # written positions tell the chains apart
])
def test_an_untyped_o_goes_with_its_written_chain_when_the_n_acyl_chain_is_taken_from_the_written_chains(name, n_acyl_oh, oh_at):
    ill = ls.illustrate(name)
    assert ill.mol.HasSubstructMatch(N_ACYL_OH) == n_acyl_oh and oh_chains(ill) == oh_at, (ill.smiles, ill.assumptions)
    assert "sn order in the name is not used" not in ill.assumptions


@pytest.mark.parametrize("name, note", [
    ("DG 18:0;(OH)2_16:0", "sn positions assumed: sn-1 16:0, sn-2 18:0;(OH)2"),
    ("DG 16:0;O_18:0;OH", "sn positions assumed: sn-1 16:0, sn-2 18:0;(OH)2"),
    ("PC 16:0_18:2;oxo2", "sn positions assumed: sn-1 16:0, sn-2 18:2;(oxo)2"),
    ("PC 16:0_18:0;OOH2", "sn positions assumed: sn-1 16:0, sn-2 18:0;(OOH)2"),
    ("PC 16:0_18:0;OH", "sn positions assumed: sn-1 16:0, sn-2 18:0;OH"),
])
def test_a_group_count_in_the_sn_note_is_not_written_like_a_position(name, note):
    """;2OH is an OH at C2; two OH without positions are ;(OH)2 (LIPID+)."""
    assert sn_notes(ls.illustrate(name).assumptions) == [note]


@pytest.mark.parametrize("name, note", [
    ("DG 16:0_16:0", "sn positions assumed: sn-1 16:0, sn-2 16:0"),
    ("DG 18:1(9Z)_18:1(9Z)", "sn positions assumed: sn-1 18:1(9Z), sn-2 18:1(9Z)"),
    ("DG O-16:0_18:1", "sn positions assumed: sn-1 O-16:0, sn-2 18:1"),
    ("DG-O 16:0_16:0", "sn positions assumed: sn-1 O-16:0, sn-2 16:0"),
    ("DG 16:0_18:1", "sn positions assumed: sn-1 16:0, sn-2 18:1"),
    ("MG 16:0", "sn positions assumed: sn-1 16:0"),
    ("LPC 16:0", "sn positions assumed: sn-1 16:0"),
    ("LPE 18:1(9Z)", "sn positions assumed: sn-1 18:1(9Z)"),
])
def test_a_free_oh_that_could_swap_with_an_acyl_chain_makes_the_sn_positions_assumed(name, note):
    """DG / MG / lyso names with no / order: the free OH can be on any glycerol position an acyl chain is on (1,2- or 1,3-DG), even when the
    acyl chains are the same. The drawing says so; the name version labels those positions as swappable."""
    ill = ls.illustrate(name)
    assert sn_notes(ill.assumptions) == [note] and ill.sn_assumed
    cx = run(name)["cxsmiles"]["formats"]["From the name"]
    assert "swappable(" in cx and "$" in cx


def test_the_dg_free_oh_note_does_not_change_the_drawing():
    for name, ordered in (("DG 16:0_16:0", "DG 16:0/16:0"), ("DG-O 16:0_16:0", "DG-O 16:0/16:0"), ("DG O-16:0_18:1", "DG O-16:0/18:1")):
        a, b = ls.illustrate(name), ls.illustrate(ordered)
        assert a.smiles == b.smiles and sn_notes(b.assumptions) == [] and not b.sn_assumed, name


@pytest.mark.parametrize("name", ["DG 16:0/16:0", "DG O-16:0/18:1", "MGDG 16:0_16:0", "MG O-16:0", "LPC O-16:0", "TG 16:0_16:0_16:0", "PC 16:0_16:0",
                                  "TG O-16:0_16:0_16:0"])
def test_no_sn_note_where_the_name_leaves_nothing_to_swap(name):
    """A / order, a sugar head on sn-3, the ether chain fixed at sn-1 with only free OH left, or the same chain everywhere: nothing is assumed."""
    ill = ls.illustrate(name)
    assert not sn_notes(ill.assumptions) and not ill.sn_assumed, name
    cx = run(name)["cxsmiles"]["formats"].get("From the name")
    assert cx is None or "$" not in cx, name


@pytest.mark.parametrize("name, note", [
    ("CL 14:0/18:0/18:0/18:0", "sn positions assumed: sn-1 14:0, sn-2 18:0, sn-1' 18:0, sn-2' 18:0"),
    ("CL 16:0/18:1/18:2/18:2", "sn positions assumed: sn-1 16:0, sn-2 18:1, sn-1' 18:2, sn-2' 18:2"),
    ("CL 16:0/16:0/18:0/18:0", None),           # each glycerol carries two equal chains: the / order gives the molecule
    ("CL 16:0/16:0/18:1(11Z)/18:1(11Z)", None),
])
def test_cl_with_slashes_says_when_the_two_chains_of_one_glycerol_differ(name, note):
    """CL with /: chains 1, 2 on one glycerol and 3, 4 on the other; which of a glycerol's two chains is at sn-1 is a convention the name does
    not settle. When they differ the drawing says which chain it put where, and the name version gives no string (sn_positions)."""
    ill = ls.illustrate(name)
    assert sn_notes(ill.assumptions) == ([note] if note else []) and ill.sn_assumed == bool(note)
    out = run(name)["cxsmiles"]
    if note:
        assert out["formats"].get("From the name") is None and out["reasons"]["From the name"] == texts.CX_REASON_TEXT["sn_positions"]
    else:
        assert out["formats"]["From the name"] == ill.smiles


P_SPLIT = "Ether chain assumed: chains split from the total by the default rule"


@pytest.mark.parametrize("name, total", [("PE-P 18:0_20:4", "PE-P 38:4"), ("PC-P 20:0_14:1", "PC-P 34:1"), ("PC-P 20:0/16:0", "PC-P 36:0")])
def test_a_p_ether_given_only_in_the_class_with_two_named_chains_says_the_chains_come_from_the_total(name, total):
    """PE-P 18:0_20:4: normalize cannot tell which chain carries the vinyl C=C and keeps only the total, so the drawing splits the total by
    the default rule (the P- chain one of the usual ether chains, shaded as split). The note says so; the name version says the P- chain is not given."""
    ill = ls.illustrate(name)
    assert P_SPLIT in ill.assumptions and ill.split_atoms
    assert ill.smiles == ls.illustrate(total).smiles and P_SPLIT not in ls.illustrate(total).assumptions      # a total only: the shading says it
    assert run(name)["cxsmiles"]["reasons"]["From the name"] == texts.CX_REASON_TEXT["chain_role"]
    assert ls.illustrate("PE-O 18:0_20:4").assumptions == ["Ether chain assumed to be the most saturated one, drawn as O-alkyl"]


def test_aliases_that_give_opposite_slash_orders_give_no_order():
    """PC 16:0/18:1(9Z) | PC 18:1(9Z)/16:0: the name gives both orders, so neither is drawn as given: it is drawn and labelled like
    PC 16:0_18:1(9Z). Aliases that agree on the order (or give it only once) keep it."""
    from mzdesk.lipid import positions

    plain = ls.illustrate("PC 16:0_18:1(9Z)")
    for name in ("PC 16:0/18:1(9Z) | PC 18:1(9Z)/16:0", "PC 18:1(9Z)/16:0 | PC 16:0/18:1(9Z)"):
        ill = ls.illustrate(name)
        assert positions.order_conflict(name) and ls.name_sn_order(name) is None
        assert (ill.smiles, ill.assumptions, ill.sn_assumed) == (plain.smiles, plain.assumptions, True) == (plain.smiles, ["sn positions assumed: sn-1 16:0, sn-2 18:1(9Z)"], True)
        assert "swappable(sn1,sn2)" in run(name)["cxsmiles"]["formats"]["From the name"]
    assert positions.order_conflict("PC 18:0;OH/18:0 | PC 18:0/18:0;OH")                 # the same C:DB, the OH chain at the other position
    assert positions.order_conflict("LPC 18:1/0:0 | LPC 0:0/18:1") and not positions.order_conflict("LPC 18:1/0:0 | LPC 18:1/0:0")
    for name, alone in (("PC 18:1(9Z)/16:0 | PC 18:1(9Z)/16:0", "PC 18:1(9Z)/16:0"), ("PC 18:1(9Z)/16:0 | PC 18:1/16:0", "PC 18:1(9Z)/16:0"),
                        ("PC 18:1(9Z)/16:0 | PC 16:0_18:1(9Z)", "PC 18:1(9Z)/16:0"), ("PC 18:1/16:0 | PC 34:1", "PC 18:1/16:0")):
        assert not positions.order_conflict(name) and ls.name_sn_order(name) == [(18, 1), (16, 0)], name
        a, b = ls.illustrate(name), ls.illustrate(alone)
        assert (a.smiles, a.assumptions) == (b.smiles, b.assumptions), name


def test_written_chains_compare_with_their_positions_and_oxygens():
    from mzdesk.lipid import positions

    cps = positions.parse("TG 18:1(9Z);12OH/18:1(9Z)/18:1(9Z);(12OH)")
    assert cps[0].ident == cps[2].ident != cps[1].ident                               # ;12OH and ;(12OH) are the same chain
    assert positions.parse("PC 18:2(9Z,12Z)/18:2(12Z,9Z)")[0].ident == positions.parse("PC 18:2(9Z,12Z)/18:2(12Z,9Z)")[1].ident
    assert len({cp.ident for cp in positions.parse("TG 18:1(9)/18:1(9Z)/18:1")}) == 3        # no geometry, Z, no positions: three chains


# ---------------------------------------------------------------- the LIPID MAPS "Structural species" (the name's sn order, kept)
def structural(name):
    return run(name)["lipid_maps"]["values"].get("Structural species")


@pytest.mark.parametrize("name, want", [
    ("PC 18:2/18:2", "PC 18:2/18:2"),             # the slash is kept even when the chains are the same
    ("PC 16:0/18:1", "PC 16:0/18:1"),
    ("PC 18:1/16:0", "PC 18:1/16:0"),             # the order as written, not the LIPID MAPS sort (PC 16:0_18:1)
    ("PC(18:1/16:0)", "PC 18:1/16:0"),
    ("TG 18:2/16:0/18:1", "TG 18:2/16:0/18:1"),
    ("DG 18:1/16:0", "DG 18:1/16:0"),
    ("PC O-16:0/18:1", "PC O-16:0/18:1"),
    ("PE P-18:0/20:4", "PE P-18:0/20:4"),
    ("PC 18:2_18:0", None),                       # an underscore: no sn positions given
    ("PC 36:2", None), ("PC 18:2_18:2", None),
    ("LPC 0:0/18:1", None), ("LPC 18:1/0:0", None), ("DG 16:0/18:1/0:0", None), ("MG 0:0/18:1/0:0", None),     # placeholders
    ("PC 18:1/O-16:0", None),                     # the ether chain cannot be at sn-2: no row that the drawing does not follow
    ("Cer(d18:1/24:0)", None), ("SE 27:1/18:1", None), ("CL 18:2/18:2/18:2/18:2", None),
])
def test_structural_species_keeps_the_sn_order_of_the_name(name, want):
    assert structural(name) == want, name
    assert "Structural species" not in {k for k, v in run(name)["lipid_plus"]["values"].items()}


def test_structural_species_is_added_and_the_other_names_do_not_change():
    v = run("PC 18:2/18:2")["lipid_maps"]["values"]
    assert v == {"Species": "PC 36:4", "Molecular species": "PC 18:2_18:2", "Structural species": "PC 18:2/18:2"}
    assert run("PC 18:1/16:0")["lipid_maps"]["values"]["Molecular species"] == "PC 16:0_18:1"      # LIPID MAPS molecular species: sorted, no sn
    assert run("PC 18:1/16:0")["lipid_plus"]["values"]["L2"] == normalize("PC 18:1/16:0")["L2"]


def test_the_structural_species_card_is_optional_in_the_spec():
    card = next(b for b in next(m for m in spec.MODULES if m["id"] == "lipid_short_name")["outputs"] if b.get("id") == "lipid_maps")
    item = next(i for i in card["items"] if i["label"] == "Structural species")
    assert item["optional"] is True and not any(i.get("optional") for i in card["items"] if i is not item)
    text = " ".join(card["help"])
    assert "no sn positions" in text and "Structural species has them" in text


def test_pg_head_group_glycerol_has_no_stereochemistry():
    for name in ("PG 16:0_18:1", "PG 34:1", "LPG 18:1", "PG O-16:0/18:1"):
        assert "Head-group glycerol drawn without stereochemistry" in ls.illustrate(name).assumptions, name
    assert "Inositol drawn without stereochemistry" in ls.illustrate("PI 38:4").assumptions
    assert "Head-group glycerol drawn without stereochemistry" not in ls.illustrate("PC 16:0_18:1").assumptions


# ---------------------------------------------------------------- C=C and group positions written in the name
def test_positions_in_name_detects_written_positions():
    for name in ("FA 18:1(11Z)", "FA 18:1(9Z);12OH", "FA 18:2;(2OH)", "FA 18:1(9Z)(12OH)", "Cer d18:1/16:0(2OH)", "PE P-18:0/20:4(5Z,8Z,11Z,14Z)", "FA 20:4;5Ep"):
        assert ls.positions_in_name(name), name                    # ;(2OH) is position 2 (one OH), as the vendored lexer reads it
    for name in ("PC 16:0/18:1", "TG 52:3", "FA 18:1;OH", "FA 18:1;(OH)2", "SPB 18:1;O2", "Cer d18:1/24:0", "PE P-18:0/20:4"):
        assert not ls.positions_in_name(name), name


@pytest.mark.parametrize("name, chains", [
    ("PC 18:1(11Z)/16:0", [("18:1(11Z)", "", 18, 1, 1, ((11, "Z"),), ()), ("16:0", "", 16, 0, 0, (), ())]),
    ("FA 18:1(9Z);12OH", [("18:1(9Z);12OH", "", 18, 1, 1, ((9, "Z"),), ((12, "OH"),))]),
    ("FA 18:2(9Z,12)", [("18:2(9Z,12)", "", 18, 2, 2, ((9, "Z"), (12, None)), ())]),
    ("FA 18:2(9,12)", [("18:2(9,12)", "", 18, 2, 2, ((9, None), (12, None)), ())]),
    ("FA 18:1(9E)", [("18:1(9E)", "", 18, 1, 1, ((9, "E"),), ())]),
    ("FA 18:1(9Z);(12OH)", [("18:1(9Z);(12OH)", "", 18, 1, 1, ((9, "Z"),), ((12, "OH"),))]),
    ("FA 18:1(10E)(9OH,13OH)", [("18:1(10E)(9OH,13OH)", "", 18, 1, 1, ((10, "E"),), ((9, "OH"), (13, "OH")))]),
    ("PE P-18:1(9Z)/20:4", [("P-18:1(9Z)", "P", 18, 1, 2, ((9, "Z"),), ()), ("20:4", "", 20, 4, 4, (), ())]),    # the label DB of a P- chain has the vinyl C=C
    ("PC O-18:1(1Z)/20:4", [("O-18:1(1Z)", "O", 18, 1, 1, ((1, "Z"),), ()), ("20:4", "", 20, 4, 4, (), ())]),
    ("PE 18:1e/20:4", [("18:1e", "O", 18, 1, 1, (), ()), ("20:4", "", 20, 4, 4, (), ())]),
    ("Cer d18:1(4E)/16:0;(2OH)", [("d18:1(4E)", "", 18, 1, 1, ((4, "E"),), ()), ("16:0;(2OH)", "", 16, 0, 0, (), ((2, "OH"),))]),
    ("Cer d18:1/16:0-2OH", [("d18:1", "", 18, 1, 1, (), ()), ("16:0-2OH", "", 16, 0, 0, (), ((2, "OH"),))]),
    ("LPC 0:0/18:1(9Z)", [("18:1(9Z)", "", 18, 1, 1, ((9, "Z"),), ())]),                     # a 0:0 placeholder is not a chain
    ("PC(16:0/18:1(9Z))+H", [("16:0", "", 16, 0, 0, (), ()), ("18:1(9Z)", "", 18, 1, 1, ((9, "Z"),), ())]),    # adduct stripped as normalize does
    ("PC 16:0/18:1(9Z) | PC 34:1", [("16:0", "", 16, 0, 0, (), ()), ("18:1(9Z)", "", 18, 1, 1, ((9, "Z"),), ())]),    # alias: the deepest segment
])
def test_the_position_parser_reads_each_written_chain(name, chains):
    from mzdesk.lipid import positions

    got = positions.parse(name)
    assert [(c.text, c.ether, c.C, c.DB, c.db_label, c.db, c.groups) for c in got] == chains
    assert [c.index for c in got] == list(range(len(chains)))


def test_the_position_parser_agrees_with_the_vendored_lexer_on_oh_counts():
    """Every OH position the parser reads is an OH_pos atom of the vendored lexer (the same chain, the same count)."""
    from mzdesk.lipid import positions
    from mzdesk.lipid_name_map.lexer import lex

    for name in ("FA 18:1(9Z);12OH", "FA 18:1(9Z);(12OH)", "FA 18:1(9Z)(12OH)", "FA 18:1(10E);(9OH,13OH)", "Cer d18:1(4E)/16:0;(2OH)",
                 "Cer 18:1(4E);(1OH,3OH)/16:0", "Cer d18:1/16:0-2OH", "FAHFA 16:0/18:0;9OH", "PC 16:0/18:1;(2OH)"):
        lexed = [c for c in lex(name).chains if not c.placeholder]
        parsed = positions.parse(name)
        assert [sum(a.n for a in c.atoms if a.kind == "OH_pos") for c in lexed] == [len(c.groups) for c in parsed], name
    assert positions.parse("Phosphatidylcholine") is None and positions.parse("FA 18:1;(12oxo)") is None      # names normalize does not read


def test_written_chains_are_matched_to_the_sorted_chains_of_normalize():
    from mzdesk.lipid import positions

    def matched(name):
        return [cp.text if cp else None for cp in positions.match(normalize(name), positions.parse(name))]
    assert matched("PC 18:1(11Z)/16:0") == ["16:0", "18:1(11Z)"]                       # normalize sorts the chains ascending
    assert matched("TG 18:1(9Z)/18:1(11Z)/16:0") == ["16:0", "18:1(9Z)", "18:1(11Z)"]   # equal chains: in written order
    assert matched("PE 18:1(9Z)/P-18:0") == ["P-18:0", "18:1(9Z)"]                      # same C:DB label, the ether mark decides
    assert matched("Cer d18:1(4E)/18:1(9Z)") == ["18:1(9Z)", "d18:1(4E)"]               # same C:DB, the base's two OH decide
    assert matched("PC 18:1(9Z);12OH/18:1(9Z)") == ["18:1(9Z)", "18:1(9Z);12OH"]
    assert matched("LPE-P 18:0") == ["18:0"]                                            # the ether only in the class name

    def ordered(name, sn_order):
        return [cp.text if cp else None for cp in positions.match(normalize(name), positions.parse(name), sn_order=sn_order)]
    # the ether only in the class name, two 18:1 with different positions: with '/', the first chain written (sn-1) is the ether chain
    assert ordered("PE-O 18:1(11Z)/18:1(9Z)", True) == ["18:1(11Z)", "18:1(9Z)"]       # normalize: [O-18:1, 18:1]
    assert ordered("PE-P 18:1(11Z)/18:1(9Z)", True) == ["18:1(11Z)", "18:1(9Z)"]
    assert ordered("PE-O 18:1(11Z)_18:1(9Z)", False) == [None, None]                    # '_': which one is the ether is not given
    assert ordered("PE-O 18:1(9Z)/18:1(9Z)", False) == ["18:1(9Z)", "18:1(9Z)"]         # the same positions: either way is one molecule
    assert ordered("PE O-18:1(11Z)/18:1(9Z)", False) == ["O-18:1(11Z)", "18:1(9Z)"]     # the ether mark on the chain decides


def chain_cc(mol, start, block):
    """C=C positions of the chain that starts at atom `start` (its C1) and does not pass through atom `block`: [(position, CIP)]."""
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    order, prev, cur = {start: 1}, block, start
    while True:
        nxt = [n.GetIdx() for n in m.GetAtomWithIdx(cur).GetNeighbors() if n.GetSymbol() == "C" and n.GetIdx() != prev and n.GetIdx() not in order]
        if not nxt:
            break
        prev, cur = cur, nxt[0]
        order[cur] = len(order) + 1
    out = []
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if b.GetBondType() == Chem.BondType.DOUBLE and i in order and j in order:
            out.append((min(order[i], order[j]), b.GetProp("_CIPCode") if b.HasProp("_CIPCode") else None))
    return sorted(out)


def acyl_cc_by_sn(ill):
    """{"sn-1": [(Δ, Z/E)], ...}: the C=C of the acyl chain on each labelled glycerol carbon."""
    out = {}
    for idx, label in ill.sn_atoms:
        o = next(n for n in ill.mol.GetAtomWithIdx(idx).GetNeighbors() if n.GetSymbol() == "O")
        carbonyl = next((n for n in o.GetNeighbors() if n.GetIdx() != idx and n.GetSymbol() == "C"), None)
        out[label] = chain_cc(ill.mol, carbonyl.GetIdx(), o.GetIdx()) if carbonyl is not None else None
    return out


def test_cc_positions_written_in_the_name_are_drawn():
    """PC 18:1(11Z)/16:0 used to be drawn with the C=C at Δ9 and a note that the positions were not used."""
    ill = ls.illustrate("PC 18:1(11Z)/16:0")
    assert acyl_cc_by_sn(ill) == {"sn-1": [(11, "Z")], "sn-2": []}
    assert ill.db_atoms == [] and ill.fg_atoms == [] and ill.assumptions == []          # given: nothing shaded, nothing said
    assert ill.formula == "C42H82NO8P"
    o = run("PC 18:1(11Z)/16:0")
    assert o["assumptions"]["items"] == [] and "legend" not in o["structure"]
    assert acyl_cc_by_sn(ls.illustrate("PC 18:1(9Z)/16:0")) == {"sn-1": [(9, "Z")], "sn-2": []}
    assert ls.illustrate("PC 16:0/18:1(9Z)").smiles == ls.illustrate("PC 16:0/18:1").smiles == canon(spec.EXAMPLE_STRUCTURES["POPC"])
    assert ls.illustrate("PC 16:0/18:1(9Z)").db_atoms == [] and len(ls.illustrate("PC 16:0/18:1").db_atoms) == 2


RICINOLEIC = "CCCCCCC(O)C/C=C\\CCCCCCCC(=O)O"          # (9Z)-12-hydroxyoctadec-9-enoic acid; the name gives no 12R, so no centre is drawn
ELAIDIC, OLEIC = "CCCCCCCC/C=C/CCCCCCCC(=O)O", "CCCCCCCC/C=C\\CCCCCCCC(=O)O"


def test_ricinoleic_acid_and_elaidic_acid_from_their_positions():
    ric = ls.illustrate("FA 18:1(9Z);12OH")
    assert ric.smiles == canon(RICINOLEIC) and ric.formula == "C18H34O3"
    assert ric.db_atoms == [] and ric.fg_atoms == [] and ric.assumptions == []
    for spelling in ("FA 18:1(9Z);(12OH)", "FA 18:1(9Z)(12OH)"):
        assert ls.illustrate(spelling).smiles == ric.smiles, spelling
    assert ls.illustrate("FA 18:1(9E)").smiles == canon(ELAIDIC) and cip(ls.illustrate("FA 18:1(9E)").mol)[1] == ["E"]
    assert ls.illustrate("FA 18:1(9Z)").smiles == canon(OLEIC) == ls.illustrate("FA 18:1").smiles
    assert ls.illustrate("FA 18:1(11Z)").smiles == canon("CCCCCC/C=C\\CCCCCCCCCC(=O)O")        # cis-vaccenic acid


def test_given_positions_equal_to_the_defaults_draw_the_same_molecule_without_shading():
    for given, plain in (("PE 16:0_20:4(5Z,8Z,11Z,14Z)", "PE 16:0_20:4"), ("PC P-18:0/20:4(5Z,8Z,11Z,14Z)", "PC P-18:0/20:4"),
                         ("Cer 18:1(4E);O2/16:0", "Cer d18:1/16:0"), ("SM 18:1(4E);O2/16:0", "SM d18:1/16:0"), ("Cer d18:1(4E)/16:0", "Cer d18:1/16:0")):
        a, b = ls.illustrate(given), ls.illustrate(plain)
        assert a.smiles == b.smiles and a.formula == b.formula, given
        assert a.db_atoms == [] and b.db_atoms, given
    pe = ls.illustrate("PE 16:0_20:4(5Z,8Z,11Z,14Z)")
    assert sn_notes(pe.assumptions) == ["sn positions assumed: sn-1 16:0, sn-2 20:4(5Z,8Z,11Z,14Z)"]
    assert cip(ls.illustrate("PC P-18:0/20:4(5Z,8Z,11Z,14Z)").mol)[1] == ["Z"] * 5                   # the vinyl ether and four cis C=C
    centres, bonds = cip(ls.illustrate("Cer 18:1(4E);O2/16:0").mol)
    assert sorted(centres) == ["R", "S"] and bonds == ["E"]


def test_a_given_1z_on_an_o_chain_is_the_vinyl_ether():
    """PC O-18:1(1Z)/20:4 is the plasmalogen PC P-18:0/20:4: the C=C written at C1 is the O-CH=CH- of the vinyl ether."""
    ill = ls.illustrate("PC O-18:1(1Z)/20:4")
    assert ill.smiles == ls.illustrate("PC P-18:0/20:4").smiles
    assert ill.mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2]O[CH]=[CH][CH2]"))
    assert len(ill.db_atoms) == 8 and not ill.assumptions                   # the 20:4 has no positions: its four C=C are shaded
    assert ls.illustrate("PE P-18:1(9Z)/20:4").smiles == ls.illustrate("PE P-18:1(1Z,9Z)/20:4").smiles == ls.illustrate("PE O-18:2(1Z,9Z)/20:4").smiles


@pytest.mark.parametrize("name, note", [
    ("FA 18:2(9Z,12)", ls.GEOMETRY_Z),
    ("FA 18:2(9,12)", ls.GEOMETRY_Z),
    ("FA 18:1(9);12OH", ls.GEOMETRY_Z),
    ("SPB 18:1(4);O2", ls.GEOMETRY_ANY),          # the sphingoid base C4=C5 without geometry is drawn E, as in nature
])
def test_a_position_without_geometry_is_drawn_and_said(name, note):
    ill = ls.illustrate(name)
    assert ill.assumptions[0] == note and ill.db_atoms == []
    assert run(name)["assumptions"]["items"][0] == note
    assert cip(ls.illustrate("FA 18:2(9,12)").mol)[1] == ["Z", "Z"] and cip(ls.illustrate("SPB 18:1(4);O2").mol)[1] == ["E"]
    assert ls.illustrate("FA 18:2(9Z,12)").smiles == ls.illustrate("FA 18:2(9Z,12Z)").smiles and not ls.illustrate("FA 18:2(9Z,12Z)").assumptions


def acid_cc(name):
    """[(Δ, Z/E)] of a fatty acid drawing, counted from the carboxyl carbon."""
    mol = ls.illustrate(name).mol
    return chain_cc(mol, mol.GetSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OH]"))[0], -1)


def test_conjugated_cc_keep_their_geometry():
    """Two C=C that share a single bond (9Z,11E): each keeps the geometry the name gives."""
    assert acid_cc("FA 18:2(9Z,11E)") == [(9, "Z"), (11, "E")]
    assert acid_cc("FA 18:2(10E,12Z)") == [(10, "E"), (12, "Z")]
    assert acid_cc("FA 18:3(9Z,11E,13E)") == [(9, "Z"), (11, "E"), (13, "E")]
    assert acid_cc("FA 20:4(5Z,8Z,10E,14Z)") == [(5, "Z"), (8, "Z"), (10, "E"), (14, "Z")]
    assert acid_cc("FA 18:2(9Z,12Z)") == [(9, "Z"), (12, "Z")]


def test_two_chains_with_the_same_composition_keep_their_own_positions():
    ill = ls.illustrate("TG 18:1(9Z)/18:1(11Z)/16:0")
    assert acyl_cc_by_sn(ill) == {"sn-1": [(9, "Z")], "sn-2": [(11, "Z")], "sn-3": []}
    assert ill.assumptions == [] and ill.db_atoms == []
    assert acyl_cc_by_sn(ls.illustrate("TG 18:1(11Z)/18:1(9Z)/16:0")) == {"sn-1": [(11, "Z")], "sn-2": [(9, "Z")], "sn-3": []}
    assert acyl_cc_by_sn(ls.illustrate("TG 18:1(11Z)/16:0/18:1(9Z)")) == {"sn-1": [(11, "Z")], "sn-2": [], "sn-3": [(9, "Z")]}
    loose = ls.illustrate("TG 18:1(11Z)_18:1(9Z)_16:0")                            # no sn order: which one is where is said
    assert sn_notes(loose.assumptions) == ["sn positions assumed: sn-1 16:0, sn-2 18:1(11Z), sn-3 18:1(9Z)"]
    assert acyl_cc_by_sn(loose) == {"sn-1": [], "sn-2": [(11, "Z")], "sn-3": [(9, "Z")]} and loose.sn_assumed
    assert sn_notes(ls.illustrate("PC 18:1(9Z)_18:1(11Z)").assumptions) == ["sn positions assumed: sn-1 18:1(9Z), sn-2 18:1(11Z)"]
    assert not sn_notes(ls.illustrate("PC 18:1(9Z)_18:1(9Z)").assumptions)       # the same chain twice: one molecule either way
    nape = ls.illustrate("NAPE 16:0/18:1(9Z)/18:1(11Z)")                          # the N-acyl chain is the last one written
    assert chain_cc(nape.mol, *nape.mol.GetSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[NH]"))[:2]) == [(11, "Z")]


@pytest.mark.parametrize("name, plain, unused", [
    ("FA 18:1(20Z)", "FA 18:1", "18:1(20Z)"),                   # past the end of the chain
    ("PC 18:1(20Z)/16:0", "PC 18:1/16:0", "18:1(20Z)"),
    ("FA 18:2(9Z,10Z)", "FA 18:2", "18:2(9Z,10Z)"),             # cumulated
    ("FA 18:2(9Z)", "FA 18:2", "18:2(9Z)"),                     # one position for two C=C
    ("FA 18:1(9Z);oxo", "FA 18:1;oxo", "18:1(9Z);oxo"),         # LIPID+ counts the oxo in the DB: 18:1;oxo has no C=C left
    ("FA 18:1(9Z);1OH", "FA 18:1;OH", "18:1(9Z);1OH"),          # C1 is the carboxyl carbon
    ("FA 18:1(9Z);9OH", "FA 18:1;OH", "18:1(9Z);9OH"),          # an OH on a C=C carbon
    ("PC 34:1(9Z)", "PC 34:1", "34:1(9Z)"),                     # a sum: the chains are a default split
])
def test_positions_that_cannot_be_used_fall_back_to_the_defaults_and_say_so(name, plain, unused):
    ill, base = ls.illustrate(name), ls.illustrate(plain)
    assert ill.smiles == base.smiles and len(ill.db_atoms) == len(base.db_atoms) and len(ill.fg_atoms) == len(base.fg_atoms)
    assert ill.assumptions[0] == "Positions in the name not used for " + unused
    assert ill.assumptions[1:] == base.assumptions
    assert run(name)["assumptions"]["items"][0] == "Positions in the name not used for " + unused


def test_only_the_chain_whose_positions_cannot_be_used_falls_back():
    ill = ls.illustrate("PC 18:1(20Z)/20:4(5Z,8Z,11Z,14Z)")
    assert ill.assumptions == ["Positions in the name not used for 18:1(20Z)"]
    assert acyl_cc_by_sn(ill) == {"sn-1": [(9, "Z")], "sn-2": [(5, "Z"), (8, "Z"), (11, "Z"), (14, "Z")]}
    assert len(ill.db_atoms) == 2                                                  # only the Δ9 of the 18:1 is a default


def test_group_positions_written_in_the_name_are_drawn():
    for name in ("FA 18:1;12OH", "FA 18:2;(2OH)"):
        ill = ls.illustrate(name)
        assert ill.fg_atoms == [] and ill.db_atoms and "Group positions assumed" not in ill.assumptions, name
    assert ls.illustrate("FA 18:1;12OH").smiles == canon(RICINOLEIC)              # the default Δ9 Z and the given 12-OH
    moved = ls.illustrate("FA 18:1;9OH")                                          # the default C=C moves off the given OH carbon
    assert moved.mol.HasSubstructMatch(Chem.MolFromSmarts("[CH1;!$(C=*)]([OH])")) and not moved.assumptions
    cer = ls.illustrate("Cer d18:1/16:0;(2OH)")
    assert cer.fg_atoms == [] and cer.smiles == ls.illustrate("Cer d18:1/16:0;OH").smiles and ls.illustrate("Cer d18:1/16:0;OH").fg_atoms
    assert ls.illustrate("Cer 18:1(4E);(1OH,3OH)/16:0").smiles == ls.illustrate("Cer d18:1/16:0").smiles        # 1- and 3-OH are the template's
    omega = ls.illustrate("FA 18:1(9Z);18OH")
    assert omega.mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2]([OH])[CH2]")) and not omega.assumptions
    diol = ls.illustrate("FA 18:1(10E);(9OH,13OH)")
    assert diol.smiles == canon("CCCCCC(O)C/C=C/C(O)CCCCCCCC(=O)O") and not diol.assumptions


def test_fahfa_ester_position_from_the_name():
    for name, pos in (("FAHFA 16:0/18:0;9OH", 9), ("FAHFA 16:0/18:0;12OH", 12)):
        ill = ls.illustrate(name)
        assert not any(a.startswith("Ester position assumed") for a in ill.assumptions) and ill.fg_atoms == [], name
        m = ill.mol.GetSubstructMatch(Chem.MolFromSmarts("[CX4;H1](OC(=O)[#6])"))
        acid = ill.mol.GetSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OH]"))[0]
        assert len(Chem.GetShortestPath(ill.mol, acid, m[0])) == pos, name           # C1 (the acid carbon) ... C9 / C12
    assert "Ester position assumed at C9" in ls.illustrate("FAHFA 16:0/18:0;OH").assumptions


@pytest.mark.parametrize("name, pos", [
    ("FAHFA 16:0/18:0;OH", 9),
    ("FAHFA 16:0/18:1(11Z);OH", 9),
    ("FAHFA 16:0/18:1(9Z);OH", 11),              # C9 is on the C=C: the ester moves to the next free carbon
    ("FAHFA 16:0/18:2(9Z,12Z);OH", 11),
    ("FAHFA 16:0/18:1;OH", 11),                  # the default Δ9 takes C9 too (no positions in the name)
    ("FAHFA 16:0/18:0;9OH;OH", 9),               # one OH position written, one OH not: the name does not say which OH carries the ester
    ("FAHFA 16:0/18:0;12OH;OH", 12),
    ("FAHFA 16:0/18:0;12OH;O", 12),              # the untyped O is drawn as an OH on the same chain
    ("FAHFA 16:0/18:0;(9OH,12OH)", 9),
])
def test_the_assumed_ester_position_is_the_carbon_drawn(name, pos):
    ill = ls.illustrate(name)
    ester = ill.mol.GetSubstructMatch(Chem.MolFromSmarts("[CX4;H1](OC(=O)[#6])"))[0]
    acid = ill.mol.GetSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OH]"))[0]
    assert len(Chem.GetShortestPath(ill.mol, acid, ester)) == pos
    assert [a for a in ill.assumptions if a.startswith("Ester position assumed at C")] == ["Ester position assumed at C%d" % pos]


def test_the_ester_note_and_the_ester_position_reason_agree():
    """'Ester position assumed' in the drawing <-> 'which OH carries the ester' in From the name, when the name gives OH positions."""
    for name in ("FAHFA 16:0/18:0;9OH;OH", "FAHFA 16:0/18:1(11Z);9OH;OH", "FAHFA 16:0/18:0;(9OH,12OH)", "FAHFA 16:0/18:0;9OH", "FAHFA 16:0/18:0;12OH"):
        noted = any(a.startswith("Ester position assumed") for a in ls.illustrate(name).assumptions)
        reason = run(name)["cxsmiles"]["reasons"].get("From the name")
        assert noted == (reason == texts.CX_REASON_TEXT["ester_position"]), name


@pytest.mark.parametrize("name, note", [
    ("FA 11:1(10)", False),                      # undecylenic acid: a terminal C=C (=CH2) has no geometry
    ("FA 18:1(17)", False),
    ("FA 3:1(2)", False),                        # acrylic acid
    ("PC 11:1(10)/16:0", False),
    ("FA 18:2(9,17)", True),                     # the Δ9 has no geometry in the name and is drawn Z
])
def test_a_terminal_cc_has_no_geometry_to_assume(name, note):
    ill = ls.illustrate(name)
    assert (ls.GEOMETRY_Z in ill.assumptions) is note and ill.db_atoms == []
    assert ill.mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2]=[CH1]"))
    assert not [a for a in ill.assumptions if a.startswith(ls.POSITION_NOTES) and a != ls.GEOMETRY_Z]
    assert ls.illustrate("FA 11:1(10)").smiles == canon("C=CCCCCCCCCC(=O)O")


@pytest.mark.parametrize("name, marked", [
    ("PE-O 18:1(11Z)/18:1(9Z)", "PE O-18:1(11Z)/18:1(9Z)"),
    ("PC-O 18:1(11Z)/18:1(9Z)", "PC O-18:1(11Z)/18:1(9Z)"),
    ("PE-P 18:1(11Z)/18:1(9Z)", "PE P-18:1(11Z)/18:1(9Z)"),
    ("DG-O 18:1(11Z)/18:1(9Z)", "DG O-18:1(11Z)/18:1(9Z)"),
])
def test_an_ether_given_only_in_the_class_name_is_the_first_chain_written_with_slashes(name, marked):
    """Both chains are 18:1, the ether only in the class name: '/' puts the first chain at sn-1, where the ether chain is drawn."""
    ill, ref = ls.illustrate(name), ls.illustrate(marked)
    assert ill.smiles == ref.smiles and ill.assumptions == ref.assumptions == [] and ill.db_atoms == []
    cc = acyl_cc_by_sn(ill)
    assert cc["sn-1"][-1] == (11, "Z") and cc["sn-2"] == [(9, "Z")] and not ill.sn_assumed
    assert acyl_cc_by_sn(ref) == cc                                                 # the chain-marked spelling is unchanged


def test_an_ether_given_only_in_the_class_name_with_underscores_does_not_use_the_positions():
    """'_' does not say which 18:1 is the ether chain: neither chain's positions are drawn as given."""
    for name, plain in (("PE-O 18:1(11Z)_18:1(9Z)", "PE-O 18:1_18:1"), ("PC-O 18:1(11Z)_18:1(9Z)", "PC-O 18:1_18:1"),
                        ("PE-P 18:1(11Z)_18:1(9Z)", "PE-P 18:1_18:1"), ("PE-O 18:1(11Z)_18:1", "PE-O 18:1_18:1")):
        ill, base = ls.illustrate(name), ls.illustrate(plain)
        assert ill.smiles == base.smiles and len(ill.db_atoms) == len(base.db_atoms), name
        assert ill.assumptions[0].startswith("Positions in the name not used for 18:1(11Z)") and ill.assumptions[1:] == base.assumptions, name
        assert not ill.sn_assumed, name
    same = ls.illustrate("PE-O 18:1(11Z)_18:1(11Z)")                                # the same chain twice: one molecule either way
    assert acyl_cc_by_sn(same) == {"sn-1": [(11, "Z")], "sn-2": [(11, "Z")]} and same.assumptions == []
    tg = ls.illustrate("TG-O 18:1(11Z)/18:1(9Z)/18:1(13Z)")
    assert acyl_cc_by_sn(tg) == {"sn-1": [(11, "Z")], "sn-2": [(9, "Z")], "sn-3": [(13, "Z")]} and tg.assumptions == []
    assert acyl_cc_by_sn(ls.illustrate("PE-O 18:1/18:1(11Z)")) == {"sn-1": [(9, "Z")], "sn-2": [(11, "Z")]}


def test_alias_segments_that_give_different_positions_are_not_used():
    name = "PC 18:1(9Z)/16:0 | PC 18:1(11Z)/16:0"
    ill, base = ls.illustrate(name), ls.illustrate("PC 18:1/16:0")
    assert ill.smiles == base.smiles and len(ill.db_atoms) == len(base.db_atoms) == 2
    assert ill.assumptions == ["Positions in the name not used for 18:1(9Z)"]
    out = run(name)
    assert out["assumptions"]["items"][0] == "Positions in the name not used for 18:1(9Z)"
    assert out["cxsmiles"]["reasons"]["From the name"] == texts.CX_REASON_TEXT["positions"]
    assert ls.illustrate("PC 18:1(11Z)/16:0 | PC 18:1(9Z)/16:0").smiles == ill.smiles                  # the order of the aliases does not matter
    swapped = ls.illustrate("PC 18:1(9Z)/18:1(11Z) | PC 18:1(11Z)/18:1(9Z)")          # each sn position given two ways: not used
    assert swapped.assumptions == ["Positions in the name not used for 18:1(9Z), 18:1(11Z)"] and swapped.smiles == ls.illustrate("PC 18:1/18:1").smiles
    for agree, plain in (("PC 18:1(9Z)/16:0 | PC 18:1(9Z)/16:0", "PC 18:1(9Z)/16:0"), ("PC 18:1(9Z)/16:0 | PC 18:1/16:0", "PC 18:1(9Z)/16:0"),
                         ("PC 18:1(9Z)/16:0 | PC 34:1", "PC 18:1(9Z)/16:0"), ("PC 18:1(9Z)_18:1(11Z) | PC 18:1(11Z)_18:1(9Z)", "PC 18:1(9Z)_18:1(11Z)")):
        a, b = ls.illustrate(agree), ls.illustrate(plain)
        assert (a.smiles, a.assumptions, a.db_atoms) == (b.smiles, b.assumptions, b.db_atoms), agree


def test_alias_conflicts_are_marked_on_the_parsed_chains():
    from mzdesk.lipid import positions

    got = positions.parse("PC 18:1(9Z)/16:0 | PC 18:1(11Z)/16:0")
    assert [(c.text, c.db, c.conflict, c.has_positions) for c in got] == [("18:1(9Z)", (), True, True), ("16:0", (), False, False)]
    assert ls.positions_in_name("PC 18:1(9Z)/16:0 | PC 18:1(11Z)/16:0")
    assert [c.conflict for c in positions.parse("PC 18:1(9Z)/18:1 | PC 18:1/18:1(11Z)")] == [False, False]      # sn-1 9Z, sn-2 11Z: they agree
    assert [c.conflict for c in positions.parse("PC 18:1(9Z)/18:1 | PC 18:1(11Z)/18:1")] == [True, False]       # both give sn-1, differently
    assert [c.conflict for c in positions.parse("PC 18:1(9Z)_18:1(11Z) | PC 18:1(9Z)_18:1(13Z)")] == [True, True]


@pytest.mark.parametrize("name, plain", [
    ("PC 18:2(9Z,12Z)/16:0 | PC 18:2(12Z,9Z)/16:0", "PC 18:2(9Z,12Z)/16:0"),            # the same positions in another order
    ("PC 18:0;(9OH,12OH)/16:0 | PC 18:0;(12OH,9OH)/16:0", "PC 18:0;(9OH,12OH)/16:0"),
    ("PC 18:1(9Z)/16:0 | PC 18:1(9)/16:0", "PC 18:1(9Z)/16:0"),                       # one segment gives no geometry: no contradiction
    ("PC 18:1(9)/16:0 | PC 18:1(9Z)/16:0", "PC 18:1(9Z)/16:0"),                       # ... and the Z the other segment gives is drawn as given
    ("PC 18:1(9Z);12OH/16:0 | PC 18:1;12OH/16:0", "PC 18:1(9Z);12OH/16:0"),           # one segment gives no C=C position
    ("PC P-18:1(9Z)/16:0 | PC P-18:1(1Z,9Z)/16:0", "PC P-18:1(9Z)/16:0"),             # the vinyl C1=C2 written in one segment only
    ("PE-O 18:2(9Z,12Z)_18:2(12Z,9Z)", "PE-O 18:2(9Z,12Z)_18:2(9Z,12Z)"),              # the same chain twice, in two orders
    ("PE 18:2(9Z,12Z)_18:2(12Z,9Z)", "PE 18:2(9Z,12Z)_18:2(9Z,12Z)"),
])
def test_positions_written_in_another_order_or_without_geometry_do_not_conflict(name, plain):
    a, b = ls.illustrate(name), ls.illustrate(plain)
    assert (a.smiles, a.assumptions, a.db_atoms, a.fg_atoms, a.sn_assumed) == (b.smiles, b.assumptions, b.db_atoms, b.fg_atoms, b.sn_assumed)
    assert not [x for x in a.assumptions if x.startswith(ls.POSITION_NOTES)]
    got, want = run(name)["cxsmiles"], run(plain)["cxsmiles"]
    assert (got["formats"].get("From the name"), got["reasons"]) == (want["formats"].get("From the name"), want["reasons"])


def test_only_real_contradictions_between_aliases_conflict():
    from mzdesk.lipid import positions

    for name in ("PC 18:1(9Z)/16:0 | PC 18:1(11Z)/16:0", "PC 18:1(9Z)/16:0 | PC 18:1(9E)/16:0", "PC 18:0;9OH/16:0 | PC 18:0;12OH/16:0",
                 "PC 18:1(9)/16:0 | PC 18:1(9Z)/16:0 | PC 18:1(9E)/16:0"):              # Z in one alias, E in another
        assert [c.conflict for c in positions.parse(name)] == [True, False], name
        assert ls.illustrate(name).assumptions[0].startswith(ls.POSITIONS_NOT_USED_FOR), name
    assert positions.parse("PC 18:1(9)_16:0 | PC 18:1(9Z)_16:0")[0].db == ((9, "Z"),)
    assert [c.db for c in positions.parse("PC 18:1(9)_18:1(11) | PC 18:1(11Z)_18:1(9E)")] == [((9, "E"),), ((11, "Z"),)]
    # each alias chain fits either chain; with '_' which chain gets 9Z and which 9E gives the same pair: the geometry is added (one Z, one E)
    assert [(c.db, c.conflict) for c in positions.parse("PC 18:1(9)_18:1(9) | PC 18:1(9Z)_18:1(9E)")] == [(((9, "Z"),), False), (((9, "E"),), False)]
    # with '/' the two ways are two molecules (9Z at sn-1 or at sn-2): nothing is added, nothing conflicts
    assert [(c.db, c.conflict) for c in positions.parse("PC 18:1(9)/18:1(9) | PC 18:1(9Z)_18:1(9E)")] == [(((9, None),), False)] * 2
    plain = ls.illustrate("PC 18:1(9)_16:0 | PC 18:1(9Z)_16:0")
    assert plain.smiles == ls.illustrate("PC 18:1(9Z)_16:0").smiles and ls.GEOMETRY_Z not in plain.assumptions
    assert plain.assumptions == ls.illustrate("PC 18:1(9Z)_16:0").assumptions == ["sn positions assumed: sn-1 16:0, sn-2 18:1(9Z)"]    # the filled geometry is in the note


def test_an_alias_geometry_fill_is_drawn_and_named_in_the_sn_note():
    """PC 18:1(9)_18:1(9) | PC 18:1(9Z)_18:1(9E): one chain is 9Z and the other 9E whichever is which; the drawing has both and the note says so."""
    ill = ls.illustrate("PC 18:1(9)_18:1(9) | PC 18:1(9Z)_18:1(9E)")
    assert sorted(z for chain in acyl_cc_by_sn(ill).values() for _, z in chain) == ["E", "Z"]
    assert ill.assumptions == ["sn positions assumed: sn-1 18:1(9Z), sn-2 18:1(9E)"] and ill.db_atoms == []
    other = ls.illustrate("PC 18:1(9Z)_18:1(9) | PC 18:1(9E)_18:1(9)")              # the second chain is drawn 9E: the note writes 18:1(9E)
    assert other.smiles == ill.smiles and other.assumptions == ill.assumptions
    kept = ls.illustrate("PC 18:1(9)/18:1(9) | PC 18:1(9Z)_18:1(9E)")               # '/': which sn position is 9Z is not given
    assert kept.assumptions == [ls.GEOMETRY_Z] and sorted(z for chain in acyl_cc_by_sn(kept).values() for _, z in chain) == ["Z", "Z"]


def test_the_page_no_longer_says_positions_are_not_used_when_they_are():
    for name in ("PC 18:1(11Z)/16:0", "FA 18:1(9Z);12OH", "PE P-18:0/20:4(5Z,8Z,11Z,14Z)", "Cer d18:1(4E)/16:0", "TG 18:1(9Z)/18:1(11Z)/16:0"):
        assert not [a for a in run(name)["assumptions"]["items"] if a.startswith(("Positions given", "Positions in the name"))], name
    assert "Positions" not in " ".join(run("FA 18:1")["assumptions"]["items"])


def flat_smiles(smiles):
    """Canonical SMILES without atom stereo (C=C geometry kept)."""
    m = Chem.MolFromSmiles(smiles)
    for a in m.GetAtoms():
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return Chem.MolToSmiles(m)


def test_lipidmaps_full_names_with_positions_draw_the_reference_structure():
    """The LIPID MAPS name itself (MGDG(16:0/18:1(9Z)), CerPE(d14:1(4E)/18:0) ...): every position is given, so nothing is shaded and the drawing is
    the reference structure. PI: the inositol is drawn without stereochemistry, so atom stereo is not compared (the C=C geometry still is)."""
    checked = []
    for short, ref in LM_REFERENCE.items():
        name = ref["lm_name"]
        if normalize(name)["status"] != "ok" or not ls.positions_in_name(name):
            continue
        ill = ls.illustrate(name)
        assert ill.db_atoms == [] and not [a for a in ill.assumptions if a.startswith(("Positions", "C=C geometry"))], name
        if short.startswith("PI "):
            assert flat_smiles(ill.smiles) == flat_smiles(ref["smiles"]), name
        else:
            assert ill.smiles == canon(ref["smiles"]), name
        assert ill.smiles == ls.illustrate(short).smiles, name                     # the short name draws the same molecule (with shading)
        checked.append(name)
    assert len(checked) >= 4, checked


def test_unsupported_names_are_named_by_kind():
    with pytest.raises(ls.NoStructureForClass):
        ls.illustrate("Cer-Hex4 34:1;O2")
    with pytest.raises(ls.Unsupported):
        ls.illustrate("Phosphatidylcholine")
    huge = run("TG 200:50")                                    # too large to split by the default rule: names still answer
    assert "structure" not in huge and huge["no_structure"]["items"] == ["No illustrative structure for this name."]


def test_a_drawing_never_takes_long():
    t0 = time.time()
    for name in ("CL 80:12", "TG 66:9", "CL 72:8", "TG 18:1_18:1_18:1"):
        run(name)
    assert time.time() - t0 < 15


# ---------------------------------------------------------------- the drawing (SVG)
@pytest.mark.parametrize("name", ["PC 16:0/18:1", "PC 34:1", "Cer 24:0_18:1;OH2", "FA 20:4;OH", "CE 18:1", "TG 52:3"])
def test_svg_is_valid_and_themeable(name):
    svg = run(name)["structure"]["svg"]
    xml.dom.minidom.parseString(svg.encode())
    assert len(svg) > 5000
    # the dark theme recolours "#RRGGBB" values only (web/src/darkColors.ts): no rgb() colours, no named colours other than none
    assert "rgb(" not in svg and "rgba(" not in svg
    fills = set(re.findall(r"(?:fill|stroke):\s*([^;'\"\s]+)", svg)) | set(re.findall(r"(?:fill|stroke)='([^']+)'", svg))
    assert all(f == "none" or re.fullmatch(r"#[0-9A-Fa-f]{6}", f) for f in fills), fills


def test_the_key_lists_only_what_is_highlighted():
    def colours(name):
        svg = run(name)["structure"]["svg"].upper()
        return {key: ("#%02X%02X%02X" % tuple(int(255 * c) for c in colour)) in svg for key, colour, _ in draw.KEY}      # RDKit truncates to 8 bit
    assert colours("PC 16:0/18:1") == {"db": True, "fg": False, "split": False, "sn": False}
    assert colours("FA 20:4;OH") == {"db": True, "fg": True, "split": False, "sn": False}
    assert colours("PC 34:1") == {"db": True, "fg": False, "split": True, "sn": True}
    assert colours("PC 16:0_16:0") == {"db": False, "fg": False, "split": False, "sn": False}


def test_highlight_colours_are_theme_colours_not_warning_colours():
    """Tints of blue / teal / violet, and the magenta of the sn highlight (a hue none of the others use); amber and coral stay for warnings and errors."""
    import colorsys
    from mzdesk.shared import colors

    def hue(rgb):
        return colorsys.rgb_to_hsv(*rgb)[0] * 360

    def near(a, b):
        return min(abs(a - b), 360 - abs(a - b))

    theme = [hue(colors._rgb(c)) for c in (colors.DATA_BLUE, colors.DATA_TEAL, colors.DATA_VIOLET)]
    warn = [hue(colors._rgb(c)) for c in (colors.DATA_AMBER, colors.DATA_CORAL)]
    for key, colour, _ in draw.KEY:
        if key == "sn":
            assert min(near(hue(colour), h) for h in theme) > 40, colour          # distinct from the C=C, group and split tints
        else:
            assert min(near(hue(colour), h) for h in theme) < 6, colour
        assert min(near(hue(colour), h) for h in warn) > 25, colour


# ---------------------------------------------------------------- sn labels in the drawing
SN_KEY = dict((k, label) for k, _, label in draw.KEY)["sn"]
assert SN_KEY == "sn position assumed"
# the legend text is drawn as paths (no browser font), so the legend is checked through its entries and its swatch colour
SN_SWATCH = "#%02X%02X%02X" % tuple(int(255 * c) for c in draw.HL_SN)


def _sn_label_paths(svg):
    """The sn labels are drawn as paths (no browser font): their fill is the sn ink when assumed, the muted text colour otherwise.
    Returns the number of text paths filled with the sn ink."""
    return svg.upper().count("FILL='%s'" % draw.SN_INK.upper())


@pytest.mark.parametrize("name", ["PC 18:2_18:0", "PC 34:1", "TG 16:0_18:1_18:2", "LPC 18:1", "LPC 0:0/18:1", "PC 18:1/O-16:0", "CL 18:2_18:2_18:1_18:0",
                                  "MGDG 16:0_18:3", "DGTS 16:0_18:1", "PE-nacyl 16:0_18:1_18:1", "MG 18:1"])
def test_assumed_sn_positions_are_labelled_highlighted_and_in_the_key(name):
    ill, svg, assumptions, note = lipid_page.illustrate(normalize(name), name)
    assert ill.sn_assumed and ill.sn_atoms, name
    assert any(a.startswith(ls.SN_ASSUMED_TEXTS) for a in assumptions), assumptions
    assert SN_KEY in [label for _, label in draw._entries(ill)]              # the legend entry
    assert _sn_label_paths(svg) > 0                       # the "sn-1" ... text is drawn in the sn ink
    assert SN_SWATCH in svg.upper()                       # the legend swatch and the highlight on the glycerol carbons
    xml.dom.minidom.parseString(svg.encode())


def test_sn_labels_name_the_positions_the_note_names():
    labels = lambda name: [l for _, l in ls.illustrate(name).sn_atoms]
    assert labels("PC 18:2_18:0") == ["sn-1", "sn-2"]
    assert labels("LPC 18:1") == ["sn-1"] and labels("MG 18:1") == ["sn-1"]            # the free OH of a lyso lipid carries no chain
    assert labels("TG 16:0_18:1_18:2") == ["sn-1", "sn-2", "sn-3"]
    assert labels("MGDG 16:0_18:3") == ["sn-1", "sn-2"]
    assert sorted(labels("CL 18:2_18:2_18:1_18:0")) == ["sn-1", "sn-1'", "sn-2", "sn-2'"]
    assert labels("PE-nacyl 16:0_18:1_18:1") == ["sn-1", "sn-2"]                      # the N-acyl chain is on the head group


@pytest.mark.parametrize("name", ["PC 18:1/16:0", "PC 16:0_16:0", "PE O-18:1_20:4", "TG 16:0/18:1/18:2", "CL 18:2_18:2_18:2_18:2"])
def test_honoured_or_unambiguous_sn_positions_get_labels_only(name):
    ill, svg, assumptions, note = lipid_page.illustrate(normalize(name), name)
    assert ill.sn_atoms and not ill.sn_assumed, name
    assert not any(a.startswith(ls.SN_ASSUMED_TEXTS) for a in assumptions), assumptions
    assert SN_KEY not in [label for _, label in draw._entries(ill)]
    assert _sn_label_paths(svg) == 0                       # plain text colour, no highlight, no legend swatch
    assert SN_SWATCH not in svg.upper()
    # labelled: the label paths are in the picture (the same name without the labels is shorter)
    ill.sn_atoms = []
    assert len(draw.illustration_svg(ill, legend=False)) < len(svg) - 500


@pytest.mark.parametrize("name", ["Cer d18:1/16:0", "SM d18:1/16:0", "FA 18:1", "CAR 16:0", "WE 16:0/18:1", "FAL 18:0", "CE 18:1", "FAHFA 16:0/18:1", "SPB 18:1;O2", "BMP 18:1_18:1"])
def test_non_glycerol_classes_get_no_sn_labels(name):
    ill, svg, assumptions, note = lipid_page.illustrate(normalize(name), name)
    assert ill is not None, (name, note)
    assert ill.sn_atoms == [] and not ill.sn_assumed
    assert SN_KEY not in [label for _, label in draw._entries(ill)] and _sn_label_paths(svg) == 0 and SN_SWATCH not in svg.upper()


def test_the_sn_highlight_does_not_hide_the_other_highlights():
    ill, svg, *_ = lipid_page.illustrate(normalize("PC 34:1"), "PC 34:1")
    up = svg.upper()
    shown = [lab for _, lab in draw._entries(ill)]
    assert shown == [label for key, _, label in draw.KEY if key != "fg"]              # C=C, split and sn each have their entry
    for key, colour, _ in draw.KEY:
        if key != "fg":
            assert "#%02X%02X%02X" % tuple(int(255 * c) for c in colour) in up, key
    sn_ids = {i for i, _ in ill.sn_atoms}
    assert not sn_ids & (set(ill.db_atoms) | set(ill.fg_atoms) | set(ill.split_atoms))        # the glycerol carbons are never in a chain highlight


def test_the_drawing_is_deterministic():
    assert run("TG 52:3")["structure"]["svg"] == run("TG 52:3")["structure"]["svg"]


@pytest.mark.parametrize("name", ["PC 16:0_12:0", "PG 18:1/18:1", "PC 34:1", "PC 34:1;O", "PIP3 16:0_18:1", "DGDG 16:0_18:1", "CL 72:8;O", "TG 52:3;O", "FA 20:4;OH"])
def test_illustrations_are_landscape_and_height_capped(name):
    svg = run(name)["structure"]["svg"]
    m = re.search(r"width='(\d+)px' height='(\d+)px'", svg)
    assert m, name
    w, h = int(m.group(1)), int(m.group(2))
    assert w >= h and h <= draw.MAX_H, (name, w, h)


def test_polar_headgroups_are_oriented_upright():
    from rdkit.Chem import rdDepictor

    for name in ("PC 16:0_12:0", "PC 16:0_16:0", "PG 18:1/18:1", "PC 34:1"):
        mol = Chem.Mol(ls.illustrate(name).mol)
        rdDepictor.Compute2DCoords(mol)
        draw._orient_landscape(mol)
        conf = mol.GetConformer()
        ys = [conf.GetAtomPosition(i).y for i in range(mol.GetNumAtoms())]
        mid_y = (min(ys) + max(ys)) / 2.0
        core = [i for i in range(mol.GetNumAtoms()) if mol.GetAtomWithIdx(i).GetSymbol() in ("P", "N", "S")]
        assert sum(conf.GetAtomPosition(i).y for i in core) / len(core) >= mid_y - 0.15, name


def test_highlight_colours_are_light_pastels_for_balanced_dark_mode():
    """All 4 highlights sit at HSL L >= 0.72 (and <= 0.85) so darkColors.ts converts all 4 uniformly to rich dark halos; SN_INK passes AA in both themes."""
    def hsl(hx):
        c = [int(hx.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4)]
        mx, mn = max(c), min(c)
        l = (mx + mn) / 2
        s = 0.0 if mx == mn else ((mx - mn) / (2 - mx - mn) if l > 0.5 else (mx - mn) / (mx + mn))
        return s, l

    def rel_lum(hx):
        c = [int(hx.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4)]
        c = [v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4 for v in c]
        return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]

    def contrast(a, b):
        la, lb = rel_lum(a), rel_lum(b)
        return (max(la, lb) + 0.05) / (min(la, lb) + 0.05)

    for key, rgb, _ in draw.KEY:
        hx = draw._rgb_hex(rgb)
        _, l = hsl(hx)
        assert 0.72 <= l <= 0.85, (key, hx, l)

    # SN_INK: AA >= 4.5:1 on light #FFFFFF and dark #181B21 (after darkColors.ts 30% white lift for 0.28 <= L < 0.62, S >= 0.2)
    assert contrast(draw.SN_INK, "#FFFFFF") >= 4.5
    s, l = hsl(draw.SN_INK)
    assert 0.28 <= l < 0.62 and s >= 0.2
    c = [int(draw.SN_INK.lstrip("#")[i:i + 2], 16) for i in (0, 2, 4)]
    sn_dark = "#%02X%02X%02X" % tuple(round(v * 0.7 + 255 * 0.3) for v in c)
    assert contrast(sn_dark, "#181B21") >= 4.5


def test_legend_items_and_optional_svg_legend():
    ill = ls.illustrate("PC 34:1;O")
    items = draw.legend_items(ill)
    assert [it["key"] for it in items] == ["db", "fg", "split", "sn"]
    assert [it["label"] for it in items] == [label for _, _, label in draw.KEY]
    svg_plain = draw.illustration_svg(ill, legend=False)
    svg_with = draw.illustration_svg(ill, legend=True)
    # Every legend swatch hex matches what RDKit drew in the molecule highlights
    for it in items:
        assert re.fullmatch(r"#[0-9A-F]{6}", it["color"])
        assert it["color"] in svg_plain.upper(), it
    # legend=False omits the bottom legend strip while keeping sn labels
    h_plain = int(re.search(r"height='(\d+)px'", svg_plain).group(1))
    h_with = int(re.search(r"height='(\d+)px'", svg_with).group(1))
    assert h_plain < h_with and len(svg_plain) < len(svg_with) - 2000
    assert _sn_label_paths(svg_plain) > 0
    # Standalone legend=True rows are horizontally centered
    single_row = draw._legend_rows([(draw.HL_SN, "sn position assumed")], 440)
    assert len(single_row) == 1 and single_row[0][0][0] > 100
    # Runner attaches structured legend when non-empty and omits it when empty
    out_all = run("PC 34:1;O")["structure"]
    assert out_all["legend"] == items
    assert "legend" not in run("PC 16:0_16:0")["structure"]
    # Spec block carries the consistent two-line help popover
    struct_spec = next(b for b in next(m for m in spec.MODULES if m["id"] == "lipid_short_name")["outputs"] if b.get("id") == "structure")
    assert struct_spec["help"] == ["One structure that fits the name, built from templates.", "Shaded parts are assumed: the name does not give them."]


def test_the_page_icon_exists():
    icons = (HERE.parent / "web/src/assets/icons.svg").read_text(encoding="utf-8")
    assert 'id="lipid_short_name"' in icons
    assert '"lipid_short_name"' in (HERE.parent / "web/src/components/Icon.tsx").read_text(encoding="utf-8")


# ================================================================ classes added later (35): glycoglycerolipids, betaine lipids, head-group variants,
# phosphosphingolipids, wax ester, fatty aldehyde. Formulas: LIPID MAPS where it has the compound, otherwise component arithmetic
# (glycerol + fatty acids + head components - water), never the class constants of structure.py.
LM_REFERENCE = json.loads((HERE / "fixtures/lipid/lipidmaps_reference_structures.json").read_text(encoding="utf-8"))
MGDG_NOTE, DGDG_NOTE, GLCA_NOTE = "Hexose drawn as β-galactose (MGDG)", "Dihexose drawn as Gal(α1→6)Gal (DGDG)", "Hexuronic acid drawn as α-glucuronic acid"
BETAINE_NOTE, INOSITOL_NOTE = "Head-group stereocentre drawn without stereochemistry", "Inositol drawn without stereochemistry"
BMP_NOTE = "BMP drawn as S,S 2,2'-diacyl; acyl positions assumed"
# class_full: (species 1, formula 1, species 2, formula 2, notes that must be among the assumptions)
ADDED_CLASSES = {
    "DG-Hex": ("MGDG 16:0/18:1", "C43H80O10", "MGDG 18:2_18:2", "C45H78O10", [MGDG_NOTE]),
    "DG-Hex-ether": ("MGDG O-16:0_18:1", "C43H82O9", "MGDG O-18:2_18:2", "C45H80O9", [MGDG_NOTE]),
    "DG-Hex2": ("DGDG 16:0_18:1", "C49H90O15", "DGDG 18:2_18:2", "C51H88O15", [DGDG_NOTE]),
    "DG-Hex2-ether": ("DGDG O-16:0/18:1", "C49H92O14", "DGDG O-18:2_18:2", "C51H90O14", [DGDG_NOTE]),
    "DG-HexA": ("GlcADG 16:0_18:2", "C43H76O11", "GlcADG 18:1_18:1", "C45H80O11", [GLCA_NOTE]),
    "DG-sq": ("SQDG 16:0_18:1", "C43H80O12S", "SQDG 18:2_18:2", "C45H78O12S", []),
    "MG-Hex": ("MGMG 16:0", "C25H48O9", "MGMG 18:2", "C27H48O9", [MGDG_NOTE]),
    "MG-Hex2": ("DGMG 16:0", "C31H58O14", "DGMG 18:2", "C33H58O14", [DGDG_NOTE]),
    "MG-sq": ("SQMG 16:0", "C25H48O11S", "SQMG 18:2", "C27H48O11S", []),
    "MG-sq-ether": ("SQMG O-16:0", "C25H50O10S", "SQMG O-18:2", "C27H50O10S", []),
    "DGTS": ("DGTS 16:0_18:1", "C44H83NO7", "DGTS 18:2_18:2", "C46H81NO7", [BETAINE_NOTE]),
    "DGTA": ("DGTA 16:0_18:1", "C44H83NO7", "DGTA 18:2_18:2", "C46H81NO7", [BETAINE_NOTE]),
    "DGCC": ("DGCC 16:0_16:0", "C42H81NO8", "DGCC 16:0_18:1", "C44H83NO8", [BETAINE_NOTE]),
    "DGTS-lyso": ("LDGTS 16:0", "C26H51NO6", "LDGTS 18:2", "C28H51NO6", [BETAINE_NOTE]),
    "DGCC-lyso": ("LDGCC 16:0", "C26H51NO7", "LDGCC 18:2", "C28H51NO7", [BETAINE_NOTE]),
    "PE-me": ("PE-NMe 16:0_18:1", "C40H78NO8P", "PE-NMe 18:2_18:2", "C42H76NO8P", []),
    "PE-me2": ("PE-NMe2 16:0_18:1", "C41H80NO8P", "PE-NMe2 18:2_18:2", "C43H78NO8P", []),
    "PA-OEt": ("PEtOH 16:0_18:1", "C39H75O8P", "PEtOH 18:2_18:2", "C41H73O8P", []),
    "PA-OMe": ("PMeOH 16:0_18:1", "C38H73O8P", "PMeOH 18:2_18:2", "C40H71O8P", []),
    "PE-nacyl": ("NAPE 16:0_18:1_16:0", "C55H106NO9P", "NAPE 18:2_18:2_18:2", "C59H104NO9P", ["N-acyl chain taken as the last chain in the name"]),
    "PE-nacyl-lyso": ("LNAPE 16:0_18:1", "C39H76NO8P", "LNAPE 18:2_16:0", "C39H74NO8P", ["N-acyl chain taken as the last chain in the name"]),
    "PE-ether-nacyl": ("NAPE O-16:0_18:1_16:0", "C55H108NO8P", "NAPE O-18:2_18:2_18:2", "C59H106NO8P", ["N-acyl chain taken as the last chain in the name"]),
    "PE-ether-nacyl-lyso": ("LNAPE O-16:0_16:0", "C37H76NO7P", "LNAPE O-18:1_16:0", "C39H78NO7P", ["N-acyl chain taken as the last chain in the name"]),
    "PI-phos": ("PIP 16:0_18:1", "C43H82O16P2", "PIP 18:2_18:2", "C45H80O16P2", ["Phosphate position assumed: 4-", INOSITOL_NOTE]),
    "PI-phos2": ("PIP2 16:0_18:1", "C43H83O19P3", "PIP2 18:2_18:2", "C45H81O19P3", ["Phosphate positions assumed: 4,5-", INOSITOL_NOTE]),
    "PI-phos3": ("PIP3 16:0_18:1", "C43H84O22P4", "PIP3 18:2_18:2", "C45H82O22P4", ["Phosphate positions assumed: 3,4,5-", INOSITOL_NOTE]),
    "BMP": ("BMP 18:1_18:1", "C42H79O10P", "BMP 16:0_18:1", "C40H77O10P", [BMP_NOTE]),
    "CL-lyso": ("MLCL 16:0_18:1_18:1", "C61H116O16P2", "MLCL 18:2_18:2_16:0", "C61H112O16P2", ["Missing acyl position assumed at sn-2'"]),
    "Cer-phos": ("CerP d18:1/16:0", "C34H68NO6P", "CerP d18:1/24:1", "C42H82NO6P", []),
    "Cer-phos-etn": ("CerPE d18:1/16:0", "C36H73N2O6P", "CerPE d18:1/24:1", "C44H87N2O6P", []),
    "Cer-Ins-phos": ("IPC d18:1/16:0", "C40H78NO11P", "IPC d18:1/24:1", "C48H92NO11P", ["Inositol drawn as myo-inositol, phosphate at C1"]),
    "Cer-Hex-Ins-phos": ("MIPC d18:1/16:0", "C46H88NO16P", "MIPC d18:1/24:1", "C54H102NO16P",
                         ["Inositol drawn as myo-inositol, phosphate at C1", "Hexose drawn as α-mannose on inositol O2 (MIPC)"]),
    "SPB-phos": ("S1P d18:1", "C18H38NO5P", "S1P d18:0", "C18H40NO5P", []),
    "WE": ("WE 16:0_18:1", "C34H66O2", "WE 18:2_18:2", "C36H64O2", []),
    "FAL": ("FAL 16:0", "C16H32O", "FAL 18:2", "C18H32O", []),
}
ADDED_SPECIES = [(cf, n, f, notes) for cf, (n1, f1, n2, f2, notes) in ADDED_CLASSES.items() for n, f in ((n1, f1), (n2, f2))]


@pytest.mark.parametrize("cf, name, formula, notes", ADDED_SPECIES, ids=[s[1] for s in ADDED_SPECIES])
def test_added_classes_draw_to_the_independent_formula_and_the_class_gate(cf, name, formula, notes):
    r = normalize(name)
    assert r["class_full"] == cf
    ill = ls.illustrate(r, name)                                            # the class-constant gate runs inside illustrate()
    assert ill.cls == cf and ill.formula == formula
    assert ls.expected_elements(r) == ls.drawn_elements(ill.mol)
    assert Chem.MolFromSmiles(ill.smiles) is not None
    assert set(notes) <= set(ill.assumptions), ill.assumptions
    out = run(name)
    assert "structure" in out and out["no_structure"]["items"] == []


def test_the_added_classes_are_all_the_classes_that_were_added():
    """197 of the 305 LIPID+ classes + CoQ (198 / 306 total) now have verified illustrative structures; only giant multi-sugar Cer-Hex4+ oligosaccharides stay undrawn."""
    import csv

    drawn = set()
    suffixes = ("34:1", "34:1;O2", "16:0", "16:0;O2", "34:1;O3", "36:2", "18:1;O2", "50:1", "24:1;O5", "61:1;O2", "64:0;O", "80:0;O2", "48:0", "27:1;O")
    for f in sorted((PACKAGE / "data/class_info").glob("*.csv")):
        for row in csv.DictReader(f.open(encoding="utf-8")):
            cf = row["class_full"]
            for suffix in suffixes:
                r = normalize(f"{cf} {suffix}")
                if r["status"] != "ok" or r["class_full"] != cf:
                    continue
                try:
                    ls.illustrate(r, f"{cf} {suffix}")
                except ls.Unsupported:
                    continue
                drawn.add(cf)
                break
    assert len(drawn) == 197 and set(ADDED_CLASSES) <= drawn and len(set(ADDED_CLASSES)) == 35
    assert ls.illustrate("CoQ10").cls == "CoQ"
    assert {"CoA", "AMP", "VAE", "ST", "ST-Gly", "ST-Tau", "ST-Phe", "ST-Ala", "ST-Xle", "ST-sulf", "ST-Hex",
            "PT", "PnC", "PnE", "CDP-DAG", "CPA", "CL-lyso2", "BMP-oacyl", "As-PL", "SL", "SM-lyso",
            "Cer-Hex-sulf", "Cer-Hex2-NeuAc", "Cer-Hex3-HexNAc-NeuAc", "TG-oacyl", "WD"} <= drawn
    assert not drawn & {"Cer-Hex4", "Cer-Hex4-HexNAc2-Fuc-NeuAc"}


def test_expanded_aliases_and_syntaxes_parse_and_draw():
    """mzDesk 1.2.20 aliases & syntaxes: Acyl-CoA / chain-first CoA & CAR, CoQ aliases, TAG/DAG/MAG, Ptd*, PIP regioisomers, FAHFA nested ester, ST-AA."""
    cases = [
        ("16:0-CoA", "CoA", "CoA 16:0", "C37H66N7O17P3S"),
        ("18:1(9Z)-CoA", "CoA", "CoA 18:1", "C39H68N7O17P3S"),
        ("Acyl-CoA 16:0", "CoA", "CoA 16:0", "C37H66N7O17P3S"),
        ("FA-CoA 16:0", "CoA", "CoA 16:0", "C37H66N7O17P3S"),
        ("CoA-16:0", "CoA", "CoA 16:0", "C37H66N7O17P3S"),
        ("16:0-CAR", "CAR", "CAR 16:0", "C23H45NO4"),
        ("UQ10", "CoQ", "CoQ 59:12;O4", "C59H90O4"),
        ("Co(Q10)", "CoQ", "CoQ 59:12;O4", "C59H90O4"),
        ("TAG 16:0_18:1_18:2", "TG", "TG 52:3", "C55H100O6"),
        ("PtdCho 16:0/18:1", "PC", "PC 34:1", "C42H82NO8P"),
        ("PI(4,5)P2 38:4", "PI-phos2", "PI-phos2 38:4", "C47H85O19P3"),
        ("LysoSM d18:1", "SM-lyso", "SM-lyso 18:1;O2", "C23H49N2O5P"),
        ("SPC 18:1;O2", "SM-lyso", "SM-lyso 18:1;O2", "C23H49N2O5P"),
        ("Sulfatide d18:1/16:0", "Cer-Hex-sulf", "Cer-Hex-sulf 34:1;O2", "C40H77NO11S"),
        ("CholE 18:1", "ST-oacyl", "ST-oacyl 45:2;O", "C45H78O2"),
        ("FAHFA 18:0;9O(FA 16:0)", "FAHFA", "FAHFA 34:0;O", "C34H66O4"),
        ("FA 18:0;9O(FA 16:0)", "FAHFA", "FAHFA 34:0;O", "C34H66O4"),
        ("ST 24:1;O4;Phe", "ST-Phe", "ST-Phe 24:1;O5", "C33H49NO6"),
        ("ST-Ala 24:1;O5", "ST-Ala", "ST-Ala 24:1;O5", "C27H45NO6"),
        ("ST 24:1;O4;Gly;S", "ST-Gly-sulf", "ST-Gly-sulf 24:1;O4", "C26H43NO8S"),
        ("S1P 18:1;O2", "SPB-phos", "SPB-phos 18:1;O2", "C18H38NO5P"),
    ]
    for name, cls, l1, formula in cases:
        r = normalize(name)
        assert r["status"] == "ok" and r["class_full"] == cls and r["L1"] == l1, (name, r)
        ill = ls.illustrate(r, name)
        assert ill.formula == formula, (name, ill.formula, formula)
    assert normalize("CholE 18:1")["LM_species"] == "CE 18:1"
    # FAHFA 18:0;9O(FA 16:0) uses the given C9 ester position with zero assumptions
    ill_pahsa = ls.illustrate("FAHFA 18:0;9O(FA 16:0)")
    assert ill_pahsa.assumptions == [] and ill_pahsa.fg_atoms == []


def test_new_classes_match_pubchem_canonical_isomeric_smiles():
    """Verify exact stereochemical parity against PubChem canonical isomeric SMILES for CoA, bile acids, and steroids."""
    refs = [
        ("CoA 16:0", "CCCCCCCCCCCCCCCC(=O)SCCNC(=O)CCNC(=O)[C@@H](C(C)(C)COP(=O)(O)OP(=O)(O)OC[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=NC3=C(N=CN=C32)N)O)OP(=O)(O)O)O"),
        ("ST 27:1;O", "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"),
        ("ST 24:1;O5", "C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C"),
        ("ST 24:1;O4;Gly", "C[C@H](CCC(=O)NCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C"),
        ("ST 24:1;O4;Tau", "C[C@H](CCC(=O)NCCS(=O)(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C"),
        ("ST 18:3;O2", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=C3C=CC(=C4)O"),
        ("ST 21:2;O2", "CC(=O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"),
        ("ST 21:3;O2", "CC(=O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)C"),
        ("ST 21:3;O5", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2[C@@H](C[C@]4([C@H]3CC[C@]4(C(=O)CO)O)C)O"),
    ]
    for name, pub_smi in refs:
        assert ls.illustrate(name).smiles == canon(pub_smi), name


def test_added_class_formula_gate_refuses_a_wrong_drawing(monkeypatch):
    for name in ("MGDG 16:0/18:1", "DGTS 16:0_18:1", "PIP2 16:0_18:1", "WE 16:0_18:1", "IPC d18:1/16:0"):
        real = ls.build
        monkeypatch.setattr(ls, "build", lambda r, raw=None: ("CCCCCCCC(=O)OC", [], False))
        with pytest.raises(ls.Unsupported, match="does not match"):
            ls.illustrate(name)
        monkeypatch.setattr(ls, "build", real)
        assert ls.illustrate(name)


@pytest.mark.parametrize("name", [n for n in LM_REFERENCE if n != "PI 16:0/18:1"])
def test_added_classes_equal_the_lipidmaps_structure(name):
    """Same canonical isomeric SMILES as the LIPID MAPS structure of that species (sugar anomers and ring stereo, sn configuration, C=C geometry)."""
    ref = LM_REFERENCE[name]
    ill = ls.illustrate(name)
    assert ill.formula == ref["formula"], ref["lm_name"]
    assert ill.smiles == canon(ref["smiles"]), ref["lm_name"]


def test_glcadg_is_the_alpha_glucuronide_of_lipidmaps_and_not_the_beta_anomer():
    """LIPID MAPS LMGL05010088 (alpha-GlcADAG) and Okazaki 2013: 1,2-diacyl-3-O-alpha-glucuronosyl-sn-glycerol. The beta anomer differs only at the anomeric carbon."""
    ref = LM_REFERENCE["GlcADG 16:0/16:0"]
    ill = ls.illustrate("GlcADG 16:0/16:0")
    assert ill.smiles == canon(ref["smiles"])
    beta = ref["smiles"].replace("O([C@@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](C(=O)O)O1)", "O([C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](C(=O)O)O1)")
    assert beta != ref["smiles"] and ill.smiles != canon(beta)


# ---------------------------------------------------------------- sugars and inositol against reference structures
FREE_SUGARS = {            # PubChem (CID 439353, 439357, 444791, 185698, 25201702; the beta-glucuronic acid, CID 441478, is the negative control)
    "beta-D-galactopyranose": "C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O",
    "alpha-D-galactopyranose": "C([C@@H]1[C@@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O",
    "alpha-D-glucopyranuronic acid": "[C@@H]1([C@@H]([C@H](O[C@@H]([C@@H]1O)O)C(=O)O)O)O",
    "beta-D-glucopyranuronic acid": "[C@@H]1([C@@H]([C@H](O[C@H]([C@@H]1O)O)C(=O)O)O)O",
    "alpha-D-mannopyranose": "C([C@@H]1[C@H]([C@@H]([C@@H]([C@H](O1)O)O)O)O)O",
    "6-sulfo-alpha-D-quinovose": "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)S(=O)(=O)O",
}
GLYCOSIDATION = AllChem.ReactionFromSmarts("[C;R:1]([OH:2])[O;R:3]>>[C:1]([O:2]C)[O:3]")      # free sugar -> its methyl glycoside (the anomeric OH)
MYO_1_PHOSPHATE = "COP(=O)(O)O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@H]1O"             # from LIPID MAPS LMGP06010001 (1D-myo-inositol-1-phosphate)


def glycoside_query(free):
    products = []
    for p in GLYCOSIDATION.RunReactants((Chem.MolFromSmiles(free),)):
        Chem.SanitizeMol(p[0])
        products.append(Chem.MolToSmiles(p[0]))
    assert len(set(products)) == 1
    return Chem.MolFromSmiles(products[0])


def has_sugar(name, free):
    return ls.illustrate(name).mol.HasSubstructMatch(glycoside_query(FREE_SUGARS[free]), useChirality=True)


def cip_codes(mol, smarts):
    """CIP labels of the atoms matched by the first atoms of smarts (atom order of the pattern)."""
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    hit = m.GetSubstructMatch(Chem.MolFromSmarts(smarts))
    return [m.GetAtomWithIdx(i).GetProp("_CIPCode") for i in hit if m.GetAtomWithIdx(i).HasProp("_CIPCode")]


def test_the_sugar_templates_are_the_reference_sugars():
    for tail, free in ((ls.GAL_B, "beta-D-galactopyranose"), (ls.GAL_A, "alpha-D-galactopyranose"), (ls.GLCA_A, "alpha-D-glucopyranuronic acid"),
                       (ls.MAN_A, "alpha-D-mannopyranose"), (ls.SQ_A, "6-sulfo-alpha-D-quinovose")):
        assert canon("O" + tail) == canon(FREE_SUGARS[free]), free
    assert canon(ls.GLC) == canon("C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O")                    # beta-D-glucopyranose, the Cer-Hex sugar


def test_each_sugar_in_the_drawn_lipids_is_the_stated_sugar_and_not_its_anomer():
    assert has_sugar("MGDG 16:0/18:1", "beta-D-galactopyranose") and not has_sugar("MGDG 16:0/18:1", "alpha-D-galactopyranose")
    assert has_sugar("MGMG 16:0", "beta-D-galactopyranose") and not has_sugar("MGMG 16:0", "alpha-D-galactopyranose")
    assert has_sugar("GlcADG 16:0_18:2", "alpha-D-glucopyranuronic acid") and not has_sugar("GlcADG 16:0_18:2", "beta-D-glucopyranuronic acid")
    assert has_sugar("SQDG 16:0_18:1", "6-sulfo-alpha-D-quinovose") and has_sugar("SQMG 16:0", "6-sulfo-alpha-D-quinovose")
    assert has_sugar("MIPC d18:1/16:0", "alpha-D-mannopyranose")
    for name in ("DGDG 16:0_18:1", "DGMG 16:0"):                                    # alpha-Gal-(1->6)-beta-Gal: both anomers are in the molecule
        assert has_sugar(name, "beta-D-galactopyranose") and has_sugar(name, "alpha-D-galactopyranose"), name


def test_the_digalactosyl_link_is_to_c6_of_the_inner_galactose():
    for name in ("DGDG 16:0_18:1", "DGMG 16:0"):
        mol = ls.illustrate(name).mol
        # outer anomeric C - O - CH2 - ring C next to the ring O of the inner sugar (C6 of the inner galactose), and the inner anomeric C carries the glycerol
        assert mol.HasSubstructMatch(Chem.MolFromSmarts("[CX4;R]([OX2;R])[OX2][CH2][CX4;R][OX2;R]")), name
        assert mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2]([CH]O)O[CX4;R]([OX2;R])[CX4;R]")), name
        assert sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "O" and a.IsInRing()) == 2


def test_myo_inositol_has_the_myo_configuration_and_the_phosphate_and_mannose_sit_on_c1_and_c2():
    import numpy as np

    for name in ("IPC d18:1/16:0", "MIPC d18:1/16:0"):
        assert ls.illustrate(name).mol.HasSubstructMatch(Chem.MolFromSmiles(MYO_1_PHOSPHATE), useChirality=True), name
    # 3D: myo = four hydroxyls on one face, two on the other with exactly one ring atom between them (1,2,3,5 / 4,6)
    mol = Chem.AddHs(Chem.MolFromSmiles("O" + ls.MYO))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    conf = mol.GetConformer()
    ring = next(r for r in mol.GetRingInfo().AtomRings() if len(r) == 6)
    pts = np.array([list(conf.GetAtomPosition(i)) for i in ring])
    normal = np.linalg.svd(pts - pts.mean(0))[2][2]
    faces = []
    for i in ring:
        o = next(n for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetSymbol() == "O").GetIdx()
        faces.append(bool(np.dot(np.array(list(conf.GetAtomPosition(o))) - np.array(list(conf.GetAtomPosition(i))), normal) > 0))
    assert sorted((faces.count(True), faces.count(False))) == [2, 4]
    minority = [k for k, up in enumerate(faces) if up == (faces.count(True) == 2)]
    assert (minority[1] - minority[0]) in (2, 4)
    # mannose is on the carbon next to C1 that carries the axial hydroxyl (C2): the pattern is MYO_1_PHOSPHATE with a C on the O of its last ring atom
    mipc = ls.illustrate("MIPC d18:1/16:0").mol
    assert mipc.HasSubstructMatch(Chem.MolFromSmiles(MYO_1_PHOSPHATE.replace("[C@H]1O", "[C@H]1OC")), useChirality=True)
    assert not ls.illustrate("IPC d18:1/16:0").mol.HasSubstructMatch(Chem.MolFromSmiles(MYO_1_PHOSPHATE.replace("[C@H]1O", "[C@H]1OC")), useChirality=True)


def test_sulfoquinovose_is_neutral_sulfonic_acid_on_c6():
    mol = ls.illustrate("SQDG 16:0_18:1").mol
    assert mol.HasSubstructMatch(Chem.MolFromSmarts("[CH2]([C;R])S(=O)(=O)[OH]"))
    assert not any(a.GetFormalCharge() for a in mol.GetAtoms())


# ---------------------------------------------------------------- head groups and chain roles
def chain_size(mol, start, block):
    """(carbons, C=C) of the chain that starts at atom `start` and does not pass through atom `block`."""
    seen, todo = {start}, [start]
    while todo:
        for nb in mol.GetAtomWithIdx(todo.pop()).GetNeighbors():
            if nb.GetIdx() != block and nb.GetIdx() not in seen:
                seen.add(nb.GetIdx())
                todo.append(nb.GetIdx())
    carbons = sum(mol.GetAtomWithIdx(i).GetSymbol() == "C" for i in seen)
    dbs = sum(b.GetBondTypeAsDouble() == 2 and b.GetBeginAtomIdx() in seen and b.GetEndAtomIdx() in seen for b in mol.GetBonds())
    return carbons, dbs


def acyl_chains(mol, smarts):
    """[(C count including C1, C=C count)] of every acyl group matched by smarts: atom 0 = the carbonyl C, 2 = its alpha C."""
    return sorted((chain_size(mol, m[2], m[0])[0] + 1, chain_size(mol, m[2], m[0])[1]) for m in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)))


ESTER, ESTERS, AMIDE = "[CX3](=O)([#6])O[CH]", "[CX3](=O)([#6])O[CX4]", "[CX3](=O)([#6])[NH]CCOP"       # sn-2 ester / every ester


def test_betaine_heads_are_the_documented_structures():
    pattern = {"DGTS": "[CH2](O[CH2][CH2][CH]([N+](C)(C)C)C(=O)[O-])", "DGTA": "[CH2](O[CH2][CH](C[N+](C)(C)C)C(=O)[O-])",
               "DGCC": "[CH2](O[CH](C(=O)[O-])O[CH2][CH2][N+](C)(C)C)"}
    for cf, smarts in pattern.items():
        mol = ls.illustrate(f"{cf} 16:0_18:1").mol
        assert len(mol.GetSubstructMatches(Chem.MolFromSmarts(smarts))) == 1, cf
        assert sorted(a.GetFormalCharge() for a in mol.GetAtoms() if a.GetFormalCharge()) == [-1, 1], cf
        assert len(cip(mol)[0]) == 1, cf                                             # only the glycerol C2 is a defined stereocentre: the head-group carbon is drawn without
    for name in ("DGTS 16:0_18:1", "DGTA 16:0_18:1"):
        assert ls.illustrate(name).formula == "C44H83NO7"
    assert ls.illustrate("DGTS 16:0_18:1").smiles != ls.illustrate("DGTA 16:0_18:1").smiles          # isomers, not the same molecule


def test_betaine_and_sugar_glycerolipids_keep_the_sn_glycerol_configuration_of_the_phospholipids():
    backbone = Chem.MolFromSmarts("CC(=O)O[C@H](COC(=O)C)CO*")                      # sn-1 / sn-2 acyl, sn-3 O-substituent (the PC / PE / PG configuration)
    assert ls.illustrate("PC 16:0/18:1").mol.HasSubstructMatch(backbone, useChirality=True)
    assert not ls.illustrate("PC 16:0/18:1").mol.HasSubstructMatch(Chem.MolFromSmarts("CC(=O)O[C@@H](COC(=O)C)CO*"), useChirality=True)
    for name in ("MGDG 16:0/18:1", "DGDG 16:0/18:1", "GlcADG 16:0/18:1", "SQDG 16:0/18:1", "DGTS 16:0/18:1", "DGTA 16:0/18:1", "DGCC 16:0/18:1"):
        assert ls.illustrate(name).mol.HasSubstructMatch(backbone, useChirality=True), name
    lyso = Chem.MolFromSmarts("CC(=O)OC[C@@H](O)CO*")                               # 1-acyl-sn-glycerol with the head at sn-3 (as PC-lyso)
    assert ls.illustrate("PC-lyso 16:0").mol.HasSubstructMatch(lyso, useChirality=True)
    for name in ("SQMG 16:0", "MGMG 16:0", "DGMG 16:0", "LDGTS 16:0", "LDGCC 16:0"):
        assert ls.illustrate(name).mol.HasSubstructMatch(lyso, useChirality=True), name


def test_pe_methyl_pa_alkyl_heads():
    assert ls.illustrate("PE-NMe 16:0_18:1").mol.HasSubstructMatch(Chem.MolFromSmarts("P(=O)([OH])OCC[NH][CH3]"))
    assert ls.illustrate("PE-NMe2 16:0_18:1").mol.HasSubstructMatch(Chem.MolFromSmarts("P(=O)([OH])OCCN([CH3])[CH3]"))
    assert ls.illustrate("PEtOH 16:0_18:1").mol.HasSubstructMatch(Chem.MolFromSmarts("P(=O)([OH])O[CH2][CH3]"))
    assert ls.illustrate("PMeOH 16:0_18:1").mol.HasSubstructMatch(Chem.MolFromSmarts("P(=O)([OH])O[CH3]"))


def test_ring_phosphates_are_at_the_assumed_positions():
    """C1 is the ring carbon with the glycerophosphate; the other phosphates are 3 bonds away (C4), 3 and 2 (C4, C5), 2, 3 and 2 (C3, C4, C5)."""
    def distances(name):
        mol = ls.illustrate(name).mol
        c1 = mol.GetSubstructMatch(Chem.MolFromSmarts("[C;R]OP(=O)([OH])O[CH2]"))[0]
        others = [m[0] for m in mol.GetSubstructMatches(Chem.MolFromSmarts("[C;R]OP(=O)([OH])[OH]"))]
        return sorted(len(Chem.GetShortestPath(mol, c1, i)) - 1 for i in others)
    assert distances("PIP 16:0_18:1") == [3] and distances("PIP2 16:0_18:1") == [2, 3] and distances("PIP3 16:0_18:1") == [2, 2, 3]
    assert distances("PI 16:0_18:1") == []


def test_bmp_is_the_s_s_2_2_prime_diacyl_sn1_sn1_prime_glycerophosphoglycerol():
    for name in ("BMP 18:1_18:1", "BMP 16:0_18:1", "BMP 36:2"):
        ill = ls.illustrate(name)
        assert cip(ill.mol)[0] == ["S", "S"], name                                   # sn-1-phosphate glycerols are S when C2 carries the acyl O
        assert len(ill.mol.GetSubstructMatches(Chem.MolFromSmarts("[CH2]([OH])[CH](OC(=O)[#6])[CH2]OP"))) == 2          # both glycerols: acyl on C2, free OH on C3, phosphate on C1
        assert len(ill.mol.GetSubstructMatches(Chem.MolFromSmarts("[CH2]O[PX4](=O)([OH])O[CH2]"))) == 1               # one phosphodiester joining the two C1
    ill = ls.illustrate("BMP 16:0_18:1")
    assert acyl_chains(ill.mol, ESTER) == [(16, 0), (18, 1)]
    assert ill.formula == ls.illustrate("PG 16:0_18:1").formula                       # BMP is an isomer of PG


def test_mlcl_is_cl_with_the_sn_2_prime_acyl_removed():
    mlcl, cl = ls.illustrate("MLCL 16:0_18:1_18:1"), ls.illustrate("CL 16:0_18:1_18:1_18:1")
    assert cl.formula == "C79H148O17P2" and mlcl.formula == "C61H116O16P2"               # CL minus C18H32O (one oleoyl replaced by H)
    assert len(mlcl.mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)([#6])O[#6]"))) == 3
    assert len(mlcl.mol.GetSubstructMatches(Chem.MolFromSmarts("[CH]([OH])([CH2]OC(=O))[CH2]OP"))) == 1               # sn-1' acyl, free sn-2' OH
    assert len(mlcl.mol.GetSubstructMatches(Chem.MolFromSmarts("[CH]([OH])([CH2]OP)[CH2]OP"))) == 1                   # the central glycerol


def test_nacyl_chain_follows_the_last_written_chain_and_otherwise_the_most_saturated():
    ill = ls.illustrate("NAPE 16:0/18:1/18:2")                                       # slash order: sn-1 16:0, sn-2 18:1, N-acyl 18:2
    assert acyl_chains(ill.mol, AMIDE) == [(18, 2)] and acyl_chains(ill.mol, ESTERS) == [(16, 0), (18, 1)]
    assert ill.assumptions == ["N-acyl chain taken as the last chain in the name"]
    ill = ls.illustrate("NAPE 16:0_18:1_18:2")                                       # underscores: the N-acyl chain is still the last one written, the sn positions are assumed
    assert acyl_chains(ill.mol, AMIDE) == [(18, 2)]
    assert ill.assumptions == ["N-acyl chain taken as the last chain in the name", "sn positions assumed: sn-1 16:0, sn-2 18:1"]
    ill = ls.illustrate("NAPE 50:1")                                                  # a sum: nothing says which chain is on N, the most saturated one is drawn there
    assert acyl_chains(ill.mol, AMIDE) == [(16, 0)] and "N-acyl chain assumed to be the most saturated one" in ill.assumptions and ill.split_atoms
    ill = ls.illustrate("NAPE O-16:0_18:1_16:0")                                      # the ether chain is at sn-1 and cannot be the N-acyl chain
    assert acyl_chains(ill.mol, AMIDE) == [(16, 0)] and acyl_chains(ill.mol, ESTER) == [(18, 1)]
    ether = ill.mol.GetSubstructMatch(Chem.MolFromSmarts("[CH2;!$(C=O)]O[CH2][CH](OC(=O))[CH2]OP"))
    assert chain_size(ill.mol, ether[0], ether[1]) == (16, 0)
    ill = ls.illustrate("LNAPE 16:0_18:1")                                            # lyso: sn-1 acyl is the first chain, N-acyl the last
    assert acyl_chains(ill.mol, AMIDE) == [(18, 1)] and acyl_chains(ill.mol, "[CX3](=O)([#6])O[CH2]") == [(16, 0)]


def test_wax_ester_acid_and_alcohol_roles():
    ester = "[CX3](=O)([#6])O[CH2][#6]"
    ill = ls.illustrate("WE 16:0_18:1")                                              # the name gives no roles: the more saturated chain is the acid
    assert acyl_chains(ill.mol, ester) == [(16, 0)]
    m = ill.mol.GetSubstructMatch(Chem.MolFromSmarts(ester))
    assert chain_size(ill.mol, m[4], m[3]) == (18, 1)
    assert ill.assumptions == ["Fatty acid and fatty alcohol chains assumed: the more saturated chain as the acid"] and ill.split_atoms
    assert ls.illustrate("WE 18:1_16:0").smiles == ill.smiles == ls.illustrate("WE 34:1").smiles == ls.illustrate("WE 16:0/18:1").smiles
    assert ls.illustrate("WE 16:0_16:0").assumptions == [] and ls.illustrate("WE 18:2_18:2").assumptions == []


def test_fatty_aldehyde_is_an_aldehyde():
    ill = ls.illustrate("FAL 18:2")
    assert ill.mol.HasSubstructMatch(Chem.MolFromSmarts("[CH1](=O)[CH2]")) and ill.formula == "C18H32O"
    smiles, _, split = ls._single_chain("FAL", None, {"C": 16, "DB": 1, "O": 0}, [])             # the sum-level path marks the chain and still keeps the aldehyde H
    assert split and "[CH:4](=O)" in smiles
    assert CalcMolFormula(Chem.MolFromSmiles(re.sub(r":\d+\]", "]", smiles))) == "C16H30O"


def test_phosphosphingolipids_are_natural_d_erythro_and_have_the_stated_heads():
    for name, head in (("CerP d18:1/16:0", "[CH2]OP(=O)([OH])[OH]"), ("CerPE d18:1/16:0", "[CH2]OP(=O)([OH])OCC[NH2]"), ("IPC d18:1/16:0", "[CH2]OP(=O)([OH])O[C;R]"),
                       ("MIPC d18:1/16:0", "[CH2]OP(=O)([OH])O[C;R]")):
        mol = ls.illustrate(name).mol
        assert mol.HasSubstructMatch(Chem.MolFromSmarts(head)), name
        assert cip_codes(mol, "[CH](N)([CH2]O)[CH](O)C=C") == ["S", "R"], name       # (2S,3R), as in sphingosine
    assert cip(ls.illustrate("S1P d18:1").mol)[0] == ["S", "R"]


def test_an_added_class_example_through_the_page_shows_the_notes():
    o = run("GlcADG 16:0_18:2")
    assert o["assumptions"]["items"] == [GLCA_NOTE, "sn positions assumed: sn-1 16:0, sn-2 18:2"]
    assert o["lipid_plus"]["values"]["L1"] == "DG-HexA 34:2" and "structure" in o
    o = run("MIPC d18:1/16:0")
    assert o["assumptions"]["items"][1:] == ["Inositol drawn as myo-inositol, phosphate at C1", "Hexose drawn as α-mannose on inositol O2 (MIPC)"]
