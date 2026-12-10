"""同位素引擎（mzdesk/ms1/isotopes.py）：与加合物算术一致、分辨率缩放与合并、M−1（硼）、Jensen-Shannon 相似度、Theoretical / Mass search 页。"""
import time

import pytest
from fastapi.testclient import TestClient

import fake_pubchem as fp
from mzdesk.api import verdicts
from mzdesk.api.app import app
from mzdesk.api.runners.ms1 import run_search
from mzdesk.ms1 import adduct_math
from mzdesk.ms1 import exact_mass as em
from mzdesk.ms1 import isotopes as iso
from mzdesk.spec import CAFFEINE_MS1, METFORMIN_MS1, MODULES, MS1_ADDUCTS_NEG, MS1_ADDUCTS_POS, PIPELINES

client = TestClient(app)
ALL = MS1_ADDUCTS_POS[1:] + MS1_ADDUCTS_NEG[1:]


def by_offset(p):
    out = {}
    for x in p["peaks"]:
        out[x["offset"]] = out.get(x["offset"], 0.0) + x["abundance"]
    return out


def test_ms1_adducts_cover_extended_ions():
    assert {"[M]-", "[M+2H]2+", "[M-2H]2-", "[M+ACN+H]+", "[M+H-2H2O]+", "[M-H-CO2]-"} <= set(ALL)


@pytest.mark.parametrize("adduct", ALL)
def test_monoisotopic_mz_is_the_adduct_arithmetic(adduct):
    spec = adduct_math.parse_adduct(adduct)
    for formula in ("C8H10N4O2", "C42H82NO8P"):
        mz, ion = adduct_math.ion_mz_and_formula(formula, adduct)
        p = iso.pattern(formula, adduct, "Unit mass")
        assert p["mono_mz"] == pytest.approx(mz, rel=1e-7)          # 0.1 ppm
        assert p["ion_formula"] == ion
        assert p["charge"] == spec.charge
        top = next(x for x in p["peaks"] if x["offset"] == 0)
        assert top["mz"] == pytest.approx(mz, abs=0.02)


def test_caffeine_m_plus_1():
    # 手算：8*0.0107/0.9893 + 4*0.00364/0.99636 + 11*0.000115 + 2*0.00038/0.99762 ≈ 0.103
    for res in ("Unit mass", "Q-TOF 30k", "Orbitrap 60k"):
        p = iso.pattern("C8H10N4O2", "[M+H]+", res)
        assert 9.0 <= by_offset(p)[1] <= 11.0 and by_offset(p)[1] == pytest.approx(10.3, abs=0.5)
    import IsoSpecPy
    d = IsoSpecPy.IsoTotalProb(formula="C8H11N4O2", prob_to_cover=0.99999, get_confs=False)
    m1 = sum(pr for m, pr in zip(d.masses, d.probs) if 0.5 < m - min(d.masses) < 1.5)
    assert by_offset(iso.pattern("C8H10N4O2", "[M+H]+", "Unit mass"))[1] == pytest.approx(m1 / max(d.probs) * 100, rel=1e-3)


def test_resolution_merging():
    q, o, u = (iso.pattern("C8H10N4O2", "[M+H]+", r) for r in ("Q-TOF 30k", "Orbitrap 60k", "Unit mass"))
    assert [x["label"] for x in u["peaks"]] == [x["label"] for x in q["peaks"]] == ["M", "M+1", "M+2"]
    assert len(o["peaks"]) > len(q["peaks"])                              # 60k 分开 13C 和 15N
    assert [x["label"] for x in o["peaks"] if x["offset"] == 1] == ["M+1 (a)", "M+1 (b)"]
    assert max(x["abundance"] for x in u["peaks"]) == 100 and min(x["abundance"] for x in u["peaks"]) >= 0.1


@pytest.mark.parametrize("formula,adduct,m2", [("C6H5Cl", "[M]+", (30.0, 34.0)), ("C6H5Br", "[M]+", (93.0, 103.0))])
def test_halogen_m_plus_2(formula, adduct, m2):
    p = by_offset(iso.pattern(formula, adduct, "Unit mass"))
    assert m2[0] <= p[2] / p[0] * 100 <= m2[1]        # 35Cl/37Cl ≈ 32 %，79Br/81Br ≈ 97 %


def test_boron_has_an_m_minus_1_peak():
    # 氯马司特 C14H10BNO3：10B（19.9 %）在 M−1，约为 11B 峰的 25 %；M = 11B（与 PubChem 单同位素质量一致）
    p = iso.pattern("C14H10BNO3", "[M+H]+", "Orbitrap 60k")
    labels = {x["label"]: x for x in p["peaks"]}
    assert p["ion_formula"] == "C14H11BNO3+" and p["mono_mz"] == pytest.approx(251.0753733 + 1.00727646 + 0.0000, abs=2e-3)
    assert labels["M−1"]["abundance"] == pytest.approx(24.9, abs=1.0) and labels["M−1"]["mz"] < p["mono_mz"]
    assert max(p["peaks"], key=lambda x: x["abundance"])["label"].startswith("M ")
    assert iso.pattern("C14H10BNO3", "[M+H]+", "Unit mass")["peaks"][0]["label"] == "M−1"


def test_charged_formula_and_errors():
    p = iso.pattern("C5H14NO+", "[M]+", "Unit mass")
    assert p["ion_formula"] == "C5H14NO+" and p["mono_mz"] == pytest.approx(104.1070, abs=1e-4)
    for bad, adduct in [("C6H5D", "[M+H]+"), ("C8H10N4O2[13C]", "[M+H]+"), ("Xx2", "[M+H]+"), ("", "[M+H]+"),
                        ("CH4", "[M-2H2O+H]+"), ("C8H10N4O2", "[M+Foo]+")]:
        with pytest.raises(ValueError):
            iso.pattern(bad, adduct)
    for bad_res in ("R=1", 0, -100, float("nan"), True):
        with pytest.raises(ValueError):
            iso.pattern("C8H10N4O2", "[M+H]+", bad_res)


def test_bounded_generator_handles_combinatorial_blowup():
    # Sn10Se10 has huge combinatorial fine structure; bounded IsoOrderedGenerator must complete fast without OOM
    t0 = time.monotonic()
    p = iso.pattern("Sn10Se10", "[M]+", "Orbitrap 60k")
    elapsed = time.monotonic() - t0
    assert elapsed < 5.0
    assert p["ion_formula"] == "Se10Sn10+"
    assert len(p["peaks"]) >= 10
    assert max(x["abundance"] for x in p["peaks"]) == pytest.approx(100.0)
    assert min(x["abundance"] for x in p["peaks"]) >= iso.MIN_REL


def test_instrument_resolution_scaling_and_custom_numeric():
    # Orbitrap R(m/z) = R_200 * sqrt(200 / mz), FT-ICR R(m/z) = R_200 * (200 / mz), Q-TOF / numeric constant
    assert iso.effective_resolution("Orbitrap 60k", 200.0) == pytest.approx(60000.0)
    assert iso.effective_resolution("Orbitrap 60k", 800.0) == pytest.approx(30000.0)
    assert iso.effective_resolution("Orbitrap 240k", 517.287) == pytest.approx(240000.0 * (200.0 / 517.287) ** 0.5)
    assert iso.effective_resolution("FT-ICR 200k", 200.0) == pytest.approx(200000.0)
    assert iso.effective_resolution("FT-ICR 200k", 800.0) == pytest.approx(50000.0)
    assert iso.effective_resolution("Q-TOF 30k", 800.0) == pytest.approx(30000.0)
    assert iso.effective_resolution(120000, 800.0) == pytest.approx(120000.0)
    assert iso.effective_resolution("Unit mass", 200.0) is None

    # Taurocholate C26H45NO7S [M-H]- (m/z ~514): M+3 fine peaks (34S+13C vs 13C3) merged at Orbitrap 60k, resolved at 240k / FT-ICR 200k / custom 120k
    o60 = iso.pattern("C26H45NO7S", "[M-H]-", "Orbitrap 60k")
    o240 = iso.pattern("C26H45NO7S", "[M-H]-", "Orbitrap 240k")
    ft200 = iso.pattern("C26H45NO7S", "[M-H]-", "FT-ICR 200k")
    custom_hi = iso.pattern("C26H45NO7S", "[M-H]-", 120000)
    custom_lo = iso.pattern("C26H45NO7S", "[M-H]-", 30000)

    assert [x["label"] for x in o60["peaks"] if x["offset"] == 3] == ["M+3"]
    assert [x["label"] for x in o240["peaks"] if x["offset"] == 3] == ["M+3 (a)", "M+3 (b)"]
    assert [x["label"] for x in ft200["peaks"] if x["offset"] == 3] == ["M+3 (a)", "M+3 (b)"]
    assert [x["label"] for x in custom_hi["peaks"] if x["offset"] == 3] == ["M+3 (a)", "M+3 (b)"]
    assert custom_hi["resolution"] == pytest.approx(120000.0)
    assert [x["label"] for x in custom_lo["peaks"] if x["offset"] == 3] == ["M+3"]


def test_merge_does_not_chain_across_weak_flanking_peaks():
    # R = 1000 at m/z 100 -> FWHM = 0.1 Da; 4 peaks spaced 0.8 FWHM (0.08 Da) apart
    # Strong central pair merges into centroid 100.12; outer weak peaks are 1.2 FWHM away -> 3 clusters (no chaining)
    fine = [(100.00, 10.0), (100.08, 100.0), (100.16, 100.0), (100.24, 10.0)]
    merged = iso._merge(fine, 1000)
    assert len(merged) == 3
    assert [mz for mz, _ in merged] == pytest.approx([100.00, 100.12, 100.24], abs=1e-6)
    assert [ab for _, ab in merged] == pytest.approx([10.0, 200.0, 10.0], abs=1e-6)


def test_jensen_shannon_isotope_similarity():
    p = iso.pattern("C8H10N4O2", "[M+H]+", "Q-TOF 30k")["peaks"]
    perfect = [(x["mz"], x["abundance"]) for x in p]

    # Perfect match, 5x intensity scaling, and far junk + 1% shoulder
    assert iso.similarity(p, perfect, "Q-TOF 30k")["score"] == pytest.approx(1.0)
    assert iso.similarity(p, [(x["mz"] + 0.0001, 5 * x["abundance"]) for x in p], "Q-TOF 30k")["score"] == pytest.approx(1.0)
    junk = iso.similarity(p, perfect + [(300.0, 1e6), (p[0]["mz"] + 0.0004, 1.0)], "Q-TOF 30k")
    assert junk["score"] == pytest.approx(1.0) and junk["extra"] == []

    # Realistic ±15% intensity noise on M+1 / M+2 stays >= 0.90
    noisy_a = [(p[0]["mz"], 100.0), (p[1]["mz"], p[1]["abundance"] * 1.15), (p[2]["mz"], p[2]["abundance"] * 0.85)]
    noisy_b = [(p[0]["mz"], 100.0), (p[1]["mz"], p[1]["abundance"] * 0.85), (p[2]["mz"], p[2]["abundance"] * 1.15)]
    assert iso.similarity(p, noisy_a, "Q-TOF 30k")["score"] >= 0.90
    assert iso.similarity(p, noisy_b, "Q-TOF 30k")["score"] >= 0.90

    # Caffeine vs M-only (< 0.80)
    only_m = iso.similarity(p, perfect[:1], "Q-TOF 30k")
    assert only_m["score"] < 0.80
    assert [r["obs_mz"] is None for r in only_m["rows"]] == [False, True, True]

    # Caffeine vs C35-like pattern (M+1=40%, M+2=8%) < 0.80
    c35_like = [(p[0]["mz"], 100.0), (p[1]["mz"], 40.0), (p[2]["mz"], 8.0)]
    assert iso.similarity(p, c35_like, "Q-TOF 30k")["score"] < 0.80

    # Non-Cl vs Cl (M+2=32%) < 0.80, both at M+2 and at 37Cl mass defect; Cl vs Non-Cl < 0.80
    assert iso.similarity(p, [(p[0]["mz"], 100.0), (p[1]["mz"], p[1]["abundance"]), (p[2]["mz"], 32.0)], "Q-TOF 30k")["score"] < 0.80
    cl_shift = iso.similarity(p, [(p[0]["mz"], 100.0), (p[1]["mz"], p[1]["abundance"]), (p[0]["mz"] + 1.99705, 32.0)], "Q-TOF 30k")
    assert cl_shift["score"] < 0.80 and cl_shift["extra"]
    cl_pat = iso.pattern("C6H5Cl", "[M+H]+", "Q-TOF 30k")["peaks"]
    assert iso.similarity(cl_pat, [(cl_pat[0]["mz"], 100.0), (cl_pat[1]["mz"], cl_pat[1]["abundance"])], "Q-TOF 30k")["score"] < 0.80

    # Non-B vs Boron (M-1=25%) < 0.80 with extra non-empty
    boron = iso.similarity(p, [(p[0]["mz"] - 0.99637, 25.0)] + perfect, "Q-TOF 30k")
    assert boron["score"] < 0.80 and boron["extra"] and boron["extra"][0]["offset"] == -1

    # Non-S vs 34S @ Orbitrap 60k penalized with extra non-empty
    po = iso.pattern("C8H10N4O2", "[M+H]+", "Orbitrap 60k")["peaks"]
    perfect_o = [(x["mz"], x["abundance"]) for x in po]
    s34 = iso.similarity(po, perfect_o + [(po[0]["mz"] + 1.99580, 4.5)], "Orbitrap 60k")
    assert s34["score"] < 0.90 and s34["extra"] and s34["extra"][0]["offset"] == 2

    # Unmatched spectrum -> 0.0; Unit mass (0.5 Da) matches shifted peaks (> 0.90) while Q-TOF 30k gives 0.0
    assert iso.similarity(p, [(500.0, 100.0)], "Q-TOF 30k")["score"] == 0.0
    shifted = [(195.30, 100.0), (196.30, 10.4)]
    assert iso.similarity(p, shifted, "Unit mass")["score"] > 0.90
    assert iso.similarity(p, shifted, "Q-TOF 30k")["score"] == 0.0


# ---------------------------------------------------------------- pages
def _theory(**kw):
    body = {"structure": {"mode": "SMILES / InChI", "value": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"},
            "precursor": {"precursor_mz": "", "ion_mode": "Positive", "adduct": "[M+H]+"}, "resolution": "Q-TOF 30k", **kw}
    return client.post("/api/modules/ms1_theory/run", json=body)


def test_theory_page_outputs():
    r = _theory()
    assert r.status_code == 200, r.text
    body = r.json()
    o = body["outputs"]
    assert o["theory"]["values"]["Precursor m/z"] == {"value": "195.0877", "note": "[M+H]+"}
    assert o["theory"]["values"]["Ion formula"] == "C8H11N4O2+"
    assert o["theory"]["values"]["Most abundant peak"]["value"] == "M"
    assert [r[0] for r in o["pattern"]["rows"]] == ["M", "M+1", "M+2"]
    fig = o["pattern_plot"]
    assert fig["plotly"]["data"] and [c["kind"] for c in fig["peaks"]] == ["M", "M+1", "M+2"]
    assert "adducts" not in o and body["verdict"].startswith("<b>[M+H]+</b> at <b>m/z 195.0877</b> (C8H11N4O2+); 3 isotope peaks")


def test_theory_example_is_crisaborole_and_offline():
    m = next(m for m in MODULES if m["id"] == "ms1_theory")
    assert m["example"]["structure"]["value"] == "crisaborole" and m["example"]["precursor"]["adduct"] == "[M+H]+"
    pf = next(f for f in m["inputs"] if f["type"] == "precursor")
    assert pf["mz"] is False and all("Auto" not in v for v in pf["adducts"].values())
    r = client.post("/api/modules/ms1_theory/run", json=m["example"])
    assert r.status_code == 200, r.text
    o = r.json()["outputs"]
    assert o["theory"]["values"]["Ion formula"] == "C14H11BNO3+" and o["theory"]["values"]["Precursor m/z"]["value"] == "252.0826"
    assert o["pattern"]["rows"][0][0] == "M−1"


def test_theory_accepts_any_element_and_rejects_bad_input():
    r = _theory(structure={"mode": "Name / ID / Formula", "value": "C6H5Cl"}, precursor={"precursor_mz": "", "ion_mode": "Positive", "adduct": "[M+H]+"})
    assert r.status_code == 200 and r.json()["outputs"]["theory"]["values"]["Ion formula"] == "C6H6Cl+"
    assert _theory(resolution="nope").status_code == 400
    assert _theory(precursor={"precursor_mz": "", "ion_mode": "Positive", "adduct": "[M-H]-"}).status_code == 400
    assert _theory(structure={"mode": "Name / ID / Formula", "value": "C2H6Xx"}).status_code in (400, 502)


def test_theory_auto_from_old_inputs_means_the_default_adduct():
    r = _theory(precursor={"precursor_mz": "", "ion_mode": "Negative", "adduct": "Auto"})
    assert r.status_code == 200 and r.json()["outputs"]["theory"]["values"]["Ion formula"] == "C8H9N4O2-"


def test_theory_formula_mode_and_charge_handling():
    # Dedicated "Formula" mode accepts short/ambiguous formulas (CO, HCl) and charged formulas (C5H14NO+, C2H3O2-) locally
    cases = [
        ("CO", "Positive", "[M+H]+", "CHO+", "29.0022"),
        ("HCl", "Positive", "[M+H]+", "H2Cl+", "36.9840"),
        ("C5H14NO+", "Positive", "[M]+", "C5H14NO+", "104.1070"),
        ("C2H3O2-", "Negative", "[M]-", "C2H3O2-", "59.0139"),
    ]
    for formula, mode, adduct, ion_formula, expected_mz in cases:
        r = _theory(structure={"mode": "Formula", "value": formula},
                    precursor={"precursor_mz": "", "ion_mode": mode, "adduct": adduct},
                    resolution="Orbitrap 60k")
        assert r.status_code == 200, (formula, r.text)
        body = r.json()
        vals = body["outputs"]["theory"]["values"]
        assert vals["Ion formula"] == ion_formula
        assert vals["Precursor m/z"] == {"value": expected_mz, "note": adduct}
        assert body["warnings"] == []

    # Anion SMILES with mismatched adduct warns suggesting [M]- (never [M]+)
    anion_r = _theory(structure={"mode": "SMILES / InChI", "value": "CC(=O)[O-]"},
                      precursor={"precursor_mz": "", "ion_mode": "Negative", "adduct": "[M-H]-"},
                      resolution="Orbitrap 60k")
    assert anion_r.status_code == 200, anion_r.text
    anion_warns = anion_r.json()["warnings"]
    assert any("[M]-" in w and "[M]+" not in w for w in anion_warns)

    # Anion SMILES with intact [M]- does not warn
    anion_ok = _theory(structure={"mode": "SMILES / InChI", "value": "CC(=O)[O-]"},
                       precursor={"precursor_mz": "", "ion_mode": "Negative", "adduct": "[M]-"},
                       resolution="Orbitrap 60k")
    assert anion_ok.status_code == 200 and anion_ok.json()["warnings"] == []

    # Doubly charged [M+2H]2+ formats ion formula with space before charge: "C8H12N4O2 2+"
    doubly = _theory(precursor={"precursor_mz": "", "ion_mode": "Positive", "adduct": "[M+2H]2+"})
    assert doubly.status_code == 200, doubly.text
    vals = doubly.json()["outputs"]["theory"]["values"]
    assert vals["Ion formula"] == "C8H12N4O2 2+"
    assert vals["Precursor m/z"] == {"value": "98.0475", "note": "[M+2H]2+"}


def test_isotope_match_page_is_gone_and_formula_moved():
    ids = [m["id"] for m in MODULES]
    assert "ms1_match" not in ids
    assert [m["id"] for m in MODULES if m["subgroup"] == "ms1"] == ["ms1_search", "ms1_theory", "ms1_formula"]
    assert "ms1_formula" not in [m["id"] for m in MODULES if m["subgroup"] == "ms2"]
    assert next(m["title"] for m in MODULES if m["id"] == "ms1_search") == "Mass Search"
    assert next(m["title"] for m in MODULES if m["id"] == "ms1_theory") == "Theoretical"
    assert next(m["title"] for m in MODULES if m["id"] == "ms1_formula") == "Formula Annotation"
    assert all("ms1_match" not in s["modules"] for p in PIPELINES for s in p["stages"])


# ---------------------------------------------------------------- Mass search with isotope MS
def _search(**kw):
    body = {"precursor": {"precursor_mz": "195.0877", "ion_mode": "Positive", "adduct": "Auto"}, "tol_ppm": "5",
            "databases": ["HMDB", "PubChem"], **kw}
    return client.post("/api/modules/ms1_search/run", json=body)


def _groups(body):
    return {g["title"]: g for g in body["outputs"]["hits"]["groups"]}


def test_search_without_isotope_ms_has_no_scores():
    body = _search().json()
    g = _groups(body)["C8H10N4O2 · [M+H]+"]
    assert "isotope" not in g["meta"] and "help" not in g and body["warnings"] == []
    assert "isotope_plot" not in body["outputs"]


def test_search_scores_and_keeps_good_groups():
    r = _search(ms1=CAFFEINE_MS1, resolution="Q-TOF 30k", isotope_min="0.8")
    body = r.json()
    g = _groups(body)["C8H10N4O2 · [M+H]+"]
    assert "isotope 1.00" in g["meta"] and g["help"][0].startswith("Isotope score 1.00")
    assert body["warnings"] == [] and body["outputs"]["summary"]["values"]["Compounds"] == "3"
    assert "isotope_plot" in body["outputs"] and body["outputs"]["isotope_plot"]["plotly"]["data"]


def test_search_ranks_by_isotope_score_and_builds_mirror_plot(monkeypatch):
    # Real isobaric pair within 3 ppm: C15H12N2O ([M+H]+ 237.10224) and C7H16N4O3S ([M+H]+ 237.10159)
    m_cbz = adduct_math.ion_mz_and_formula("C15H12N2O", "[M]+")[0] + adduct_math.ELECTRON
    m_s = adduct_math.ion_mz_and_formula("C7H16N4O3S", "[M]+")[0] + adduct_math.ELECTRON
    fake = fp.FakePubChem([
        fp.compound(2554, "Carbamazepine", "C15H12N2O", m_cbz, [fp.HMDB], 300, inchikey="FFGPTBGBPIWUKO-UHFFFAOYSA-N"),
        fp.compound(990001, "Sulfur isobar", "C7H16N4O3S", m_s, [fp.HMDB], 200, inchikey="SULFURISOBARXX-UHFFFAOYSA-N"),
    ])
    monkeypatch.setattr(em, "_http", fake)
    em._get_json.cache_clear()

    # Observed m/z 237.1018 is closer to C7H16N4O3S (+0.9 ppm) than C15H12N2O (-1.9 ppm)
    mz = 237.1018
    no_ms1 = _search(precursor={"precursor_mz": f"{mz:.4f}", "ion_mode": "Positive", "adduct": "[M+H]+"}).json()
    assert [g["title"] for g in no_ms1["outputs"]["hits"]["groups"]] == ["C7H16N4O3S · [M+H]+", "C15H12N2O · [M+H]+"]
    assert "isotope_plot" not in no_ms1["outputs"]

    # Provide Carbamazepine-like MS1 shifted to mz = 237.1018: both pass 0.80, but higher isotope score (1.00 vs 0.82) ranks 1st
    pat_cbz = iso.pattern("C15H12N2O", "[M+H]+", "Q-TOF 30k")
    shift = mz - pat_cbz["mono_mz"]
    ms1_text = "\n".join(f"{p['mz'] + shift:.4f} {p['abundance']:.2f}" for p in pat_cbz["peaks"])
    with_ms1 = _search(precursor={"precursor_mz": f"{mz:.4f}", "ion_mode": "Positive", "adduct": "[M+H]+"},
                       ms1=ms1_text, resolution="Q-TOF 30k", isotope_min="0.8").json()
    groups = with_ms1["outputs"]["hits"]["groups"]
    assert [g["title"] for g in groups] == ["C15H12N2O · [M+H]+", "C7H16N4O3S · [M+H]+"]
    assert "isotope 1.00" in groups[0]["meta"]
    assert with_ms1["outputs"]["summary"]["values"]["Closest hit"]["value"] == "Carbamazepine"

    # Mirror plot compares observed MS1 (positive y) vs theoretical pattern of top-ranked group (negative y)
    mirror = with_ms1["outputs"]["isotope_plot"]
    assert mirror["plotly"]["data"] and mirror["peaks"]
    ys = [y for tr in mirror["plotly"]["data"] for y in (tr.get("y") or []) if y is not None]
    assert any(y > 0 for y in ys) and any(y < 0 for y in ys)
    ann_texts = [a.get("text", "") for a in mirror["plotly"]["layout"].get("annotations", [])]
    assert any("C15H12N2O [M+H]+" in t and "score 1.00" in t for t in ann_texts)


def test_search_hides_groups_below_the_threshold():
    bad = "195.0877 100\n196.0902 80\n197.0922 60"
    body = _search(ms1=bad, resolution="Q-TOF 30k", isotope_min="0.99").json()
    assert body["outputs"]["hits"] == {"groups": [], "count": 0}
    v = body["outputs"]["summary"]["values"]
    assert v["Compounds"]["value"] == "0" and "3 compounds in 1 formula group hidden: isotope score below 0.99" in v["Compounds"]["note"]
    assert v["Closest hit"] == "—"
    assert body["verdict"] == "All 3 compounds within 5 ppm fail the isotope score (≥ 0.99)."
    shown = _search(ms1=bad, resolution="Q-TOF 30k", isotope_min="0.5").json()
    assert shown["outputs"]["summary"]["values"]["Compounds"] == "3"


def test_search_threshold_note_in_verdict_and_unit_mass_tolerance():
    body = _search(ms1=CAFFEINE_MS1, resolution="Unit mass").json()
    assert "isotope 1.00" in _groups(body)["C8H10N4O2 · [M+H]+"]["meta"]
    far = _search(ms1="195.3 100\n196.3 10", resolution="Unit mass", isotope_min="0.5").json()       # 0.5 Da 内
    assert "isotope" in _groups(far)["C8H10N4O2 · [M+H]+"]["meta"]


def test_search_warns_without_precursor_peak_and_bad_ms1():
    body = _search(ms1="300.1 100\n301.1 10", resolution="Q-TOF 30k", isotope_min="0").json()
    assert any("no peak within 5 ppm of the precursor" in w for w in body["warnings"])
    assert "isotope 0.00" in _groups(body)["C8H10N4O2 · [M+H]+"]["meta"]
    body = _search(ms1="not peaks").json()
    assert any("No valid isotope MS peaks" in w for w in body["warnings"]) and body["outputs"]["summary"]["values"]["Compounds"] == "3"
    assert _search(ms1=CAFFEINE_MS1, resolution="nope").status_code == 400
    assert _search(ms1=CAFFEINE_MS1, isotope_min="2").status_code == 400


def test_search_keeps_unscorable_groups_as_na(monkeypatch):
    from mzdesk.ms1 import isotopes
    real = isotopes.pattern

    def pattern(formula, adduct, resolution="Orbitrap 60k"):
        if formula == "C8H10N4O2":
            raise ValueError("isotope labels are not supported")
        return real(formula, adduct, resolution)
    monkeypatch.setattr(isotopes, "pattern", pattern)
    body = _search(ms1=CAFFEINE_MS1, resolution="Q-TOF 30k", isotope_min="0.99").json()
    g = _groups(body)["C8H10N4O2 · [M+H]+"]
    assert g["meta"].endswith("isotope N/A") and "isotope labels" in g["help"]
    assert any("No isotope score for C8H10N4O2 [M+H]+" in w for w in body["warnings"])


def test_search_permanent_cation_scores():
    body = _search(precursor={"precursor_mz": "104.1070", "ion_mode": "Positive", "adduct": "[M]+"},
                   ms1="104.1070 100\n105.1100 6.0", resolution="Unit mass").json()
    g = _groups(body)["C5H14NO+ · [M]+"]
    assert "isotope 1.00" in g["meta"] or "isotope 0.9" in g["meta"]


def test_example_runs_with_isotopes():
    m = next(m for m in MODULES if m["id"] == "ms1_search")
    assert m["example"]["ms1"] == METFORMIN_MS1
    body = client.post("/api/modules/ms1_search/run", json=m["example"]).json()
    assert "isotope 1.00" in _groups(body)["C4H11N5 · [M+H]+"]["meta"]
