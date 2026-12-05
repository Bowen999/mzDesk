"""MetFrag adduct support: dual-pass [M+NH4]+/[M+Na]+/[M+K]+/[M+2Na-H]+, native [M+Na-2H]-,
proxy adducts ([M+H-H2O]+, [M+H-2H2O]+, [M+C3H10N]+, [M+2Na-H]+, [M-CH3]-), negative-atom-count
rejection, peak filtering, and native-only gating for fragment_view / adducts.engine_name."""
import shutil

import pytest
from fastapi.testclient import TestClient

from mzdesk import adducts, spec
from mzdesk.api.app import app
from mzdesk.api.runners import lipid as lipid_page
from mzdesk.ms2 import fragment_view as fv
from mzdesk.ms2 import metfrag_engine as mf

client = TestClient(app)
HAS_JAVA = shutil.which("java") is not None
needs_java = pytest.mark.skipif(not HAS_JAVA, reason="MetFrag needs Java")


def _ill_smiles(name: str) -> str:
    lipid = lipid_page.read_name(name)
    ill, *_ = lipid_page.illustrate(lipid, name)
    assert ill is not None
    return ill.smiles


def _by_mz(result: dict) -> dict[str, dict]:
    return {f"{row['mz']:.4f}": row for row in result["annotation"]}


# ---------------------------------------------------------------- unit tests (no Java)
def test_retains_precursor_adduct_checks_outer_adduct_tail():
    assert mf._retains_precursor_adduct("[C2H4O4P+H]+Na+", "[M+Na]+") is True
    assert mf._retains_precursor_adduct("[C39H73O8P]+Na+", "[M+Na]+") is True
    assert mf._retains_precursor_adduct("[C9H13O4-H]+", "[M+Na]+") is False
    assert mf._retains_precursor_adduct("[C5H13NO4P+H]+H+", "[M+Na]+") is False
    assert mf._retains_precursor_adduct("[C37H69O4]+NH4+", "[M+NH4]+") is True
    assert mf._retains_precursor_adduct("[C37H69O4]+", "[M+NH4]+") is False
    assert mf._retains_precursor_adduct("[C37H69O4]+Na+", "[M+NH4]+") is False
    assert mf._retains_precursor_adduct("[C2H4O4P+H]+K+", "[M+K]+") is True
    assert mf._retains_precursor_adduct("[C39H73O8P]+K+", "[M+K]+") is True
    assert mf._retains_precursor_adduct("[C9H13O4-H]+", "[M+K]+") is False
    assert mf._retains_precursor_adduct("[C2H4O4P+H]+Na+", "[M+K]+") is False
    assert mf._retains_precursor_adduct("[C2H4O4P+H]+Na+", "[M+2Na-H]+") is True
    assert mf._retains_precursor_adduct("[C5H13NO4P+H]+H+", "[M+2Na-H]+") is False


def test_adduct_table_shifts_spec_and_native_isolation():
    expected_pos = ["[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+", "[M]+",
                    "[M+H-H2O]+", "[M+H-2H2O]+", "[M+C3H10N]+", "[M+2Na-H]+"]
    expected_neg = ["[M-H]-", "[M+Cl]-", "[M+HCOO]-", "[M+CH3COO]-",
                    "[M-CH3]-", "[M+Na-2H]-"]
    assert spec.METFRAG_ADDUCTS == {"Positive": ["Auto", *expected_pos], "Negative": ["Auto", *expected_neg]}
    assert set(mf.ADDUCTS) == set(expected_pos + expected_neg)

    native = {k for k, v in mf.ADDUCTS.items() if v["native"]}
    proxy = {k for k, v in mf.ADDUCTS.items() if not v["native"]}
    assert native == {
        "[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+", "[M]+",
        "[M-H]-", "[M+Cl]-", "[M+HCOO]-", "[M+CH3COO]-", "[M+Na-2H]-",
    }
    assert proxy == {"[M+H-H2O]+", "[M+H-2H2O]+", "[M+C3H10N]+", "[M+2Na-H]+", "[M-CH3]-"}

    # Exact mass arithmetic for every adduct
    for name, add in mf.ADDUCTS.items():
        calc_shift = sum(mf.ATOMIC[el] * n for el, n in add["delta"].items()) + (-mf.ELECTRON if add["positive"] else mf.ELECTRON)
        assert add["shift"] == pytest.approx(calc_shift, abs=5e-6), name
        if name in {"[M+H-H2O]+", "[M+H-2H2O]+", "[M+C3H10N]+", "[M+2Na-H]+", "[M-CH3]-", "[M+Na-2H]-"}:
            assert add["shift"] == pytest.approx(calc_shift, abs=1e-7), name

    # adducts.engine_name(..., "metfrag") and fragment_view.metfrag_adduct expose ONLY native adducts
    for name in native:
        assert adducts.engine_name(name, "metfrag") == name
        assert fv.metfrag_adduct(name) == name
    assert adducts.engine_name("[M-2H+Na]-", "metfrag") == "[M+Na-2H]-"
    assert fv.metfrag_adduct("[M-2H+Na]-") == "[M+Na-2H]-"
    for name in (*proxy, "[M-H2O+H]+"):
        assert adducts.engine_name(name, "metfrag") is None
        assert fv.metfrag_adduct(name) is None

    # /api/fragments/run rejects proxy adducts with HTTP 400
    for name in proxy:
        r = client.post("/api/fragments/run", json={
            "smiles": "CCO", "adduct": name, "peaks": [[30.0, 100.0]], "precursor_mz": 47.0491,
        })
        assert r.status_code == 400 and "MetFrag cannot use" in r.json()["detail"]


@pytest.mark.parametrize("smiles, adduct", [
    ("CCCCCCCCCC", "[M+H-H2O]+"),        # C10H22: 0 O
    ("CCCCCCCCCC", "[M+H-2H2O]+"),       # C10H22: 0 O
    (spec.CHOLESTEROL, "[M+H-2H2O]+"),   # C27H46O: only 1 O
    ("ClC(Cl)(Cl)Cl", "[M-H]-"),         # CCl4: 0 H
    ("ClC(Cl)(Cl)Cl", "[M+Na-2H]-"),     # CCl4: 0 H
    ("ClC(Cl)(Cl)Cl", "[M+2Na-H]+"),     # CCl4: 0 H
    ("ClC(Cl)(Cl)Cl", "[M-CH3]-"),       # CCl4: 0 H
    ("O", "[M-CH3]-"),                   # H2O: 0 C, 2 H
])
def test_negative_atom_count_adduct_is_rejected(smiles, adduct):
    info = mf.precursor_info(smiles, adduct)
    assert info["error"] and "cannot form" in info["error"] and adduct in info["error"]
    with pytest.raises(ValueError, match="cannot form"):
        mf.run_metfrag(smiles, [(50.0, 100.0)], adduct, None, 2, 0.002, 10.0)


def test_cholesterol_accepts_single_water_loss_and_api_rejects_impossible_adduct():
    info = mf.precursor_info(spec.CHOLESTEROL, "[M+H-H2O]+")
    assert info["error"] is None and info["ion_formula"] == "C27H45"
    assert info["theo_mz"] == pytest.approx(369.3516, abs=1e-4)

    r = client.post("/api/modules/ms2_fragments/run", json={
        "structure": {"mode": "SMILES / InChI", "value": "CCCCCCCCCC"},
        "precursor": {"precursor_mz": "", "ion_mode": "Positive", "adduct": "[M+H-H2O]+"},
        "ms2": {"source": "Paste", "value": "57.0699 100"},
    })
    assert r.status_code == 400 and "cannot form" in r.json()["detail"]


def test_proxy_peak_filtering_and_empty_pass1_skip(monkeypatch):
    calls = []

    def fake_exec(java, tmp, candidate_path, peaks_subset, metfrag_formula, mode, positive,
                  tree_depth, tol_abs, tol_ppm, timeout_s, sample_name="sample"):
        calls.append((mode, positive, sample_name, metfrag_formula, [mz for mz, _ in peaks_subset]))
        return 2, {}, {}

    monkeypatch.setattr(mf, "_exec_metfrag_pass", fake_exec)
    monkeypatch.setattr(mf.paths, "find_java", lambda: "/usr/bin/java")

    # [M+H-H2O]+ on cholesterol (theo 369.3516): peak above 369.35 must NOT be sent to MetFrag
    calls.clear()
    res = mf.run_metfrag(spec.CHOLESTEROL, [(147.1168, 50.0), (369.3516, 100.0), (380.0, 20.0)], "[M+H-H2O]+", None, 2, 0.002, 10.0)
    assert len(calls) == 1 and calls[0][0] == 1 and calls[0][4] == [147.1168]
    assert any("proxy mode" in w for w in res["warnings"])

    # When NO peaks lie below the proxy precursor, MetFrag is skipped cleanly with scored=True
    calls.clear()
    res_prec_only = mf.run_metfrag(spec.CHOLESTEROL, [(369.3516, 100.0), (380.0, 20.0)], "[M+H-H2O]+", None, 2, 0.002, 10.0)
    assert calls == [] and res_prec_only["scored"] is True
    assert res_prec_only["annotation"][0]["kind"] == "precursor" and res_prec_only["annotation"][1]["annotated"] is False

    # [M+C3H10N]+ on caffeine (M=194.0804, [M+H]+=195.0877, [M+C3H10N]+=254.1612):
    # only peaks < [M+H]+ go to MetFrag; intact [M+H]+ is annotated directly; peak between [M+H]+ and [M+C3H10N]+ is excluded
    calls.clear()
    res_c3 = mf.run_metfrag(spec.CAFFEINE, [(138.0662, 80.0), (195.0877, 50.0), (220.0, 15.0), (254.1612, 100.0)],
                            "[M+C3H10N]+", None, 2, 0.002, 10.0)
    assert len(calls) == 1 and calls[0][0] == 1 and calls[0][4] == [138.0662]
    by = _by_mz(res_c3)
    assert by["254.1612"]["kind"] == "precursor" and by["254.1612"]["ion_formula"] == "C11H20N5O2"
    assert by["195.0877"]["annotated"] is True and by["195.0877"]["ion_formula"] == "C8H11N4O2"
    assert by["195.0877"]["nl"] == pytest.approx(59.0735, abs=0.001)
    assert by["220.0000"]["annotated"] is False

    # [M-CH3]- on choline zwitterion PC demethylates candidate formula (M - CH2) and excludes peaks >= theo_mz
    pc_smi = _ill_smiles("PC 16:0/18:1")
    pc_mch3 = mf.precursor_info(pc_smi, "[M-CH3]-")["theo_mz"]
    calls.clear()
    res_dm = mf.run_metfrag(pc_smi, [(255.2330, 80.0), (pc_mch3, 100.0), (pc_mch3 + 10.0, 20.0)],
                            "[M-CH3]-", None, 2, 0.002, 10.0)
    assert len(calls) == 1 and calls[0][0] == -1 and calls[0][1] is False
    assert calls[0][3] == "C41H80NO8P" and calls[0][4] == [255.2330]
    assert res_dm["mol_formula"] == "C42H82NO8P" and res_dm["ion_formula"] == "C41H79NO8P"
    assert any("demethylated in silico" in w for w in res_dm["warnings"])

    # [M-CH3]- on non-choline caffeine keeps original formula and emits non-choline proxy warning
    caff_mch3 = mf.precursor_info(spec.CAFFEINE, "[M-CH3]-")["theo_mz"]
    calls.clear()
    res_nc = mf.run_metfrag(spec.CAFFEINE, [(138.05, 50.0), (caff_mch3, 100.0), (caff_mch3 + 5.0, 10.0)],
                            "[M-CH3]-", None, 2, 0.002, 10.0)
    assert len(calls) == 1 and calls[0][3] == "C8H10N4O2" and calls[0][4] == [138.05]
    assert any("prior methyl loss" in w for w in res_nc["warnings"])


def test_prefer_mh_hit_merge_and_gating_rules():
    # Primary retaining +Na / +NH4 is NEVER overwritten
    p_na = {"metfrag_ion": "[C2H4O4P+H]+Na+", "ion_formula": "C2H5NaO4P", "calc_mz": 146.9818, "ppm": 2.0, "hshift": 1, "smiles": "CC"}
    h_good = {"metfrag_ion": "[C2H4O4P]+H+", "ion_formula": "C2H5O4P", "calc_mz": 146.9818, "ppm": 0.0, "hshift": 0, "smiles": "CC"}
    assert mf._prefer_mh_hit("[M+Na]+", 146.9818, p_na, h_good, 0.002, 10.0) is False

    # [M+Na]+ adduct-free false positive (PC 184.0733 C9H12O4 +1.7 ppm) overridden by exact C5H15NO4P (0.0 ppm)
    p_fp = {"metfrag_ion": "[C9H13O4-H]+", "ion_formula": "C9H12O4", "calc_mz": 184.0730, "ppm": 1.69, "hshift": -1, "smiles": "bad"}
    h_pc = {"metfrag_ion": "[C5H13NO4P+H]+H+", "ion_formula": "C5H15NO4P", "calc_mz": 184.0733, "ppm": -0.12, "hshift": 1, "smiles": "good"}
    assert mf._prefer_mh_hit("[M+Na]+", 184.0733, p_fp, h_pc, 0.002, 10.0) is True

    # [M+NH4]+ cleaner exact protonated match (TG 337.2737: [C21H36O3]+H+ hshift=0 beats [C21H38O3-H]+ hshift=-1)
    p_tg = {"metfrag_ion": "[C21H38O3-H]+", "ion_formula": "C21H37O3", "calc_mz": 337.2737, "ppm": -0.06, "hshift": -1, "smiles": "18:1"}
    h_tg = {"metfrag_ion": "[C21H36O3]+H+", "ion_formula": "C21H37O3", "calc_mz": 337.2737, "ppm": -0.06, "hshift": 0, "smiles": "18:2"}
    assert mf._prefer_mh_hit("[M+NH4]+", 337.2737, p_tg, h_tg, 0.002, 10.0) is True

    # [M+NH4]+ unannotated peak adopted cleanly
    h_dag = {"metfrag_ion": "[C37H69O5+H]+H+", "ion_formula": "C37H71O5", "calc_mz": 595.5296, "ppm": 0.0, "hshift": 1, "smiles": "dag"}
    assert mf._prefer_mh_hit("[M+NH4]+", 595.5296, None, h_dag, 0.002, 10.0) is True

    # [M+Na]+ unannotated peak: tight ppm & <= 5 mDa gating accepts exact hit, rejects loose noise
    assert mf._prefer_mh_hit("[M+Na]+", 184.0733, None, h_pc, 0.002, 10.0) is True
    h_noisy_ppm = {"metfrag_ion": "[C37H69O5+H]+H+", "ion_formula": "C37H71O5", "calc_mz": 595.5296, "ppm": 7.5, "hshift": 1, "smiles": "dag"}
    assert mf._prefer_mh_hit("[M+Na]+", 595.5341, None, h_noisy_ppm, 0.005, 15.0) is False
    h_noisy_da = {"metfrag_ion": "[C60H110O6]+H+", "ion_formula": "C60H111O6", "calc_mz": 1200.8000, "ppm": 4.8, "hshift": 0, "smiles": "big"}
    assert mf._prefer_mh_hit("[M+Na]+", 1200.8058, None, h_noisy_da, 0.01, 10.0) is False

    # [M+K]+ mirrors [M+Na]+: preserves +K, overrides adduct-free false positive, adopts exact protonated hit
    p_k = {"metfrag_ion": "[C2H4O4P+H]+K+", "ion_formula": "C2H5KO4P", "calc_mz": 162.9557, "ppm": 1.5, "hshift": 1, "smiles": "CC"}
    assert mf._prefer_mh_hit("[M+K]+", 162.9557, p_k, h_good, 0.002, 10.0) is False
    assert mf._prefer_mh_hit("[M+K]+", 184.0733, p_fp, h_pc, 0.002, 10.0) is True
    assert mf._prefer_mh_hit("[M+K]+", 184.0733, None, h_pc, 0.002, 10.0) is True
    assert mf._prefer_mh_hit("[M+K]+", 595.5341, None, h_noisy_ppm, 0.005, 15.0) is False

    # Real serum PC 34:2 [M+K]+ regression (m/z 184.07321): C9H12O4 (+1.085 ppm) vs C5H15NO4P (-0.605 ppm)
    p_34_2 = {"metfrag_ion": "[C9H13O4-H]+", "ion_formula": "C9H12O4", "calc_mz": 184.073010, "ppm": 1.085, "hshift": -1, "smiles": "bad"}
    h_34_2 = {"metfrag_ion": "[C5H13NO4P+H]+H+", "ion_formula": "C5H15NO4P", "calc_mz": 184.073321, "ppm": -0.605, "hshift": 1, "smiles": "good"}
    assert mf._prefer_mh_hit("[M+K]+", 184.07321, p_34_2, h_34_2, 0.002, 10.0) is True
    assert mf._prefer_mh_hit("[M+K]+", 184.07321, h_34_2, p_34_2, 0.002, 10.0) is False

    # Low-m/z tol_abs-bleed +Na false positive (+14.6 ppm > tol_ppm) overridden by exact C5H15NO4P (-0.1 ppm)
    p_bleed = {"metfrag_ion": "[C7H12O4+H]+Na+", "ion_formula": "C7H13NaO4", "calc_mz": 184.0706, "ppm": 14.6, "hshift": 1, "smiles": "bad"}
    assert mf._prefer_mh_hit("[M+2Na-H]+", 184.0733, p_bleed, h_pc, 0.002, 10.0) is True
    assert mf._prefer_mh_hit("[M+2Na-H]+", 146.9818, p_na, h_good, 0.002, 10.0) is False


def test_second_pass_skipped_when_no_rescue_peaks_remain(monkeypatch):
    calls = []

    def fake_exec(java, tmp, candidate_path, peaks_subset, metfrag_formula, mode, positive,
                  tree_depth, tol_abs, tol_ppm, timeout_s, sample_name="sample"):
        calls.append((mode, sample_name, list(peaks_subset)))
        return 2, {189.0747: "[C7H10N4O]+Na+", 161.0798: "[C6H10N4]+Na+"}, {189.0747: "Cn1cnc2c1c(=O)n(C)c2", 161.0798: "Cn1cnc2c1ncn2C"}

    monkeypatch.setattr(mf, "_exec_metfrag_pass", fake_exec)
    monkeypatch.setattr(mf.paths, "find_java", lambda: "/usr/bin/java")
    caffeine = "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
    res = mf.run_metfrag(caffeine, [(217.0696, 100.0), (189.0747, 50.0), (161.0798, 40.0)], "[M+Na]+", 217.0696, 2, 0.002, 10.0)
    assert len(calls) == 1 and calls[0][0] == 23
    assert all(r["annotated"] for r in res["annotation"])


# ---------------------------------------------------------------- real MetFrag 2.5.2 dual-pass runs
@needs_java
def test_tg_nh4_dual_pass_intact_mh_and_exact_18_2_rcoo58():
    smi = _ill_smiles("TG 16:0_18:1_18:2")
    prec = mf.precursor_info(smi, "[M+NH4]+")["theo_mz"]
    peaks = [
        (prec, 80.0),
        (857.7593, 30.0),    # [M+NH4 - NH3]+ = [M+H]+ (depth 0)
        (601.5190, 100.0),
        (575.5034, 90.0),
        (577.5190, 85.0),
        (313.2737, 40.0),
        (339.2894, 45.0),
        (337.2737, 42.0),    # 18:2 [RCOO+58]+
        (239.2369, 25.0),
        (265.2526, 28.0),
        (263.2369, 26.0),
    ]
    res = mf.run_metfrag(smi, peaks, "[M+NH4]+", prec, 3, 0.002, 10.0)
    by = _by_mz(res)
    assert all(r["annotated"] for r in res["annotation"])
    assert by[f"{prec:.4f}"]["kind"] == "precursor"
    mh = by["857.7593"]
    assert mh["kind"] == "fragment" and mh["ion_formula"] == "C55H101O6"
    assert abs(mh["ppm"]) < 0.5 and mh["nl"] == pytest.approx(17.0265, abs=0.001)
    assert "<svg" in mh["svg"] and mh["b64"] and mh["smiles"]
    # 337.2737 must adopt clean [C21H36O3]+H+ (18:2 diene chain, not 18:1-H)
    r337 = by["337.2737"]
    assert r337["ion_formula"] == "C21H37O3" and r337["metfrag_ion"] == "[C21H36O3]+H+"
    assert r337["smiles"].count("=") >= 3   # carbonyl C=O + two alkene C=C double bonds of 18:2


@needs_java
def test_pg_and_mgdg_nh4_dual_pass_recover_intact_mh_and_dag_h():
    # PG 16:0_18:1 [M+NH4]+
    pg_smi = _ill_smiles("PG 16:0_18:1")
    pg_prec = mf.precursor_info(pg_smi, "[M+NH4]+")["theo_mz"]
    pg_peaks = [
        (pg_prec, 50.0), (749.5327, 25.0), (595.5296, 40.0), (577.5190, 100.0),
        (313.2737, 35.0), (339.2894, 45.0), (239.2369, 20.0), (265.2526, 22.0),
    ]
    pg_res = mf.run_metfrag(pg_smi, pg_peaks, "[M+NH4]+", pg_prec, 3, 0.002, 10.0)
    pg_by = _by_mz(pg_res)
    assert all(r["annotated"] for r in pg_res["annotation"])
    assert pg_by["749.5327"]["ion_formula"] == "C40H78O10P" and pg_by["749.5327"]["nl"] == pytest.approx(17.0266, abs=0.001)
    assert pg_by["595.5296"]["ion_formula"] == "C37H71O5" and pg_by["595.5296"]["nl"] == pytest.approx(pg_prec - 595.5296, abs=0.001)
    assert "<svg" in pg_by["595.5296"]["svg"]

    # MGDG 16:0_18:1 [M+NH4]+
    mgdg_smi = _ill_smiles("MGDG 16:0_18:1")
    mgdg_prec = mf.precursor_info(mgdg_smi, "[M+NH4]+")["theo_mz"]
    mgdg_peaks = [(mgdg_prec, 60.0), (757.5824, 25.0), (595.5296, 80.0), (577.5190, 100.0), (313.2737, 35.0), (339.2894, 45.0)]
    mgdg_res = mf.run_metfrag(mgdg_smi, mgdg_peaks, "[M+NH4]+", mgdg_prec, 3, 0.002, 10.0)
    mgdg_by = _by_mz(mgdg_res)
    assert all(r["annotated"] for r in mgdg_res["annotation"])
    assert mgdg_by["757.5824"]["ion_formula"] == "C43H81O10" and mgdg_by["757.5824"]["nl"] == pytest.approx(17.0266, abs=0.001)
    assert mgdg_by["595.5296"]["ion_formula"] == "C37H71O5" and mgdg_by["595.5296"]["nl"] == pytest.approx(mgdg_prec - 595.5296, abs=0.001)


@needs_java
def test_pc_and_pe_na_dual_pass_fix_protonated_heads_and_preserve_sodiated_ions():
    # PC 16:0_18:1 [M+Na]+
    pc_smi = _ill_smiles("PC 16:0_18:1")
    pc_prec = mf.precursor_info(pc_smi, "[M+Na]+")["theo_mz"]
    pc_sodiated = [146.9818, pc_prec - 59.0735, pc_prec - 183.0660, pc_prec - 256.2402, pc_prec - 282.2559,
                   pc_prec - 256.2402 - 59.0735, pc_prec - 282.2559 - 59.0735]
    pc_peaks = [(pc_prec, 80.0), (184.0733, 40.0), (pc_prec - 205.0480, 55.0)] + [(m, 50.0) for m in pc_sodiated]
    pc_res = mf.run_metfrag(pc_smi, pc_peaks, "[M+Na]+", pc_prec, 3, 0.002, 10.0)
    pc_by = _by_mz(pc_res)
    assert all(r["annotated"] for r in pc_res["annotation"])
    assert pc_by["184.0733"]["ion_formula"] == "C5H15NO4P" and abs(pc_by["184.0733"]["ppm"]) < 0.5
    assert pc_by["184.0733"]["nl"] == pytest.approx(pc_prec - 184.0733, abs=0.001)
    for m in pc_sodiated:
        row = pc_by[f"{m:.4f}"]
        assert "+Na" in row["metfrag_ion"] and "Na" in row["ion_formula"]

    # PE 16:0_18:1 [M+Na]+
    pe_smi = _ill_smiles("PE 16:0_18:1")
    pe_prec = mf.precursor_info(pe_smi, "[M+Na]+")["theo_mz"]
    pe_sodiated = [164.0083, pe_prec - 43.0422, pe_prec - 141.0191, pe_prec - 256.2402, pe_prec - 43.0422 - 256.2402]
    pe_peaks = [(pe_prec, 80.0), (142.0264, 40.0), (pe_prec - 163.0010, 55.0), (239.2369, 20.0), (265.2526, 22.0)] + [(m, 50.0) for m in pe_sodiated]
    pe_res = mf.run_metfrag(pe_smi, pe_peaks, "[M+Na]+", pe_prec, 3, 0.002, 10.0)
    pe_by = _by_mz(pe_res)
    assert all(r["annotated"] for r in pe_res["annotation"])
    assert pe_by["142.0264"]["ion_formula"] == "C2H9NO4P" and abs(pe_by["142.0264"]["ppm"]) < 0.5
    assert pe_by["142.0264"]["nl"] == pytest.approx(pe_prec - 142.0264, abs=0.001)
    for m in pe_sodiated:
        row = pe_by[f"{m:.4f}"]
        assert "+Na" in row["metfrag_ion"] and "Na" in row["ion_formula"]


@needs_java
def test_sm_na_recovers_unannotated_184_and_rejects_loose_noise():
    sm_smi = _ill_smiles("SM d18:1/16:0")
    sm_prec = mf.precursor_info(sm_smi, "[M+Na]+")["theo_mz"]
    # 184.0733 is exact (0.1 ppm -> rescued); 184.0750 is +9.1 ppm off (rejected even with tol_ppm=15)
    peaks = [(sm_prec, 80.0), (146.9818, 60.0), (184.0733, 50.0), (184.0750, 10.0), (sm_prec - 59.0735, 100.0)]
    res = mf.run_metfrag(sm_smi, peaks, "[M+Na]+", sm_prec, 3, 0.002, 15.0)
    by = _by_mz(res)
    assert by["184.0733"]["annotated"] is True and by["184.0733"]["ion_formula"] == "C5H15NO4P"
    assert by["184.0750"]["annotated"] is False
    assert "+Na" in by["146.9818"]["metfrag_ion"]


@needs_java
def test_fragment_view_compatible_with_dual_pass_nh4_and_na():
    pg_smi = _ill_smiles("PG 16:0_18:1")
    pg_prec = mf.precursor_info(pg_smi, "[M+NH4]+")["theo_mz"]
    ticks = []
    view = fv.build(
        pg_smi, [(749.5327, 40.0), (595.5296, 60.0), (577.5190, 100.0)],
        "[M+NH4]+", pg_prec, tol_da=0.002, tol_ppm=10.0, tree_depth=3,
        progress=lambda f, t: ticks.append((f, t)),
    )
    assert view["explained"] == 3 and all(f["placed"] for f in view["fragments"])
    assert [f for f, _ in ticks] == sorted(f for f, _ in ticks) and ticks[-1] == (1.0, "Done")


# ---------------------------------------------------------------- real MetFrag 2.5.2: [M+K]+, [M+Na-2H]-, and 5 proxy adducts
@needs_java
def test_pc_lpc_and_pe_k_dual_pass_rescue_protonated_and_preserve_potassiated():
    # PC 16:0_18:1 [M+K]+
    pc_smi = _ill_smiles("PC 16:0_18:1")
    pc_prec = mf.precursor_info(pc_smi, "[M+K]+")["theo_mz"]
    pc_potassiated = [162.9557, pc_prec - 59.0735, pc_prec - 183.0660, pc_prec - 256.2402, pc_prec - 282.2559]
    pc_peaks = [(pc_prec, 80.0), (184.0733, 90.0), (104.1070, 50.0), (86.0964, 40.0)] + [(m, 55.0) for m in pc_potassiated]
    pc_res = mf.run_metfrag(pc_smi, pc_peaks, "[M+K]+", pc_prec, 3, 0.002, 10.0)
    pc_by = _by_mz(pc_res)
    assert pc_res["warnings"] == []
    assert all(r["annotated"] for r in pc_res["annotation"])
    assert pc_by["184.0733"]["ion_formula"] == "C5H15NO4P" and abs(pc_by["184.0733"]["ppm"]) < 0.5
    assert pc_by["104.1070"]["ion_formula"] == "C5H14NO" and pc_by["104.1070"]["metfrag_ion"] == "[C5H13NO]+H+"
    assert pc_by["86.0964"]["ion_formula"] == "C5H12N"
    for m in pc_potassiated:
        row = pc_by[f"{m:.4f}"]
        assert "+K" in row["metfrag_ion"] and "K" in row["ion_formula"]

    # LPC 16:0 [M+K]+ (184.0733 was unannotated in pass 1 -> rescued by pass 2)
    lpc_smi = _ill_smiles("LPC 16:0")
    lpc_prec = mf.precursor_info(lpc_smi, "[M+K]+")["theo_mz"]
    lpc_peaks = [(lpc_prec, 80.0), (184.0733, 90.0), (162.9557, 70.0), (104.1070, 60.0), (lpc_prec - 59.0735, 100.0)]
    lpc_res = mf.run_metfrag(lpc_smi, lpc_peaks, "[M+K]+", lpc_prec, 3, 0.002, 10.0)
    lpc_by = _by_mz(lpc_res)
    assert all(r["annotated"] for r in lpc_res["annotation"])
    assert lpc_by["184.0733"]["ion_formula"] == "C5H15NO4P"
    assert "+K" in lpc_by["162.9557"]["metfrag_ion"] and lpc_by["162.9557"]["ion_formula"] == "C2H5KO4P"

    # PE 16:0_18:1 [M+K]+ (142.0264 rescued, potassiated losses preserved)
    pe_smi = _ill_smiles("PE 16:0_18:1")
    pe_prec = mf.precursor_info(pe_smi, "[M+K]+")["theo_mz"]
    pe_peaks = [(pe_prec, 80.0), (142.0264, 60.0), (pe_prec - 43.0422, 100.0), (pe_prec - 141.0191, 80.0)]
    pe_res = mf.run_metfrag(pe_smi, pe_peaks, "[M+K]+", pe_prec, 3, 0.002, 10.0)
    pe_by = _by_mz(pe_res)
    assert all(r["annotated"] for r in pe_res["annotation"])
    assert pe_by["142.0264"]["ion_formula"] == "C2H9NO4P"
    assert "+K" in pe_by[f"{pe_prec - 43.0422:.4f}"]["metfrag_ion"]
    assert "+K" in pe_by[f"{pe_prec - 141.0191:.4f}"]["metfrag_ion"]


@needs_java
def test_pc_34_2_k_184_07321_overrides_adduct_free_c9h12o4():
    # Real serum PC 34:2 [M+K]+ (POS #41896): 184.07321 gives +1.085 ppm C9H12O4 in pass 1 vs -0.605 ppm C5H15NO4P in pass 2
    smi = _ill_smiles("PC 34:2")
    prec = mf.precursor_info(smi, "[M+K]+")["theo_mz"]
    peaks = [(prec, 100.0), (184.07321, 56.5), (162.9557, 40.0), (prec - 59.0735, 80.0)]
    res = mf.run_metfrag(smi, peaks, "[M+K]+", prec, 3, 0.002, 10.0)
    by = _by_mz(res)
    assert by["184.0732"]["annotated"] is True
    assert by["184.0732"]["ion_formula"] == "C5H15NO4P"
    assert abs(by["184.0732"]["ppm"]) < 1.0
    assert "+K" in by["162.9557"]["metfrag_ion"] and by["162.9557"]["ion_formula"] == "C2H5KO4P"


@needs_java
def test_native_m_plus_na_minus_2h_on_fahfa_pg_and_fragment_view():
    # FAHFA 16:0/18:0;O [M+Na-2H]- (native mode=21 explains both deprotonated & sodiated ions cleanly)
    fahfa_smi = _ill_smiles("FAHFA 16:0/18:0;O")
    fahfa_prec = mf.precursor_info(fahfa_smi, "[M+Na-2H]-")["theo_mz"]
    fahfa_peaks = [
        (fahfa_prec, 80.0),
        (321.2411, 35.0),    # [HFA 18:0;O + Na - 2H]-
        (299.2592, 100.0),   # [HFA 18:0;O - H]-
        (281.2486, 60.0),    # [HFA 18:0;O - H2O - H]-
        (277.2149, 25.0),    # [FA 16:0 + Na - 2H]-
        (255.2330, 90.0),    # [FA 16:0 - H]-
    ]
    res = mf.run_metfrag(fahfa_smi, fahfa_peaks, "[M+Na-2H]-", fahfa_prec, 3, 0.002, 10.0)
    by = _by_mz(res)
    assert res["warnings"] == [] and res["positive"] is False
    assert res["ion_formula"] == "C34H64NaO4"
    assert all(r["annotated"] for r in res["annotation"])
    assert by[f"{fahfa_prec:.4f}"]["kind"] == "precursor"
    assert by["299.2592"]["ion_formula"] == "C18H35O3"
    assert by["255.2330"]["ion_formula"] == "C16H31O2"
    assert by["321.2411"]["ion_formula"] == "C18H34NaO3" and "-2H+Na" in by["321.2411"]["metfrag_ion"]
    assert by["277.2149"]["ion_formula"] == "C16H30NaO2" and "-2H+Na" in by["277.2149"]["metfrag_ion"]

    # Native adduct works in fragment_view too
    view = fv.build(fahfa_smi, [(299.2592, 100.0), (255.2330, 90.0), (321.2411, 35.0)],
                    "[M+Na-2H]-", fahfa_prec, tol_da=0.002, tol_ppm=10.0, tree_depth=3)
    assert view["explained"] == 3 and all(f["placed"] for f in view["fragments"])


@needs_java
def test_proxy_dehydrated_adducts_filter_above_precursor_and_explain_fragments():
    # [M+H-H2O]+ on CAR 12:0;O (real serum spectrum pattern)
    car_smi = _ill_smiles("CAR 12:0;O")
    car_prec = mf.precursor_info(car_smi, "[M+H-H2O]+")["theo_mz"]
    car_peaks = [
        (60.0808, 40.0),
        (85.0284, 100.0),
        (144.1019, 30.0),
        (car_prec, 60.0),
        (car_prec + 12.0, 20.0),   # decoy above dehydrated precursor: must stay unannotated
    ]
    res1 = mf.run_metfrag(car_smi, car_peaks, "[M+H-H2O]+", car_prec, 3, 0.002, 10.0)
    by1 = _by_mz(res1)
    assert any("proxy mode" in w and "H2O" in w for w in res1["warnings"])
    assert by1[f"{car_prec:.4f}"]["kind"] == "precursor" and by1[f"{car_prec:.4f}"]["ion_formula"] == res1["ion_formula"]
    assert by1["85.0284"]["ion_formula"] == "C4H5O2"
    assert by1["60.0808"]["ion_formula"] == "C3H10N"
    assert by1["144.1019"]["ion_formula"] == "C7H14NO2"
    assert by1[f"{car_prec + 12.0:.4f}"]["annotated"] is False

    # [M+H-2H2O]+ on Cer 18:1;O2/16:0 (two hydroxyls -> C34H67NO3 -> C34H64NO+)
    cer_smi = _ill_smiles("Cer 18:1;O2/16:0")
    cer_prec = mf.precursor_info(cer_smi, "[M+H-2H2O]+")["theo_mz"]
    cer_peaks = [
        (264.2686, 100.0),
        (252.2686, 40.0),
        (cer_prec, 70.0),
        (cer_prec + 18.0106, 25.0),   # decoy at [M+H-H2O]+ (> [M+H-2H2O]+): must stay unannotated
    ]
    res2 = mf.run_metfrag(cer_smi, cer_peaks, "[M+H-2H2O]+", cer_prec, 3, 0.002, 10.0)
    by2 = _by_mz(res2)
    assert any("proxy mode" in w and "2H2O" in w for w in res2["warnings"])
    assert by2[f"{cer_prec:.4f}"]["kind"] == "precursor" and by2[f"{cer_prec:.4f}"]["ion_formula"] == "C34H64NO"
    assert by2["264.2686"]["annotated"] is True and by2["264.2686"]["ion_formula"] == "C18H34N"
    assert by2[f"{cer_prec + 18.0106:.4f}"]["annotated"] is False


@needs_java
def test_proxy_c3h10n_handles_intact_mh_and_protonated_fragments():
    dg_smi = _ill_smiles("DG 18:1_18:2")
    prec = mf.precursor_info(dg_smi, "[M+C3H10N]+")["theo_mz"]
    mh = mf.precursor_info(dg_smi, "[M+H]+")["theo_mz"]
    peaks = [
        (263.2369, 40.0),
        (265.2526, 45.0),
        (337.2737, 60.0),
        (339.2894, 65.0),
        (mh, 50.0),            # depth-0 [M+C3H10N - C3H9N]+ = [M+H]+
        (mh + 20.0, 15.0),     # between [M+H]+ and [M+C3H10N]+: excluded from mode=1
        (prec, 100.0),
    ]
    res = mf.run_metfrag(dg_smi, peaks, "[M+C3H10N]+", prec, 3, 0.002, 10.0)
    by = _by_mz(res)
    assert any("C3H9N" in w and "proxy mode" in w for w in res["warnings"])
    assert by[f"{prec:.4f}"]["kind"] == "precursor"
    assert by[f"{mh:.4f}"]["kind"] == "fragment" and by[f"{mh:.4f}"]["nl"] == pytest.approx(59.0735, abs=0.001)
    assert by[f"{mh + 20.0:.4f}"]["annotated"] is False
    for m in ("263.2369", "265.2526", "337.2737", "339.2894"):
        assert by[m]["annotated"] is True and abs(by[m]["ppm"]) < 1.0


@needs_java
def test_proxy_2na_minus_h_explains_monosodiated_and_protonated_fragments():
    lpc_smi = _ill_smiles("LPC 16:0")
    prec = mf.precursor_info(lpc_smi, "[M+2Na-H]+")["theo_mz"]
    peaks = [
        (86.0964, 40.0),
        (104.1070, 60.0),
        (146.9818, 55.0),    # monosodiated [C2H5NaO4P]+
        (184.0733, 90.0),    # protonated [C5H15NO4P]+ (must override loose +14.6 ppm C7H13NaO4 bleed)
        (prec, 100.0),
    ]
    res = mf.run_metfrag(lpc_smi, peaks, "[M+2Na-H]+", prec, 3, 0.002, 10.0)
    by = _by_mz(res)
    assert any("disodiated" in w and "proxy mode" in w for w in res["warnings"])
    assert by[f"{prec:.4f}"]["kind"] == "precursor" and by[f"{prec:.4f}"]["ion_formula"] == "C24H49NNa2O7P"
    assert by["146.9818"]["ion_formula"] == "C2H5NaO4P" and "+Na" in by["146.9818"]["metfrag_ion"]
    assert by["184.0733"]["ion_formula"] == "C5H15NO4P" and abs(by["184.0733"]["ppm"]) < 0.5
    assert by["104.1070"]["ion_formula"] == "C5H14NO"
    assert by["86.0964"]["ion_formula"] == "C5H12N"


@needs_java
def test_proxy_m_minus_ch3_demethylates_choline_lipids_and_handles_non_choline():
    # PC 16:0_18:1 [M-CH3]-: in-silico demethylation yields clean N(CH3)2 structures for 168/224/242/462/488
    pc_smi = _ill_smiles("PC 16:0_18:1")
    pc_prec = mf.precursor_info(pc_smi, "[M-CH3]-")["theo_mz"]
    pc_peaks = [
        (78.9591, 40.0), (152.9958, 35.0), (168.0431, 70.0), (224.0693, 60.0), (242.0799, 30.0),
        (255.2330, 95.0), (281.2486, 100.0), (462.2990, 45.0), (480.3096, 55.0), (pc_prec, 80.0),
    ]
    res = mf.run_metfrag(pc_smi, pc_peaks, "[M-CH3]-", pc_prec, 3, 0.002, 10.0)
    by = _by_mz(res)
    assert any("demethylated in silico" in w for w in res["warnings"])
    assert res["ion_formula"] == "C41H79NO8P"
    assert all(r["annotated"] for r in res["annotation"])
    assert by["168.0431"]["ion_formula"] == "C4H11NO4P" and "N(C)C" in by["168.0431"]["smiles"]
    assert by["224.0693"]["ion_formula"] == "C7H15NO5P" and "N(C)C" in by["224.0693"]["smiles"]
    assert by["242.0799"]["ion_formula"] == "C7H17NO6P" and "N(C)C" in by["242.0799"]["smiles"]
    assert by["480.3096"]["ion_formula"] == "C23H47NO7P" and "N(C)C" in by["480.3096"]["smiles"]
    assert by["255.2330"]["ion_formula"] == "C16H31O2" and by["281.2486"]["ion_formula"] == "C18H33O2"

    # Non-choline aromatic methyl ether (anisole, C7H8O -> [M-CH3]- = C6H5O-, m/z 93.0346) runs cleanly
    anisole = "COc1ccccc1"
    an_prec = mf.precursor_info(anisole, "[M-CH3]-")["theo_mz"]
    res_an = mf.run_metfrag(anisole, [(65.0397, 50.0), (an_prec, 100.0), (an_prec + 5.0, 10.0)],
                            "[M-CH3]-", an_prec, 2, 0.002, 10.0)
    by_an = _by_mz(res_an)
    assert any("prior methyl loss" in w for w in res_an["warnings"])
    assert by_an[f"{an_prec:.4f}"]["kind"] == "precursor" and by_an[f"{an_prec:.4f}"]["ion_formula"] == "C6H5O"
    assert by_an[f"{an_prec + 5.0:.4f}"]["annotated"] is False
