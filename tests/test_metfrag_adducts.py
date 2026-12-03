"""Python dual-pass MetFrag upgrade for [M+NH4]+ and [M+Na]+ (mzdesk/ms2/metfrag_engine.py):
unit tests for merge rules & zero-overhead skipping, plus real MetFrag 2.5.2 integration tests."""
import shutil

import pytest

from mzdesk.api.runners import lipid as lipid_page
from mzdesk.ms2 import fragment_view as fv
from mzdesk.ms2 import metfrag_engine as mf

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
