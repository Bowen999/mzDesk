"""Exact-mass LipidMatch diagnostic & tail chain rule engine (mzdesk/lipid/fragment_rules.py),
enriched lipid_fragments workflow integration, and enlarged modal SVG plumbing for both
lipid_fragments and standalone ms2_fragments."""
import shutil

import pytest

from mzdesk import spec
from mzdesk.api.runners import lipid as lipid_page
from mzdesk.api.runners import ms2 as ms2_runner
from mzdesk.lipid import fragment_rules as fr
from mzdesk.ms2 import fragment_view as fv
from mzdesk.workflows import lipid_fragments as lf

HAS_JAVA = shutil.which("java") is not None
needs_java = pytest.mark.skipif(not HAS_JAVA, reason="MetFrag needs Java")


def _norm(name: str) -> dict:
    return lipid_page.read_name(name)


def _ann_map(name: str, mzs: list[float], *, positive: bool, adduct: str, precursor_mz: float | None = None,
             tol_abs: float = 0.002, tol_ppm: float = 10.0) -> dict[float, list[dict]]:
    res = fr.annotate_peaks(
        [(m, 100.0) for m in mzs], _norm(name),
        positive=positive, adduct=adduct, precursor_mz=precursor_mz,
        tol_abs=tol_abs, tol_ppm=tol_ppm,
    )
    return dict(zip(mzs, res))


# ---------------------------------------------------------------- chain catalog & exact masses
def test_lib_all_tails_catalog_has_206_chains_c4_to_c36():
    chains = fr.ALL_ACYL_CHAINS
    assert len(chains) == 206
    assert chains[0] == (4, 0) and chains[-1] == (36, 6)
    # Odd and even chains included; DB bounded by min(6, (C-1)//2)
    assert (15, 0) in chains and (17, 1) in chains and (18, 2) in chains and (22, 6) in chains
    assert (4, 2) not in chains and (6, 3) not in chains
    assert all(4 <= c <= 36 and 0 <= db <= min(6, (c - 1) // 2) for c, db in chains)


def test_lipidmatch_csv_bugs_are_fixed_with_exact_monoisotopic_masses():
    # 1. PC_neg_CHO2 1-electron offset fixed (78.95905, 96.96962, 152.99583, 168.04312, 224.06933)
    pc = _ann_map("PC 16:0_12:0", [78.95905, 96.96962, 152.99583, 168.04312, 224.06933], positive=False, adduct="[M+HCOO]-")
    assert pc[78.95905][0]["label"] == "PO3-" and abs(pc[78.95905][0]["err_ppm"]) < 0.2
    assert pc[96.96962][0]["label"] == "H2PO4-" and abs(pc[96.96962][0]["err_ppm"]) < 0.2
    assert pc[152.99583][0]["label"] == "G3P-H2O" and abs(pc[152.99583][0]["err_ppm"]) < 0.2
    assert pc[168.04312][0]["label"] == "PC-CH3" and abs(pc[168.04312][0]["err_ppm"]) < 0.2
    assert pc[224.06933][0]["label"] == "GPC-CH3-H2O" and abs(pc[224.06933][0]["err_ppm"]) < 0.2

    # 2. LPI_neg_minH copy-paste bug fixed: matches InsP 241.01188, NEVER ethanolamine 140.01182
    lpi = _ann_map("LPI 18:0", [140.01182, 241.01188], positive=False, adduct="[M-H]-")
    assert lpi[140.01182] == []
    assert lpi[241.01188][0]["label"] == "InsP" and abs(lpi[241.01188][0]["err_ppm"]) < 0.2

    # 3. PS_neg_minH and PA_neg_minH do NOT match spurious PC 224.06933
    assert _ann_map("PS 16:0_18:1", [224.06933], positive=False, adduct="[M-H]-")[224.06933] == []
    assert _ann_map("PA 16:0_18:1", [224.06933], positive=False, adduct="[M-H]-")[224.06933] == []

    # 4. PG_neg_minH exact GPG-H (245.04318) and PG_H 1H error fixed ([M+H - G3P]+ exact [DAG-H2O+H]+)
    pg_neg = _ann_map("PG 18:1/18:1", [245.04318], positive=False, adduct="[M-H]-")
    assert pg_neg[245.04318][0]["label"] == "GPG-H" and abs(pg_neg[245.04318][0]["err_ppm"]) < 0.2
    prec_pg_h = fr.theoretical_precursor_mz(_norm("PG 18:1/18:1"), "[M+H]+")
    dag_h2o_mz = prec_pg_h - fr.neutral_mass("C3H9O6P")
    pg_pos = _ann_map("PG 18:1/18:1", [dag_h2o_mz], positive=True, adduct="[M+H]+")
    assert pg_pos[dag_h2o_mz][0]["label"] == "-G3P" and abs(pg_pos[dag_h2o_mz][0]["err_ppm"]) < 0.2

    # 5. PS_Na exact phosphoserine+Na headgroup (208.00050?) and neutral losses (-Serine 87.03203, -PS head 185.00892)
    prec_ps_na = fr.theoretical_precursor_mz(_norm("PS 16:0_18:1"), "[M+Na]+")
    ps_na = _ann_map("PS 16:0_18:1", [prec_ps_na - 87.03203, prec_ps_na - 185.00892], positive=True, adduct="[M+Na]+")
    assert ps_na[prec_ps_na - 87.03203][0]["label"] == "-Serine"
    assert ps_na[prec_ps_na - 185.00892][0]["label"] == "-PS head"

    # 6. SM_neg_HCO2 [M-CH3]- exact loss of HCOOCH3 (60.02113 Da)
    prec_sm = fr.theoretical_precursor_mz(_norm("SM d18:1/16:0"), "[M+HCOO]-")
    sm_m_ch3 = prec_sm - 60.021129
    sm_neg = _ann_map("SM d18:1/16:0", [sm_m_ch3], positive=False, adduct="[M+HCOO]-")
    assert sm_neg[sm_m_ch3][0]["label"] == "[M-CH3]-" and abs(sm_neg[sm_m_ch3][0]["err_ppm"]) < 0.2


def test_ceramide_negative_n_acyl_s_v_and_u_ions():
    # Hsu & Turk classic negative Ceramide N-acyl ions on Cer d18:1/16:0 (and non-input 12:0)
    mzs = [
        254.24894,   # [FAA(16:0)-H]- (U ion)
        296.25950,   # [FA(16:0)+C2H2NO-H]- (S ion)
        280.26459,   # [FA(16:0)+C2H2N-H]- (V ion)
        240.19690,   # [FA(12:0)+C2H2NO-H]- (S ion, other class tail)
        224.20199,   # [FA(12:0)+C2H2N-H]- (V ion, other class tail)
    ]
    res = _ann_map("Cer d18:1/16:0", mzs, positive=False, adduct="[M-H]-")
    assert res[254.24894][0]["role"] == "tail_input" and res[254.24894][0]["chain"] == "16:0" and res[254.24894][0]["ion_type"] == "[FAA-H]-"
    assert res[296.25950][0]["role"] == "tail_input" and res[296.25950][0]["chain"] == "16:0" and res[296.25950][0]["ion_type"] == "[FA+C2H2NO-H]-"
    assert res[280.26459][0]["role"] == "tail_input" and res[280.26459][0]["chain"] == "16:0" and res[280.26459][0]["ion_type"] == "[FA+C2H2N-H]-"
    assert res[240.19690][0]["role"] == "tail_other" and res[240.19690][0]["chain"] == "12:0" and res[240.19690][0]["ion_type"] == "[FA+C2H2NO-H]-"
    assert res[224.20199][0]["role"] == "tail_other" and res[224.20199][0]["chain"] == "12:0" and res[224.20199][0]["ion_type"] == "[FA+C2H2N-H]-"
    assert all(abs(res[m][0]["err_ppm"]) < 0.2 for m in mzs)


def test_tail_other_force_label_explicitly_false_beyond_top_10():
    # 12 non-input chemically feasible saturated FA carboxylate ions on PC 16:0_12:0 (28:0) [M+HCOO]- with distinct intensities
    other_chains = [(4, 0), (6, 0), (8, 0), (10, 0), (13, 0), (14, 0), (15, 0), (17, 0), (18, 0), (20, 0), (22, 0), (24, 0)]
    rows = []
    for idx, (c, db) in enumerate(other_chains):
        mz = fr.ion_mz(fr._add(fr._fa_counts(c, db), H=-1), False)
        inten = float(100 - idx * 5)   # strictly decreasing intensities (100, 95, ..., 45)
        rows.append({
            "mz": mz, "intensity": inten, "rel": inten, "annotated": False, "kind": "",
            "ion_formula": "", "metfrag_ion": "", "calc_mz": None, "ppm": None, "nl": None,
            "smiles": "", "b64": "", "svg": "",
        })
    anns = fr.annotate_peaks(rows, _norm("PC 16:0_12:0"), positive=False, adduct="[M+HCOO]-")
    cards, _, _ = lf._enrich_peaks(rows, anns, "[M+HCOO]-", 722.4978)
    assert all(c["role"] == "tail_other" for c in cards)
    assert [c["force_label"] for c in cards[:10]] == [True] * 10
    assert [c["force_label"] for c in cards[10:]] == [False, False]


# ---------------------------------------------------------------- PC 16:0_12:0 positive & negative
def test_pc_16_0_12_0_positive_diagnostic_input_and_other_tails():
    mzs = [
        86.0964,    # Choline-H2O (diagnostic)
        104.1070,   # Choline (diagnostic)
        124.9998,   # C2H6O4P+ (diagnostic)
        184.0733,   # PC head (diagnostic)
        257.2111,   # FA 12:0 [RCOO+58]+ (input tail)
        313.2737,   # FA 16:0 [RCOO+58]+ (input tail)
        341.3050,   # FA 18:0 [RCOO+58]+ (feasible isomer other class tail: PC 18:0_10:0)
        440.2772,   # [LPC(12:0)+H]+ / [M+H - 16:0 ketene]+ (2-chain duality, both input)
        496.3398,   # [LPC(16:0)+H]+ / [M+H - 12:0 ketene]+ (2-chain duality, both input)
        468.3085,   # [LPC(14:0)+H]+ (feasible isomer other class tail: PC 14:0_14:0)
        524.3711,   # [LPC(18:0)+H]+ (feasible isomer other class tail: PC 18:0_10:0)
        339.2894,   # FA 18:1 [RCOO+58]+ (DB=1 > sum_db=0 -> MUST NOT match!)
        568.3398,   # [LPC(22:6)+H]+ (DB=6 > sum_db=0 -> MUST NOT match!)
        678.5068,   # Precursor [M+H]+ (skipped by rule annotator)
    ]
    res = _ann_map("PC 16:0_12:0", mzs, positive=True, adduct="[M+H]+")

    for mz, lbl in ((86.0964, "Choline-H2O"), (104.1070, "Choline"), (124.9998, "C2H6O4P+"), (184.0733, "PC head")):
        assert res[mz][0]["role"] == "diagnostic" and res[mz][0]["label"] == lbl
        assert not res[mz][0].get("generic_backbone")

    assert res[257.2111][0]["role"] == "tail_input" and res[257.2111][0]["chain"] == "12:0"
    assert res[313.2737][0]["role"] == "tail_input" and res[313.2737][0]["chain"] == "16:0"

    # 2-chain duality: chain-intrinsic LPC+H first, complementary ketene loss second
    assert [a["chain"] for a in res[440.2772][:2]] == ["12:0", "16:0"]
    assert all(a["role"] == "tail_input" for a in res[440.2772][:2])
    assert [a["chain"] for a in res[496.3398][:2]] == ["16:0", "12:0"]
    assert all(a["role"] == "tail_input" for a in res[496.3398][:2])

    # Non-input chemically feasible class tails clearly marked as tail_other with "(other)" label
    assert res[341.3050][0]["role"] == "tail_other" and res[341.3050][0]["label"] == "18:0 (other)"
    assert res[468.3085][0]["role"] == "tail_other" and res[468.3085][0]["label"] == "14:0 (other)"
    assert res[524.3711][0]["role"] == "tail_other" and res[524.3711][0]["label"] == "18:0 (other)"
    # Unsaturated chains exceeding sum_db=0 are never emitted
    assert res[339.2894] == []
    assert res[568.3398] == []

    # Precursor peak itself is never annotated as a fragment
    assert res[678.5068] == []


def test_pc_16_0_12_0_negative_headgroup_backbone_and_tails():
    mzs = [
        78.9591,    # PO3- (generic backbone)
        96.9696,    # H2PO4- (generic backbone)
        152.9958,   # G3P-H2O (generic backbone)
        168.0431,   # PC-CH3 (class headgroup)
        224.0693,   # GPC-CH3-H2O (class headgroup)
        662.4766,   # [M-CH3]- (class headgroup NL from [M+HCOO]-)
        199.1704,   # FA 12:0 [RCOO]- (input tail)
        255.2330,   # FA 16:0 [RCOO]- (input tail)
        283.2643,   # FA 18:0 [RCOO]- (feasible isomer other class tail)
        227.2017,   # FA 14:0 [RCOO]- (feasible isomer other class tail)
        281.2486,   # FA 18:1 [RCOO]- (DB=1 > sum_db=0 -> MUST NOT match!)
        424.2470,   # [LPC(12:0)-CH3]- / [M-CH3 - 16:0 ketene]- (input)
        480.3096,   # [LPC(16:0)-CH3]- / [M-CH3 - 12:0 ketene]- (input)
    ]
    res = _ann_map("PC 16:0_12:0", mzs, positive=False, adduct="[M+HCOO]-")

    for mz, lbl in ((78.9591, "PO3-"), (96.9696, "H2PO4-"), (152.9958, "G3P-H2O")):
        assert res[mz][0]["role"] == "diagnostic" and res[mz][0]["label"] == lbl and res[mz][0]["generic_backbone"] is True
    for mz, lbl in ((168.0431, "PC-CH3"), (224.0693, "GPC-CH3-H2O"), (662.4766, "[M-CH3]-")):
        assert res[mz][0]["role"] == "diagnostic" and res[mz][0]["label"] == lbl and not res[mz][0].get("generic_backbone")

    assert res[199.1704][0]["role"] == "tail_input" and res[199.1704][0]["chain"] == "12:0"
    assert res[255.2330][0]["role"] == "tail_input" and res[255.2330][0]["chain"] == "16:0"
    assert res[283.2643][0]["role"] == "tail_other" and res[283.2643][0]["label"] == "18:0 (other)"
    assert res[227.2017][0]["role"] == "tail_other" and res[227.2017][0]["label"] == "14:0 (other)"
    assert res[281.2486] == []
    assert {a["chain"] for a in res[424.2470][:2]} == {"12:0", "16:0"}
    assert {a["chain"] for a in res[480.3096][:2]} == {"16:0", "12:0"}

    # Acetate adduct [M+CH3COO]- also yields [M-CH3]- at 662.4766 (loss of CH3COOCH3)
    res_ac = _ann_map("PC 16:0_12:0", [662.4766], positive=False, adduct="[M+CH3COO]-")
    assert res_ac[662.4766][0]["role"] == "diagnostic" and res_ac[662.4766][0]["label"] == "[M-CH3]-"


# ---------------------------------------------------------------- collision guards & sum-level
def test_ether_oxidized_and_sphingoid_collision_guards():
    # 1. Exact 0.00000 Da isomer collision: [LPC(16:0)+H-H2O]+ == [LPC(P-16:1)+H]+ == 478.32920
    #    On diacyl PC, MUST NOT generate P-16:1 or O-16:2 ether chains!
    diacyl = _ann_map("PC 16:0_12:0", [478.32920], positive=True, adduct="[M+H]+")[478.32920]
    assert diacyl and diacyl[0]["role"] == "tail_input" and diacyl[0]["chain"] == "16:0"
    assert all(not (a.get("chain", "").startswith(("P-", "O-"))) for a in diacyl)

    #    On ether PC (PC P-16:0/18:1), plasmenyl chain P-16:0 IS matched!
    ether_pos = _ann_map("PC P-16:0/18:1", [480.34485], positive=True, adduct="[M+H]+")[480.34485]
    assert any(a["role"] == "tail_input" and a["chain"] == "P-16:0" for a in ether_pos)
    ether_neg = _ann_map("PC P-16:0/18:1", [239.23804, 281.24860], positive=False, adduct="[M+HCOO]-")
    assert any(a["role"] == "tail_input" and a["chain"] == "P-16:0" for a in ether_neg[239.23804])
    assert ether_neg[281.24860][0]["role"] == "tail_input" and ether_neg[281.24860][0]["chain"] == "18:1"

    # 2. Oxidized guard: FA 18:1;O (297.24352) NOT matched on non-oxidized PC 16:0_18:1; IS matched on oxidized PC 16:0_18:1;O
    non_ox = _ann_map("PC 16:0_18:1", [297.24352], positive=False, adduct="[M+HCOO]-")[297.24352]
    assert all(";O" not in (a.get("chain") or "") for a in non_ox)
    ox = _ann_map("PC 16:0_18:1;O", [297.24352], positive=False, adduct="[M+HCOO]-")[297.24352]
    assert ox and ox[0]["role"] == "tail_input" and ox[0]["chain"] == "18:1;O"

    # 3. Sphingoid t/d exact isomer guard: [d18:1 - H2O + H]+ == [t18:0 - 2H2O + H]+ == 282.27914
    cer_d = _ann_map("Cer d18:1/16:0", [264.26858, 282.27914], positive=True, adduct="[M+H]+")
    assert cer_d[264.26858][0]["role"] == "tail_input" and cer_d[264.26858][0]["chain"] == "d18:1"
    assert cer_d[282.27914][0]["role"] == "tail_input" and cer_d[282.27914][0]["chain"] == "d18:1"
    assert all(not a.get("chain", "").startswith("t") for a in cer_d[282.27914])
    cer_t = _ann_map("Cer t18:0/16:0", [282.27914], positive=True, adduct="[M+H]+")[282.27914]
    assert cer_t and cer_t[0]["role"] == "tail_input" and cer_t[0]["chain"] == "t18:0"


def test_sum_level_lipid_omits_other_suffix_while_keeping_tail_other_role():
    res = _ann_map("PC 34:1", [168.04312, 255.23295, 281.24860], positive=False, adduct="[M+HCOO]-")
    assert res[168.04312][0]["role"] == "diagnostic"
    assert res[255.23295][0]["role"] == "tail_other" and res[255.23295][0]["label"] == "16:0" and res[255.23295][0]["is_input_chain"] is False
    assert res[281.24860][0]["role"] == "tail_other" and res[281.24860][0]["label"] == "18:1"


# ---------------------------------------------------------------- broad lipid class smoke coverage
@pytest.mark.parametrize("name, positive, adduct, mz, expect_role, expect_label", [
    ("PE 16:0_18:1", True, "[M+H]+", 577.51904, "diagnostic", "-PE head"),
    ("PE 16:0_18:1", False, "[M-H]-", 196.03803, "diagnostic", "GPE-H2O"),
    ("PE 16:0_18:1", False, "[M-H]-", 255.23295, "tail_input", "16:0"),
    ("MMPE 16:0_18:1", True, "[M+H]+", 156.04202, "diagnostic", "MMPE head"),
    ("DMPE 16:0_18:1", True, "[M+H]+", 170.05767, "diagnostic", "DMPE head"),
    ("PI 18:0_20:4", False, "[M-H]-", 241.01188, "diagnostic", "InsP"),
    ("PI 18:0_20:4", False, "[M-H]-", 303.23295, "tail_input", "20:4"),
    ("PIP 18:0_20:4", False, "[M-H]-", 320.97821, "diagnostic", "InsP2"),
    ("PS 18:0_18:1", False, "[M-H]-", 701.51268, "diagnostic", "-Serine"),
    ("PA 16:0_18:1", False, "[M-H]-", 152.99583, "diagnostic", "G3P-H2O"),
    ("PMeOH 16:0_18:1", False, "[M-H]-", 110.98527, "diagnostic", "MePO4"),
    ("PEtOH 16:0_18:1", False, "[M-H]-", 125.00092, "diagnostic", "EtPO4"),
    ("CL 72:4", False, "[M-H]-", 152.99583, "diagnostic", "G3P-H2O"),
    ("BMP 18:1_18:1", False, "[M-H]-", 281.24860, "tail_input", "18:1"),
    ("TG 16:0_18:1_18:2", True, "[M+NH4]+", 601.51900, "tail_input", "16:0"),
    ("TG 16:0_18:1_18:2", True, "[M+NH4]+", 313.27372, "tail_input", "16:0"),
    ("DG 16:0_18:1", True, "[M+NH4]+", 339.28937, "tail_input", "18:1"),
    ("MGDG 16:0_18:3", False, "[M+HCOO]-", 253.09289, "diagnostic", "Gly-Hex"),
    ("DGDG 16:0_18:3", False, "[M+HCOO]-", 397.13515, "diagnostic", "Gly-Hex2-H2O"),
    ("SQDG 16:0_18:3", False, "[M-H]-", 225.00745, "diagnostic", "SQ head"),
    ("GlcADG 16:0_18:2", False, "[M-H]-", 193.03538, "diagnostic", "GlcA"),
    ("DGTS 16:0_18:1", True, "[M+H]+", 236.14925, "diagnostic", "DGTS+Gly"),
    ("SM d18:1/16:0", True, "[M+H]+", 184.07332, "diagnostic", "PC head"),
    ("SM d18:1/16:0", True, "[M+H]+", 264.26858, "tail_input", "d18:1"),
    ("HexCer d18:1/16:0", True, "[M+H]+", 264.26858, "tail_input", "d18:1"),
    ("SHexCer d18:1/24:1", False, "[M-H]-", 96.96010, "diagnostic", "HSO4-"),
    ("SHexCer d18:1/24:1", False, "[M-H]-", 241.00236, "diagnostic", "Hex-SO4"),
    ("CerP d18:1/16:0", False, "[M-H]-", 78.95905, "diagnostic", "PO3-"),
    ("CE 18:1", True, "[M+NH4]+", 369.35158, "diagnostic", "Cholestadiene"),
    ("CAR 16:0", True, "[M+H]+", 85.02841, "diagnostic", "Carnitine core"),
    ("CAR 16:0", True, "[M+H]+", 239.23694, "tail_input", "16:0"),
    ("FAHFA 18:1/18:0", False, "[M-H]-", 281.24860, "tail_input", "18:1"),
    ("FAHFA 18:1/18:0", False, "[M-H]-", 299.25917, "tail_input", "18:0;O"),
    ("CoQ10", True, "[M+H]+", 197.08084, "diagnostic", "Ubiquinone head"),
])
def test_broad_lipid_class_rule_coverage(name, positive, adduct, mz, expect_role, expect_label):
    res = _ann_map(name, [mz], positive=positive, adduct=adduct)[mz]
    assert res, f"{name} ({adduct}) failed to match {mz}"
    assert res[0]["role"] == expect_role and res[0]["label"] == expect_label
    assert abs(res[0]["err_ppm"]) < 2.0


# ---------------------------------------------------------------- end-to-end integration & modal plumbing
@needs_java
def test_pc_16_0_12_0_end_to_end_merge_and_explained_accounting():
    # Include: headgroup diagnostics, phosphate backbone (96.9696 missed by MetFrag!),
    # input tails 16:0 & 12:0, and a chemically feasible tail_other isomer peak (339.3269 = FA 22:0 from PC 22:0_6:0, unreachable by MetFrag!)
    ms2_text = "\n".join([
        "78.9591 10",     # PO3- (backbone diagnostic + MetFrag)
        "96.9696 15",     # H2PO4- (backbone diagnostic, rule-only -> MUST count in Explained!)
        "168.0431 20",    # PC-CH3 (headgroup diagnostic + MetFrag)
        "199.1704 60",    # FA 12:0 (input tail + MetFrag)
        "224.0693 15",    # GPC-CH3-H2O (headgroup diagnostic + MetFrag)
        "255.2330 100",   # FA 16:0 (input tail + MetFrag)
        "339.3269 25",    # FA 22:0 (feasible isomer tail_other ONLY -> MUST NOT inflate Explained!)
        "424.2470 18",    # [LPC(12:0)-CH3]- / -16:0 ketene (input tail + MetFrag)
        "480.3096 22",    # [LPC(16:0)-CH3]- / -12:0 ketene (input tail + MetFrag)
        "662.4766 45",    # [M-CH3]- (headgroup diagnostic + MetFrag)
        "722.4978 30",    # Precursor [M+HCOO]-
    ])
    q = lf.parse_inputs({
        "lipid": {"mode": "Lipid name", "value": "PC 16:0_12:0"},
        "precursor": {"precursor_mz": "722.4978", "ion_mode": "Negative", "adduct": "Auto"},
        "ms2": {"source": "Paste", "value": ms2_text},
    })
    r = lf.run_query(q)
    assert [s["status"] for s in r["steps"]] == ["done", "done", "done"]

    blocks = {b["id"]: b for b in r["blocks"]}
    vals = blocks["summary"]["data"]["values"]
    # 10 of 11 peaks explained (96.9696 rule-only diagnostic IS counted; 339.3269 tail_other is EXCLUDED!)
    assert vals["Explained peaks"] == "10 / 11"
    expected_pct = (360.0 - 25.0) / 360.0 * 100.0
    assert abs(float(vals["Explained intensity"]) - expected_pct) < 0.2
    # Diagnostic summary lists headgroup ions before generic backbone ions
    assert vals["Diagnostic ions"]["value"] == "5"
    assert vals["Diagnostic ions"]["note"].startswith("PC-CH3")
    assert vals["Input tail fragments"]["value"] == "4"
    assert vals["Other class tails"]["value"] == "1" and "22:0" in vals["Other class tails"]["note"]
    assert "1 additional peak matches other class tail chains (22:0)" in r["answer"]["statement"]

    # Check Peaks table (8 columns unchanged, structured Kind with modal, SVG+modal on structure col)
    assert len(blocks["peaks"]["columns"]) == 8
    rows = {row[0]: row for row in blocks["peaks"]["data"]["rows"]}
    # Rule-only diagnostic (96.9696): no MetFrag structure, Kind cell clickable with modal
    assert rows["96.9696"][7] == ""
    assert rows["96.9696"][2]["kind_tags"][0]["generic_backbone"] is True
    assert rows["96.9696"][2]["modal"]["role"] == "diagnostic" and rows["96.9696"][2]["modal"]["on"] is True
    # MetFrag + rule merged peak (255.2330): keeps crisp SVG & SMILES AND shows input tail tag
    assert "<svg" in rows["255.2330"][7]["svg"] and rows["255.2330"][7]["smiles"]
    assert rows["255.2330"][7]["modal"]["role"] == "tail_input"
    assert any(t["role"] == "tail_input" for t in rows["255.2330"][2]["kind_tags"])
    assert any(t["role"] == "fragment" for t in rows["255.2330"][2]["kind_tags"])
    # tail_other-only peak (339.3269): clickable modal, on=False, no structure
    assert rows["339.3269"][7] == ""
    assert rows["339.3269"][2]["modal"]["role"] == "tail_other" and rows["339.3269"][2]["modal"]["on"] is False

    # Spectrum figure: separate coloured stick traces + legend + enriched PeakCards
    spec_data = blocks["spectrum"]["data"]
    trace_names = {tr["name"] for tr in spec_data["plotly"]["data"]}
    assert {"Diagnostic", "Input tail", "Other class tail"}.issubset(trace_names)
    assert spec_data["plotly"]["layout"]["showlegend"] is True
    cards = {f"{c['mz']:.4f}": c for c in spec_data["peaks"]}
    assert cards["168.0431"]["color"] == "#0F8B6D" and cards["168.0431"]["force_label"] is True and "<svg" in cards["168.0431"]["svg"]
    assert cards["255.2330"]["color"] == "#D97706" and cards["255.2330"]["force_label"] is True
    assert cards["339.3269"]["color"] == "#7C3AED" and cards["339.3269"]["on"] is False and cards["339.3269"]["clickable"] is True


def test_negative_auto_adduct_for_pc_with_blank_precursor():
    # Detects acetate peak when present in spectrum; defaults to formate when absent
    q_ac = lf.parse_inputs({
        "lipid": {"mode": "Lipid name", "value": "PC 16:0_12:0"},
        "precursor": {"precursor_mz": "", "ion_mode": "Negative", "adduct": "Auto"},
        "ms2": {"source": "Paste", "value": "168.0431 20\n255.2330 100\n736.5134 30"},
    })
    ill, *_ = lipid_page.illustrate(q_ac.lipid, "PC 16:0_12:0")
    assert lf._resolve_adduct(q_ac, ill.smiles) == ("[M+CH3COO]-", None)

    q_none = lf.parse_inputs({
        "lipid": {"mode": "Lipid name", "value": "PC 16:0_12:0"},
        "precursor": {"precursor_mz": "", "ion_mode": "Negative", "adduct": "Auto"},
        "ms2": {"source": "Paste", "value": "168.0431 20\n255.2330 100"},
    })
    assert lf._resolve_adduct(q_none, ill.smiles) == ("[M+HCOO]-", None)


@needs_java
def test_standalone_ms2_fragments_modal_svg_and_plain_kind():
    dopg = r"CCCCCCCC/C=C\CCCCCCCC(=O)OC[C@H](COP(=O)(O)OCC(O)CO)OC(=O)CCCCCCC/C=C\CCCCCCCC"
    out = ms2_runner.run_fragments({
        "structure": {"mode": "SMILES / InChI", "value": dopg},
        "precursor": {"precursor_mz": "773.5359", "ion_mode": "Negative", "adduct": "[M-H]-"},
        "ms2": {"source": "Paste", "value": spec.PG_36_2_MS2},
        "tree_depth": 2,
    })["outputs"]
    cards = {f"{c['mz']:.4f}": c for c in out["spectrum"]["peaks"]}
    p281 = cards["281.2471"]
    assert "<svg" in p281["svg"] and p281["img"].startswith("data:image/png;base64,")
    assert p281["smiles"] and p281["role"] == "fragment" and p281["clickable"] is True
    # Standalone ms2_fragments does NOT attach lipid rules or kind_tags
    assert "annotations" not in p281
    rows = {row[0]: row for row in out["peaks"]["rows"]}
    assert all(len(row) == 8 for row in rows.values())
    assert rows["281.2471"][2] == "MetFrag fragment"
    assert isinstance(rows["281.2471"][7], dict)
    assert "<svg" in rows["281.2471"][7]["svg"]
    assert rows["281.2471"][7]["smiles"] == p281["smiles"]
    assert rows["281.2471"][7]["modal"]["mz"] == p281["mz"]
    assert rows["281.2471"][7]["modal"]["svg"] == p281["svg"]


@needs_java
def test_fragment_view_sets_only_colored_labels():
    caffeine = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
    peaks = [(138.0662, 100.0), (110.0713, 35.0), (195.0877, 80.0)]
    res = fv.build(caffeine, peaks, "[M+H]+", 195.0877, name="Caffeine", tree_depth=2)
    assert res["figure"]["only_colored_labels"] is True


# ---------------------------------------------------------------- v1.2.9 [M+NH4]+ & [M+Na]+ rule coverage
@pytest.mark.parametrize("name", [
    "TG 16:0_18:1_18:2", "DG 16:0_18:1", "PG 16:0_18:1", "PI 16:0_18:1",
    "PA 16:0_18:1", "MGDG 16:0_18:1", "DGDG 16:0_18:1", "SQDG 16:0_18:1",
    "GlcADG 16:0_18:1", "BMP 18:1_18:1", "PMeOH 16:0_18:1", "PEtOH 16:0_18:1",
])
def test_nh4_minus_nh3_diagnostic_rule_across_classes(name):
    lipid = _norm(name)
    mh_mz = fr.theoretical_precursor_mz(lipid, "[M+H]+")
    res = _ann_map(name, [mh_mz], positive=True, adduct="[M+NH4]+")[mh_mz]
    assert res, f"{name} [M+NH4]+ missed -NH3 ([M+H]+) at {mh_mz:.4f}"
    assert res[0]["role"] == "diagnostic" and res[0]["label"] == "-NH3"
    assert abs(res[0]["err_ppm"]) < 0.2


def test_pi_nh4_tail_neutral_losses():
    lipid = _norm("PI 16:0_18:1")
    prec = fr.theoretical_precursor_mz(lipid, "[M+NH4]+")
    fa16 = fr.neutral_mass("C16H32O2")
    insp = fr.neutral_mass("C6H13O9P")
    nl_fa = prec - fr._NH3 - fa16
    nl_head_fa = prec - fr._NH3 - insp - fa16
    res = _ann_map("PI 16:0_18:1", [nl_fa, nl_head_fa], positive=True, adduct="[M+NH4]+")
    assert any(a["role"] == "tail_input" and a["chain"] == "16:0" and a["ion_type"] == "NL NH3+RCOOH" for a in res[nl_fa])
    assert any(a["role"] == "tail_input" and a["chain"] == "16:0" and a["ion_type"] == "NL NH3+InsP+RCOOH" for a in res[nl_head_fa])


def test_na_adduct_enables_rco_and_rcoo58_and_class_rules():
    # 1. [RCO]+ and [RCOO+58]+ are active under [M+Na]+ (no longer suppressed)
    pe_tails = _ann_map("PE 16:0_18:1", [239.23694, 265.25259, 313.27372, 339.28937], positive=True, adduct="[M+Na]+")
    assert pe_tails[239.23694][0]["role"] == "tail_input" and pe_tails[239.23694][0]["chain"] == "16:0"
    assert pe_tails[265.25259][0]["role"] == "tail_input" and pe_tails[265.25259][0]["chain"] == "18:1"
    assert pe_tails[313.27372][0]["role"] == "tail_input" and pe_tails[313.27372][0]["ion_type"] == "[RCOO+58]+"
    assert pe_tails[339.28937][0]["role"] == "tail_input" and pe_tails[339.28937][0]["ion_type"] == "[RCOO+58]+"

    # 2. PE [M+Na]+: PE head (142.0264), PE+Na head (164.0083), -NaPE (-163.0010), -RCOOH tail NL
    p_pe = fr.theoretical_precursor_mz(_norm("PE 16:0_18:1"), "[M+Na]+")
    pe_na_pe = p_pe - fr.neutral_mass("C2H7NO4PNa")
    pe_fa16 = p_pe - fr.neutral_mass("C16H32O2")
    pe = _ann_map("PE 16:0_18:1", [142.02637, 164.00832, pe_na_pe, pe_fa16], positive=True, adduct="[M+Na]+")
    assert pe[142.02637][0]["role"] == "diagnostic" and pe[142.02637][0]["label"] == "PE head" and pe[142.02637][0]["formula"] == "C2H9NO4P+"
    assert pe[164.00832][0]["role"] == "diagnostic" and pe[164.00832][0]["label"] == "PE+Na head"
    assert pe[pe_na_pe][0]["role"] == "diagnostic" and pe[pe_na_pe][0]["label"] == "-NaPE"
    assert pe[pe_fa16][0]["role"] == "tail_input" and pe[pe_fa16][0]["chain"] == "16:0" and pe[pe_fa16][0]["ion_type"] == "NL RCOOH"

    # 3. SM [M+Na]+: 146.9818, 184.0733, -TMA, -PC head, -NaPC
    p_sm = fr.theoretical_precursor_mz(_norm("SM d18:1/16:0"), "[M+Na]+")
    sm_tma = p_sm - fr.neutral_mass("C3H9N")
    sm_pc = p_sm - fr.neutral_mass("C5H14NO4P")
    sm_napc = p_sm - fr.neutral_mass("C5H13NO4PNa")
    sm = _ann_map("SM d18:1/16:0", [146.98177, 184.07332, sm_tma, sm_pc, sm_napc], positive=True, adduct="[M+Na]+")
    assert sm[146.98177][0]["label"] == "PC+Na head" and sm[146.98177][0]["formula"] == "C2H5NaO4P+"
    assert sm[184.07332][0]["label"] == "PC head" and sm[184.07332][0]["formula"] == "C5H15NO4P+"
    assert sm[sm_tma][0]["label"] == "-TMA"
    assert sm[sm_pc][0]["label"] == "-PC head"
    assert sm[sm_napc][0]["label"] == "-NaPC"

    # 4. PG [M+Na]+: G3P+Na, G3P-H2O+Na, -Glycerol, -G3P, -NaG3P, -RCOOH
    p_pg = fr.theoretical_precursor_mz(_norm("PG 16:0_18:1"), "[M+Na]+")
    pg_mzs = [195.00290, 176.99233, p_pg - fr.neutral_mass("C3H6O2"), p_pg - fr.neutral_mass("C3H9O6P"),
              p_pg - fr.neutral_mass("C3H8O6PNa"), p_pg - fr.neutral_mass("C16H32O2")]
    pg = _ann_map("PG 16:0_18:1", pg_mzs, positive=True, adduct="[M+Na]+")
    assert [pg[m][0]["label"] for m in pg_mzs[:5]] == ["G3P+Na", "G3P-H2O+Na", "-Glycerol", "-G3P", "-NaG3P"]
    assert pg[pg_mzs[5]][0]["role"] == "tail_input" and pg[pg_mzs[5]][0]["chain"] == "16:0"

    # 5. PI [M+Na]+: InsP+Na, InsP-H2O+Na, Ins+Na, -Inositol, -InsP, -NaInsP, -RCOOH, -Inositol-RCOOH
    p_pi = fr.theoretical_precursor_mz(_norm("PI 16:0_18:1"), "[M+Na]+")
    pi_mzs = [283.01894, 265.00838, 203.05261, p_pi - fr.neutral_mass("C6H10O5"),
              p_pi - fr.neutral_mass("C6H13O9P"), p_pi - fr.neutral_mass("C6H12O9PNa"),
              p_pi - fr.neutral_mass("C16H32O2"), p_pi - fr.neutral_mass("C6H10O5") - fr.neutral_mass("C16H32O2")]
    pi = _ann_map("PI 16:0_18:1", pi_mzs, positive=True, adduct="[M+Na]+")
    assert [pi[m][0]["label"] for m in pi_mzs[:6]] == ["InsP+Na", "InsP-H2O+Na", "Ins+Na", "-Inositol", "-InsP", "-NaInsP"]
    assert pi[pi_mzs[6]][0]["role"] == "tail_input" and pi[pi_mzs[6]][0]["chain"] == "16:0"
    assert pi[pi_mzs[7]][0]["role"] == "tail_input" and pi[pi_mzs[7]][0]["chain"] == "16:0"

    # 6. PA [M+Na]+: H3PO4+Na, G3P-H2O+Na, -H3PO4, -NaH2PO4, -RCOOH
    p_pa = fr.theoretical_precursor_mz(_norm("PA 16:0_18:1"), "[M+Na]+")
    pa_mzs = [120.96612, 176.99233, p_pa - fr.neutral_mass("H3PO4"),
              p_pa - fr.neutral_mass("H2O4PNa"), p_pa - fr.neutral_mass("C16H32O2")]
    pa = _ann_map("PA 16:0_18:1", pa_mzs, positive=True, adduct="[M+Na]+")
    assert [pa[m][0]["label"] for m in pa_mzs[:4]] == ["H3PO4+Na", "G3P-H2O+Na", "-H3PO4", "-NaH2PO4"]
    assert pa[pa_mzs[4]][0]["role"] == "tail_input" and pa[pa_mzs[4]][0]["chain"] == "16:0"

    # 7. DGDG [M+Na]+: Hex2+Na, Hex2-H2O+Na, Gly-Hex2-H2O+Na, Gly-Hex2-2H2O+Na, Hex+Na, -Hex, -Hex2, -Hex2-H2O, -NaHex2, -RCOOH
    p_dgdg = fr.theoretical_precursor_mz(_norm("DGDG 16:0_18:1"), "[M+Na]+")
    dg_mzs = [365.10543, 347.09487, 421.13165, 403.12108, 203.05261,
              p_dgdg - fr.neutral_mass("C6H10O5"), p_dgdg - fr.neutral_mass("C12H20O10"),
              p_dgdg - fr.neutral_mass("C12H22O11"), p_dgdg - fr.neutral_mass("C12H21O11Na"),
              p_dgdg - fr.neutral_mass("C16H32O2")]
    dg = _ann_map("DGDG 16:0_18:1", dg_mzs, positive=True, adduct="[M+Na]+")
    assert [dg[m][0]["label"] for m in dg_mzs[:9]] == [
        "Hex2+Na", "Hex2-H2O+Na", "Gly-Hex2-H2O+Na", "Gly-Hex2-2H2O+Na", "Hex+Na",
        "-Hex", "-Hex2", "-Hex2-H2O", "-NaHex2",
    ]
    assert dg[dg_mzs[9]][0]["role"] == "tail_input" and dg[dg_mzs[9]][0]["chain"] == "16:0"


def test_formula_consistency_guard_strips_contradicting_metfrag_and_keeps_agreeing():
    rows = [
        # 1) Contradiction: MetFrag misassigns 184.0733 to C9H12O4 (+1.7 ppm) vs rule C5H15NO4P+ (-0.1 ppm)
        {"mz": 184.0733, "intensity": 100.0, "rel": 100.0, "annotated": True, "kind": "fragment",
         "ion_formula": "C9H12O4", "metfrag_ion": "[C9H13O4-H]+", "calc_mz": 184.0730, "ppm": 1.69,
         "nl": 598.4938, "smiles": "CC(=O)OC=CC(=O)OC", "b64": "ZmFrZQ==", "svg": "<svg>bad</svg>"},
        # 2) Agreement with different element order & charge sign: C2H5NaO4P vs C2H5O4NaP+
        {"mz": 146.9818, "intensity": 80.0, "rel": 80.0, "annotated": True, "kind": "fragment",
         "ion_formula": "C2H5NaO4P", "metfrag_ion": "[C2H4O4P+H]+Na+", "calc_mz": 146.9818, "ppm": 0.2,
         "nl": 635.5853, "smiles": "CCOP(=O)([O-])O", "b64": "Z29vZA==", "svg": "<svg>ok</svg>"},
        # 3) Rule without formula (NL rule): must keep MetFrag structure
        {"mz": 577.5190, "intensity": 60.0, "rel": 60.0, "annotated": True, "kind": "fragment",
         "ion_formula": "C37H69O4", "metfrag_ion": "[C37H69O4]+", "calc_mz": 577.5190, "ppm": 0.0,
         "nl": 205.0480, "smiles": "CCCC(=O)OCC", "b64": "Z29vZDI=", "svg": "<svg>nl-ok</svg>"},
    ]
    rule_anns = [
        [{"role": "diagnostic", "label": "PC head", "name": "Phosphocholine headgroup",
          "ion_type": "Headgroup ion", "formula": "C5H15NO4P+", "theo_mz": 184.07332, "err_ppm": -0.11}],
        [{"role": "diagnostic", "label": "PC+Na head", "name": "Cyclo-1,2-ethanediol phosphate + Na",
          "ion_type": "Headgroup ion", "formula": "C2H5O4NaP+", "theo_mz": 146.98177, "err_ppm": 0.20}],
        [{"role": "diagnostic", "label": "-NaPC", "name": "[M+Na - Na-Phosphocholine]+",
          "ion_type": "Headgroup NL", "theo_mz": 577.51904, "err_ppm": -0.07}],
    ]
    cards, table_rows, stats = lf._enrich_peaks(rows, rule_anns, "[M+Na]+", 782.5671)
    assert stats["n_explained"] == 3

    # Peak 0 (contradicting): false MetFrag structure/SMILES/badge stripped, exact rule formula/mass used
    c0, r0 = cards[0], table_rows[0]
    assert c0["on"] is True and c0["role"] == "diagnostic"
    assert c0["img"] == "" and "svg" not in c0 and "smiles" not in c0
    assert "MetFrag" not in c0["kind"]
    assert not any(t["role"] == "fragment" for t in r0[2]["kind_tags"])
    assert r0[3] == "C5H15NO4P+" and r0[4] == "184.0733" and r0[7] == ""
    assert ["Ion formula", "C5H15NO4P+"] in c0["rows"]

    # Peak 1 (agreeing): keeps MetFrag structure, SMILES, and MetFrag pill
    c1, r1 = cards[1], table_rows[1]
    assert c1["svg"] == "<svg>ok</svg>" and c1["smiles"] == "CCOP(=O)([O-])O"
    assert "MetFrag" in c1["kind"] and any(t["role"] == "fragment" for t in r1[2]["kind_tags"])
    assert r1[7]["svg"] == "<svg>ok</svg>"

    # Peak 2 (rule has no formula): keeps MetFrag structure & formula
    c2, r2 = cards[2], table_rows[2]
    assert c2["svg"] == "<svg>nl-ok</svg>" and r2[3] == "C37H69O4" and r2[7]["svg"] == "<svg>nl-ok</svg>"


def test_formula_consistency_guard_ignores_tail_other_collisions():
    # (a) Real [M+Na]+ fragment 335.2557 (C19H36NaO3, +0.1 ppm) within 7 ppm of hypothetical tail_other 18:3 (C21H35O3+, -7.1 ppm)
    # (b) Primary no-formula diagnostic NL rule + secondary tail_other rule with different formula
    rows = [
        {"mz": 335.2557, "intensity": 100.0, "rel": 100.0, "annotated": True, "kind": "fragment",
         "ion_formula": "C19H36NaO3", "metfrag_ion": "[C19H36O3]+Na+", "calc_mz": 335.25567, "ppm": 0.10,
         "nl": 405.2644, "smiles": "CCCCCCCCCCCCCCCC(=O)OCC(O)C", "b64": "c29kaXVt", "svg": "<svg>na-frag</svg>"},
        {"mz": 577.5190, "intensity": 80.0, "rel": 80.0, "annotated": True, "kind": "fragment",
         "ion_formula": "C37H69O4", "metfrag_ion": "[C37H69O4]+", "calc_mz": 577.51904, "ppm": -0.07,
         "nl": 163.0010, "smiles": "CCCCCCCC=CCCCCCCC(=O)OCC", "b64": "ZGFn", "svg": "<svg>dag-nl</svg>"},
    ]
    rule_anns = [
        [{"role": "tail_other", "label": "18:3 (other)", "name": "FA 18:3 [RCOO+58]+", "chain": "18:3",
          "is_input_chain": False, "ion_type": "[RCOO+58]+", "formula": "C21H35O3+", "theo_mz": 335.25807, "err_ppm": -7.07}],
        [{"role": "diagnostic", "label": "-NaPE", "name": "[M+Na - Na-Phosphoethanolamine]+",
          "ion_type": "Headgroup NL", "theo_mz": 577.51904, "err_ppm": -0.07},
         {"role": "tail_other", "label": "22:6 (other)", "name": "Hypothetical other tail", "chain": "22:6",
          "is_input_chain": False, "ion_type": "Other", "formula": "C35H65O6+", "theo_mz": 577.5200, "err_ppm": -1.7}],
    ]
    cards, table_rows, stats = lf._enrich_peaks(rows, rule_anns, "[M+Na]+", 740.5201)
    assert stats["n_explained"] == 2
    assert stats["other_tail_only_count"] == 0

    # Peak 0: MetFrag C19H36NaO3 structure, formula, and explained status preserved despite tail_other 18:3 collision
    c0, r0 = cards[0], table_rows[0]
    assert c0["on"] is True and c0["svg"] == "<svg>na-frag</svg>" and c0["smiles"] == "CCCCCCCCCCCCCCCC(=O)OCC(O)C"
    assert "MetFrag" in c0["kind"] and any(t["role"] == "fragment" for t in r0[2]["kind_tags"])
    assert r0[3] == "C19H36NaO3" and r0[4] == "335.2557" and r0[7]["svg"] == "<svg>na-frag</svg>"

    # Peak 1: Primary no-formula diagnostic NL + secondary tail_other keeps MetFrag structure & C37H69O4 formula
    c1, r1 = cards[1], table_rows[1]
    assert c1["on"] is True and c1["svg"] == "<svg>dag-nl</svg>" and r1[3] == "C37H69O4" and r1[7]["svg"] == "<svg>dag-nl</svg>"


@needs_java
def test_pe_na_real_sodiated_fragments_survive_tail_other_isobar_collision():
    # End-to-end repro on PE 16:0_18:1 [M+Na]+: real sodiated fragments 335.2557 (C19H36NaO3) and 361.2713 (C21H38NaO3)
    # sit ~7 ppm from tail_other 18:3 / 20:4 [RCOO+58]+ due to C2 - HNa = 2.406 mDa; all 4/4 peaks must stay explained with SVGs!
    pe_ms2 = "142.0264 40\n335.2557 50\n361.2713 55\n740.5201 80"
    q = lf.parse_inputs({
        "lipid": {"mode": "Lipid name", "value": "PE 16:0_18:1"},
        "precursor": {"precursor_mz": "740.5201", "ion_mode": "Positive", "adduct": "Auto"},
        "ms2": {"source": "Paste", "value": pe_ms2},
    })
    r = lf.run_query(q)
    blocks = {b["id"]: b for b in r["blocks"]}
    assert blocks["summary"]["data"]["values"]["Explained peaks"] == "4 / 4"
    rows = {row[0]: row for row in blocks["peaks"]["data"]["rows"]}
    assert rows["335.2557"][3] == "C19H36NaO3" and "<svg" in rows["335.2557"][7]["svg"]
    assert rows["361.2713"][3] == "C21H38NaO3" and "<svg" in rows["361.2713"][7]["svg"]
    assert rows["142.0264"][3] == "C2H9NO4P" and "<svg" in rows["142.0264"][7]["svg"]


def test_positive_auto_adduct_spectrum_scan_for_neutral_and_ammonium_classes():
    for name in (
        "TG 16:0_18:1_18:2", "DG 16:0_18:1", "MG 16:0", "CE 18:1",
        "MGDG 16:0_18:1", "DGDG 16:0_18:1", "SQDG 16:0_18:1",
        "GlcADG 16:0_18:1", "AcylGlcADG 16:0_18:1_18:2",
        "PMeOH 16:0_18:1", "PEtOH 16:0_18:1", "BMP 18:1_18:1", "HBMP 16:0_18:1_18:1",
    ):
        lipid = _norm(name)
        ill, *_ = lipid_page.illustrate(lipid, name)
        smi = ill.smiles if ill else None
        p_nh4 = fr.theoretical_precursor_mz(lipid, "[M+NH4]+")
        p_na = fr.theoretical_precursor_mz(lipid, "[M+Na]+")
        p_h = fr.theoretical_precursor_mz(lipid, "[M+H]+")

        # When both [M+NH4]+ and [M+H]+ (-NH3 fragment) are present, [M+NH4]+ wins
        q_nh4 = lf.parse_inputs({
            "lipid": {"mode": "Lipid name", "value": name},
            "precursor": {"precursor_mz": "", "ion_mode": "Positive", "adduct": "Auto"},
            "ms2": {"source": "Paste", "value": f"239.2369 20\n{p_h:.5f} 30\n{p_nh4:.5f} 80"},
        })
        assert lf._resolve_adduct(q_nh4, smi) == ("[M+NH4]+", None), name

        # When [M+Na]+ is present (and no [M+NH4]+), [M+Na]+ wins
        q_na = lf.parse_inputs({
            "lipid": {"mode": "Lipid name", "value": name},
            "precursor": {"precursor_mz": "", "ion_mode": "Positive", "adduct": "Auto"},
            "ms2": {"source": "Paste", "value": f"239.2369 20\n{p_na:.5f} 80"},
        })
        assert lf._resolve_adduct(q_na, smi) == ("[M+Na]+", None), name

        # When no precursor peak is present in the spectrum, falls back to [M+H]+
        q_none = lf.parse_inputs({
            "lipid": {"mode": "Lipid name", "value": name},
            "precursor": {"precursor_mz": "", "ion_mode": "Positive", "adduct": "Auto"},
            "ms2": {"source": "Paste", "value": "239.2369 20\n313.2737 40"},
        })
        assert lf._resolve_adduct(q_none, smi) == ("[M+H]+", None), name


# ---------------------------------------------------------------- [M+K]+ completion & 6 new adducts
@pytest.mark.parametrize("name, adduct, expected_mz", [
    ("PC 32:2", "[M+K]+", 768.49401),
    ("PI 36:2", "[M+K]+", 901.52028),
    ("ST 27:1;O", "[M+H-H2O]+", 369.35158),
    ("Cer 17:1;O2/16:0", "[M+H-H2O]+", 506.49316),
    ("HexCer 18:1;O2/16:0", "[M+H-H2O]+", 682.56163),
    ("Cer 18:1;O2/22:0", "[M+H-2H2O]+", 586.59214),
    ("TG 50:4", "[M+C3H10N]+", 886.78582),
    ("LPC 16:0", "[M+2Na-H]+", 540.30365),
    ("LPE 16:0", "[M+2Na-H]+", 498.25670),
    ("SM 32:1;O2", "[M+2Na-H]+", 719.50744),
    ("PC 14:0_16:0", "[M-CH3]-", 690.50793),
    ("SM 34:1;O2", "[M-CH3]-", 687.54465),
    ("FAHFA 36:4;O", "[M+Na-2H]-", 579.43948),
    ("FAHFA 28:4;O", "[M+Na-2H]-", 467.31428),
])
def test_new_adducts_exact_theoretical_precursor_mz(name, adduct, expected_mz):
    theo = fr.theoretical_precursor_mz(_norm(name), adduct)
    assert theo is not None
    assert abs(theo - expected_mz) < 2e-4


def test_potassium_adduct_complete_diagnostics_and_tail_nls():
    fa16 = fr.neutral_mass("C16H32O2")
    fa16_k = fa16 - fr.ATOMIC["H"] + fr.ATOMIC["K"]
    tma = fr.neutral_mass("C3H9N")

    # 1. PC [M+K]+: PC+K head (162.95570), PC head, Choline, Choline-H2O, -TMA, -PC head, -KPC, -RCOOH, -RCOOH+TMA, -RCOOK
    p_pc = fr.theoretical_precursor_mz(_norm("PC 16:0_18:1"), "[M+K]+")
    pc_mzs = [
        162.95570, 184.07332, 104.10699, 86.09643,
        p_pc - tma, p_pc - fr.neutral_mass("C5H14NO4P"), p_pc - fr.neutral_mass("C5H13NO4PK"),
        p_pc - fa16, p_pc - fa16 - tma, p_pc - fa16_k,
    ]
    pc = _ann_map("PC 16:0_18:1", pc_mzs, positive=True, adduct="[M+K]+")
    assert [pc[m][0]["label"] for m in pc_mzs[:7]] == [
        "PC+K head", "PC head", "Choline", "Choline-H2O", "-TMA", "-PC head", "-KPC",
    ]
    assert pc[162.95570][0]["formula"] == "C2H5KO4P+"
    assert pc[pc_mzs[7]][0]["role"] == "tail_input" and pc[pc_mzs[7]][0]["ion_type"] == "NL RCOOH"
    assert pc[pc_mzs[8]][0]["role"] == "tail_input" and pc[pc_mzs[8]][0]["ion_type"] == "NL RCOOH+TMA"
    assert pc[pc_mzs[9]][0]["role"] == "tail_input" and pc[pc_mzs[9]][0]["ion_type"] == "NL RCOOK"
    # Real human serum PC 32:2 [M+K]+ spectrum (review_table ID 38589)
    pc_real = _ann_map("PC 32:2", [184.0731, 162.9555, 86.0963, 709.4209, 547.4720],
                       positive=True, adduct="[M+K]+", precursor_mz=768.4943, tol_abs=0.005)
    assert [pc_real[m][0]["label"] for m in (184.0731, 162.9555, 86.0963, 709.4209, 547.4720)] == [
        "PC head", "PC+K head", "Choline-H2O", "-TMA", "-KPC",
    ]

    # 2. SM [M+K]+: headgroup diagnostics + ketene tail NL
    p_sm = fr.theoretical_precursor_mz(_norm("SM d18:1/16:0"), "[M+K]+")
    sm_mzs = [162.95570, 184.07332, 104.10699, 86.09643, p_sm - tma, p_sm - fr.neutral_mass("C5H13NO4PK"), p_sm - fr._ketene_mass(16, 0)]
    sm = _ann_map("SM d18:1/16:0", sm_mzs, positive=True, adduct="[M+K]+")
    assert [sm[m][0]["label"] for m in sm_mzs[:6]] == ["PC+K head", "PC head", "Choline", "Choline-H2O", "-TMA", "-KPC"]
    assert sm[sm_mzs[6]][0]["role"] == "tail_input" and sm[sm_mzs[6]][0]["chain"] == "16:0"

    # 3. PE & LPE [M+K]+: PE+K head, PE head, -C2H5N, -Ethanolamine, -PE head, -KPE, -RCOOH, -43+RCOOH, -RCOOK
    p_pe = fr.theoretical_precursor_mz(_norm("PE 16:0_18:1"), "[M+K]+")
    pe_mzs = [
        179.98225, 142.02637, p_pe - fr.neutral_mass("C2H5N"), p_pe - fr.neutral_mass("C2H7NO"),
        p_pe - fr.neutral_mass("C2H8NO4P"), p_pe - fr.neutral_mass("C2H7NO4PK"),
        p_pe - fa16, p_pe - fr.neutral_mass("C2H5N") - fa16, p_pe - fa16_k,
    ]
    pe = _ann_map("PE 16:0_18:1", pe_mzs, positive=True, adduct="[M+K]+")
    assert [pe[m][0]["label"] for m in pe_mzs[:6]] == ["PE+K head", "PE head", "-C2H5N", "-Ethanolamine", "-PE head", "-KPE"]
    assert [pe[m][0]["ion_type"] for m in pe_mzs[6:]] == ["NL RCOOH", "NL 43+RCOOH", "NL RCOOK"]
    # Real serum LPE 20:3 [M+K]+ (ID 16046) loses ethanolamine (61.0529 Da -> 481.2093)
    lpe_real = _ann_map("LPE 20:3", [481.2093], positive=True, adduct="[M+K]+", precursor_mz=542.2623, tol_abs=0.005)
    assert lpe_real[481.2093][0]["label"] == "-Ethanolamine"

    # 4. PG [M+K]+
    p_pg = fr.theoretical_precursor_mz(_norm("PG 16:0_18:1"), "[M+K]+")
    pg_mzs = [210.97683, 192.96627, p_pg - fr.neutral_mass("C3H6O2"), p_pg - fr.neutral_mass("C3H9O6P"),
              p_pg - fr.neutral_mass("C3H8O6PK"), p_pg - fa16, p_pg - fa16_k]
    pg = _ann_map("PG 16:0_18:1", pg_mzs, positive=True, adduct="[M+K]+")
    assert [pg[m][0]["label"] for m in pg_mzs[:5]] == ["G3P+K", "G3P-H2O+K", "-Glycerol", "-G3P", "-KG3P"]
    assert [pg[m][0]["ion_type"] for m in pg_mzs[5:]] == ["NL RCOOH", "NL RCOOK"]

    # 5. PI [M+K]+ (including real serum PI 36:2 [M+K]+ InsP+K 298.9932, ID 54317)
    p_pi = fr.theoretical_precursor_mz(_norm("PI 16:0_18:1"), "[M+K]+")
    pi_mzs = [298.99288, 280.98231, 219.02655, p_pi - fr.neutral_mass("C6H10O5"),
              p_pi - fr.neutral_mass("C6H13O9P"), p_pi - fr.neutral_mass("C6H12O9PK"),
              p_pi - fa16, p_pi - fr.neutral_mass("C6H10O5") - fa16]
    pi = _ann_map("PI 16:0_18:1", pi_mzs, positive=True, adduct="[M+K]+")
    assert [pi[m][0]["label"] for m in pi_mzs[:6]] == ["InsP+K", "InsP-H2O+K", "Ins+K", "-Inositol", "-InsP", "-KInsP"]
    assert [pi[m][0]["ion_type"] for m in pi_mzs[6:]] == ["NL RCOOH", "NL Ins+RCOOH"]
    pi_real = _ann_map("PI 36:2", [298.9932], positive=True, adduct="[M+K]+", precursor_mz=901.5223, tol_abs=0.005)
    assert pi_real[298.9932][0]["label"] == "InsP+K"

    # 6. PS [M+K]+
    p_ps = fr.theoretical_precursor_mz(_norm("PS 16:0_18:1"), "[M+K]+")
    ps_mzs = [223.97208, p_ps - fr.neutral_mass("C3H5NO2"), p_ps - fr.neutral_mass("C3H8NO6P"),
              p_ps - fr.neutral_mass("C3H7NO6PK"), p_ps - fr.neutral_mass("C3H5NO2") - fa16]
    ps = _ann_map("PS 16:0_18:1", ps_mzs, positive=True, adduct="[M+K]+")
    assert [ps[m][0]["label"] for m in ps_mzs[:4]] == ["PS+K head", "-Serine", "-PS head", "-KPS"]
    assert ps[ps_mzs[4]][0]["role"] == "tail_input" and ps[ps_mzs[4]][0]["ion_type"] == "NL Ser+RCOOH"

    # 7. PA / PMeOH / PEtOH [M+K]+
    p_pa = fr.theoretical_precursor_mz(_norm("PA 16:0_18:1"), "[M+K]+")
    pa_mzs = [136.94006, 192.96627, p_pa - fr.neutral_mass("H3PO4"), p_pa - fr.neutral_mass("H2O4PK")]
    pa = _ann_map("PA 16:0_18:1", pa_mzs, positive=True, adduct="[M+K]+")
    assert [pa[m][0]["label"] for m in pa_mzs] == ["H3PO4+K", "G3P-H2O+K", "-H3PO4", "-KH2PO4"]
    p_pme = fr.theoretical_precursor_mz(_norm("PMeOH 16:0_18:1"), "[M+K]+")
    pme = _ann_map("PMeOH 16:0_18:1", [p_pme - fr.neutral_mass("CH5O4P"), p_pme - fr.neutral_mass("CH4O4PK")], positive=True, adduct="[M+K]+")
    assert pme[p_pme - fr.neutral_mass("CH5O4P")][0]["label"] == "-PMeOH"
    assert pme[p_pme - fr.neutral_mass("CH4O4PK")][0]["label"] == "-KPMeOH"
    p_pet = fr.theoretical_precursor_mz(_norm("PEtOH 16:0_18:1"), "[M+K]+")
    pet = _ann_map("PEtOH 16:0_18:1", [p_pet - fr.neutral_mass("C2H7O4P"), p_pet - fr.neutral_mass("C2H6O4PK")], positive=True, adduct="[M+K]+")
    assert pet[p_pet - fr.neutral_mass("C2H7O4P")][0]["label"] == "-PEtOH"
    assert pet[p_pet - fr.neutral_mass("C2H6O4PK")][0]["label"] == "-KPEtOH"

    # 8. MGDG / DGDG [M+K]+
    p_mgdg = fr.theoretical_precursor_mz(_norm("MGDG 16:0_18:1"), "[M+K]+")
    mg = _ann_map("MGDG 16:0_18:1", [259.05785, 219.02655, p_mgdg - fr.neutral_mass("C6H11O6K")], positive=True, adduct="[M+K]+")
    assert [mg[m][0]["label"] for m in (259.05785, 219.02655, p_mgdg - fr.neutral_mass("C6H11O6K"))] == ["Gly-Hex+K", "Hex+K", "-KHex"]
    p_dgdg = fr.theoretical_precursor_mz(_norm("DGDG 16:0_18:1"), "[M+K]+")
    dg_mzs = [381.07937, 363.06881, 437.10558, 419.09502, 219.02655,
              p_dgdg - fr.neutral_mass("C6H10O5"), p_dgdg - fr.neutral_mass("C12H20O10"),
              p_dgdg - fr.neutral_mass("C12H22O11"), p_dgdg - fr.neutral_mass("C12H21O11K"), p_dgdg - fa16_k]
    dg = _ann_map("DGDG 16:0_18:1", dg_mzs, positive=True, adduct="[M+K]+")
    assert [dg[m][0]["label"] for m in dg_mzs[:9]] == [
        "Hex2+K", "Hex2-H2O+K", "Gly-Hex2-H2O+K", "Gly-Hex2-2H2O+K", "Hex+K",
        "-Hex", "-Hex2", "-Hex2-H2O", "-KHex2",
    ]
    assert dg[dg_mzs[9]][0]["role"] == "tail_input" and dg[dg_mzs[9]][0]["ion_type"] == "NL RCOOK"

    # 9. TG & DG [M+K]+: both -RCOOH and -RCOOK tail neutral losses
    p_tg = fr.theoretical_precursor_mz(_norm("TG 16:0_18:1_18:2"), "[M+K]+")
    tg = _ann_map("TG 16:0_18:1_18:2", [p_tg - fa16, p_tg - fa16_k], positive=True, adduct="[M+K]+")
    assert tg[p_tg - fa16][0]["role"] == "tail_input" and tg[p_tg - fa16][0]["ion_type"] == "NL RCOOH"
    assert tg[p_tg - fa16_k][0]["role"] == "tail_input" and tg[p_tg - fa16_k][0]["ion_type"] == "NL RCOOK"


def test_dehydrated_adducts_h_minus_h2o_and_h_minus_2h2o():
    # 1. Cer [M+H-H2O]+ (real serum ID 12473: Cer 17:1;O2/16:0, prec 506.4936)
    cer1 = _ann_map("Cer 17:1;O2/16:0", [488.4827, 250.2528, 268.2632, 238.2527, 256.2635],
                    positive=True, adduct="[M+H-H2O]+", precursor_mz=506.4936, tol_abs=0.005)
    assert cer1[488.4827][0]["role"] == "diagnostic" and cer1[488.4827][0]["label"] == "-H2O"
    assert cer1[488.4827][0]["name"] == "[M+H-H2O - H2O]+ ([M+H - 2H2O]+)"
    assert cer1[250.2528][0]["role"] == "tail_input" and cer1[250.2528][0]["chain"] == "d17:1"
    assert cer1[268.2632][0]["role"] == "tail_input" and cer1[268.2632][0]["chain"] == "d17:1"
    assert cer1[256.2635][0]["role"] == "tail_input" and cer1[256.2635][0]["chain"] == "16:0"
    # Dihydroxy Cer [M+H-H2O]+ MUST NOT emit -2H2O (which would be -3H2O)
    cer1_rules = fr._diagnostic_rules(fr._parse_input_context(_norm("Cer 17:1;O2/16:0")), True, "[M+H-H2O]+")
    assert [r["label"] for r in cer1_rules] == ["-H2O"]

    # 2. HexCer & Hex2Cer [M+H-H2O]+ (real serum IDs 29404 & 47572)
    hc = _ann_map("HexCer 18:1;O2/16:0", [520.5078, 502.4977, 264.2682, 282.2788, 256.2629],
                  positive=True, adduct="[M+H-H2O]+", precursor_mz=682.5626, tol_abs=0.005)
    assert hc[520.5078][0]["label"] == "-Hex" and hc[520.5078][0]["name"].startswith("[M+H-H2O")
    assert hc[502.4977][0]["label"] == "-Hex-H2O" and hc[502.4977][0]["name"].startswith("[M+H-H2O")
    assert hc[264.2682][0]["role"] == "tail_input" and hc[264.2682][0]["chain"] == "d18:1"
    h2c = _ann_map("Hex2Cer 18:1;O2/16:0", [520.5089, 502.4985, 264.2686],
                   positive=True, adduct="[M+H-H2O]+", precursor_mz=844.6147, tol_abs=0.005)
    assert h2c[520.5089][0]["label"] == "-Hex2" and h2c[502.4985][0]["label"] == "-Hex2-H2O"

    # 3. ST cholesterol [M+H-H2O]+ (real serum ID 3975: ST 27:1;O, prec 369.3512)
    st_mzs = [369.3518, 161.1324, 147.1168, 135.1168, 109.1011, 95.0855, 81.0699]
    st = _ann_map("ST 27:1;O", st_mzs, positive=True, adduct="[M+H-H2O]+", precursor_mz=369.3512, tol_abs=0.005)
    assert st[369.3518] == []  # Precursor [C27H45]+ itself is never annotated as a fragment
    assert [st[m][0]["label"] for m in st_mzs[1:]] == [
        "Sterol C12H17+", "Sterol C11H15+", "Sterol C10H15+", "Sterol C8H13+", "Sterol C7H11+", "Sterol C6H9+",
    ]
    st_rules = fr._diagnostic_rules(fr._parse_input_context(_norm("ST 27:1;O")), True, "[M+H-H2O]+")
    assert all(r["label"] != "-H2O" for r in st_rules)

    # 4. LPC [M+H-H2O]+ (real serum ID 9579: LPC 15:0, prec 464.3133) -> NO -H2O self-NL!
    lpc_mzs = [184.0732, 163.0154, 181.0261, 124.9998, 86.0964, 405.2400]
    lpc = _ann_map("LPC 15:0", lpc_mzs, positive=True, adduct="[M+H-H2O]+", precursor_mz=464.3133, tol_abs=0.005)
    assert [lpc[m][0]["label"] for m in lpc_mzs] == [
        "PC head", "GPC-TMA-2H2O", "GPC-TMA-H2O", "C2H6O4P+", "Choline-H2O", "-TMA",
    ]
    lpc_rules = fr._diagnostic_rules(fr._parse_input_context(_norm("LPC 15:0")), True, "[M+H-H2O]+")
    assert all(r["label"] != "-H2O" for r in lpc_rules)

    # 5. DG & TG [M+H-H2O]+ -> tail -ketene, -RCOOH, [RCO]+, [RCOO+58]+, NO -H2O diagnostic
    p_dg = fr.theoretical_precursor_mz(_norm("DG 16:0_18:3"), "[M+H-H2O]+")
    dg_mzs = [313.27372, 261.22129, p_dg - fr._ketene_mass(18, 3), p_dg - fr._fa_mass(16, 0)]
    dg = _ann_map("DG 16:0_18:3", dg_mzs, positive=True, adduct="[M+H-H2O]+")
    assert dg[313.27372][0]["role"] == "tail_input" and dg[313.27372][0]["chain"] == "16:0"
    assert dg[261.22129][0]["role"] == "tail_input" and dg[261.22129][0]["chain"] == "18:3"
    # 2-chain duality: p_dg - FA(16:0) == [RCOO(18:3)+58-H2O]+ (chain-intrinsic first, complementary -RCOOH second)
    assert {a["chain"] for a in dg[dg_mzs[3]][:2]} == {"18:3", "16:0"}
    assert any(a["role"] == "tail_input" and a["chain"] == "16:0" and a["ion_type"] == "NL RCOOH" for a in dg[dg_mzs[3]])
    assert fr._diagnostic_rules(fr._parse_input_context(_norm("DG 16:0_18:3")), True, "[M+H-H2O]+") == []
    p_tg = fr.theoretical_precursor_mz(_norm("TG 16:0_18:1_18:2"), "[M+H-H2O]+")
    tg = _ann_map("TG 16:0_18:1_18:2", [p_tg - fr._fa_mass(16, 0), p_tg - fr._ketene_mass(18, 1)], positive=True, adduct="[M+H-H2O]+")
    assert tg[p_tg - fr._fa_mass(16, 0)][0]["role"] == "tail_input" and tg[p_tg - fr._fa_mass(16, 0)][0]["ion_type"] == "NL RCOOH"
    assert tg[p_tg - fr._ketene_mass(18, 1)][0]["role"] == "tail_input" and tg[p_tg - fr._ketene_mass(18, 1)][0]["ion_type"] == "NL ketene"

    # 6. CAR [M+H-H2O]+ (real serum ID 2561: CAR 12:0;O)
    car = _ann_map("CAR 12:0;O", [85.0283, 60.0808], positive=True, adduct="[M+H-H2O]+", precursor_mz=342.2642, tol_abs=0.005)
    assert car[85.0283][0]["label"] == "Carnitine core" and car[60.0808][0]["label"] == "TMA+H"

    # 7. [M+H-2H2O]+ Cer (real serum ID 20442: Cer 18:1;O2/22:0, prec 586.5929) & CE (ID 28180)
    cer2_rules = fr._diagnostic_rules(fr._parse_input_context(_norm("Cer 18:1;O2/22:0")), True, "[M+H-2H2O]+")
    assert cer2_rules == []  # No spurious -H2O / -2H2O losses
    cer2 = _ann_map("Cer 18:1;O2/22:0", [264.2685, 252.2686, 340.3574],
                    positive=True, adduct="[M+H-2H2O]+", precursor_mz=586.5929, tol_abs=0.005)
    assert cer2[264.2685][0]["role"] == "tail_input" and cer2[264.2685][0]["chain"] == "d18:1"
    assert cer2[252.2686][0]["role"] == "tail_input" and cer2[252.2686][0]["chain"] == "d18:1"
    assert cer2[340.3574][0]["role"] == "tail_input" and cer2[340.3574][0]["chain"] == "22:0"
    ce2 = _ann_map("CE 20:4;O2", [369.3517, 161.1325, 147.1169],
                   positive=True, adduct="[M+H-2H2O]+", precursor_mz=669.5610, tol_abs=0.005)
    assert [ce2[m][0]["label"] for m in (369.3517, 161.1325, 147.1169)] == ["Cholestadiene", "Sterol C12H17+", "Sterol C11H15+"]


def test_alkylammonium_c3h10n_adduct_tg_dg_ce():
    tma = fr.neutral_mass("C3H9N")
    # 1. TG [M+C3H10N]+: 60.08078 C3H10N+, -C3H9N ([M+H]+), -C3H9N-FA ([DAG-H2O+H]+), [RCO]+, [RCOO+58]+
    p_tg = fr.theoretical_precursor_mz(_norm("TG 16:0_18:1_18:2"), "[M+C3H10N]+")
    tg_mzs = [60.08078, p_tg - tma, p_tg - tma - fr._fa_mass(16, 0), 239.23694, 313.27372]
    tg = _ann_map("TG 16:0_18:1_18:2", tg_mzs, positive=True, adduct="[M+C3H10N]+")
    assert tg[60.08078][0]["role"] == "diagnostic" and tg[60.08078][0]["label"] == "C3H10N+"
    assert tg[p_tg - tma][0]["role"] == "diagnostic" and tg[p_tg - tma][0]["label"] == "-C3H9N"
    assert tg[tg_mzs[2]][0]["role"] == "tail_input" and tg[tg_mzs[2]][0]["chain"] == "16:0" and tg[tg_mzs[2]][0]["ion_type"] == "NL C3H9N+RCOOH"
    assert tg[239.23694][0]["role"] == "tail_input" and tg[313.27372][0]["role"] == "tail_input"
    # Real serum TG 16:0_18:1_18:2;O [M+C3H10N]+ (ID 57916): 60.0808 & 617.5146 (-C3H9N - FA 16:0)
    tg_real = _ann_map("TG 16:0_18:1_18:2;O", [60.0808, 617.5146],
                       positive=True, adduct="[M+C3H10N]+", precursor_mz=932.8284, tol_abs=0.005)
    assert tg_real[60.0808][0]["label"] == "C3H10N+"
    assert tg_real[617.5146][0]["role"] == "tail_input" and tg_real[617.5146][0]["chain"] == "16:0"

    # 2. DG [M+C3H10N]+: C3H10N+, -C3H9N, -C3H9N-H2O, -C3H9N-FA
    p_dg = fr.theoretical_precursor_mz(_norm("DG 18:1_18:2"), "[M+C3H10N]+")
    dg_mzs = [60.08078, p_dg - tma, p_dg - tma - fr._H2O, p_dg - tma - fr._fa_mass(18, 2)]
    dg = _ann_map("DG 18:1_18:2", dg_mzs, positive=True, adduct="[M+C3H10N]+")
    assert [dg[m][0]["label"] for m in dg_mzs[:3]] == ["C3H10N+", "-C3H9N", "-C3H9N-H2O"]
    assert any(a["role"] == "tail_input" and a["chain"] == "18:2" and a["ion_type"] == "NL C3H9N+RCOOH" for a in dg[dg_mzs[3]])

    # 3. CE [M+C3H10N]+ (real serum ID 33927: CE 18:2;O, prec 724.6611)
    ce_real = _ann_map("CE 18:2;O", [60.0808, 369.3514, 161.1324, 147.1167],
                       positive=True, adduct="[M+C3H10N]+", precursor_mz=724.6611, tol_abs=0.005)
    assert [ce_real[m][0]["label"] for m in (60.0808, 369.3514, 161.1324, 147.1167)] == [
        "C3H10N+", "Cholestadiene", "Sterol C12H17+", "Sterol C11H15+",
    ]


def test_disodiated_2na_minus_h_adduct_pe_lpc_sm_and_acidic_pls():
    fa16 = fr.neutral_mass("C16H32O2")
    fa16_na = fa16 - fr.ATOMIC["H"] + fr.ATOMIC["Na"]

    # 1. PE & LPE [M+2Na-H]+ (real serum IDs 39313 & 11791): 185.99026 & 167.97970, NEVER PC 184.0733!
    pe_real = _ann_map("PE O-18:1_18:1", [185.9900, 167.9796, 184.0732],
                       positive=True, adduct="[M+2Na-H]+", precursor_mz=774.5393, tol_abs=0.005)
    assert pe_real[185.9900][0]["label"] == "PE+2Na-H head" and pe_real[185.9900][0]["formula"] == "C2H7NNa2O4P+"
    assert pe_real[167.9796][0]["label"] == "PE-H2O+2Na-H" and pe_real[167.9796][0]["formula"] == "C2H5NNa2O3P+"
    assert pe_real[184.0732] == []  # Choline 184 is NOT a PE ion
    lpe_real = _ann_map("LPE 16:0", [185.9900, 167.9794, 437.2038],
                        positive=True, adduct="[M+2Na-H]+", precursor_mz=498.2572, tol_abs=0.005)
    assert [lpe_real[m][0]["label"] for m in (185.9900, 167.9794, 437.2038)] == [
        "PE+2Na-H head", "PE-H2O+2Na-H", "-Ethanolamine",
    ]
    p_pe = fr.theoretical_precursor_mz(_norm("PE 16:0_18:1"), "[M+2Na-H]+")
    pe_nls = _ann_map("PE 16:0_18:1", [p_pe - fr.neutral_mass("C2H6NO4PNa2"), p_pe - fa16, p_pe - fa16_na],
                      positive=True, adduct="[M+2Na-H]+")
    assert pe_nls[p_pe - fr.neutral_mass("C2H6NO4PNa2")][0]["label"] == "-Na2PE"
    assert pe_nls[p_pe - fa16][0]["ion_type"] == "NL RCOOH" and pe_nls[p_pe - fa16_na][0]["ion_type"] == "NL RCOONa"

    # 2. LPC [M+2Na-H]+ (real serum ID 15852: LPC 16:0, prec 540.3042)
    lpc_mzs = [104.1069, 86.0964, 184.0731, 246.0480, 264.0586, 284.0640, 302.0745, 243.0005, 481.2323]
    lpc = _ann_map("LPC 16:0", lpc_mzs, positive=True, adduct="[M+2Na-H]+", precursor_mz=540.3042, tol_abs=0.005)
    assert [lpc[m][0]["label"] for m in lpc_mzs] == [
        "Choline", "Choline-H2O", "PC head", "PC+H2O+2Na-H", "PC+2H2O+2Na-H",
        "GPC-H2O+2Na-H", "GPC+2Na-H", "GPC-TMA+2Na-H", "-TMA",
    ]

    # 3. SM [M+2Na-H]+ (real serum ID 33358: SM 32:1;O2, prec 719.5077)
    sm_mzs = [184.0731, 86.0963, 246.0479, 264.0587, 660.4342, 616.4073, 514.4595, 264.2684]
    sm = _ann_map("SM 32:1;O2", sm_mzs, positive=True, adduct="[M+2Na-H]+", precursor_mz=719.5077, tol_abs=0.005)
    assert [sm[m][0]["label"] for m in sm_mzs[:7]] == [
        "PC head", "Choline-H2O", "PC+H2O+2Na-H", "PC+2H2O+2Na-H", "-TMA", "-Choline", "-NaPC",
    ]
    # 264.0587 (disodiated PC head) and 264.2684 (d18:1 LCB) are cleanly distinguished!
    assert sm[264.2684][0]["role"] == "tail_other" and sm[264.2684][0]["chain"] == "d18:1"

    # 4. Acidic PLs PS / PA / PG / PI [M+2Na-H]+
    p_ps = fr.theoretical_precursor_mz(_norm("PS 16:0_18:1"), "[M+2Na-H]+")
    ps = _ann_map("PS 16:0_18:1", [229.97994, p_ps - fr.neutral_mass("C3H4NO2Na"), p_ps - fr.neutral_mass("C3H6NO6PNa2"), p_ps - fa16_na],
                  positive=True, adduct="[M+2Na-H]+")
    assert [ps[m][0]["label"] for m in (229.97994, p_ps - fr.neutral_mass("C3H4NO2Na"), p_ps - fr.neutral_mass("C3H6NO6PNa2"))] == [
        "PS+2Na-H head", "-NaSerine", "-Na2PS",
    ]
    assert ps[p_ps - fa16_na][0]["role"] == "tail_input" and ps[p_ps - fa16_na][0]["ion_type"] == "NL RCOONa"
    p_pa = fr.theoretical_precursor_mz(_norm("PA 16:0_18:1"), "[M+2Na-H]+")
    pa = _ann_map("PA 16:0_18:1", [142.94806, p_pa - fr.neutral_mass("HO4PNa2")], positive=True, adduct="[M+2Na-H]+")
    assert pa[142.94806][0]["label"] == "H3PO4+2Na-H" and pa[p_pa - fr.neutral_mass("HO4PNa2")][0]["label"] == "-Na2HPO4"
    p_pg = fr.theoretical_precursor_mz(_norm("PG 16:0_18:1"), "[M+2Na-H]+")
    pg = _ann_map("PG 16:0_18:1", [216.98484, p_pg - fr.neutral_mass("C3H7O6PNa2")], positive=True, adduct="[M+2Na-H]+")
    assert pg[216.98484][0]["label"] == "G3P+2Na-H" and pg[p_pg - fr.neutral_mass("C3H7O6PNa2")][0]["label"] == "-Na2G3P"
    p_pi = fr.theoretical_precursor_mz(_norm("PI 16:0_18:1"), "[M+2Na-H]+")
    pi = _ann_map("PI 16:0_18:1", [305.00089, p_pi - fr.neutral_mass("C6H11O9PNa2")], positive=True, adduct="[M+2Na-H]+")
    assert pi[305.00089][0]["label"] == "InsP+2Na-H" and pi[p_pi - fr.neutral_mass("C6H11O9PNa2")][0]["label"] == "-Na2InsP"


def test_demethylated_m_minus_ch3_adduct_pc_lpc_sm_no_self_nl():
    # 1. Zero 0-Da [M-CH3]- self-NL rule on PC and SM
    for name in ("PC 14:0_16:0", "LPC 18:2", "SM d18:1/16:0"):
        rules = fr._diagnostic_rules(fr._parse_input_context(_norm(name)), False, "[M-CH3]-")
        assert all(r["label"] != "[M-CH3]-" for r in rules), f"{name} emitted 0-Da [M-CH3]- self-NL"
        assert all(r["nl_mass"] > 0 for r in rules if r["kind"] == "nl")

    # 2. PC 14:0_16:0 [M-CH3]- (real serum ID 34759, prec 690.5078) + ketene/FA NLs + -Choline (C4H9N)
    p_pc = fr.theoretical_precursor_mz(_norm("PC 14:0_16:0"), "[M-CH3]-")
    pc_mzs = [
        78.9589, 96.9696, 122.9854, 152.9958, 168.0433, 224.0693, 242.0799,
        p_pc - fr.neutral_mass("C4H9N"),
        227.2019, 255.2332,
        p_pc - fr._ketene_mass(16, 0),   # [LPC(14:0)-CH3]- / [M-CH3 - 16:0 ketene]-
        p_pc - fr._fa_mass(16, 0),       # [LPC(14:0)-CH3-H2O]- / [M-CH3 - 16:0 FA]-
        p_pc,
    ]
    pc = _ann_map("PC 14:0_16:0", pc_mzs, positive=False, adduct="[M-CH3]-", precursor_mz=p_pc, tol_abs=0.005)
    assert [pc[m][0]["label"] for m in pc_mzs[:8]] == [
        "PO3-", "H2PO4-", "C2H4O4P-", "G3P-H2O", "PC-CH3", "GPC-CH3-H2O", "GPC-CH3", "-Choline",
    ]
    assert pc[227.2019][0]["role"] == "tail_input" and pc[227.2019][0]["chain"] == "14:0"
    assert pc[255.2332][0]["role"] == "tail_input" and pc[255.2332][0]["chain"] == "16:0"
    assert {a["chain"] for a in pc[pc_mzs[10]][:2]} == {"14:0", "16:0"}
    assert {a["chain"] for a in pc[pc_mzs[11]][:2]} == {"14:0", "16:0"}
    assert pc[p_pc] == []  # Precursor itself skipped

    # 3. Plasmenyl PC P-16:0/18:1 [M-CH3]- retains [RO]- and [LPC(P-16:0)-CH3]-
    p_eth = fr.theoretical_precursor_mz(_norm("PC P-16:0/18:1"), "[M-CH3]-")
    eth = _ann_map("PC P-16:0/18:1", [239.23804, 281.24860, p_eth - fr._ketene_mass(18, 1)],
                   positive=False, adduct="[M-CH3]-")
    assert any(a["role"] == "tail_input" and a["chain"] == "P-16:0" for a in eth[239.23804])
    assert eth[281.24860][0]["role"] == "tail_input" and eth[281.24860][0]["chain"] == "18:1"
    assert {a["chain"] for a in eth[p_eth - fr._ketene_mass(18, 1)][:2]} == {"P-16:0", "18:1"}

    # 4. SM d18:1/16:0 [M-CH3]- (including real serum 168.0433, 122.9852, 78.9589 + [LSM-CH3]- + -ketene NL)
    p_sm = fr.theoretical_precursor_mz(_norm("SM d18:1/16:0"), "[M-CH3]-")
    sm_ket = p_sm - fr._ketene_mass(16, 0)
    sm = _ann_map("SM d18:1/16:0", [168.0433, 122.9852, 78.9589, sm_ket], positive=False, adduct="[M-CH3]-", tol_abs=0.005)
    assert [sm[m][0]["label"] for m in (168.0433, 122.9852, 78.9589)] == ["PC-CH3", "C2H4O4P-", "PO3-"]
    assert {a["chain"] for a in sm[sm_ket][:2]} == {"d18:1", "16:0"}

    # 5. LPC 18:2 [M-CH3]- (real serum ID 19524, prec 504.3097)
    lpc = _ann_map("LPC 18:2", [279.2333, 78.9589, 224.0695, 168.0433, 152.9959, 242.0800],
                   positive=False, adduct="[M-CH3]-", precursor_mz=504.3097, tol_abs=0.005)
    assert lpc[279.2333][0]["role"] == "tail_input" and lpc[279.2333][0]["chain"] == "18:2"
    assert [lpc[m][0]["label"] for m in (78.9589, 224.0695, 168.0433, 152.9959, 242.0800)] == [
        "PO3-", "GPC-CH3-H2O", "PC-CH3", "G3P-H2O", "GPC-CH3",
    ]


def test_sodiated_negative_na_minus_2h_adduct_fahfa_fa_and_acidic_pls():
    # 1. FAHFA [M+Na-2H]- (real serum IDs 15946 & 26203): [FA-H]-, [HFA-H]-, -RCOOH, -RCOONa, -CO2
    # At tight Orbitrap tolerance (<=2.2 mDa at m/z 243), 243.1367 resolves cleanly from the C2-HNa isobar FA 16:6 (243.1391)
    fahfa_real = _ann_map("FAHFA 28:4;O", [223.1708, 243.1367],
                          positive=False, adduct="[M+Na-2H]-", precursor_mz=467.3147, tol_abs=0.001, tol_ppm=5.0)
    assert fahfa_real[223.1708][0]["chain"] == "14:2" and fahfa_real[223.1708][0]["ion_type"] == "[FA-H]-"
    assert fahfa_real[243.1367][0]["chain"] == "14:2" and fahfa_real[243.1367][0]["ion_type"] == "NL RCOOH"
    assert fahfa_real[243.1367][0]["name"] == "[M+Na-2H - 14:2 FA]-"

    p_f36 = fr.theoretical_precursor_mz(_norm("FAHFA 18:2/18:2;O"), "[M+Na-2H]-")
    fa18_2_na = fr._fa_mass(18, 2) - fr.ATOMIC["H"] + fr.ATOMIC["Na"]
    f36 = _ann_map("FAHFA 18:2/18:2;O", [279.2333, 277.2176, p_f36 - fr._fa_mass(18, 2), p_f36 - fr.neutral_mass("CO2")],
                   positive=False, adduct="[M+Na-2H]-", precursor_mz=p_f36, tol_abs=0.005)
    assert f36[279.2333][0]["role"] == "tail_input" and f36[279.2333][0]["chain"] == "18:2"
    assert any(a["role"] == "tail_input" and a["chain"] == "18:2" and a["ion_type"] == "NL RCOONa" for a in f36[277.2176])
    assert abs((p_f36 - fa18_2_na) - 277.21730) < 1e-4
    assert f36[p_f36 - fr._fa_mass(18, 2)][0]["role"] == "tail_input" and f36[p_f36 - fr._fa_mass(18, 2)][0]["ion_type"] == "NL RCOOH"
    assert f36[p_f36 - fr.neutral_mass("CO2")][0]["label"] == "-CO2" and f36[p_f36 - fr.neutral_mass("CO2")][0]["name"] == "[M+Na-2H - CO2]-"

    # 2. FA [M+Na-2H]-: -CO2 and -H2O labeled with [M+Na-2H], NOT [M-H]
    p_fa = fr.theoretical_precursor_mz(_norm("FA 18:1"), "[M+Na-2H]-")
    fa_res = _ann_map("FA 18:1", [p_fa - fr.neutral_mass("CO2"), 281.24860], positive=False, adduct="[M+Na-2H]-")
    assert fa_res[p_fa - fr.neutral_mass("CO2")][0]["name"] == "[M+Na-2H - CO2]-"
    assert fa_res[281.24860][0]["role"] == "tail_input" and fa_res[281.24860][0]["chain"] == "18:1"

    # 3. Acidic PLs PS / PG / PI / PA / PE / CL [M+Na-2H]-: sodium losses, sodiated headgroup anions, & accurate labels
    fa16 = fr.neutral_mass("C16H32O2")
    fa16_na = fa16 - fr.ATOMIC["H"] + fr.ATOMIC["Na"]
    p_ps = fr.theoretical_precursor_mz(_norm("PS 16:0_18:1"), "[M+Na-2H]-")
    ps = _ann_map("PS 16:0_18:1", [118.95156, p_ps - fr.neutral_mass("C3H5NO2"), p_ps - fr.neutral_mass("C3H4NO2Na"), p_ps - fa16, p_ps - fa16_na],
                  positive=False, adduct="[M+Na-2H]-")
    assert ps[118.95156][0]["label"] == "NaHPO4-" and ps[118.95156][0]["generic_backbone"] is True
    assert ps[p_ps - fr.neutral_mass("C3H5NO2")][0]["name"] == "[M+Na-2H - Serine]-"
    assert ps[p_ps - fr.neutral_mass("C3H4NO2Na")][0]["label"] == "-NaSerine"
    assert ps[p_ps - fa16][0]["name"] == "[M+Na-2H - 16:0 FA]-"
    assert ps[p_ps - fa16_na][0]["name"] == "[M+Na-2H - 16:0 FA-Na]-"

    p_pi = fr.theoretical_precursor_mz(_norm("PI 16:0_18:1"), "[M+Na-2H]-")
    pi = _ann_map("PI 16:0_18:1", [262.99382, p_pi - fr.neutral_mass("C6H9O5Na"), p_pi - fa16_na], positive=False, adduct="[M+Na-2H]-")
    assert pi[262.99382][0]["label"] == "InsP-2H+Na"
    assert pi[p_pi - fr.neutral_mass("C6H9O5Na")][0]["label"] == "-NaInositol"
    # 2-chain duality: [PI+Na-2H - 16:0 FA-Na]- == [LPI(18:1)-H-H2O]-
    assert {a["chain"] for a in pi[p_pi - fa16_na][:2]} == {"18:1", "16:0"}
    assert any(a["chain"] == "16:0" and a["ion_type"] == "NL RCOONa" for a in pi[p_pi - fa16_na])

    p_pg = fr.theoretical_precursor_mz(_norm("PG 16:0_18:1"), "[M+Na-2H]-")
    pg = _ann_map("PG 16:0_18:1", [267.02512, p_pg - fr.neutral_mass("C3H5O2Na"), p_pg - fa16_na], positive=False, adduct="[M+Na-2H]-")
    assert pg[267.02512][0]["label"] == "GPG-2H+Na"
    assert pg[p_pg - fr.neutral_mass("C3H5O2Na")][0]["label"] == "-NaGlycerol"
    assert {a["chain"] for a in pg[p_pg - fa16_na][:2]} == {"18:1", "16:0"}
    assert any(a["chain"] == "16:0" and a["ion_type"] == "NL RCOONa" for a in pg[p_pg - fa16_na])

    # Guard: NO negative rule under [M+Na-2H]- prints a stale '[M-H -' prefix
    for name in ("PS 16:0_18:1", "PG 16:0_18:1", "PI 16:0_18:1", "PA 16:0_18:1", "PE 16:0_18:1", "CL 72:4", "FA 18:1", "FAHFA 18:1/18:0"):
        lip = _norm(name)
        ctx = fr._parse_input_context(lip)
        prec = fr.theoretical_precursor_mz(lip, "[M+Na-2H]-")
        assert all("[M-H -" not in r["name"] for r in fr._diagnostic_rules(ctx, False, "[M+Na-2H]-"))
        assert all("[M-H -" not in t["name"] for t in fr._precursor_nl_tail_ions(ctx, False, "[M+Na-2H]-", prec))


# ---------------------------------------------------------------- v1.2.18 C/DB/O bounds, sphingoid t/m LCBs, & companion-ion sorting
def test_precursor_c_db_bounds_block_impossible_chain_collisions():
    # 1. Cer 38:1;O2 (sum_db=1): 264.2685 MUST NOT emit d19:2 (DB=2); 236.2372 MUST NOT emit d17:2; 292.2998 MUST NOT emit d21:2
    cer = _ann_map("Cer 38:1;O2", [236.2372, 264.2685, 292.2998], positive=True, adduct="[M+H-H2O]+")
    assert [a["chain"] for a in cer[264.2685]] == ["d18:1"]
    assert [a["chain"] for a in cer[236.2372]] == ["d16:1"]
    assert [a["chain"] for a in cer[292.2998]] == ["d20:1"]

    # 2. Chain-resolved Cer 18:1;O2/20:0 (sum_db=1) also rejects d19:2 on 264.2685
    cer_l2 = _ann_map("Cer 18:1;O2/20:0", [264.2685], positive=True, adduct="[M+H-H2O]+")
    assert [(a["role"], a["chain"]) for a in cer_l2[264.2685]] == [("tail_input", "d18:1")]

    # 3. Single-chain LPC 16:0 (sum_c=16, sum_db=0): only 16:0 is feasible; 18:1 & 22:6 rejected
    lpc = _ann_map("LPC 16:0", [255.23295, 281.24860, 327.23295], positive=False, adduct="[M+HCOO]-")
    assert [(a["role"], a["chain"]) for a in lpc[255.23295]] == [("tail_input", "16:0")]
    assert lpc[281.24860] == [] and lpc[327.23295] == []

    # 4. Plasmenyl PC P-34:0 (sum_db=1, vinyl ether uses 1 DB): P-16:0 and 16:0 allowed, 18:1 (DB=1) blocked
    plas = _ann_map("PC P-34:0", [239.23804, 255.23295, 281.24860], positive=False, adduct="[M+HCOO]-")
    assert plas[239.23804][0]["chain"] == "P-16:0"
    assert plas[255.23295][0]["chain"] == "16:0"
    assert plas[281.24860] == []


def test_sphingolipid_companion_ion_sorting_preserves_lcb_and_fa_amide():
    # On Cer 38:1;O2 with d18:1 (264.2685) present:
    # - 282.2790 ranks d18:1 [Sph-H2O+H]+ above FA 18:1 amide
    # - 312.3261 & 340.3574 (where d20:0/d22:0 -2H2O are absent) keep FA 20:0 & 22:0 amide #1
    cer = _ann_map("Cer 38:1;O2", [252.2685, 264.2685, 282.2790, 312.3261, 340.3574], positive=True, adduct="[M+H-H2O]+")
    assert cer[252.2685][0]["chain"] == "d18:1"
    assert cer[264.2685][0]["chain"] == "d18:1"
    assert cer[282.2790][0]["chain"] == "d18:1" and cer[282.2790][0]["ion_type"] == "[Sph-H2O+H]+"
    assert cer[312.3261][0]["chain"] == "20:0" and cer[312.3261][0]["ion_type"] == "[FAA+H]+"
    assert cer[340.3574][0]["chain"] == "22:0" and cer[340.3574][0]["ion_type"] == "[FAA+H]+"

    # On Cer 38:2;O2 (sum_db=2), d19:2 IS feasible and wins on 264.2686 when corroborated by 276.2686 ([d19:2-2H2O+H]+)
    d19_spec = _ann_map("Cer 38:2;O2", [276.2686, 264.2686, 294.2791], positive=True, adduct="[M+H]+")
    assert d19_spec[276.2686][0]["chain"] == "d19:2"
    assert d19_spec[264.2686][0]["chain"] == "d19:2" and d19_spec[264.2686][0]["ion_type"] == "[Sph-CH4O2+H]+"
    assert d19_spec[264.2686][1]["chain"] == "d18:1"
    d18_spec = _ann_map("Cer 38:2;O2", [264.2686, 252.2686, 282.2791], positive=True, adduct="[M+H]+")
    assert d18_spec[264.2686][0]["chain"] == "d18:1" and d18_spec[264.2686][1]["chain"] == "d19:2"


def test_trihydroxy_t_lcb_and_sum_level_cer_o3_cover_both_cer_ap_and_cer_as():
    # 1. Cer-AP (Cer 18:1;O3/24:0;O): emits full t18:1 quartet including [Sph+H]+ (316.2846) and [Sph-3H2O+H]+ (262.2529)
    ap = _ann_map("Cer 18:1;O3/24:0;O", [316.2846, 298.2741, 280.2635, 262.2529, 384.3836], positive=True, adduct="[M+H]+")
    assert [ap[m][0]["ion_type"] for m in (316.2846, 298.2741, 280.2635, 262.2529)] == [
        "[Sph+H]+", "[Sph-H2O+H]+", "[Sph-2H2O+H]+", "[Sph-3H2O+H]+",
    ]
    assert all(ap[m][0]["role"] == "tail_input" and ap[m][0]["chain"] == "t18:1" for m in (316.2846, 298.2741, 280.2635, 262.2529))
    assert ap[384.3836][0]["role"] == "tail_input" and ap[384.3836][0]["chain"] == "24:0;O"

    # 2. Cer 18:0;O3/16:0 (explicit t18:0): emits [Sph-3H2O+H]+ (264.2686) without spurious DB=1 chains
    np_cer = _ann_map("Cer 18:0;O3/16:0", [318.3003, 300.2897, 282.2791, 264.2686], positive=True, adduct="[M+H]+")
    assert all(np_cer[m][0]["role"] == "tail_input" and np_cer[m][0]["chain"] == "t18:0" for m in (318.3003, 300.2897, 282.2791, 264.2686))
    assert [a["chain"] for a in np_cer[282.2791]] == ["t18:0"]

    # 3. Sum-level Cer 42:1;O3 covers BOTH Cer-AS (d18:1 + 24:0;O) and Cer-NP (t18:0)
    as_spec = _ann_map("Cer 42:1;O3", [264.2686, 252.2686, 282.2791, 384.3836], positive=True, adduct="[M+H]+")
    assert as_spec[264.2686][0]["chain"] == "d18:1"
    assert as_spec[282.2791][0]["chain"] == "d18:1"
    assert as_spec[384.3836][0]["chain"] == "24:0;O"

    np_spec = _ann_map("Cer 42:1;O3", [318.3003, 300.2897, 282.2791, 264.2686], positive=True, adduct="[M+H]+")
    assert np_spec[318.3003][0]["chain"] == "t18:0"
    assert np_spec[300.2897][0]["chain"] == "t18:0"
    assert np_spec[282.2791][0]["chain"] == "t18:0"


def test_1_deoxy_sphingolipids_m_lcb_parsing_and_annotations():
    # Cer 18:1;O/16:0 (m18:1/16:0): m18:1 parsed as input_lcb, NO d18:0 misassignment, NO -2H2O diagnostic
    deoxy = _ann_map("Cer 18:1;O/16:0", [266.2842, 284.2948, 256.2635], positive=True, adduct="[M+H]+")
    assert [(a["role"], a["chain"], a["ion_type"]) for a in deoxy[266.2842]] == [("tail_input", "m18:1", "[Sph-H2O+H]+")]
    assert deoxy[284.2948][0]["role"] == "tail_input" and deoxy[284.2948][0]["chain"] == "m18:1" and deoxy[284.2948][0]["ion_type"] == "[Sph+H]+"
    assert deoxy[256.2635][0]["role"] == "tail_input" and deoxy[256.2635][0]["chain"] == "16:0"
    assert [r["label"] for r in fr._diagnostic_rules(fr._parse_input_context(_norm("Cer 18:1;O/16:0")), True, "[M+H]+")] == ["-H2O"]

    # Sum-level Cer 34:1;O: m18:1 corroborated on 266/284, uncorroborated m16:1 stays behind FA 16:0 amide on 256
    deoxy_l1 = _ann_map("Cer 34:1;O", [266.2842, 284.2948, 256.2635], positive=True, adduct="[M+H]+")
    assert deoxy_l1[266.2842][0]["chain"] == "m18:1"
    assert deoxy_l1[284.2948][0]["chain"] == "m18:1"
    assert deoxy_l1[256.2635][0]["chain"] == "16:0"

    # Single-chain SPB 18:1;O: m18:1 [Sph-H2O+H]+ and -H2O only (no -2H2O / -H2O-CH2O)
    spb_m = _ann_map("SPB 18:1;O", [266.2842], positive=True, adduct="[M+H]+")[266.2842]
    assert any(a["role"] == "tail_input" and a["chain"] == "m18:1" for a in spb_m)
    assert [r["label"] for r in fr._diagnostic_rules(fr._parse_input_context(_norm("SPB 18:1;O")), True, "[M+H]+")] == ["-H2O"]


@pytest.mark.parametrize("name, positive, adduct, mz, expect_role, expect_label", [
    ("CoA 16:0", True, "[M+H]+", 428.03669, "diagnostic", "3'-P-AMP+H"),
    ("CoA 16:0", True, "[M+H]+", 499.35641, "diagnostic", "-507 (CoA)"),
    ("16:0-CoA", False, "[M-H]-", 408.01157, "diagnostic", "3'-P-AMP-H2O"),
    ("16:0-CoA", False, "[M-H]-", 255.23295, "tail_input", "16:0"),
    ("ST 24:1;O4;Phe", True, "[M+H]+", 166.08626, "diagnostic", "Phe+H"),
    ("ST 24:1;O4;Phe", True, "[M+H]+", 120.08078, "diagnostic", "Phe immonium"),
    ("ST 24:1;O4;Phe", False, "[M-H]-", 164.07170, "diagnostic", "Phenylalanine-H"),
    ("ST-Ala 24:1;O5", False, "[M-H]-", 88.04040, "diagnostic", "Alanine-H"),
    ("ST 24:1;O4;Gly;S", False, "[M-H]-", 96.96010, "diagnostic", "HSO4-"),
    ("AMP 16:0", True, "[M+H]+", 348.07036, "diagnostic", "AMP+H"),
    ("CDP-DAG 16:0/18:1", True, "[M+H]+", 324.05913, "diagnostic", "CMP+H"),
    ("CDP-DAG 16:0/18:1", False, "[M-H]-", 322.04457, "diagnostic", "CMP-H"),
    ("PnC 16:0/18:1", True, "[M+H]+", 168.07841, "diagnostic", "PnC head"),
    ("PnE 16:0/18:1", True, "[M+H]+", 126.03146, "diagnostic", "PnE head"),
    ("PT 16:0/18:1", False, "[M-H]-", 255.23295, "tail_input", "16:0"),
    ("VAE 16:0", True, "[M+H]+", 269.22638, "diagnostic", "Anhydroretinol+"),
    ("NAE 18:1", True, "[M+H]+", 62.06004, "diagnostic", "Ethanolamine+H"),
    ("NAPhe 16:0", True, "[M+H]+", 166.08626, "diagnostic", "Phe+H"),
    ("NAPhe 16:0", False, "[M-H]-", 255.23295, "tail_input", "16:0"),
    ("FA-Orn-oacyl 16:0/18:0;OH", True, "[M+H]+", 115.08659, "diagnostic", "Orn-H2O+H"),
    ("PI-Hex2 16:0/18:1", False, "[M-H]-", 403.06470, "diagnostic", "Man-InsP"),
    ("SL 18:0;O/16:0", False, "[M-H]-", 80.96519, "diagnostic", "HSO3-"),
    ("CoQ10", True, "[M+H]+", 197.08084, "diagnostic", "Ubiquinone head"),
])
def test_expanded_lipid_class_fragment_rules_exact_mass(name, positive, adduct, mz, expect_role, expect_label):
    r = _norm(name)
    assert fr.has_rules(r), name
    pmz = fr.theoretical_precursor_mz(r, adduct)
    assert pmz is not None, (name, adduct)
    anns = _ann_map(name, [mz], positive=positive, adduct=adduct, precursor_mz=pmz)[mz]
    assert any(a["role"] == expect_role and a["label"] == expect_label and abs(a["err_ppm"]) < 0.5 for a in anns), (name, anns)

