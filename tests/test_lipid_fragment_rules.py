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
    # 12 non-input FA carboxylate ions on PC 16:0_12:0 [M+HCOO]- with distinct intensities
    other_chains = [(8, 0), (10, 0), (14, 0), (14, 1), (15, 0), (17, 0), (18, 0), (18, 1), (18, 2), (20, 4), (22, 5), (22, 6)]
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
        339.2894,   # FA 18:1 [RCOO+58]+ (other class tail)
        440.2772,   # [LPC(12:0)+H]+ / [M+H - 16:0 ketene]+ (2-chain duality, both input)
        496.3398,   # [LPC(16:0)+H]+ / [M+H - 12:0 ketene]+ (2-chain duality, both input)
        522.3554,   # [LPC(18:1)+H]+ (other class tail)
        568.3398,   # [LPC(22:6)+H]+ (other class tail)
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

    # Non-input possible class tails clearly marked as tail_other with "(other)" label
    assert res[339.2894][0]["role"] == "tail_other" and res[339.2894][0]["label"] == "18:1 (other)"
    assert res[522.3554][0]["role"] == "tail_other" and res[522.3554][0]["label"] == "18:1 (other)"
    assert res[568.3398][0]["role"] == "tail_other" and res[568.3398][0]["label"] == "22:6 (other)"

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
        281.2486,   # FA 18:1 [RCOO]- (other class tail)
        227.2017,   # FA 14:0 [RCOO]- (other class tail)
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
    assert res[281.2486][0]["role"] == "tail_other" and res[281.2486][0]["label"] == "18:1 (other)"
    assert res[227.2017][0]["role"] == "tail_other" and res[227.2017][0]["label"] == "14:0 (other)"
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
    # input tails 16:0 & 12:0, and a tail_other peak (327.2330 = FA 22:6, NOT reachable by MetFrag!)
    ms2_text = "\n".join([
        "78.9591 10",     # PO3- (backbone diagnostic + MetFrag)
        "96.9696 15",     # H2PO4- (backbone diagnostic, rule-only -> MUST count in Explained!)
        "168.0431 20",    # PC-CH3 (headgroup diagnostic + MetFrag)
        "199.1704 60",    # FA 12:0 (input tail + MetFrag)
        "224.0693 15",    # GPC-CH3-H2O (headgroup diagnostic + MetFrag)
        "255.2330 100",   # FA 16:0 (input tail + MetFrag)
        "327.2330 25",    # FA 22:6 (tail_other ONLY -> MUST NOT inflate Explained!)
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
    # 10 of 11 peaks explained (96.9696 rule-only diagnostic IS counted; 327.2330 tail_other is EXCLUDED!)
    assert vals["Explained peaks"] == "10 / 11"
    expected_pct = (360.0 - 25.0) / 360.0 * 100.0
    assert abs(float(vals["Explained intensity"]) - expected_pct) < 0.2
    # Diagnostic summary lists headgroup ions before generic backbone ions
    assert vals["Diagnostic ions"]["value"] == "5"
    assert vals["Diagnostic ions"]["note"].startswith("PC-CH3")
    assert vals["Input tail fragments"]["value"] == "4"
    assert vals["Other class tails"]["value"] == "1" and "22:6" in vals["Other class tails"]["note"]
    assert "1 additional peak matches other class tail chains (22:6)" in r["answer"]["statement"]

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
    # tail_other-only peak (327.2330): clickable modal, on=False, no structure
    assert rows["327.2330"][7] == ""
    assert rows["327.2330"][2]["modal"]["role"] == "tail_other" and rows["327.2330"][2]["modal"]["on"] is False

    # Spectrum figure: separate coloured stick traces + legend + enriched PeakCards
    spec_data = blocks["spectrum"]["data"]
    trace_names = {tr["name"] for tr in spec_data["plotly"]["data"]}
    assert {"Diagnostic", "Input tail", "Other class tail"}.issubset(trace_names)
    assert spec_data["plotly"]["layout"]["showlegend"] is True
    cards = {f"{c['mz']:.4f}": c for c in spec_data["peaks"]}
    assert cards["168.0431"]["color"] == "#0F8B6D" and cards["168.0431"]["force_label"] is True and "<svg" in cards["168.0431"]["svg"]
    assert cards["255.2330"]["color"] == "#D97706" and cards["255.2330"]["force_label"] is True
    assert cards["327.2330"]["color"] == "#7C3AED" and cards["327.2330"]["on"] is False and cards["327.2330"]["clickable"] is True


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
