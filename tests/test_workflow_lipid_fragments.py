"""Lipid Fragment Explanation workflow (mzdesk/workflows/lipid_fragments.py): the spec entry, the form, the Auto adduct, the three steps
(names, illustrative structure, MetFrag) and a run through the job API. The MetFrag runs need Java and are skipped without it."""
import shutil
import time

import pytest
from fastapi.testclient import TestClient

from mzdesk import spec
from mzdesk.api import app as app_module
from mzdesk.api.common import InputError
from mzdesk.api.runners.lipid import run_lipid_short_name
from mzdesk.workflows import lipid_fragments as lf

client = TestClient(app_module.app)
HAS_JAVA = shutil.which("java") is not None
needs_java = pytest.mark.skipif(not HAS_JAVA, reason="MetFrag needs Java")
PIPE = next(p for p in spec.PIPELINES if p["id"] == "lipid_fragments")
DOPG = r"CCCCCCCC/C=C\CCCCCCCC(=O)OC[C@H](COP(=O)(O)OCC(O)CO)OC(=O)CCCCCCC/C=C\CCCCCCCC"     # PG 18:1(9Z)/18:1(9Z)
MS2 = {"source": "Paste", "value": spec.PG_36_2_MS2}


@pytest.fixture(autouse=True)
def clean_jobs():
    app_module._jobs.clear()
    yield
    app_module._jobs.clear()


def form(lipid="PG 18:1/18:1", mode="Lipid name", mz="773.5359", ion="Negative", adduct="Auto", **over):
    return {"lipid": {"mode": mode, "value": lipid}, "precursor": {"precursor_mz": mz, "ion_mode": ion, "adduct": adduct}, "ms2": MS2, **over}


def wait_done(job_id, timeout=120):
    t0 = time.time()
    while time.time() - t0 < timeout:
        body = client.get(f"/api/pipelines/jobs/{job_id}").json()
        if body["status"] not in ("running", "queued"):
            return body
        time.sleep(0.2)
    raise AssertionError("the job did not finish")


# ---------------------------------------------------------------- spec
def test_the_spec_entry():
    assert PIPE["title"] == "Lipid Fragment Explanation" and PIPE["one_liner"].startswith("Lipid name or structure + MS2 spectrum →")
    assert [(s["id"], s["title"]) for s in PIPE["stages"]] == [(1, "Lipid name"), (2, "Structure"), (3, "Fragment explanation")]
    assert lf.STEP_TITLES == {1: "Lipid name", 2: "Structure", 3: "Fragment explanation"}
    fields = {f["id"]: f for f in PIPE["inputs"]}
    lipid = fields["lipid"]
    assert lipid["type"] == "structure" and lipid["modes"] == ["Lipid name", "Draw", "SMILES / InChI"] and lipid["required"]
    assert lipid["network_modes"] == [], "a lipid name is read locally: nothing goes online"
    assert fields["tree_depth"]["value"] == 3 and (fields["tree_depth"]["min"], fields["tree_depth"]["max"]) == (1, 4)
    assert fields["precursor"]["adducts"] == spec.METFRAG_ADDUCTS and fields["precursor"]["header_fallback"]
    assert fields["ms2"]["required"] and not fields["precursor"].get("required")
    assert "network" not in PIPE and PIPE["based_on"] == ["LIPID+", "MetFrag", "LipidMatch", "RDKit"]
    assert [(e["label"], e["values"]["lipid"]["value"]) for e in PIPE["examples"]] == [("PG 18:1/18:1", "PG 18:1/18:1")]


# ---------------------------------------------------------------- form
def test_a_name_is_read_and_the_numbers_default():
    q = lf.parse_inputs(form())
    assert (q.name, q.smiles, q.mode, q.lipid["L2"]) == ("PG 18:1/18:1", "", "Lipid name", "PG 18:1_18:1")
    assert (q.precursor_mz, q.positive, q.adduct, q.depth, q.tol_abs, q.tol_ppm) == (773.5359, False, None, 3, 0.002, 10.0)
    assert len(q.peaks) == 13 and q.warnings == []


def test_a_smiles_or_a_drawing_gives_a_structure_and_no_name():
    for mode in ("SMILES / InChI", "Draw"):
        q = lf.parse_inputs(form(DOPG, mode))
        assert (q.smiles, q.lipid, q.name, q.mode) == (DOPG, None, "", mode)


def test_the_header_precursor_is_used_when_the_field_is_blank():
    q = lf.parse_inputs(form(mz="", ms2={"source": "Paste", "value": "BEGIN IONS\nPEPMASS=773.5359\n281.2471 100\n152.9962 20\nEND IONS"}))
    assert q.precursor_mz == 773.5359 and q.warnings == ["Precursor m/z 773.5359 is read from the spectrum."]
    assert "PEPMASS" not in q.ms2["value"] and q.ms2["source"] == "Paste"


@pytest.mark.parametrize("bad, message", [
    (form(""), "Lipid is required"),
    (form("POPC"), "Common names are not supported"),
    (form("PC 16:0/18:1", adduct="[M+H]+"), "does not match the ion mode"),
    (form("PC 16:0/18:1", ion="Positive", adduct="[M+2H]2+"), "MetFrag does not support"),
    (form("C1CC", "SMILES / InChI"), "invalid SMILES"),
    (form(lipid=None, mode="Name / ID / Formula"), "unknown input mode"),
    (form(tree_depth=7), "at most 4"),
    ({**form(), "ms2": {"source": "Paste", "value": ""}}, "no valid peaks")])
def test_a_bad_form_is_an_input_error(bad, message):
    with pytest.raises(InputError, match=message):
        lf.parse_inputs(bad)


def test_a_bad_form_is_a_400_and_starts_no_job():
    r = client.post("/api/pipelines/lipid_fragments/run", json=form("POPC"))
    assert r.status_code == 400 and "Use a shorthand" in r.json()["detail"] and not app_module._jobs


# ---------------------------------------------------------------- Auto adduct
def test_auto_picks_the_adduct_that_fits_the_precursor():
    pc = "CCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCC/C=C\\CCCCCCCC"           # PC 16:0/18:1
    assert lf.pick_adduct(pc, True, 760.5851) == ("[M+H]+", None)
    assert lf.pick_adduct(pc, True, 782.5670) == ("[M+Na]+", None)
    assert lf.pick_adduct(pc, False, 804.5760) == ("[M+HCOO]-", None)
    assert lf.pick_adduct(pc, False, 818.5917) == ("[M+CH3COO]-", None)
    assert lf.pick_adduct(pc, True, None) == ("[M+H]+", None) and lf.pick_adduct(pc, False, None) == ("[M-H]-", None)
    adduct, note = lf.pick_adduct(pc, True, 700.1)
    assert adduct == "[M+H]+" and "fits none of the positive adducts" in note and "760.5851" in note


def test_auto_adduct_matches_common_adducts_and_excludes_uncommon_ones():
    from mzdesk.api.runners import lipid as lipid_page
    from mzdesk.lipid import fragment_rules as fr
    from mzdesk.ms2 import metfrag_engine as mf

    assert lf.AUTO_ADDUCTS == {
        "[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+", "[M+H-H2O]+",
        "[M-H]-", "[M+Cl]-", "[M+HCOO]-", "[M+CH3COO]-", "[M-CH3]-",
    }
    manual_only = ("[M]+", "[M+H-2H2O]+", "[M+C3H10N]+", "[M+2Na-H]+", "[M+Na-2H]-")
    assert set(mf.ADDUCTS) - lf.AUTO_ADDUCTS == set(manual_only)

    def _smi(name):
        ill, *_ = lipid_page.illustrate(lipid_page.read_name(name), name)
        return ill.smiles

    # Common adducts [M+H-H2O]+, [M-CH3]-, and [M+K]+ are picked in Auto mode (both structure & no-structure)
    for name in ("Cer 18:1;O2/16:0", "DG 18:1_18:2"):
        lip, smi = lipid_page.read_name(name), _smi(name)
        mz_h2o = mf.precursor_info(smi, "[M+H-H2O]+")["theo_mz"]
        assert lf.pick_adduct(smi, True, mz_h2o) == ("[M+H-H2O]+", None)
        assert lf.pick_adduct_no_structure(lip, True, mz_h2o) == ("[M+H-H2O]+", None)
    assert lf.pick_adduct(spec.CHOLESTEROL, True, 369.3516) == ("[M+H-H2O]+", None)
    assert lf.pick_adduct_no_structure(lipid_page.read_name("ST 27:1;O"), True, 369.3516) == ("[M+H-H2O]+", None)

    for name in ("PC 16:0/18:1", "LPC 16:0", "SM d18:1/16:0"):
        lip, smi = lipid_page.read_name(name), _smi(name)
        mz_ch3 = mf.precursor_info(smi, "[M-CH3]-")["theo_mz"]
        assert lf.pick_adduct(smi, False, mz_ch3) == ("[M-CH3]-", None)
        assert lf.pick_adduct_no_structure(lip, False, mz_ch3) == ("[M-CH3]-", None)
        mz_k = mf.precursor_info(smi, "[M+K]+")["theo_mz"]
        assert lf.pick_adduct(smi, True, mz_k) == ("[M+K]+", None)
        assert lf.pick_adduct_no_structure(lip, True, mz_k) == ("[M+K]+", None)

    # Uncommon adducts & [M]+ are NEVER auto-picked: Auto falls back to [M+H]+ / [M-H]- with a manual-selection note
    cer_lip, cer_smi = lipid_page.read_name("Cer 18:1;O2/16:0"), _smi("Cer 18:1;O2/16:0")
    for add_name in manual_only:
        pos = mf.ADDUCTS[add_name]["positive"]
        expected_default = "[M+H]+" if pos else "[M-H]-"
        theo = mf.precursor_info(cer_smi, add_name)["theo_mz"]
        got_smi, note_smi = lf.pick_adduct(cer_smi, pos, theo)
        assert got_smi == expected_default and note_smi and "Choose the adduct" in note_smi, add_name
        got_ns, note_ns = lf.pick_adduct_no_structure(cer_lip, pos, fr.theoretical_precursor_mz(cer_lip, add_name))
        assert got_ns == expected_default and note_ns and "Choose the adduct" in note_ns, add_name


def test_pick_adduct_skips_impossible_subtractive_adduct_on_oxygen_free_structure():
    from mzdesk.ms2 import metfrag_engine as mf

    # Octane (C8H18) cannot form [M+H-H2O]+, so pick_adduct must skip it instead of bailing early
    na_mz = mf.precursor_info("CCCCCCCC", "[M+Na]+")["theo_mz"]
    k_mz = mf.precursor_info("CCCCCCCC", "[M+K]+")["theo_mz"]
    assert lf.pick_adduct("CCCCCCCC", True, na_mz) == ("[M+Na]+", None)
    assert lf.pick_adduct("CCCCCCCC", True, k_mz) == ("[M+K]+", None)
    # Invalid / unneutralizable structure still returns default without note (Fragment Explanation reports it)
    assert lf.pick_adduct("C[N+](C)(C)CCO", True, 104.1070) == ("[M+H]+", None)


def test_blank_precursor_resolve_adduct_keeps_parent_adducts_and_scans_k():
    from mzdesk.api.runners import lipid as lipid_page
    from mzdesk.lipid import fragment_rules as fr

    # PC [M+HCOO]- spectrum with absent parent peak and strong [M-CH3]- fragment must NOT misclassify as [M-CH3]-
    pc_lip = lipid_page.read_name("PC 16:0/18:1")
    pc_ill, *_ = lipid_page.illustrate(pc_lip, "PC 16:0/18:1")
    m_ch3 = fr.theoretical_precursor_mz(pc_lip, "[M-CH3]-")
    q_pc = lf.parse_inputs(form("PC 16:0/18:1", ion="Negative", mz="", ms2={"source": "Paste", "value": f"168.0431 30\n255.2330 90\n281.2486 100\n{m_ch3:.4f} 80"}))
    assert lf._resolve_adduct(q_pc, pc_ill.smiles) == ("[M+HCOO]-", None)

    # Positive TG blank precursor scans [M+K]+ when present
    tg_lip = lipid_page.read_name("TG 16:0_18:1_18:2")
    tg_ill, *_ = lipid_page.illustrate(tg_lip, "TG 16:0_18:1_18:2")
    tg_k = fr.theoretical_precursor_mz(tg_lip, "[M+K]+")
    q_tg_k = lf.parse_inputs(form("TG 16:0_18:1_18:2", ion="Positive", mz="", ms2={"source": "Paste", "value": f"577.5190 50\n{tg_k:.4f} 80"}))
    assert lf._resolve_adduct(q_tg_k, tg_ill.smiles) == ("[M+K]+", None)

    # Positive DG blank precursor with absent parent and strong [M+H-H2O]+ fragment must NOT misclassify as [M+H-H2O]+
    dg_lip = lipid_page.read_name("DG 18:1_18:2")
    dg_ill, *_ = lipid_page.illustrate(dg_lip, "DG 18:1_18:2")
    dg_h2o = fr.theoretical_precursor_mz(dg_lip, "[M+H-H2O]+")
    q_dg = lf.parse_inputs(form("DG 18:1_18:2", ion="Positive", mz="", ms2={"source": "Paste", "value": f"339.2894 50\n{dg_h2o:.4f} 100"}))
    assert lf._resolve_adduct(q_dg, dg_ill.smiles) == ("[M+H]+", None)


def test_parse_inputs_accepts_all_15_adducts_and_rule_only_runs_them():
    from mzdesk.api.runners import lipid as lipid_page
    from mzdesk.lipid import fragment_rules as fr
    from mzdesk.ms2 import metfrag_engine as mf

    assert len(mf.ADDUCTS) == 15
    for adduct, add in mf.ADDUCTS.items():
        ion = "Positive" if add["positive"] else "Negative"
        q = lf.parse_inputs(form("PC 16:0/18:1", ion=ion, mz="", adduct=adduct))
        assert q.adduct == adduct and q.positive is add["positive"]

    # Rule-only (no 2D template) Cer-Hex4 works cleanly with Auto and manual selection of [M+K]+ and all 6 new adducts
    c4 = lipid_page.read_name("Cer-Hex4 18:1;O2/24:1")
    for adduct in ("[M+H]+", "[M+K]+", "[M+H-H2O]+", "[M+H-2H2O]+", "[M+C3H10N]+", "[M+2Na-H]+", "[M-CH3]-", "[M+Na-2H]-"):
        pos = mf.ADDUCTS[adduct]["positive"]
        prec = fr.theoretical_precursor_mz(c4, adduct)
        peaks = f"264.2686 100\n{prec:.4f} 80" if pos else f"{prec:.4f} 100"
        r = lf.run_query(lf.parse_inputs(form("Cer-Hex4 18:1;O2/24:1", ion="Positive" if pos else "Negative", mz=f"{prec:.4f}", adduct=adduct, ms2={"source": "Paste", "value": peaks})))
        assert [s["status"] for s in r["steps"]] == ["done", "skipped", "done"] and r["warnings"] == []
        assert dict(r["answer"]["facts"])["Adduct"] == adduct

    # Cholesterol (ST 27:1;O) now has a 2D structure template too; Auto picks [M+H-H2O]+ seamlessly
    st_ms2 = "147.1168 70\n161.1325 60\n369.3516 100"
    r_st = lf.run_query(lf.parse_inputs(form("ST 27:1;O", ion="Positive", mz="369.3516", ms2={"source": "Paste", "value": st_ms2})))
    assert dict(r_st["answer"]["facts"])["Adduct"] == "[M+H-H2O]+ (Auto)"
    assert r_st["steps"][0]["status"] == "done" and r_st["steps"][1]["status"] == "done"


# ---------------------------------------------------------------- steps
def test_names_come_from_the_lipid_short_name_page():
    q = lf.parse_inputs(form())
    status, note, blocks, got = lf.step_names(q)
    page = run_lipid_short_name({"name": "PG 18:1/18:1"})["outputs"]
    assert status == "done" and note == "LIPID+ PG 36:2 · PG 18:1_18:1"
    assert got["cards"]["lipid_plus"] == page["lipid_plus"] and got["cards"]["lipid_maps"] == page["lipid_maps"]
    assert [b["id"] for b in blocks] == ["lipid_plus", "lipid_maps"] and blocks[0]["title"] == "LIPID+"


def test_the_structure_of_a_name_is_the_illustration_and_says_what_is_assumed():
    status, note, blocks, got = lf.step_structure(lf.parse_inputs(form("PG 36:2")))
    assert status == "done" and got["illustrative"] and "<svg" in got["svg"]
    assert got["assumptions"][:2] == ["Chains split by the default rule", "C=C positions assumed"]
    assert note.startswith("C42H79O10P, illustrative: chains split by the default rule; C=C positions assumed")
    assert blocks[0]["label"] == "Illustrative structure" and blocks[0]["id"] == "structure"
    assert [it["key"] for it in blocks[0]["data"]["legend"]] == ["db", "split"]
    assert blocks[0]["help"] == ["One structure that fits the name, built from templates.", "Shaded parts are assumed: the name does not give them."]


def test_structure_block_legend_and_no_legend_cases():
    _, _, blocks_all, _ = lf.step_structure(lf.parse_inputs(form("PC 34:1;O")))
    assert [it["key"] for it in blocks_all[0]["data"]["legend"]] == ["db", "fg", "split", "sn"]
    _, _, blocks_none, _ = lf.step_structure(lf.parse_inputs(form("PC 16:0_16:0")))
    assert "legend" not in blocks_none[0]["data"]


def test_a_structure_is_drawn_as_given():
    status, note, blocks, got = lf.step_structure(lf.parse_inputs(form(DOPG, "SMILES / InChI")))
    assert (status, note, got["smiles"], got["illustrative"], got["assumptions"]) == ("done", "Structure as given.", DOPG, False, [])
    assert blocks[0]["label"] == "Structure" and "help" not in blocks[0] and "legend" not in blocks[0]["data"]


def test_a_class_without_a_template_or_rules_keeps_its_names_and_skips_the_rest(monkeypatch):
    from mzdesk.lipid import fragment_rules as fr

    monkeypatch.setattr(fr, "has_rules", lambda _lip: False)
    q = lf.parse_inputs(form("Cer-Hex4 18:1;O2/24:1", ion="Positive", mz=""))
    r = lf.run_query(q)
    assert [s["status"] for s in r["steps"]] == ["done", "skipped", "skipped"]
    assert "No illustrative structure for this lipid class" in r["steps"][1]["note"] and "SMILES" in r["steps"][1]["note"]
    assert r["answer"]["statement"].startswith("Cer-Hex4 18:1;O2/24:1 has no illustrative structure") and "draw it" in r["answer"]["statement"]
    assert [b["id"] for b in r["blocks"]][:2] == ["lipid_plus", "lipid_maps"] and "structure" not in {b["id"] for b in r["blocks"]}
    assert r["warnings"] == []


def test_a_class_without_a_template_still_runs_rules_when_supported():
    from mzdesk.api.runners import lipid as lipid_page
    from mzdesk.lipid import fragment_rules as fr

    c4 = lipid_page.read_name("Cer-Hex4 18:1;O2/24:1")
    prec = fr.theoretical_precursor_mz(c4, "[M+H]+")
    c4_ms2 = f"264.2686 100\n282.2791 40\n{prec:.4f} 60"
    q = lf.parse_inputs(form("Cer-Hex4 18:1;O2/24:1", ion="Positive", mz=f"{prec:.4f}", ms2={"source": "Paste", "value": c4_ms2}))
    r = lf.run_query(q)
    assert [s["status"] for s in r["steps"]] == ["done", "skipped", "done"]
    assert "No illustrative structure for this lipid class" in r["steps"][1]["note"]
    assert r["answer"]["statement"] == "Cer-Hex4 18:1;O2/24:1 has no illustrative structure; lipid fragment rules explain 3 of 3 peaks (100.0 % of the intensity)."
    facts = dict(r["answer"]["facts"])
    assert facts["Adduct"] == "[M+H]+ (Auto)" and facts["Method"] == "Lipid fragment rules" and "Tree depth" not in facts
    blocks = {b["id"]: b for b in r["blocks"]}
    assert "structure" not in blocks and {"summary", "spectrum", "peaks"}.issubset(blocks)
    assert blocks["summary"]["data"]["values"]["Explained peaks"] == "3 / 3"
    assert blocks["summary"]["data"]["values"]["Input tail fragments"]["value"] == "2"
    rows = {row[0]: row for row in blocks["peaks"]["data"]["rows"]}
    assert "Tail d18:1" in rows["264.2686"][2]["text"] and rows["264.2686"][2]["modal"]["clickable"] is True
    assert "Tail d18:1" in rows["282.2791"][2]["text"]
    assert rows[f"{prec:.4f}"][2] == "Precursor ion"
    assert r["warnings"] == []


def fake_fragments(monkeypatch):
    """Step 3 without MetFrag: only the names, the structure and the answer text are under test."""
    got = {"adduct": "[M-H]-", "auto": True, "values": {"Explained peaks": "4 / 13", "Explained intensity": "91.6"}, "warnings": [], "blocks": []}
    monkeypatch.setattr(lf, "step_fragments", lambda q, smiles: ("done", "fake", [], got))


def run_blocks(monkeypatch, name):
    fake_fragments(monkeypatch)
    r = lf.run_query(lf.parse_inputs(form(name)))
    return r, {b["id"]: b for b in r["blocks"]}


def test_the_assumptions_are_shown_not_folded_and_say_which_chain_is_where(monkeypatch):
    r, blocks = run_blocks(monkeypatch, "PC 18:2_18:0")
    assert blocks["assumptions"]["data"]["items"] == ["C=C positions assumed", "sn positions assumed: sn-1 18:0, sn-2 18:2"]
    assert not blocks["assumptions"].get("collapsed")
    assert r["answer"]["level"] == "Assumed parts"
    assert r["answer"]["level_label"] == "Assumed: C=C positions; sn positions (sn-1 18:0, sn-2 18:2). Shaded parts of the structure are assumed."


def test_the_new_drawing_notes_keep_the_answer_specific(monkeypatch):
    """The free OH of a DG ('_'), the chain arrangement of a CL ('/') and the P- chain of PE-P with two chains are named by the label;
    the P- chain note adds nothing to it, because those chains are shaded as split and the label already says so."""
    r, blocks = run_blocks(monkeypatch, "DG 16:0_16:0")
    assert blocks["assumptions"]["data"]["items"] == ["sn positions assumed: sn-1 16:0, sn-2 16:0"]
    assert r["answer"]["level_label"] == "Assumed: sn positions (sn-1 16:0, sn-2 16:0). Shaded parts of the structure are assumed."
    r, blocks = run_blocks(monkeypatch, "CL 14:0/18:0/18:0/18:0")
    assert r["answer"]["level_label"] == "Assumed: sn positions (sn-1 14:0, sn-2 18:0, sn-1' 18:0, sn-2' 18:0). Shaded parts of the structure are assumed."
    r, blocks = run_blocks(monkeypatch, "PE-P 18:0_20:4")
    assert blocks["assumptions"]["data"]["items"] == ["Chains split by the default rule", "C=C positions assumed",
                                                     "Ether chain assumed: chains split from the total by the default rule"]
    assert r["answer"]["level_label"] == "Assumed: chain split; C=C positions. Shaded parts of the structure are assumed."


def test_the_assumed_label_follows_the_real_assumptions():
    assert lf.assumed_label(["Chains split by the default rule", "C=C positions assumed", "sn positions assumed: sn-1 16:0, sn-2 18:1"]) == \
        "Assumed: chain split; C=C positions; sn positions (sn-1 16:0, sn-2 18:1). Shaded parts of the structure are assumed."
    assert lf.assumed_label(["Group positions assumed", "Untyped O drawn as OH"]) == "Assumed: group positions. Shaded parts of the structure are assumed."
    assert lf.assumed_label(["Inositol drawn without stereochemistry"]) == "The name does not give every detail; the shaded parts of the structure are assumed."


def test_the_assumed_label_names_the_position_notes():
    """The notes about positions written in the name keep the answer specific (not the generic sentence)."""
    from mzdesk.lipid import structure as ls

    assert lf.assumed_label([ls.GEOMETRY_Z]) == "Assumed: C=C geometry."                    # nothing is shaded: no sentence about shading
    assert lf.assumed_label([ls.GEOMETRY_ANY]) == "Assumed: C=C geometry."
    assert lf.assumed_label(["C=C positions assumed", ls.POSITIONS_NOT_USED_FOR + "18:1(20Z)"]) == \
        "Assumed: C=C positions; positions for 18:1(20Z). Shaded parts of the structure are assumed."
    ill = ls.illustrate("FA 18:2(9,12)")                                                    # the real notes of a drawing
    assert lf.assumed_label(ill.assumptions) == "Assumed: C=C geometry."


def test_the_assumed_label_names_the_head_group_choices_of_the_added_classes():
    assert lf.assumed_label(["C=C positions assumed", "Hexuronic acid drawn as α-glucuronic acid", "sn positions assumed: sn-1 16:0, sn-2 18:2"]) == \
        "Assumed: C=C positions; sn positions (sn-1 16:0, sn-2 18:2); hexuronic acid drawn as α-glucuronic acid. Shaded parts of the structure are assumed."
    assert lf.assumed_label(["Hexose drawn as β-galactose (MGDG)"]) == "Assumed: hexose drawn as β-galactose (MGDG)."            # nothing is shaded: no sentence about shading
    assert lf.assumed_label(["Inositol drawn without stereochemistry", "Phosphate position assumed: 4-"]) == "Assumed: phosphate position assumed: 4-."


# A made-up GlcADG 16:0_18:2 [M-H]- MS2 (theoretical masses of the head, the two fatty acid anions, the two fatty acid losses and the precursor; not a measured spectrum)
GLCADG_MS2 = ("150.0412 3\n175.02481 15\n193.03538 8\n255.23295 60\n279.23295 100\n300.1033 2\n487.29126 6\n511.29126 4\n767.53149 25")


@needs_java
def test_an_added_class_is_explained_end_to_end_glcadg():
    r = lf.run_query(lf.parse_inputs(form("GlcADG 16:0_18:2", mz="767.5315", **{"ms2": {"source": "Paste", "value": GLCADG_MS2}})))
    assert [s["status"] for s in r["steps"]] == ["done", "done", "done"]
    assert r["answer"]["statement"] == "The illustrative structure of GlcADG 16:0_18:2 explains 7 of 9 peaks (97.8 % of the intensity)."
    assert r["answer"]["level"] == "Assumed parts"
    assert r["answer"]["level_label"] == ("Assumed: C=C positions; sn positions (sn-1 16:0, sn-2 18:2); hexuronic acid drawn as α-glucuronic acid. "
                                          "Shaded parts of the structure are assumed.")
    assert dict(r["answer"]["facts"])["Formula"] == "C43H76O11" and dict(r["answer"]["facts"])["Adduct"] == "[M-H]- (Auto)"
    blocks = {b["id"]: b for b in r["blocks"]}
    assert blocks["assumptions"]["data"]["items"] == ["C=C positions assumed", "Hexuronic acid drawn as α-glucuronic acid", "sn positions assumed: sn-1 16:0, sn-2 18:2"]
    explained = {row[0]: row[2] for row in blocks["peaks"]["data"]["rows"]}
    assert all(isinstance(explained[mz], dict) and "MetFrag" in explained[mz]["text"] and "modal" in explained[mz]
               for mz in ("175.0248", "193.0354", "255.2329", "279.2330", "487.2913", "511.2913"))
    assert "Diagnostic: GlcA-H2O" in explained["175.0248"]["text"] and "Diagnostic: GlcA" in explained["193.0354"]["text"]
    assert "Tail 16:0" in explained["255.2329"]["text"] and "Tail 18:2" in explained["279.2330"]["text"]
    assert "Tail 16:0" in explained["487.2913"]["text"] and "Tail 18:2" in explained["511.2913"]["text"]
    assert explained["767.5315"] == "Precursor ion" and explained["150.0412"] == explained["300.1033"] == "Not explained"


def test_a_slash_order_gives_no_sn_assumption_and_the_structural_species_shows_in_the_cards(monkeypatch):
    r, blocks = run_blocks(monkeypatch, "PC 18:1/16:0")
    assert blocks["lipid_maps"]["data"]["values"] == {"Species": "PC 34:1", "Molecular species": "PC 16:0_18:1", "Structural species": "PC 18:1/16:0"}
    assert [i["label"] for i in blocks["lipid_maps"]["items"]] == ["Species", "Molecular species", "Structural species"]
    assert blocks["assumptions"]["data"]["items"] == ["C=C positions assumed"]
    assert r["answer"]["level_label"] == "Assumed: C=C positions. Shaded parts of the structure are assumed."
    _, blocks = run_blocks(monkeypatch, "PC 18:2_18:0")
    assert "Structural species" not in blocks["lipid_maps"]["data"]["values"]


# ---------------------------------------------------------------- whole runs (MetFrag)
@needs_java
def test_a_name_runs_end_to_end():
    r = lf.run_query(lf.parse_inputs(form()))
    assert [s["status"] for s in r["steps"]] == ["done", "done", "done"]
    assert r["answer"]["statement"] == (
        "The illustrative structure of PG 18:1/18:1 explains 4 of 13 peaks (91.6 % of the intensity); "
        "1 additional peak matches other class tail chains (18:0)."
    )
    assert r["answer"]["level"] == "Assumed parts"
    assert dict(r["answer"]["facts"]) == {
        "Lipid": "PG 18:1/18:1", "Formula": "C42H79O10P", "Adduct": "[M-H]- (Auto)",
        "Tree depth": "3", "Other class tails": "1 (18:0)",
    }
    assert [b["id"] for b in r["blocks"]] == ["lipid_plus", "lipid_maps", "structure", "summary", "spectrum", "peaks", "assumptions"]
    blocks = {b["id"]: b for b in r["blocks"]}
    summary_vals = blocks["summary"]["data"]["values"]
    assert summary_vals["Explained peaks"] == "4 / 13" and blocks["summary"]["title"] == "Fragment explanation"
    assert summary_vals["Diagnostic ions"]["value"] == "1" and "G3P-H2O" in summary_vals["Diagnostic ions"]["note"]
    assert summary_vals["Input tail fragments"]["value"] == "2" and "18:1" in summary_vals["Input tail fragments"]["note"]
    assert summary_vals["Other class tails"]["value"] == "1" and "18:0" in summary_vals["Other class tails"]["note"]
    assert len(blocks["peaks"]["columns"]) == 8                                          # table columns stay unchanged
    rows = blocks["peaks"]["data"]["rows"]
    assert len(rows) == 13 and all(len(row) == 8 for row in rows)
    by_mz = {row[0]: row for row in rows}
    assert "Diagnostic: G3P-H2O" in by_mz["152.9962"][2]["text"] and "<svg" in by_mz["152.9962"][7]["svg"]
    assert "Tail 18:1" in by_mz["281.2471"][2]["text"] and by_mz["281.2471"][7]["modal"]["role"] == "tail_input"
    assert "Tail 18:0 (other)" in by_mz["283.2620"][2]["text"] and by_mz["283.2620"][2]["modal"]["role"] == "tail_other"
    assert by_mz["283.2620"][7] == ""                                                    # rule-only other tail has no MetFrag structure
    spec_data = blocks["spectrum"]["data"]
    assert spec_data["plotly"] and spec_data["plotly"]["layout"]["showlegend"] is True
    cards_by_mz = {f"{c['mz']:.4f}": c for c in spec_data["peaks"]}
    assert cards_by_mz["152.9962"]["role"] == "diagnostic" and cards_by_mz["152.9962"]["force_label"] is True
    assert cards_by_mz["281.2471"]["role"] == "tail_input" and "<svg" in cards_by_mz["281.2471"]["svg"]
    assert cards_by_mz["283.2620"]["role"] == "tail_other" and cards_by_mz["283.2620"]["on"] is False and cards_by_mz["283.2620"]["clickable"] is True
    assert blocks["lipid_plus"]["data"]["values"] == {"L1": "PG 36:2", "L2": "PG 18:1_18:1", "L3": "PG 18:1_18:1"}
    assert r["warnings"] == []


@needs_java
def test_a_smiles_runs_with_dash_names_and_the_same_explanation():
    r = lf.run_query(lf.parse_inputs(form(DOPG, "SMILES / InChI")))
    assert [s["status"] for s in r["steps"]] == ["skipped", "done", "done"] and r["steps"][0]["note"] == lf.NO_NAME_HELP
    assert r["answer"]["statement"] == "The structure explains 4 of 13 peaks (91.6 % of the intensity)." and r["answer"]["level"] is None
    plus = {b["id"]: b for b in r["blocks"]}["lipid_plus"]["data"]["values"]
    assert set(plus) == {"L1", "L2", "L3"} and all(v == {"value": "—", "help": lf.NO_NAME_HELP} for v in plus.values())


@needs_java
def test_a_far_precursor_falls_back_with_one_warning():
    r = lf.run_query(lf.parse_inputs(form(mz="700.1")))
    assert len(r["warnings"]) == 1 and "fits none of the negative adducts" in r["warnings"][0]


@needs_java
def test_the_job_api_runs_the_workflow():
    r = client.post("/api/pipelines/lipid_fragments/run", json=form(tree_depth=2))
    assert r.status_code == 200
    body = wait_done(r.json()["job_id"])
    assert body["status"] == "done" and body["error"] is None
    result = body["result"]
    assert result["pipeline"] == "lipid_fragments" and [s["status"] for s in result["steps"]] == ["done", "done", "done"]
    assert ("Tree depth", "2") in [tuple(f) for f in result["answer"]["facts"]]
    assert body["steps"][2]["blocks"][0]["id"] == "summary"                              # a step's blocks reach the job while it runs


@needs_java
def test_positive_tg_nh4_blank_precursor_and_pc_na_end_to_end():
    # TG 16:0_18:1_18:2 with blank precursor: Positive Auto scan detects [M+NH4]+ and dual-pass annotates [M+H]+ (857.7593)
    tg_ms2 = "239.2369 25\n313.2737 40\n337.2737 42\n339.2894 45\n575.5034 90\n577.5190 85\n601.5190 100\n857.7593 30\n874.7858 80"
    r_tg = lf.run_query(lf.parse_inputs(form("TG 16:0_18:1_18:2", ion="Positive", mz="", ms2={"source": "Paste", "value": tg_ms2})))
    assert [s["status"] for s in r_tg["steps"]] == ["done", "done", "done"]
    assert dict(r_tg["answer"]["facts"])["Adduct"] == "[M+NH4]+ (Auto)"
    tg_blocks = {b["id"]: b for b in r_tg["blocks"]}
    assert tg_blocks["summary"]["data"]["values"]["Explained peaks"] == "9 / 9"
    tg_rows = {row[0]: row for row in tg_blocks["peaks"]["data"]["rows"]}
    assert "Diagnostic: -NH3" in tg_rows["857.7593"][2]["text"] and tg_rows["857.7593"][3] == "C55H101O6"
    assert "<svg" in tg_rows["857.7593"][7]["svg"]

    # PC 16:0_18:1 [M+Na]+: 184.0733 gets exact C5H15NO4P (NOT C9H12O4), and sodiated 146.9818 is preserved
    pc_ms2 = "146.9818 60\n184.0733 40\n577.5191 55\n599.5011 75\n723.4936 100\n782.5670 80"
    r_pc = lf.run_query(lf.parse_inputs(form("PC 16:0_18:1", ion="Positive", mz="782.5670", ms2={"source": "Paste", "value": pc_ms2})))
    assert dict(r_pc["answer"]["facts"])["Adduct"] == "[M+Na]+ (Auto)"
    pc_blocks = {b["id"]: b for b in r_pc["blocks"]}
    assert pc_blocks["summary"]["data"]["values"]["Explained peaks"] == "6 / 6"
    pc_rows = {row[0]: row for row in pc_blocks["peaks"]["data"]["rows"]}
    assert "Diagnostic: PC head" in pc_rows["184.0733"][2]["text"] and pc_rows["184.0733"][3] == "C5H15NO4P"
    assert "<svg" in pc_rows["184.0733"][7]["svg"]
    assert "Diagnostic: PC+Na head" in pc_rows["146.9818"][2]["text"] and pc_rows["146.9818"][3] == "C2H5NaO4P"


@needs_java
def test_expanded_adducts_end_to_end_rules_metfrag_and_warnings():
    from mzdesk.api.runners import lipid as lipid_page
    from mzdesk.lipid import fragment_rules as fr

    def _run(name, ion, adduct, peaks):
        prec = fr.theoretical_precursor_mz(lipid_page.read_name(name), adduct)
        ms2_val = "\n".join(f"{mz:.4f} {i}" for mz, i in [*peaks, (prec, 80)])
        r = lf.run_query(lf.parse_inputs(form(name, ion=ion, mz=f"{prec:.4f}", adduct=adduct, ms2={"source": "Paste", "value": ms2_val})))
        assert [s["status"] for s in r["steps"]] == ["done", "done", "done"]
        assert dict(r["answer"]["facts"])["Adduct"] == adduct
        blocks = {b["id"]: b for b in r["blocks"]}
        rows = {row[0]: row for row in blocks["peaks"]["data"]["rows"]}
        return r, blocks["summary"]["data"]["values"], rows, prec

    # 1. [M+K]+ (native dual-pass): PC 16:0_18:1 -> protonated 184 + potassiated 163 / -TMA / -FA, zero warnings
    p_k = fr.theoretical_precursor_mz(lipid_page.read_name("PC 16:0_18:1"), "[M+K]+")
    r_k, sum_k, rows_k, _ = _run("PC 16:0_18:1", "Positive", "[M+K]+", [
        (162.9557, 70), (184.0733, 90), (p_k - 59.0735, 100), (p_k - 256.2402, 50),
    ])
    assert r_k["warnings"] == [] and sum_k["Explained peaks"] == "5 / 5"
    assert "Diagnostic: PC+K head" in rows_k["162.9557"][2]["text"] and rows_k["162.9557"][3] == "C2H5KO4P" and "<svg" in rows_k["162.9557"][7]["svg"]
    assert "Diagnostic: PC head" in rows_k["184.0733"][2]["text"] and rows_k["184.0733"][3] == "C5H15NO4P" and "<svg" in rows_k["184.0733"][7]["svg"]
    assert "Tail 16:0" in rows_k[f"{p_k - 256.2402:.4f}"][2]["text"] and "<svg" in rows_k[f"{p_k - 256.2402:.4f}"][7]["svg"]

    # 2. [M+H-H2O]+ (proxy): Cer 18:1;O2/16:0 -> -H2O diagnostic, d18:1 & 16:0 input tails, MetFrag SVGs + proxy warning
    p_h2o = fr.theoretical_precursor_mz(lipid_page.read_name("Cer 18:1;O2/16:0"), "[M+H-H2O]+")
    r_h2o, sum_h2o, rows_h2o, _ = _run("Cer 18:1;O2/16:0", "Positive", "[M+H-H2O]+", [
        (256.2635, 40), (264.2686, 100), (p_h2o - 18.0106, 60),
    ])
    assert any("proxy mode" in w and "H2O" in w for w in r_h2o["warnings"]) and sum_h2o["Explained peaks"] == "4 / 4"
    assert "Tail 16:0" in rows_h2o["256.2635"][2]["text"] and "<svg" in rows_h2o["256.2635"][7]["svg"]
    assert "Tail d18:1" in rows_h2o["264.2686"][2]["text"] and "<svg" in rows_h2o["264.2686"][7]["svg"]
    assert "Diagnostic: -H2O" in rows_h2o[f"{p_h2o - 18.0106:.4f}"][2]["text"] and "<svg" in rows_h2o[f"{p_h2o - 18.0106:.4f}"][7]["svg"]

    # 3. [M-CH3]- (in-silico demethylated proxy): PC 16:0_18:1 -> PC-CH3, GPC-CH3-H2O, FA 16:0 & 18:1 + MetFrag SVGs
    r_ch3, sum_ch3, rows_ch3, _ = _run("PC 16:0_18:1", "Negative", "[M-CH3]-", [
        (168.0431, 60), (224.0693, 50), (255.2330, 95), (281.2486, 100),
    ])
    assert any("demethylated in silico" in w for w in r_ch3["warnings"]) and sum_ch3["Explained peaks"] == "5 / 5"
    assert "Diagnostic: PC-CH3" in rows_ch3["168.0431"][2]["text"] and rows_ch3["168.0431"][3] == "C4H11NO4P" and "<svg" in rows_ch3["168.0431"][7]["svg"]
    assert "Tail 16:0" in rows_ch3["255.2330"][2]["text"] and "Tail 18:1" in rows_ch3["281.2486"][2]["text"]

    # 4. [M+C3H10N]+ (proxy): DG 18:1_18:2 -> rule C3H10N+ (60.0808), MetFrag+rule -C3H9N ([M+H]+), tails 18:1/18:2
    mh_dg = fr.theoretical_precursor_mz(lipid_page.read_name("DG 18:1_18:2"), "[M+H]+")
    r_c3, sum_c3, rows_c3, _ = _run("DG 18:1_18:2", "Positive", "[M+C3H10N]+", [
        (60.0808, 30), (263.2369, 45), (339.2894, 65), (mh_dg, 50),
    ])
    assert any("C3H9N" in w and "proxy mode" in w for w in r_c3["warnings"]) and sum_c3["Explained peaks"] == "5 / 5"
    assert "Diagnostic: C3H10N+" in rows_c3["60.0808"][2]["text"] and rows_c3["60.0808"][7] == ""
    assert "Diagnostic: -C3H9N" in rows_c3[f"{mh_dg:.4f}"][2]["text"] and "<svg" in rows_c3[f"{mh_dg:.4f}"][7]["svg"]
    assert "Tail 18:2" in rows_c3["263.2369"][2]["text"] and "<svg" in rows_c3["263.2369"][7]["svg"]

    # 5. [M+2Na-H]+ (dual-pass proxy): LPC 16:0 -> rule disodiated 246.0480 + MetFrag+rule 146.9818 / 184.0733 / 104.1070
    r_2na, sum_2na, rows_2na, _ = _run("LPC 16:0", "Positive", "[M+2Na-H]+", [
        (104.1070, 50), (146.9818, 55), (184.0733, 90), (246.0480, 40),
    ])
    assert any("disodiated" in w and "proxy mode" in w for w in r_2na["warnings"]) and sum_2na["Explained peaks"] == "5 / 5"
    assert "Diagnostic: PC+H2O+2Na-H" in rows_2na["246.0480"][2]["text"]
    assert "Diagnostic: PC+Na head" in rows_2na["146.9818"][2]["text"] and rows_2na["146.9818"][3] == "C2H5NaO4P" and "<svg" in rows_2na["146.9818"][7]["svg"]
    assert "Diagnostic: PC head" in rows_2na["184.0733"][2]["text"] and rows_2na["184.0733"][3] == "C5H15NO4P" and "<svg" in rows_2na["184.0733"][7]["svg"]

    # 6. [M+H-2H2O]+ (proxy): Cer 18:1;O2/16:0 -> d18:1 LCB tails + MetFrag SVGs + proxy warning
    r_2h2o, sum_2h2o, rows_2h2o, _ = _run("Cer 18:1;O2/16:0", "Positive", "[M+H-2H2O]+", [
        (252.2686, 40), (264.2686, 100),
    ])
    assert any("2H2O" in w and "proxy mode" in w for w in r_2h2o["warnings"]) and sum_2h2o["Explained peaks"] == "3 / 3"
    assert "Tail d18:1" in rows_2h2o["264.2686"][2]["text"] and "<svg" in rows_2h2o["264.2686"][7]["svg"]

    # 7. [M+Na-2H]- (native): FAHFA 16:0/18:0;O -> zero warnings, input tails & sodiated MetFrag ions with SVGs
    r_na2h, sum_na2h, rows_na2h, _ = _run("FAHFA 16:0/18:0;O", "Negative", "[M+Na-2H]-", [
        (255.2330, 90), (277.2149, 25), (299.2592, 100), (321.2411, 35),
    ])
    assert r_na2h["warnings"] == [] and sum_na2h["Explained peaks"] == "5 / 5"
    assert "Tail 16:0" in rows_na2h["255.2330"][2]["text"] and rows_na2h["255.2330"][3] == "C16H31O2" and "<svg" in rows_na2h["255.2330"][7]["svg"]
    assert "Tail 18:0;O" in rows_na2h["299.2592"][2]["text"] and rows_na2h["299.2592"][3] == "C18H35O3" and "<svg" in rows_na2h["299.2592"][7]["svg"]
    assert rows_na2h["277.2149"][3] == "C16H30NaO2" and "<svg" in rows_na2h["277.2149"][7]["svg"]
    assert rows_na2h["321.2411"][3] == "C18H34NaO3" and "<svg" in rows_na2h["321.2411"][7]["svg"]
