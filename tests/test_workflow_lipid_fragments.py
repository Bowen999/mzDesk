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


def test_a_class_without_a_template_or_rules_keeps_its_names_and_skips_the_rest():
    q = lf.parse_inputs(form("SL 18:1", ion="Positive", mz=""))
    r = lf.run_query(q)
    assert [s["status"] for s in r["steps"]] == ["done", "skipped", "skipped"]
    assert "No illustrative structure for this lipid class" in r["steps"][1]["note"] and "SMILES" in r["steps"][1]["note"]
    assert r["answer"]["statement"].startswith("SL 18:1 has no illustrative structure") and "draw it" in r["answer"]["statement"]
    assert [b["id"] for b in r["blocks"]][:2] == ["lipid_plus", "lipid_maps"] and "structure" not in {b["id"] for b in r["blocks"]}
    assert r["warnings"] == []


def test_a_class_without_a_template_still_runs_rules_when_supported():
    shexcer_ms2 = "96.9601 100\n241.0024 35\n365.3425 20\n888.6240 60"
    q = lf.parse_inputs(form("SHexCer d18:1/24:1", ion="Negative", mz="888.6240", ms2={"source": "Paste", "value": shexcer_ms2}))
    r = lf.run_query(q)
    assert [s["status"] for s in r["steps"]] == ["done", "skipped", "done"]
    assert "No illustrative structure for this lipid class" in r["steps"][1]["note"]
    assert r["answer"]["statement"] == "SHexCer d18:1/24:1 has no illustrative structure; lipid fragment rules explain 4 of 4 peaks (100.0 % of the intensity)."
    facts = dict(r["answer"]["facts"])
    assert facts["Adduct"] == "[M-H]- (Auto)" and facts["Method"] == "Lipid fragment rules" and "Tree depth" not in facts
    blocks = {b["id"]: b for b in r["blocks"]}
    assert "structure" not in blocks and {"summary", "spectrum", "peaks"}.issubset(blocks)
    assert blocks["summary"]["data"]["values"]["Explained peaks"] == "4 / 4"
    assert blocks["summary"]["data"]["values"]["Diagnostic ions"]["value"] == "2"
    assert blocks["summary"]["data"]["values"]["Input tail fragments"]["value"] == "1"
    rows = {row[0]: row for row in blocks["peaks"]["data"]["rows"]}
    assert "Diagnostic: HSO4-" in rows["96.9601"][2]["text"] and rows["96.9601"][2]["modal"]["clickable"] is True
    assert "Diagnostic: Hex-SO4" in rows["241.0024"][2]["text"]
    assert "Tail 24:1" in rows["365.3425"][2]["text"]
    assert rows["888.6240"][2] == "Precursor ion"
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
        "2 additional peaks match other class tail chains (18:0, 24:6)."
    )
    assert r["answer"]["level"] == "Assumed parts"
    assert dict(r["answer"]["facts"]) == {
        "Lipid": "PG 18:1/18:1", "Formula": "C42H79O10P", "Adduct": "[M-H]- (Auto)",
        "Tree depth": "3", "Other class tails": "2 (18:0, 24:6)",
    }
    assert [b["id"] for b in r["blocks"]] == ["lipid_plus", "lipid_maps", "structure", "summary", "spectrum", "peaks", "assumptions"]
    blocks = {b["id"]: b for b in r["blocks"]}
    summary_vals = blocks["summary"]["data"]["values"]
    assert summary_vals["Explained peaks"] == "4 / 13" and blocks["summary"]["title"] == "Fragment explanation"
    assert summary_vals["Diagnostic ions"]["value"] == "1" and "G3P-H2O" in summary_vals["Diagnostic ions"]["note"]
    assert summary_vals["Input tail fragments"]["value"] == "2" and "18:1" in summary_vals["Input tail fragments"]["note"]
    assert summary_vals["Other class tails"]["value"] == "2" and "18:0" in summary_vals["Other class tails"]["note"]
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
