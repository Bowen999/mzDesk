"""Tests for the five new Known Methods libraries:
  1. MassBank native AC$CHROMATOGRAPHY (on-demand CC0 / CC BY / CC BY-SA)
  2. US EPA & CDC/NIOSH official analytical methods (bundled US Federal Public Domain)
  3. GC-MS Metabolomics: MoNA FiehnLib + Osaka Univ. FukusakiLab (on-demand CC BY / CC BY-SA)
  4. US FDA CAM / LIB 4422 / PAM I PESTDATA (bundled Public Domain) + OpenFood Zenodo (on-demand CC BY 4.0)
  5. WHO Ph.Int. 13th ed. (opt-in non-commercial CC BY-NC-SA 3.0 IGO; never bundled; unchecked by default)
"""
import json
import re
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from mzdesk.api.app import app
from mzdesk.methods import epa_niosh, fda_food, gcms_methods, known_methods as km, massbank_methods, phint, phint_setup
from mzdesk.spec import MODULES
from mzdesk.workflows import targeted_rules as tr

client = TestClient(app)
REPO = Path(__file__).resolve().parents[1]
FORBIDDEN = re.compile(r"\bMRM\b|\bSRM\b|collision|\bCE\b|transition", re.I)
VALID_TONES = {"jp", "report", "good", "warn", "bad", "neutral"}

CAFFEINE = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"
IBUPROFEN = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"
GLUCOSE = "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"
TOLUENE = "Cc1ccccc1"
PFOS = "O=S(=O)(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
GLYPHOSATE = "O=C(O)CNCP(=O)(O)O"
MELAMINE = "Nc1nc(N)nc(N)n1"
AFLATOXIN_B1 = "COc1cc2c(c3oc(=O)c4c(c13)CCC4=O)[C@@H]1C=CO[C@@H]1O2"
CHLORAMPHENICOL = "O=C(N[C@H](CO)[C@H](O)c1ccc([N+](=O)[O-])cc1)C(Cl)Cl"
DDT_PP = "Clc1ccc(C(c2ccc(Cl)cc2)C(Cl)(Cl)Cl)cc1"
CHOLESTEROL = "CC(C)CCC[C@@H](C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"
METFORMIN = "CN(C)C(=N)NC(=N)N"
DOLUTEGRAVIR = "C[C@@H]1CCO[C@@H]2Cn3cc(C(=O)NCc4ccc(F)cc4F)c(=O)c(O)c3C(=O)N12"
CAPTOPRIL = "C[C@H](CS)C(=O)N1CCC[C@H]1C(=O)O"
O_CYMENE = "Cc1ccccc1C(C)C"

needs_massbank = pytest.mark.skipif(not massbank_methods.installed(), reason=f"MassBank methods not installed ({massbank_methods.SETUP_COMMAND})")
needs_gcms = pytest.mark.skipif(not gcms_methods.installed(), reason=f"GC-MS Metabolomics not installed ({gcms_methods.SETUP_COMMAND})")
needs_openfood = pytest.mark.skipif(not fda_food.food_installed(), reason=f"OpenFood not installed ({fda_food.SETUP_COMMAND})")
needs_phint = pytest.mark.skipif(not phint.installed(), reason=f"WHO Ph.Int. not installed ({phint.SETUP_COMMAND})")


# ---------------------------------------------------------------- licensing & default opt-in isolation
def test_who_phint_is_never_bundled_and_unchecked_by_default():
    known_dir = REPO / "mzdesk" / "data" / "known_methods"
    bundled = sorted(p.name for p in known_dir.iterdir() if p.is_file())
    assert "jp18_methods.jsonl.gz" in bundled
    assert "epa_niosh_methods.jsonl.gz" in bundled
    assert "fda_methods.jsonl.gz" in bundled
    assert not any("phint" in name.lower() or "who" in name.lower() for name in bundled)

    assert km.SOURCE_PHINT in km.SOURCES
    assert km.SOURCE_PHINT not in km.DEFAULT_SOURCES
    mod = next(m for m in MODULES if m["id"] == "known_methods")
    src_field = next(f for f in mod["inputs"] if f["id"] == "sources")
    assert km.SOURCE_PHINT in src_field["options"]
    assert km.SOURCE_PHINT not in src_field["value"]
    assert km.SOURCE_PHINT not in mod["example"]["sources"]


def test_phint_setup_refuses_without_non_commercial_flag(tmp_path):
    with pytest.raises(SystemExit) as exc:
        phint_setup.main(["--out-dir", str(tmp_path / "phint")])
    assert exc.value.code != 0
    assert not phint.installed(tmp_path / "phint")


def test_default_search_excludes_who_phint_even_when_installed():
    res = km.search(DOLUTEGRAVIR)
    assert km.SOURCE_PHINT not in res.searched
    assert all(m.source != "Ph.Int." for m in res.methods)


# ---------------------------------------------------------------- bundled US EPA & NIOSH (always runs)
def test_bundled_epa_niosh_covers_pfas_vocs_and_ppcps(tmp_path):
    assert epa_niosh.installed()
    lib = epa_niosh.load(cache_dir=tmp_path)
    assert lib is not None and len(lib.records) >= 300 and len(lib.index) >= 1000

    pfos = km.search(PFOS, [km.SOURCE_EPA_NIOSH], epa_dir=tmp_path)
    assert pfos.match == "exact" and len(pfos.exact) >= 4
    labels = {m.label for m in pfos.exact}
    assert any("1633" in x for x in labels) and any("533" in x for x in labels) and any("537.1" in x for x in labels)
    assert all(tr._is_ms(m) for m in pfos.exact)

    tol = km.search(TOLUENE, [km.SOURCE_EPA_NIOSH], epa_dir=tmp_path)
    assert tol.match == "exact" and len(tol.exact) >= 6
    assert all(tr.column_class(m.column) == "GC" for m in tol.exact)
    assert any("8260" in m.label for m in tol.exact)

    met = km.search(METFORMIN, [km.SOURCE_EPA_NIOSH], epa_dir=tmp_path)
    assert met.match == "exact" and any(tr.column_class(m.column) == "HILIC" for m in met.exact)

    caf = km.search(CAFFEINE, [km.SOURCE_EPA_NIOSH], epa_dir=tmp_path)
    assert caf.match == "exact" and any("1694" in m.label for m in caf.exact)


# ---------------------------------------------------------------- bundled US FDA (always runs)
def test_bundled_fda_works_offline_without_openfood(tmp_path):
    assert fda_food.DATA_FILE.is_file()
    empty_food = tmp_path / "no_openfood"

    gly = km.search(GLYPHOSATE, [km.SOURCE_FDA_FOOD], fda_dir=tmp_path, food_path=empty_food)
    assert gly.match == "exact" and any("C-013" in m.label for m in gly.exact)

    mel = km.search(MELAMINE, [km.SOURCE_FDA_FOOD], fda_dir=tmp_path, food_path=empty_food)
    assert mel.match == "exact" and any("4422" in m.label for m in mel.exact)

    afb1 = km.search(AFLATOXIN_B1, [km.SOURCE_FDA_FOOD], fda_dir=tmp_path, food_path=empty_food)
    assert afb1.match == "exact" and any("C-003" in m.label for m in afb1.exact)

    pfos = km.search(PFOS, [km.SOURCE_FDA_FOOD], fda_dir=tmp_path, food_path=empty_food)
    assert pfos.match == "exact" and any("C-010" in m.label for m in pfos.exact)

    ddt = km.search(DDT_PP, [km.SOURCE_FDA_FOOD], fda_dir=tmp_path, food_path=empty_food)
    assert ddt.match == "exact"
    pam = next(m for m in ddt.exact if "PAM" in m.label)
    assert tr.column_class(pam.column) == "GC" and pam.is_lc_rt_min is False
    assert pam.rt and "RRT/c" in pam.rt
    # PAM RRT/c must never trigger LC void-RT warning
    assert not km._is_void_rt(pam)
    assert tr.retention_min(pam) is None


# ---------------------------------------------------------------- graceful degradation when optional indexes are absent
def test_uninstalled_optional_sources_degrade_gracefully(tmp_path, monkeypatch):
    empty = tmp_path / "missing"
    for var in ("MZDESK_REPORT_DIR", "MZDESK_MASSBANK_DIR", "MZDESK_GCMS_DIR", "MZDESK_FOOD_DIR", "MZDESK_PHINT_DIR"):
        monkeypatch.setenv(var, str(empty))
    res = km.search(CAFFEINE, km.SOURCES, jp_dir=tmp_path, epa_dir=tmp_path, fda_dir=tmp_path)
    assert res.match == "exact"
    assert set(res.searched) == {km.SOURCE_JP, km.SOURCE_EPA_NIOSH, km.SOURCE_FDA_FOOD}
    assert set(res.missing_setup) == {km.SOURCE_REPORT, km.SOURCE_MASSBANK, km.SOURCE_GCMS, km.SOURCE_PHINT}
    out = km.page_outputs(res)
    src_card = out["summary"]["values"]["Sources"]
    assert "not installed" in src_card["note"]
    help_text = "\n".join(src_card["help"])
    assert "massbank_setup" in help_text and "gcms_setup" in help_text and "phint_setup" in help_text and "food_setup" in help_text


# ---------------------------------------------------------------- live optional indexes
@needs_massbank
def test_massbank_live_lc_and_gc_methods():
    res = km.search(CAFFEINE, [km.SOURCE_MASSBANK])
    assert res.match == "exact" and len(res.exact) >= 5
    assert all(m.source == "MassBank" and m.badge_tone == "good" and tr._is_ms(m) for m in res.exact)
    gc_hits = [m for m in res.exact if tr.column_class(m.column) == "GC"]
    lc_hits = [m for m in res.exact if tr.column_class(m.column) != "GC"]
    assert lc_hits and all(m.is_lc_rt_min is False for m in gc_hits)


@needs_gcms
def test_gcms_metabolomics_live_derivatized_and_volatile_methods():
    glu = km.search(GLUCOSE, [km.SOURCE_GCMS])
    assert glu.match == "exact" and len(glu.exact) >= 2
    assert all(tr.column_class(m.column) == "GC" and m.is_lc_rt_min is False for m in glu.exact)
    assert all(not km._is_void_rt(m) for m in glu.exact)
    assert any("MeOx + TMS" in m.mobile for m in glu.exact)
    assert any(m.rt and ("FAME" in m.rt or "Kovats" in m.rt) for m in glu.exact)

    cym = km.search(O_CYMENE, [km.SOURCE_GCMS])
    assert cym.match == "exact" and any("underivatized" in m.mobile for m in cym.exact)

    chol = km.search(CHOLESTEROL, [km.SOURCE_GCMS])
    assert chol.match == "exact"


@needs_openfood
def test_openfood_live_quechers_and_mycotoxins():
    afb1 = km.search(AFLATOXIN_B1, [km.SOURCE_FDA_FOOD])
    assert any(m.source == "OpenFood" for m in afb1.exact)
    open_hits = [m for m in afb1.exact if m.source == "OpenFood"]
    assert all(tr._is_ms(m) and km._is_ms_detector(m) for m in open_hits)


@needs_phint
def test_who_phint_live_opt_in_only():
    res = km.search(DOLUTEGRAVIR, [km.SOURCE_PHINT])
    assert res.match == "exact" and res.searched == [km.SOURCE_PHINT]
    assert all(m.source == "Ph.Int." and m.badge_tone == "warn" for m in res.exact)
    assert all(any("non-commercial" in h.lower() for h in m.help) for m in res.exact)
    out = km.page_outputs(res)
    assert any("CC BY-NC-SA 3.0 IGO" in line for line in out["summary"]["values"]["Sources"]["help"])


# ---------------------------------------------------------------- end-to-end API + strict forbidden-word audit
def test_api_default_run_and_zero_forbidden_terms_across_panel():
    panel = [CAFFEINE, IBUPROFEN, GLUCOSE, TOLUENE, PFOS, GLYPHOSATE, AFLATOXIN_B1, DDT_PP, CHOLESTEROL, METFORMIN, DOLUTEGRAVIR, CAPTOPRIL]
    for smi in panel:
        res = km.search(smi, km.SOURCES)
        out = km.page_outputs(res)
        blob = json.dumps(out, ensure_ascii=False)
        assert not FORBIDDEN.search(blob), f"Forbidden term in output for {smi}: {FORBIDDEN.findall(blob)}"
        for m in res.methods:
            assert m.badge_tone in VALID_TONES, f"Invalid badge tone {m.badge_tone!r} on {m.source}"

    # Default API run (no sources passed) uses DEFAULT_SOURCES and never leaks Ph.Int.
    r = client.post("/api/modules/known_methods/run", json={"structure": {"mode": "SMILES / InChI", "value": CAFFEINE}})
    assert r.status_code == 200
    body = r.json()
    assert not FORBIDDEN.search(json.dumps(body, ensure_ascii=False))
    badges = {row["cells"][0]["badge"] for row in body["outputs"]["exact"]["rows"]}
    assert "Ph.Int." not in badges
    assert len(badges) >= 2
