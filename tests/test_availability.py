"""Unit and API tests for the Availability & Prior module (SCScore, local scorers, 4-layer engine, Tier 1-5, and FastAPI runner)."""
import json

import pytest
from fastapi.testclient import TestClient

from mzdesk import spec
from mzdesk.api.app import app
from mzdesk.availability import prior, scores, scscore
from mzdesk.identity import resolve as resolver

client = TestClient(app)

CAFFEINE = spec.CAFFEINE
ASPIRIN = spec.ASPIRIN
QUERCETIN = "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"
METHOXYMUKONAL = "COc1ccc2c(c1)[nH]c1cc(O)c(C=O)cc12"
CLAUSINE_I = "COc1ccc2[nH]c3c(O)cc(C=O)cc3c2c1"
COMP_1A = "COc1c(C=O)cc2c([nH]c3ccccc32)c1O"
PACLITAXEL = (
    "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)"
    "OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C"
)


# ---------------------------------------------------------------- SCScore & local scores
def test_scscore_bundled_weights_and_ranking():
    assert scscore.weights_path().is_file()
    s_eth = scscore.score_smiles("CCO")
    s_ben = scscore.score_smiles("c1ccccc1")
    s_asp = scscore.score_smiles(ASPIRIN)
    s_caf = scscore.score_smiles(CAFFEINE)
    s_tax = scscore.score_smiles(PACLITAXEL)

    assert all(1.0 <= v <= 5.0 for v in (s_eth, s_ben, s_asp, s_caf, s_tax))
    assert s_eth < s_asp < s_caf < s_tax
    assert s_eth == pytest.approx(1.000, abs=0.01)
    assert s_asp == pytest.approx(1.593, abs=0.01)
    assert s_caf == pytest.approx(2.792, abs=0.01)
    assert s_tax == pytest.approx(4.547, abs=0.01)
    assert scscore.score_smiles("") is None
    assert scscore.score_smiles("not-a-smiles") is None


def test_local_scores_and_tautomer_canonicalization():
    loc = scores.compute_local_scores(CAFFEINE)
    assert loc.inchikey == "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
    assert loc.inchikey14 == "RYYVLZVUVIJVGH"
    assert loc.formula == "C8H10N4O2"
    assert loc.scscore == pytest.approx(2.792, abs=0.01)
    assert loc.sa_score is not None and 1.0 <= loc.sa_score <= 3.5
    assert loc.np_score is not None and -5.0 <= loc.np_score <= 5.0
    assert loc.synth_label == "Easy"

    tax = scores.compute_local_scores(PACLITAXEL)
    assert tax.synth_label == "Hard"
    assert tax.np_score is not None and tax.np_score > 1.0

    # Multi-fragment salt strips counterion cleanly with a warning
    salt = scores.compute_local_scores("CC(=O)O.[Na+]")
    assert salt.n_fragments == 2 and any("disconnected" in w.lower() or "salt" in w.lower() or "parts" in w.lower() for w in salt.warnings)


def test_context_normalization_accepts_keys_and_labels():
    assert prior.normalize_context(None) == "general"
    assert prior.normalize_context("") == "general"
    for key, label in prior.CONTEXT_LABELS.items():
        assert prior.normalize_context(key) == key
        assert prior.normalize_context(label) == key
        assert prior.normalize_context(label.lower()) == key
    assert spec.AVAILABILITY_CONTEXTS == prior.CONTEXT_OPTIONS
    with pytest.raises(ValueError, match="Unknown sample context"):
        prior.normalize_context("mars_sample")


# ---------------------------------------------------------------- Offline mocked 4-layer engine
def _mock_network(monkeypatch, *, cid=None, same_conn=(), vendors=(), isomer_vendors=None,
                  depositors=(), pmids=0, patents=0, cas=(), unichem=(), lotus=None, fail_all=False):
    isomer_vendors = isomer_vendors or {}

    def fake_http(url, data=None, timeout=15.0):
        if fail_all:
            raise resolver.ResolveError("Network unreachable")
        if "/compound/inchikey/" in url and url.endswith("/cids/JSON"):
            if cid is None:
                raise resolver._NotFound(url)
            return json.dumps({"IdentifierList": {"CID": [cid]}})
        if "/compound/smiles/cids/JSON" in url:
            if cid is None:
                raise resolver._NotFound(url)
            return json.dumps({"IdentifierList": {"CID": [cid]}})
        if "/property/Title/JSON" in url:
            return json.dumps({"PropertyTable": {"Properties": [{"CID": cid, "Title": "Mock Compound"}]}})
        if "/synonyms/TXT" in url:
            return "\n".join(["mock compound", *cas])
        if "/fastidentity/cid/" in url:
            return json.dumps({"IdentifierList": {"CID": [cid, *same_conn]}})
        if "/pug_view/categories/compound/" in url:
            for iso_cid, iso_v in isomer_vendors.items():
                if f"/{iso_cid}/JSON" in url:
                    return json.dumps({"SourceCategories": {"Categories": [
                        {"Category": "Chemical Vendors", "Sources": [{"SourceName": v} for v in iso_v]},
                    ]}})
            cats = []
            if vendors:
                cats.append({"Category": "Chemical Vendors", "Sources": [{"SourceName": v} for v in vendors]})
            if depositors:
                cats.append({"Category": "Curation Efforts", "Sources": [{"SourceName": d} for d in depositors]})
            return json.dumps({"SourceCategories": {"Categories": cats}})
        if "/xrefs/PubMedID/JSON" in url:
            if not pmids:
                raise resolver._NotFound(url)
            return json.dumps({"InformationList": {"Information": [{"PubMedID": list(range(1, pmids + 1))}]}})
        if "/xrefs/PatentID/JSON" in url:
            if not patents:
                raise resolver._NotFound(url)
            return json.dumps({"InformationList": {"Information": [{"PatentID": [f"US{i}" for i in range(1, patents + 1)]}]}})
        if "ebi.ac.uk/unichem/api/v1/compounds" in url:
            if not unichem:
                return json.dumps({"compounds": []})
            return json.dumps({"compounds": [{"sources": [{"shortName": s, "compoundId": i} for s, i in unichem]}]})
        if "ebi.ac.uk/unichem/api/v1/connectivity" in url:
            return json.dumps({"response": "not found"})
        if "lotus.naturalproducts.net" in url:
            if lotus is None:
                return json.dumps({"naturalProducts": []})
            if isinstance(lotus, dict) and "by_query" in lotus:
                for q, recs in lotus["by_query"].items():
                    if url.endswith(q):
                        return json.dumps({"naturalProducts": recs})
                return json.dumps({"naturalProducts": []})
            return json.dumps({"naturalProducts": lotus})
        raise resolver._NotFound(url)

    monkeypatch.setattr(resolver, "_http", fake_http)


def test_tier1_strong_commercial_and_context_promotion(monkeypatch):
    # 7-Methoxymukonal profile: 1 catalog vendor, 5 total vendors, LOTUS 5 species, 2 PMIDs, 4 patents
    lotus_rec = [{
        "lotus_id": "LTS0021313",
        "taxonomyReferenceObjects": {"1": [
            {"species": f"Clausena sp{i}", "kingdom": "Plantae"} for i in range(1, 6)
        ]},
    }]
    _mock_network(
        monkeypatch, cid=189687,
        vendors=["Adooq BioScience", "CymitQuimica", "Glixx Labs Inc", "J&H Chemical", "RR Scientific"],
        depositors=["ChEBI", "EPA DSSTox"],
        pmids=2, patents=4, cas=["119736-83-3"],
        unichem=[("chembl", "CHEMBL463264"), ("chebi", "228989"), ("comptox", "DTXSID30152566"), ("pubchem", "189687")],
        lotus=lotus_rec,
    )
    gen = prior.assess(METHOXYMUKONAL, context="general")
    np_ctx = prior.assess(METHOXYMUKONAL, context="natural_product")
    hum_ctx = prior.assess(METHOXYMUKONAL, context="human")

    assert gen.tier == 2 and gen.commercial_grade == "In-stock catalog"
    assert gen.lotus_hit and gen.lotus_species_count == 5
    assert gen.curated_dbs["ChEBI"] == "CHEBI:228989"
    # Natural product context promotes 5-species LOTUS + vendor compound to Tier 1 and boosts prior score
    assert np_ctx.tier == 1 and np_ctx.context_prior_score > gen.context_prior_score
    # Human context does not over-promote a plant carbazole absent from HMDB/KEGG/DrugBank
    assert hum_ctx.tier == 2 and hum_ctx.context_prior_score < np_ctx.context_prior_score


def test_tier_3_4_5_uncatalogued_by_synthetic_complexity(monkeypatch):
    _mock_network(monkeypatch, cid=None)
    # Simple uncatalogued (ethanol-like, SC <= 2.8, SA <= 3.5) -> Tier 3
    r3 = prior.assess("CC(C)OCC(C)C", context="general")
    assert not r3.has_cid and r3.tier == 3

    # Moderate uncatalogued (1a: SC ~2.99, SA ~2.47) -> Tier 4
    r4 = prior.assess(COMP_1A, context="general")
    assert not r4.has_cid and r4.total_vendors == 0 and not r4.lotus_hit
    assert r4.tier == 4

    # Hard uncatalogued (Paclitaxel-like, SC ~4.55, SA ~5.92) -> Tier 5
    r5 = prior.assess(PACLITAXEL, context="general")
    assert not r5.has_cid and r5.tier == 5


def test_stereoisomer_vendor_fallback_and_lotus_ik14_fallback(monkeypatch):
    loc = scores.compute_local_scores(QUERCETIN)
    _mock_network(
        monkeypatch, cid=5280343, same_conn=[999001, 999002],
        vendors=[], isomer_vendors={999001: ["Sigma-Aldrich", "TCI"]},
        lotus={"by_query": {loc.inchikey14: [{
            "lotus_id": "LTS0000001",
            "taxonomyReferenceObjects": {"1": [{"species": "Allium cepa", "kingdom": "Plantae"}]},
        }]}},
    )
    r = prior.assess(QUERCETIN, context="natural_product")
    assert r.total_vendors == 0
    assert r.isomer_catalog_cids == [999001]
    assert r.commercial_grade == "Limited vendor"
    assert r.lotus_hit and r.lotus_match == "connectivity" and r.lotus_species_count == 1
    assert r.tier == 2


def test_all_offline_degrades_gracefully(monkeypatch):
    _mock_network(monkeypatch, fail_all=True)
    r = prior.assess(COMP_1A, context="general")
    assert r.online_status == "offline"
    assert r.scscore is not None and r.sa_score is not None
    assert r.tier == 4
    assert any("All online database lookups failed" in w for w in r.warnings)


def test_availability_api_endpoint_and_errors(monkeypatch):
    _mock_network(
        monkeypatch, cid=2519,
        vendors=["Sigma-Aldrich", "TCI", "Cayman Chemical", "MolPort"],
        depositors=["Human Metabolome Database (HMDB)", "DrugBank", "EPA DSSTox"],
        pmids=500, patents=1200, cas=["58-08-2"],
        unichem=[("hmdb", "HMDB0001847"), ("kegg_ligand", "C07481"), ("drugbank", "DB00201"),
                 ("comptox", "DTXSID0020232"), ("surechembl", "SCHEMBL123"), ("pubchem", "2519")],
        lotus=[{"lotus_id": "LTS0075508", "taxonomyReferenceObjects": {"1": [{"species": "Coffea arabica", "kingdom": "Plantae"}]}}],
    )
    for ctx in (*prior.CONTEXT_OPTIONS, *prior.CONTEXT_LABELS):
        resp = client.post("/api/modules/availability/run", json={
            "structure": {"mode": "SMILES / InChI", "value": CAFFEINE},
            "context": ctx,
        })
        assert resp.status_code == 200, (ctx, resp.text)
        body = resp.json()
        assert body["status"] == "ok"
        assert set(body["outputs"]) == {"summary", "depiction", "profile", "layers", "sources", "notes"}
        assert body["outputs"]["summary"]["values"]["Priority tier"]["value"] == "Tier 1"
        assert body["verdict"] and "<b>Tier 1</b>" in body["verdict"]
        assert body["outputs"]["depiction"]["svg"].startswith("<?xml")
        assert body["outputs"]["profile"]["plotly"]["data"]
        assert all(len(item) <= 200 for item in body["outputs"]["notes"]["items"])

    # Invalid inputs -> 400
    assert client.post("/api/modules/availability/run", json={"structure": {"mode": "SMILES / InChI", "value": "C1CC"}}).status_code == 400
    assert client.post("/api/modules/availability/run", json={"structure": {"mode": "SMILES / InChI", "value": ""}}).status_code == 400
    r_bad_ctx = client.post("/api/modules/availability/run", json={
        "structure": {"mode": "SMILES / InChI", "value": CAFFEINE}, "context": "invalid_context",
    })
    assert r_bad_ctx.status_code == 400 and "Unknown sample context" in r_bad_ctx.json()["detail"]
