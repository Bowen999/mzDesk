"""Tests for Detectability batch screening (mzdesk/platform_fit/batch.py + POST /api/detectability/batch)."""
from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from mzdesk.api.app import app
from mzdesk.platform_fit import batch

client = TestClient(app)

SAMPLE_TSV = "\n".join([
    "Name\tSMILES",
    "Caffeine\tCN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "Cholesterol\tC[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
    "PFOS\tO=S(=O)(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
    "BadRow\tnot_a_smiles_12345",
])


def test_spec_exposes_batch_limits(monkeypatch):
    monkeypatch.delenv("MZDESK_HOSTED", raising=False)
    assert client.get("/api/spec").json()["batch_limits"] == {"smiles": 500, "names": 100}
    monkeypatch.setenv("MZDESK_HOSTED", "1")
    assert client.get("/api/spec").json()["batch_limits"] == {"smiles": 100, "names": 30}


def test_parse_entries_supports_plain_smiles_csv_tsv_and_comments():
    txt = "# comment line\n\nCCO\nName,SMILES\nEthanol,CCO\n"
    entries = batch.parse_entries("Name,SMILES\nCaffeine,CN1C=NC2=C1C(=O)N(C(=O)N2C)C\nEthanol,CCO\n")
    assert len(entries) == 2
    assert entries[0].label == "Caffeine" and not entries[0].needs_network
    assert entries[1].label == "Ethanol" and entries[1].query == "CCO"
    # Single-column mixed SMILES and names
    mixed = batch.parse_entries("# ignore\nCCO\naspirin\n")
    assert [(e.kind, e.needs_network) for e in mixed] == [("SMILES", False), ("Name", True)]


@pytest.mark.parametrize("target", ["targeted_method", "platform_fit", "separation", "adducts"])
def test_batch_endpoint_runs_all_targets_and_isolates_row_errors(target):
    r = client.post("/api/detectability/batch", json={"target": target, "text": SAMPLE_TSV, "allow_network": False})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["status"] == "ok" and body["target"] == target
    assert body["summary"]["total"] == 4 and body["summary"]["succeeded"] == 3 and body["summary"]["failed"] == 1
    assert [f["name"].rsplit(".", 1)[-1] for f in body["downloads"]] == ["csv", "tsv"]
    assert "SMILES" in body["downloads"][0]["content"].splitlines()[0]
    err_row = next(row for row in body["rows"] if row["label"] == "BadRow")
    assert err_row["status"] == "error" and "Error:" in err_row["cells"][-1]
    if target == "targeted_method":
        by_name = {row["label"]: row for row in body["rows"]}
        assert by_name["Caffeine"]["verdict"] == "Yes" and "[M+Na]+" in by_name["Caffeine"]["cells"][11]
        assert by_name["Cholesterol"]["platform"] == "LC-APCI+" and "369.3516" in by_name["Cholesterol"]["cells"][10]
        assert by_name["PFOS"]["cells"][9] == "[M-H]-"


def test_batch_enforces_hosted_and_local_limits(monkeypatch):
    monkeypatch.setenv("MZDESK_HOSTED", "1")
    r_smi = client.post("/api/detectability/batch", json={"target": "platform_fit", "text": "\n".join(["CCO"] * 101)})
    assert r_smi.status_code == 400 and "100" in r_smi.json()["detail"]

    r_name = client.post("/api/detectability/batch", json={"target": "platform_fit", "text": "\n".join([f"drug_{i}" for i in range(31)])})
    assert r_name.status_code == 400 and "30" in r_name.json()["detail"]

    monkeypatch.delenv("MZDESK_HOSTED", raising=False)
    r_local = client.post("/api/detectability/batch", json={"target": "platform_fit", "text": "\n".join(["CCO"] * 501)})
    assert r_local.status_code == 400 and "500" in r_local.json()["detail"]


def test_batch_rejects_bad_target_and_empty_input():
    assert client.post("/api/detectability/batch", json={"target": "unknown", "text": "CCO"}).status_code == 400
    assert client.post("/api/detectability/batch", json={"target": "platform_fit", "text": "   \n# only comment"}).status_code == 400
