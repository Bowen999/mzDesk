"""fastMASST backup address: when the API host (api.fasst.gnps2.org) fails at submit, the same search runs on the synchronous
endpoint the fastMASST web page uses (fasst.gnps2.org/search).

On 2026-11-25 api.fasst.gnps2.org stopped resolving (NXDOMAIN) while the web page kept working. No test here uses the network.
"""
import json
import urllib.parse

import pytest

from mzdesk.api.runners import gnps as web
from mzdesk.gnps import compound_db_check as g

PEAKS = [(100.0, 100.0), (110.0, 20.0)]
DNS = {"error": "<urlopen error [Errno 8] nodename nor servname provided, or not known>"}
RAW = [{"USI": "mzspec:MSV1:f:scan:1", "Dataset": "MSV1", "Cosine": 0.9, "Matching Peaks": 5},
       {"USI": "mzspec:MSV2:f:scan:2", "Dataset": "MSV2", "Cosine": 0.8, "Matching Peaks": 2}]


@pytest.fixture
def no_polling(monkeypatch):
    def get_json(url, timeout=40):
        raise AssertionError(f"polled {url} although the API never gave a task id")
    monkeypatch.setattr(g, "get_json", get_json)


def _sync(monkeypatch, reply):
    calls = []

    def post_form(url, fields, timeout=60):
        calls.append((url, fields, timeout))
        return reply
    monkeypatch.setattr(g, "post_form", post_form)
    return calls


def test_a_failed_api_host_falls_back_to_the_web_search(monkeypatch, no_polling):
    sent = []
    monkeypatch.setattr(g, "post_json", lambda url, payload, timeout=60: sent.append(payload) or DNS)
    calls = _sync(monkeypatch, {"results": RAW, "timing": 1.0})
    out, info = g.fasst_search(PEAKS, 300.0, g.REPO_LIB, min_peaks=3, max_wait_s=300, return_raw=True)
    assert out["n_matches"] == 1 and out["n_before_filter"] == 2 and "error" not in out      # min_peaks still applies
    assert info["raw"] == RAW and info["task_id"] is None and info["server"] == "fasst.gnps2.org"
    url, fields, timeout = calls[0]
    assert len(calls) == 1 and url == "https://fasst.gnps2.org/search" and timeout == 300
    assert fields == sent[0]                                                                    # the same search, not a different one


def test_the_api_host_is_still_used_first(monkeypatch):
    monkeypatch.setattr(g, "time", type("T", (), {"sleep": staticmethod(lambda s: None), "monotonic": staticmethod(lambda: 0.0)}))
    monkeypatch.setattr(g, "post_json", lambda url, payload, timeout=60: {"id": "task-1"})
    replies = iter([{"status": "COMPLETED"}, {"results": RAW}])
    monkeypatch.setattr(g, "get_json", lambda url, timeout=40: next(replies))
    calls = _sync(monkeypatch, {"results": []})
    out, info = g.fasst_search(PEAKS, 300.0, g.REPO_LIB, max_wait_s=300, return_raw=True)
    assert calls == [] and out["task_id"] == "task-1" and info["server"] == "api.fasst.gnps2.org"


def test_when_both_fail_the_error_names_the_backup_host(monkeypatch, no_polling):
    monkeypatch.setattr(g, "post_json", lambda url, payload, timeout=60: DNS)
    _sync(monkeypatch, {"error": "HTTP Error 500: INTERNAL SERVER ERROR"})
    out = g.fasst_search(PEAKS, 300.0, g.REF_LIB, max_wait_s=300)
    assert out["server"] == "fasst.gnps2.org" and out["api_error"] == DNS                      # the API error is kept
    reason = web._fasst_reason(out)
    assert "(fasst.gnps2.org) reported an internal error (HTTP 500)" in reason and "api.fasst" not in reason


def test_both_hosts_unresolved_says_check_the_connection(monkeypatch, no_polling):
    monkeypatch.setattr(g, "post_json", lambda url, payload, timeout=60: DNS)
    _sync(monkeypatch, DNS)
    reason = web._fasst_reason(g.fasst_search(PEAKS, 300.0, g.REF_LIB))
    assert "(fasst.gnps2.org) cannot be reached" in reason and "If this computer is online" in reason


def test_a_reply_without_results_is_an_error_not_zero_hits(monkeypatch, no_polling):
    monkeypatch.setattr(g, "post_json", lambda url, payload, timeout=60: DNS)
    _sync(monkeypatch, {"status": "odd"})
    out = g.fasst_search(PEAKS, 300.0, g.REF_LIB)
    assert "error" in out and "n_matches" not in out


def test_the_web_search_is_sent_as_a_form(monkeypatch):
    """The synchronous endpoint takes form fields (as GNPS2's own client sends them), with query_spectrum as JSON text."""
    seen = {}

    class Reply:
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def read(self):
            return json.dumps({"results": []}).encode()

    def urlopen(req, timeout=None):
        seen.update(url=req.full_url, data=req.data, ctype=req.get_header("Content-type"), timeout=timeout)
        return Reply()
    monkeypatch.setattr(g.urllib.request, "urlopen", urlopen)
    qs = json.dumps({"peaks": [[100.0, 100.0]], "precursor_mz": 300.0})
    assert g.post_form(g.FASST_SYNC, {"library": "gnpslibrary", "query_spectrum": qs}, timeout=77) == {"results": []}
    form = urllib.parse.parse_qs(seen["data"].decode())
    assert seen["url"] == "https://fasst.gnps2.org/search" and seen["timeout"] == 77
    assert seen["ctype"] == "application/x-www-form-urlencoded" and json.loads(form["query_spectrum"][0]) == json.loads(qs)


def test_the_run_info_records_which_host_answered(tmp_path, monkeypatch):
    monkeypatch.setenv("MZDESK_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(g, "post_json", lambda url, payload, timeout=60: DNS)
    monkeypatch.setattr(g, "get_json", lambda url, timeout=40: {"error": "offline"})
    _sync(monkeypatch, {"results": RAW})

    def offline(*a, **k):
        raise AssertionError("network used")
    monkeypatch.setattr(g.urllib.request, "urlopen", offline)
    o = {**g.OPT_DEFAULTS, "name": "q", "peaks": PEAKS, "precursor": 300.0, "library": "library", "max_wait": 60, "verify_max": 0}
    res = g.run_query(o, str(tmp_path / "out.json"), {"usi_cache": str(tmp_path / "usi")})
    assert res["run_info"]["masst_library"]["server"] == "fasst.gnps2.org"
