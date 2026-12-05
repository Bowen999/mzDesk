"""Tests for /stats conversion & growth analytics, offline IP->country lookup, SQLite auto-migration, and download/export telemetry."""
from __future__ import annotations

import hashlib
import shutil
import sqlite3
import time
from datetime import date, timedelta
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from mzdesk.api import app as app_module
from mzdesk.api import geoip, release, stats
from mzdesk.api.app import app

client = TestClient(app)


# ---------------------------------------------------------------- 1. Offline GeoIP
@pytest.mark.parametrize("ip,expected", [
    ("8.8.8.8", "US"),
    ("143.198.233.45", "US"),
    ("114.114.114.114", "CN"),
    ("223.5.5.5", "CN"),
    ("141.20.1.1", "DE"),
    ("202.12.27.33", "JP"),
    ("212.58.244.22", "GB"),
    ("129.128.5.191", "CA"),
    ("139.130.4.5", "AU"),
    ("200.160.2.3", "BR"),
    ("165.21.83.88", "SG"),
    ("2606:4700:4700::1111", "US"),
    ("2400:3200::1", "CN"),
    ("2a02:8100::1", "DE"),
    ("2001:2f8:2::1", "JP"),
    ("::ffff:129.128.5.191", "CA"),
    ("8.8.8.8:443", "US"),
    ("[2606:4700:4700::1111]:8443", "US"),
    ("127.0.0.1", ""),
    ("10.0.0.1", ""),
    ("172.16.12.4", ""),
    ("192.168.1.50", ""),
    ("100.64.0.1", ""),
    ("::1", ""),
    ("fe80::1", ""),
    ("not-an-ip", ""),
    ("", ""),
])
def test_geoip_lookup_ip_covers_ipv4_ipv6_and_private_ranges(ip, expected):
    assert geoip.lookup_ip(ip) == expected


def test_geoip_request_header_precedence_and_corrupt_file_safety(tmp_path, monkeypatch):
    class DummyReq:
        def __init__(self, headers, host="127.0.0.1"):
            self.headers = headers
            self.client = type("C", (), {"host": host})()

    # Valid proxy country headers win first; XX / ZZ / T1 placeholders fall back to IP lookup
    assert geoip.resolve_request_country(DummyReq({"cf-ipcountry": "fr", "x-real-ip": "8.8.8.8"})) == "FR"
    assert geoip.resolve_request_country(DummyReq({"cf-ipcountry": "XX", "x-real-ip": "129.128.5.191"})) == "CA"
    assert geoip.resolve_request_country(DummyReq({"cf-ipcountry": "T1", "x-forwarded-for": "114.114.114.114, 10.0.0.1"})) == "CN"
    assert geoip.resolve_request_country(DummyReq({}, host="127.0.0.1")) == ""

    # Missing or corrupt _geoip_data.bin never raises
    bad = tmp_path / "corrupt.bin"
    bad.write_bytes(b"not-zlib")
    monkeypatch.setattr(geoip, "DATA_PATH", bad)
    monkeypatch.setattr(geoip, "_table", None)
    assert geoip.lookup_ip("8.8.8.8") == ""


# ---------------------------------------------------------------- 2. Legacy 10-column SQLite auto-migration
def test_auto_migrates_10_column_sqlite_and_preserves_history(tmp_path, monkeypatch):
    db_file = tmp_path / "legacy_stats.sqlite"
    monkeypatch.setenv("MZDESK_STATS_DB", str(db_file))
    monkeypatch.setattr(stats, "_con", None)

    today = date.today().isoformat()
    con = sqlite3.connect(db_file)
    con.execute(
        """CREATE TABLE events (t REAL, day TEXT, kind TEXT, path TEXT, module TEXT, status INTEGER,
                                ms INTEGER, visitor TEXT, browser TEXT, ref TEXT)"""
    )
    con.execute("CREATE TABLE meta (k TEXT PRIMARY KEY, v TEXT)")
    con.execute("INSERT INTO meta VALUES ('secret', '0123456789abcdef0123456789abcdef')")
    con.execute(
        "INSERT INTO events VALUES (?,?,?,?,?,?,?,?,?,?)",
        (time.time() - 60, today, "view", "/modules/identity", "", 0, 0, "legacyvisitor001", "Chrome", "scholar.google.com"),
    )
    con.execute(
        "INSERT INTO events VALUES (?,?,?,?,?,?,?,?,?,?)",
        (time.time() - 30, today, "run", "", "identity", 200, 320, "legacyvisitor001", "Chrome", ""),
    )
    con.commit()
    con.close()

    # New event after upgrade writes all 13 columns cleanly
    client.post(
        "/api/track",
        json={"path": "/modules/properties", "returning": True},
        headers={"X-Real-IP": "129.128.5.191", "User-Agent": "Mozilla/5.0 Chrome/125.0"},
    )
    out = stats.summary(7)
    assert out["totals"]["today"]["visitors"] == 2
    assert out["geography"]["unmapped_visitors"] == 1
    assert out["geography"]["mapped_visitors"] == 1
    assert out["geography"]["countries"][0]["country"] == "CA"
    assert out["intent"]["untracked_runs"] == 1

    # Verify raw IP bytes never touch disk
    raw_bytes = db_file.read_bytes()
    assert b"129.128.5.191" not in raw_bytes


def test_real_home_stats_sqlite_copy_migrates_cleanly_if_present(tmp_path, monkeypatch):
    real_db = Path.home() / ".mzdesk" / "stats.sqlite"
    if not real_db.is_file():
        pytest.skip("no local ~/.mzdesk/stats.sqlite on this machine")
    copy_db = tmp_path / "copy_stats.sqlite"
    shutil.copy2(real_db, copy_db)
    monkeypatch.setenv("MZDESK_STATS_DB", str(copy_db))
    monkeypatch.setattr(stats, "_con", None)

    before_con = sqlite3.connect(real_db)
    expected_total = before_con.execute("SELECT COUNT(*) FROM events").fetchone()[0]
    before_con.close()

    out = stats.summary(30)
    assert isinstance(out["funnel"], list) and len(out["funnel"]) == 5
    check_con = stats._db()
    after_total = check_con.execute("SELECT COUNT(*) FROM events").fetchone()[0]
    cols = [r[1] for r in check_con.execute("PRAGMA table_info(events)").fetchall()]
    assert after_total == expected_total
    assert cols[-5:] == ["country", "returning", "source", "region", "city"]


# ---------------------------------------------------------------- 3. Growth, Funnel, Geo, Channels, Intent & Downloads
def test_end_to_end_conversion_funnel_growth_and_downloads(tmp_path, monkeypatch):
    monkeypatch.setattr(stats, "check_password", lambda pw: pw == "admin-ok")

    # Seed 1 visitor in the prior 7d window (10 days ago) so period-over-period deltas are non-null
    con = stats._db()
    ten_days_ago = (date.today() - timedelta(days=10)).isoformat()
    con.execute(
        'INSERT INTO events (t, day, kind, path, module, status, ms, visitor, browser, ref, country, "returning", source) '
        "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (time.time() - 10 * 86400, ten_days_ago, "view", "/modules/properties", "", 0, 0,
         "prior_vis_1", "Firefox", "github.com", "DE", 0, ""),
    )
    con.commit()

    ua_chrome = "Mozilla/5.0 (Macintosh) AppleWebKit/537.36 Chrome/126.0 Safari/537.36"
    ua_safari = "Mozilla/5.0 (Macintosh) AppleWebKit/605.1.15 Version/17.4 Safari/605.1.15"

    # Visitor 1 (US, returning, from Google): views task -> runs example -> runs own input -> exports session report
    h_us = {"X-Real-IP": "8.8.8.8", "User-Agent": ua_chrome}
    client.post("/api/track", json={"path": "/modules/properties", "ref": "https://www.google.com/search?q=mzdesk", "returning": True}, headers=h_us)
    client.post(
        "/api/modules/properties/run",
        json={"structure": {"mode": "SMILES / InChI", "value": "CCO"}},
        headers={**h_us, "X-MzDesk-Source": "example"},
    )
    client.post(
        "/api/modules/properties/run",
        json={"structure": {"mode": "SMILES / InChI", "value": "CC(=O)O"}},
        headers={**h_us, "X-MzDesk-Source": "own"},
    )
    client.post("/api/track", json={"kind": "export", "module": "session_report", "path": "/modules/properties", "returning": True}, headers=h_us)

    # Visitor 2 (CN, new, from GitHub): views docs only (never opens a module/workflow)
    h_cn = {"X-Real-IP": "114.114.114.114", "User-Agent": ua_safari}
    client.post("/api/track", json={"path": "/docs/overview", "ref": "https://github.com/Bowen999/mzDesk", "returning": False}, headers=h_cn)

    # Visitor 3 (CA, new, direct): opens module, submits bad input (400), does not succeed
    h_ca = {"X-Real-IP": "129.128.5.191", "User-Agent": ua_chrome}
    client.post("/api/track", json={"path": "/modules/properties", "ref": "", "returning": False}, headers=h_ca)
    client.post(
        "/api/modules/properties/run",
        json={"structure": {"mode": "SMILES / InChI", "value": "not-a-smiles"}},
        headers=h_ca,
    )

    # Bot crawler: ignored in human conversion funnel
    client.post("/api/track", json={"path": "/modules/identity"}, headers={"X-Real-IP": "66.249.66.1", "User-Agent": "Googlebot/2.1"})

    # Hosted installer downloads: curl & PowerShell count as downloads, NOT web visitors; HEAD, .sha256 & version.json do NOT count
    rel_dir = tmp_path / "releases"
    rel_dir.mkdir()
    wheel_name = "mzdesk-1.2.6-py3-none-any.whl"
    wheel_bytes = b"wheel-payload"
    digest = hashlib.sha256(wheel_bytes).hexdigest()
    (rel_dir / wheel_name).write_bytes(wheel_bytes)
    (rel_dir / f"{wheel_name}.sha256").write_text(f"{digest}  {wheel_name}\n")
    (rel_dir / "version.json").write_text('{"version":"1.2.6"}\n')
    monkeypatch.setenv("MZDESK_RELEASES_DIR", str(rel_dir))
    monkeypatch.setattr(release, "HOSTED", True)

    assert client.get("/install.sh", headers={"X-Real-IP": "8.8.8.8", "User-Agent": "curl/8.7.1"}).status_code == 200
    assert client.head("/install.sh", headers={"X-Real-IP": "8.8.8.8", "User-Agent": "curl/8.7.1"}).status_code == 200
    assert client.get(f"/download/{wheel_name}", headers={"X-Real-IP": "8.8.8.8", "User-Agent": "curl/8.7.1"}).status_code == 200
    assert client.get(f"/download/{wheel_name}.sha256", headers={"X-Real-IP": "8.8.8.8", "User-Agent": "curl/8.7.1"}).status_code == 200
    assert client.get("/version.json", headers={"X-Real-IP": "8.8.8.8", "User-Agent": "mzdesk/1.2.0"}).status_code == 200
    assert client.get("/install.ps1", headers={"X-Real-IP": "141.20.1.1", "User-Agent": "Mozilla/5.0 WindowsPowerShell/5.1"}).status_code == 200
    assert client.get("/install.sh", headers={"X-Real-IP": "66.249.66.1", "User-Agent": "Googlebot/2.1"}).status_code == 200

    res = client.post("/api/stats", json={"password": "admin-ok", "days": 7})
    assert res.status_code == 200
    s = res.json()

    # 3 human web visitors today (US, CN, CA); prior 7d had 1 -> +200.0% visitor growth
    cur = s["growth"]["current"]
    assert cur["visitors"] == 3
    assert cur["returning_visitors"] == 1 and cur["new_visitors"] == 2
    assert s["growth"]["deltas"]["visitors"] == 200.0

    # Monotonic funnel: 3 visited -> 2 opened task (US, CA) -> 2 ran task (US, CA) -> 1 succeeded (US) -> 1 engaged (US)
    funnel_counts = [step["users"] for step in s["funnel"]]
    assert funnel_counts == [3, 2, 2, 1, 1]
    assert all(funnel_counts[i] >= funnel_counts[i + 1] for i in range(len(funnel_counts) - 1))

    # Downloads & exports
    assert cur["downloads"] == {"total": 3, "install_sh": 1, "install_ps1": 1, "wheel": 1}
    assert cur["exports"] == 1
    assert cur["high_intent"] == 4

    # Intent: 1 example run (US), 2 own runs (US + CA), 1 user transitioned example -> own (100%)
    intent = s["intent"]
    assert intent["example_runs"] == 1 and intent["example_users"] == 1
    assert intent["own_runs"] == 2 and intent["own_users"] == 2
    assert intent["example_to_own_users"] == 1 and intent["example_to_own_pct"] == 100.0

    # Geography includes US, CA, CN, and DE (from install.ps1 download), sorted by visitors then runs
    by_cc = {c["country"]: c for c in s["geography"]["countries"]}
    assert by_cc["US"]["visitors"] == 1 and by_cc["US"]["activated"] == 1 and by_cc["US"]["runs"] == 2 and by_cc["US"]["downloads"] == 2
    assert by_cc["CA"]["visitors"] == 1 and by_cc["CA"]["activated"] == 1 and by_cc["CA"]["runs"] == 1
    assert by_cc["CN"]["visitors"] == 1 and by_cc["CN"]["activated"] == 0
    assert by_cc["DE"]["downloads"] == 1

    # Channels attribute daily runs back to entry referrer
    by_ch = {c["channel"]: c for c in s["channels"]}
    assert by_ch["www.google.com"] == {"channel": "www.google.com", "visitors": 1, "activated": 1, "conversion_pct": 100.0, "runs": 2}
    assert by_ch["github.com"] == {"channel": "github.com", "visitors": 1, "activated": 0, "conversion_pct": 0.0, "runs": 0}
    assert by_ch["Direct / None"] == {"channel": "Direct / None", "visitors": 1, "activated": 1, "conversion_pct": 100.0, "runs": 1}


def test_workflow_async_run_records_example_source_and_workflow_kind(monkeypatch):
    class FakeRunner:
        PIPELINE_ID = "targeted_method"

        @staticmethod
        def parse_inputs(inputs):
            return inputs

        @staticmethod
        def run_query(query, progress):
            return {"pipeline": "targeted_method", "answer": {"statement": "ok"}, "steps": [], "blocks": [], "warnings": []}

    monkeypatch.setitem(app_module._PIPELINE_RUNNERS, "targeted_method", FakeRunner)
    h = {"X-Real-IP": "8.8.8.8", "User-Agent": "Mozilla/5.0 Chrome/126.0", "X-MzDesk-Source": "example"}
    r = client.post("/api/pipelines/targeted_method/run", json={}, headers=h)
    assert r.status_code == 200
    job_id = r.json()["job_id"]
    for _ in range(40):
        st = client.get(f"/api/pipelines/jobs/{job_id}").json()
        if st["status"] in ("done", "error"):
            break
        time.sleep(0.05)
    assert st["status"] == "done"

    s = stats.summary(7)
    assert s["intent"]["example_runs"] == 1
    wf_task = next(item for item in s["tasks"] if item["module"] == "targeted_method")
    assert wf_task["kind"] == "workflow" and wf_task["runs"] == 1 and wf_task["users"] == 1
    assert s["growth"]["current"]["engaged_users"] == 1


# ---------------------------------------------------------------- 4. City-level GeoIP (MMDB + fallback) & City Stats
def test_geoip_city_mmdb_lookup_modes_fallback_and_sanitization(tmp_path, monkeypatch):
    mmdb_path = tmp_path / "city.mmdb"
    mmdb_path.write_bytes(b"stub-mmdb-v1")

    records = {
        "8.8.8.8": {
            "country": {"iso_code": "US"},
            "subdivisions": [{"iso_code": "CA", "names": {"en": "California"}}],
            "city": {"names": {"en": "Mountain View"}},
        },
        "141.20.1.1": {
            "country": {"iso_code": "DE"},
            "subdivisions": [{"names": {"en": "  Berlin\n\tState  "}}],
            "city": {"names": {"en": "X" * 120}},
        },
    }
    opened_modes: list[int] = []
    closed_count = 0

    class FakeReader:
        def __init__(self, data):
            self.data = data

        def get(self, ip):
            return self.data.get(ip)

        def close(self):
            nonlocal closed_count
            closed_count += 1

    class FakeMaxMindDB:
        MODE_MMAP = 1
        MODE_FD = 16
        MODE_AUTO = 0

        @staticmethod
        def open_database(path, mode=0):
            opened_modes.append(mode)
            if mode == FakeMaxMindDB.MODE_MMAP and len(opened_modes) == 1:
                raise OSError("mmap unsupported in stub")
            return FakeReader(records)

    monkeypatch.setenv("MZDESK_GEOIP_CITY_DB", str(mmdb_path))
    monkeypatch.setattr(geoip, "maxminddb", FakeMaxMindDB)
    monkeypatch.setattr(geoip, "_city_reader", None)
    monkeypatch.setattr(geoip, "_city_reader_sig", None)

    # First open hits MODE_MMAP failure and falls back to MODE_FD
    assert geoip.lookup_location("8.8.8.8") == ("US", "California", "Mountain View")
    assert opened_modes == [FakeMaxMindDB.MODE_MMAP, FakeMaxMindDB.MODE_FD]
    assert geoip.lookup_ip("8.8.8.8") == "US"

    # Control characters & length > 80 are sanitized
    cc, reg, cty = geoip.lookup_location("141.20.1.1")
    assert cc == "DE" and reg == "Berlin State" and len(cty) == 80 and cty == "X" * 80

    # IP missing from MMDB falls back to _geoip_data.bin for country with empty region/city
    assert geoip.lookup_location("129.128.5.191") == ("CA", "", "")

    # Private / invalid IPs return empty tuple
    assert geoip.lookup_location("127.0.0.1") == ("", "", "")
    assert geoip.lookup_location("not-an-ip") == ("", "", "")

    # Atomic swap (new file / inode / mtime) closes old reader and opens updated data
    records["8.8.8.8"] = {
        "country": {"iso_code": "US"},
        "subdivisions": [{"names": {"en": "Texas"}}],
        "city": {"names": {"en": "Austin"}},
    }
    swap = tmp_path / "city.mmdb.new"
    swap.write_bytes(b"stub-mmdb-v2")
    swap.replace(mmdb_path)
    assert geoip.lookup_location("8.8.8.8") == ("US", "Texas", "Austin")
    assert closed_count >= 1

    # Missing .mmdb file or missing maxminddb falls back seamlessly without raising
    monkeypatch.setenv("MZDESK_GEOIP_CITY_DB", str(tmp_path / "missing.mmdb"))
    assert geoip.lookup_location("8.8.8.8") == ("US", "", "")

    monkeypatch.setenv("MZDESK_GEOIP_CITY_DB", str(mmdb_path))
    monkeypatch.setattr(geoip, "maxminddb", None)
    assert geoip.lookup_location("8.8.8.8") == ("US", "", "")


def test_geoip_resolve_request_location_headers_and_corrupt_mmdb(tmp_path, monkeypatch):
    class DummyReq:
        def __init__(self, headers, host="127.0.0.1"):
            self.headers = headers
            self.client = type("C", (), {"host": host})()

    mmdb_path = tmp_path / "city.mmdb"
    mmdb_path.write_bytes(b"stub")

    class FakeReader:
        def get(self, ip):
            if ip == "8.8.8.8":
                return {
                    "country": {"iso_code": "US"},
                    "subdivisions": [{"names": {"en": "California"}}],
                    "city": {"names": {"en": "Mountain View"}},
                }
            return None

    class FakeMaxMindDB:
        MODE_MMAP = 1
        MODE_FD = 16
        MODE_AUTO = 0

        @staticmethod
        def open_database(path, mode=0):
            return FakeReader()

    monkeypatch.setenv("MZDESK_GEOIP_CITY_DB", str(mmdb_path))
    monkeypatch.setattr(geoip, "maxminddb", FakeMaxMindDB)
    monkeypatch.setattr(geoip, "_city_reader", None)
    monkeypatch.setattr(geoip, "_city_reader_sig", None)

    # Full proxy headers win directly
    assert geoip.resolve_request_location(
        DummyReq({"cf-ipcountry": "gb", "cf-region": "England", "cf-ipcity": "Cambridge", "x-real-ip": "8.8.8.8"})
    ) == ("GB", "England", "Cambridge")
    assert geoip.resolve_request_location(
        DummyReq({"x-country-code": "ca", "x-region": "Alberta", "x-city": "Edmonton"})
    ) == ("CA", "Alberta", "Edmonton")

    # Country header mismatch with IP does NOT pair FR with Mountain View
    assert geoip.resolve_request_location(DummyReq({"cf-ipcountry": "fr", "x-real-ip": "8.8.8.8"})) == ("FR", "", "")

    # Matching country header fills missing city/region from MMDB
    assert geoip.resolve_request_location(DummyReq({"cf-ipcountry": "US", "x-real-ip": "8.8.8.8"})) == (
        "US", "California", "Mountain View"
    )

    # Placeholder country code falls back to IP MMDB resolution
    assert geoip.resolve_request_location(DummyReq({"cf-ipcountry": "XX", "x-forwarded-for": "8.8.8.8, 10.0.0.1"})) == (
        "US", "California", "Mountain View"
    )

    # Corrupt MMDB open error never raises and falls back to _geoip_data.bin
    class BrokenMaxMindDB:
        MODE_MMAP = 1
        MODE_FD = 16
        MODE_AUTO = 0

        @staticmethod
        def open_database(path, mode=0):
            raise ValueError("corrupt mmdb")

    monkeypatch.setattr(geoip, "maxminddb", BrokenMaxMindDB)
    monkeypatch.setattr(geoip, "_city_reader", None)
    monkeypatch.setattr(geoip, "_city_reader_sig", None)
    assert geoip.resolve_request_location(DummyReq({}, host="8.8.8.8")) == ("US", "", "")


def test_stats_13col_migration_city_aggregation_and_privacy(tmp_path, monkeypatch):
    monkeypatch.setattr(stats, "check_password", lambda pw: pw == "admin-ok")
    db_file = tmp_path / "v13_stats.sqlite"
    monkeypatch.setenv("MZDESK_STATS_DB", str(db_file))
    monkeypatch.setattr(stats, "_con", None)

    # Seed a legacy 13-column database (no region/city columns yet)
    today = date.today().isoformat()
    con = sqlite3.connect(db_file)
    con.execute(
        """CREATE TABLE events (t REAL, day TEXT, kind TEXT, path TEXT, module TEXT, status INTEGER,
                                ms INTEGER, visitor TEXT, browser TEXT, ref TEXT,
                                country TEXT NOT NULL DEFAULT '', "returning" INTEGER NOT NULL DEFAULT 0,
                                source TEXT NOT NULL DEFAULT '')"""
    )
    con.execute("CREATE TABLE meta (k TEXT PRIMARY KEY, v TEXT)")
    con.execute("INSERT INTO meta VALUES ('secret', '0123456789abcdef0123456789abcdef')")
    con.execute(
        "INSERT INTO events VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (time.time() - 120, today, "view", "/modules/identity", "", 0, 0, "legacy_no_city", "Chrome", "", "US", 0, ""),
    )
    con.commit()
    con.close()

    class DummyReq:
        def __init__(self, headers, ip="198.51.100.10", ua="Mozilla/5.0 Chrome/126.0"):
            self.headers = {"user-agent": ua, **headers}
            self.client = type("C", (), {"host": ip})()

    # Visitor A: first event has country only, second event (run) supplies region + city
    req_a1 = DummyReq({"cf-ipcountry": "US"}, ip="198.51.100.10")
    req_a2 = DummyReq({"cf-ipcountry": "US", "cf-region": "Oregon", "cf-ipcity": "Portland"}, ip="198.51.100.10")
    stats.record(req_a1, "view", path="/modules/properties")
    stats.record(req_a2, "run", module="properties", status=200, ms=42, source="own")

    # Visitor B: same city name in a different state (Portland, Maine) - must stay distinct
    req_b = DummyReq({"cf-ipcountry": "US", "cf-region": "Maine", "cf-ipcity": "Portland"}, ip="198.51.100.11")
    stats.record(req_b, "view", path="/docs/overview")

    # Visitor C: Canada visitor via explicit kwargs (activated)
    req_c = DummyReq({}, ip="198.51.100.12")
    stats.record(req_c, "view", path="/modules/identity", country="CA", region="Alberta", city="Edmonton")
    stats.record(req_c, "run", module="identity", status=200, ms=55, country="CA", region="Alberta", city="Edmonton")

    # Download-only city (Germany / Berlin) and bot event (must be excluded)
    stats.record(DummyReq({"cf-ipcountry": "DE", "cf-region": "Berlin", "cf-ipcity": "Berlin"}, ip="198.51.100.13", ua="curl/8.7"), "download", module="install.sh")
    stats.record(DummyReq({"cf-ipcountry": "US", "cf-region": "California", "cf-ipcity": "Mountain View"}, ip="198.51.100.14", ua="Googlebot/2.1"), "view", path="/")

    res = client.post("/api/stats", json={"password": "admin-ok", "days": 7})
    assert res.status_code == 200
    geo = res.json()["geography"]

    assert geo["mapped_visitors"] == 4
    assert geo["unmapped_visitors"] == 0
    assert geo["mapped_city_visitors"] == 3
    assert geo["unmapped_city_visitors"] == 1

    cities = {(c["country"], c["region"], c["city"]): c for c in geo["cities"]}
    assert set(cities) == {
        ("US", "Oregon", "Portland"),
        ("US", "Maine", "Portland"),
        ("CA", "Alberta", "Edmonton"),
        ("DE", "Berlin", "Berlin"),
    }
    assert cities[("US", "Oregon", "Portland")]["visitors"] == 1
    assert cities[("US", "Oregon", "Portland")]["activated"] == 1
    assert cities[("US", "Oregon", "Portland")]["activation_pct"] == 100.0
    assert cities[("US", "Oregon", "Portland")]["runs"] == 1
    assert cities[("US", "Maine", "Portland")]["visitors"] == 1
    assert cities[("US", "Maine", "Portland")]["activated"] == 0
    assert cities[("DE", "Berlin", "Berlin")]["downloads"] == 1
    assert cities[("DE", "Berlin", "Berlin")]["visitors"] == 0

    # Verify schema migrated and ZERO raw IPs exist anywhere on disk
    cols = [r[1] for r in stats._db().execute("PRAGMA table_info(events)").fetchall()]
    assert cols[-2:] == ["region", "city"]
    raw_bytes = db_file.read_bytes()
    for raw_ip in (b"198.51.100.10", b"198.51.100.11", b"198.51.100.12", b"198.51.100.13", b"198.51.100.14"):
        assert raw_ip not in raw_bytes


def test_stats_no_stats_header_skips_all_event_kinds(tmp_path, monkeypatch):
    monkeypatch.setattr(release, "HOSTED", True)
    db_file = tmp_path / "ignore_stats.sqlite"
    monkeypatch.setenv("MZDESK_STATS_DB", str(db_file))
    monkeypatch.setattr(stats, "_con", None)

    ua = "Mozilla/5.0 Chrome/126.0"
    for hdr_val in ("1", "true", "YES"):
        h = {"X-Real-IP": "8.8.8.8", "User-Agent": ua, "X-MzDesk-No-Stats": hdr_val}
        assert client.post("/api/track", json={"path": "/modules/properties"}, headers=h).status_code == 200
        assert client.post(
            "/api/modules/properties/run",
            json={"structure": {"mode": "SMILES / InChI", "value": "CCO"}},
            headers={**h, "X-MzDesk-Source": "own"},
        ).status_code == 200
        assert client.post("/api/track", json={"kind": "export", "module": "session_report", "path": "/modules/properties"}, headers=h).status_code == 200
        assert client.get("/install.sh", headers={"X-Real-IP": "8.8.8.8", "User-Agent": "curl/8.7.1", "x-mzdesk-no-stats": hdr_val}).status_code == 200

    # Normal request (no opt-out header) still records as expected
    assert client.post("/api/track", json={"path": "/modules/identity"}, headers={"X-Real-IP": "129.128.5.191", "User-Agent": ua}).status_code == 200

    out = stats.summary(7)
    assert out["totals"]["today"] == {"views": 1, "runs": 0, "visitors": 1}
    assert out["growth"]["current"]["downloads"]["total"] == 0
    assert out["growth"]["current"]["exports"] == 0
    assert [c["country"] for c in out["geography"]["countries"]] == ["CA"]
