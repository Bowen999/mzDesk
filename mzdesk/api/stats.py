"""Usage, conversion and growth statistics, kept in a small SQLite file, readable only with the admin password.

What is stored per event: time, day, kind ("view" | "run" | "download" | "export"), page path, module / target id,
HTTP status, run time (ms), daily visitor hash, browser family, external referrer host, two-letter country code,
region, city, same-browser returning flag (0 | 1), and run input source ("example" | "own" | "").
No IP address is stored: country, region, and city are resolved in memory, and the visitor id is a hash of (secret, day, IP, user agent),
so the same person counts once per day and cannot be followed across days on the server.

Where: MZDESK_STATS_DB, default ~/.mzdesk/stats.sqlite. MZDESK_STATS=0 turns recording off.
Password: checked here on the server so the numbers never reach a browser without it (api/admin.py). A server sets its own
(MZDESK_ADMIN_SALT / MZDESK_ADMIN_HASH); without them it is the page lock's (web/src/lock.ts holds the same salt / hash; keep both in sync).
"""
import hashlib
import hmac
import os
import re
import secrets
import sqlite3
import statistics
import threading
import time
from collections import defaultdict
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
from urllib.parse import urlparse

from mzdesk.api import geoip

# same values as web/src/lock.ts
SALT_HEX = "7f4282fbfe80e0a447687b7fd2817b09"
HASH_HEX = "9bcbf15d44d26180b6d179732218c949367dae9a2e5be513211ce742c6d343b0"
ITERATIONS = 200_000

_lock = threading.Lock()
_con = None
_con_path: Path | None = None
_secret = None

_NEW_COLUMNS = (
    ("country", "TEXT NOT NULL DEFAULT ''"),
    ("returning", "INTEGER NOT NULL DEFAULT 0"),
    ("source", "TEXT NOT NULL DEFAULT ''"),
    ("region", "TEXT NOT NULL DEFAULT ''"),
    ("city", "TEXT NOT NULL DEFAULT ''"),
)


def enabled():
    return os.environ.get("MZDESK_STATS", "1") != "0"


def db_path():
    return Path(os.environ.get("MZDESK_STATS_DB") or Path.home() / ".mzdesk" / "stats.sqlite")


def _ensure_schema(con: sqlite3.Connection) -> None:
    con.execute(
        """CREATE TABLE IF NOT EXISTS events (
               t REAL, day TEXT, kind TEXT, path TEXT, module TEXT, status INTEGER,
               ms INTEGER, visitor TEXT, browser TEXT, ref TEXT,
               country TEXT NOT NULL DEFAULT '',
               "returning" INTEGER NOT NULL DEFAULT 0,
               source TEXT NOT NULL DEFAULT '',
               region TEXT NOT NULL DEFAULT '',
               city TEXT NOT NULL DEFAULT ''
           )"""
    )
    cols = {row[1] for row in con.execute("PRAGMA table_info(events)").fetchall()}
    for name, ddl in _NEW_COLUMNS:
        if name not in cols:
            con.execute(f'ALTER TABLE events ADD COLUMN "{name}" {ddl}')
    con.execute("CREATE INDEX IF NOT EXISTS events_day ON events(day)")
    con.execute("CREATE TABLE IF NOT EXISTS meta (k TEXT PRIMARY KEY, v TEXT)")


def _db():
    """Shared connection (opened once per path; WAL so the page can read while runs write). Auto-migrates older DBs."""
    global _con, _con_path, _secret
    p = db_path()
    if _con is None or _con_path != p:
        if _con is not None:
            try:
                _con.close()
            except sqlite3.Error:
                pass
        p.parent.mkdir(parents=True, exist_ok=True)
        con = sqlite3.connect(p, check_same_thread=False, timeout=5)
        con.execute("PRAGMA journal_mode=WAL")
        _ensure_schema(con)
        row = con.execute("SELECT v FROM meta WHERE k='secret'").fetchone()
        if row is None:
            con.execute("INSERT INTO meta VALUES ('secret', ?)", (secrets.token_hex(16),))
            con.commit()
            row = con.execute("SELECT v FROM meta WHERE k='secret'").fetchone()
        con.commit()
        _secret = row[0]
        _con = con
        _con_path = p
    return _con


def _browser(ua):
    ua = ua or ""
    if re.search(r"bot|crawl|spider|curl|wget|python|httpx|scan", ua, re.I):
        return "bot"
    for name, pat in (("Edge", r"Edg/"), ("Chrome", r"Chrome/"), ("Firefox", r"Firefox/"), ("Safari", r"Safari/")):
        if re.search(pat, ua):
            return name
    return "other"


def _download_browser(ua):
    """Installer downloads legitimately come from curl, PowerShell, or browsers; only crawlers/scanners are bots."""
    ua = ua or ""
    if re.search(r"bot|crawl|spider|slurp|ahrefs|semrush|bytespider|scan", ua, re.I):
        return "bot"
    if re.search(r"curl|wget|powershell|invoke-webrequest|python|httpx", ua, re.I):
        return "cli"
    return _browser(ua)


def _ref_host(ref):
    try:
        host = urlparse(ref or "").hostname or ""
    except ValueError:
        return ""
    return "" if host in ("", "mzdesk.com", "www.mzdesk.com", "localhost", "127.0.0.1") else host[:80]


def _client_ip(request) -> str:
    if request is None:
        return ""
    headers = getattr(request, "headers", None)
    if headers is not None:
        for hdr in ("x-real-ip", "x-forwarded-for"):
            val = (headers.get(hdr) or "").split(",", 1)[0].strip()
            if val:
                return val
    client = getattr(request, "client", None)
    return getattr(client, "host", "") if client else ""


def _clean_source(kind: str, source: str) -> str:
    if kind != "run":
        return ""
    s = (source or "").strip().lower()
    if s in ("example", "own"):
        return s
    return ""


def _is_ignored_request(request) -> bool:
    """Return True when the request opts out of telemetry via X-MzDesk-No-Stats."""
    if request is None:
        return False
    try:
        headers = getattr(request, "headers", None)
        if headers is None:
            return False
        val = headers.get("x-mzdesk-no-stats")
        if val is None and isinstance(headers, dict):
            for k, v in headers.items():
                if str(k).lower() == "x-mzdesk-no-stats":
                    val = v
                    break
        return str(val or "").strip().lower() in ("1", "true", "yes")
    except Exception:  # noqa: BLE001
        return False


def record(request, kind, *, path="", module="", status=0, ms=0, ref="", returning=False, source="", country=None, region=None, city=None):
    """Add one event. Never raises: statistics must not break a page or a run."""
    if not enabled() or _is_ignored_request(request):
        return
    try:
        ip = _client_ip(request)
        ua = request.headers.get("user-agent", "") if request and getattr(request, "headers", None) is not None else ""
        if country is None and region is None and city is None:
            cc, reg, cty = geoip.resolve_request_location(request)
        elif country is not None:
            cc = geoip.valid_country(country)
            reg = geoip.clean_place(region) if region is not None else ""
            cty = geoip.clean_place(city) if city is not None else ""
        else:
            req_cc, req_reg, req_cty = geoip.resolve_request_location(request)
            cc = req_cc
            reg = geoip.clean_place(region) if region is not None else req_reg
            cty = geoip.clean_place(city) if city is not None else req_cty
        browser = _download_browser(ua) if kind == "download" else _browser(ua)
        ret = 1 if returning else 0
        src = _clean_source(kind, source)
        day = date.today().isoformat()
        with _lock:
            con = _db()
            visitor = hashlib.sha256(f"{_secret}|{day}|{ip}|{ua}".encode()).hexdigest()[:16]
            con.execute(
                'INSERT INTO events (t, day, kind, path, module, status, ms, visitor, browser, ref, country, "returning", source, region, city) '
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (time.time(), day, kind[:20], path[:200], module[:60], int(status), int(ms),
                 visitor, browser, _ref_host(ref), cc, ret, src, reg, cty),
            )
            con.commit()
    except Exception:  # noqa: BLE001
        pass


def _credentials():
    """(salt, hash) in hex: the server's own (MZDESK_ADMIN_SALT / MZDESK_ADMIN_HASH, see api/admin.py) or the page-lock pair."""
    salt, digest = os.environ.get("MZDESK_ADMIN_SALT", "").strip(), os.environ.get("MZDESK_ADMIN_HASH", "").strip()
    return (salt, digest) if salt and digest else (SALT_HEX, HASH_HEX)


def check_password(password):
    salt, digest = _credentials()
    got = hashlib.pbkdf2_hmac("sha256", str(password or "").encode(), bytes.fromhex(salt), ITERATIONS)
    return hmac.compare_digest(got, bytes.fromhex(digest))


def _workflow_ids() -> frozenset[str]:
    try:
        from mzdesk.spec import PIPELINES
        return frozenset(p["id"] for p in PIPELINES)
    except Exception:  # noqa: BLE001
        return frozenset({"esi_ms2_annotation", "ei_ms_annotation", "targeted_method", "lipid_fragments"})


def _pct(num: int | float, den: int | float) -> float:
    return round(100.0 * num / den, 1) if den else 0.0


def _delta_pct(cur: int | float, prev: int | float) -> float | None:
    if not prev:
        return None
    return round(100.0 * (cur - prev) / prev, 1)


def _window_analytics(con: sqlite3.Connection, d_start: str, d_end: str, workflow_ids: frozenset[str]) -> dict:
    """Compute visitor funnel, growth KPIs, countries, cities, channels, input intent, downloads and task adoption for [d_start, d_end]."""
    rows = con.execute(
        """SELECT t, day, kind, path, module, status, ms, visitor, browser, ref, country, "returning", source, region, city
           FROM events
           WHERE day >= ? AND day <= ? AND browser != 'bot'
           ORDER BY t ASC""",
        (d_start, d_end),
    ).fetchall()

    # Per-visitor state (each visitor hash already rotates daily)
    visitors: dict[str, dict] = {}
    downloads = {"total": 0, "install_sh": 0, "install_ps1": 0, "wheel": 0}
    download_by_country: dict[str, int] = defaultdict(int)
    download_by_city: dict[tuple[str, str, str], int] = defaultdict(int)
    download_visitors: set[str] = set()
    exports = 0
    views = 0
    runs = 0
    succeeded_runs = 0

    intent_runs = {"example": 0, "own": 0, "untracked": 0}
    intent_users: dict[str, set[str]] = {"example": set(), "own": set(), "untracked": set()}
    task_stats: dict[str, dict] = {}

    for _t, _day, kind, path, module, status, ms, visitor, _browser_name, ref, country, ret, source, region, city in rows:
        if kind == "download":
            downloads["total"] += 1
            if module == "install.sh":
                downloads["install_sh"] += 1
            elif module == "install.ps1":
                downloads["install_ps1"] += 1
            elif module == "wheel":
                downloads["wheel"] += 1
            if country:
                download_by_country[country] += 1
            if city:
                download_by_city[(country, region, city)] += 1
            download_visitors.add(visitor)
            continue

        if kind not in ("view", "run", "export"):
            continue

        v = visitors.get(visitor)
        if v is None:
            v = {
                "returning": 0,
                "country": "",
                "region": "",
                "city": "",
                "channel": "",
                "opened_task": False,
                "runs": 0,
                "ok_runs": 0,
                "workflow_ok": False,
                "exported": False,
            }
            visitors[visitor] = v

        if ret:
            v["returning"] = 1
        if country and not v["country"]:
            v["country"] = country
        if city and not v["city"]:
            v["city"] = city
            if region and (not v["region"] or not v["country"] or country == v["country"]):
                v["region"] = region
        elif region and not v["region"]:
            if (not v["country"] or not country or country == v["country"]) and (not v["city"] or not city or city == v["city"]):
                v["region"] = region

        if kind == "view":
            views += 1
            if ref and not v["channel"]:
                v["channel"] = ref
            if path == "/" or path.startswith(("/modules/", "/pipelines/")):
                v["opened_task"] = True
        elif kind == "export":
            exports += 1
            v["exported"] = True
            v["opened_task"] = True
        elif kind == "run":
            runs += 1
            v["opened_task"] = True
            v["runs"] += 1
            ok = int(status) < 400
            if ok:
                succeeded_runs += 1
                v["ok_runs"] += 1
                if module in workflow_ids:
                    v["workflow_ok"] = True
            bucket = source if source in ("example", "own") else "untracked"
            intent_runs[bucket] += 1
            intent_users[bucket].add(visitor)

            ts = task_stats.get(module)
            if ts is None:
                ts = {"users": set(), "runs": 0, "errors": 0, "ms": []}
                task_stats[module] = ts
            ts["users"].add(visitor)
            ts["runs"] += 1
            if not ok:
                ts["errors"] += 1
            ts["ms"].append(int(ms or 0))

    n_visitors = len(visitors)
    returning_visitors = sum(1 for v in visitors.values() if v["returning"])
    new_visitors = n_visitors - returning_visitors
    opened_users = sum(1 for v in visitors.values() if v["opened_task"])
    activated_users = sum(1 for v in visitors.values() if v["runs"] > 0)
    succeeded_users = sum(1 for v in visitors.values() if v["ok_runs"] > 0)
    engaged_users = sum(
        1
        for vis_id, v in visitors.items()
        if v["ok_runs"] > 0 and (v["ok_runs"] >= 2 or v["workflow_ok"] or v["exported"] or vis_id in download_visitors)
    )
    export_users = sum(1 for v in visitors.values() if v["exported"])

    # Country breakdown
    by_cc: dict[str, dict] = {}
    unmapped_visitors = 0
    for v in visitors.values():
        cc = v["country"]
        if not cc:
            unmapped_visitors += 1
            continue
        c = by_cc.get(cc)
        if c is None:
            c = {"visitors": 0, "activated": 0, "runs": 0}
            by_cc[cc] = c
        c["visitors"] += 1
        if v["runs"] > 0:
            c["activated"] += 1
        c["runs"] += v["runs"]
    for cc, dl_cnt in download_by_country.items():
        by_cc.setdefault(cc, {"visitors": 0, "activated": 0, "runs": 0})

    mapped_visitors = n_visitors - unmapped_visitors
    countries = [
        {
            "country": cc,
            "visitors": c["visitors"],
            "share_pct": _pct(c["visitors"], mapped_visitors),
            "activated": c["activated"],
            "activation_pct": _pct(c["activated"], c["visitors"]),
            "runs": c["runs"],
            "downloads": download_by_country.get(cc, 0),
        }
        for cc, c in sorted(by_cc.items(), key=lambda kv: (-kv[1]["visitors"], -kv[1]["runs"], kv[0]))
    ]

    # City breakdown
    by_city: dict[tuple[str, str, str], dict] = {}
    unmapped_city_visitors = 0
    for v in visitors.values():
        cty = v["city"]
        if not cty:
            unmapped_city_visitors += 1
            continue
        key = (v["country"], v["region"], cty)
        entry = by_city.get(key)
        if entry is None:
            entry = {"visitors": 0, "activated": 0, "runs": 0}
            by_city[key] = entry
        entry["visitors"] += 1
        if v["runs"] > 0:
            entry["activated"] += 1
        entry["runs"] += v["runs"]
    for key in download_by_city:
        by_city.setdefault(key, {"visitors": 0, "activated": 0, "runs": 0})

    mapped_city_visitors = n_visitors - unmapped_city_visitors
    cities = [
        {
            "country": cc,
            "region": reg,
            "city": cty,
            "visitors": entry["visitors"],
            "share_pct": _pct(entry["visitors"], mapped_city_visitors),
            "activated": entry["activated"],
            "activation_pct": _pct(entry["activated"], entry["visitors"]),
            "runs": entry["runs"],
            "downloads": download_by_city.get((cc, reg, cty), 0),
        }
        for (cc, reg, cty), entry in sorted(
            by_city.items(),
            key=lambda kv: (-kv[1]["visitors"], -kv[1]["runs"], kv[0][2], kv[0][1], kv[0][0]),
        )
    ]

    # Channel attribution (daily entry referrer -> visitor activation)
    by_ch: dict[str, dict] = {}
    for v in visitors.values():
        ch = v["channel"] or "Direct / None"
        entry = by_ch.get(ch)
        if entry is None:
            entry = {"visitors": 0, "activated": 0, "runs": 0}
            by_ch[ch] = entry
        entry["visitors"] += 1
        if v["runs"] > 0:
            entry["activated"] += 1
        entry["runs"] += v["runs"]
    channels = [
        {
            "channel": ch,
            "visitors": e["visitors"],
            "activated": e["activated"],
            "conversion_pct": _pct(e["activated"], e["visitors"]),
            "runs": e["runs"],
        }
        for ch, e in sorted(by_ch.items(), key=lambda kv: (-kv[1]["visitors"], -kv[1]["runs"], kv[0]))[:15]
    ]

    # Input intent (example vs own input, plus example -> own conversion)
    both_users = len(intent_users["example"] & intent_users["own"])
    intent = {
        "example_runs": intent_runs["example"],
        "example_users": len(intent_users["example"]),
        "own_runs": intent_runs["own"],
        "own_users": len(intent_users["own"]),
        "untracked_runs": intent_runs["untracked"],
        "untracked_users": len(intent_users["untracked"]),
        "example_to_own_users": both_users,
        "example_to_own_pct": _pct(both_users, len(intent_users["example"])),
    }

    # Workflows vs Modules adoption
    tasks = []
    for mod_id, ts in sorted(task_stats.items(), key=lambda kv: (-len(kv[1]["users"]), -kv[1]["runs"], kv[0])):
        n_runs = ts["runs"]
        errs = ts["errors"]
        timings = ts["ms"]
        tasks.append({
            "module": mod_id,
            "kind": "workflow" if mod_id in workflow_ids else "module",
            "users": len(ts["users"]),
            "runs": n_runs,
            "errors": errs,
            "error_pct": _pct(errs, n_runs),
            "avg_ms": round(sum(timings) / n_runs) if n_runs else 0,
            "median_ms": round(statistics.median(timings)) if timings else 0,
        })

    kpis = {
        "visitors": n_visitors,
        "new_visitors": new_visitors,
        "returning_visitors": returning_visitors,
        "views": views,
        "opened_users": opened_users,
        "activated_users": activated_users,
        "activation_rate": _pct(activated_users, n_visitors),
        "succeeded_users": succeeded_users,
        "engaged_users": engaged_users,
        "engaged_rate": _pct(engaged_users, n_visitors),
        "runs": runs,
        "succeeded_runs": succeeded_runs,
        "success_rate": _pct(succeeded_runs, runs),
        "runs_per_activated": round(runs / activated_users, 2) if activated_users else 0.0,
        "exports": exports,
        "export_users": export_users,
        "downloads": downloads,
        "high_intent": downloads["total"] + exports,
    }

    funnel = [
        {"id": "visited", "label": "Visited", "users": n_visitors, "step_pct": 100.0 if n_visitors else 0.0,
         "overall_pct": 100.0 if n_visitors else 0.0, "note": "Unique daily visitors"},
        {"id": "opened", "label": "Opened task", "users": opened_users, "step_pct": _pct(opened_users, n_visitors),
         "overall_pct": _pct(opened_users, n_visitors), "note": "Viewed a module or workflow"},
        {"id": "ran", "label": "Ran task", "users": activated_users, "step_pct": _pct(activated_users, opened_users),
         "overall_pct": _pct(activated_users, n_visitors), "note": "Submitted ≥ 1 computation"},
        {"id": "succeeded", "label": "Succeeded task", "users": succeeded_users, "step_pct": _pct(succeeded_users, activated_users),
         "overall_pct": _pct(succeeded_users, n_visitors), "note": "Completed with HTTP < 400"},
        {"id": "engaged", "label": "Engaged", "users": engaged_users, "step_pct": _pct(engaged_users, succeeded_users),
         "overall_pct": _pct(engaged_users, n_visitors), "note": "≥ 2 ok runs, workflow, export, or local install"},
    ]

    return {
        "kpis": kpis,
        "funnel": funnel,
        "countries": countries,
        "mapped_visitors": mapped_visitors,
        "unmapped_visitors": unmapped_visitors,
        "cities": cities,
        "mapped_city_visitors": mapped_city_visitors,
        "unmapped_city_visitors": unmapped_city_visitors,
        "channels": channels,
        "intent": intent,
        "tasks": tasks,
    }


def summary(days=30):
    """Everything the stats page shows, for the last `days` days (today included) plus prior-window growth comparison."""
    days = max(1, min(int(days), 365))
    today = date.today()
    today_iso = today.isoformat()
    first = (today - timedelta(days=days - 1)).isoformat()
    prev_last = (today - timedelta(days=days)).isoformat()
    prev_first = (today - timedelta(days=2 * days - 1)).isoformat()
    workflow_ids = _workflow_ids()

    with _lock:
        con = _db()
        q = lambda sql, *a: con.execute(sql, a).fetchall()   # noqa: E731
        web_human = "browser != 'bot' AND kind IN ('view', 'run', 'export')"

        def totals(since):
            v, r, u = q(
                f"SELECT SUM(kind='view'), SUM(kind='run'), COUNT(DISTINCT visitor) FROM events WHERE day >= ? AND {web_human}",
                since,
            )[0]
            return {"views": v or 0, "runs": r or 0, "visitors": u or 0}

        cur_win = _window_analytics(con, first, today_iso, workflow_ids)
        prev_win = _window_analytics(con, prev_first, prev_last, workflow_ids)
        cur_k, prev_k = cur_win["kpis"], prev_win["kpis"]

        deltas = {
            key: _delta_pct(cur_k[key], prev_k[key])
            for key in ("visitors", "activated_users", "engaged_users", "runs", "high_intent")
        }
        # Percentage-point changes for rates (e.g. +4.2 pp activation rate)
        rate_deltas = {
            "activation_rate_pp": round(cur_k["activation_rate"] - prev_k["activation_rate"], 1) if prev_k["visitors"] else None,
            "success_rate_pp": round(cur_k["success_rate"] - prev_k["success_rate"], 1) if prev_k["runs"] else None,
            "engaged_rate_pp": round(cur_k["engaged_rate"] - prev_k["engaged_rate"], 1) if prev_k["visitors"] else None,
        }

        out = {
            "days": days,
            "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "totals": {
                "today": totals(today_iso),
                "7d": totals((today - timedelta(days=6)).isoformat()),
                "range": totals(first),
                "all": totals("0000"),
            },
            "daily": [],
            "modules": [
                {"module": m, "runs": n, "errors": e or 0, "avg_ms": round(a or 0)}
                for m, n, e, a in q(
                    """SELECT module, COUNT(*), SUM(status >= 400), AVG(ms)
                       FROM events WHERE kind='run' AND day >= ? AND browser != 'bot'
                       GROUP BY module ORDER BY COUNT(*) DESC""",
                    first,
                )
            ],
            "pages": [
                {"path": p, "views": n}
                for p, n in q(
                    "SELECT path, COUNT(*) FROM events WHERE kind='view' AND day >= ? AND browser != 'bot' "
                    "GROUP BY path ORDER BY COUNT(*) DESC LIMIT 15",
                    first,
                )
            ],
            "referrers": [
                {"host": h, "views": n}
                for h, n in q(
                    "SELECT ref, COUNT(*) FROM events WHERE kind='view' AND ref != '' AND day >= ? AND browser != 'bot' "
                    "GROUP BY ref ORDER BY COUNT(*) DESC LIMIT 10",
                    first,
                )
            ],
            "browsers": [
                {"browser": b, "visitors": n}
                for b, n in q(
                    "SELECT browser, COUNT(DISTINCT visitor) FROM events WHERE day >= ? AND kind != 'download' "
                    "GROUP BY browser ORDER BY 2 DESC",
                    first,
                )
            ],
            "errors": [
                {"time": datetime.fromtimestamp(t, timezone.utc).isoformat(timespec="seconds"), "module": m, "status": s}
                for t, m, s in q(
                    "SELECT t, module, status FROM events WHERE kind='run' AND status >= 400 AND day >= ? ORDER BY t DESC LIMIT 20",
                    first,
                )
            ],
            "growth": {
                "window": {"start": first, "end": today_iso, "prev_start": prev_first, "prev_end": prev_last},
                "current": cur_k,
                "previous": prev_k,
                "deltas": {**deltas, **rate_deltas},
            },
            "funnel": cur_win["funnel"],
            "geography": {
                "mapped_visitors": cur_win["mapped_visitors"],
                "unmapped_visitors": cur_win["unmapped_visitors"],
                "countries": cur_win["countries"],
                "mapped_city_visitors": cur_win["mapped_city_visitors"],
                "unmapped_city_visitors": cur_win["unmapped_city_visitors"],
                "cities": cur_win["cities"],
            },
            "channels": cur_win["channels"],
            "intent": cur_win["intent"],
            "tasks": cur_win["tasks"],
        }

        by_day = {
            d: (v or 0, r or 0, u or 0, act or 0)
            for d, v, r, u, act in q(
                f"""SELECT day, SUM(kind='view'), SUM(kind='run'), COUNT(DISTINCT visitor),
                           COUNT(DISTINCT CASE WHEN kind='run' THEN visitor END)
                    FROM events WHERE day >= ? AND {web_human} GROUP BY day""",
                first,
            )
        }
        for i in range(days):
            d = (today - timedelta(days=days - 1 - i)).isoformat()
            v, r, u, act = by_day.get(d, (0, 0, 0, 0))
            out["daily"].append({"day": d, "views": v, "runs": r, "visitors": u, "activated": act})
    return out
