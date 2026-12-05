"""Offline IP-to-location lookup in memory, with optional MaxMind (.mmdb) city resolution.

Sources:
- Optional city/region/country MMDB database at MZDESK_GEOIP_CITY_DB (e.g. DB-IP City Lite or MaxMind GeoLite2-City),
  opened with maxminddb.MODE_MMAP (fallback MODE_FD / MODE_AUTO) so resident memory stays minimal.
- Built-in fallback: public-domain (CC0) RIR / routing IPv4 (/24) and IPv6 (/48) country allocations in _geoip_data.bin.

Privacy: the client IP is read in memory to resolve country/region/city and is never stored, logged, or returned.
Private, loopback, link-local, and unallocated addresses return empty strings. Never raises.
"""
from __future__ import annotations

import array
import bisect
import ipaddress
import os
import struct
import threading
import zlib
from itertools import accumulate
from pathlib import Path

try:
    import maxminddb  # type: ignore[import-not-found]
except ImportError:  # pragma: no cover - optional server dependency
    maxminddb = None  # type: ignore[assignment]

DATA_PATH = Path(__file__).with_name("_geoip_data.bin")
CITY_DB_ENV = "MZDESK_GEOIP_CITY_DB"
MAX_PLACE_LEN = 80
_IGNORED_CODES = frozenset({"XX", "ZZ", "T1", "A1", "A2", "O1"})

_lock = threading.Lock()
_table: tuple[tuple[str, ...], array.array, bytes, array.array, bytes] | None = None

_city_lock = threading.Lock()
_city_reader = None
_city_reader_sig: tuple[str, int, int] | None = None


def valid_country(code: str | None) -> str:
    """Normalized ISO-3166-1 alpha-2 code ('US', 'CN', 'CA', ...), or '' when missing / placeholder."""
    if not isinstance(code, str):
        return ""
    c = code.strip().upper()
    if len(c) == 2 and c.isascii() and c.isalpha() and c not in _IGNORED_CODES:
        return c
    return ""


def clean_place(value: str | None, max_len: int = MAX_PLACE_LEN) -> str:
    """Sanitize a region or city name (strip control chars, collapse whitespace, cap length)."""
    if not isinstance(value, str):
        return ""
    cleaned = "".join(ch if ch.isprintable() else " " for ch in value)
    collapsed = " ".join(cleaned.split())
    if not collapsed:
        return ""
    return collapsed[:max_len].rstrip()


def _decode_varints(buf: bytes, offset: int, count: int) -> tuple[list[int], int]:
    out = [0] * count
    pos = offset
    for i in range(count):
        b = buf[pos]
        pos += 1
        if b < 0x80:
            out[i] = b
            continue
        val = b & 0x7F
        shift = 7
        while True:
            b = buf[pos]
            pos += 1
            if b < 0x80:
                out[i] = val | (b << shift)
                break
            val |= (b & 0x7F) << shift
            shift += 7
    return out, pos


def _load_table() -> tuple[tuple[str, ...], array.array, bytes, array.array, bytes]:
    global _table
    if _table is not None:
        return _table
    with _lock:
        if _table is not None:
            return _table
        empty = (("",), array.array("I", [0]), b"\x00", array.array("Q", [0]), b"\x00")
        try:
            raw = zlib.decompress(DATA_PATH.read_bytes())
            if len(raw) < 13 or raw[:4] != b"MZG1":
                _table = empty
                return _table
            n_cc, n4, n6 = struct.unpack_from("<BII", raw, 4)
            pos = 13
            ccs = ("", *(raw[pos + i * 2 : pos + i * 2 + 2].decode("ascii") for i in range(n_cc)))
            pos += n_cc * 2
            d4, pos = _decode_varints(raw, pos, n4)
            s4 = array.array("I", accumulate(d4))
            c4 = raw[pos : pos + n4]
            pos += n4
            d6, pos = _decode_varints(raw, pos, n6)
            s6 = array.array("Q", accumulate(d6))
            c6 = raw[pos : pos + n6]
            _table = (ccs, s4, c4, s6, c6)
        except Exception:  # noqa: BLE001 - geo lookup must never break a request
            _table = empty
        return _table


def _close_reader(reader) -> None:
    if reader is not None and hasattr(reader, "close"):
        try:
            reader.close()
        except Exception:  # noqa: BLE001
            pass


def _open_mmdb(path_str: str):
    modes = []
    for attr in ("MODE_MMAP", "MODE_FD", "MODE_AUTO"):
        m = getattr(maxminddb, attr, None)
        if m is not None and m not in modes:
            modes.append(m)
    if not modes:
        return maxminddb.open_database(path_str)
    last_err: Exception | None = None
    for mode in modes:
        try:
            return maxminddb.open_database(path_str, mode=mode)
        except Exception as exc:  # noqa: BLE001
            last_err = exc
    if last_err is not None:
        raise last_err
    return None


def _get_city_reader():
    """Return a cached MMDB reader for MZDESK_GEOIP_CITY_DB, reopening automatically on atomic file swap."""
    global _city_reader, _city_reader_sig
    if maxminddb is None:
        return None
    db_raw = os.environ.get(CITY_DB_ENV, "").strip()
    if not db_raw:
        with _city_lock:
            if _city_reader is not None:
                _close_reader(_city_reader)
                _city_reader = None
                _city_reader_sig = None
        return None
    try:
        st = Path(db_raw).stat()
        if not os.path.isfile(db_raw):
            raise FileNotFoundError(db_raw)
        sig = (db_raw, st.st_ino, st.st_mtime_ns)
    except OSError:
        with _city_lock:
            if _city_reader is not None:
                _close_reader(_city_reader)
                _city_reader = None
                _city_reader_sig = None
        return None

    if _city_reader is not None and _city_reader_sig == sig:
        return _city_reader

    with _city_lock:
        if _city_reader is not None and _city_reader_sig == sig:
            return _city_reader
        _close_reader(_city_reader)
        _city_reader = None
        _city_reader_sig = None
        try:
            _city_reader = _open_mmdb(db_raw)
            _city_reader_sig = sig
        except Exception:  # noqa: BLE001
            _city_reader = None
            _city_reader_sig = None
        return _city_reader


def _pick_name(node) -> str:
    if not isinstance(node, dict):
        return ""
    names = node.get("names")
    if isinstance(names, dict):
        en = clean_place(names.get("en"))
        if en:
            return en
        for val in names.values():
            cand = clean_place(val)
            if cand:
                return cand
    return ""


def _lookup_mmdb(addr_str: str) -> tuple[str, str, str]:
    reader = _get_city_reader()
    if reader is None:
        return ("", "", "")
    try:
        rec = reader.get(addr_str)
    except Exception:  # noqa: BLE001
        return ("", "", "")
    if not isinstance(rec, dict):
        return ("", "", "")
    country_obj = rec.get("country") or {}
    reg_country_obj = rec.get("registered_country") or {}
    cc = valid_country(country_obj.get("iso_code") if isinstance(country_obj, dict) else None)
    if not cc:
        cc = valid_country(reg_country_obj.get("iso_code") if isinstance(reg_country_obj, dict) else None)
    subs = rec.get("subdivisions")
    region = ""
    if isinstance(subs, (list, tuple)) and subs:
        first_sub = subs[0]
        region = _pick_name(first_sub)
        if not region and isinstance(first_sub, dict):
            region = clean_place(first_sub.get("iso_code"))
    city = _pick_name(rec.get("city"))
    return (cc, region, city)


def _lookup_country_bin(addr: ipaddress.IPv4Address | ipaddress.IPv6Address) -> str:
    ccs, s4, c4, s6, c6 = _load_table()
    try:
        if isinstance(addr, ipaddress.IPv4Address):
            idx = bisect.bisect_right(s4, int(addr) >> 8) - 1
            return ccs[c4[idx]] if idx >= 0 else ""
        idx = bisect.bisect_right(s6, int(addr) >> 80) - 1
        return ccs[c6[idx]] if idx >= 0 else ""
    except Exception:  # noqa: BLE001
        return ""


def _clean_ip(text: str | None) -> str:
    if not isinstance(text, str):
        return ""
    s = text.strip()
    if not s:
        return ""
    if "," in s:
        s = s.split(",", 1)[0].strip()
    if s.startswith("[") and "]" in s:
        s = s[1 : s.index("]")]
    elif s.count(":") == 1 and "." in s:
        s = s.rsplit(":", 1)[0]
    return s


def lookup_location(ip: str | None) -> tuple[str, str, str]:
    """Return (country, region, city) in memory for an IPv4 or IPv6 address. Never raises or logs IPs."""
    cleaned = _clean_ip(ip)
    if not cleaned:
        return ("", "", "")
    try:
        addr = ipaddress.ip_address(cleaned)
    except ValueError:
        return ("", "", "")
    if isinstance(addr, ipaddress.IPv6Address) and addr.ipv4_mapped is not None:
        addr = addr.ipv4_mapped
    if not addr.is_global:
        return ("", "", "")

    cc, region, city = _lookup_mmdb(str(addr))
    if not cc:
        cc = _lookup_country_bin(addr)
    return (cc, region, city)


def lookup_ip(ip: str | None) -> str:
    """ISO-3166-1 alpha-2 country code for an IPv4 or IPv6 address, or '' for private / loopback / unknown."""
    return lookup_location(ip)[0]


def _header(headers, *names: str) -> str:
    for name in names:
        val = headers.get(name)
        if val:
            return val
    if isinstance(headers, dict):
        lower = {str(k).lower(): v for k, v in headers.items()}
        for name in names:
            val = lower.get(name)
            if val:
                return val
    return ""


def resolve_request_location(request) -> tuple[str, str, str]:
    """Resolve (country, region, city) from proxy geo headers and/or client IP in memory. Never raises or logs IPs."""
    if request is None:
        return ("", "", "")
    try:
        headers = getattr(request, "headers", None)
        hdr_cc = ""
        hdr_region = ""
        hdr_city = ""
        if headers is not None:
            for hdr in ("cf-ipcountry", "x-country-code"):
                hdr_cc = valid_country(_header(headers, hdr))
                if hdr_cc:
                    break
            hdr_region = clean_place(_header(headers, "cf-region", "x-region"))
            hdr_city = clean_place(_header(headers, "cf-ipcity", "x-city"))
            if hdr_cc and hdr_region and hdr_city:
                return (hdr_cc, hdr_region, hdr_city)

            for hdr in ("x-real-ip", "x-forwarded-for"):
                raw_ip = _clean_ip(_header(headers, hdr))
                if raw_ip:
                    ip_cc, ip_reg, ip_city = lookup_location(raw_ip)
                    if ip_cc or ip_reg or ip_city:
                        cc = hdr_cc or ip_cc
                        same_country = not hdr_cc or ip_cc == hdr_cc
                        reg = hdr_region or (ip_reg if same_country else "")
                        cty = hdr_city or (ip_city if same_country else "")
                        return (cc, reg, cty)

        client = getattr(request, "client", None)
        host = getattr(client, "host", "") if client else ""
        ip_cc, ip_reg, ip_city = lookup_location(host)
        cc = hdr_cc or ip_cc
        same_country = not hdr_cc or ip_cc == hdr_cc
        reg = hdr_region or (ip_reg if same_country else "")
        cty = hdr_city or (ip_city if same_country else "")
        return (cc, reg, cty)
    except Exception:  # noqa: BLE001
        return ("", "", "")


def resolve_request_country(request) -> str:
    """Resolve 2-letter country from proxy geo headers first, else client IP in memory. Never raises or logs IPs."""
    return resolve_request_location(request)[0]
