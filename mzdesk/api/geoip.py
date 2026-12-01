"""Offline IP-to-country lookup (ISO 3166-1 alpha-2) in memory, using Python's standard library only.

Source data: public-domain (CC0) RIR / routing IPv4 (/24) and IPv6 (/48) country allocations, packed into _geoip_data.bin.
Privacy: the client IP is read in memory to look up a two-letter country code and is never stored, logged, or returned.
Private, loopback, link-local, and unallocated addresses return "". Never raises.
"""
from __future__ import annotations

import array
import bisect
import ipaddress
import struct
import threading
import zlib
from itertools import accumulate
from pathlib import Path

DATA_PATH = Path(__file__).with_name("_geoip_data.bin")
_IGNORED_CODES = frozenset({"XX", "ZZ", "T1", "A1", "A2", "O1"})

_lock = threading.Lock()
_table: tuple[tuple[str, ...], array.array, bytes, array.array, bytes] | None = None


def valid_country(code: str | None) -> str:
    """Normalized ISO-3166-1 alpha-2 code ('US', 'CN', 'CA', ...), or '' when missing / placeholder."""
    if not isinstance(code, str):
        return ""
    c = code.strip().upper()
    if len(c) == 2 and c.isascii() and c.isalpha() and c not in _IGNORED_CODES:
        return c
    return ""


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


def lookup_ip(ip: str | None) -> str:
    """ISO-3166-1 alpha-2 country code for an IPv4 or IPv6 address, or '' for private / loopback / unknown."""
    cleaned = _clean_ip(ip)
    if not cleaned:
        return ""
    try:
        addr = ipaddress.ip_address(cleaned)
    except ValueError:
        return ""
    if isinstance(addr, ipaddress.IPv6Address) and addr.ipv4_mapped is not None:
        addr = addr.ipv4_mapped
    if not addr.is_global:
        return ""
    ccs, s4, c4, s6, c6 = _load_table()
    try:
        if isinstance(addr, ipaddress.IPv4Address):
            idx = bisect.bisect_right(s4, int(addr) >> 8) - 1
            return ccs[c4[idx]] if idx >= 0 else ""
        idx = bisect.bisect_right(s6, int(addr) >> 80) - 1
        return ccs[c6[idx]] if idx >= 0 else ""
    except Exception:  # noqa: BLE001
        return ""


def resolve_request_country(request) -> str:
    """Resolve 2-letter country from proxy geo headers first, else client IP in memory. Never raises or logs IPs."""
    if request is None:
        return ""
    try:
        headers = getattr(request, "headers", None)
        if headers is not None:
            for hdr in ("cf-ipcountry", "x-country-code"):
                got = valid_country(headers.get(hdr))
                if got:
                    return got
            for hdr in ("x-real-ip", "x-forwarded-for"):
                raw_ip = _clean_ip(headers.get(hdr))
                if raw_ip:
                    cc = lookup_ip(raw_ip)
                    if cc:
                        return cc
        client = getattr(request, "client", None)
        host = getattr(client, "host", "") if client else ""
        return lookup_ip(host)
    except Exception:  # noqa: BLE001
        return ""
