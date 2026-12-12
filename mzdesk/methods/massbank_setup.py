"""MassBank chromatography setup, run once: python -m mzdesk.methods.massbank_setup

Streams the pinned MassBank/MassBank-data release tarball directly via ``tarfile.open(..., "r|gz")`` without extracting
the ~145k individual ``.txt`` records onto disk. By default only permissive records (``CC0``, ``CC BY``, ``CC BY-SA``;
excluding ``NC`` and ``ND``) with valid ``CH$SMILES``, ``COLUMN_NAME`` and chromatographic conditions are ingested,
deduplicated into canonical virtual methods, and stored as ``massbank_index.npz`` + ``massbank_methods.json`` +
``massbank_entries.npz`` + ``ATTRIBUTION.md`` inside ``massbank_dir()`` (``~/.mzdesk/data/methods/massbank/``).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import statistics
import sys
import tarfile
import time
import urllib.error
import urllib.request
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

import numpy as np

from mzdesk.methods import compound_index as ci
from mzdesk.methods import massbank_methods as mb

COMMIT = "72980b3af504cfd1e89ac54d7698d3da45d85a58"      # MassBank/MassBank-data release 2026.11
RELEASE = "2026.11"
TARBALL_URL = f"https://codeload.github.com/MassBank/MassBank-data/tar.gz/{COMMIT}"
TARBALL_NAME = f"MassBank-data-{COMMIT}.tar.gz"
SETUP_COMMAND = mb.SETUP_COMMAND
MIN_METHODS = 50
_UA = {"User-Agent": "mzdesk-setup"}


# ---------------------------------------------------------------- download (single .tar.gz cache)
def tarball_path(dest_dir=None, commit=COMMIT):
    d = Path(dest_dir) if dest_dir else mb.massbank_dir()
    return d / f"MassBank-data-{commit}.tar.gz"


def fetch_tarball(dest_dir, commit=COMMIT, log=print, timeout=180):
    """Download the pinned MassBank-data .tar.gz into ``dest_dir`` (reused if already cached). Never extracts files."""
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    target = tarball_path(dest_dir, commit)
    if target.is_file() and target.stat().st_size > 1 << 20:
        log(f"MassBank archive already cached at {target} ({target.stat().st_size / 1e6:.1f} MB)")
        return target
    url = f"https://codeload.github.com/MassBank/MassBank-data/tar.gz/{commit}"
    log(f"Downloading {url}")
    part = target.with_name(target.name + ".part")
    try:
        req = urllib.request.Request(url, headers=_UA)
        with urllib.request.urlopen(req, timeout=timeout) as resp, open(part, "wb") as out:
            total = int(resp.headers.get("Content-Length") or 0)
            seen = 0
            next_log = 4 << 20
            while True:
                chunk = resp.read(1 << 20)
                if not chunk:
                    break
                out.write(chunk)
                seen += len(chunk)
                if seen >= next_log:
                    if total > 0:
                        log(f"  {seen / 1e6:.1f} / {total / 1e6:.1f} MB")
                    else:
                        log(f"  {seen / 1e6:.1f} MB downloaded")
                    next_log += 4 << 20
            if total > 0 and seen > 0:
                log(f"  {seen / 1e6:.1f} / {total / 1e6:.1f} MB")
        os.replace(part, target)
    except (urllib.error.URLError, OSError) as exc:
        if part.exists():
            part.unlink(missing_ok=True)
        raise SystemExit(f"Download failed ({exc}). Check the network connection and run again.") from None
    log(f"Downloaded {target.stat().st_size / 1e6:.1f} MB")
    return target


# ---------------------------------------------------------------- licence & field parsers
_ND_RE = re.compile(r"(?:\b|-)ND\b", re.I)
_NC_RE = re.compile(r"(?:\b|-)NC\b", re.I)
_CC_OK_RE = re.compile(r"^(?:CC0(?:\b|\s|$)|CC[\s-]BY(?:\b|-|$))", re.I)


def license_allowed(lic, include_nc=False):
    """Permissive licences (CC0, CC BY, CC BY-SA) by default; optionally include NC when ``include_nc=True``. Always excludes ND."""
    s = re.sub(r"\s+", " ", (lic or "").strip()).upper()
    if not s or _ND_RE.search(s):
        return False
    if not include_nc and _NC_RE.search(s):
        return False
    return bool(_CC_OK_RE.match(s))


_BAD_COL_RE = re.compile(
    r"^(?:n/?a|na|none|-|unknown|direct\s+inject\w*|direct\s+infus\w*|flow\s+inject\w*|no\s+column)\b",
    re.I,
)
_NA_VAL_RE = re.compile(r"^(?:n/?a|na|none|-|unknown)$", re.I)
_CARRIER_ONLY_RE = re.compile(r"^(?:[A-D]\s*:?\s*)?(helium|he|hydrogen|h2|nitrogen|n2|argon|ar)\.?$", re.I)
_CARRIER_WITH_FLOW_RE = re.compile(r"^([A-Za-z0-9]+)\s*[,;]\s*flow(?:\s+rate)?\s*[: ]?\s*(.+)$", re.I)
_DOI_RE = re.compile(r"10\.\d{4,9}/[^\s,;\"'<>]+")
_ZERO_DERIV_RE = re.compile(r"^0\s*(?:TMS|TBDMS|MEOX)\b", re.I)
_DERIV_SPACING_RE = re.compile(r"^(\d+)(TMS|TBDMS|MEOX)\b", re.I)
_GC_INST_RE = re.compile(r"\bGC\b|GCMS|GC-MS", re.I)

_COND_KEYS = (
    "SOLVENT",
    "FLOW_GRADIENT",
    "COLUMN_TEMPERATURE",
    "OVEN_TEMPERATURE",
    "COLUMN_TEMPERATURE_GRADIENT",
    "CARRIER_GAS",
    "RUNNING_BUFFER",
)
_GC_ONLY_KEYS = (
    "OVEN_TEMPERATURE",
    "CARRIER_GAS",
    "COLUMN_TEMPERATURE_GRADIENT",
    "TRANSFERLINE_TEMPERATURE",
    "INJECTION_TEMPERATURE",
    "RETENTION_INDEX",
    "KOVATS_RTI",
)

# RT parsing patterns
_RT_SEC_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*(?:sec\.?|s)\b", re.I)
_RT_MIN_MULTI_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)(?:\s*,\s*(\d+(?:\.\d+)?))+\s*min\.?", re.I)
_RT_MIN_AND_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*min\.?\s+and\s+(\d+(?:\.\d+)?)\s*min\.?", re.I)
_RT_MIN_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*min\.?\b", re.I)
_RT_BARE_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*$")
_RI_NUM_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*$")
_TIME_MIN_RE = re.compile(r"(\d+(?:\.\d+)?)\s*min\b", re.I)
_OVEN_RAMP_RE = re.compile(r"(\d+(?:\.\d+)?)\s*(?:°|o)?\s*C.*?(\d+(?:\.\d+)?)\s*(?:°|o)?\s*C\s*/\s*min.*?(\d+(?:\.\d+)?)\s*(?:°|o)?\s*C", re.I)


def _norm_text(s):
    """Canonical lowercase key for method deduplication (collapses cosmetic unit/punctuation differences)."""
    t = re.sub(r"\s+", " ", (s or "").strip()).lower().rstrip(".")
    if not t:
        return ""
    t = t.replace("×", "x").replace("μ", "u").replace("µ", "u")
    t = re.sub(r"\bmicrometers?\b|\bmicrom\b", "um", t)
    t = re.sub(r"\bmicrol/min\b", "ul/min", t)
    t = re.sub(r"\bml\s+min-1\b", "ml/min", t)
    t = re.sub(r"(\d)\s*(?:°|o)\s*c\b", r"\1 c", t)
    t = re.sub(r"\bmin\s+min\b", "min", t)
    return re.sub(r"\s+", " ", t).strip()


def _norm_solvent(s):
    t = _norm_text(s)
    t = re.sub(r"^(?:mp)?([a-d])\s*:\s*", r"\1 ", t)
    t = re.sub(r"\bmeoh\b", "methanol", t)
    t = re.sub(r"\bacn\b", "acetonitrile", t)
    t = re.sub(r"\bh2o\b", "water", t)
    return re.sub(r"\s+", " ", t).strip()


def _norm_carrier(gas):
    g = _norm_text(gas)
    if g in ("he", "helium"):
        return "helium"
    if g in ("h2", "hydrogen"):
        return "hydrogen"
    if g in ("n2", "nitrogen"):
        return "nitrogen"
    return g


def _max_program_minutes(chrom):
    """Estimated max run time (min) from gradient / oven / analytical time fields, or None."""
    times = []
    for k in ("FLOW_GRADIENT", "COLUMN_TEMPERATURE_GRADIENT", "OVEN_TEMPERATURE", "COLUMN_TEMPERATURE", "ANALYTICAL_TIME"):
        for v in chrom.get(k, ()):
            for m in _TIME_MIN_RE.findall(v):
                times.append(float(m))
            rm = _OVEN_RAMP_RE.search(v)
            if rm:
                t1, rate, t2 = float(rm.group(1)), float(rm.group(2)), float(rm.group(3))
                if rate > 0 and t2 > t1:
                    times.append((t2 - t1) / rate + sum(float(x) for x in _TIME_MIN_RE.findall(v)))
    return max(times) if times else None


def parse_rt_minutes(raw_rt, contributor, max_prog_min=None):
    """Parse AC$CHROMATOGRAPHY RETENTION_TIME (or CE MIGRATION_TIME) into minutes, or None."""
    s = (raw_rt or "").strip()
    if not s or _NA_VAL_RE.match(s):
        return None
    m = _RT_SEC_RE.match(s)
    if m:
        val = float(m.group(1)) / 60.0
        return val if 0.0 < val < 300.0 else None
    m = _RT_MIN_AND_RE.match(s)
    if m:
        val = 0.5 * (float(m.group(1)) + float(m.group(2)))
        return val if 0.0 < val < 300.0 else None
    if _RT_MIN_MULTI_RE.match(s):
        head = s.split("min", 1)[0]
        vals = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", head)]
        if vals:
            val = statistics.median(vals)
            return val if 0.0 < val < 300.0 else None
    m = _RT_MIN_RE.match(s)
    if m:
        val = float(m.group(1))
        return val if 0.0 < val < 300.0 else None
    m = _RT_BARE_RE.match(s)
    if m:
        val = float(m.group(1))
        if contributor == "GL_Sciences_Inc" or (val > 120.0 and (max_prog_min is None or max_prog_min < 60.0)):
            val /= 60.0
        return val if 0.0 < val < 300.0 else None
    return None


def parse_ri(chrom):
    """Return (ri_float_or_None, ri_kind_int) from RETENTION_INDEX / KOVATS_RTI."""
    for v in chrom.get("KOVATS_RTI", ()):
        m = _RI_NUM_RE.match(v.strip())
        if m:
            val = float(m.group(1))
            if 50.0 <= val <= 10000.0:
                return val, mb.RI_KOVATS
    for v in chrom.get("RETENTION_INDEX", ()):
        m = _RI_NUM_RE.match(v.strip())
        if m:
            val = float(m.group(1))
            if 50.0 <= val <= 10000.0:
                return val, mb.RI_GENERIC
    return None, mb.RI_NONE


def _infer_ionization(ionization, inst_type):
    ion = (ionization or "").strip()
    if ion and not _NA_VAL_RE.match(ion):
        return ion
    for token in (inst_type or "").split("-"):
        u = token.strip().upper()
        if u in ("ESI", "APCI", "APPI", "EI", "CI", "FI", "FAB", "MALDI", "FD", "SIMS"):
            return u
    return ""


def _extract_dois(publication, comments):
    dois = []
    seen = set()
    for text in [publication] + list(comments or ()):
        if not text:
            continue
        for hit in _DOI_RE.findall(text):
            d = hit.rstrip(".,;)]}")
            if d and d not in seen:
                seen.add(d)
                dois.append(d)
    return dois


def _clean_deriv(raw):
    s = re.sub(r"\s+", " ", (raw or "").strip())
    if not s or _NA_VAL_RE.match(s) or _ZERO_DERIV_RE.match(s):
        return ""
    return _DERIV_SPACING_RE.sub(r"\1 \2", s)


def parse_record(stream, contributor, *, include_nc=False):
    """Stream-parse one MassBank .txt record strictly up to PK$. Returns a parsed dict or None when filtered out."""
    accession = ""
    lic = ""
    smiles = ""
    names = []
    inst = ""
    inst_type = ""
    pub = ""
    cright = ""
    authors = ""
    comments = []
    ion_mode = ""
    ionization = ""
    ms_type = ""
    helium_flow = ""
    deriv = ""
    chrom = defaultdict(list)

    for raw in stream:
        line = raw.decode("utf-8", errors="replace").rstrip("\r\n")
        if line.startswith("PK$"):
            break
        if line.startswith("DEPRECATED:"):
            return None
        if line.startswith("ACCESSION:"):
            accession = line[10:].strip()
        elif line.startswith("LICENSE:"):
            lic = line[8:].strip()
        elif line.startswith("COPYRIGHT:"):
            cright = line[10:].strip()
        elif line.startswith("AUTHORS:"):
            authors = line[8:].strip()
        elif line.startswith("PUBLICATION:"):
            pub = line[12:].strip()
        elif line.startswith("COMMENT:"):
            comments.append(line[8:].strip())
        elif line.startswith("CH$SMILES:"):
            smiles = line[10:].strip()
        elif line.startswith("CH$NAME:"):
            n = line[8:].strip()
            if n:
                names.append(n)
        elif line.startswith("AC$INSTRUMENT:"):
            inst = line[14:].strip()
        elif line.startswith("AC$INSTRUMENT_TYPE:"):
            inst_type = line[19:].strip()
        elif line.startswith("AC$MASS_SPECTROMETRY:"):
            rest = line[21:].strip()
            if " " in rest:
                k, v = rest.split(None, 1)
                v = v.strip()
                if k == "ION_MODE":
                    ion_mode = v.upper()
                elif k == "IONIZATION":
                    ionization = v
                elif k == "MS_TYPE":
                    ms_type = v
                elif k == "HELIUM_FLOW":
                    helium_flow = v
        elif line.startswith("MS$FOCUSED_ION:"):
            rest = line[15:].strip()
            if rest.startswith("DERIVATIVE_TYPE "):
                deriv = _clean_deriv(rest[16:])
        elif line.startswith("AC$CHROMATOGRAPHY:"):
            rest = line[18:].strip()
            if rest.startswith("COLUMN NAME "):
                k, v = "COLUMN_NAME", rest[12:].strip()
            elif " " in rest:
                k, v = rest.split(None, 1)
                v = v.strip()
            else:
                k, v = rest, ""
            if k == "TRANSFARLINE_TEMPERATURE":
                k = "TRANSFERLINE_TEMPERATURE"
            if v:
                chrom[k].append(v)

    if not license_allowed(lic, include_nc=include_nc):
        return None
    if not smiles or _NA_VAL_RE.match(smiles):
        return None

    cols = [c for c in chrom.get("COLUMN_NAME", ()) if c and not _BAD_COL_RE.match(c)]
    if not cols:
        return None
    column = cols[0]

    # Mode detection: CE-MS | GC-MS | LC-MS
    it_u = inst_type.upper()
    if it_u.startswith("CE-") or "RUNNING_BUFFER" in chrom or "MIGRATION_TIME" in chrom:
        mode = "CE-MS"
    elif (
        it_u.startswith("GC-")
        or "GC" in it_u.split("-")
        or bool(_GC_INST_RE.search(inst))
        or any(k in chrom for k in _GC_ONLY_KEYS)
        or any(_CARRIER_ONLY_RE.match(s) for s in chrom.get("SOLVENT", ()))
    ):
        mode = "GC-MS"
    else:
        mode = "LC-MS"

    # Extract carrier gas & flow rate cleanly for GC-MS (including SOLVENT A Helium, CARRIER_GAS with embedded flow, HELIUM_FLOW)
    raw_solvents = [s for s in chrom.get("SOLVENT", ()) if s and not _NA_VAL_RE.match(s)]
    carrier_gas = ""
    flow_rate = next((v for v in chrom.get("FLOW_RATE", ()) if v and not _NA_VAL_RE.match(v)), "")

    if chrom.get("CARRIER_GAS"):
        cg = chrom["CARRIER_GAS"][0]
        m_cf = _CARRIER_WITH_FLOW_RE.match(cg)
        if m_cf:
            carrier_gas = m_cf.group(1).strip()
            if not flow_rate:
                flow_rate = m_cf.group(2).strip().rstrip(".")
        else:
            carrier_gas = cg

    if mode == "GC-MS":
        kept_solvents = []
        for s in raw_solvents:
            m_gas = _CARRIER_ONLY_RE.match(s)
            if m_gas:
                if not carrier_gas:
                    carrier_gas = m_gas.group(1)
            else:
                kept_solvents.append(s)
        raw_solvents = kept_solvents
        if helium_flow and not flow_rate:
            flow_rate = helium_flow
        if helium_flow and not carrier_gas:
            carrier_gas = "Helium"
        # Canonical display name for He
        if carrier_gas.lower() in ("he", "helium"):
            carrier_gas = "Helium"

    # Condition requirement check
    has_cond = any(
        any(v and not _NA_VAL_RE.match(v) for v in chrom.get(k, ()))
        for k in _COND_KEYS
    ) or bool(carrier_gas)
    ri_val, ri_kind = parse_ri(chrom)
    has_ri = ri_val is not None
    if not has_cond and not (mode == "GC-MS" and has_ri):
        return None

    gradient = next((v for v in chrom.get("FLOW_GRADIENT", ()) if v and not _NA_VAL_RE.match(v)), "")
    running_buffer = next((v for v in chrom.get("RUNNING_BUFFER", ()) if v and not _NA_VAL_RE.match(v)), "")
    sheath_liquid = next((v for v in chrom.get("SHEATH_LIQUID", ()) if v and not _NA_VAL_RE.match(v)), "")
    running_voltage = next((v for v in chrom.get("RUNNING_VOLTAGE", ()) if v and not _NA_VAL_RE.match(v)), "")
    injection_temp = next((v for v in chrom.get("INJECTION_TEMPERATURE", ()) if v and not _NA_VAL_RE.match(v)), "")
    transferline_temp = next((v for v in chrom.get("TRANSFERLINE_TEMPERATURE", ()) if v and not _NA_VAL_RE.match(v)), "")

    temp_raw = next(
        (
            v
            for k in ("OVEN_TEMPERATURE", "COLUMN_TEMPERATURE_GRADIENT", "COLUMN_TEMPERATURE")
            for v in chrom.get(k, ())
            if v and not _NA_VAL_RE.match(v)
        ),
        "",
    )
    if mode == "GC-MS" and temp_raw and not mb._scalar_temp(temp_raw):
        oven_temp, col_temp = temp_raw, ""
    else:
        oven_temp, col_temp = "", temp_raw

    # RT / Migration time
    max_prog = _max_program_minutes(chrom)
    rt_min = None
    if mode == "CE-MS":
        for mt in chrom.get("MIGRATION_TIME", ()):
            rt_min = parse_rt_minutes(mt, contributor, max_prog)
            if rt_min is not None:
                break
    if rt_min is None:
        for rt in chrom.get("RETENTION_TIME", ()):
            rt_min = parse_rt_minutes(rt, contributor, max_prog)
            if rt_min is not None:
                break

    # Deduplication key:
    # (contributor, mode, norm(column), tuple(sorted(norm(solvents))), norm(gradient), norm(flow_rate), norm(temp/oven), norm(carrier_gas))
    solv_parts = mb.format_solvents(raw_solvents) if raw_solvents else ([running_buffer] if running_buffer else [])
    solv_key = tuple(sorted(_norm_solvent(s) for s in solv_parts))
    method_key = (
        contributor,
        mode,
        _norm_text(column),
        solv_key,
        _norm_text(gradient),
        _norm_text(flow_rate),
        _norm_text(temp_raw),
        _norm_carrier(carrier_gas),
    )

    return {
        "method_key": method_key,
        "contributor": contributor,
        "mode": mode,
        "accession": accession,
        "license": lic,
        "smiles": smiles,
        "names": names,
        "column": column,
        "solvents": raw_solvents,
        "gradient": gradient,
        "flow_rate": flow_rate,
        "column_temp": col_temp,
        "oven_temp": oven_temp,
        "carrier_gas": carrier_gas,
        "running_buffer": running_buffer,
        "sheath_liquid": sheath_liquid,
        "running_voltage": running_voltage,
        "injection_temp": injection_temp,
        "transferline_temp": transferline_temp,
        "ion_mode": ion_mode,
        "ionization": _infer_ionization(ionization, inst_type),
        "ms_type": ms_type,
        "instrument": inst,
        "instrument_type": inst_type,
        "publication": pub,
        "dois": _extract_dois(pub, comments),
        "copyright": cright,
        "authors": authors,
        "rt_min": rt_min,
        "ri_val": ri_val,
        "ri_kind": ri_kind,
        "deriv": deriv,
    }


# ---------------------------------------------------------------- streaming scan & aggregation
def scan_tarball(tarball, *, include_nc=False, log=print):
    """Stream-scan a MassBank-data .tar.gz without extracting files.

    Returns ``(methods_list, raw_records, contrib_summary, scan_stats)``.
    """
    started = time.time()
    method_id_of = {}
    method_acc = []
    raw_records = []
    contrib_records = Counter()
    contrib_licenses = defaultdict(set)
    contrib_copyright = {}
    n_scanned = 0

    with tarfile.open(tarball, "r|gz") as tf:
        for member in tf:
            if not member.isfile() or not member.name.endswith(".txt"):
                continue
            parts = member.name.split("/")
            if len(parts) < 3 or parts[1].startswith("."):
                continue
            contributor = parts[1]
            stream = tf.extractfile(member)
            if stream is None:
                continue
            n_scanned += 1
            rec = parse_record(stream, contributor, include_nc=include_nc)
            if rec is None:
                continue

            mkey = rec["method_key"]
            mid = method_id_of.get(mkey)
            if mid is None:
                mid = len(method_acc)
                method_id_of[mkey] = mid
                method_acc.append({
                    "id": mid,
                    "contributor": rec["contributor"],
                    "mode": rec["mode"],
                    "column": rec["column"],
                    "solvents": list(rec["solvents"]),
                    "gradient": rec["gradient"],
                    "flow_rate": rec["flow_rate"],
                    "column_temp": rec["column_temp"],
                    "oven_temp": rec["oven_temp"],
                    "carrier_gas": rec["carrier_gas"],
                    "running_buffer": rec["running_buffer"],
                    "sheath_liquid": rec["sheath_liquid"],
                    "running_voltage": rec["running_voltage"],
                    "injection_temp": rec["injection_temp"],
                    "transferline_temp": rec["transferline_temp"],
                    "ion_modes": set(),
                    "ionizations": Counter(),
                    "ms_types": Counter(),
                    "instruments": Counter(),
                    "instrument_types": Counter(),
                    "licenses": set(),
                    "dois": Counter(),
                    "publications": Counter(),
                    "copyright": rec["copyright"],
                    "accession": rec["accession"],
                    "n_records": 0,
                    "n_compounds": 0,
                })

            ma = method_acc[mid]
            ma["n_records"] += 1
            if rec["ion_mode"]:
                ma["ion_modes"].add(rec["ion_mode"])
            if rec["ionization"]:
                ma["ionizations"][rec["ionization"]] += 1
            if rec["ms_type"]:
                ma["ms_types"][rec["ms_type"]] += 1
            if rec["instrument"]:
                ma["instruments"][rec["instrument"]] += 1
            if rec["instrument_type"]:
                ma["instrument_types"][rec["instrument_type"]] += 1
            if rec["license"]:
                ma["licenses"].add(rec["license"])
            for d in rec["dois"]:
                ma["dois"][d] += 1
            if rec["publication"]:
                ma["publications"][rec["publication"]] += 1
            if not ma["copyright"] and rec["copyright"]:
                ma["copyright"] = rec["copyright"]
            if not ma["injection_temp"] and rec["injection_temp"]:
                ma["injection_temp"] = rec["injection_temp"]
            if not ma["transferline_temp"] and rec["transferline_temp"]:
                ma["transferline_temp"] = rec["transferline_temp"]
            if rec["accession"] and (not ma["accession"] or rec["accession"] < ma["accession"]):
                ma["accession"] = rec["accession"]

            contrib_records[contributor] += 1
            if rec["license"]:
                contrib_licenses[contributor].add(rec["license"])
            if contributor not in contrib_copyright and rec["copyright"]:
                contrib_copyright[contributor] = rec["copyright"]

            raw_records.append((
                rec["smiles"],
                mid,
                rec["rt_min"],
                rec["ri_val"],
                rec["ri_kind"],
                rec["accession"],
                rec["deriv"],
                rec["names"][0] if rec["names"] else "",
            ))

    # Finalize serializable method dicts
    methods = []
    for ma in method_acc:
        methods.append({
            "id": ma["id"],
            "contributor": ma["contributor"],
            "mode": ma["mode"],
            "column": ma["column"],
            "solvents": ma["solvents"],
            "gradient": ma["gradient"],
            "flow_rate": ma["flow_rate"],
            "column_temp": ma["column_temp"],
            "oven_temp": ma["oven_temp"],
            "carrier_gas": ma["carrier_gas"],
            "running_buffer": ma["running_buffer"],
            "sheath_liquid": ma["sheath_liquid"],
            "running_voltage": ma["running_voltage"],
            "injection_temp": ma["injection_temp"],
            "transferline_temp": ma["transferline_temp"],
            "ion_modes": sorted(ma["ion_modes"]),
            "ionizations": [k for k, _ in ma["ionizations"].most_common()],
            "ms_types": [k for k, _ in ma["ms_types"].most_common()],
            "instruments": [k for k, _ in ma["instruments"].most_common(5)],
            "instrument_types": [k for k, _ in ma["instrument_types"].most_common(5)],
            "licenses": sorted(ma["licenses"]),
            "dois": [k for k, _ in ma["dois"].most_common(5)],
            "publications": [k for k, _ in ma["publications"].most_common(3)],
            "copyright": ma["copyright"],
            "accession": ma["accession"],
            "n_records": ma["n_records"],
            "n_compounds": 0,
        })

    contrib_methods = Counter(m["contributor"] for m in methods)
    contrib_summary = [
        {
            "contributor": c,
            "records": contrib_records[c],
            "methods": contrib_methods[c],
            "licenses": sorted(contrib_licenses[c]),
            "copyright": contrib_copyright.get(c, ""),
        }
        for c, _ in contrib_records.most_common()
    ]
    elapsed = time.time() - started
    log(f"Scanned {n_scanned:,} MassBank records -> {len(raw_records):,} qualifying chromatography records in {len(methods)} canonical methods ({elapsed:.1f} s)")
    return methods, raw_records, contrib_summary, {"scanned": n_scanned, "qualifying": len(raw_records), "scan_seconds": elapsed}


# ---------------------------------------------------------------- index build & attribution
def _pick_representative_accession(items, med_rt, med_ri):
    """Pick accession from record closest to median RT (or RI), deterministic tie-break on accession."""
    if med_rt is not None:
        cands = [(abs(rt - med_rt), acc) for rt, _ri, acc in items if rt is not None and acc]
        if cands:
            return min(cands)[1]
    if med_ri is not None:
        cands = [(abs(ri - med_ri), acc) for _rt, ri, acc in items if ri is not None and acc]
        if cands:
            return min(cands)[1]
    accs = [acc for _rt, _ri, acc in items if acc]
    return min(accs) if accs else ""


def build_index(
    tarball,
    out_dir,
    *,
    commit=COMMIT,
    release=RELEASE,
    include_nc=False,
    method=None,
    workers=1,
    log=print,
    cfg=ci.CONFIG,
):
    """Build massbank_index.npz + massbank_methods.json + massbank_entries.npz + ATTRIBUTION.md from a MassBank .tar.gz."""
    tarball, out_dir = Path(tarball), Path(out_dir)
    method = method or ci.best_charge_method()
    if method == ci.METHOD_MOLGPKA and not ci.molgpka_available()[0]:
        raise SystemExit(f"MolGpKa weights are not installed: {ci.molgpka_available()[1]}")
    started = time.time()

    methods, raw_records, contrib_summary, scan_stats = scan_tarball(tarball, include_nc=include_nc, log=log)

    # Normalize unique SMILES once with RDKit (fast, ~2s) so we can compute true per-(key14, method_id) medians.
    t_norm = time.time()
    uniq_smiles = list(dict.fromkeys(r[0] for r in raw_records if r[0]))
    norm_map = {}
    bad_smiles = 0
    for smi in uniq_smiles:
        try:
            n = ci.normalize(smi)
            norm_map[smi] = (n.key14, n.stereo_block, n.smiles)
        except ValueError:
            bad_smiles += 1
    log(f"Normalized {len(norm_map):,}/{len(uniq_smiles):,} unique SMILES ({bad_smiles} invalid) in {time.time() - t_norm:.1f} s")

    # Group by (key14, method_id)
    pair_rts = defaultdict(list)
    pair_ris = defaultdict(list)
    pair_ri_kind = defaultdict(int)
    pair_items = defaultdict(list)        # (rt_min, ri_val, accession)
    pair_derivs = defaultdict(set)
    pair_stereos = defaultdict(dict)      # stereo_block -> canon_smiles
    key_names = defaultdict(Counter)
    method_keys = defaultdict(set)

    skipped_norm = 0
    for smi, mid, rt_min, ri_val, ri_kind, acc, deriv, name in raw_records:
        nm = norm_map.get(smi)
        if nm is None:
            skipped_norm += 1
            continue
        key14, ik2, canon_smi = nm
        pair = (key14, mid)
        if rt_min is not None:
            pair_rts[pair].append(rt_min)
        if ri_val is not None:
            pair_ris[pair].append(ri_val)
            # Prefer Kovats flag if any record in the group carries KOVATS_RTI
            if ri_kind > pair_ri_kind[pair]:
                pair_ri_kind[pair] = ri_kind
        pair_items[pair].append((rt_min, ri_val, acc))
        if deriv:
            pair_derivs[pair].add(deriv)
        pair_stereos[pair].setdefault(ik2, canon_smi)
        if name:
            key_names[key14][name] += 1
        method_keys[mid].add(key14)

    for m in methods:
        m["n_compounds"] = len(method_keys[m["id"]])

    best_name_of = {k: ci.best_name(c) for k, c in key_names.items()}

    # Build aggregated metadata & rows for CompoundIndex
    pair_meta = {}
    rows = []
    for pair in sorted(pair_stereos):
        key14, mid = pair
        rts = pair_rts.get(pair)
        ris = pair_ris.get(pair)
        med_rt = float(statistics.median(rts)) if rts else None
        med_ri = float(statistics.median(ris)) if ris else None
        ri_kind = pair_ri_kind.get(pair, mb.RI_NONE) if med_ri is not None else mb.RI_NONE
        rep_acc = _pick_representative_accession(pair_items[pair], med_rt, med_ri)
        derivs = ", ".join(sorted(pair_derivs.get(pair, ()))[:3])
        pair_meta[pair] = (med_ri if med_ri is not None else float("nan"), ri_kind, rep_acc, derivs)

        # Store median RT in minutes in ent_rt (NaN for GC RI-only or missing RT)
        ent_rt_val = med_rt if med_rt is not None else float("nan")
        bname = best_name_of.get(key14, "")
        for _ik2, canon_smi in sorted(pair_stereos[pair].items()):
            rows.append((canon_smi, mid, ent_rt_val, bname))

    started_idx = time.time()
    last = [0]

    def progress(done, total):
        if done - last[0] >= max(1, total // 10) or done == total:
            last[0] = done
            log(f"  structures {done}/{total} ({time.time() - started_idx:.0f} s)")

    n_lc = sum(1 for m in methods if m["mode"] == "LC-MS")
    n_gc = sum(1 for m in methods if m["mode"] == "GC-MS")
    n_ce = sum(1 for m in methods if m["mode"] == "CE-MS")
    licence_str = mb.LICENCE_NC if include_nc else mb.LICENCE
    meta = {
        "source": mb.SOURCE_NAME,
        "repo": mb.REPO_URL,
        "release": release,
        "commit": commit,
        "licence": licence_str,
        "include_nc": bool(include_nc),
        "built": date.today().isoformat(),
        "n_methods": len(methods),
        "n_lc_methods": n_lc,
        "n_gc_methods": n_gc,
        "n_ce_methods": n_ce,
        "n_records": scan_stats["qualifying"],
    }
    log(f"Building the MassBank index ({len(rows):,} entries, {len(methods)} methods) ...")
    index, skipped_idx, fallbacks = ci.CompoundIndex.build(rows, meta, method, cfg, workers=workers, progress=progress)
    index.meta["skipped_entries"] = skipped_norm + skipped_idx

    # Build aligned sidecar massbank_entries.npz matching index.ent_comp / index.ent_ref
    n_ent = len(index.ent_ref)
    ent_ri = np.full(n_ent, np.nan, dtype=np.float32)
    ent_ri_kind = np.zeros(n_ent, dtype=np.uint8)
    acc_list = [""] * n_ent
    deriv_list = [""] * n_ent
    ik14_str = [bytes(k).decode("ascii") for k in index.ik14]
    for e in range(n_ent):
        pair = (ik14_str[int(index.ent_comp[e])], int(index.ent_ref[e]))
        pm = pair_meta.get(pair)
        if pm is not None:
            ent_ri[e] = pm[0]
            ent_ri_kind[e] = pm[1]
            acc_list[e] = pm[2]
            deriv_list[e] = pm[3]
    ent_acc_packed = ci.Packed.from_list(acc_list)
    ent_deriv_packed = ci.Packed.from_list(deriv_list)

    out_dir.mkdir(parents=True, exist_ok=True)
    index.save(out_dir / mb.INDEX_FILE)

    tmp_entries = out_dir / (mb.ENTRIES_FILE + ".part")
    with open(tmp_entries, "wb") as f:
        np.savez(
            f,
            ent_ri=ent_ri,
            ent_ri_kind=ent_ri_kind,
            ent_acc_blob=ent_acc_packed.blob,
            ent_acc_off=ent_acc_packed.off,
            ent_deriv_blob=ent_deriv_packed.blob,
            ent_deriv_off=ent_deriv_packed.off,
        )
    os.replace(tmp_entries, out_dir / mb.ENTRIES_FILE)

    tmp_methods = out_dir / (mb.METHODS_FILE + ".part")
    with open(tmp_methods, "w", encoding="utf-8") as f:
        json.dump(
            {"release": release, "commit": commit, "include_nc": bool(include_nc), "methods": methods},
            f,
            ensure_ascii=False,
            separators=(",", ":"),
        )
    os.replace(tmp_methods, out_dir / mb.METHODS_FILE)

    index_bytes = sum((out_dir / fn).stat().st_size for fn in (mb.INDEX_FILE, mb.METHODS_FILE, mb.ENTRIES_FILE))
    stats = {
        "methods": len(methods),
        "lc_methods": n_lc,
        "gc_methods": n_gc,
        "ce_methods": n_ce,
        "qualifying_records": scan_stats["qualifying"],
        "entries": n_ent,
        "compounds": len(index),
        "skipped_entries": skipped_norm + skipped_idx,
        "charge_method": method,
        "charge_fallbacks": fallbacks,
        "include_nc": bool(include_nc),
        "index_seconds": time.time() - started_idx,
        "seconds": time.time() - started,
        "index_bytes": index_bytes,
    }
    write_attribution(out_dir, stats, contrib_summary, commit=commit, release=release)
    return stats


def write_attribution(out_dir, stats, contrib_summary, *, commit=COMMIT, release=RELEASE):
    """Write ATTRIBUTION.md alongside the MassBank index for CC BY / CC BY-SA compliance."""
    out_dir = Path(out_dir)
    lic = mb.LICENCE_NC if stats.get("include_nc") else mb.LICENCE
    lines = [
        "# MassBank data used by mzDesk (Known methods page)",
        "",
        f"* Source: {mb.REPO_URL}, release `{release}`, commit `{commit}`",
        f"* Licence filter: {lic} (ND records excluded; NC records {'included via --include-nc' if stats.get('include_nc') else 'excluded by default'}).",
        f"* Citation: {mb.CITATION}",
        f"* Indexed: {stats['qualifying_records']:,} chromatography records -> {stats['methods']} canonical methods "
        f"({stats['lc_methods']} LC-MS, {stats['gc_methods']} GC-MS, {stats['ce_methods']} CE-MS) covering {stats['compounds']:,} unique compounds.",
        "* Derived files (`massbank_index.npz`, `massbank_methods.json`, `massbank_entries.npz`) contain normalized structures, "
        "fingerprints, physicochemical descriptors, deduplicated chromatographic conditions, median retention times/indices, and representative record IDs.",
        "* Each displayed method links back to the original publication DOI or MassBank RecordDisplay page and retains contributor/licence attribution.",
        f"* Built {date.today().isoformat()} with `{stats['charge_method']}` charge classes.",
        "",
        "## Contributors included",
        "",
        "| Contributor | Records | Methods | Licences | Copyright |",
        "| --- | ---: | ---: | --- | --- |",
    ]
    for row in contrib_summary:
        cright = (row.get("copyright") or "").replace("|", "/").strip()
        if len(cright) > 100:
            cright = cright[:99].rstrip() + "…"
        lines.append(
            f"| {row['contributor']} | {row['records']:,} | {row['methods']} | {', '.join(row['licenses'])} | {cright} |"
        )
    (out_dir / "ATTRIBUTION.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------- CLI
def setup(force=False, workers=None, method=None, include_nc=False, clean=False):
    out = mb.massbank_dir()
    tb = tarball_path(out)
    if mb.installed(out) and not force:
        print(f"MassBank index already exists in {out} (use --force to rebuild).")
        if clean and tb.is_file():
            tb.unlink()
            print(f"Removed cached archive {tb}.")
        return out

    started = time.time()
    tb = fetch_tarball(out)
    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    stats = build_index(tb, out, include_nc=include_nc, workers=workers, method=method)
    if stats["methods"] < MIN_METHODS:
        raise SystemExit(f"Only {stats['methods']} MassBank methods found (expected >= {MIN_METHODS}). Delete {tb} and run again.")

    print(
        f"Index: {stats['compounds']:,} compounds, {stats['entries']:,} entries across {stats['methods']} methods "
        f"({stats['lc_methods']} LC, {stats['gc_methods']} GC, {stats['ce_methods']} CE) "
        f"({stats['index_bytes'] / 1e6:.1f} MB) in {stats['seconds']:.1f} s with {workers} workers; "
        f"charge classes: {stats['charge_method']}"
        + (f" ({stats['charge_fallbacks']} structures fell back to functional groups)" if stats["charge_fallbacks"] else "")
        + f"; {stats['skipped_entries']} records skipped."
    )
    if stats["charge_method"] != ci.METHOD_MOLGPKA:
        print(
            "MolGpKa weights are not installed, so the functional-group fallback was used for the charge classes. "
            "Run `python -m mzdesk.platform_fit.pka_setup` and then this command with --force for pKa-based classes."
        )
    if clean and tb.is_file():
        tb.unlink()
        print(f"Removed cached archive {tb}.")
    print(f"MassBank attribution written to {out / 'ATTRIBUTION.md'} (total {time.time() - started:.1f} s).")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Stream pinned MassBank-data release tarball and build the local chromatography index for Known methods."
    )
    ap.add_argument("--force", action="store_true", help="rebuild the index even if it exists (reuses cached archive if present)")
    ap.add_argument("--workers", type=int, default=None, help="processes for structure descriptors (default: CPU count - 1)")
    ap.add_argument("--functional-groups", action="store_true", help="use functional-group charge classes even if MolGpKa is installed")
    ap.add_argument("--include-nc", action="store_true", help="also include non-commercial (CC BY-NC / CC BY-NC-SA) records")
    ap.add_argument("--clean", action="store_true", help="delete the cached .tar.gz archive after the index is built")
    args = ap.parse_args(argv)
    setup(
        force=args.force,
        workers=args.workers,
        method=ci.METHOD_FG if args.functional_groups else None,
        include_nc=args.include_nc,
        clean=args.clean,
    )


if __name__ == "__main__":
    sys.exit(main())
