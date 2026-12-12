"""US EPA and CDC/NIOSH official analytical methods (bundled, mzdesk/data/known_methods/epa_niosh_methods.jsonl.gz).

100% US Federal Public Domain (17 U.S.C. § 105): US EPA SW-846, Drinking Water, Clean Water Act,
and PFAS LC/GC methods paired with CDC/NIOSH Manual of Analytical Methods (NMAM 5th & 4th ed.).
One JSONL record per analytical method; each record lists its RDKit-validated target analytes.
This module builds and caches a ``CompoundIndex`` (``epa_niosh_index.npz`` in ``ci.methods_dir()``)
and formats standardized method dicts via ``entries_for_compound()``.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path

from mzdesk.methods import compound_index as ci

DATA_FILE = Path(__file__).resolve().parents[1] / "data" / "known_methods" / "epa_niosh_methods.jsonl.gz"
CACHE_FILE = "epa_niosh_index.npz"
SOURCE_NAME = "EPA & NIOSH"
LICENCE_NOTE = (
    "Data: US EPA analytical methods (SW-846, CWA, DW, PFAS) and CDC/NIOSH NMAM "
    "(US Federal Public Domain, 17 U.S.C. § 105)."
)


@dataclass
class EpaNioshLib:
    index: ci.CompoundIndex
    records: list[dict]

    def status_text(self) -> str:
        n_epa = sum(1 for r in self.records if r.get("agency") == "EPA")
        n_niosh = sum(1 for r in self.records if r.get("agency") == "NIOSH")
        return f"{n_epa} EPA + {n_niosh} NIOSH LC / GC methods ({len(self.index)} compounds)"

    def licence_note(self) -> str:
        return LICENCE_NOTE


_cache: dict[tuple, EpaNioshLib] = {}


def installed(path: Path | str = DATA_FILE) -> bool:
    """True when the bundled EPA & NIOSH dataset file is present."""
    return Path(path).is_file()


def _sha(path: Path | str) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_records(path: Path | str = DATA_FILE) -> list[dict]:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


def _rows(records: list[dict]) -> list[tuple]:
    """(smiles, record_idx, nan, name, role) for every analyte structure in the dataset."""
    rows: list[tuple] = []
    for i, r in enumerate(records):
        seen: set[str] = set()
        for a in r.get("analytes") or []:
            smiles = a.get("smiles")
            if smiles and smiles not in seen:
                seen.add(smiles)
                rows.append((smiles, i, float("nan"), a.get("name") or "", 0))
    return rows


def load(path: Path | str = DATA_FILE, cache_dir: Path | str | None = None) -> EpaNioshLib | None:
    """Load EPA & NIOSH records and their CompoundIndex (cached in ``cache_dir`` / ``epa_niosh_index.npz``)."""
    path = Path(path)
    if not path.is_file():
        return None
    cache_root = Path(cache_dir) if cache_dir else ci.methods_dir()
    method = ci.best_charge_method()
    key = (str(path), path.stat().st_mtime_ns, method, str(cache_root))
    if key in _cache:
        return _cache[key]

    records = load_records(path)
    sha = _sha(path)
    cache = cache_root / CACHE_FILE
    index = None
    if cache.is_file():
        try:
            cached = ci.CompoundIndex.load(cache)
            m = cached.meta
            if m.get("data_sha") == sha and m.get("charge_method") == method and m.get("schema") == ci.SCHEMA:
                cached.check()
                index = cached
        except Exception:  # noqa: BLE001 - unreadable or stale cache: rebuild
            index = None

    if index is None:
        index, _skipped, _fallbacks = ci.CompoundIndex.build(
            _rows(records),
            {"source": SOURCE_NAME, "data_sha": sha},
            method,
            dedupe_refs=True,
        )
        try:
            index.save(cache)
        except OSError:
            pass  # read-only home: keep it in memory only

    lib = EpaNioshLib(index=index, records=records)
    _cache.clear()
    _cache[key] = lib
    return lib


# ----------------------------------------------------------------------------
# Standardized method dict formatting
# ----------------------------------------------------------------------------
_GC_PREFIX = re.compile(r"^GC(?:\b|-)", re.I)


def column_text(r: dict) -> str:
    col = (r.get("column") or "").strip()
    if not col:
        return "GC · capillary column" if r.get("technique") == "GC" else "—"
    if r.get("technique") == "GC" and not _GC_PREFIX.match(col):
        return f"GC · {col}"
    return col


def mobile_phase_text(r: dict) -> str:
    return (r.get("mobile") or "").strip() or "—"


def detector_text(r: dict) -> str:
    return (r.get("detector") or "").strip() or "—"


def reference(r: dict) -> tuple[str, str | None]:
    agency = r.get("agency") or "EPA"
    mid = r.get("method_id") or ""
    edition = (r.get("edition") or "").strip()
    href = (r.get("pdf_url") or "").strip() or None
    if agency == "EPA":
        m_grp = re.match(r"^(\d+(?:\.\d+)?)-G(\d+)$", mid)
        if m_grp:
            base = f"US EPA Method {m_grp.group(1)} (Group {m_grp.group(2)})"
        else:
            base = f"US EPA Method {mid}"
        text = f"{base}, {edition}" if edition else base
    else:
        ed = edition or "NMAM"
        text = f"CDC/NIOSH {ed}, Method {mid}"
    return text, href


def _help_lines(r: dict, ref_text: str) -> list[str]:
    lines: list[str] = []
    title = (r.get("title") or "").strip()
    if title:
        lines.append(f"Method: {r.get('label') or r.get('method_id')} — {title}")
    lines.append(f"Reference: {ref_text}")
    matrix = (r.get("matrix") or "").strip()
    if matrix:
        lines.append(f"Matrix: {matrix}")
    notes = (r.get("notes") or "").strip()
    if notes:
        lines.append(notes)
    return lines


def _is_ms(detector: str) -> bool:
    return (detector or "").strip().upper().startswith("MS")


def _entry_sort_key(r: dict) -> tuple:
    ms_rank = 0 if _is_ms(r.get("detector") or "") else 1
    agency_rank = 0 if r.get("agency") == "EPA" else 1
    mid = r.get("method_id") or ""
    m = re.match(r"^(\d+)(?:\.(\d+))?(.*)$", mid)
    num_key = (int(m.group(1)), int(m.group(2) or 0), m.group(3)) if m else (999999, 0, mid)
    return (ms_rank, agency_rank, num_key)


def entries_for_compound(lib: EpaNioshLib, comp_idx: int) -> list[dict]:
    """Return standardized method dicts for compound row ``comp_idx`` in ``lib``."""
    refs, _rts, ik2 = lib.index.entries(comp_idx)
    by_rec: dict[int, set[str]] = {}
    for rec_i, k in zip(refs, ik2):
        idx = int(rec_i)
        by_rec.setdefault(idx, set()).add(bytes(k).decode("ascii"))

    ordered_ids = sorted(by_rec.keys(), key=lambda i: _entry_sort_key(lib.records[i]))
    out: list[dict] = []
    for idx in ordered_ids:
        r = lib.records[idx]
        agency = r.get("agency") or "EPA"
        mid = r.get("method_id") or ""
        ref = reference(r)
        out.append({
            "source": agency,
            "badge_tone": "jp" if agency == "EPA" else "warn",
            "label": r.get("label") or f"{agency} {mid}",
            "test": (r.get("title") or r.get("label") or f"{agency} {mid}").strip(),
            "column": column_text(r),
            "mobile": mobile_phase_text(r),
            "detector": detector_text(r),
            "rt": None,
            "is_lc_rt_min": False,
            "reference": ref,
            "stereo_blocks": by_rec[idx],
            "help": _help_lines(r, ref[0]),
            "group_key": f"{agency}:{mid}",
            "monograph": None,
        })
    return out
