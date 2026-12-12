"""US FDA (bundled Public Domain) & Open Food / Pesticide (on-demand CC-BY-4.0) method libraries.

Two complementary method sources for the Known methods page:
  1. Bundled US FDA Public Domain library (`mzdesk/data/known_methods/fda_methods.jsonl.gz`,
     17 U.S.C. § 105): Foods Program Compendium / CAM (C-002.01 PAHs, C-003.03 Mycotoxins,
     C-004.04 Sulfites, C-005.03 Pentobarbital, C-010.03 30 PFAS, C-011.01 Chloramphenicol &
     Nitrofurans, C-012.01 4 Antibiotics, C-013.01 Glyphosate & related), LIB 4422 (Melamine &
     Cyanuric acid), and historical 1999 PAM Vol. I Appendix I PESTDATA GC RRT/c tables.
     Always available; compound index cached as `fda_index.npz` in `ci.methods_dir()`.
  2. Optional on-demand Open Food / QuEChERS CC-BY-4.0 library (`~/.mzdesk/data/methods/food/`):
     Identificands QuEChERS LC-HRMS (Zenodo 10.5281/zenodo.19135094) + NORMAN-SLE S26 AAFC
     Mycotoxins (Zenodo 10.5281/zenodo.2648815). Built via ``python -m mzdesk.methods.food_setup``.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path

from mzdesk.methods import compound_index as ci

SOURCE_NAME = "FDA & Food"
SOURCE_FDA = "FDA"
SOURCE_OPEN_FOOD = "OpenFood"
SETUP_COMMAND = "python -m mzdesk.methods.food_setup"

DATA_FILE = Path(__file__).resolve().parents[1] / "data" / "known_methods" / "fda_methods.jsonl.gz"
FDA_CACHE_FILE = "fda_index.npz"
FOOD_INDEX_FILE = "food_index.npz"
FOOD_METHODS_FILE = "food_methods.json"

FDA_LICENCE_NOTE = (
    "Data: US FDA Foods Program Compendium (CAM), LIB 4422, and PAM Vol. I (3rd Ed., 1999) "
    "Appendix I PESTDATA; US Federal Public Domain (17 U.S.C. § 105)."
)
OPEN_FOOD_LICENCE_NOTE = (
    "Data: Identificands QuEChERS LC-HRMS (Zenodo 10.5281/zenodo.19135094) and "
    "AAFC Mycotoxins S26 (Zenodo 10.5281/zenodo.2648815), CC BY 4.0."
)


def food_dir() -> Path:
    """Local folder for the on-demand CC-BY-4.0 Open Food index. MZDESK_FOOD_DIR overrides it."""
    return Path(os.environ.get("MZDESK_FOOD_DIR") or ci.methods_dir() / "food")


def food_installed(path=None) -> bool:
    d = Path(path) if path else food_dir()
    return (d / FOOD_INDEX_FILE).is_file() and (d / FOOD_METHODS_FILE).is_file()


installed = food_installed


@dataclass
class FdaLib:
    """Bundled US Federal Public Domain FDA method library (CAM + LIB 4422 + PAM I PESTDATA)."""
    index: ci.CompoundIndex
    records: list
    meta: dict

    @property
    def source_key(self) -> str:
        return SOURCE_FDA

    def status_text(self) -> str:
        n_cam = sum(1 for r in self.records if r.get("collection") in ("CAM", "LIB"))
        n_pam = sum(1 for r in self.records if r.get("collection") == "PAM1")
        return f"{n_cam} FDA CAM/LIB methods + {n_pam} PAM I GC pesticides ({len(self.index)} compounds)"

    def licence_note(self) -> str:
        return FDA_LICENCE_NOTE

    def entries_for_compound(self, comp_idx: int) -> list[dict]:
        return entries_for_compound(self, comp_idx)


@dataclass
class OpenFoodLib:
    """Optional on-demand CC-BY-4.0 Zenodo Food / QuEChERS LC-HRMS method library."""
    index: ci.CompoundIndex
    methods: list
    meta: dict

    @property
    def source_key(self) -> str:
        return SOURCE_OPEN_FOOD

    def status_text(self) -> str:
        n_ds = self.meta.get("n_datasets") or len({m.get("dataset_id") for m in self.methods})
        return f"{len(self.index)} compounds across {n_ds} CC-BY-4.0 food/pesticide datasets"

    def licence_note(self) -> str:
        return OPEN_FOOD_LICENCE_NOTE

    def entries_for_compound(self, comp_idx: int) -> list[dict]:
        return entries_for_compound(self, comp_idx)


@dataclass
class FdaFoodLib:
    """Combined view holding always-available FDA Public Domain lib + optional OpenFood CC-BY-4.0 lib."""
    fda: FdaLib
    open_food: OpenFoodLib | None

    @property
    def libs(self) -> list:
        return [self.fda] + ([self.open_food] if self.open_food is not None else [])

    def status_text(self) -> str:
        if self.open_food is None:
            return f"{self.fda.status_text()}; OpenFood not installed (run {SETUP_COMMAND})"
        return f"{self.fda.status_text()}; {self.open_food.status_text()}"

    def licence_note(self) -> str:
        if self.open_food is None:
            return self.fda.licence_note()
        return f"{self.fda.licence_note()} {self.open_food.licence_note()}"


_fda_cache: dict = {}
_food_cache: dict = {}


def _sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_fda_records(path=DATA_FILE) -> list[dict]:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


def _fda_rows(records: list[dict]) -> list[tuple]:
    rows = []
    for i, r in enumerate(records):
        for a in r.get("analytes") or []:
            smi = a.get("smiles")
            if not smi:
                continue
            rt = a.get("rt")
            rt_val = float(rt) if rt is not None and math.isfinite(float(rt)) else float("nan")
            rows.append((smi, i, rt_val, a.get("name") or "", 0))
    return rows


def load_fda(path=DATA_FILE, cache_dir=None) -> FdaLib:
    """Load bundled US Federal Public Domain FDA methods and their cached CompoundIndex."""
    path = Path(path)
    cache_dir = Path(cache_dir) if cache_dir else ci.methods_dir()
    method = ci.best_charge_method()
    key = (str(path), path.stat().st_mtime_ns, method, str(cache_dir))
    if key in _fda_cache:
        return _fda_cache[key]
    records = load_fda_records(path)
    sha = _sha(path)
    cache = cache_dir / FDA_CACHE_FILE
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
            _fda_rows(records),
            {"source": SOURCE_FDA, "data_sha": sha, "licence": "US Federal Public Domain (17 U.S.C. § 105)"},
            method,
            dedupe_refs=True,
        )
        try:
            index.save(cache)
        except OSError:
            pass
    lib = FdaLib(index=index, records=records, meta=index.meta)
    _fda_cache.clear()
    _fda_cache[key] = lib
    return lib


def load_open_food(path=None) -> OpenFoodLib | None:
    """Load installed CC-BY-4.0 Open Food / QuEChERS index, or None when food_setup has not been run."""
    d = Path(path) if path else food_dir()
    if not food_installed(d):
        return None
    stamp = ((d / FOOD_INDEX_FILE).stat().st_mtime_ns, (d / FOOD_METHODS_FILE).stat().st_mtime_ns)
    hit = _food_cache.get(str(d))
    if hit and hit[0] == stamp:
        return hit[1]
    index = ci.CompoundIndex.load(d / FOOD_INDEX_FILE)
    with open(d / FOOD_METHODS_FILE, encoding="utf-8") as f:
        payload = json.load(f)
    lib = OpenFoodLib(index=index, methods=payload["methods"], meta=index.meta)
    _food_cache[str(d)] = (stamp, lib)
    return lib


def load(fda_path=DATA_FILE, cache_dir=None, food_path=None) -> FdaFoodLib:
    """Load bundled FDA Public Domain lib + optional installed CC-BY-4.0 OpenFood lib."""
    return FdaFoodLib(fda=load_fda(fda_path, cache_dir), open_food=load_open_food(food_path))


def load_all(fda_path=DATA_FILE, cache_dir=None, food_path=None) -> list:
    """Return all available CompoundIndex-backed libs ([FdaLib] or [FdaLib, OpenFoodLib])."""
    return load(fda_path, cache_dir, food_path).libs


# ---------------------------------------------------------------- Formatting & standardized entries
def _fmt_rrt_vals(vals: list[float], limit: int = 3) -> str:
    shown = [f"{v:g}" for v in vals[:limit]]
    return "/".join(shown) + ("/…" if len(vals) > limit else "")


def _pam_rt_text(rrt_c: dict[str, list[float]]) -> str | None:
    parts = []
    for col in ("OV-101", "OV-17", "OV-225"):
        vals = rrt_c.get(col)
        if vals:
            parts.append(f"{_fmt_rrt_vals(vals, limit=2)} ({col})")
    return "RRT/c " + ", ".join(parts) if parts else None


def _pam_help_lines(rec: dict) -> list[str]:
    lines = [
        f"Test: {rec.get('title') or rec.get('label')}",
        f"Reference: {rec.get('ref_text')} — US FDA Pesticide Analytical Manual Vol. I, 3rd Ed. (1999, Transmittal 2000-1).",
        "Historical 1999 PAM I GC data: RRT/c values are relative to chlorpyrifos (RRT/c = 1.00) on packed or wide-bore capillary columns (Section 302 DG1–DG19).",
    ]
    rrt_full = []
    for col in ("OV-101", "OV-17", "OV-225"):
        vals = (rec.get("rrt_c") or {}).get(col)
        if vals:
            rrt_full.append(f"{col}: {', '.join(f'{v:g}' for v in vals)}")
    if rrt_full:
        lines.append("RRT/c (rel. chlorpyrifos): " + "; ".join(rrt_full) + ".")
    if rec.get("detector_details"):
        lines.append("GC detectors: " + "; ".join(rec["detector_details"]) + ".")
    if rec.get("responses"):
        lines.append(f"Printed PAM responses (ng for 50% FSD): {rec['responses']}.")
    if rec.get("formula_printed"):
        lines.append(f"Formula check: printed {rec['formula_printed']} matches RDKit parent {rec.get('formula_rdkit') or rec['formula_printed']}.")
    lines.append("Licence: US Federal Public Domain (17 U.S.C. § 105).")
    return lines


def _cam_help_lines(rec: dict, analyte_notes: list[str]) -> list[str]:
    lines = [
        f"Test: {rec.get('method_id')}: {rec.get('title')}",
        f"Reference: {rec.get('ref_text')} ({rec.get('program_area') or 'US FDA Foods Program'}).",
    ]
    if rec.get("matrices"):
        lines.append(f"Validated matrices: {rec['matrices']}.")
    if rec.get("notes"):
        lines.append(f"Method notes: {rec['notes']}")
    for n in analyte_notes:
        lines.append(f"Analyte note: {n}")
    lines.append("Licence: US Federal Public Domain (17 U.S.C. § 105).")
    return lines


def _fda_entries(lib: FdaLib, comp_idx: int) -> list[dict]:
    refs, rts, ik2 = lib.index.entries(comp_idx)
    comp_key14 = bytes(lib.index.ik14[comp_idx]).decode("ascii")
    grouped: dict[int, tuple[list[float], set[str]]] = {}
    for ref, rt, k in zip(refs, rts, ik2):
        rec = grouped.setdefault(int(ref), ([], set()))
        if math.isfinite(float(rt)):
            rec[0].append(float(rt))
        rec[1].add(bytes(k).decode("ascii"))

    # Modern CAM / LIB methods before historical 1999 PAM I GC entries
    def sort_key(item):
        ref_i = item[0]
        r = lib.records[ref_i]
        tier = 0 if r.get("collection") in ("CAM", "LIB") else 1
        return (tier, ref_i)

    out = []
    for ref_i, (rt_vals, stereo_blocks) in sorted(grouped.items(), key=sort_key):
        r = lib.records[ref_i]
        coll = r.get("collection")
        if coll == "PAM1":
            rt_str = _pam_rt_text(r.get("rrt_c") or {})
            is_lc_rt = False
            help_lines = _pam_help_lines(r)
            test_name = r.get("title") or r.get("label") or ""
        else:
            # Find matching analyte entry/entries for per-analyte rt_text or notes
            matching_analytes = [
                a for a in (r.get("analytes") or [])
                if (a.get("inchikey") or "")[:14] == comp_key14
            ]
            rt_overrides = [a["rt_text"] for a in matching_analytes if a.get("rt_text")]
            analyte_notes = list(dict.fromkeys(a["note"] for a in matching_analytes if a.get("note")))
            if rt_overrides:
                rt_str = " / ".join(dict.fromkeys(rt_overrides))
                is_lc_rt = True
            else:
                rt_str = ci.rt_text(rt_vals)
                is_lc_rt = rt_str is not None
            help_lines = _cam_help_lines(r, analyte_notes)
            test_name = f"FDA {r.get('method_id')}: {r.get('title')}"
        out.append({
            "source": SOURCE_FDA,
            "badge_tone": "jp",
            "label": r.get("label") or r.get("method_id") or "FDA",
            "test": test_name,
            "column": r.get("column") or "—",
            "mobile": r.get("mobile") or "—",
            "detector": r.get("detector") or "—",
            "rt": rt_str,
            "is_lc_rt_min": is_lc_rt,
            "reference": (r.get("ref_text") or r.get("method_id") or "US FDA", r.get("url")),
            "stereo_blocks": stereo_blocks,
            "help": help_lines,
            "group_key": (SOURCE_FDA, r.get("record_id") or ref_i),
            "monograph": None,
        })
    return out


def _open_food_entries(lib: OpenFoodLib, comp_idx: int) -> list[dict]:
    refs, rts, ik2 = lib.index.entries(comp_idx)
    grouped: dict[int, tuple[list[float], set[str]]] = {}
    for ref, rt, k in zip(refs, rts, ik2):
        rec = grouped.setdefault(int(ref), ([], set()))
        if math.isfinite(float(rt)):
            rec[0].append(float(rt))
        rec[1].add(bytes(k).decode("ascii"))

    out = []
    for ref_i, (rt_vals, stereo_blocks) in sorted(grouped.items()):
        m = lib.methods[ref_i]
        rt_str = ci.rt_text(rt_vals)
        help_lines = [
            f"Test: {m.get('test') or m.get('label')}",
            f"Reference: {m.get('ref_text')} ({m.get('url')}).",
        ]
        if m.get("paper_citation"):
            help_lines.append(f"Companion method paper: {m['paper_citation']}")
        if m.get("notes"):
            help_lines.append(f"Method notes: {m['notes']}")
        help_lines.append(f"Licence: {m.get('licence') or 'CC BY 4.0'}.")
        out.append({
            "source": SOURCE_OPEN_FOOD,
            "badge_tone": "good",
            "label": m.get("label") or m.get("id") or "OpenFood",
            "test": m.get("test") or m.get("label") or "",
            "column": m.get("column") or "—",
            "mobile": m.get("mobile") or "—",
            "detector": m.get("detector") or "HRMS",
            "rt": rt_str,
            "is_lc_rt_min": rt_str is not None,
            "reference": (m.get("ref_text") or m.get("label") or "Zenodo", m.get("url")),
            "stereo_blocks": stereo_blocks,
            "help": help_lines,
            "group_key": (SOURCE_OPEN_FOOD, m.get("id") or ref_i),
            "monograph": None,
        })
    return out


def entries_for_compound(lib, comp_idx: int) -> list[dict]:
    """Standardized method dicts for one compound row in either FdaLib or OpenFoodLib."""
    if isinstance(lib, FdaLib):
        return _fda_entries(lib, comp_idx)
    if isinstance(lib, OpenFoodLib):
        return _open_food_entries(lib, comp_idx)
    raise TypeError(f"Expected FdaLib or OpenFoodLib, got {type(lib).__name__}")
