"""On-demand setup for open CC-BY-4.0 food & pesticide LC-HRMS method datasets.

Run once:
    python -m mzdesk.methods.food_setup

Downloads two CC-BY-4.0 Zenodo datasets into ``~/.mzdesk/data/methods/food/``
(overridable via ``MZDESK_FOOD_DIR`` or ``MZDESK_METHODS_DIR``; NOT bundled in git):
  1. Identificands 2025 QuEChERS LC-HRMS benchmark dataset (594 pesticides / food contaminants,
     DOI 10.5281/zenodo.19135094, CC BY 4.0; LC-Orbitrap RP C18 method from companion paper
     Huérfano Barco et al., Food Chemistry 367, 130714, 2022, DOI 10.1016/j.foodchem.2021.130714).
  2. NORMAN-SLE S26 AAFC Mycotoxins (149 mycotoxins / fungal metabolites,
     DOI 10.5281/zenodo.2648815 / record 7769406, CC BY 4.0; LC-HRMS RP C18 method from
     Renaud & Sumarah, Anal. Bioanal. Chem. 408, 3083–3091, 2016, DOI 10.1007/s00216-016-9391-5).

Builds ``food_index.npz``, ``food_methods.json``, and ``ATTRIBUTION.md``, and also primes the
bundled US FDA Public Domain index cache (`fda_index.npz`).
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import re
import shutil
import sys
import time
import urllib.request
import zipfile
from datetime import date
from pathlib import Path

from mzdesk.methods import compound_index as ci
from mzdesk.methods import fda_food

SETUP_COMMAND = fda_food.SETUP_COMMAND
FORBIDDEN_RE = re.compile(r"\b(?:MRM|SRM|transitions?|collision\s+energ(?:y|ies))\b", re.I)

IDENTIFICANDS_URL = "https://zenodo.org/api/records/19135094/files/Identificands_2025_dataset.zip/content"
IDENTIFICANDS_ZIP = "Identificands_2025_dataset.zip"
IDENTIFICANDS_MEMBER = "Identificands_2025_dataset/reference_db/Compound_Validation_Set.tsv"
IDENTIFICANDS_DOI = "10.5281/zenodo.19135094"
IDENTIFICANDS_PAPER_DOI = "10.1016/j.foodchem.2021.130714"

AAFC_URL = "https://zenodo.org/api/records/7769406/files/AAFC_Mycotoxins_Jan2019.csv/content"
AAFC_CSV = "AAFC_Mycotoxins_Jan2019.csv"
AAFC_CONCEPT_DOI = "10.5281/zenodo.2648815"
AAFC_VERSION_DOI = "10.5281/zenodo.7769406"
AAFC_PAPER_DOI = "10.1007/s00216-016-9391-5"

HTTP_HEADERS = {"User-Agent": "mzDesk-known-methods/1.0"}


def raw_dir(out_dir: Path | None = None) -> Path:
    return (Path(out_dir) if out_dir else fda_food.food_dir()) / "raw"


def _download(url: str, dest: Path, log=print) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 1000:
        log(f"Using cached {dest.name} ({dest.stat().st_size:,} bytes)")
        return dest
    log(f"Downloading {url}")
    last_err = None
    for attempt in range(4):
        part = dest.with_name(dest.name + ".part")
        try:
            req = urllib.request.Request(url, headers=HTTP_HEADERS)
            with urllib.request.urlopen(req, timeout=120) as r, open(part, "wb") as out:
                total = int(r.headers.get("Content-Length") or 0)
                seen = 0
                next_log = 1 << 20
                while True:
                    chunk = r.read(256 << 10)
                    if not chunk:
                        break
                    out.write(chunk)
                    seen += len(chunk)
                    if total > 0 and seen >= next_log:
                        log(f"  {seen / 1e6:.2f} / {total / 1e6:.2f} MB")
                        next_log += 1 << 20
                if total > 0 and seen > 0:
                    log(f"  {seen / 1e6:.2f} / {total / 1e6:.2f} MB")
            part.replace(dest)
            log(f"  saved {dest.name} ({seen:,} bytes)")
            return dest
        except Exception as exc:  # noqa: BLE001
            part.unlink(missing_ok=True)
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise SystemExit(f"Failed to download {url}: {last_err}")


def _decode_safe(raw: bytes) -> str:
    for enc in ("utf-8-sig", "cp1252", "latin-1"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", "replace")


def _num(v) -> float | None:
    try:
        x = float(str(v).strip())
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _is_neg_precursor(prec: str) -> bool:
    s = (prec or "").strip()
    return s.endswith("-") or s.startswith("-") or "-H" in s


def _method_definitions() -> list[dict]:
    """Metadata records indexed by integer ref (0, 1, 2) in food_index.npz."""
    return [
        {
            "id": "identificands_2025_pos",
            "dataset_id": "identificands_2025",
            "label": "Identificands QuEChERS (RP)",
            "test": "Identificands 2025: QuEChERS LC-HRMS Pesticides & Food Contaminants (594 compounds)",
            "column": "Thermo Accucore aQ C18, 2.1 × 100 mm, 2.6 µm, 30 °C",
            "mobile": "A: water/MeOH 98:2 + 5 mM ammonium formate + 0.1% formic; B: MeOH/water 98:2 + 5 mM ammonium formate + 0.1% formic; gradient; 0.3 mL/min",
            "detector": "HRMS (ESI+)",
            "ref_text": f"Identificands 2025 · Zenodo {IDENTIFICANDS_DOI}",
            "url": f"https://doi.org/{IDENTIFICANDS_DOI}",
            "paper_citation": (
                "I. M. Huérfano Barco, J. C. España Amórtegui, J. A. Guerrero Dallos, "
                f"Food Chemistry 367, 130714 (2022), https://doi.org/{IDENTIFICANDS_PAPER_DOI}; "
                f"benchmark dataset by S. González-Mónico (2025), https://doi.org/{IDENTIFICANDS_DOI}."
            ),
            "notes": "QuEChERS extraction of fruits/vegetables; HPLC-ESI-Orbitrap HRMS (DIA); retention times from Compound_Validation_Set.tsv (1.45–13.21 min).",
            "licence": "CC BY 4.0",
        },
        {
            "id": "aafc_s26_pos",
            "dataset_id": "aafc_s26",
            "label": "AAFC Mycotoxins S26 (RP, ESI+)",
            "test": "NORMAN-SLE S26 AAFC Mycotoxins & Fungal Metabolites (LC-HRMS, ESI+)",
            "column": "Agilent RRHD Eclipse Plus C18, 2.0 × 50 mm, 1.8 µm, 35 °C",
            "mobile": "A: water + 0.1% formic; B: ACN + 0.1% formic; 0% B (0–0.5 min) → 100% B (3.5–5.5 min); 0.3 mL/min",
            "detector": "HRMS (ESI+)",
            "ref_text": f"NORMAN-SLE S26 AAFC · Zenodo {AAFC_CONCEPT_DOI}",
            "url": f"https://doi.org/{AAFC_CONCEPT_DOI}",
            "paper_citation": (
                "J. B. Renaud, M. W. Sumarah, Anal. Bioanal. Chem. 408, 3083–3091 (2016), "
                f"https://doi.org/{AAFC_PAPER_DOI}; NORMAN-SLE S26 dataset (v0.1.1, record {AAFC_VERSION_DOI}), "
                f"https://doi.org/{AAFC_CONCEPT_DOI}."
            ),
            "notes": "Orbitrap HRMS (DIA) screening method for mycotoxins and fungal secondary metabolites; 7 min total run.",
            "licence": "CC BY 4.0",
        },
        {
            "id": "aafc_s26_neg",
            "dataset_id": "aafc_s26",
            "label": "AAFC Mycotoxins S26 (RP, ESI−)",
            "test": "NORMAN-SLE S26 AAFC Mycotoxins & Fungal Metabolites (LC-HRMS, ESI−)",
            "column": "Agilent RRHD Eclipse Plus C18, 2.0 × 50 mm, 1.8 µm, 35 °C",
            "mobile": "A: water + 0.1% formic; B: ACN + 0.1% formic; 0% B (0–0.5 min) → 100% B (3.5–5.5 min); 0.3 mL/min",
            "detector": "HRMS (ESI−)",
            "ref_text": f"NORMAN-SLE S26 AAFC · Zenodo {AAFC_CONCEPT_DOI}",
            "url": f"https://doi.org/{AAFC_CONCEPT_DOI}",
            "paper_citation": (
                "J. B. Renaud, M. W. Sumarah, Anal. Bioanal. Chem. 408, 3083–3091 (2016), "
                f"https://doi.org/{AAFC_PAPER_DOI}; NORMAN-SLE S26 dataset (v0.1.1, record {AAFC_VERSION_DOI}), "
                f"https://doi.org/{AAFC_CONCEPT_DOI}."
            ),
            "notes": "Orbitrap HRMS (DIA) screening method for mycotoxins and fungal secondary metabolites in negative ESI; 7 min total run.",
            "licence": "CC BY 4.0",
        },
    ]


def parse_identificands(zip_path: Path) -> list[tuple]:
    """Identificands_2025_dataset.zip -> [(smiles, ref=0, rt, name)]."""
    rows = []
    with zipfile.ZipFile(zip_path) as zf:
        raw = zf.read(IDENTIFICANDS_MEMBER)
    text = _decode_safe(raw)
    for r in csv.DictReader(io.StringIO(text), delimiter="\t"):
        smi = (r.get("SMILES") or "").strip()
        if not smi:
            continue
        rt = _num(r.get("Retention_time_min"))
        name = (r.get("Name") or "").strip()
        rows.append((smi, 0, rt if rt is not None else float("nan"), name))
    return rows


def parse_aafc(csv_path: Path) -> list[tuple]:
    """AAFC_Mycotoxins_Jan2019.csv -> [(smiles, ref=1 or 2, rt, name)]."""
    rows = []
    text = _decode_safe(csv_path.read_bytes())
    for r in csv.DictReader(io.StringIO(text)):
        smi = (r.get("SMILES") or "").strip()
        if not smi:
            continue
        rt = _num(r.get("RETENTION_TIME"))
        name = (r.get("NAME") or "").strip()
        prec = (r.get("PRECURSOR_TYPE") or "").strip()
        ref = 2 if _is_neg_precursor(prec) else 1
        rows.append((smi, ref, rt if rt is not None else float("nan"), name))
    return rows


def _assert_clean(text: str, label: str) -> None:
    m = FORBIDDEN_RE.search(text)
    if m:
        raise RuntimeError(f"Forbidden word {m.group(0)!r} found in {label}")


def build_index(raw_root: Path, out_dir: Path, *, method=None, workers=1, log=print, cfg=ci.CONFIG) -> dict:
    """Build food_index.npz + food_methods.json + ATTRIBUTION.md in ``out_dir``."""
    raw_root, out_dir = Path(raw_root), Path(out_dir)
    method = method or ci.best_charge_method()
    if method == ci.METHOD_MOLGPKA and not ci.molgpka_available()[0]:
        raise SystemExit(f"MolGpKa weights are not installed: {ci.molgpka_available()[1]}")

    started = time.time()
    id_rows = parse_identificands(raw_root / IDENTIFICANDS_ZIP)
    aafc_rows = parse_aafc(raw_root / AAFC_CSV)
    all_rows = id_rows + aafc_rows
    methods = _method_definitions()
    methods[0]["n_rows"] = len(id_rows)
    methods[1]["n_rows"] = sum(1 for r in aafc_rows if r[1] == 1)
    methods[2]["n_rows"] = sum(1 for r in aafc_rows if r[1] == 2)
    log(f"Parsed Identificands ({len(id_rows)} rows) + AAFC Mycotoxins S26 ({len(aafc_rows)} rows).")

    meta = {
        "source": fda_food.SOURCE_OPEN_FOOD,
        "licence": "CC BY 4.0",
        "built": date.today().isoformat(),
        "n_datasets": 2,
        "datasets": [
            {"id": "identificands_2025", "doi": IDENTIFICANDS_DOI, "rows": len(id_rows)},
            {"id": "aafc_s26", "doi": AAFC_CONCEPT_DOI, "version_doi": AAFC_VERSION_DOI, "rows": len(aafc_rows)},
        ],
    }
    log(f"Building the Open Food index ({len(all_rows):,} entries) ...")
    index, skipped, fallbacks = ci.CompoundIndex.build(all_rows, meta, method, cfg, workers=workers)
    index.meta["skipped_entries"] = skipped

    payload = {"built": date.today().isoformat(), "licence": "CC BY 4.0", "methods": methods}
    payload_text = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    _assert_clean(payload_text, fda_food.FOOD_METHODS_FILE)

    out_dir.mkdir(parents=True, exist_ok=True)
    index.save(out_dir / fda_food.FOOD_INDEX_FILE)
    tmp = out_dir / (fda_food.FOOD_METHODS_FILE + ".part")
    tmp.write_text(payload_text, encoding="utf-8")
    os.replace(tmp, out_dir / fda_food.FOOD_METHODS_FILE)

    stats = {
        "identificands_rows": len(id_rows),
        "aafc_rows": len(aafc_rows),
        "entries": len(all_rows),
        "compounds": len(index),
        "skipped_entries": skipped,
        "charge_method": method,
        "charge_fallbacks": fallbacks,
        "seconds": time.time() - started,
        "index_bytes": (out_dir / fda_food.FOOD_INDEX_FILE).stat().st_size + (out_dir / fda_food.FOOD_METHODS_FILE).stat().st_size,
    }
    write_attribution(out_dir, stats)
    return stats


def write_attribution(out_dir: Path, stats: dict) -> None:
    out_dir = Path(out_dir)
    text = (
        "# Open Food & Pesticide LC-HRMS datasets used by mzDesk (Known methods page)\n\n"
        "All datasets in this folder are licensed under **CC BY 4.0** "
        "(https://creativecommons.org/licenses/by/4.0/).\n\n"
        "## 1. Identificands 2025 QuEChERS LC-HRMS Benchmark Dataset\n\n"
        f"* Dataset DOI: https://doi.org/{IDENTIFICANDS_DOI} (Zenodo record 19135094)\n"
        "* Author: Sergio González-Mónico (2025)\n"
        "* Licence: CC BY 4.0\n"
        f"* File used: `{IDENTIFICANDS_MEMBER}` ({stats['identificands_rows']} compounds)\n"
        "* Companion LC-Orbitrap method paper: I. M. Huérfano Barco, J. C. España Amórtegui, "
        "J. A. Guerrero Dallos, *Food Chemistry* 367, 130714 (2022), "
        f"https://doi.org/{IDENTIFICANDS_PAPER_DOI}\n\n"
        "## 2. NORMAN-SLE S26 AAFC Mycotoxins\n\n"
        f"* Dataset DOI: https://doi.org/{AAFC_CONCEPT_DOI} (version record https://doi.org/{AAFC_VERSION_DOI})\n"
        "* Authors: Justin B. Renaud and Mark W. Sumarah (Agriculture and Agri-Food Canada)\n"
        "* Licence: CC BY 4.0\n"
        f"* File used: `{AAFC_CSV}` ({stats['aafc_rows']} compounds)\n"
        "* Companion LC-HRMS method paper: J. B. Renaud and M. W. Sumarah, "
        "*Anal. Bioanal. Chem.* 408, 3083–3091 (2016), "
        f"https://doi.org/{AAFC_PAPER_DOI}\n\n"
        "## Derived local index\n\n"
        f"* Files: `{fda_food.FOOD_INDEX_FILE}` and `{fda_food.FOOD_METHODS_FILE}` "
        f"({stats['compounds']} unique connectivity-key compounds, {stats['entries']} entries).\n"
        f"* Built {date.today().isoformat()} with {stats['charge_method']} charge classes.\n"
    )
    _assert_clean(text, "ATTRIBUTION.md")
    (out_dir / "ATTRIBUTION.md").write_text(text, encoding="utf-8")


def setup(force: bool = False, workers: int | None = None, method: str | None = None, clean: bool = False, out_dir: Path | None = None) -> Path:
    out = Path(out_dir) if out_dir else fda_food.food_dir()
    if fda_food.food_installed(out) and not force:
        print(f"Open Food index already exists in {out} (use --force to rebuild).")
        return out
    rdir = raw_dir(out)
    _download(IDENTIFICANDS_URL, rdir / IDENTIFICANDS_ZIP)
    _download(AAFC_URL, rdir / AAFC_CSV)
    workers = workers or 1
    stats = build_index(rdir, out, method=method, workers=workers)
    print(f"Open Food index: {stats['compounds']} compounds, {stats['entries']} entries "
          f"({stats['index_bytes'] / 1024:.0f} KB) in {stats['seconds']:.1f} s; "
          f"charge classes: {stats['charge_method']}"
          + (f" ({stats['charge_fallbacks']} fallbacks)" if stats["charge_fallbacks"] else "")
          + f"; {stats['skipped_entries']} skipped.")
    if fda_food.DATA_FILE.is_file():
        t0 = time.time()
        fda = fda_food.load_fda()
        print(f"Bundled FDA index ready ({len(fda.index)} compounds, {time.time() - t0:.1f} s).")
    if clean:
        shutil.rmtree(rdir, ignore_errors=True)
        print(f"Removed {rdir}.")
    print(f"Licence: CC BY 4.0 (full attribution in {out / 'ATTRIBUTION.md'}).")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Download CC-BY-4.0 Zenodo food & pesticide LC-HRMS datasets and build the local mzDesk index.")
    ap.add_argument("--force", action="store_true", help="rebuild the index even if it already exists")
    ap.add_argument("--workers", type=int, default=1, help="worker processes for structure descriptors (default: 1)")
    ap.add_argument("--functional-groups", action="store_true", help="use functional-group charge classes even if MolGpKa is installed")
    ap.add_argument("--clean", action="store_true", help="delete raw downloaded archives after building the index")
    args = ap.parse_args(argv)
    setup(args.force, args.workers, ci.METHOD_FG if args.functional_groups else None, args.clean)
    return 0


if __name__ == "__main__":
    sys.exit(main())
