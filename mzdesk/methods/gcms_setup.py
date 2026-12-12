"""GC-MS metabolomics library setup (run once): python -m mzdesk.methods.gcms_setup

Downloads five clean open-license GC-MS reference libraries (~2.8 MB total):
  1. MoNA "Libraries - RTX5 Fiehnlib" (CC BY 4.0)
  2. MoNA "Libraries - Volatile FiehnLib" (CC BY 4.0)
  3. MoNA "Libraries - Experimental GC-HRMS EI Spectral Library for Honey Bee and Dairy Compounds" (CC BY 4.0)
  4. Zenodo 11649994 FukusakiLab H2 library (CC BY 4.0)
  5. Zenodo 11649994 FukusakiLab He library (CC BY-SA / CC BY 4.0)

Builds ``gcms_index.npz`` + ``gcms_methods.json`` + ``ATTRIBUTION.md`` in ``~/.mzdesk/data/methods/gcms/``
(override with ``MZDESK_GCMS_DIR`` or ``MZDESK_METHODS_DIR``).
"""
import argparse
import json
import math
import os
import re
import shutil
import sys
import time
import urllib.error
import urllib.request
import zipfile
from datetime import date, datetime, timezone
from pathlib import Path

from rdkit import Chem, RDLogger

from mzdesk.methods import compound_index as ci
from mzdesk.methods import gcms_methods as gm

RDLogger.DisableLog("rdApp.*")

MONA_PREDEFINED_URL = "https://mona.fiehnlab.ucdavis.edu/rest/downloads/predefined"
MONA_RETRIEVE_URL = "https://mona.fiehnlab.ucdavis.edu/rest/downloads/retrieve/{uuid}"

ZENODO_RECORD_ID = "11649994"
FUKUSAKI_H2_URL = f"https://zenodo.org/api/records/{ZENODO_RECORD_ID}/files/GCMS_H2_Library.msp/content"
FUKUSAKI_HE_URL = f"https://zenodo.org/api/records/{ZENODO_RECORD_ID}/files/FukusakiLab_GCMSLibraryHe20240606.msp/content"

USER_AGENT = "mzDesk/1.0 (GC-MS Known Methods setup)"

# Guard against TMS-derivatized SMILES leaks (e.g. Si in FiehnLib lactone records)
_SI_SMILES_RE = re.compile(r"\[?Si\]?")

# Clearly deuterated internal standards (unlabeled counterparts already exist in the same libraries)
_DEUTERATED_NAME_RE = re.compile(r"(?:^|[\s_-])d\d+(?:$|[\s_-])", re.I)

# Derivatization state extraction from FukusakiLab MSP peak names
_MSP_TMS_RE = re.compile(r"(?:\(|_|\s)(\d+)\s*TMS\b|\b(mono|di|tri|tetra|penta|hexa)-?TMS\b", re.I)
_MSP_MEOX_RE = re.compile(r"(?:\(|_|\s)(\d+)\s*MEOX\b|\b(methoxime|meox)\b", re.I)
_NUM_WORDS = {"mono": 1, "di": 2, "tri": 3, "tetra": 4, "penta": 5, "hexa": 6}


# ---------------------------------------------------------------- dataset specifications
DATASET_SPECS = [
    {
        "id": "fiehn_rtx5",
        "source": "FiehnLib",
        "badge_tone": "report",
        "label": "FiehnLib · MeOx+TMS",
        "title": "RTX5 FiehnLib (MeOx + TMS)",
        "column": "GC · Restek Rtx-5Sil MS, 30 m × 0.25 mm, 0.25 µm (+ 10 m guard)",
        "mobile_base": "GC; carrier gas He 1.0 mL/min; 50→330 °C",
        "derivatization_mode": "meox_tms",
        "detector": "MS (GC-EI-TOF, 70 eV)",
        "oven": "50 °C (1 min), ramped at 20 °C/min to 330 °C (5 min hold).",
        "injection": "0.5 µL, 25 s splitless (50 °C → 250 °C at 12 °C/s)",
        "transfer_temp": "230 °C",
        "source_temp": "250 °C",
        "instrument_note": "LECO Pegasus IV GC-EI-TOF, 70 eV, scan m/z 80–500.",
        "ri_scale_note": "Fiehn FAME retention index (C8–C30 fatty acid methyl ester markers).",
        "ref_text": "FiehnLib · Kind et al., Anal. Chem. 2009 (10.1021/ac9019522)",
        "ref_url": gm.FIEHNLIB_DOI_URL,
        "licence": "CC BY 4.0 (MoNA / Fiehn Lab, UC Davis)",
    },
    {
        "id": "fiehn_volatile",
        "source": "FiehnLib",
        "badge_tone": "report",
        "label": "FiehnLib · Volatile",
        "title": "Volatile FiehnLib (underivatized)",
        "column": "GC · Restek Rtx-5Sil MS, 30 m × 0.25 mm, 0.25 µm (+ 10 m guard)",
        "mobile_base": "GC; carrier gas He 1.0 mL/min; 50→330 °C",
        "derivatization_mode": "underivatized",
        "detector": "MS (GC-EI-TOF, 70 eV)",
        "oven": "50 °C (1 min), ramped at 20 °C/min to 330 °C (5 min hold).",
        "injection": "0.5 µL, 25 s splitless (50 °C → 250 °C at 12 °C/s)",
        "transfer_temp": "230 °C",
        "source_temp": "250 °C",
        "instrument_note": "LECO Pegasus IV GC-EI-TOF, 70 eV, scan m/z 80–500.",
        "ri_scale_note": "Both Kovats alkane retention index and Fiehn FAME retention index reported separately.",
        "ref_text": "MoNA · Volatile FiehnLib (vocBinBase)",
        "ref_url": gm.MONA_URL,
        "licence": "CC BY 4.0 (MoNA / Fiehn Lab, UC Davis)",
    },
    {
        "id": "mona_honeybee",
        "source": "FiehnLib",
        "badge_tone": "report",
        "label": "FiehnLib · GC-HRMS",
        "title": "Honey Bee & Dairy GC-HRMS EI Library",
        "column": "GC · Non-polar capillary (GC-HRMS; column not specified in MoNA)",
        "mobile_base": "GC",
        "derivatization_mode": "underivatized",
        "detector": "MS (GC-HRMS, EI)",
        "oven": None,
        "injection": None,
        "transfer_temp": None,
        "source_temp": None,
        "instrument_note": "Agilent 7200 GC/Q-TOF or Bruker ecTOF (experimental EI GC-HRMS).",
        "ri_scale_note": "Kovats alkane retention index.",
        "ref_text": "MoNA · Honey Bee & Dairy GC-HRMS",
        "ref_url": gm.MONA_URL,
        "licence": "CC BY 4.0 (MoNA / Fiehn Lab, UC Davis)",
    },
    {
        "id": "fukusaki_h2",
        "source": "FukusakiLab",
        "badge_tone": "good",
        "label": "FukusakiLab · H₂",
        "title": "Osaka Univ. FukusakiLab GC-MS (H₂ carrier)",
        "column": "GC · GL Sciences InertCap 5MS Metabolomics",
        "mobile_base": "GC; carrier gas H₂",
        "derivatization_mode": "meox_tms",
        "detector": "MS (GC-EI-Q, 70 eV)",
        "oven": None,
        "injection": None,
        "transfer_temp": None,
        "source_temp": None,
        "instrument_note": "GC-EI-Q (70 eV) with H₂ carrier gas; MeOx + TMS derivatization.",
        "ri_scale_note": "Kovats alkane retention index with experimental RT (min).",
        "ref_text": f"FukusakiLab (Osaka Univ.) · Zenodo {gm.FUKUSAKI_ZENODO_DOI}",
        "ref_url": gm.FUKUSAKI_ZENODO_URL,
        "licence": "CC BY 4.0 (Osaka Univ. FukusakiLab / CompMS, Zenodo 11649994)",
    },
    {
        "id": "fukusaki_he",
        "source": "FukusakiLab",
        "badge_tone": "good",
        "label": "FukusakiLab · He",
        "title": "Osaka Univ. FukusakiLab GC-MS (He carrier)",
        "column": "GC · GL Sciences InertCap 5MS",
        "mobile_base": "GC; carrier gas He",
        "derivatization_mode": "meox_tms",
        "detector": "MS (GC-EI-Q, 70 eV)",
        "oven": None,
        "injection": None,
        "transfer_temp": None,
        "source_temp": None,
        "instrument_note": "Shimadzu GCMS-2010 Plus (GC-EI-Q, 70 eV) with He carrier gas; MeOx + TMS derivatization.",
        "ri_scale_note": "Kovats alkane retention index with experimental RT (min).",
        "ref_text": f"FukusakiLab / GL Sciences · Zenodo {gm.FUKUSAKI_ZENODO_DOI}",
        "ref_url": gm.FUKUSAKI_ZENODO_URL,
        "licence": "CC BY-SA / CC BY 4.0 (GL Sciences & Osaka Univ. FukusakiLab, Zenodo 11649994)",
    },
]


# ---------------------------------------------------------------- HTTP download helpers (GET only!)
def raw_dir(out_dir=None) -> Path:
    return (Path(out_dir) if out_dir else gm.gcms_dir()) / "raw"


def _http_get(url: str, timeout: int = 90) -> bytes:
    """Always uses GET (MoNA returns 401 on HEAD)."""
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT}, method="GET")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read()
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        raise SystemExit(f"Download failed for {url}: {exc}") from None


def _download_file(url: str, dest: Path, redownload: bool = False, log=print) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0 and not redownload:
        log(f"  cached {dest.name} ({dest.stat().st_size / 1e3:.0f} KB)")
        return dest
    log(f"Downloading {url}")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT}, method="GET")
    part = dest.with_name(dest.name + ".part")
    try:
        with urllib.request.urlopen(req, timeout=90) as resp, open(part, "wb") as out:
            total = int(resp.headers.get("Content-Length") or 0)
            seen = 0
            while True:
                chunk = resp.read(256 << 10)
                if not chunk:
                    break
                out.write(chunk)
                seen += len(chunk)
                if total > 0:
                    log(f"  {seen / 1e6:.2f} / {total / 1e6:.2f} MB")
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        part.unlink(missing_ok=True)
        raise SystemExit(f"Download failed for {url}: {exc}") from None
    if seen <= 0:
        part.unlink(missing_ok=True)
        raise SystemExit(f"Empty response from {url}")
    os.replace(part, dest)
    log(f"  saved {dest.name} ({seen / 1e3:.0f} KB)")
    return dest


def resolve_mona_predefined() -> dict[str, dict]:
    """Resolve current MoNA JSON export UUIDs dynamically via GET /rest/downloads/predefined."""
    items = json.loads(_http_get(MONA_PREDEFINED_URL, timeout=60).decode("utf-8"))
    found = {}
    for item in items:
        label = (item.get("label") or "").strip()
        low = label.lower()
        jexp = item.get("jsonExport") or {}
        if not jexp.get("id"):
            continue
        if label == "Libraries - RTX5 Fiehnlib" or ("rtx5" in low and "fiehnlib" in low):
            found["fiehn_rtx5"] = {"label": label, "uuid": jexp["id"], "count": jexp.get("count"),
                                   "date": jexp.get("date"), "file": jexp.get("exportFile")}
        elif label == "Libraries - Volatile FiehnLib" or ("volatile" in low and "fiehnlib" in low):
            found["fiehn_volatile"] = {"label": label, "uuid": jexp["id"], "count": jexp.get("count"),
                                       "date": jexp.get("date"), "file": jexp.get("exportFile")}
        elif "honey bee" in low and "gc-hrms" in low:
            found["mona_honeybee"] = {"label": label, "uuid": jexp["id"], "count": jexp.get("count"),
                                      "date": jexp.get("date"), "file": jexp.get("exportFile")}
    missing = [k for k in ("fiehn_rtx5", "fiehn_volatile", "mona_honeybee") if k not in found]
    if missing:
        raise SystemExit(f"Could not resolve MoNA predefined libraries: {missing}")
    return found


def fetch_all(raw_root: Path, redownload: bool = False, log=print) -> dict:
    """Download all 5 open-license GC-MS sources into ``raw_root`` and return manifest metadata."""
    raw_root = Path(raw_root)
    raw_root.mkdir(parents=True, exist_ok=True)
    manifest_path = raw_root / "manifest.json"

    need_mona = redownload or not all((raw_root / f"{k}.zip").is_file() for k in ("fiehn_rtx5", "fiehn_volatile", "mona_honeybee"))
    mona_info = {}
    if not need_mona and manifest_path.is_file():
        try:
            mona_info = json.loads(manifest_path.read_text(encoding="utf-8")).get("mona") or {}
        except Exception:
            need_mona = True
    if need_mona or not mona_info:
        log("Resolving MoNA predefined JSON export UUIDs ...")
        mona_info = resolve_mona_predefined()
        for key, info in mona_info.items():
            url = MONA_RETRIEVE_URL.format(uuid=info["uuid"])
            _download_file(url, raw_root / f"{key}.zip", redownload=redownload, log=log)
    else:
        for key in ("fiehn_rtx5", "fiehn_volatile", "mona_honeybee"):
            p = raw_root / f"{key}.zip"
            log(f"  cached {p.name} ({p.stat().st_size / 1e3:.0f} KB)")

    log("Fetching Osaka Univ. / FukusakiLab MSP libraries (Zenodo 11649994) ...")
    _download_file(FUKUSAKI_H2_URL, raw_root / "GCMS_H2_Library.msp", redownload=redownload, log=log)
    _download_file(FUKUSAKI_HE_URL, raw_root / "FukusakiLab_GCMSLibraryHe20240606.msp", redownload=redownload, log=log)

    manifest = {
        "fetched": date.today().isoformat(),
        "mona": mona_info,
        "zenodo_record": ZENODO_RECORD_ID,
        "zenodo_doi": gm.FUKUSAKI_ZENODO_DOI,
    }
    tmp = manifest_path.with_name(manifest_path.name + ".part")
    tmp.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    os.replace(tmp, manifest_path)
    return manifest


# ---------------------------------------------------------------- parsing helpers
def _num(v) -> float | None:
    if v is None:
        return None
    s = str(v).strip()
    if not s or s.startswith("#"):
        return None
    try:
        x = float(s)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _has_silicon(smiles: str, mol=None) -> bool:
    """True when SMILES or parsed RDKit Mol contains Si (catches TMS-derivatized SMILES leaks)."""
    if smiles and _SI_SMILES_RE.search(smiles):
        return True
    if mol is not None and any(a.GetAtomicNum() == 14 for a in mol.GetAtoms()):
        return True
    return False


def _is_deuterated_is(name: str) -> bool:
    """True for deuterated internal standards (e.g. 'd6 cholesterol', 'd4-Alanine', 'glucose-d6'), excluding Vitamin D."""
    if not name or "vitamin d" in name.lower():
        return False
    return bool(_DEUTERATED_NAME_RE.search(name))


def _sanitize_text(text: str | None) -> str:
    """Clean whitespace and drop any text matching strictly forbidden vocabulary."""
    if not text:
        return ""
    s = re.sub(r"\s+", " ", str(text)).strip()
    if gm.FORBIDDEN_TERMS_RE.search(s):
        return ""
    return s


def _normalize_mona_deriv(raw: str | None) -> str:
    if not raw:
        return ""
    s = re.sub(r"\s+", " ", str(raw)).strip()
    # Normalize "1 TMS; 1 MEOX" / "5 TMS; 1 MEOX" spacing
    s = re.sub(r"\s*;\s*", "; ", s)
    return _sanitize_text(s)


def _select_mona_smiles(comp: dict, target_ik: str | None, deriv_type: str | None) -> tuple[str | None, str | None]:
    """Select parent (underivatized) SMILES from a MoNA compound dict.

    Returns (smiles, skip_reason) where skip_reason is None on success.
    Reads InChIKey from BOTH compound.inchiKey and compound.metaData['InChIKey'] (passed as target_ik).
    Rejects Si-containing SMILES to guard against TMS-derivatized SMILES leaks.
    """
    cm_list = comp.get("metaData") or []
    raw_candidates = []
    # Prefer non-computed SMILES first (preserves stereochemistry in Volatile FiehnLib), then computed
    for computed_want in (False, True):
        for item in cm_list:
            if item.get("name") == "SMILES" and bool(item.get("computed")) == computed_want and item.get("value"):
                val = str(item["value"]).strip()
                # Handle comma/semicolon-separated SMILES variants (e.g. Volatile FiehnLib)
                for part in re.split(r"[,;]+", val):
                    part = part.strip()
                    if part and part not in raw_candidates:
                        raw_candidates.append(part)

    # Reject if ALL raw SMILES contain Si (TMS-derivatized SMILES leak)
    if raw_candidates and all(_has_silicon(s) for s in raw_candidates):
        return None, "si_smiles_leak"

    valid = []
    for sm in raw_candidates:
        if _has_silicon(sm):
            continue
        try:
            norm = ci.normalize(sm)
        except ValueError:
            continue
        if _has_silicon(norm.smiles, norm.mol):
            continue
        valid.append((sm, norm))

    if not valid and comp.get("molFile"):
        mol = Chem.MolFromMolBlock(comp["molFile"])
        if mol is not None and not _has_silicon("", mol):
            sm = Chem.MolToSmiles(mol)
            try:
                norm = ci.normalize(sm)
                if not _has_silicon(norm.smiles, norm.mol):
                    valid.append((sm, norm))
            except ValueError:
                pass

    if not valid:
        if deriv_type and "tms" in deriv_type.lower():
            return None, "si_smiles_leak"
        return None, "unparsable_smiles"

    if target_ik:
        for sm, norm in valid:
            if norm.inchikey == target_ik:
                return sm, None
        ik14 = target_ik[:14]
        for sm, norm in valid:
            if norm.key14 == ik14:
                return sm, None

    return valid[0][0], None


def _mona_inchikey(comp: dict) -> str | None:
    """Read InChIKey from BOTH compound[0].inchiKey AND compound[0].metaData['InChIKey']."""
    ik = (comp.get("inchiKey") or "").strip()
    if ik:
        return ik
    for item in comp.get("metaData") or []:
        if item.get("name") == "InChIKey" and item.get("value"):
            val = str(item["value"]).strip()
            if val:
                return val
    return None


def _mona_display_name(comp: dict) -> str:
    names = [str(n.get("name") or "").strip() for n in (comp.get("names") or []) if n.get("name")]
    for n in names:
        if not ci.is_id_like(n):
            clean = _sanitize_text(n)
            if clean:
                return clean
    return _sanitize_text(names[0]) if names else ""


def parse_mona_zip(zip_path: Path, ds_id: str, ds_idx: int) -> tuple[list[tuple], list[dict], dict]:
    """Parse one MoNA JSON zip export into (index_rows, sidecar_entries_partial, stats)."""
    with zipfile.ZipFile(zip_path) as zf:
        json_names = [n for n in zf.namelist() if n.endswith(".json")]
        if not json_names:
            raise SystemExit(f"No JSON file found inside {zip_path}")
        records = json.loads(zf.read(json_names[0]).decode("utf-8"))

    rows_data = []
    stats = {"raw": len(records), "kept": 0, "skipped_si": 0, "skipped_is": 0, "skipped_bad": 0}

    for rec in records:
        comps = rec.get("compound") or []
        if not comps:
            stats["skipped_bad"] += 1
            continue
        comp = comps[0]
        name = _mona_display_name(comp)
        if _is_deuterated_is(name):
            stats["skipped_is"] += 1
            continue

        meta = {}
        for m in rec.get("metaData") or []:
            k = m.get("name")
            if k and k not in meta and m.get("value") not in (None, ""):
                meta[k] = m.get("value")

        deriv = _normalize_mona_deriv(meta.get("derivatization type")) if ds_id == "fiehn_rtx5" else ""
        target_ik = _mona_inchikey(comp)
        smiles, skip_reason = _select_mona_smiles(comp, target_ik, deriv)
        if smiles is None:
            if skip_reason == "si_smiles_leak":
                stats["skipped_si"] += 1
            else:
                stats["skipped_bad"] += 1
            continue

        accession = _sanitize_text(rec.get("id"))
        entry: dict = {"ds": ds_idx}
        if accession:
            entry["id"] = accession

        if ds_id == "fiehn_rtx5":
            ri_fame = _num(meta.get("retention index"))
            if ri_fame is not None:
                entry["ri_fame"] = round(ri_fame, 2)
            if deriv:
                entry["deriv"] = deriv
            dmass = _num(meta.get("derivatization mass"))
            if dmass is not None:
                entry["dmass"] = round(dmass, 3)
            note = _sanitize_text(meta.get("comment"))
            if note and len(note) <= 40:
                entry["note"] = note
        elif ds_id == "fiehn_volatile":
            ri_k = _num(meta.get("retention index"))
            ri_f = _num(meta.get("FAME retention index"))
            if ri_k is not None:
                entry["ri_kovats"] = round(ri_k, 2)
            if ri_f is not None:
                entry["ri_fame"] = round(ri_f, 2)
        elif ds_id == "mona_honeybee":
            ri_k = _num(meta.get("retention index"))
            if ri_k is not None:
                entry["ri_kovats"] = round(ri_k, 2)
            inst = _sanitize_text(meta.get("instrument"))
            if inst:
                entry["inst"] = inst

        rows_data.append((smiles, float("nan"), name, entry))
        stats["kept"] += 1

    return rows_data, stats


# ---------------------------------------------------------------- FukusakiLab MSP parsing
def _parse_msp_blocks(path: Path) -> list[dict]:
    """Parse MSP header blocks (case-insensitive keys; peaks and unsafe fields ignored)."""
    text = path.read_text(encoding="utf-8", errors="replace")
    blocks, cur = [], []
    for line in text.splitlines():
        if not line.strip():
            if cur:
                blocks.append(cur)
                cur = []
        else:
            cur.append(line)
    if cur:
        blocks.append(cur)

    out = []
    for lines in blocks:
        rec = {}
        in_peaks = False
        for line in lines:
            if in_peaks:
                continue
            if ":" in line and not line[0].isdigit():
                k, v = line.split(":", 1)
                kc = k.strip().strip('"').lower()
                vc = v.strip().strip('"')
                if kc == "num peaks":
                    in_peaks = True
                    continue
                # Strictly ignore unsafe raw comment / collision energy keys
                if kc in ("comment", "comments", "collisionenergy", "collision energy"):
                    continue
                if kc not in rec or not rec[kc]:
                    rec[kc] = vc
        if rec.get("name"):
            out.append(rec)
    return out


def _parse_msp_deriv(name: str) -> str:
    parts = []
    m_tms = _MSP_TMS_RE.search(name or "")
    if m_tms:
        n = int(m_tms.group(1)) if m_tms.group(1) else _NUM_WORDS[m_tms.group(2).lower()]
        parts.append(f"{n} TMS")
    m_meox = _MSP_MEOX_RE.search(name or "")
    if m_meox:
        n = int(m_meox.group(1)) if m_meox.group(1) else 1
        parts.append(f"{n} MEOX")
    return "; ".join(parts)


def _clean_msp_base_name(name: str) -> str:
    """Strip derivative/peak suffixes for compound display name and exact cross-file matching."""
    s = (name or "").strip()
    s = re.sub(r"\s*\(also found in [^)]*\)", "", s, flags=re.I)
    s = re.sub(r"\s*\(or anhydride\)", "", s, flags=re.I)
    s = re.sub(r"(_2018|_major|_minor|_small|_same)+$", "", s, flags=re.I)
    s = re.sub(r"[\s_]*\(\d+\s*TMS\)", "", s, flags=re.I)
    s = re.sub(r"[\s_]+(?:\d+\s*TMS|(?:mono|di|tri|tetra|penta|hexa)-?TMS)", "", s, flags=re.I)
    s = re.sub(r"(?:[_-][1234])+$", "", s)
    s = re.sub(r"(_major|_minor|_small|_same)+$", "", s, flags=re.I)
    return _sanitize_text(s)


def _build_fukusaki_name_lookup(all_recs: list[dict]) -> dict[str, str]:
    """Unambiguous base-name -> SMILES lookup across the two sibling Zenodo 11649994 MSP files."""
    by_name: dict[str, dict[str, str]] = {}
    for rec in all_recs:
        sm = (rec.get("smiles") or "").strip()
        if not sm or "&" in sm or _has_silicon(sm):
            continue
        try:
            norm = ci.normalize(sm)
        except ValueError:
            continue
        if _has_silicon(norm.smiles, norm.mol):
            continue
        key = _clean_msp_base_name(rec.get("name") or "").lower()
        if key:
            by_name.setdefault(key, {})[norm.key14] = sm
    return {k: next(iter(v.values())) for k, v in by_name.items() if len(v) == 1}


def parse_fukusaki_msp(recs: list[dict], ds_idx: int, name_lookup: dict[str, str]) -> tuple[list[tuple], dict]:
    """Parse one FukusakiLab MSP record list into (rows_data, stats)."""
    rows_data = []
    stats = {"raw": len(recs), "kept": 0, "resolved_by_sibling": 0, "skipped_si": 0, "skipped_is": 0, "skipped_bad": 0}

    for rec in recs:
        raw_name = _sanitize_text(rec.get("name"))
        if not raw_name:
            stats["skipped_bad"] += 1
            continue
        if _is_deuterated_is(raw_name):
            stats["skipped_is"] += 1
            continue
        if "_like_" in raw_name.lower() or raw_name.upper().startswith("KUK"):
            stats["skipped_bad"] += 1
            continue

        raw_smiles = (rec.get("smiles") or "").strip()
        if not raw_smiles:
            base_key = _clean_msp_base_name(raw_name).lower()
            raw_smiles = name_lookup.get(base_key, "")
            if raw_smiles:
                stats["resolved_by_sibling"] += 1
            else:
                stats["skipped_bad"] += 1
                continue

        # Handle co-eluting mixtures joined by " & " when peak name contains "+"
        if "&" in raw_smiles:
            parts = [p.strip() for p in raw_smiles.split("&") if p.strip()]
            if "+" in raw_name:
                name_parts = [p.strip() for p in raw_name.split("+")]
                sm_pairs = []
                seen_k14 = set()
                for idx_p, sp in enumerate(parts):
                    if _has_silicon(sp):
                        continue
                    try:
                        nrm = ci.normalize(sp)
                    except ValueError:
                        continue
                    if _has_silicon(nrm.smiles, nrm.mol) or nrm.key14 in seen_k14:
                        continue
                    seen_k14.add(nrm.key14)
                    sub_name = _clean_msp_base_name(name_parts[idx_p]) if idx_p < len(name_parts) else _clean_msp_base_name(raw_name)
                    sm_pairs.append((sp, sub_name))
            else:
                # Single-compound name with extra copy-pasted SMILES after '&': keep primary SMILES only
                sm_pairs = [(parts[0], _clean_msp_base_name(raw_name))]
        else:
            sm_pairs = [(raw_smiles, _clean_msp_base_name(raw_name))]

        ri_k = _num(rec.get("ri"))
        rt = _num(rec.get("rt"))
        quant_mz = _num(rec.get("quantms") or rec.get("quantmass"))
        deriv = _parse_msp_deriv(raw_name)

        added_any = False
        for sm, comp_name in sm_pairs:
            if _has_silicon(sm):
                stats["skipped_si"] += 1
                continue
            try:
                norm = ci.normalize(sm)
            except ValueError:
                stats["skipped_bad"] += 1
                continue
            if _has_silicon(norm.smiles, norm.mol):
                stats["skipped_si"] += 1
                continue

            entry: dict = {"ds": ds_idx, "peak": raw_name}
            if deriv:
                entry["deriv"] = deriv
            if ri_k is not None:
                entry["ri_kovats"] = round(ri_k, 2)
            if rt is not None:
                entry["rt"] = round(rt, 3)
            if quant_mz is not None:
                entry["quant_mz"] = round(quant_mz, 2)

            rows_data.append((sm, rt if rt is not None else float("nan"), comp_name or raw_name, entry))
            stats["kept"] += 1
            added_any = True

        if not added_any and not sm_pairs:
            stats["skipped_bad"] += 1

    return rows_data, stats


# ---------------------------------------------------------------- build index & attribution
def _assert_no_forbidden_terms(label: str, text: str):
    hit = gm.FORBIDDEN_TERMS_RE.search(text)
    if hit:
        raise RuntimeError(f"Forbidden term {hit.group(0)!r} leaked into {label}")


def build_index(raw_root: Path, out_dir: Path, *, manifest: dict | None = None, method=None, workers: int = 1, log=print, cfg=ci.CONFIG) -> dict:
    """Parse all 5 downloaded GC-MS libraries and write gcms_index.npz + gcms_methods.json."""
    raw_root, out_dir = Path(raw_root), Path(out_dir)
    method = method or ci.best_charge_method()
    if method == ci.METHOD_MOLGPKA and not ci.molgpka_available()[0]:
        raise SystemExit(f"MolGpKa weights are not installed: {ci.molgpka_available()[1]}")

    started = time.time()
    datasets = [dict(spec) for spec in DATASET_SPECS]
    ds_idx_of = {ds["id"]: i for i, ds in enumerate(datasets)}

    all_rows_data: list[tuple] = []
    per_ds_stats: dict[str, dict] = {}

    for ds_id in ("fiehn_rtx5", "fiehn_volatile", "mona_honeybee"):
        zpath = raw_root / f"{ds_id}.zip"
        if not zpath.is_file():
            raise SystemExit(f"Missing downloaded file: {zpath}")
        rdata, st = parse_mona_zip(zpath, ds_id, ds_idx_of[ds_id])
        all_rows_data.extend(rdata)
        per_ds_stats[ds_id] = st
        datasets[ds_idx_of[ds_id]]["n_entries"] = st["kept"]
        log(f"  parsed {ds_id}: {st['kept']}/{st['raw']} entries "
            f"(skipped: {st['skipped_si']} Si-SMILES, {st['skipped_is']} deuterated IS, {st['skipped_bad']} invalid)")

    h2_path = raw_root / "GCMS_H2_Library.msp"
    he_path = raw_root / "FukusakiLab_GCMSLibraryHe20240606.msp"
    if not (h2_path.is_file() and he_path.is_file()):
        raise SystemExit(f"Missing FukusakiLab MSP files in {raw_root}")
    h2_recs = _parse_msp_blocks(h2_path)
    he_recs = _parse_msp_blocks(he_path)
    name_lookup = _build_fukusaki_name_lookup(h2_recs + he_recs)

    for ds_id, recs in (("fukusaki_h2", h2_recs), ("fukusaki_he", he_recs)):
        rdata, st = parse_fukusaki_msp(recs, ds_idx_of[ds_id], name_lookup)
        all_rows_data.extend(rdata)
        per_ds_stats[ds_id] = st
        datasets[ds_idx_of[ds_id]]["n_entries"] = st["kept"]
        extra = f", {st['resolved_by_sibling']} matched via sibling Zenodo MSP" if st["resolved_by_sibling"] else ""
        log(f"  parsed {ds_id}: {st['kept']}/{st['raw']} entries{extra} "
            f"(skipped: {st['skipped_si']} Si-SMILES, {st['skipped_is']} deuterated IS, {st['skipped_bad']} no-structure/uncertain)")

    entries: list[dict] = []
    index_rows: list[tuple] = []
    for smiles, rt_val, name, entry in all_rows_data:
        ref_idx = len(entries)
        entries.append(entry)
        index_rows.append((smiles, ref_idx, rt_val, name))

    log(f"Indexing {len(index_rows)} GC-MS entries ({time.time() - started:.1f} s parse) with charge classes: {method} ...")
    started_idx = time.time()
    meta = {
        "source": gm.SOURCE_NAME,
        "licence": gm.LICENCE,
        "built": date.today().isoformat(),
        "n_datasets": len(datasets),
        "zenodo_record": ZENODO_RECORD_ID,
    }
    if manifest and manifest.get("mona"):
        meta["mona_uuids"] = {k: v.get("uuid") for k, v in manifest["mona"].items()}

    log(f"Building the GC-MS index ({len(index_rows):,} entries) ...")
    index, skipped, fallbacks = ci.CompoundIndex.build(index_rows, meta, method, cfg, workers=workers)
    index.meta["skipped_entries"] = skipped

    # Strict forbidden-term check across all serialized metadata, entries, and compound names
    payload = {
        "built": date.today().isoformat(),
        "source": gm.SOURCE_NAME,
        "licence": gm.LICENCE,
        "datasets": datasets,
        "entries": entries,
    }
    payload_json = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    _assert_no_forbidden_terms(gm.METHODS_FILE, payload_json)
    _assert_no_forbidden_terms("index.meta", json.dumps(index.meta, ensure_ascii=False))
    for i in range(len(index)):
        _assert_no_forbidden_terms(f"compound_name[{i}]", index.names[i])

    out_dir.mkdir(parents=True, exist_ok=True)
    index.save(out_dir / gm.INDEX_FILE)
    tmp = out_dir / (gm.METHODS_FILE + ".part")
    tmp.write_text(payload_json, encoding="utf-8")
    os.replace(tmp, out_dir / gm.METHODS_FILE)

    idx_bytes = (out_dir / gm.INDEX_FILE).stat().st_size
    met_bytes = (out_dir / gm.METHODS_FILE).stat().st_size
    return {
        "datasets": len(datasets),
        "entries": len(entries),
        "compounds": len(index),
        "skipped_entries": skipped,
        "charge_method": method,
        "charge_fallbacks": fallbacks,
        "per_dataset": per_ds_stats,
        "index_seconds": time.time() - started_idx,
        "seconds": time.time() - started,
        "npz_bytes": idx_bytes,
        "json_bytes": met_bytes,
        "index_bytes": idx_bytes + met_bytes,
    }


def _fmt_epoch_ms(ms) -> str:
    if not ms:
        return "unknown"
    try:
        return datetime.fromtimestamp(float(ms) / 1000.0, tz=timezone.utc).strftime("%Y-%m-%d")
    except Exception:
        return str(ms)


def write_attribution(out_dir: Path, stats: dict, manifest: dict | None = None):
    """Write ATTRIBUTION.md next to gcms_index.npz and gcms_methods.json."""
    out_dir = Path(out_dir)
    mona = (manifest or {}).get("mona") or {}
    per = stats.get("per_dataset") or {}

    def mona_line(key: str, default_label: str) -> str:
        info = mona.get(key) or {}
        lbl = info.get("label") or default_label
        uuid = info.get("uuid") or "dynamic"
        dt = _fmt_epoch_ms(info.get("date"))
        kept = (per.get(key) or {}).get("kept", 0)
        return f"  - **{lbl}** (MoNA export UUID `{uuid}`, export date {dt}, {kept} indexed entries) — CC BY 4.0"

    text = (
        "# GC-MS Metabolomics Libraries used by mzDesk (Known methods page)\n\n"
        "This derived index (`gcms_index.npz` and `gcms_methods.json`) aggregates five open-license GC-MS\n"
        "metabolomics reference libraries. Non-open or restricted libraries (GMD, MS-DIAL VS3, RECETOX NC, HMDB)\n"
        "are strictly excluded.\n\n"
        "## Sources & Licences\n\n"
        "1. **MassBank of North America (MoNA) — Fiehn Lab, UC Davis** (`https://mona.fiehnlab.ucdavis.edu/`)\n"
        + mona_line("fiehn_rtx5", "Libraries - RTX5 Fiehnlib") + "\n"
        + mona_line("fiehn_volatile", "Libraries - Volatile FiehnLib") + "\n"
        + mona_line("mona_honeybee", "Libraries - Experimental GC-HRMS EI Spectral Library for Honey Bee and Dairy Compounds") + "\n"
        f"   - Primary citation: {gm.FIEHNLIB_CITATION}\n\n"
        f"2. **Osaka University / FukusakiLab & GL Sciences (Zenodo {gm.FUKUSAKI_ZENODO_DOI})**\n"
        f"   - Source: `{gm.FUKUSAKI_ZENODO_URL}`\n"
        f"   - **GCMS_H2_Library.msp** (InertCap 5MS Metabolomics, H₂ carrier, Kovats RI + RT, "
        f"{(per.get('fukusaki_h2') or {}).get('kept', 0)} indexed entries) — CC BY 4.0\n"
        f"   - **FukusakiLab_GCMSLibraryHe20240606.msp** (InertCap 5MS, He carrier, Kovats RI + RT, "
        f"{(per.get('fukusaki_he') or {}).get('kept', 0)} indexed entries) — CC BY-SA / CC BY 4.0\n\n"
        "## Build Summary\n\n"
        f"- Built: {date.today().isoformat()}\n"
        f"- Compounds: {stats['compounds']} unique parent-structure connectivity keys\n"
        f"- Entries: {stats['entries']} across {stats['datasets']} datasets\n"
        f"- Charge classes: {stats['charge_method']}\n"
        f"- Derived files: `{gm.INDEX_FILE}` and `{gm.METHODS_FILE}` are shared under {gm.LICENCE} ({gm.LICENCE_URL}).\n"
    )
    _assert_no_forbidden_terms(gm.ATTRIBUTION_FILE, text)
    tmp = out_dir / (gm.ATTRIBUTION_FILE + ".part")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, out_dir / gm.ATTRIBUTION_FILE)


def setup(force: bool = False, redownload: bool = False, workers: int = 1, method=None, clean: bool = False) -> Path:
    out = gm.gcms_dir()
    if gm.installed(out) and not force and not redownload:
        print(f"GC-MS index already exists in {out} (use --force to rebuild).")
        return out
    started = time.time()
    rdir = raw_dir(out)
    manifest = fetch_all(rdir, redownload=redownload)
    print(f"Downloads ready in {time.time() - started:.1f} s ({rdir})")
    stats = build_index(rdir, out, manifest=manifest, method=method, workers=workers)
    write_attribution(out, stats, manifest=manifest)
    print(
        f"GC-MS index built in {out}: {stats['compounds']} compounds, {stats['entries']} entries from {stats['datasets']} libraries "
        f"({stats['npz_bytes'] / 1e3:.0f} KB npz + {stats['json_bytes'] / 1e3:.0f} KB json = {stats['index_bytes'] / 1e3:.0f} KB) "
        f"in {stats['seconds']:.1f} s; charge classes: {stats['charge_method']}"
        + (f" ({stats['charge_fallbacks']} fallbacks)" if stats["charge_fallbacks"] else "")
        + "."
    )
    if clean:
        shutil.rmtree(rdir, ignore_errors=True)
        print(f"Removed raw downloads folder {rdir}.")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="Download open-license GC-MS metabolomics libraries (MoNA FiehnLib + FukusakiLab) and build the local index.")
    ap.add_argument("--force", action="store_true", help="rebuild the index even if it exists (reuses cached raw downloads)")
    ap.add_argument("--redownload", action="store_true", help="re-download source files from MoNA and Zenodo")
    ap.add_argument("--workers", type=int, default=1, help="worker processes for structure descriptors (default: 1)")
    ap.add_argument("--functional-groups", action="store_true", help="use functional-group charge classes even if MolGpKa is installed")
    ap.add_argument("--clean", action="store_true", help="delete downloaded raw files after the index is built")
    args = ap.parse_args(argv)
    setup(force=args.force, redownload=args.redownload, workers=args.workers,
          method=ci.METHOD_FG if args.functional_groups else None, clean=args.clean)


if __name__ == "__main__":
    sys.exit(main())
