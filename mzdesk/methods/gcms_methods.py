"""GC-MS metabolomics method libraries (MoNA FiehnLib + Osaka Univ. / FukusakiLab) for the Known methods page.

``python -m mzdesk.methods.gcms_setup`` downloads five clean open-license GC-MS reference libraries (~2.8 MB total):
  1. MoNA "Libraries - RTX5 Fiehnlib" (CC BY 4.0; Rtx-5Sil MS, MeOx + TMS, Fiehn FAME RI)
  2. MoNA "Libraries - Volatile FiehnLib" (CC BY 4.0; Rtx-5Sil MS, underivatized, Kovats RI + Fiehn FAME RI)
  3. MoNA "Libraries - Experimental GC-HRMS EI Spectral Library for Honey Bee and Dairy Compounds" (CC BY 4.0; Kovats RI)
  4. Zenodo 11649994 Osaka Univ. FukusakiLab H₂ library (CC BY 4.0; InertCap 5MS Metabolomics, H₂, Kovats RI + RT)
  5. Zenodo 11649994 Osaka Univ. FukusakiLab He library (CC BY-SA / CC BY 4.0; InertCap 5MS, He, Kovats RI + RT)

It builds a compact local index (``gcms_index.npz`` + ``gcms_methods.json`` + ``ATTRIBUTION.md``) in ``gcms_dir()``.
This module loads the index (with mtime caching) and groups per-compound entries into concise, standardized method dicts.
"""
import json
import math
import os
import re
from dataclasses import dataclass
from pathlib import Path

from mzdesk.methods import compound_index as ci

SOURCE_NAME = "GC-MS Metabolomics"
SETUP_COMMAND = "python -m mzdesk.methods.gcms_setup"
LICENCE = "CC BY 4.0 / CC BY-SA"
LICENCE_URL = "https://creativecommons.org/licenses/by/4.0/"

INDEX_FILE = "gcms_index.npz"
METHODS_FILE = "gcms_methods.json"
ATTRIBUTION_FILE = "ATTRIBUTION.md"

FIEHNLIB_CITATION = (
    "T. Kind, G. Wohlgemuth, D. Y. Lee, Y. Lu, M. Palazoglu, S. Shahbaz, O. Fiehn. "
    "FiehnLib: Mass Spectral and Retention Index Libraries for Metabolomics Based on Quadrupole and Time-of-Flight GC/MS. "
    "Anal. Chem. 81(24), 10038-10048 (2009). https://doi.org/10.1021/ac9019522"
)
FIEHNLIB_DOI_URL = "https://doi.org/10.1021/ac9019522"
MONA_URL = "https://mona.fiehnlab.ucdavis.edu/"
MONA_SPECTRUM_URL = "https://mona.fiehnlab.ucdavis.edu/spectra/display/{accession}"
FUKUSAKI_ZENODO_DOI = "10.5281/zenodo.11649994"
FUKUSAKI_ZENODO_URL = "https://doi.org/10.5281/zenodo.11649994"

# Strictly forbidden vocabulary across all stored metadata and display text.
FORBIDDEN_TERMS_RE = re.compile(r"\b(?:MRM|SRM|transitions?|collision\s*energy)\b", re.I)

_DERIV_SORT_RE = re.compile(r"(\d+)\s*(TMS|MEOX)", re.I)
_MAX_HELP_PEAKS = 8


def gcms_dir() -> Path:
    """Where the GC-MS metabolomics index lives. MZDESK_GCMS_DIR overrides it (default: <methods dir>/gcms)."""
    return Path(os.environ.get("MZDESK_GCMS_DIR") or ci.methods_dir() / "gcms")


def installed(path=None) -> bool:
    """True when both gcms_index.npz and gcms_methods.json exist in ``path`` (or ``gcms_dir()``)."""
    d = Path(path) if path else gcms_dir()
    return (d / INDEX_FILE).is_file() and (d / METHODS_FILE).is_file()


@dataclass
class GcmsLib:
    index: ci.CompoundIndex
    datasets: list
    entries: list
    meta: dict

    def status_text(self) -> str:
        n_comp = len(self.index)
        n_ds = len(self.datasets)
        return f"{n_comp} compounds across {n_ds} GC-MS libraries (FiehnLib + FukusakiLab)"

    def licence_note(self) -> str:
        return (
            "Data: MoNA FiehnLib & Honey Bee GC-HRMS (CC BY 4.0; Kind et al., Anal. Chem. 2009) and "
            f"FukusakiLab H₂/He GC-MS (Zenodo {FUKUSAKI_ZENODO_DOI}, CC BY 4.0 / CC BY-SA)."
        )


_cache = {}


def load(path=None) -> GcmsLib | None:
    """The installed GC-MS library index (cached; reloaded when files change), or None when not installed."""
    d = Path(path) if path else gcms_dir()
    if not installed(d):
        return None
    idx_path = d / INDEX_FILE
    met_path = d / METHODS_FILE
    stamp = (idx_path.stat().st_mtime_ns, met_path.stat().st_mtime_ns)
    hit = _cache.get(str(d))
    if hit and hit[0] == stamp:
        return hit[1]
    index = ci.CompoundIndex.load(idx_path)
    with open(met_path, encoding="utf-8") as f:
        payload = json.load(f)
    lib = GcmsLib(index=index, datasets=payload["datasets"], entries=payload["entries"], meta=index.meta)
    _cache[str(d)] = (stamp, lib)
    return lib


# ---------------------------------------------------------------- formatting helpers
def _finite(v) -> float | None:
    if v is None:
        return None
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _deriv_sort_key(state: str):
    """Order derivatization states naturally: '1 TMS' < '2 TMS' < '3 TMS' < '5 TMS; 1 MEOX'."""
    tms = 0
    meox = 0
    for n, kind in _DERIV_SORT_RE.findall(state or ""):
        if kind.upper() == "TMS":
            tms = int(n)
        elif kind.upper() == "MEOX":
            meox = int(n)
    return (meox, tms, state or "")


def _fmt_ri_values(vals: list[float], scale: str) -> str | None:
    """Format Kovats or FAME RI values cleanly, keeping each scale explicitly labelled."""
    ints = sorted({int(round(v)) for v in vals if _finite(v) is not None})
    if not ints:
        return None
    if len(ints) <= 3:
        body = " / ".join(str(v) for v in ints)
    else:
        body = f"{ints[0]}–{ints[-1]}"
    return f"RI {body} ({scale})"


def _fmt_rt_values(vals: list[float]) -> str | None:
    """Format GC retention times (min) to 1 decimal place."""
    nums = sorted({round(float(v), 1) for v in vals if _finite(v) is not None})
    if not nums:
        return None
    if len(nums) <= 3:
        body = " / ".join(f"{v:.1f}" for v in nums)
    else:
        body = f"{nums[0]:.1f}–{nums[-1]:.1f}"
    return f"{body} min"


def _format_rt_ri(entries: list[dict]) -> str | None:
    """Combine RT (if present) and explicitly tagged RI scales:
    e.g. 'RI 420308 (FAME)', '16.2 min · RI 2063 (Kovats)', 'RI 1022 (Kovats) · RI 413577 (FAME)'.
    """
    rts = [e["rt"] for e in entries if _finite(e.get("rt")) is not None]
    kovats = [e["ri_kovats"] for e in entries if _finite(e.get("ri_kovats")) is not None]
    fame = [e["ri_fame"] for e in entries if _finite(e.get("ri_fame")) is not None]

    parts = []
    rt_part = _fmt_rt_values(rts)
    if rt_part:
        parts.append(rt_part)
    k_part = _fmt_ri_values(kovats, "Kovats")
    if k_part:
        parts.append(k_part)
    f_part = _fmt_ri_values(fame, "FAME")
    if f_part:
        parts.append(f_part)
    return " · ".join(parts) if parts else None


def _format_mobile(ds: dict, entries: list[dict]) -> str:
    """Build mobile-phase/carrier-gas/oven/derivatization summary string for the table cell."""
    base = ds["mobile_base"]
    deriv_mode = ds.get("derivatization_mode")
    if deriv_mode == "underivatized":
        return f"{base}; underivatized"

    states = sorted({e["deriv"] for e in entries if e.get("deriv")}, key=_deriv_sort_key)
    if ds["id"] == "fiehn_rtx5":
        if states:
            shown = " / ".join(states[:3]) + (" / …" if len(states) > 3 else "")
            return f"{base}; MeOx + TMS ({shown})"
        return f"{base}; no derivatization"

    # FukusakiLab (MeOx + TMS library; some entry names state exact TMS count)
    if states:
        shown = " / ".join(states[:3]) + (" / …" if len(states) > 3 else "")
        return f"{base}; MeOx + TMS ({shown})"
    return f"{base}; MeOx + TMS"


def _format_detector(ds: dict, entries: list[dict]) -> str:
    """Detector string always starting with 'MS'."""
    if ds["id"] == "mona_honeybee":
        insts = sorted({e["inst"] for e in entries if e.get("inst")})
        if len(insts) == 1:
            short = insts[0].replace("GC-HRMS (", "").rstrip(")")
            return f"MS (GC-HRMS, {short})"
        if len(insts) > 1:
            return "MS (GC-HRMS, Agilent 7200 / ecTOF)"
    return ds["detector"]


def _format_reference(ds: dict, entries: list[dict]) -> tuple[str, str | None]:
    """(citation, url) for the Reference link."""
    ref_text = ds["ref_text"]
    ref_url = ds.get("ref_url")
    if ds["id"] in ("fiehn_volatile", "mona_honeybee"):
        first_id = next((e.get("id") for e in entries if e.get("id")), None)
        if first_id:
            return ref_text, MONA_SPECTRUM_URL.format(accession=first_id)
    return ref_text, ref_url


def _entry_sort_key(e: dict):
    ri = _finite(e.get("ri_kovats"))
    if ri is None:
        ri = _finite(e.get("ri_fame"))
    rt = _finite(e.get("rt"))
    return (
        ri if ri is not None else float("inf"),
        rt if rt is not None else float("inf"),
        _deriv_sort_key(e.get("deriv") or ""),
        e.get("peak") or "",
        e.get("id") or "",
    )


def _format_peak_line(e: dict, ds: dict) -> str:
    """One concise detail line for the row's '?' popover."""
    bits = []
    if e.get("deriv"):
        bits.append(e["deriv"])
    elif e.get("peak"):
        bits.append(e["peak"])
    elif ds.get("derivatization_mode") == "underivatized":
        bits.append("underivatized")
    else:
        bits.append("MeOx + TMS")

    # If both a distinct peak name (e.g. isomer / co-elution note) and deriv exist, include peak name when informative
    if e.get("deriv") and e.get("peak"):
        # For FukusakiLab, keep the peak label so isomers like _1 / _2 are visible without repeating e.g. "(2 TMS)"
        if ds["source"] == "FukusakiLab":
            norm_peak = re.sub(r"[\s_-]+", "", e["peak"]).lower()
            norm_deriv = re.sub(r"[\s_-]+", "", e["deriv"]).lower()
            bits[0] = e["peak"] if norm_deriv in norm_peak else f"{e['peak']} ({e['deriv']})"
    if e.get("note"):
        bits.append(e["note"])
    if _finite(e.get("dmass")) is not None:
        bits.append(f"deriv. mass {float(e['dmass']):.3f}")
    if _finite(e.get("rt")) is not None:
        bits.append(f"RT {float(e['rt']):.2f} min")
    if _finite(e.get("ri_kovats")) is not None:
        bits.append(f"RI {int(round(float(e['ri_kovats'])))} (Kovats)")
    if _finite(e.get("ri_fame")) is not None:
        bits.append(f"RI {int(round(float(e['ri_fame'])))} (FAME)")
    if _finite(e.get("quant_mz")) is not None:
        qmz = float(e["quant_mz"])
        qmz_s = f"{qmz:.0f}" if abs(qmz - round(qmz)) < 0.05 else f"{qmz:.2f}"
        bits.append(f"quant m/z {qmz_s}")
    if e.get("inst") and ds["id"] == "mona_honeybee":
        bits.append(e["inst"])
    if e.get("id"):
        bits.append(f"[{e['id']}]")
    return ", ".join(bits)


def _format_help(ds: dict, entries: list[dict], ref_text: str) -> list[str]:
    """Structured '?' popover lines: conditions, oven/inj/source, RI scale, derivative/peak details, licence."""
    lines = [f"Library: {ds['title']} ({ref_text})."]
    if ds.get("oven"):
        lines.append(f"Oven program: {ds['oven']}")
    inj_parts = []
    if ds.get("injection"):
        inj_parts.append(f"Injection: {ds['injection']}")
    if ds.get("transfer_temp"):
        inj_parts.append(f"transfer line {ds['transfer_temp']}")
    if ds.get("source_temp"):
        inj_parts.append(f"ion source {ds['source_temp']}")
    if inj_parts:
        lines.append("; ".join(inj_parts) + ".")
    if ds.get("instrument_note"):
        lines.append(f"Instrument: {ds['instrument_note']}")
    if ds.get("ri_scale_note"):
        lines.append(f"RI scale: {ds['ri_scale_note']}")

    ordered = sorted(entries, key=_entry_sort_key)
    header = f"Entries ({len(ordered)}):" if len(ordered) > 1 else "Entry:"
    lines.append(header)
    for e in ordered[:_MAX_HELP_PEAKS]:
        lines.append(f"• {_format_peak_line(e, ds)}")
    if len(ordered) > _MAX_HELP_PEAKS:
        lines.append(f"• … (+{len(ordered) - _MAX_HELP_PEAKS} more entries in this library)")

    lines.append(f"Licence: {ds['licence']}.")
    return lines


def entries_for_compound(lib: GcmsLib, comp_idx: int) -> list[dict]:
    """Return standardized method dicts for compound row ``comp_idx``, grouped to 1 concise entry per dataset."""
    refs, _rts, ik2s = lib.index.entries(int(comp_idx))
    by_ds: dict[int, tuple[list[dict], set[str]]] = {}
    for r, k in zip(refs, ik2s):
        ent = lib.entries[int(r)]
        ds_idx = int(ent["ds"])
        bucket = by_ds.setdefault(ds_idx, ([], set()))
        bucket[0].append(ent)
        bucket[1].add(bytes(k).decode("ascii"))

    out = []
    for ds_idx in sorted(by_ds):
        ds = lib.datasets[ds_idx]
        ents, stereo_blocks = by_ds[ds_idx]
        ref = _format_reference(ds, ents)
        out.append({
            "source": ds["source"],
            "badge_tone": ds["badge_tone"],
            "label": ds["label"],
            "test": ds["title"],
            "column": ds["column"],
            "mobile": _format_mobile(ds, ents),
            "detector": _format_detector(ds, ents),
            "rt": _format_rt_ri(ents),
            "is_lc_rt_min": False,
            "reference": ref,
            "stereo_blocks": stereo_blocks,
            "help": _format_help(ds, ents, ref[0]),
            "group_key": f"GCMS:{ds['id']}",
            "monograph": None,
        })
    return out
