"""WHO International Pharmacopoeia (Ph.Int. 13th ed., 2025) as an opt-in, non-commercial source of chromatography methods.

WHO publishes The International Pharmacopoeia under CC BY-NC-SA 3.0 IGO (non-commercial use only). Because of the NC
restriction, mzDesk NEVER bundles WHO Ph.Int. data in the repository or package. Users who confirm non-commercial use
can build a local index on demand via:

    python -m mzdesk.methods.phint_setup --accept-non-commercial-license

Files live in ``~/.mzdesk/data/methods/phint/`` (overridable via ``MZDESK_PHINT_DIR`` or ``MZDESK_METHODS_DIR``).
When not installed, ``load()`` returns ``None``.

Citation: The International Pharmacopoeia [electronic resource] - 13th ed. Geneva: World Health Organization; 2025.
https://doi.org/10.2471/B09310. Licence: CC BY-NC-SA 3.0 IGO (non-commercial use only).
"""
from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass
from pathlib import Path

from mzdesk.methods import compound_index as ci

SOURCE_NAME = "WHO Ph.Int."
SETUP_COMMAND = "python -m mzdesk.methods.phint_setup --accept-non-commercial-license"
LICENCE = "CC BY-NC-SA 3.0 IGO (non-commercial only)"
LICENCE_URL = "https://creativecommons.org/licenses/by-nc-sa/3.0/igo/"
WHO_LICENSING_URL = "https://www.who.int/about/licensing"
DOI = "https://doi.org/10.2471/B09310"
CITATION = (
    "The International Pharmacopoeia [electronic resource] - 13th ed. "
    "Geneva: World Health Organization; 2025. https://doi.org/10.2471/B09310. "
    "Licence: CC BY-NC-SA 3.0 IGO (non-commercial use only)."
)
LICENCE_HELP_LINE = "Licence: WHO CC BY-NC-SA 3.0 IGO (non-commercial use only)."
BASE_URL = "https://digicollections.net/phint/"
DEFAULT_EDITION = "202502"
DEFAULT_EDITION_LABEL = "13th ed."

INDEX_FILE = "phint_index.npz"
METHODS_FILE = "phint_methods.json"

# Hard guard: never surface MS/MS acquisition jargon in Known Methods outputs.
FORBIDDEN_TERMS_RE = re.compile(
    r"\b(?:mrm|srm|transitions?|collision\s+energ(?:y|ies))\b",
    re.I,
)


def sanitize_text(text: str | None) -> str:
    """Strip any forbidden MS/MS acquisition terminology and normalise whitespace."""
    if not text:
        return ""
    cleaned = FORBIDDEN_TERMS_RE.sub("", str(text))
    cleaned = re.sub(r"\(\s*\)", "", cleaned)
    cleaned = re.sub(r"\s{2,}", " ", cleaned)
    return cleaned.strip(" ;,.")


def phint_dir() -> Path:
    """Where the WHO Ph.Int. index lives. MZDESK_PHINT_DIR overrides it (default: <methods dir>/phint)."""
    return Path(os.environ.get("MZDESK_PHINT_DIR") or ci.methods_dir() / "phint")


def installed(path=None) -> bool:
    """True when the user has run opt-in Ph.Int. setup and both index and method JSON exist."""
    d = Path(path) if path else phint_dir()
    return (d / INDEX_FILE).is_file() and (d / METHODS_FILE).is_file()


@dataclass
class PhIntLib:
    index: ci.CompoundIndex
    records: list              # method dicts from phint_methods.json, position == index ent_ref
    meta: dict

    def status_text(self) -> str:
        ed = self.meta.get("edition_label") or DEFAULT_EDITION_LABEL
        return f"{len(self.records)} LC / GC methods ({ed}, {len(self.index)} compounds; non-commercial)"

    def licence_note(self) -> str:
        return f"Data: WHO International Pharmacopoeia, 13th ed. (2025, {DOI}), {LICENCE}."


_cache: dict[str, tuple[tuple[int, int], PhIntLib]] = {}


def load(path=None) -> PhIntLib | None:
    """Load the installed WHO Ph.Int. index (mtime-cached), or return None if opt-in setup has not been run."""
    d = Path(path) if path else phint_dir()
    if not installed(d):
        return None
    stamp = ((d / INDEX_FILE).stat().st_mtime_ns, (d / METHODS_FILE).stat().st_mtime_ns)
    key = str(d.resolve())
    hit = _cache.get(key)
    if hit and hit[0] == stamp:
        return hit[1]
    index = ci.CompoundIndex.load(d / INDEX_FILE)
    with open(d / METHODS_FILE, encoding="utf-8") as f:
        payload = json.load(f)
    meta = dict(index.meta)
    for k in ("edition", "edition_label", "toc_title", "built"):
        if k in payload and k not in meta:
            meta[k] = payload[k]
    lib = PhIntLib(index=index, records=payload["records"], meta=meta)
    _cache[key] = (stamp, lib)
    return lib


# ---------------------------------------------------------------- text formatters
def _g(v) -> str:
    return f"{float(v):g}"


def _g1(v) -> str:
    s = f"{float(v):g}"
    return s if "." in s else s + ".0"


def column_text(r: dict) -> str:
    """Format column description.

    LC example:  "C18-PFP, 4.6 × 250 mm, 5 µm, 40 °C"
    GC example:  "GC · PEG, 3 mm × 1.8 m, 135 °C"
    """
    is_gc = (r.get("technique") or "").upper() == "GC"
    packing = (r.get("packing_class") or "").strip()
    parts: list[str] = []

    if is_gc:
        phase = re.sub(r"^GC(?:\s*·\s*|-)", "", packing, flags=re.I).strip() if packing else ""
        if phase:
            parts.append(f"GC · {phase}")
        elif r.get("column_style"):
            parts.append(f"GC · {r['column_style']}")
        else:
            parts.append("GC · column")
    elif packing:
        parts.append(packing)

    cid = r.get("column_id_mm")
    length = r.get("column_length_mm")
    if cid and length:
        if is_gc or float(length) >= 1000:
            parts.append(f"{_g(cid)} mm × {_g(float(length) / 1000.0)} m")
        else:
            parts.append(f"{_g(cid)} × {_g(length)} mm")
    elif length:
        if is_gc or float(length) >= 1000:
            parts.append(f"{_g(float(length) / 1000.0)} m")
        else:
            parts.append(f"{_g(length)} mm")

    um = r.get("particle_or_film_um")
    if um:
        parts.append(f"{_g(um)} µm")

    temp = r.get("column_temp_c")
    if isinstance(temp, (int, float)):
        parts.append(f"{_g(temp)} °C")
    elif isinstance(temp, str) and temp.strip():
        parts.append(temp.strip())

    return sanitize_text(", ".join(parts)) or "—"


def gradient_summary(r: dict) -> str:
    """Short gradient summary, e.g. '40→80% B in 56 min' or 'isocratic'."""
    table = r.get("gradient_table") or []
    if not table:
        return ""
    # table rows: {"t0": float, "t1": float, "a0": float, "a1": float, "b0": float, "b1": float, ...}
    pts_t: list[float] = []
    pts_b: list[float] = []
    for row in table:
        comment = (row.get("comment") or "").lower()
        if any(k in comment for k in ("return", "re-equilib", "equilib")):
            continue
        t0, t1 = row.get("t0"), row.get("t1")
        b0, b1 = row.get("b0"), row.get("b1")
        if b0 is None:
            continue
        if not pts_t:
            pts_t.append(float(t0 if t0 is not None else 0.0))
            pts_b.append(float(b0))
        t_end = float(t1 if t1 is not None else (t0 if t0 is not None else 0.0))
        b_end = float(b1 if b1 is not None else b0)
        pts_t.append(t_end)
        pts_b.append(b_end)
    if len(pts_b) < 2:
        return ""
    if max(pts_b) - min(pts_b) < 1e-6:
        return f"isocratic {_g(round(pts_b[0], 1))}% B"
    b_start = pts_b[0]
    t_start = pts_t[0]
    # Furthest point from starting %B (first time that extreme is reached)
    best_i = max(range(len(pts_b)), key=lambda i: (abs(pts_b[i] - b_start), -i))
    dur = round(pts_t[best_i] - t_start, 1)
    if dur > 0:
        return f"{_g(round(b_start, 1))}→{_g(round(pts_b[best_i], 1))}% B in {_g(dur)} min"
    return f"{_g(round(b_start, 1))}→{_g(round(pts_b[best_i], 1))}% B"


def gradient_points_text(r: dict) -> str:
    """Full gradient schedule for the row help popover."""
    table = r.get("gradient_table") or []
    if not table:
        return ""
    segs: list[str] = []
    for row in table[:12]:
        t0, t1 = row.get("t0"), row.get("t1")
        b0, b1 = row.get("b0"), row.get("b1")
        if b0 is None:
            continue
        if t1 is not None and t1 != t0:
            t_str = f"{_g(t0)}–{_g(t1)} min"
        elif t0 is not None:
            t_str = f"{_g(t0)} min"
        else:
            continue
        if b1 is not None and abs(float(b1) - float(b0)) > 1e-6:
            b_str = f"{_g(round(b0, 1))}→{_g(round(b1, 1))}"
        else:
            b_str = f"{_g(round(b0, 1))}"
        segs.append(f"{t_str} {b_str}")
    if not segs:
        return ""
    suffix = " …" if len(table) > 12 else ""
    return "Gradient, % B: " + ", ".join(segs) + suffix


def mobile_phase_text(r: dict) -> str:
    """Format mobile phase / carrier gas concisely.

    Uses 'A: ...; B: ...; <gradient>; <flow>' so known_methods._phase_cell renders each eluent on its own line.
    """
    is_gc = (r.get("technique") or "").upper() == "GC"
    parts: list[str] = []
    if is_gc:
        parts.append("GC")
        if r.get("carrier_gas"):
            parts.append(f"carrier gas {r['carrier_gas']}")
        if r.get("split_ratio"):
            parts.append(f"split {r['split_ratio']}")
    else:
        ma = (r.get("mobile_a") or "").strip()
        mb = (r.get("mobile_b") or "").strip()
        mc = (r.get("mobile_c") or "").strip()
        if ma or mb:
            if ma:
                parts.append(f"A: {ma}")
            if mb:
                parts.append(f"B: {mb}")
            if mc:
                parts.append(f"C: {mc}")
            gs = gradient_summary(r)
            if gs:
                parts.append(gs)
            elif r.get("elution_mode"):
                parts.append(r["elution_mode"])
        else:
            if r.get("elution_mode"):
                parts.append(r["elution_mode"])
            iso = (r.get("mobile_isocratic") or "").strip()
            if iso:
                parts.append(iso)
            elif r.get("organic_solvents"):
                parts.append(" + ".join(r["organic_solvents"]))
            if r.get("mobile_phase_ph") is not None and (not iso or "ph " not in iso.lower()):
                parts.append(f"pH {_g1(r['mobile_phase_ph'])}")

    flow_val = r.get("flow_rate_value")
    if flow_val:
        unit = (r.get("flow_rate_unit") or "mL/min").strip()
        parts.append(f"{_g(flow_val)} {unit}".strip())

    return sanitize_text("; ".join(p for p in parts if p)) or "—"


def detector_text(r: dict) -> str:
    """Format detector concisely, e.g. 'UV 258 nm', 'DAD', 'fluorescence ex 280 / em 340 nm', 'FID', 'MS/MS (APCI+)'."""
    dtype = (r.get("detector_type") or "").strip()
    if not dtype:
        return "—"
    if dtype == "fluorescence":
        ex, em = r.get("fluor_ex_nm"), r.get("fluor_em_nm")
        if ex and em:
            return f"fluorescence ex {_g(ex)} / em {_g(em)} nm"
        if ex:
            return f"fluorescence ex {_g(ex)} nm"
        return "fluorescence"
    if dtype == "DAD":
        rng = r.get("wavelength_range_nm")
        if rng:
            return f"DAD ({rng})"
        if r.get("wavelength_nm"):
            return f"DAD {_g(r['wavelength_nm'])} nm"
        return "DAD"
    if dtype in ("UV", "visible"):
        wls = r.get("wavelengths_nm") or []
        if len(wls) > 1:
            return f"{dtype} {' / '.join(_g(w) for w in wls[:3])} nm"
        if r.get("wavelength_nm"):
            return f"{dtype} {_g(r['wavelength_nm'])} nm"
        return dtype
    if dtype in ("MS/MS", "MS"):
        ion = (r.get("ms_ionization") or "").strip()
        return sanitize_text(f"{dtype} ({ion})" if ion else dtype)
    if r.get("wavelength_nm"):
        return sanitize_text(f"{dtype} {_g(r['wavelength_nm'])} nm")
    return sanitize_text(dtype)


def reference(r: dict, edition: str | None = None) -> tuple[str, str]:
    """(display label, deep link URL to the monograph section in WHO Ph.Int.)."""
    sid = r["section_id"]
    ed = edition or r.get("edition") or DEFAULT_EDITION
    ed_label = r.get("edition_label") or DEFAULT_EDITION_LABEL
    text = f"WHO Ph.Int. {ed_label} (§ {sid})"
    href = f"{BASE_URL}{ed}/index.html#d/b.{sid}"
    return text, href


def short_label(r: dict) -> str:
    """Compact cell label, e.g. 'Assay · 6.1.125' or 'Related substances · 6.1.316'."""
    t = (r.get("test_label") or "Chromatography").strip()
    if len(t) > 42:
        t = t[:41].rstrip(" ,;:-") + "…"
    return sanitize_text(f"{t} · {r['section_id']}")


def test_text(r: dict) -> str:
    """Full test title including monograph name."""
    mono = (r.get("monograph") or "").strip()
    t = (r.get("test_label") or "").strip()
    if mono and t:
        return sanitize_text(f"{mono}: {t}")
    return sanitize_text(mono or t or r.get("section_id") or "")


def help_lines(r: dict, edition: str | None = None, role: int = 0) -> list[str]:
    """Structured popover lines for a Ph.Int. method row."""
    ref_text, _href = reference(r, edition=edition)
    lines = [
        f"Test: {test_text(r)}",
        f"Reference: {ref_text}",
    ]
    if role == 1:
        measured = [a for a in (r.get("primary_analytes") or []) if a]
        if measured:
            lines.append(f"Target impurity / analyte: {', '.join(measured[:4])} (method applied to {r.get('monograph', 'this monograph')}).")
    cond = sanitize_text(r.get("condition_summary") or "")
    if cond:
        lines.append(f"Conditions: {cond}")
    grad = gradient_points_text(r)
    if grad:
        lines.append(grad)
    lines.append(LICENCE_HELP_LINE)
    return lines


def _section_tier(r: dict) -> int:
    sid = r.get("section_id") or ""
    if sid.startswith("6.1."):
        return 0
    if sid.startswith("6.2.2."):
        # Single-API dosage forms slightly before multi-API FDCs
        return 1 if len(r.get("analytes") or []) <= 1 else 2
    if sid.startswith("6.3.2."):
        return 3
    if sid.startswith("10.5."):
        return 4
    return 5


def _test_priority(r: dict) -> tuple[int, int]:
    t = (r.get("test_label") or "").lower()
    if t.startswith("assay"):
        pri = 0
    elif t.startswith("related substances"):
        pri = 1
    elif "impurit" in t or "enantiomer" in t or "limit" in t:
        pri = 2
    elif t.startswith("dissolution") or t.startswith("uniformity"):
        pri = 3
    elif t.startswith("identity"):
        pri = 4
    else:
        pri = 3
    return pri, len(t)


def entries_for_compound(lib: PhIntLib, comp_idx: int) -> list[dict]:
    """Return standardized method dicts for one compound row in ``lib.index``."""
    refs, _rts, ik2 = lib.index.entries(comp_idx)
    roles = lib.index.roles(comp_idx)
    grouped: dict[int, tuple[int, set[str]]] = {}
    for ref_val, k_val, role_val in zip(refs, ik2, roles):
        ref = int(ref_val)
        role = int(role_val)
        k_str = bytes(k_val).decode("ascii", "ignore").strip()
        if ref not in grouped:
            grouped[ref] = (role, {k_str} if k_str else set())
        else:
            old_role, blocks = grouped[ref]
            if k_str:
                blocks.add(k_str)
            grouped[ref] = (min(old_role, role), blocks)

    edition = lib.meta.get("edition")
    ordered = sorted(
        grouped.items(),
        key=lambda kv: (
            kv[1][0],
            _section_tier(lib.records[kv[0]]),
            _test_priority(lib.records[kv[0]]),
            lib.records[kv[0]].get("section_id", ""),
            lib.records[kv[0]].get("test_idx", 0),
        ),
    )

    out: list[dict] = []
    for ref, (role, stereo_blocks) in ordered:
        r = lib.records[ref]
        out.append({
            "source": "Ph.Int.",
            "badge_tone": "warn",
            "label": short_label(r),
            "test": test_text(r),
            "column": column_text(r),
            "mobile": mobile_phase_text(r),
            "detector": detector_text(r),
            "rt": None,
            "is_lc_rt_min": False,
            "reference": reference(r, edition=edition),
            "stereo_blocks": stereo_blocks,
            "help": help_lines(r, edition=edition, role=role),
            "group_key": f"PHINT:{r['section_id']}:{r['test_idx']}",
            "monograph": sanitize_text(r.get("monograph") or ""),
        })
    return out
