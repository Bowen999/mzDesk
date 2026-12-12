"""MassBank (AC$CHROMATOGRAPHY) as a source of published LC-MS, GC-MS and CE-MS chromatography methods.

``python -m mzdesk.methods.massbank_setup`` streams a pinned MassBank/MassBank-data release tarball without extracting
the ~145k individual ``.txt`` records to disk, deduplicates identical analytical methods per contributor, and builds the
local index (``massbank_index.npz``, ``massbank_methods.json``, ``massbank_entries.npz``) in ``massbank_dir()``.

MassBank: H. Horai et al., J. Mass Spectrom. 45, 703-714 (2010), https://doi.org/10.1002/jms.1777
Data: https://github.com/MassBank/MassBank-data (default filter: permissive CC0 / CC BY / CC BY-SA records only).
"""
from __future__ import annotations

import json
import math
import os
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from mzdesk.methods import compound_index as ci

SOURCE_NAME = "MassBank"
SETUP_COMMAND = "python -m mzdesk.methods.massbank_setup"
LICENCE = "CC0 / CC BY / CC BY-SA"
LICENCE_NC = "CC0 / CC BY / CC BY-SA / CC BY-NC / CC BY-NC-SA"
LICENCE_URL = "https://creativecommons.org/licenses/by-sa/4.0/"
REPO_URL = "https://github.com/MassBank/MassBank-data"
CITATION = ("H. Horai, M. Arita, S. Kanaya, Y. Nihei, T. Ikeda, K. Suwa, Y. Ojima, K. Tanaka, S. Tanaka, K. Aoshima, "
            "Y. Oda, Y. Kakazu, M. Kusano, T. Tohge, F. Matsuda, Y. Sawada, M. Y. Hirai, H. Nakanishi, K. Ikeda, "
            "N. Akimoto, T. Maoka, H. Takahashi, T. Ara, N. Sakurai, H. Suzuki, D. Shibata, S. Neumann, T. Iida, "
            "K. Tanaka, K. Funatsu, F. Matsuura, T. Soga, R. Taguchi, K. Saito, T. Nishioka. MassBank: a public "
            "repository for sharing mass spectral data for life sciences. J. Mass Spectrom. 45, 703–714 (2010). "
            "https://doi.org/10.1002/jms.1777")
RECORD_URL = "https://massbank.eu/MassBank/RecordDisplay?id={accession}"

INDEX_FILE = "massbank_index.npz"
METHODS_FILE = "massbank_methods.json"
ENTRIES_FILE = "massbank_entries.npz"

RI_NONE = 0
RI_GENERIC = 1
RI_KOVATS = 2
MINUS = "−"
MISSING = "—"

# Critical contract guard: these terms must never appear in user-facing method text fields
# (matches tests/test_workflow_targeted_method.py FORBIDDEN regex, including standalone 'CE').
FORBIDDEN_RE = re.compile(r"\b(?:MRM|SRM|transitions?|collision\s*energ\w*|collision)\b", re.I)
_CE_MODE_RE = re.compile(r"\bCE(?=[-/]|$)")


def massbank_dir():
    """Where the MassBank index lives. MZDESK_MASSBANK_DIR overrides it (default: <methods dir>/massbank)."""
    return Path(os.environ.get("MZDESK_MASSBANK_DIR") or ci.methods_dir() / "massbank")


def installed(path=None):
    d = Path(path) if path else massbank_dir()
    return (d / INDEX_FILE).is_file() and (d / METHODS_FILE).is_file() and (d / ENTRIES_FILE).is_file()


@dataclass
class MassBankLib:
    index: ci.CompoundIndex
    methods: list                          # canonical virtual method dicts; position == index.ent_ref
    meta: dict
    ent_ri: np.ndarray | None = None       # float32[E], NaN when absent
    ent_ri_kind: np.ndarray | None = None  # uint8[E], RI_NONE | RI_GENERIC | RI_KOVATS
    ent_acc: ci.Packed | None = None       # representative MassBank accession per entry
    ent_deriv: ci.Packed | None = None     # derivative description per entry ("" when none)

    @property
    def commit(self):
        return self.meta.get("commit", "")

    @property
    def release(self):
        return self.meta.get("release", "")

    def status_text(self):
        n_lc = sum(1 for m in self.methods if m.get("mode") == "LC-MS")
        n_gc = sum(1 for m in self.methods if m.get("mode") == "GC-MS")
        n_ce = sum(1 for m in self.methods if m.get("mode") == "CE-MS")
        parts = [f"{n} {lbl}" for n, lbl in ((n_lc, "LC"), (n_gc, "GC"), (n_ce, "CZE")) if n]
        breakdown = f" ({', '.join(parts)})" if parts else ""
        ver = f"release {self.release}" if self.release else f"commit {self.commit[:7]}"
        return f"{len(self.methods)} methods{breakdown}, {len(self.index):,} compounds, {ver}"

    def licence_note(self):
        lic = self.meta.get("licence") or LICENCE
        ver = f"release {self.release}, commit {self.commit[:10]}" if self.release else f"commit {self.commit[:10]}"
        return f"Data: MassBank ({ver}), {lic}; Horai et al., J. Mass Spectrom. 45, 703–714 (2010)."


_cache = {}


def load(path=None):
    """The installed MassBank index (cached; reloaded when files change), or None when not installed."""
    d = Path(path) if path else massbank_dir()
    if not installed(d):
        return None
    stamp = tuple((d / fn).stat().st_mtime_ns for fn in (INDEX_FILE, METHODS_FILE, ENTRIES_FILE))
    hit = _cache.get(str(d))
    if hit and hit[0] == stamp:
        return hit[1]
    index = ci.CompoundIndex.load(d / INDEX_FILE)
    with open(d / METHODS_FILE, encoding="utf-8") as f:
        payload = json.load(f)
    with np.load(d / ENTRIES_FILE, allow_pickle=False) as z:
        ent_ri = z["ent_ri"]
        ent_ri_kind = z["ent_ri_kind"]
        ent_acc = ci.Packed(z["ent_acc_blob"], z["ent_acc_off"])
        ent_deriv = ci.Packed(z["ent_deriv_blob"], z["ent_deriv_off"])
    lib = MassBankLib(
        index=index,
        methods=payload["methods"],
        meta=index.meta,
        ent_ri=ent_ri,
        ent_ri_kind=ent_ri_kind,
        ent_acc=ent_acc,
        ent_deriv=ent_deriv,
    )
    _cache[str(d)] = (stamp, lib)
    return lib


# ---------------------------------------------------------------- sanitization & text helpers
def _clean_space(text):
    return re.sub(r"\s+", " ", (text or "").strip())


def _sanitize(text):
    """Remove forbidden MS/MS acquisition jargon and render capillary electrophoresis as 'CZE' so '\\bCE\\b' never collides with collision-energy checks."""
    s = _clean_space(text)
    if not s:
        return s
    s = _CE_MODE_RE.sub("CZE", s)
    if not FORBIDDEN_RE.search(s):
        return s
    s = FORBIDDEN_RE.sub("", s)
    return _clean_space(re.sub(r"\s*[,;:/]\s*(?=[,;:/]|$)", "", s))


def _g(v):
    return f"{v:g}"


_SCALAR_TEMP_RE = re.compile(r"^\s*(-?\d+(?:\.\d+)?)\s*(?:°|o|deg\.?)?\s*C\.?\s*$", re.I)
_UM_RE = re.compile(r"(\d)\s*(?:micrometers?|microm|uM|um|μm|µm)\b")
_GC_PREFIX_RE = re.compile(r"^GC(?:\b|-)", re.I)


def _scalar_temp(temp):
    """'40 C' / '40 °C' -> '40 °C'; None when absent or a multi-step oven programme."""
    m = _SCALAR_TEMP_RE.match(temp or "")
    return f"{_g(float(m.group(1)))} °C" if m else None


def column_text(m):
    """Formatted column string; GC-MS methods always start with 'GC · ' (or 'GC-') for targeted_rules.column_class()."""
    col = _clean_space(m.get("column")).rstrip(".")
    if not col:
        return MISSING
    col = _UM_RE.sub(r"\1 µm", col)
    temp = _scalar_temp(m.get("column_temp") or m.get("oven_temp") or "")
    if temp and temp.lower() not in col.lower():
        col = f"{col}, {temp}"
    if m.get("mode") == "GC-MS" and not _GC_PREFIX_RE.match(col):
        col = f"GC · {col}"
    return _sanitize(col) or MISSING


_ELUENT_SPLIT_COMMA = re.compile(r",\s*(?=[B-D]\s*:)")
_ELUENT_SPLIT_SEMI = re.compile(r";\s*(?=(?:MP)?[B-D]\s*:)", re.I)
_ELUENT_PREFIX = re.compile(r"^(?:MP)?([A-D])(?:\s*:\s*|\s+)(?:SOLVENT\s+[A-D]\s+)?", re.I)


def format_solvents(solvents):
    """Normalize MassBank SOLVENT lines into ['A: ...', 'B: ...'] for known_methods._phase_cell()."""
    out = []
    for raw in solvents or []:
        s = _clean_space(raw).rstrip(".")
        if not s:
            continue
        chunks = [s]
        if _ELUENT_SPLIT_SEMI.search(s):
            chunks = _ELUENT_SPLIT_SEMI.split(s)
        elif _ELUENT_SPLIT_COMMA.search(s):
            chunks = _ELUENT_SPLIT_COMMA.split(s)
        for ch in chunks:
            ch = _clean_space(ch)
            if not ch:
                continue
            hit = _ELUENT_PREFIX.match(ch)
            if hit:
                letter = hit.group(1).upper()
                rest = _clean_space(ch[hit.end():])
                if rest:
                    out.append(f"{letter}: {rest}")
            else:
                out.append(ch)
    return out


_FLOW_SINGLE_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*(uL|ul|µL|μL|microl|microL|mL|ml)\s*(?:/\s*min|min-1)\.?\s*$", re.I)
_FLOW_ANY_RE = re.compile(r"(\d+(?:\.\d+)?)\s*(uL|ul|µL|μL|microl|microL|mL|ml)\s*(?:/\s*min|min-1)", re.I)


def _flow_to_str(val, unit):
    u = unit.lower()
    if u in ("ul", "µl", "μl", "microl"):
        if val >= 100.0:
            return f"{_g(round(val / 1000.0, 4))} mL/min"
        return f"{_g(round(val, 2))} µL/min"
    return f"{_g(round(val, 4))} mL/min"


def flow_summary(flow):
    """Concise flow rate string ('0.3 mL/min', '0.2→0.48 mL/min', '10 µL/min')."""
    s = _clean_space(flow).rstrip(".")
    if not s:
        return ""
    m = _FLOW_SINGLE_RE.match(s)
    if m:
        return _flow_to_str(float(m.group(1)), m.group(2))
    hits = _FLOW_ANY_RE.findall(s)
    if hits:
        vals_ml = []
        for num, unit in hits:
            v = float(num)
            vals_ml.append(v / 1000.0 if unit.lower() in ("ul", "µl", "μl", "microl") else v)
        lo, hi = min(vals_ml), max(vals_ml)
        if abs(hi - lo) < 1e-9:
            return _flow_to_str(float(hits[0][0]), hits[0][1])
        return f"{_g(round(lo, 3))}→{_g(round(hi, 3))} mL/min"
    return s if len(s) <= 32 else s[:31].rstrip() + "…"


_GRAD_RATIO_AT = re.compile(r"(\d+(?:\.\d+)?)\s*[/:\-]\s*(\d+(?:\.\d+)?)(?:\s*/\s*\d+(?:\.\d+)?)?\s+at\s+(\d+(?:\.\d+)?)(?:\s*-\s*(\d+(?:\.\d+)?))?\s*min", re.I)
_GRAD_FROM_TO = re.compile(r"from\s+(\d+(?:\.\d+)?)\s*/\s*(\d+(?:\.\d+)?)\s+to\s+(\d+(?:\.\d+)?)\s*/\s*(\d+(?:\.\d+)?)\s+at\s+(\d+(?:\.\d+)?)\s*-\s*(\d+(?:\.\d+)?)\s*min", re.I)
_GRAD_TIME_PCT = re.compile(r"(\d+(?:\.\d+)?)\s*min(?:\s+min)?\s*[: ]?\s*(\d+(?:\.\d+)?)\s*%\s*([AB])?", re.I)
_GRAD_LINEAR = re.compile(r"(\d+(?:\.\d+)?)A\s*/\s*(\d+(?:\.\d+)?)B\s+at\s+(\d+(?:\.\d+)?)\s*min\s+to\s+(\d+(?:\.\d+)?)A\s*/\s*(\d+(?:\.\d+)?)B\s+at\s+(\d+(?:\.\d+)?)\s*min", re.I)
_GRAD_SIMPLE_PCT = re.compile(r"^(\d+(?:\.\d+)?)\s*[-–]\s*(\d+(?:\.\d+)?)\s*%\s*([A-Za-z0-9]+)\s+(?:in|for)\s+(\d+(?:\.\d+)?)\s*min", re.I)


def gradient_summary(grad):
    """Short LC gradient text for the Mobile phase cell ('10→95% B in 17 min'); full text stays in help."""
    s = _clean_space(grad).rstrip(".")
    if not s:
        return ""
    s = re.sub(r"\bmin\s+min\b", "min", s, flags=re.I)

    if "isocratic" in s.lower() and len(s) <= 45:
        return s

    m_lin = _GRAD_LINEAR.search(s)
    if m_lin:
        b0, t0 = float(m_lin.group(2)), float(m_lin.group(3))
        b1, t1 = float(m_lin.group(5)), float(m_lin.group(6))
        return f"{_g(b0)}→{_g(b1)}% B in {_g(round(t1 - t0, 1))} min"

    m_ft = _GRAD_FROM_TO.search(s)
    if m_ft:
        b0, b1 = float(m_ft.group(2)), float(m_ft.group(4))
        t0, t1 = float(m_ft.group(5)), float(m_ft.group(6))
        if abs(b1 - b0) > 1e-6 and t1 > t0:
            return f"{_g(round(b0, 1))}→{_g(round(b1, 1))}% B in {_g(round(t1 - t0, 1))} min"

    m_sim = _GRAD_SIMPLE_PCT.match(s)
    if m_sim:
        what = m_sim.group(3)
        what = what.upper() if len(what) == 1 else what
        return f"{_g(float(m_sim.group(1)))}→{_g(float(m_sim.group(2)))}% {what} in {_g(float(m_sim.group(4)))} min"

    # Pattern 1: "90/10 at 0 min, 50/50 at 4 min, 5/95 at 17 min, ..."
    pts = _GRAD_RATIO_AT.findall(s)
    if len(pts) >= 2:
        t0 = float(pts[0][2])
        b_vals = [(float(b), float(t_start)) for _a, b, t_start, _t_end in pts]
        b0 = b_vals[0][0]
        idx = max(range(len(b_vals)), key=lambda i: (abs(b_vals[i][0] - b0), -i))
        b_far, t_far = b_vals[idx]
        if abs(b_far - b0) > 1e-6 and t_far > t0:
            return f"{_g(round(b0, 1))}→{_g(round(b_far, 1))}% B in {_g(round(t_far - t0, 1))} min"
        if abs(b_far - b0) <= 1e-6:
            return f"isocratic {_g(round(b0, 1))}% B"

    # Pattern 2: "0 min 98% A, ..., 16.5 min 2% A" or "0 min 0% B; ...; 20 min 95% B"
    tpts = _GRAD_TIME_PCT.findall(s)
    if len(tpts) >= 2:
        eluent = (tpts[0][2] or "").upper()
        t0 = float(tpts[0][0])
        vals = [(float(p), float(t)) for t, p, _e in tpts]
        p0 = vals[0][0]
        idx = max(range(len(vals)), key=lambda i: (abs(vals[i][0] - p0), -i))
        p_far, t_far = vals[idx]
        if eluent == "A":
            b0, b_far = 100.0 - p0, 100.0 - p_far
            lbl = "B"
        elif eluent == "B":
            b0, b_far = p0, p_far
            lbl = "B"
        else:
            b0, b_far = p0, p_far
            lbl = "organic"
        if abs(b_far - b0) > 1e-6 and t_far > t0:
            return f"{_g(round(b0, 1))}→{_g(round(b_far, 1))}% {lbl} in {_g(round(t_far - t0, 1))} min"

    return s if len(s) <= 65 else s[:64].rstrip() + "…"


_OVEN_TEMP_NUMS = re.compile(r"(\d+(?:\.\d+)?)\s*(?:°|o)?\s*C\b(?!\s*/\s*min)", re.I)
_OVEN_AT_MIN = re.compile(r"at\s+(\d+(?:\.\d+)?)\s*min", re.I)


def oven_summary(oven):
    """Short GC oven summary for Mobile phase cell ('oven 55→300 °C (39 min)' or 'oven 80→330 °C')."""
    s = _clean_space(oven).rstrip(".")
    if not s or _scalar_temp(s):
        return ""
    temps = [float(x) for x in _OVEN_TEMP_NUMS.findall(s)]
    if len(temps) >= 2:
        t0, t1 = temps[0], max(temps)
        times = [float(x) for x in _OVEN_AT_MIN.findall(s)]
        dur = f" ({_g(round(max(times), 1))} min)" if times else ""
        return f"oven {_g(t0)}→{_g(t1)} °C{dur}"
    return s if len(s) <= 55 else s[:54].rstrip() + "…"


def mobile_phase_text(m):
    """Formatted mobile phase / carrier gas text."""
    mode = m.get("mode", "LC-MS")
    if mode == "GC-MS":
        parts = []
        gas = _clean_space(m.get("carrier_gas")).rstrip(".")
        if gas:
            parts.append(f"carrier gas {gas}")
        oven = oven_summary(m.get("oven_temp") or m.get("column_temp") or "")
        if oven:
            parts.append(oven)
        flow = flow_summary(m.get("flow_rate") or "")
        if flow:
            parts.append(flow)
        return _sanitize("; ".join(parts)) or MISSING

    if mode == "CE-MS":
        parts = []
        buf = _clean_space(m.get("running_buffer")).rstrip(".")
        if buf:
            parts.append(f"buffer: {buf}")
        volt = _clean_space(m.get("running_voltage")).rstrip(".")
        if volt:
            parts.append(volt)
        flow = flow_summary(m.get("flow_rate") or "")
        if flow:
            parts.append(flow)
        return _sanitize("; ".join(parts)) or MISSING

    # LC-MS
    parts = format_solvents(m.get("solvents"))
    grad = gradient_summary(m.get("gradient") or "")
    if grad:
        parts.append(grad)
    flow = flow_summary(m.get("flow_rate") or "")
    if flow:
        parts.append(flow)
    return _sanitize("; ".join(parts)) or MISSING


def detector_text(m):
    """e.g. 'MS (ESI+/−)', 'MS (APCI+)', 'MS (GC-EI)', 'MS (GC-APCI+)'. Always starts with 'MS'."""
    mode = m.get("mode", "LC-MS")
    ions = [x for x in (m.get("ionizations") or []) if x]
    pols = set(m.get("ion_modes") or [])
    if "POSITIVE" in pols and "NEGATIVE" in pols:
        pol = f"+/{MINUS}"
    elif "POSITIVE" in pols:
        pol = "+"
    elif "NEGATIVE" in pols:
        pol = MINUS
    else:
        pol = ""

    if mode == "GC-MS":
        if not ions:
            return "MS (GC)"
        ion_str = "/".join(ions[:2])
        # EI / FI / CI are positive by convention in GC-MS; show explicit polarity for GC-APCI.
        if any(x.upper() == "APCI" for x in ions) and pol:
            return _sanitize(f"MS (GC-{ion_str}{pol})")
        return _sanitize(f"MS (GC-{ion_str})")

    if ions:
        ion_str = "/".join(ions[:2])
        return _sanitize(f"MS ({ion_str}{pol})")
    return _sanitize(f"MS ({pol})") if pol else "MS"


def rt_display(mode, rt_min, ri_val, ri_kind):
    """-> (rt_str or None, is_lc_rt_min). is_lc_rt_min is True ONLY for LC-MS with finite RT in min."""
    has_rt = rt_min is not None and math.isfinite(float(rt_min)) and float(rt_min) > 0
    has_ri = ri_val is not None and math.isfinite(float(ri_val)) and float(ri_val) > 0

    if mode == "LC-MS":
        if has_rt:
            return f"{round(float(rt_min), 2):g}", True
        return None, False

    if mode == "GC-MS":
        parts = []
        if has_rt:
            parts.append(f"{round(float(rt_min), 1):g} min")
        if has_ri:
            ri_s = f"RI {round(float(ri_val)):d}"
            if int(ri_kind) == RI_KOVATS:
                ri_s += " (Kovats)"
            parts.append(ri_s)
        return (" · ".join(parts) if parts else None), False

    if mode == "CE-MS":
        if has_rt:
            return f"MT {round(float(rt_min), 1):g} min", False
        return None, False

    return None, False


def reference_for(m, accession=""):
    """(text, url) linking to DOI when present, else to the MassBank RecordDisplay page."""
    acc = _clean_space(accession or m.get("accession") or "")
    dois = m.get("dois") or []
    if dois:
        doi = dois[0]
        head = f"MassBank {acc}" if acc else f"MassBank {m.get('contributor', '')}".strip()
        return f"{head} · {doi}", f"https://doi.org/{doi}"
    if acc:
        return f"MassBank {acc}", RECORD_URL.format(accession=acc)
    return f"MassBank {m.get('contributor', '')}".strip(), REPO_URL


def method_label(m):
    return _sanitize(f"{m.get('contributor', '')} · {m.get('mode', 'LC-MS')}")


def method_test(m):
    base = method_label(m)
    itypes = m.get("instrument_types") or []
    return _sanitize(f"{base} ({', '.join(itypes[:2])})") if itypes else base


def metadata_gaps(m):
    """How much a canonical MassBank method leaves unsaid (fewer gaps = better documented, listed first)."""
    mode = m.get("mode", "LC-MS")
    gaps = 0
    if mode == "LC-MS":
        if not m.get("solvents"):
            gaps += 1
        if not m.get("gradient"):
            gaps += 1
        if not m.get("flow_rate"):
            gaps += 1
        if not m.get("column_temp"):
            gaps += 1
    elif mode == "GC-MS":
        if not (m.get("oven_temp") or m.get("column_temp")):
            gaps += 1
        if not m.get("carrier_gas"):
            gaps += 1
        if not m.get("flow_rate"):
            gaps += 1
    elif mode == "CE-MS":
        if not m.get("running_buffer"):
            gaps += 1
        if not m.get("flow_rate"):
            gaps += 1
        if not m.get("column_temp"):
            gaps += 1
    if not m.get("instruments"):
        gaps += 1
    if not (m.get("dois") or m.get("publications")):
        gaps += 1
    return gaps


def help_lines(m, accession, ref, deriv=""):
    """Detailed popover lines for one MassBank method entry (gradient/oven, instrument, ionization, licence, attribution)."""
    lines = [f"Reference: {ref[0]}"]
    acc = _clean_space(accession or m.get("accession") or "")
    if acc and acc not in ref[0]:
        lines.append(f"MassBank record: {acc}")
    if deriv:
        lines.append(f"Derivative: {deriv}")

    mode = m.get("mode", "LC-MS")
    if mode == "LC-MS":
        if m.get("gradient"):
            g = re.sub(r"\bmin\s+min\b", "min", _clean_space(m["gradient"]), flags=re.I)
            lines.append(f"Gradient: {g}")
        if m.get("flow_rate") and len(m["flow_rate"]) > 20:
            lines.append(f"Flow rate: {_clean_space(m['flow_rate'])}")
    elif mode == "GC-MS":
        oven = _clean_space(m.get("oven_temp") or "")
        if oven and not _scalar_temp(oven):
            lines.append(f"Oven programme: {oven}")
        gc_temps = []
        if m.get("injection_temp"):
            it = _scalar_temp(m["injection_temp"]) or _clean_space(m["injection_temp"])
            gc_temps.append(f"injector {it}")
        if m.get("transferline_temp"):
            tt = _scalar_temp(m["transferline_temp"]) or _clean_space(m["transferline_temp"])
            gc_temps.append(f"transfer line {tt}")
        if gc_temps:
            lines.append("GC temperatures: " + "; ".join(gc_temps))
    elif mode == "CE-MS":
        if m.get("running_buffer"):
            lines.append(f"Running buffer: {_clean_space(m['running_buffer'])}")
        if m.get("sheath_liquid"):
            lines.append(f"Sheath liquid: {_clean_space(m['sheath_liquid'])}")
        if m.get("running_voltage"):
            lines.append(f"Running voltage: {_clean_space(m['running_voltage'])}")

    insts = m.get("instruments") or []
    itypes = m.get("instrument_types") or []
    ms_types = m.get("ms_types") or []
    det_detail = detector_text(m)
    spec_bits = []
    if itypes:
        spec_bits.append(", ".join(itypes[:2]))
    if ms_types:
        spec_bits.append("/".join(ms_types[:3]))
    spec_bits.append(det_detail)
    if insts:
        lines.append(f"Instrument: {'; '.join(insts[:2])} ({'; '.join(spec_bits)})")
    else:
        lines.append(f"Detection: {'; '.join(spec_bits)}")

    pubs = m.get("publications") or []
    if pubs:
        pub = _clean_space(pubs[0])
        # Skip repeating a bare DOI that is already in the Reference line.
        if pub and not (m.get("dois") and pub.strip(" ;.") == m["dois"][0]):
            if len(pub) > 180:
                pub = pub[:179].rstrip() + "…"
            lines.append(f"Publication: {pub}")

    lics = ", ".join(m.get("licenses") or [LICENCE])
    attrib = f"Licence: {lics} · MassBank contributor: {m.get('contributor', '')}"
    cright = _clean_space(m.get("copyright") or "")
    if cright:
        if len(cright) > 110:
            cright = cright[:109].rstrip() + "…"
        attrib += f" ({cright})"
    lines.append(attrib)
    return [x for x in (_sanitize(line) for line in lines) if x]


def entries_for_compound(lib: MassBankLib, comp_idx: int) -> list[dict]:
    """Standardized method dicts for compound ``comp_idx``, sorted by completeness (fewer metadata gaps first)."""
    a, b = int(lib.index.ent_start[comp_idx]), int(lib.index.ent_start[comp_idx + 1])
    grouped = {}
    for e in range(a, b):
        mid = int(lib.index.ent_ref[e])
        rt_v = float(lib.index.ent_rt[e])
        ik2 = bytes(lib.index.ent_ik2[e]).decode("ascii")
        ri_v = float(lib.ent_ri[e]) if lib.ent_ri is not None else float("nan")
        ri_k = int(lib.ent_ri_kind[e]) if lib.ent_ri_kind is not None else RI_NONE
        acc = lib.ent_acc[e] if lib.ent_acc is not None else ""
        deriv = lib.ent_deriv[e] if lib.ent_deriv is not None else ""
        rec = grouped.get(mid)
        if rec is None:
            grouped[mid] = [rt_v, ri_v, ri_k, acc, deriv, {ik2}]
        else:
            rec[5].add(ik2)
            if not math.isfinite(rec[0]) and math.isfinite(rt_v):
                rec[0] = rt_v
            if not math.isfinite(rec[1]) and math.isfinite(ri_v):
                rec[1], rec[2] = ri_v, ri_k
            if not rec[3] and acc:
                rec[3] = acc
            if not rec[4] and deriv:
                rec[4] = deriv

    ranked = []
    for mid, (rt_v, ri_v, ri_k, acc, deriv, stereo_blocks) in grouped.items():
        m = lib.methods[mid]
        mode = m.get("mode", "LC-MS")
        rt_str, is_lc_rt = rt_display(mode, rt_v, ri_v, ri_k)
        ref = reference_for(m, acc)
        gaps = metadata_gaps(m) + (0 if rt_str else 2)
        entry = {
            "source": SOURCE_NAME,
            "badge_tone": "good",
            "label": method_label(m),
            "test": method_test(m),
            "column": column_text(m),
            "mobile": mobile_phase_text(m),
            "detector": detector_text(m),
            "rt": rt_str,
            "is_lc_rt_min": is_lc_rt,
            "reference": ref,
            "stereo_blocks": stereo_blocks,
            "help": help_lines(m, acc, ref, deriv),
            "group_key": f"MB:{mid}",
            "monograph": None,
        }
        ranked.append(((gaps, -int(m.get("n_compounds", 0)), mid), entry))

    ranked.sort(key=lambda item: item[0])
    return [entry for _, entry in ranked]
