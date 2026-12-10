"""Isotope pattern engine (shared by Theoretical, Mass Search, Calculator and workflows).

Pipeline: molecular formula + adduct -> ion composition (via mzdesk.ms1.adduct_math) ->
IsoSpecPy fine structure (ordered by descending probability, bounded against OOM) ->
instrument-resolution merging -> peak table; plus Jensen-Shannon isotope pattern similarity
with in-envelope unexpected-peak detection.

Conventions:
  - "M" = monoisotopic ion built from the most abundant natural isotope of each element
    (11B, 79Br, 35Cl, ...), consistent with adduct_math and PubChem; lighter peaks are
    labelled "M−1" (e.g. 10B).
  - m/z = (mass - z * ELECTRON) / |z|; all formula and adduct arithmetic lives in
    mzdesk.ms1.adduct_math (zero msbuddy dependency).
  - Top-level imports are pure standard library + adduct_math; IsoSpecPy is imported lazily.
"""
from __future__ import annotations

import bisect
import math
from functools import lru_cache

from mzdesk.ms1 import adduct_math

# Resolution presets: reference resolving power at m/z 200 (None = merge by nominal mass).
RESOLUTIONS: dict[str, float | None] = {
    "Orbitrap 60k": 60000.0,
    "Orbitrap 120k": 120000.0,
    "Orbitrap 240k": 240000.0,
    "Q-TOF 30k": 30000.0,
    "FT-ICR 200k": 200000.0,
    "Unit mass": None,
}
DEFAULT_RESOLUTION = "Orbitrap 60k"
UNIT_TOL_DA = 0.5               # Matching tolerance (Da) for Unit mass mode
MIN_REL = 0.1                   # Keep theoretical peaks >= 0.1 % of base peak
PROB_COVER = 0.99999            # Target cumulative probability for IsoSpecPy
MAX_CONFS = 100_000             # Safety cap against combinatorial blowup (e.g. Sn10Se10)
_PROB_CUTOFF_RATIO = 1e-6       # Stop tail configs < 1e-6 * max_p (1000x below MIN_REL)
_EXTRA_MIN_REL = 2.0            # Minimum rel. intensity (%) for penalizing extra in-envelope peaks
_MINUS = "−"

# Backward-compatible re-exports from adduct_math
MAX_ATOMS = adduct_math.MAX_ATOMS
_ELECTRON = adduct_math.ELECTRON
ISOTOPE_LABELS = adduct_math.ISOTOPE_LABELS
_mono_mass = adduct_math.mono_mass
parse_formula = adduct_math.parse_formula
ion_composition = adduct_math.ion_composition
ion_mz = adduct_math.ion_mz_and_formula


def _formula_string(counts: dict[str, int]) -> str:
    """Hill order (C, H first then alphabetical), neutral body without charge suffix."""
    return adduct_math.format_formula(counts, 0)


def _normalize_resolution(resolution: str | int | float) -> str | float:
    """Validate and normalize a resolution preset name or positive numeric resolving power."""
    if isinstance(resolution, str):
        if resolution not in RESOLUTIONS:
            raise ValueError(f"Unknown resolution {resolution!r}.")
        return resolution
    if isinstance(resolution, (int, float)) and not isinstance(resolution, bool):
        val = float(resolution)
        if not math.isfinite(val) or val <= 0.0:
            raise ValueError(f"Resolution must be positive, got {resolution!r}.")
        return val
    raise ValueError(f"Unknown resolution {resolution!r}.")


def effective_resolution(resolution: str | int | float, mz: float) -> float | None:
    """Instrument resolving power R(m/z) = m/z / FWHM, or ``None`` for ``Unit mass``.

    Physics scaling (referenced to m/z 200):
      - Orbitrap presets: R(m/z) = R_200 * sqrt(200 / m/z)
      - FT-ICR presets:   R(m/z) = R_200 * (200 / m/z)
      - Q-TOF presets and custom numeric resolving powers: constant R
    """
    res = _normalize_resolution(resolution)
    if isinstance(res, str):
        r0 = RESOLUTIONS[res]
        if r0 is None:
            return None
        if not math.isfinite(mz) or mz <= 0.0:
            raise ValueError(f"m/z must be positive, got {mz!r}.")
        if res.startswith("Orbitrap"):
            return r0 * (200.0 / mz) ** 0.5
        if res.startswith("FT-ICR"):
            return r0 * (200.0 / mz)
        return float(r0)
    if not math.isfinite(mz) or mz <= 0.0:
        raise ValueError(f"m/z must be positive, got {mz!r}.")
    return res


def _label(offset: int) -> str:
    return "M" if offset == 0 else f"M+{offset}" if offset > 0 else f"M{_MINUS}{-offset}"


def _sub_label(n: int) -> str:
    """1-based spreadsheet-style sub-peak label: 1 -> 'a', ..., 26 -> 'z', 27 -> 'aa', ..."""
    chars = []
    while n > 0:
        n, rem = divmod(n - 1, 26)
        chars.append(chr(97 + rem))
    return "".join(reversed(chars))


def _fwhm_fn(resolution: str | int | float):
    """Return a fast callable ``mz -> FWHM`` for a non-unit-mass resolution."""
    res = _normalize_resolution(resolution)
    if isinstance(res, str):
        r0 = RESOLUTIONS[res]
        if r0 is None:
            raise ValueError("Unit mass resolution merges by nominal mass, not FWHM.")
        if res.startswith("Orbitrap"):
            inv = 1.0 / (r0 * (200.0 ** 0.5))
            return lambda mz: mz * (mz ** 0.5) * inv
        if res.startswith("FT-ICR"):
            inv = 1.0 / (r0 * 200.0)
            return lambda mz: mz * mz * inv
        inv = 1.0 / float(r0)
        return lambda mz: mz * inv
    inv = 1.0 / res
    return lambda mz: mz * inv


def _merge(fine, resolution: str | int | float, *, presorted: bool = False):
    """Merge fine-structure peaks ``[(mz, prob), ...]`` by descending-intensity peak clustering.

    Fine peaks are visited strongest-first so weak flanking peaks cannot chain-merge separate
    resolved peaks. Each peak joins the closest existing cluster centroid within 1 FWHM
    (``mz / effective_resolution(resolution, mz)``), or opens a new cluster. Returns merged
    ``[(centroid_mz, sum_prob), ...]`` sorted by ascending m/z.
    """
    fwhm_of = _fwhm_fn(resolution)
    cluster_mzs: list[float] = []
    clusters: list[list[float]] = []    # [sum_p, sum_p_mz, centroid_mz]

    stream = fine if presorted else sorted(fine, key=lambda item: (-item[1], item[0]))
    for mz, p in stream:
        fwhm = fwhm_of(mz)
        pos = bisect.bisect_left(cluster_mzs, mz)
        best_idx = None
        best_dist = fwhm
        if pos > 0:
            dist = mz - cluster_mzs[pos - 1]
            if dist < best_dist:
                best_dist = dist
                best_idx = pos - 1
        if pos < len(cluster_mzs):
            dist = cluster_mzs[pos] - mz
            if dist < best_dist:
                best_idx = pos
        if best_idx is not None:
            c = clusters[best_idx]
            c[0] += p
            c[1] += p * mz
            c[2] = c[1] / c[0]
            cluster_mzs[best_idx] = c[2]
        else:
            cluster_mzs.insert(pos, mz)
            clusters.insert(pos, [p, p * mz, mz])

    return [(c[2], c[0]) for c in clusters]


def _iter_fine_peaks(formula_str: str, charge: int):
    """Yield ``(mz, prob)`` in descending probability order from IsoSpecPy, bounded against OOM."""
    import IsoSpecPy

    zabs = abs(charge)
    e_shift = charge * _ELECTRON
    iso = IsoSpecPy.IsoOrderedGenerator(formula=formula_str, get_confs=False)
    cum = 0.0
    max_p = 0.0
    count = 0
    for mass, prob in iso:
        if prob <= 0.0:
            break
        if count == 0:
            max_p = prob
        elif prob < max_p * _PROB_CUTOFF_RATIO:
            break
        yield (mass - e_shift) / zabs, prob
        cum += prob
        count += 1
        if cum >= PROB_COVER or count >= MAX_CONFS:
            break


@lru_cache(maxsize=256)
def _pattern(formula: str, adduct: str, resolution: str | float):
    res = _normalize_resolution(resolution)
    counts, z = ion_composition(formula, adduct)
    mono_mz, ion_formula = ion_mz(formula, adduct)
    zabs = abs(z)
    fine_stream = _iter_fine_peaks(_formula_string(counts), z)

    if isinstance(res, str) and RESOLUTIONS[res] is None:
        by_offset: dict[int, list[float]] = {}
        for mz, p in fine_stream:
            c = by_offset.setdefault(round((mz - mono_mz) * zabs), [0.0, 0.0])
            c[0] += p
            c[1] += p * mz
        merged = sorted((c[1] / c[0], c[0]) for c in by_offset.values())
    else:
        merged = _merge(fine_stream, res, presorted=True)

    top = max(p for _, p in merged)
    merged = [(mz, p / top * 100.0) for mz, p in merged if p / top * 100.0 >= MIN_REL]
    offsets = [round((mz - mono_mz) * zabs) for mz, _ in merged]
    seen: dict[int, int] = {}
    for o in offsets:
        seen[o] = seen.get(o, 0) + 1
    used: dict[int, int] = {}
    peaks = []
    for (mz, ab), o in zip(merged, offsets):
        label = _label(o)
        if seen[o] > 1:
            used[o] = used.get(o, 0) + 1
            label += f" ({_sub_label(used[o])})"
        peaks.append({"label": label, "offset": o, "mz": mz, "abundance": ab})

    return {
        "mono_mz": mono_mz,
        "ion_formula": ion_formula,
        "charge": z,
        "resolution": res,
        "peaks": peaks,
    }


def pattern(formula: str, adduct: str, resolution: str | int | float = DEFAULT_RESOLUTION):
    """Theoretical isotope pattern as ``{"mono_mz", "ion_formula", "charge", "resolution",
    "peaks": [{"label", "offset", "mz", "abundance" (base peak = 100)}]}``, sorted by m/z.

    ``resolution`` may be a preset name in ``RESOLUTIONS`` or a positive numeric resolving power.
    Raises ``ValueError`` for invalid formulas, adducts, or resolutions.
    """
    res_key = _normalize_resolution(resolution)
    res = _pattern((formula or "").strip(), adduct, res_key)
    return {**res, "peaks": [dict(p) for p in res["peaks"]]}


def match_tolerance(resolution: str | int | float, tol_ppm: float) -> tuple[float, bool]:
    """Return ``(tolerance, is_da)``: ``(UNIT_TOL_DA, True)`` for Unit mass, else ``(tol_ppm, False)``."""
    res = _normalize_resolution(resolution)
    return (UNIT_TOL_DA, True) if (isinstance(res, str) and RESOLUTIONS[res] is None) else (tol_ppm, False)


def _infer_mono_and_zabs(peaks, mono_mz: float | None, charge: int | None) -> tuple[float, int]:
    if mono_mz is None:
        m0 = [p for p in peaks if p.get("offset") == 0]
        ref = max(m0, key=lambda p: p["abundance"]) if m0 else peaks[0]
        mono_mz = float(ref["mz"])
    else:
        mono_mz = float(mono_mz)

    if charge is not None and int(charge) != 0:
        zabs = abs(int(charge))
    else:
        ratios = [
            abs(p["offset"]) / abs(p["mz"] - mono_mz)
            for p in peaks
            if p.get("offset", 0) != 0 and abs(p["mz"] - mono_mz) > 0.05
        ]
        zabs = max(1, round(sum(ratios) / len(ratios))) if ratios else 1
    return mono_mz, zabs


def _jensen_shannon_similarity(theo_vec: list[float], obs_vec: list[float]) -> float:
    """Metric similarity ``1 - sqrt(JSD_base2(P, Q))`` in ``[0, 1]`` on normalized distributions."""
    st = sum(theo_vec)
    so = sum(obs_vec)
    if st <= 0.0 or so <= 0.0:
        return 0.0
    jsd = 0.0
    for t, o in zip(theo_vec, obs_vec):
        p = t / st
        q = o / so
        m = 0.5 * (p + q)
        if p > 0.0:
            jsd += 0.5 * p * math.log2(p / m)
        if q > 0.0:
            jsd += 0.5 * q * math.log2(q / m)
    return max(0.0, min(1.0, 1.0 - math.sqrt(max(0.0, jsd))))


def similarity(
    peaks,
    observed,
    resolution: str | int | float = DEFAULT_RESOLUTION,
    tol_ppm: float = 5.0,
    *,
    mono_mz: float | None = None,
    charge: int | None = None,
):
    """Compare theoretical isotope ``peaks`` against observed ``[(mz, intensity), ...]``.

    Matches theoretical peaks strongest-first (each observed peak used at most once) within
    ``tol_ppm`` (or ``UNIT_TOL_DA`` for Unit mass). Unmatched observed peaks that fall inside
    the candidate's isotope envelope (>= 2 % of the strongest matched peak, outside matched
    peak windows, and near an integer nominal isotope offset) are included as unexpected peaks
    so absent heteroatoms (10B, 34S, 37Cl, 81Br) are penalized.

    Score is the Jensen-Shannon metric similarity ``1 - sqrt(JSD_2(P, Q))`` in ``[0, 1]``.

    Returns::
        {
            "score": float,
            "rows": [{"label", "mz", "abundance", "obs_mz", "obs_rel", "ppm"}, ...],
            "extra": [{"mz", "obs_rel", "offset"}, ...],
        }
    """
    tol, in_da = match_tolerance(resolution, tol_ppm)
    if not peaks:
        return {"score": 0.0, "rows": [], "extra": []}

    windows = [tol if in_da else p["mz"] * tol * 1e-6 for p in peaks]
    used: set[int] = set()
    hit: dict[int, int] = {}
    for i in sorted(range(len(peaks)), key=lambda k: -peaks[k]["abundance"]):
        t = peaks[i]["mz"]
        window = windows[i]
        cand = [
            j
            for j, (mz, inten) in enumerate(observed)
            if j not in used
            and math.isfinite(mz)
            and math.isfinite(inten)
            and inten > 0.0
            and abs(mz - t) <= window
        ]
        if cand:
            j = max(cand, key=lambda k: observed[k][1])
            used.add(j)
            hit[i] = j

    obs_matched = [observed[hit[i]][1] if i in hit else 0.0 for i in range(len(peaks))]
    top = max(obs_matched) if hit else 0.0

    rows = []
    for i, p in enumerate(peaks):
        j = hit.get(i)
        rows.append({
            "label": p["label"],
            "mz": p["mz"],
            "abundance": p["abundance"],
            "obs_mz": observed[j][0] if j is not None else None,
            "obs_rel": (obs_matched[i] / top * 100.0) if j is not None else None,
            "ppm": ((observed[j][0] - p["mz"]) / p["mz"] * 1e6) if j is not None else None,
        })

    if not hit or top <= 0.0:
        return {"score": 0.0, "rows": rows, "extra": []}

    ref_mono, zabs = _infer_mono_and_zabs(peaks, mono_mz, charge)
    offsets = [p.get("offset", 0) for p in peaks]
    lo_off = min(-1, min(offsets))
    hi_off = max(2, max(offsets))
    mass_win = 0.35 if in_da else 0.08

    extra_items: list[tuple[float, float, float, int]] = []
    for j, (mz, inten) in enumerate(observed):
        if j in used or not (math.isfinite(mz) and math.isfinite(inten)) or inten <= 0.0:
            continue
        rel = inten / top * 100.0
        if rel < _EXTRA_MIN_REL:
            continue
        diff_u = (mz - ref_mono) * zabs
        off = round(diff_u)
        if not (lo_off <= off <= hi_off) or abs(diff_u - off) > mass_win:
            continue
        if any(abs(mz - peaks[i]["mz"]) <= windows[i] for i in hit):
            continue
        extra_items.append((float(mz), float(inten), float(rel), int(off)))

    extra_items.sort(key=lambda item: item[0])
    extra = [{"mz": mz, "obs_rel": rel, "offset": off} for mz, _, rel, off in extra_items]

    theo_vec = [float(p["abundance"]) for p in peaks] + [0.0] * len(extra_items)
    obs_vec = obs_matched + [inten for _, inten, _, _ in extra_items]
    score = _jensen_shannon_similarity(theo_vec, obs_vec)
    return {"score": score, "rows": rows, "extra": extra}
