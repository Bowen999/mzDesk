"""MS2 小类：清洗与可视化，库检索（MassBank / GNPS 本地索引），相似度 + 镜像图（matchms / ms_entropy / 自定义），碎片解释（MetFrag）。"""
import copy
import re
import math
from functools import lru_cache

from mzdesk.api import common
from mzdesk.api.common import EngineError, InputError, fmt, signed
from mzdesk.shared import ms2_clean, ms2_formats, ms2_plot
from mzdesk.shared.spectrum import detect_format, first_record

PRIMARY_METHOD = "SpectralEntropy (weighted)"
FALLBACK_METHOD = "CosineGreedy"


def _finite(score):
    return isinstance(score, (int, float)) and math.isfinite(score)


_Y_TITLE = {"None": "Intensity"}


def run_clean(inputs):
    warnings = []
    peaks, file_mz = common.spectrum(inputs, "spectrum", "MS2 spectrum", warnings)
    spectrum_value = inputs.get("spectrum") or {}
    raw = str(spectrum_value.get("value") or "")
    precursor_mz = common.number(inputs, "precursor_mz", "Precursor m/z", positive=True)
    if precursor_mz is None and file_mz:
        precursor_mz = file_mz
        warnings.append(f"Precursor m/z {file_mz:.4f} is read from the spectrum.")
    elif precursor_mz is not None and file_mz and abs(precursor_mz - file_mz) > 0.01:
        warnings.append(f"The spectrum header says precursor m/z {file_mz:.4f}; the form value {precursor_mz:.4f} is used.")
    mode = str(inputs.get("ion_mode") or "Positive").strip().lower()
    if mode not in ("positive", "negative"):
        raise InputError(f"Ion mode must be Positive or Negative, not {inputs.get('ion_mode')!r}.")
    ion_mode = "Negative" if mode == "negative" else "Positive"
    noise = common.number(inputs, "noise_pct", "Noise threshold", default=0.0, minimum=0, maximum=100)
    tol = common.number(inputs, "precursor_tol", "Precursor tolerance", default=0.02, positive=True)
    normalize = inputs.get("normalize") or "None"
    sort_by = inputs.get("sort_by") or "m/z"
    if normalize not in ms2_clean.NORMALIZE or sort_by not in ms2_clean.SORT_BY:
        raise InputError("Unknown normalization or sort order.")
    remove = common.flag(inputs, "remove_precursor", "Remove precursor")
    if remove and precursor_mz is None:
        warnings.append("Remove precursor is on but there is no precursor m/z; no peak was removed.")
    detected = "USI (GNPS / MassIVE)" if spectrum_value.get("source") == "USI" else detect_format(raw)

    res = ms2_clean.clean_spectrum(peaks, noise_pct=noise, normalize=normalize, precursor_mz=precursor_mz,
                                   remove_precursor=remove, precursor_tol=tol, sort_by=sort_by)
    rows = res["rows"]
    n_noise = sum(r["reason"] == "noise" for r in rows)
    n_prec = sum(r["reason"] == "precursor" for r in rows)
    if not res["n_out"]:
        warnings.append("Every peak was removed.")
    fig, cards = ms2_plot.spectrum_figure(
        [(r["mz"], r["intensity"]) for r in rows], precursor_mz=precursor_mz, precursor_tol=tol,
        y_title=_Y_TITLE.get(normalize, "Intensity (cleanup scale)"),
        dim={i: r["reason"] for i, r in enumerate(rows) if not r["kept"]})
    for card, row in zip(cards, rows):
        card["rows"][1] = ["Rel. int. (input base)", f"{ms2_plot.fmt_rel(row['rel'])} %"]
    if normalize == "None":
        scale_help = "The axis and Intensity use input intensities; no normalization was requested."
    else:
        scale_help = f"The axis and Intensity use the cleanup scale ({normalize}), based on the kept peaks; removed peaks can exceed it."
    figure_help = [scale_help, "Rel. int. (input base) is the percentage of the input base peak before removal."]
    if normalize != "None" and not res["n_out"]:
        figure_help.append("No peaks were kept, so there is no kept-peak normalization reference.")
    return {"outputs": {
        "summary": {"values": {
            "Detected format": detected, "Peaks in": str(res["n_in"]), "Peaks out": str(res["n_out"]),
            "Removed": {"value": str(res["n_in"] - res["n_out"]), "note": f"{n_noise} noise · {n_prec} precursor"}}},
        "spectrum": common.plotly(fig, peaks=cards, help=figure_help),
        "peaks": {"rows": [[ms2_plot.fmt_mz(r["mz"]), ms2_plot.fmt_intensity(r["intensity"]), ms2_plot.fmt_rel(r["rel"]),
                            "yes" if r["kept"] else "no", r["reason"] or common.MISSING] for r in rows]},
        "formats": {"formats": ms2_formats.all_formats(res["peaks"], precursor_mz=precursor_mz, ion_mode=ion_mode,
                                                       name=first_record(raw)["name"])},
    }, "warnings": warnings}


def run_similarity(inputs):
    from mzdesk.ms2 import mirror_plot
    from mzdesk.ms2 import ms2_similarity as sim

    warnings = []
    query, query_file_mz = common.spectrum(inputs, "query", "Query spectrum", warnings)
    ref, ref_file_mz = common.spectrum(inputs, "reference", "Reference spectrum", warnings)
    query_field_mz = common.number(inputs, "query_precursor", "Query precursor m/z", positive=True)
    ref_field_mz = common.number(inputs, "reference_precursor", "Reference precursor m/z", positive=True)
    query_mz = query_field_mz or query_file_mz
    ref_mz = ref_field_mz or ref_file_mz
    if query_field_mz is None and query_file_mz:
        warnings.append(f"Query precursor m/z {query_file_mz:.4f} is read from the spectrum.")
    elif query_field_mz is not None and query_file_mz and abs(query_field_mz - query_file_mz) > 0.01:
        warnings.append(f"The query spectrum header says precursor m/z {query_file_mz:.4f}; the form value {query_field_mz:.4f} is used.")
    if ref_field_mz is None and ref_file_mz:
        warnings.append(f"Reference precursor m/z {ref_file_mz:.4f} is read from the spectrum.")
    elif ref_field_mz is not None and ref_file_mz and abs(ref_field_mz - ref_file_mz) > 0.01:
        warnings.append(f"The reference spectrum header says precursor m/z {ref_file_mz:.4f}; the form value {ref_field_mz:.4f} is used.")
    tol = common.number(inputs, "tol_da", "Fragment tolerance", default=0.02, positive=True, maximum=5)
    threshold = common.number(inputs, "threshold", "Score threshold", default=0.7, minimum=-1, maximum=1)
    ionmode = str(inputs.get("ion_mode") or "Positive").strip().lower()
    if ionmode not in ("positive", "negative"):
        raise InputError(f"Ion mode must be Positive or Negative, not {inputs.get('ion_mode')!r}.")
    deep = common.flag(inputs, "deep", "Deep-learning scores")
    if query_mz is None or ref_mz is None:
        warnings.append("Without both precursor m/z values, modified-cosine, neutral-loss and deep-learning scores are N/A.")

    try:
        results = sim.compute_all_similarities(query, ref, query_mz, ref_mz, tolerance=tol,
                                               use_deep=deep, ionmode=ionmode)
    except ValueError as exc:
        raise InputError(str(exc)) from None

    by_name = {r["method"]: r for r in results}
    primary = by_name.get(PRIMARY_METHOD)
    if primary is None or not _finite(primary.get("score")):
        primary = by_name.get(FALLBACK_METHOD)
        if primary is not None and _finite(primary.get("score")):
            warnings.append(f"{PRIMARY_METHOD} is unavailable; the primary score is {FALLBACK_METHOD}.")
        else:
            primary = None
    finite = [r for r in results if _finite(r.get("score"))]
    n_pass = sum(1 for r in finite if r["score"] >= threshold)
    summary = mirror_plot.match_summary(query, ref, tol)
    fig, cards = mirror_plot.build_mirror_figure(query, ref, query_mz, ref_mz, tolerance=tol, labels=("Query", "Reference"), height=480)
    return {"outputs": {
        "summary": {"values": {
            "Primary score": {"value": fmt(primary["score"], 4), "note": primary["method"]} if primary else common.MISSING,
            "Metrics ≥ threshold": {"value": f"{n_pass} / {len(finite)}", "note": f"threshold {threshold:g}"},
            "Matched peaks": str(summary["matched_pairs"]),
            "Query matched": {"value": f"{summary['query_matched_pct']:.0f}", "note": f"{summary['query_matched']} / {summary['query_total']} peaks"},
            "Reference matched": {"value": f"{summary['ref_matched_pct']:.0f}", "note": f"{summary['ref_matched']} / {summary['ref_total']} peaks"}}},
        "mirror": common.plotly(fig, peaks=cards),
        "scores": {"rows": [[r["category"], r["method"], fmt(r.get("score"), 4),
                             common.MISSING if r.get("matches") is None else str(r["matches"]),
                             ("yes" if r["score"] >= threshold else "no") if _finite(r.get("score")) else common.MISSING,
                             r.get("note") or ""] for r in results]},
    }, "warnings": warnings}


@lru_cache(maxsize=16)
def _metfrag(smiles, peaks, adduct, precursor_mz, tree_depth, tol_abs, tol_ppm):
    from mzdesk.ms2 import metfrag_engine as mf

    try:
        return mf.run_metfrag(smiles, list(peaks), adduct, precursor_mz, tree_depth, tol_abs, tol_ppm)
    except mf.MetFragError as exc:
        raise EngineError(str(exc), exc.log) from None
    except ValueError as exc:
        raise InputError(str(exc)) from None


_KIND = {"precursor": "Precursor ion", "fragment": "MetFrag fragment", "": "Not explained"}


def fragment_peak_card(a, adduct):
    """Build a PeakCard dict for a MetFrag annotation row (shared by ms2_fragments and lipid_fragments)."""
    rows = []
    if a["ion_formula"]:
        rows.append(["Ion formula", a["ion_formula"]])
    if a["calc_mz"] is not None:
        rows.append(["Theor. m/z", fmt(a["calc_mz"], 4)])
    if a["ppm"] is not None:
        rows.append(["Mass error", f"{signed(a['ppm'], 1)} ppm"])
    if a["kind"] == "fragment" and a["nl"] is not None:
        rows.append(["Neutral loss", fmt(a["nl"], 4)])
    rows.append(["Rel. intensity", f"{fmt(a['rel'], 1)} %"])
    kind = f"Precursor ion · {adduct}" if a["kind"] == "precursor" else _KIND[a["kind"]]
    role = a["kind"] if a["kind"] in ("precursor", "fragment") else ""
    img = f"data:image/png;base64,{a['b64']}" if a.get("b64") else ""
    svg = a.get("svg") or ""
    smiles = a.get("smiles") or ""
    card = {
        "mz": a["mz"], "rel": a["rel"], "on": bool(a["annotated"]), "kind": kind,
        "role": role, "rows": rows, "img": img,
    }
    if svg:
        card["svg"] = svg
    if smiles:
        card["smiles"] = smiles
    if svg or img or smiles or card["on"]:
        card["clickable"] = True
    return card


def fragment_structure_cell(a, card):
    """Peaks table col 7 ('Fragment structure'): thumbnail + modal payload matching PeakCard."""
    img = f"data:image/png;base64,{a['b64']}" if a.get("b64") else ""
    svg = a.get("svg") or ""
    smiles = a.get("smiles") or ""
    if not (svg or img):
        return ""
    cell = {"modal": dict(card)}
    if img:
        cell["img"] = img
    if svg:
        cell["svg"] = svg
    if smiles:
        cell["smiles"] = smiles
    return cell


def explain_fragments(inputs):
    """Parse Fragment Explanation form and run cached MetFrag -> (result, adduct, warnings)."""
    from mzdesk.ms2 import metfrag_engine as mf

    warnings = []
    smiles = common.structure(inputs, label="Candidate structure", warnings=warnings)["smiles"]
    common.note_isotope_labels(warnings, smiles, "The fragment ion formulas and m/z values are")       # the theoretical precursor m/z follows the labels
    precursor_mz, positive, adduct = common.precursor(inputs)
    peaks, file_mz = common.spectrum(inputs, "ms2", "MS2 spectrum", warnings)
    if precursor_mz is None and file_mz:
        precursor_mz = file_mz
        warnings.append(f"Precursor m/z {file_mz:.4f} is read from the spectrum.")
    elif precursor_mz is not None and file_mz and abs(precursor_mz - file_mz) > 0.01:
        warnings.append(f"The MS2 file says precursor m/z {file_mz:.4f}; the form value {precursor_mz:.4f} is used.")
    adduct = adduct or ("[M+H]+" if positive else "[M-H]-")
    if adduct not in mf.ADDUCTS:
        raise InputError(f"MetFrag does not support {adduct}. Supported: {', '.join(mf.ADDUCTS)}.")
    if mf.ADDUCTS[adduct]["positive"] != positive:
        raise InputError(f"{adduct} does not match the ion mode.")
    depth = int(common.number(inputs, "tree_depth", "Tree depth", default=2, minimum=1, maximum=4))
    tol_abs = common.number(inputs, "tol_abs", "Absolute tolerance", default=0.002, minimum=0)
    tol_ppm = common.number(inputs, "tol_ppm", "Relative tolerance", default=10.0, minimum=0)

    result = copy.deepcopy(_metfrag(smiles, tuple(peaks), adduct, precursor_mz, depth, tol_abs, tol_ppm))
    warnings += result["warnings"]
    return result, adduct, warnings


def run_fragments(inputs):
    from mzdesk.ms2 import metfrag_engine as mf

    result, adduct, warnings = explain_fragments(inputs)
    ann = result["annotation"]
    total = sum(a["intensity"] for a in ann) or 1.0
    explained = [a for a in ann if a["annotated"]]
    sign = "+" if result["positive"] else "-"

    cards = [fragment_peak_card(a, adduct) for a in ann]
    fig = mf.build_figure(result)
    return {"outputs": {
        "summary": {"values": {
            "Explained peaks": f"{len(explained)} / {len(ann)}",
            "Explained intensity": f"{sum(a['intensity'] for a in explained) / total * 100:.1f}",
            "Theoretical precursor m/z": {"value": fmt(result["theo_precursor_mz"], 4), "note": adduct},
            "Ion formula": result["ion_formula"] + sign}},
        "spectrum": common.plotly(fig, peaks=cards),
        "peaks": {"rows": [[fmt(a["mz"], 4), fmt(a["rel"], 1), _KIND[a["kind"]], a["ion_formula"] or common.MISSING,
                            fmt(a["calc_mz"], 4), signed(a["ppm"], 1) if a["ppm"] is not None else common.MISSING,
                            fmt(a["nl"], 4) if a["kind"] == "fragment" else common.MISSING,
                            fragment_structure_cell(a, card)] for a, card in zip(ann, cards)]},
    }, "warnings": warnings}


# 库谱的网页：MassBank 官方记录页；GNPS 用经典库页面（外部 gnps2 的 /gnpslibraryspectrum 地址现在返回 404）
RECORD_URL = {"MassBank": "https://massbank.eu/MassBank/RecordDisplay?id={}",
              "GNPS": "https://gnps.ucsd.edu/ProteoSAFe/gnpslibraryspectrum.jsp?SpectrumID={}"}
SHORT_METRIC = {"SpectralEntropy (weighted)": "entropy", "SpectralEntropy (unweighted)": "unweighted entropy"}
LIBRARY_PAGE_SIZE = 100


def _names(inputs, key, label, allowed, default):
    value = inputs.get(key)
    if value is None:
        return list(default)
    if isinstance(value, str):
        value = [value]
    if not isinstance(value, (list, tuple)) or not value:
        raise InputError(f"Select at least one {label}.")
    bad = [v for v in value if v not in allowed]
    if bad:
        raise InputError(f"Unknown {label}: {', '.join(map(str, bad))}.")
    return list(value)


def run_library(inputs):
    from urllib.parse import quote

    from mzdesk.ms2 import library_index as lx
    from mzdesk.ms2 import library_search as ls
    from mzdesk.ms2 import metric_names as mn
    from mzdesk.ms2 import mirror_plot
    from mzdesk.spec import LIBRARIES, LIBRARY_DEFAULT_METRICS

    warnings = []
    spectrum_type = inputs.get("spectrum_type") or "MS/MS"
    if spectrum_type not in ls.SPECTRUM_TYPES:
        raise InputError("Spectrum type must be MS/MS or EI.")
    ei = spectrum_type == "EI"
    peaks, file_mz = common.spectrum(inputs, "ms2", "Query spectrum", warnings)
    libraries = _names(inputs, "libraries", "library", LIBRARIES, LIBRARIES)
    metrics = _names(inputs, "metrics", "metric", mn.LIBRARY_ORDER, LIBRARY_DEFAULT_METRICS)
    threshold = common.number(inputs, "threshold", "Score threshold", default=0.7, minimum=-1, maximum=1)
    if ei:
        # EI has no precursor and always matches at unit mass; MS/MS-only fields may be hidden
        # by the page, so do not validate them here (an old/API value is ignored, not an error).
        raw_precursor = inputs.get("precursor")
        if (isinstance(raw_precursor, dict) and str(raw_precursor.get("precursor_mz") or "").strip()) or file_mz is not None:
            warnings.append("The precursor m/z is not used for EI spectra; it was ignored.")
        field_mz, positive, adduct = None, True, None
        tol_ppm, tol_da = 10.0, ls.EI_TOLERANCE
    else:
        field_mz, positive, adduct = common.precursor(inputs)
        tol_ppm = common.number(inputs, "tol_ppm", "Precursor tolerance", default=10.0, positive=True, maximum=1000)
        tol_da = common.number(inputs, "tol_da", "Fragment tolerance", default=0.02, positive=True, maximum=5)

    precursor_mz = field_mz or file_mz
    if ei:
        precursor_mz = None
    elif precursor_mz is None:
        raise InputError("Precursor m/z is required for an MS/MS library search. Enter it, or use a spectrum whose MGF / MSP header has it "
                         "(for an EI spectrum, set the spectrum type to EI).")
    elif field_mz is None:
        warnings.append(f"Precursor m/z {file_mz:.4f} is read from the spectrum.")
    elif file_mz and abs(field_mz - file_mz) > 0.01:
        warnings.append(f"The spectrum header says precursor m/z {file_mz:.4f}; the form value {field_mz:.4f} is used.")

    try:
        res = ls.search(peaks, spectrum_type, libraries, metrics, threshold, precursor_mz=precursor_mz, positive=positive, adduct=adduct,
                        precursor_tol_ppm=tol_ppm, tolerance=tol_da, top_n=LIBRARY_PAGE_SIZE)
    except lx.LibraryMissing as exc:
        raise EngineError(str(exc)) from None
    except ValueError as exc:
        raise InputError(str(exc)) from None
    except ImportError as exc:
        raise EngineError(f"{exc.name or 'A required package'} is not installed on this server, so the library search cannot run.") from None
    warnings += res["warnings"]
    warnings += [f"{name}: {text}" for name, text in res["notes"].items()]

    used, tol = res["metrics"], res["tolerance"]
    hits = res["hits"]
    rank = res["rank_metric"] or used[0]               # 第一个对命中有分数的所选指标（第一个若全是 N/A 就跳过）
    if hits and rank != used[0]:
        skipped = used[:used.index(rank)]
        warnings.append(f"Ranked by {rank}, the first selected metric that applies ({', '.join(skipped)} "
                        f"{'is' if len(skipped) == 1 else 'are'} N/A for every hit).")
    ms_cols = ["Rank", "Library", "Accession", "Name"] + ([] if ei else ["Adduct", "Precursor m/z", "Δ ppm"]) + ["Matched peaks"]
    columns = ms_cols + used + ["Instrument / CE"]

    def score_cell(v):
        if v is None:
            return common.MISSING
        return {"badge": f"{v:.4f}", "tone": "good"} if v >= threshold else f"{v:.4f}"

    rows = []
    for h in hits:
        acc = h["accession"]
        cells = [str(h["rank"]), h["library"], {"text": acc, "url": RECORD_URL[h["library"]].format(quote(acc, safe=""))} if acc else common.MISSING,
                 h["name"] or common.MISSING]
        if not ei:
            cells += [h["adduct"] or common.MISSING, fmt(h["precursor_mz"], 4), signed(h["ppm"], 1)]
        cells += [str(h["matches"])] + [score_cell(h["scores"][m]) for m in used]
        cells.append(" · ".join(x for x in (h["instrument"], h["collision_energy"]) if x) or common.MISSING)
        rows.append(cells)

    libs = res["libraries"]
    pre = res["prefilter"]
    n_scored = res["n_candidates"]
    if ei:
        scored_note = (f"top {pre['kept']:,} of {pre['total']:,} EI spectra by entropy" if pre and pre["dropped"]
                       else (f"all {pre['total']:,} EI spectra" if pre else "no EI spectra in the libraries"))
    else:
        scored_note = (f"within {tol_ppm:g} ppm" + (f", {adduct}" if adduct else "")) if n_scored else "no spectrum within the precursor window"
        if res["hidden_copies"]:
            scored_note += f" · {res['hidden_copies']:,} GNPS copies of MassBank spectra hidden"
    hits_note = f"any of {len(used)} metric{'s' if len(used) != 1 else ''} ≥ {threshold:g}"
    no_metric = n_scored > 0 and not res.get("n_metrics_scored", 1)
    if no_metric:
        hits_note += " · no applicable metric"
    summary = {
        "Best hit": ({"value": hits[0]["name"] or hits[0]["accession"], "note": f"{hits[0]['library']} {hits[0]['accession']}"} if hits else common.MISSING),
        "Rank score": ({"value": fmt(hits[0]["scores"][rank], 4), "note": rank} if hits and hits[0]["scores"][rank] is not None else common.MISSING),
        "Hits ≥ threshold": {"value": str(res["n_kept"]), "note": hits_note},
        "Candidates scored": {"value": f"{n_scored:,}", "note": scored_note},
        "Libraries": {"value": " · ".join(l["name"] for l in libs), "note": " · ".join(l["version"] or "unknown version" for l in libs)},
    }
    outputs = {"summary": {"values": summary}, "hits": {"rows": rows, "columns": columns, "count": res["n_kept"]}}
    if hits and res["top_peaks"] is not None:
        top_mz, top_rel = res["top_peaks"]
        label = f"{hits[0]['library']} {hits[0]['accession']}"
        fig, cards = mirror_plot.build_mirror_figure(peaks, list(zip(top_mz.tolist(), top_rel.tolist())), precursor_mz, res["top_precursor"],
                                              tolerance=tol, labels=("Query", label), height=480)
        outputs["mirror"] = common.plotly(fig, peaks=cards)
    return {"outputs": outputs, "warnings": warnings}


REFERENCE_ROW_LIMIT = 1000          # 表里最多列这么多条参考谱（咖啡因约 460 条）


def run_reference(inputs):
    """Reference Spectra 页：结构 -> 本地 MassBank / GNPS 里同一化合物（InChIKey 前 14 位）的实测谱；可选查询谱逐条打分。"""
    from collections import Counter
    from urllib.parse import quote

    from mzdesk.ms2 import library_index as lx
    from mzdesk.ms2 import metric_names as mn
    from mzdesk.ms2 import reference_lookup as rl
    from mzdesk.spec import LIBRARIES

    warnings = []
    smiles = common.structure(inputs, warnings=warnings)["smiles"]
    libraries = _names(inputs, "libraries", "library", LIBRARIES, LIBRARIES)
    kinds = _names(inputs, "kinds", "spectrum type", rl.KINDS, rl.KINDS)
    ion_mode = inputs.get("ion_mode") or "Any"
    if ion_mode not in rl.ION_MODES:
        raise InputError(f"Ion mode must be one of {', '.join(rl.ION_MODES)}.")
    query, query_mz = common.spectrum(inputs, "ms2", "My spectrum", warnings, required=False)
    tol = common.number(inputs, "tol_da", "Fragment tolerance", default=0.02, positive=True, maximum=5)
    wanted = str(inputs.get("plot") or "").strip()
    try:
        res = rl.lookup(smiles, libraries, kinds=kinds, ion_mode=ion_mode, query=query or None, tolerance=tol)
    except lx.LibraryMissing as exc:
        raise EngineError(str(exc)) from None
    except ValueError as exc:
        raise InputError(str(exc)) from None
    except ImportError as exc:
        raise EngineError(f"{exc.name or 'A required package'} is not installed on this server, so the spectra cannot be scored.") from None
    warnings += res["warnings"]
    records = res["records"]
    scored = bool(query)
    libs = res["libraries"]

    columns = ["#", "Library", "Accession", "Name", "Type", "Ion mode", "Adduct", "Precursor m/z", "Peaks", "Instrument / CE", "Stereo"]
    if scored:
        columns += ["Entropy", "Cosine", "Matched peaks"]

    def score_cell(v):
        return common.MISSING if v is None else ({"badge": f"{v:.4f}", "tone": "good"} if v >= 0.7 else f"{v:.4f}")

    rows = []
    for n, r in enumerate(records[:REFERENCE_ROW_LIMIT], 1):
        acc = r["accession"]
        cells = [str(n), r["library"], {"text": acc, "url": RECORD_URL[r["library"]].format(quote(acc, safe=""))} if acc else common.MISSING,
                 r["name"] or common.MISSING, r["kind"], r["ion_mode"] or common.MISSING, r["adduct"] or common.MISSING,
                 fmt(r["precursor_mz"], 4), str(r["n_peaks"]),
                 " · ".join(x for x in (r["instrument"], r["collision_energy"]) if x) or common.MISSING,
                 "same" if r["same_stereo"] else {"text": "2D only", "help": f"InChIKey {r['inchikey']}: same 2D structure, different stereo or charge layer."}]
        if scored:
            cells += [score_cell(r["scores"].get(mn.ENTROPY_WEIGHTED)), score_cell(r["scores"].get(mn.COSINE_GREEDY)),
                      common.MISSING if r["matches"] is None else str(r["matches"])]
        rows.append({"cells": cells, "reference": {"library": r["library"], "row": r["row"], "accession": acc}})
    if len(records) > REFERENCE_ROW_LIMIT:
        warnings.append(f"{len(records):,} reference spectra were found; the table lists the first {REFERENCE_ROW_LIMIT:,}.")

    kind_count = Counter(r["kind"] for r in records)
    ion_count = Counter(r["adduct"] for r in records if r["adduct"])
    # Name card: MassBank names first (GNPS names often end in the adduct, "Caffeine [M+H]+"); a trailing adduct is cut off
    names = Counter(re.sub(r"\s*\[\d*M[^\]]*\]\d*[+-]*$", "", r["name"]).strip() for r in records
                    if r["name"] and r["library"] == "MassBank") or \
        Counter(re.sub(r"\s*\[\d*M[^\]]*\]\d*[+-]*$", "", r["name"]).strip() for r in records if r["name"])
    names.pop("", None)
    typed = (inputs.get("structure") or {})
    compound = (str(typed.get("value") or "").strip() if typed.get("mode") == "Name / ID / Formula" else "") or \
        (names.most_common(1)[0][0] if names else common.record_name(inputs, smiles))
    summary = {
        "Compound": {"value": compound, "note": res["key"] or res["key14"]},
        "Reference spectra": {"value": f"{len(records):,}", "note": " · ".join(f"{kind_count[k]:,} {k}" for k in rl.KINDS if kind_count[k]) or "none found"},
        "Ion types": ({"value": " · ".join(a for a, _ in ion_count.most_common(3)),
                       "note": f"{len(ion_count)} adduct{'s' if len(ion_count) != 1 else ''} in all"} if ion_count else common.MISSING),
        "Libraries": {"value": " · ".join(f"{l['name']} {l['found']:,}" for l in libs),
                      "note": " · ".join(l["version"] or "unknown version" for l in libs)},
    }
    if scored and records and records[0]["scores"].get(mn.ENTROPY_WEIGHTED) is not None:
        best = records[0]
        summary["Best match"] = {"value": fmt(best["scores"][mn.ENTROPY_WEIGHTED], 4), "note": f"{best['library']} {best['accession']} · entropy"}
    else:
        summary["Best match"] = common.MISSING
    outputs = {"summary": {"values": summary}, "spectra": {"rows": rows, "columns": columns, "count": len(records)}}

    if not records:
        warnings.append(f"No {' or '.join(kinds)} spectrum with InChIKey block {res['key14']} in {', '.join(l['name'] for l in libs)}"
                        + ("" if ion_mode == "Any" else f" ({ion_mode.lower()} mode)") + "."
                        + (" GNPS records without an InChIKey (about 1 in 5) cannot be found by structure; Library Search finds them by spectrum."
                           if "GNPS" in [l["name"] for l in libs] else ""))
        return {"outputs": outputs, "warnings": warnings}

    shown = records[0]
    if wanted:
        pick = next((r for r in records if r["accession"].lower() == wanted.lower()), None)
        if pick is None:
            warnings.append(f"{wanted} is not among the listed spectra; the first row is plotted.")
        else:
            shown = pick
    # the Selected spectrum block: this row until a click on another row fetches that one (POST /api/reference/spectrum, mzdesk/api/reference.py)
    # with what every row shares: the query structure's InChIKey, the compound name and my spectrum
    query_ctx = {"inchikey": res["key"], "compound": compound, "tol_da": tol,
                 "peaks": [[float(m), float(i)] for m, i in query] if scored else None, "precursor_mz": query_mz if scored else None}
    outputs["shown"] = {**reference_view(shown, query, query_mz, tol, compound), "query": query_ctx}
    return {"outputs": outputs, "warnings": warnings}


def reference_view(shown, query, query_mz, tol, compound):
    """One reference record -> the data of the Selected spectrum block (spec.refspectrum) without its "query":
    {"record": the record + "url", "spectrum": figure data, "formats": formats data, "peak_list": [(m/z, rel. intensity %)]}.
    query: my spectrum [(m/z, intensity)] or None (then the reference alone is drawn, else the mirror plot against it).
    The run (first row / Plot record) and a clicked row (mzdesk/api/reference.py) both build it here."""
    from urllib.parse import quote

    from mzdesk.ms2 import mirror_plot
    from mzdesk.ms2 import reference_lookup as rl

    peaks = rl.peaks_of(shown)
    label = f"{shown['library']} {shown['accession']}"
    out = {}
    if query:
        tol_used = 0.5 if shown["kind"] == "EI" else tol
        fig, cards = mirror_plot.build_mirror_figure(query, peaks, query_mz, shown["precursor_mz"], tolerance=tol_used,
                                                     labels=("My spectrum", "Reference"), height=480)
        out["spectrum"] = common.plotly(fig, peaks=cards, help=[f"Up: my spectrum. Down: {label}. Dark: matched peaks."])
    else:
        fig, cards = ms2_plot.spectrum_figure(peaks, precursor_mz=shown["precursor_mz"], y_title="Relative intensity (%)")
        for card in cards:
            card["rows"] = [["Rel. intensity", f"{card['rel']:.1f} %"]]
        meta = " · ".join(x for x in (shown["kind"], shown["adduct"], shown["instrument"], shown["collision_energy"]) if x)
        out["spectrum"] = common.plotly(fig, peaks=cards, help=[f"{label}: {meta}."])
    ion = shown["ion_mode"] or "Positive"
    out["formats"] = {"formats": ms2_formats.all_formats(peaks, precursor_mz=shown["precursor_mz"], ion_mode=ion,
                                                         name=f"{shown['name'] or compound} {shown['accession']}".strip())}
    out["peak_list"] = peaks
    acc = shown["accession"]
    out["record"] = {**shown, "url": RECORD_URL[shown["library"]].format(quote(acc, safe="")) if acc else None}
    return out


RUNNERS = {"ms2_clean": run_clean, "ms2_library": run_library, "ms2_reference": run_reference, "ms2_similarity": run_similarity,
           "ms2_fragments": run_fragments}
