"""Lipid Fragment Explanation workflow: a lipid (shorthand name, SMILES or drawing) and its MS2 spectrum in; names, a structure and the explained
peaks out.

Steps (spec.py stages): 1 Lipid name  2 Structure  3 Fragment explanation.   Result contract and the step runner: mzdesk/workflows/common.py.

The steps only chain two existing pages:
  1 + 2  Lipid Short Name (mzdesk/api/runners/lipid.py): LIPID+ L1 / L2 / L3, LIPID MAPS species / molecular species and the illustrative structure.
         A name only at the sum level (PC 34:1) is split into chains by the page's default rule; the drawing marks every assumed part.
  3      Fragment Explanation (mzdesk/api/runners/ms2.py run_fragments, MetFrag) on that structure, tree depth 3 by default.
A SMILES or a drawing gives no names (step 1 is skipped and the name cards show "—"); its structure is used as given.

Auto adduct: with a precursor m/z (typed or read from the spectrum header), the common MetFrag adduct (AUTO_ADDUCTS) of the chosen polarity whose
theoretical m/z is closest within the precursor tolerance; without one, or when none is close, [M+H]+ / [M-H]-.

Form field ids: lipid ({"mode": LIPID_MODE | "Draw" | "SMILES / InChI", "value"}), precursor, ms2, tree_depth, tol_abs, tol_ppm.
"""
from __future__ import annotations

import copy
import logging
import re
from dataclasses import dataclass, field

from mzdesk.api import common
from mzdesk.api.common import InputError
from mzdesk.spec import LIPID_NAME_MODE, MODULES, PIPELINES
from mzdesk.workflows.common import STATUS_DONE, STATUS_SKIPPED, StepRunner, block, make_answer, make_result, notes_block

log = logging.getLogger("mzdesk.workflows")

PIPELINE_ID = "lipid_fragments"
STEP_TITLES = {s["id"]: s["title"] for s in next(p for p in PIPELINES if p["id"] == PIPELINE_ID)["stages"]}
LIPID_MODE = LIPID_NAME_MODE
DEFAULT_DEPTH = 3
DEPTH_MIN, DEPTH_MAX = 1, 4
DEFAULT_TOL_ABS, DEFAULT_TOL_PPM = 0.002, 10.0
PRECURSOR_TOL_DA, PRECURSOR_TOL_PPM = 0.01, 10.0     # Auto adduct: the theoretical m/z must be this close to the precursor (the larger of the two)
# Common adducts eligible for Auto precursor matching (uncommon/permanently-charged adducts must be chosen manually)
AUTO_ADDUCTS = frozenset({
    "[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+", "[M+H-H2O]+",
    "[M-H]-", "[M+Cl]-", "[M+HCOO]-", "[M+CH3COO]-", "[M-CH3]-",
})
NO_NAME_HELP = "Names come only from a lipid short name."
NO_STRUCTURE_HINT = "Enter the structure as SMILES or draw it to explain the fragments."


@dataclass
class Query:
    """The form, parsed. name: the lipid shorthand ("" for a structure); lipid: its normalize() result (None for a structure); smiles: the structure
    given as SMILES or drawn ("" for a name). precursor_mz: typed, else read from the spectrum header, else None (theoretical). adduct: chosen, or
    None for Auto. ms2: the spectrum field as sent, handed on to Fragment Explanation."""
    name: str
    lipid: dict | None
    smiles: str
    precursor_mz: float | None
    positive: bool
    adduct: str | None
    ms2: dict
    peaks: list
    depth: int = DEFAULT_DEPTH
    tol_abs: float = DEFAULT_TOL_ABS
    tol_ppm: float = DEFAULT_TOL_PPM
    mode: str = LIPID_MODE
    warnings: list = field(default_factory=list)


def parse_inputs(inputs):
    """Form JSON -> Query. Raises InputError (HTTP 400): no lipid, an unreadable name (the Lipid Short Name page's sentence), a bad SMILES,
    no peaks, an adduct MetFrag does not have or that does not fit the ion mode, numbers out of range."""
    from mzdesk.api.runners import lipid as lipid_page
    from mzdesk.ms2 import metfrag_engine as mf

    warnings = []
    value = inputs.get("lipid")
    if value is not None and not isinstance(value, dict):
        raise InputError("Lipid: invalid input; expected an object with mode and value.")
    value = value or {}
    mode = value.get("mode") or LIPID_MODE
    name, lipid, smiles = "", None, ""
    if mode == LIPID_MODE:
        name = str(value.get("value") or "").strip()
        if not name:
            raise InputError("Lipid is required.")
        lipid = lipid_page.read_name(name)
    elif mode in ("SMILES / InChI", "Draw"):
        smiles = common.structure({"lipid": value}, "lipid", "Lipid", warnings=warnings)["smiles"]
    else:
        raise InputError(f"Lipid: unknown input mode {mode!r}; use {LIPID_MODE}, Draw or SMILES / InChI.")

    precursor_mz, positive, adduct = common.precursor(inputs)
    peaks, file_mz = common.spectrum(inputs, "ms2", "MS2 spectrum", warnings)
    if precursor_mz is None and file_mz:
        precursor_mz = file_mz
        warnings.append(f"Precursor m/z {file_mz:.4f} is read from the spectrum.")
    elif precursor_mz is not None and file_mz and abs(precursor_mz - file_mz) > 0.01:
        warnings.append(f"The MS2 file says precursor m/z {file_mz:.4f}; the form value {precursor_mz:.4f} is used.")
    if adduct is not None:
        if adduct not in mf.ADDUCTS:
            raise InputError(f"MetFrag does not support {adduct}. Supported: {', '.join(mf.ADDUCTS)}.")
        if mf.ADDUCTS[adduct]["positive"] != positive:
            raise InputError(f"{adduct} does not match the ion mode.")
    depth = int(common.number(inputs, "tree_depth", "Tree depth", default=DEFAULT_DEPTH, minimum=DEPTH_MIN, maximum=DEPTH_MAX))
    tol_abs = common.number(inputs, "tol_abs", "Absolute tolerance", default=DEFAULT_TOL_ABS, minimum=0)
    tol_ppm = common.number(inputs, "tol_ppm", "Relative tolerance", default=DEFAULT_TOL_PPM, minimum=0)
    # the header precursor is already in precursor_mz: hand the peaks on as plain text so Fragment Explanation does not say it twice
    ms2 = {"source": "Paste", "value": "\n".join(f"{mz:.6f} {inten:g}" for mz, inten in peaks)}
    return Query(name=name, lipid=lipid, smiles=smiles, precursor_mz=precursor_mz, positive=positive, adduct=adduct, ms2=ms2, peaks=peaks,
                 depth=depth, tol_abs=tol_abs, tol_ppm=tol_ppm, mode=mode, warnings=warnings)


# ---------------------------------------------------------------- helpers
def _module_block(module_id, block_id, data, title=None, **extra):
    """The spec block `block_id` of a module page with the data its runner returned; the id stays (one workflow, one block per id)."""
    module = next(m for m in MODULES if m["id"] == module_id)
    spec_block = copy.deepcopy(next(b for b in module["outputs"] if b.get("id") == block_id))
    if title is not None:
        spec_block["title" if spec_block["type"] != "figure" else "label"] = title
    return {**spec_block, **extra, "data": data}


def pick_adduct(smiles, positive, precursor_mz):
    """Auto adduct -> (adduct, note or None). The common MetFrag adduct (AUTO_ADDUCTS) of this polarity whose theoretical m/z is closest to the
    precursor, when it is within PRECURSOR_TOL_DA or PRECURSOR_TOL_PPM; else [M+H]+ / [M-H]- with a note. Permanently charged ([M]+) and uncommon
    adducts ([M+H-2H2O]+, [M+C3H10N]+, [M+2Na-H]+, [M+Na-2H]-) are left out and must be chosen manually."""
    from mzdesk.ms2 import metfrag_engine as mf

    default = "[M+H]+" if positive else "[M-H]-"
    if precursor_mz is None:
        return default, None
    default_info = mf.precursor_info(smiles, default)
    if default_info.get("error"):
        return default, None            # Fragment Explanation reports the structure problem itself
    tol = max(PRECURSOR_TOL_DA, precursor_mz * PRECURSOR_TOL_PPM * 1e-6)
    best = None
    for name, add in mf.ADDUCTS.items():
        if add["positive"] != positive or name not in AUTO_ADDUCTS:
            continue
        info = mf.precursor_info(smiles, name)
        if info.get("error"):
            continue
        diff = abs(info["theo_mz"] - precursor_mz)
        if best is None or diff < best[1]:
            best = (name, diff)
    if best and best[1] <= tol:
        return best[0], None
    theo = default_info["theo_mz"]
    return default, (f"Precursor m/z {precursor_mz:.4f} fits none of the {'positive' if positive else 'negative'} adducts of this structure "
                     f"({default} is {theo:.4f}); {default} was used. Choose the adduct, or check the precursor m/z and the lipid.")


def pick_adduct_no_structure(lipid, positive, precursor_mz):
    """Auto adduct using exact lipid theoretical precursor m/z when no 2D structure template exists."""
    from mzdesk.lipid import fragment_rules as fr
    from mzdesk.ms2 import metfrag_engine as mf

    base = (lipid.get("class_nucleus") or "").strip() if lipid else ""
    default = "[M+H]+" if positive else ("[M+HCOO]-" if base in ("PC", "SM") and precursor_mz is None else "[M-H]-")
    if precursor_mz is None:
        return default, None
    if fr.theoretical_neutral_mass(lipid) is None:
        return default, None
    tol = max(PRECURSOR_TOL_DA, precursor_mz * PRECURSOR_TOL_PPM * 1e-6)
    best = None
    for name, add in mf.ADDUCTS.items():
        if add["positive"] != positive or name not in AUTO_ADDUCTS:
            continue
        theo = fr.theoretical_precursor_mz(lipid, name)
        if theo is None or theo <= 0:
            continue
        diff = abs(theo - precursor_mz)
        if best is None or diff < best[1]:
            best = (name, diff)
    if best and best[1] <= tol:
        return best[0], None
    theo = fr.theoretical_precursor_mz(lipid, default)
    if theo is None or theo <= 0:
        return default, None
    return default, (f"Precursor m/z {precursor_mz:.4f} fits none of the {'positive' if positive else 'negative'} adducts of this lipid "
                     f"({default} is {theo:.4f}); {default} was used. Choose the adduct, or check the precursor m/z and the lipid.")


_POS_AMMONIUM_CLASSES = frozenset({
    "TG", "TG-ether",
    "DG", "DG-ether",
    "MG", "MG-ether",
    "ST-oacyl",
    "DG-Hex", "DG-Hex-ether", "MG-Hex",
    "DG-Hex2", "DG-Hex2-ether", "MG-Hex2",
    "DG-sq", "MG-sq", "MG-sq-ether",
    "DG-HexA", "DG-HexA-oacyl",
    "PA-OMe", "PA-OEt",
    "BMP", "BMP-oacyl",
})


def _scan_spectrum_adduct(q, smiles, candidates, fallback):
    """Scan observed spectrum peaks for the first matching candidate adduct within precursor tolerance."""
    from mzdesk.lipid import fragment_rules as fr
    from mzdesk.ms2 import metfrag_engine as mf

    for cand in candidates:
        if smiles:
            info = mf.precursor_info(smiles, cand)
            theo = None if info.get("error") else info["theo_mz"]
        else:
            theo = fr.theoretical_precursor_mz(q.lipid, cand)
        if theo is None or theo <= 0:
            continue
        tol = max(PRECURSOR_TOL_DA, theo * PRECURSOR_TOL_PPM * 1e-6)
        if any(abs(mz - theo) <= tol for mz, _ in q.peaks):
            return cand, None
    return fallback, None


def _resolve_adduct(q, smiles):
    """Resolve user-chosen or Auto adduct; scan spectrum peaks when precursor m/z is blank for adduct-specific classes."""
    if q.adduct:
        return q.adduct, None
    base = (q.lipid.get("class_nucleus") or "").strip() if q.lipid else ""
    cf = (q.lipid.get("class_full") or "").strip() if q.lipid else ""
    if q.precursor_mz is None and not q.positive and base in ("PC", "SM", "Cer"):
        cands = ("[M+HCOO]-", "[M+CH3COO]-", "[M+Cl]-") if base in ("PC", "SM") else ("[M-H]-", "[M+HCOO]-", "[M+CH3COO]-", "[M+Cl]-")
        fallback = "[M+HCOO]-" if base in ("PC", "SM") else "[M-H]-"
        return _scan_spectrum_adduct(q, smiles, cands, fallback)
    if q.precursor_mz is None and q.positive and cf in _POS_AMMONIUM_CLASSES:
        return _scan_spectrum_adduct(q, smiles, ("[M+NH4]+", "[M+Na]+", "[M+K]+", "[M+H]+"), "[M+H]+")
    if smiles:
        return pick_adduct(smiles, q.positive, q.precursor_mz)
    return pick_adduct_no_structure(q.lipid, q.positive, q.precursor_mz)


# ---------------------------------------------------------------- step 1: Lipid name
def step_names(q):
    from mzdesk.api.runners import lipid as lipid_page

    cards = lipid_page.name_cards(q.lipid, q.name)
    flags = lipid_page.flag_lines(q.lipid, q.name)
    blocks = [_module_block("lipid_short_name", "lipid_plus", cards["lipid_plus"]),
              _module_block("lipid_short_name", "lipid_maps", cards["lipid_maps"])]
    plus = " · ".join(dict.fromkeys(v for v in (q.lipid.get("L1"), q.lipid.get("L2"), q.lipid.get("L3")) if v))
    return STATUS_DONE, f"LIPID+ {plus}", blocks, {"cards": cards, "flags": flags}


def no_name_cards():
    """The name cards for a structure input: every value "—" with the reason in its "?"."""
    dash = {"value": common.MISSING, "help": NO_NAME_HELP}
    return {"lipid_plus": {"values": {"L1": dash, "L2": dash, "L3": dash}},
            "lipid_maps": {"values": {"Species": dash, "Molecular species": dash}}}


# ---------------------------------------------------------------- step 2: Structure
def step_structure(q):
    """-> {"smiles", "svg", "legend", "assumptions", "illustrative": bool}; a name the templates cannot draw skips the step with the page's sentence."""
    from mzdesk.api.runners import lipid as lipid_page
    from mzdesk.lipid import draw

    if q.lipid is None:
        svg = common.depiction_svg(q.smiles, size=(720, 300))
        got = {"smiles": q.smiles, "svg": svg, "legend": [], "assumptions": [], "illustrative": False}
        blocks = [structure_block(got)] if svg else []
        return STATUS_DONE, "Structure as given.", blocks, got
    ill, svg, assumptions, note = lipid_page.illustrate(q.lipid, q.name)
    if ill is None:
        return STATUS_SKIPPED, f"{note} {NO_STRUCTURE_HINT}", [], None
    # the shaded parts of the drawing, in words (the drawing's legend says the same)
    shaded = [text for atoms, text in ((ill.split_atoms, "Chains split by the default rule"), (ill.db_atoms, "C=C positions assumed"),
                                       (ill.fg_atoms, "Group positions assumed")) if atoms]
    assumptions = shaded + [a for a in assumptions if a not in shaded]
    got = {"smiles": ill.smiles, "svg": svg, "legend": draw.legend_items(ill), "assumptions": assumptions, "illustrative": True}
    said = "; ".join(a[0].lower() + a[1:] if a[1:2].islower() else a for a in assumptions)      # "Chains …" -> "chains …", "C=C …" stays
    return STATUS_DONE, f"{ill.formula}, illustrative{': ' + said if said else ''}.", [structure_block(got)], got


def structure_block(got):
    title = "Illustrative structure" if got["illustrative"] else "Structure"
    help = (["One structure that fits the name, built from templates.", "Shaded parts are assumed: the name does not give them."]
            if got["illustrative"] else None)
    data = {"svg": got["svg"]}
    if got.get("legend"):
        data["legend"] = got["legend"]
    blk = _module_block("lipid_short_name", "structure", data, title=title, **({"help": help} if help else {}))
    if not got["illustrative"]:
        blk.pop("help", None)
    return blk


# ---------------------------------------------------------------- step 3: Fragment explanation
_LIPID_Y_TOP = 128.0      # extra headroom for 2-line Diagnostic/Tail labels and the top colour legend
_MAX_FORCED_OTHER_TAILS = 10


def _short_list(items, limit=4):
    if len(items) <= limit:
        return ", ".join(items)
    return f"{', '.join(items[:limit])} (+{len(items) - limit})"


def _lipid_spectrum_figure(rows, cards, theo_mz, adduct, *, rule_only=False, height=None):
    """Stick spectrum for lipid_fragments: coloured traces + legend when Diagnostic/Tail rules match, else standard 2-trace MetFrag figure."""
    import plotly.graph_objects as go

    from mzdesk.ms2 import metfrag_engine as mf
    from mzdesk.shared import colors as theme
    from mzdesk.shared import ms2_plot

    height = height or ms2_plot.HEIGHT
    fig = go.Figure()
    if not rows:
        return fig
    xs = [r["mz"] for r in rows]
    ys = [r["rel"] for r in rows]
    x_range = ms2_plot.mz_range(xs + ([theo_mz] if theo_mz else []))
    width = ms2_plot.stick_px(xs, x_range)

    has_lipid_roles = any(c.get("role") in ("diagnostic", "tail_input", "tail_other") for c in cards)
    y_top = _LIPID_Y_TOP if has_lipid_roles else mf.Y_TOP

    if has_lipid_roles:
        metfrag_label = "Precursor" if rule_only else "MetFrag fragment"
        groups = [
            ("Unexplained", ms2_plot.LIGHT, [r for r, c in zip(rows, cards) if c.get("role", "") == ""]),
            (metfrag_label, ms2_plot.DARK, [r for r, c in zip(rows, cards) if c.get("role") in ("fragment", "precursor")]),
            ("Other class tail", theme.LIPID_TAIL_OTHER, [r for r, c in zip(rows, cards) if c.get("role") == "tail_other"]),
            ("Input tail", theme.LIPID_TAIL_INPUT, [r for r, c in zip(rows, cards) if c.get("role") == "tail_input"]),
            ("Diagnostic", theme.LIPID_DIAGNOSTIC, [r for r, c in zip(rows, cards) if c.get("role") == "diagnostic"]),
        ]
        for name, color, grp in groups:
            if grp:
                tr = ms2_plot.stick_trace([r["mz"] for r in grp], [r["rel"] for r in grp], color, name, y0=-mf.Y_FLOOR, width=width)
                tr.showlegend = True
                fig.add_trace(tr)
    else:
        for name, color, grp in (("unannotated", ms2_plot.LIGHT, [r for r, c in zip(rows, cards) if not c.get("on")]),
                                 ("annotated", ms2_plot.DARK, [r for r, c in zip(rows, cards) if c.get("on")])):
            if grp:
                fig.add_trace(ms2_plot.stick_trace([r["mz"] for r in grp], [r["rel"] for r in grp], color, name, y0=-mf.Y_FLOOR, width=width))

    fig.add_trace(ms2_plot.hover_markers(xs, ys))

    shapes, annotations = [], []
    if theo_mz and x_range[0] <= theo_mz <= x_range[1]:
        prec_rel = max((r["rel"] for r in rows if r["kind"] == "precursor"), default=None)
        y_start = -mf.Y_FLOOR if prec_rel is None else prec_rel + 10.0
        if y_top - y_start >= 0.1 * y_top:
            shapes.append(ms2_plot.precursor_line(theo_mz, y_start, y_top))
        annotations.append(ms2_plot.precursor_label(
            theo_mz, f"precursor {adduct} {theo_mz:.4f}".replace("  ", " "), x_range))

    layout = ms2_plot.base_layout(
        height, x_range=x_range, y_range=[-mf.Y_FLOOR, y_top], y_title="Relative intensity (%)",
        margin=dict(l=62, r=22, t=66, b=50) if has_lipid_roles else None,
        shapes=shapes, annotations=annotations, yaxis=ms2_plot.percent_ticks(),
    )
    if has_lipid_roles:
        layout["showlegend"] = True
        layout["legend"] = dict(
            orientation="h", yanchor="bottom", y=1.09, xanchor="left", x=0.0,
            font=dict(size=11, color=theme.MUTED), bgcolor="rgba(0,0,0,0)",
            traceorder="reversed", itemsizing="constant",
        )
    fig.update_layout(**layout)
    return fig


def _peak_kind_cell(a, anns, card):
    """Peaks table col 2 ('Kind'): plain string when no lipid rules matched, else structured KindTagsCell with PeakModal."""
    from mzdesk.api.common import signed
    from mzdesk.api.runners import ms2

    if not anns:
        return ms2._KIND[a["kind"]]

    tags = []
    seen = set()
    primary_role = anns[0]["role"]
    role_counts = {"diagnostic": 0, "tail_input": 0, "tail_other": 0}
    role_limits = {"diagnostic": 3, "tail_input": 3, "tail_other": 2}

    for ann in anns:
        r = ann["role"]
        dedupe_key = (r, ann.get("chain") or ann["label"])
        if dedupe_key in seen:
            continue
        if role_counts[r] >= role_limits[r]:
            continue
        if r == "tail_other" and primary_role != "tail_other" and len(tags) >= 3:
            continue
        seen.add(dedupe_key)
        role_counts[r] += 1
        err = f"{signed(ann['err_ppm'], 1)} ppm"
        if r == "diagnostic":
            if ann.get("generic_backbone"):
                tags.append({
                    "role": "diagnostic", "label": f"Diagnostic: {ann['label']}", "generic_backbone": True,
                    "detail": f"{ann['name']} · Phospholipid backbone · Theor. {ann['theo_mz']:.4f} ({err})",
                })
            else:
                tags.append({
                    "role": "diagnostic", "label": f"Diagnostic: {ann['label']}",
                    "detail": f"{ann['name']} · Theor. {ann['theo_mz']:.4f} ({err})",
                })
        elif r == "tail_input":
            ch = ann.get("chain") or ann["label"]
            tags.append({
                "role": "tail_input", "label": f"Tail {ch}",
                "detail": f"{ann['name']} · Input chain · Theor. {ann['theo_mz']:.4f} ({err})",
            })
        else:
            tags.append({
                "role": "tail_other", "label": f"Tail {ann['label']}",
                "detail": f"{ann['name']} · Other possible class chain · Theor. {ann['theo_mz']:.4f} ({err})",
            })

    if a["annotated"] and a["kind"] == "fragment":
        detail = f"MetFrag fragment · {a['ion_formula']}" if a["ion_formula"] else "MetFrag fragment"
        tags.append({"role": "fragment", "label": "MetFrag", "detail": detail})

    return {"kind_tags": tags, "text": " · ".join(t["label"] for t in tags), "modal": dict(card)}


def _formula_counts(formula: str) -> dict[str, int]:
    """Normalize an ion or neutral formula (stripping charge signs/radical dots) to {element: count}."""
    if not formula:
        return {}
    cleaned = re.sub(r"[\s+\-·•.]+$", "", formula.strip())
    counts: dict[str, int] = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", cleaned):
        val = int(n) if n else 1
        if val:
            counts[el] = counts.get(el, 0) + val
    return counts


def _enrich_peaks(rows, rule_anns, adduct, prec_for_nl):
    """Merge MetFrag rows with LipidMatch rule annotations -> (cards, table_rows, stats)."""
    from mzdesk.api.common import fmt, signed
    from mzdesk.api.runners import ms2
    from mzdesk.shared import colors as theme

    # Pick top N tail_other-primary peaks by intensity so force_label avoids clutter on dense spectra
    other_primary = [
        (i, a["rel"]) for i, (a, anns) in enumerate(zip(rows, rule_anns))
        if a["kind"] != "precursor" and anns and anns[0]["role"] == "tail_other"
    ]
    other_primary.sort(key=lambda x: x[1], reverse=True)
    top_other_idx = {i for i, _ in other_primary[:_MAX_FORCED_OTHER_TAILS]}

    cards = []
    table_rows = []
    explained_rows = []
    diag_head_labels = []
    diag_backbone_labels = []
    input_tail_chains = []
    other_tail_chains = []
    other_tail_only_chains = []
    n_diag_peaks = 0
    n_input_tail_peaks = 0
    n_other_tail_peaks = 0
    other_tail_only_count = 0

    for i, (a, anns) in enumerate(zip(rows, rule_anns)):
        row_a = a
        metfrag_explained = bool(row_a["annotated"])
        contradicted_rule = None
        if metfrag_explained and row_a["kind"] == "fragment" and anns:
            mf_counts = _formula_counts(row_a.get("ion_formula", ""))
            rule_with_formula = [
                (x, fc) for x in anns
                if x["role"] in ("diagnostic", "tail_input") and (fc := _formula_counts(x.get("formula", "")))
            ]
            if mf_counts and rule_with_formula and not any(mf_counts == fc for _, fc in rule_with_formula):
                contradicted_rule = rule_with_formula[0][0]
                row_a = dict(row_a)
                row_a.update(annotated=False, kind="", b64="", svg="", smiles="", metfrag_ion="")
                metfrag_explained = False

        has_diag = any(x["role"] == "diagnostic" for x in anns)
        has_tail_input = any(x["role"] == "tail_input" for x in anns)
        has_tail_other = any(x["role"] == "tail_other" for x in anns)
        explained = metfrag_explained or has_diag or has_tail_input
        other_tail_only = has_tail_other and not explained

        if explained:
            explained_rows.append(row_a)
        if has_diag:
            n_diag_peaks += 1
            for x in anns:
                if x["role"] == "diagnostic":
                    bucket = diag_backbone_labels if x.get("generic_backbone") else diag_head_labels
                    if x["label"] not in bucket:
                        bucket.append(x["label"])
        if has_tail_input:
            n_input_tail_peaks += 1
            for x in anns:
                ch = x.get("chain") or x["label"]
                if x["role"] == "tail_input" and ch not in input_tail_chains:
                    input_tail_chains.append(ch)
        if has_tail_other:
            n_other_tail_peaks += 1
            for x in anns:
                ch = x.get("chain") or x["label"]
                if x["role"] == "tail_other" and ch not in other_tail_chains:
                    other_tail_chains.append(ch)
        if other_tail_only:
            other_tail_only_count += 1
            for x in anns:
                ch = x.get("chain") or x["label"]
                if x["role"] == "tail_other" and ch not in other_tail_only_chains:
                    other_tail_only_chains.append(ch)

        if row_a["kind"] == "precursor":
            role = "precursor"
        elif anns:
            role = anns[0]["role"]
        elif metfrag_explained:
            role = "fragment"
        else:
            role = ""

        # Keep MetFrag formula/mass/structure when MetFrag agrees with matched rules; fall back to primary rule otherwise
        if metfrag_explained:
            ion_formula = row_a["ion_formula"] or (anns[0].get("formula", "") if anns else "")
            calc_mz = row_a["calc_mz"]
            ppm = row_a["ppm"]
            nl = row_a["nl"]
        elif contradicted_rule is not None:
            ion_formula = contradicted_rule["formula"]
            calc_mz = contradicted_rule["theo_mz"]
            ppm = contradicted_rule["err_ppm"]
            nl = (prec_for_nl - row_a["mz"]) if prec_for_nl is not None else None
        elif anns:
            ion_formula = anns[0].get("formula", "")
            calc_mz = anns[0]["theo_mz"]
            ppm = anns[0]["err_ppm"]
            nl = (prec_for_nl - row_a["mz"]) if prec_for_nl is not None else None
        else:
            ion_formula, calc_mz, ppm, nl = "", None, None, None

        card_rows = []
        if ion_formula:
            card_rows.append(["Ion formula", ion_formula])
        if calc_mz is not None:
            card_rows.append(["Theor. m/z", fmt(calc_mz, 4)])
        if ppm is not None:
            card_rows.append(["Mass error", f"{signed(ppm, 1)} ppm"])
        if role != "precursor" and nl is not None:
            card_rows.append(["Neutral loss", fmt(nl, 4)])
        card_rows.append(["Rel. intensity", f"{fmt(row_a['rel'], 1)} %"])

        mf_suffix = " · MetFrag" if (metfrag_explained and row_a["kind"] == "fragment") else ""
        if role == "precursor":
            kind_str = f"Precursor ion · {adduct}"
        elif role == "diagnostic":
            prefix = "Diagnostic (backbone)" if anns[0].get("generic_backbone") else "Diagnostic"
            kind_str = f"{prefix} · {anns[0]['name']}{mf_suffix}"
        elif role == "tail_input":
            kind_str = f"Input tail · {anns[0]['name']}{mf_suffix}"
        elif role == "tail_other":
            kind_str = f"Class tail (other) · {anns[0]['name']}{mf_suffix}"
        elif role == "fragment":
            kind_str = "MetFrag fragment"
        else:
            kind_str = "Not explained"

        img = f"data:image/png;base64,{row_a['b64']}" if row_a.get("b64") else ""
        svg = row_a.get("svg") or ""
        smiles = row_a.get("smiles") or ""

        card = {
            "mz": row_a["mz"], "rel": row_a["rel"], "on": explained, "kind": kind_str,
            "role": role, "rows": card_rows, "img": img,
        }
        if svg:
            card["svg"] = svg
        if smiles:
            card["smiles"] = smiles
        if anns:
            card["annotations"] = anns
        if role == "diagnostic":
            card["color"] = theme.LIPID_DIAGNOSTIC
            card["ink"] = theme.LIPID_DIAGNOSTIC_TEXT
            card["label"] = f"{row_a['mz']:.4f}<br>{anns[0]['label']}"
            card["force_label"] = True
        elif role == "tail_input":
            card["color"] = theme.LIPID_TAIL_INPUT
            card["ink"] = theme.LIPID_TAIL_INPUT_TEXT
            card["label"] = f"{row_a['mz']:.4f}<br>{anns[0]['label']}"
            card["force_label"] = True
        elif role == "tail_other":
            card["color"] = theme.LIPID_TAIL_OTHER
            card["ink"] = theme.LIPID_TAIL_OTHER_TEXT
            card["label"] = f"{row_a['mz']:.4f}<br>{anns[0]['label']}"
            card["force_label"] = i in top_other_idx
        if svg or img or smiles or anns or explained:
            card["clickable"] = True

        cards.append(card)
        table_rows.append([
            fmt(row_a["mz"], 4),
            fmt(row_a["rel"], 1),
            _peak_kind_cell(row_a, anns, card),
            ion_formula or common.MISSING,
            fmt(calc_mz, 4),
            signed(ppm, 1) if ppm is not None else common.MISSING,
            fmt(nl, 4) if (role != "precursor" and nl is not None) else common.MISSING,
            ms2.fragment_structure_cell(row_a, card),
        ])

    diag_labels = diag_head_labels + [x for x in diag_backbone_labels if x not in diag_head_labels]
    total_inten = sum(a["intensity"] for a in rows) or 1.0
    stats = {
        "n_explained": len(explained_rows),
        "n_total": len(rows),
        "explained_pct": sum(a["intensity"] for a in explained_rows) / total_inten * 100.0,
        "n_diag_peaks": n_diag_peaks,
        "diag_labels": diag_labels,
        "n_input_tail_peaks": n_input_tail_peaks,
        "input_tail_chains": input_tail_chains,
        "n_other_tail_peaks": n_other_tail_peaks,
        "other_tail_chains": other_tail_chains,
        "other_tail_only_count": other_tail_only_count,
        "other_tail_only_chains": other_tail_only_chains,
    }
    return cards, table_rows, stats


def step_fragments(q, smiles):
    from mzdesk.api.common import fmt
    from mzdesk.api.runners import ms2
    from mzdesk.lipid import fragment_rules as fr

    adduct, adduct_note = _resolve_adduct(q, smiles)
    rule_only = not smiles
    warnings = [adduct_note] if adduct_note else []

    if smiles:
        form = {"structure": {"mode": "SMILES / InChI", "value": smiles},
                "precursor": {"precursor_mz": q.precursor_mz, "ion_mode": "Positive" if q.positive else "Negative", "adduct": adduct},
                "ms2": q.ms2, "tree_depth": q.depth, "tol_abs": q.tol_abs, "tol_ppm": q.tol_ppm}
        result, adduct, mf_warnings = ms2.explain_fragments(form)
        rows = result["annotation"]
        theo_mz = result["theo_precursor_mz"]
        prec_for_nl = result["precursor_mz"]
        sign = "+" if result["positive"] else "-"
        ion_formula_summary = result["ion_formula"] + sign
        warnings += [w for w in mf_warnings if not (adduct_note and w.startswith("Precursor m/z") and "does not match" in w)]
    else:
        theo_mz = fr.theoretical_precursor_mz(q.lipid, adduct)
        if theo_mz is not None and theo_mz <= 0:
            theo_mz = None
        prec_for_nl = q.precursor_mz if q.precursor_mz is not None else theo_mz
        ion_formula_summary = common.MISSING
        if q.precursor_mz is not None and theo_mz is not None and abs(q.precursor_mz - theo_mz) > 0.5 and not adduct_note:
            warnings.append(
                f"Precursor m/z {q.precursor_mz:.4f} does not match the lipid's {adduct} m/z "
                f"{theo_mz:.4f} (Δ {q.precursor_mz - theo_mz:+.3f} Da). Check the lipid, adduct or precursor value.")
        max_inten = max((i for _, i in q.peaks), default=0.0) or 1.0
        tol_prec = (q.tol_abs + theo_mz * q.tol_ppm / 1e6) if theo_mz is not None else 0.0
        rows = []
        for mz, inten in q.peaks:
            is_prec = theo_mz is not None and abs(mz - theo_mz) <= tol_prec
            rows.append({
                "mz": mz, "intensity": inten, "rel": inten / max_inten * 100.0,
                "annotated": is_prec, "kind": "precursor" if is_prec else "",
                "ion_formula": "", "metfrag_ion": "",
                "calc_mz": theo_mz if is_prec else None,
                "ppm": ((mz - theo_mz) / theo_mz * 1e6) if is_prec else None,
                "nl": 0.0 if is_prec else None,
                "smiles": "", "b64": "", "svg": "",
            })

    # Apply exact-mass LipidMatch diagnostic & all-class-tail rules when input is a recognized lipid name
    if q.lipid is not None and fr.has_rules(q.lipid):
        rule_prec = theo_mz if theo_mz is not None else q.precursor_mz
        rule_anns = fr.annotate_peaks(
            rows, q.lipid, positive=q.positive, adduct=adduct,
            precursor_mz=rule_prec, tol_abs=q.tol_abs, tol_ppm=q.tol_ppm,
        )
    else:
        rule_anns = [[] for _ in rows]

    cards, table_rows, stats = _enrich_peaks(rows, rule_anns, adduct, prec_for_nl)
    fig = _lipid_spectrum_figure(rows, cards, theo_mz, adduct, rule_only=rule_only)

    values = {
        "Explained peaks": f"{stats['n_explained']} / {stats['n_total']}",
        "Explained intensity": f"{stats['explained_pct']:.1f}",
        "Theoretical precursor m/z": {"value": fmt(theo_mz, 4), "note": adduct} if theo_mz is not None else common.MISSING,
        "Ion formula": ion_formula_summary,
    }
    if stats["n_diag_peaks"] > 0:
        values["Diagnostic ions"] = {
            "value": str(stats["n_diag_peaks"]),
            "note": " · ".join(stats["diag_labels"][:3]) + (f" (+{len(stats['diag_labels']) - 3})" if len(stats["diag_labels"]) > 3 else ""),
            "help": "Class-specific headgroup and phospholipid backbone diagnostic ions matched within tolerance.",
        }
    if stats["n_input_tail_peaks"] > 0:
        values["Input tail fragments"] = {
            "value": str(stats["n_input_tail_peaks"]),
            "note": _short_list(stats["input_tail_chains"], 4),
            "help": "Tail chain fragments matching the input lipid's chains (counted in Explained peaks).",
        }
    if stats["n_other_tail_peaks"] > 0:
        values["Other class tails"] = {
            "value": str(stats["n_other_tail_peaks"]),
            "note": _short_list(stats["other_tail_chains"], 4),
            "help": "Peaks matching other possible tail chains for this lipid class (excluded from Explained peaks unless MetFrag also explained them).",
        }

    summary_block = _module_block("ms2_fragments", "summary", {"values": values}, title="Fragment explanation")
    summary_block["items"] += [
        {"label": "Diagnostic ions", "unit": "", "optional": True},
        {"label": "Input tail fragments", "unit": "", "optional": True},
        {"label": "Other class tails", "unit": "", "optional": True},
    ]
    has_lipid_roles = any(c.get("role") in ("diagnostic", "tail_input", "tail_other") for c in cards)
    spectrum_help = (
        ["Green: Diagnostic headgroup / backbone ions. Amber: Input lipid tail chains. Purple: Other possible tail chains for this lipid class. Blue: MetFrag fragments.",
         "Click any highlighted peak (or a table structure / Kind pill) to inspect its enlarged structure and fragment rule details."]
        if has_lipid_roles else
        ["Click any explained peak or fragment structure in the table to enlarge it."]
    )
    blocks = [
        summary_block,
        _module_block("ms2_fragments", "spectrum", common.plotly(fig, peaks=cards, help=spectrum_help)),
        _module_block("ms2_fragments", "peaks", {"rows": table_rows}, title="Peaks"),
    ]
    if rule_only:
        note = f"{values['Explained peaks']} peaks explained ({values['Explained intensity']} % of the intensity) as {adduct} using lipid fragment rules."
    else:
        note = f"{values['Explained peaks']} peaks explained ({values['Explained intensity']} % of the intensity) as {adduct}, tree depth {q.depth}."
    if stats["other_tail_only_count"] > 0:
        n_oth = stats["other_tail_only_count"]
        note += f" {n_oth} additional {'peak matches' if n_oth == 1 else 'peaks match'} other class tails ({_short_list(stats['other_tail_only_chains'], 3)})."
    return STATUS_DONE, note, blocks, {
        "adduct": adduct, "auto": q.adduct is None, "values": values, "warnings": warnings, "blocks": blocks,
        "rule_only": rule_only,
        "other_tail_only": stats["other_tail_only_count"],
        "other_tail_chains": stats["other_tail_only_chains"],
    }


# ---------------------------------------------------------------- run
def run_query(q, progress=None):
    """The three steps in order. A name without a 2D template skips step 2, and still runs step 3 via lipid fragment rules when available."""
    from mzdesk.lipid import fragment_rules as fr

    steps = StepRunner(STEP_TITLES, progress)
    got = {}
    if q.lipid is not None:
        got[1] = steps.guarded(1, lambda: step_names(q))
    else:
        steps.skip(1, NO_NAME_HELP)
    got[2] = steps.guarded(2, lambda: step_structure(q))
    if got[2]:
        got[3] = steps.guarded(3, lambda: step_fragments(q, got[2]["smiles"]))
    elif q.lipid is not None and fr.has_rules(q.lipid):
        got[3] = steps.guarded(3, lambda: step_fragments(q, None))
    else:
        steps.skip(3, "No structure to explain the spectrum with.")

    cards = (got.get(1) or {}).get("cards") or no_name_cards()
    blocks = [_module_block("lipid_short_name", "lipid_plus", cards["lipid_plus"]),
              _module_block("lipid_short_name", "lipid_maps", cards["lipid_maps"])]
    if got[2] and got[2]["svg"]:
        blocks.append(structure_block(got[2]))
    if got.get(3):
        blocks += got[3]["blocks"]
    if got[2] and got[2]["assumptions"]:
        blocks.append(notes_block("assumptions", "Assumptions", got[2]["assumptions"], collapsed=False))
    flags = (got.get(1) or {}).get("flags") or []
    if flags:
        blocks.append(notes_block("flags", "Flags", flags, collapsed=True))
    return make_result(PIPELINE_ID, steps, answer(q, got), blocks, _warnings(q, steps, got))


SN_ASSUMED = "sn positions assumed"
NOT_USED_FOR = "Positions in the name not used for "        # + 名字原文里的链（structure.POSITIONS_NOT_USED_FOR）：这几条链按默认位置画
# 名字没写、画图时选了一种的头基 / 链角色（图上没有色标，只在这句里说）
HEAD_CHOICES = ("Hexose drawn as", "Dihexose drawn as", "Hexuronic acid drawn as", "Phosphate position", "N-acyl chain", "BMP drawn as",
                "Fatty acid and fatty alcohol", "Missing acyl position")


def assumed_label(assumptions):
    """What the name does not give, from the real assumptions: "Assumed: sn positions (sn-1 18:0, sn-2 18:2); C=C positions. Shaded parts of the structure are assumed." """
    parts, heads = [], []
    for a in assumptions:
        if a.startswith(SN_ASSUMED):
            chains = a[len(SN_ASSUMED):].lstrip(": ")
            parts.append("sn positions" + (f" ({chains})" if chains else ""))
        elif a == "Chains split by the default rule":
            parts.append("chain split")
        elif a == "C=C positions assumed":
            parts.append("C=C positions")
        elif a == "Group positions assumed":
            parts.append("group positions")
        elif a.startswith(NOT_USED_FOR):
            parts.append("positions for " + a[len(NOT_USED_FOR):])
        elif a.startswith("C=C geometry assumed"):            # 名字给了位置、没给构型：图上不高亮
            heads.append("C=C geometry")
        elif a.startswith(HEAD_CHOICES):
            heads.append(a[0].lower() + a[1:])
    if not parts and not heads:
        return "The name does not give every detail; the shaded parts of the structure are assumed."
    return f"Assumed: {'; '.join(parts + heads)}." + (" Shaded parts of the structure are assumed." if parts else "")


def answer(q, got):
    label = q.name
    frag, struct = got.get(3), got.get(2)
    facts = [["Lipid", q.name or ("Drawn structure" if q.mode == "Draw" else "SMILES")]]
    if struct and struct.get("smiles"):
        from mzdesk.ms2 import metfrag_engine as mf
        info = mf.precursor_info(struct["smiles"], (frag or {}).get("adduct") or ("[M+H]+" if q.positive else "[M-H]-"))
        if not info.get("error"):
            facts.append(["Formula", info["formula"]])
    if frag:
        rule_only = bool(frag.get("rule_only"))
        facts.append(["Adduct", frag["adduct"] + (" (Auto)" if frag["auto"] else "")])
        if rule_only:
            facts.append(["Method", "Lipid fragment rules"])
        else:
            facts.append(["Tree depth", str(q.depth)])
        v = frag["values"]
        n, total = (s.strip() for s in v["Explained peaks"].split("/"))
        other_only = int(frag.get("other_tail_only") or 0)
        other_chains = frag.get("other_tail_chains") or []
        if other_only > 0:
            facts.append(["Other class tails", f"{other_only} ({_short_list(other_chains, 4)})"])
        if rule_only:
            statement = f"{label} has no illustrative structure; lipid fragment rules explain {n} of {total} peaks ({v['Explained intensity']} % of the intensity)."
        else:
            who = f"The illustrative structure of {label}" if struct and struct["illustrative"] else "The structure"
            statement = f"{who} explains {n} of {total} peaks ({v['Explained intensity']} % of the intensity)."
        if other_only > 0:
            tail_txt = f" ({_short_list(other_chains, 4)})" if other_chains else ""
            statement = statement[:-1] + f"; {other_only} additional {'peak matches' if other_only == 1 else 'peaks match'} other class tail chains{tail_txt}."
        level, level_label = None, None
        if struct and struct["illustrative"] and struct["assumptions"]:
            level, level_label = "Assumed parts", assumed_label(struct["assumptions"])
        return make_answer(statement, level, level_label, facts)
    if struct is None and q.lipid is not None:
        return make_answer(f"{label} has no illustrative structure, so the fragments were not explained. {NO_STRUCTURE_HINT}", facts=facts)
    return make_answer("The fragments could not be explained; see the steps below.", facts=facts)


def _warnings(q, steps, got):
    out = list(q.warnings)
    out += [f"Step {r['id']} ({r['title']}) failed: {r['note']}" for r in steps.failed()]
    for w in (got.get(3) or {}).get("warnings", []):
        if w not in out:
            out.append(w)
    return out
