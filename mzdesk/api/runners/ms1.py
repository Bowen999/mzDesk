"""MS1 小类：Theoretical（m/z + 同位素分布）、Mass search（PubChem 精确质量 + 可选同位素过滤）；Formula annotation 页也在这里（侧栏归 Spectrum）。"""
import re

import plotly.graph_objects as go
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from mzdesk.api import blocks, common
from mzdesk.api.common import EngineError, InputError, fmt, signed
from mzdesk.ms1 import adduct_math
from mzdesk.shared import colors, ms2_plot
from mzdesk.shared.spectrum import parse_spectrum_notes
from mzdesk.spec import DATABASES, MS1_ADDUCTS_NEG, MS1_ADDUCTS_POS

INSTRUMENTS = {"Orbitrap": "orbitrap", "Q-TOF": "qtof", "FT-ICR": "fticr", "Custom": "custom"}
ELEMENTS_NOTE = "Supported elements: C H N O P S F Cl Br I Na K."
SEARCH_MAX_PPM = 100        # exact-mass search: widest relative tolerance
SEARCH_MAX_DA = 1.0         # exact-mass search: widest absolute tolerance
AUTO_POS = ["[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+", "[M]+", "[M+H-H2O]+", "[2M+H]+"]
AUTO_NEG = ["[M-H]-", "[M+Cl]-", "[M+HCOO]-", "[M+CH3COO]-", "[M]-", "[M-H-H2O]-", "[2M-H]-"]
HOVER_DRAWING = (240, 168)  # 2D structure preview on compound name hover


def _intact_adduct(charge):
    """Intact-ion adduct notation matching an intrinsic net charge (+1 -> [M]+, -1 -> [M]-, +2 -> [M]2+, ...)."""
    if charge == 1:
        return "[M]+"
    if charge == -1:
        return "[M]-"
    return f"[M]{abs(charge)}{'+' if charge > 0 else '-'}"


def _neutral_formula(struct, adduct, warnings):
    """Formula of the structure / formula input, with charge-adduct consistency warnings."""
    if struct["kind"] == "formula":
        try:
            _, charge = adduct_math.parse_formula(struct["formula"])
        except ValueError as exc:
            raise InputError(str(exc)) from None
        if charge != 0:
            expected = _intact_adduct(charge)
            if adduct != expected:
                if abs(charge) == 1:
                    warnings.append(f"The formula carries a net charge ({charge:+d}); pick {expected} if it is the observed ion.")
                else:
                    warnings.append(f"The formula carries a net charge ({charge:+d}, multi-charge {expected}); "
                                    f"its atom counts are used as is for {adduct}.")
        return struct["formula"]
    mol = Chem.MolFromSmiles(struct["smiles"])
    if len(Chem.GetMolFrags(mol)) > 1:
        warnings.append("The structure has several disconnected parts; the formula covers all of them.")
    charge = Chem.GetFormalCharge(mol)
    if charge != 0:
        expected = _intact_adduct(charge)
        if adduct != expected:
            if abs(charge) == 1:
                warnings.append(f"The structure carries a net charge ({charge:+d}). Its formula is used as is: "
                                f"pick {expected} if the structure is the observed ion.")
            else:
                warnings.append(f"The structure carries a net charge ({charge:+d}, multi-charge {expected}). "
                                f"Its atom counts are used as is for {adduct}.")
    return re.sub(r"[+-]\d*$", "", rdMolDescriptors.CalcMolFormula(mol))


def _resolution(inputs):
    from mzdesk.ms1 import isotopes
    res = common.text(inputs, "resolution") or isotopes.DEFAULT_RESOLUTION
    if res not in isotopes.RESOLUTIONS:
        raise InputError(f"Unknown resolution {res}.")
    return res


def _pattern_figure(peaks):
    """理论同位素分布棒图（样式同谱图页）；悬停卡片显示峰标签、m/z、相对丰度。"""
    fig, cards = ms2_plot.spectrum_figure([(p["mz"], p["abundance"]) for p in peaks], y_title="Relative abundance (%)")
    for card, p in zip(cards, peaks):
        card["kind"] = p["label"]
        card["rows"] = [["m/z", f"{p['mz']:.4f}"], ["Relative abundance", f"{p['abundance']:.2f} %"]]
    return common.plotly(fig, peaks=cards)


def run_theory(inputs):
    from mzdesk.ms1 import isotopes

    warnings = []
    struct = common.structure(inputs, label="Compound or formula", allow_formula=True, warnings=warnings)
    _, positive, adduct = common.precursor(inputs)
    pool = (MS1_ADDUCTS_POS if positive else MS1_ADDUCTS_NEG)[1:]
    adduct = adduct or pool[0]          # Auto（流水线等旧输入）= [M+H]+ / [M-H]-
    if adduct not in pool:
        raise InputError(f"{adduct} is not a {'positive' if positive else 'negative'}-mode adduct.")
    resolution = _resolution(inputs)
    formula = _neutral_formula(struct, adduct, warnings)
    if struct["kind"] == "smiles":
        common.note_isotope_labels(warnings, struct["smiles"], "The ion formula, m/z values and isotope pattern are")
    try:
        pat = isotopes.pattern(formula, adduct, resolution)
    except ValueError as exc:
        raise InputError(str(exc)) from None
    peaks = pat["peaks"]
    top = max(peaks, key=lambda p: p["abundance"])
    return {"outputs": {
        "theory": {"values": {"Precursor m/z": {"value": fmt(pat["mono_mz"], 4), "note": adduct}, "Ion formula": pat["ion_formula"],
                              "Most abundant peak": {"value": top["label"], "note": f"m/z {top['mz']:.4f}"}}},
        "pattern": {"rows": [[p["label"], fmt(p["mz"], 4), fmt(p["abundance"], 2)] for p in peaks]},
        "pattern_plot": _pattern_figure(peaks),
    }, "warnings": warnings}


def _formula_mismatch(bd, formula, precursor_mz, positive, adduct, tol_ppm):
    """Warning text when a user-given formula does not fit the precursor (from the legacy MS1 tab)."""
    theoretical = bd.ion_mz(formula, adduct)
    if theoretical is None:
        return None
    error = bd.ppm_error(precursor_mz, theoretical)
    if abs(error) <= tol_ppm:
        return None
    others = bd.ADDUCTS_POSITIVE if positive else bd.ADDUCTS_NEGATIVE
    fits = [a for a in others if a != adduct and (m := bd.ion_mz(formula, a)) is not None
            and abs(bd.ppm_error(precursor_mz, m)) <= tol_ppm]
    msg = (f"{formula} as {adduct}: theoretical m/z {theoretical:.4f}, measured {precursor_mz:.4f} "
           f"({error:+,.1f} ppm; tolerance {tol_ppm:g} ppm).")
    return msg + (f" {fits[0]} fits." if fits else " Check formula, adduct and precursor.")


def run_formula(inputs):
    from mzdesk.ms1 import isotopes
    from mzdesk.ms1 import msbuddy_engine as bd

    warnings = []
    ms2, file_precursor = common.spectrum(inputs, "ms2", "MS2 spectrum", warnings, required=False)
    precursor_mz, positive, adduct = common.precursor(inputs, required=False)
    if precursor_mz is None and file_precursor:
        precursor_mz = file_precursor
        warnings.append(f"Precursor m/z {file_precursor:.4f} is read from the MS2 spectrum header.")
    elif precursor_mz is not None and file_precursor and abs(file_precursor - precursor_mz) > 0.01:
        warnings.append(f"The MS2 file says precursor m/z {file_precursor:.4f}; the form value {precursor_mz:.4f} is used.")
    if precursor_mz is None:
        raise InputError("Precursor m/z is required. Enter it, or use an MS2 spectrum whose MGF / MSP header has it.")
    if adduct is not None:
        pool = bd.ADDUCTS_POSITIVE if positive else bd.ADDUCTS_NEGATIVE
        if adduct not in pool:
            raise InputError(f"{adduct} is not a {'positive' if positive else 'negative'}-mode adduct BUDDY supports. "
                             f"Choose one of: {', '.join(pool)}.")

    raw_instr = inputs.get("instrument")
    if raw_instr is None or (isinstance(raw_instr, str) and not raw_instr.strip()):
        instr_label = "Orbitrap"
    elif isinstance(raw_instr, str) and raw_instr.strip() in INSTRUMENTS:
        instr_label = raw_instr.strip()
    else:
        raise InputError(f"Unknown instrument {raw_instr!r}. Choose one of: {', '.join(INSTRUMENTS)}.")
    if instr_label == "Custom":
        ms1_tol = common.number(inputs, "ms1_tol", "MS1 tolerance", default=5.0, positive=True, maximum=100)
        ms2_tol = common.number(inputs, "ms2_tol", "MS2 tolerance", default=10.0, positive=True, maximum=200)
        ms_instr = (ms1_tol, ms2_tol)
    else:
        ms_instr = INSTRUMENTS[instr_label]
        ms1_tol, ms2_tol = bd.INSTRUMENT_TOLS[ms_instr]

    explain_rank = common.number(inputs, "explain_rank", "Explain MS2 with candidate #", default=1, minimum=1, maximum=10)
    if int(explain_rank) != explain_rank:
        raise InputError("Explain MS2 with candidate # must be a whole number.")
    explain_rank = int(explain_rank)

    ms1_text = common.text(inputs, "ms1")
    ms1, ms1_notes = parse_spectrum_notes(ms1_text)
    warnings.extend(f"MS1 isotope pattern: {note}" for note in ms1_notes)
    if ms1_text and not ms1:
        warnings.append("No valid MS1 peaks; the isotope pattern is ignored.")

    halogen = common.flag(inputs, "halogen", "Include halogens")
    formula = common.text(inputs, "formula")
    if formula:
        if any(ch in formula for ch in "+-•·."):
            raise InputError(f"{formula} is not a neutral formula. Use the neutral formula (for example C8H10N4O2) "
                             "and choose the charge as the adduct above.")
        if not bd.formula_is_valid(formula):
            raise InputError(f"Invalid formula {formula}. {ELEMENTS_NOTE}")
        used_adduct = adduct or bd.default_adduct(positive)
        formula_mz, _ = bd.ion_mz_and_formula(formula, used_adduct)
        if formula_mz is None:
            raise InputError(f"{formula} cannot form {used_adduct}: it lacks an atom the adduct removes, or its ion m/z is invalid. "
                             "Check the formula and the adduct.")
    lo, hi = bd.PRECURSOR_MZ_RANGE
    if not formula and not lo < precursor_mz < hi:
        raise InputError(f"BUDDY supports precursor m/z between {lo:.0f} and {hi:.0f}.")
    if formula:
        mismatch = _formula_mismatch(bd, formula, precursor_mz, positive, adduct or bd.default_adduct(positive), ms1_tol)
        if mismatch:
            warnings.append(mismatch)

    ms1_ok, ms1_reason = (False, "")
    if ms1:
        ms1_ok, ms1_reason = bd.ms1_has_isotope_pattern(ms1, precursor_mz, ms1_tol)
        if not ms1_ok:
            if ms1_reason:
                warnings.append(ms1_reason)
        elif not halogen and not formula:
            m0_candidates = [(mz, inten) for mz, inten in ms1 if abs(bd.ppm_error(mz, precursor_mz)) <= ms1_tol]
            if m0_candidates:
                m0_mz, m0_int = max(m0_candidates, key=lambda p: (p[1], -abs(p[0] - precursor_mz)))
                m1_peaks = [inten for mz, inten in ms1 if 0.98 <= mz - m0_mz <= 1.02]
                r1 = (max(m1_peaks) / m0_int) if m1_peaks else 0.0
                expected_c13_m2 = 0.5 * r1 * r1
                m2_peaks = [inten for mz, inten in ms1 if 1.98 <= mz - m0_mz <= 2.02]
                if m2_peaks and (max(m2_peaks) / m0_int - expected_c13_m2) >= 0.15:
                    warnings.append(f"M+2 is {max(m2_peaks) / m0_int:.0%} of M: tick Include halogens if Cl / Br is possible.")

    try:
        if formula:
            res = bd.annotate_formula(precursor_mz, positive, adduct, None, formula, tuple(ms2), tuple(ms1), ms_instr, halogen)
        elif adduct is None:
            res = bd.annotate_formula_auto(precursor_mz, positive, tuple(ms2), tuple(ms1), ms_instr, halogen)
        else:
            res = bd.annotate_formula(precursor_mz, positive, adduct, None, "", tuple(ms2), tuple(ms1), ms_instr, halogen)
    except ValueError as exc:
        raise InputError(str(exc)) from None

    cands, used = res["candidates"], res["adduct_used"]
    for c in cands:
        c.setdefault("adduct", used)

    ms1_used = res.get("ms1_used")
    if formula and cands:
        if ms1:
            if ms1_ok:
                res_for_tol = "Orbitrap 60k" if ms1_tol <= 5 else "Q-TOF 30k"
                try:
                    pat = isotopes.pattern(formula, used, res_for_tol)
                except ValueError as exc:
                    warnings.append(f"MS1 isotope similarity could not be computed: {exc}")
                    ms1_used = 0
                else:
                    sim = isotopes.similarity(pat["peaks"], ms1, res_for_tol, ms1_tol, mono_mz=pat["mono_mz"], charge=pat["charge"])
                    cands[0]["isotope_sim"] = sim["score"]
                    ms1_used = sum(1 for r in sim["rows"] if r["obs_mz"] is not None)
            else:
                ms1_used = 0
    elif not formula:
        ms1_note = res.get("ms1_note") or ""
        if ms1 and ms1_ok and not ms1_used and not ms1_note:
            ms1_note = "The MS1 list had no isotope peaks matched by BUDDY, so MS1 was not used."
        if ms1_note and ms1_note not in warnings:
            warnings.append(ms1_note)

    if not cands:
        warnings.append("BUDDY returned no candidate. Check the precursor m/z, adduct and instrument.")
        return {"outputs": {"summary": {"values": {"Top formula": common.MISSING, "Adduct used": used,
                                                   "MS1 isotope peaks used": common.MISSING}}}, "warnings": warnings}
    top = cands[0]
    outputs = {
        "summary": {"values": {
            "Top formula": {"value": top["formula"], "note": "input formula, ranking skipped" if res["from_input"] else f"rank 1 of {len(cands)}"},
            "Adduct used": used,
            "MS1 isotope peaks used": common.MISSING if ms1_used is None else str(ms1_used)}},
        "candidates": {"rows": [[str(c["rank"]), c["adduct"], c["formula"], fmt(c["mz_theo"], 4), signed(c["ppm"], 2),
                                 fmt(c["prob"], 4), fmt(c["fdr"], 4), fmt(c["isotope_sim"], 4)] for c in cands]},
    }

    if formula:
        sel = cands[0]
    elif explain_rank > len(cands):
        sel = cands[-1]
        if ms2:
            warnings.append(f"Only {len(cands)} candidate{'s' if len(cands) != 1 else ''} found; "
                            f"using #{len(cands)} ({sel['formula']}) to explain MS2.")
        else:
            warnings.append(f"Only {len(cands)} candidate{'s' if len(cands) != 1 else ''} found (requested #{explain_rank}).")
    else:
        sel = cands[explain_rank - 1]

    if ms2:
        sel_adduct = sel["adduct"]
        explained = bd.explain_fragments(tuple(mz for mz, _ in ms2), sel["formula"], sel_adduct, ms2_tol)
        rows = bd.build_annotation_rows(ms2, explained, precursor_mz)
        fig, cards = bd.build_figure_with_cards(rows, precursor_mz, adduct=sel_adduct)
        outputs["fragments_plot"] = common.plotly(fig, peaks=cards)
        outputs["fragments"] = {"rows": [
            [fmt(r["mz"], 4), fmt(r["rel"], 1),
             (r["formula"] + (" (precursor)" if r["precursor"] else "")) or common.MISSING,
             signed(r["ppm"], 1) if r["annotated"] else common.MISSING,
             fmt(r["nl"], 4), r.get("nl_formula") or common.MISSING,
             ", ".join(r["alternatives"]) or common.MISSING]
            for r in rows]}
    return {"outputs": outputs, "warnings": warnings}


def _id_cell(dbs, ids, cid, em):
    """IDs of the databases that list the compound (the database name where PubChem gives no ID); links to the first database page."""
    tokens, url = [], None
    for db in em.SOURCES:
        if db not in dbs:
            continue
        native = ids.get(db)
        tokens.append(f"KEGG {native}" if db == "KEGG" and native else native or db)
        if native and url is None:
            url = em.DB_URL[db].format(native)
    return blocks.link(" · ".join(tokens), url or em.PUBCHEM_URL.format(cid)) if tokens else common.MISSING


def _fold_connectivity(hits):
    """Fold hits sharing a non-empty 14-char 2D InChIKey connectivity into clusters, preserving best-ordered representative order."""
    clusters, by_conn = [], {}
    for h in hits:
        conn = h.connectivity
        if conn:
            if conn in by_conn:
                by_conn[conn].append(h)
            else:
                cluster = [h]
                by_conn[conn] = cluster
                clusters.append(cluster)
        else:
            clusters.append([h])
    return clusters


def _isotope_mirror_figure(observed, pat, sim, formula, adduct, resolution, height=420):
    """Mirror plot: observed MS1 (up, normalized to 100 % inside the isotope envelope) vs
    theoretical isotope pattern of the top-ranked passing group (down, -100..0)."""
    peaks = pat["peaks"]
    if not peaks:
        return None
    theo_mzs = [float(p["mz"]) for p in peaks]
    zabs = max(1, abs(int(pat.get("charge") or 1)))
    pad_env = max(1.5 / zabs, 0.6)
    env_lo = min(theo_mzs) - pad_env
    env_hi = max(theo_mzs) + pad_env

    matched_by_mz = {r["obs_mz"]: r for r in sim["rows"] if r["obs_mz"] is not None}
    extra_mzs = {ex["mz"] for ex in (sim.get("extra") or [])}
    env_obs = [
        (float(mz), float(inten))
        for mz, inten in observed
        if (env_lo <= mz <= env_hi) or (mz in matched_by_mz) or (mz in extra_mzs)
    ]
    obs_max = max((inten for _, inten in env_obs), default=0.0)

    all_x = [mz for mz, _ in env_obs] + theo_mzs
    x_range = ms2_plot.mz_range(all_x, pad_min=0.6)
    width = ms2_plot.STICK_PX if len(all_x) <= 40 else ms2_plot.stick_px(all_x, x_range)

    fig = go.Figure()
    cards = []

    if env_obs and obs_max > 0:
        obs_m_x, obs_m_y, obs_u_x, obs_u_y = [], [], [], []
        obs_all_x, obs_all_y = [], []
        for mz, inten in env_obs:
            rel = inten / obs_max * 100.0
            obs_all_x.append(mz)
            obs_all_y.append(rel)
            m_row = matched_by_mz.get(mz)
            if m_row is not None:
                obs_m_x.append(mz)
                obs_m_y.append(rel)
                cards.append({
                    "mz": mz,
                    "rel": rel,
                    "on": True,
                    "kind": f"Observed · {m_row['label']}",
                    "rows": [
                        ["Rel. intensity", f"{ms2_plot.fmt_rel(rel)} %"],
                        ["Theoretical m/z", f"{m_row['mz']:.4f}"],
                        ["Δ ppm", f"{signed(m_row['ppm'], 1)} ppm"],
                        ["Theoretical rel.", f"{m_row['abundance']:.2f} %"],
                    ],
                })
            else:
                obs_u_x.append(mz)
                obs_u_y.append(rel)
                is_extra = mz in extra_mzs
                cards.append({
                    "mz": mz,
                    "rel": rel,
                    "on": False,
                    "kind": "Observed · unexpected in envelope" if is_extra else "Observed · unmatched",
                    "rows": [
                        ["Rel. intensity", f"{ms2_plot.fmt_rel(rel)} %"],
                        ["Status", "Unexpected isotope peak (penalized)" if is_extra else "Not matched to theoretical pattern"],
                    ],
                })
        if obs_u_x:
            fig.add_trace(ms2_plot.stick_trace(obs_u_x, obs_u_y, ms2_plot.LIGHT, "Observed · unmatched", y0=0.0, width=width))
        if obs_m_x:
            fig.add_trace(ms2_plot.stick_trace(obs_m_x, obs_m_y, ms2_plot.DARK, "Observed · matched", y0=0.0, width=width))
        fig.add_trace(ms2_plot.hover_markers(obs_all_x, obs_all_y, customdata=list(range(len(obs_all_x)))))

    theo_m_x, theo_m_y, theo_u_x, theo_u_y = [], [], [], []
    theo_all_x, theo_all_y = [], []
    start_idx = len(cards)
    for r in sim["rows"]:
        mz = float(r["mz"])
        ab = float(r["abundance"])
        y = -ab
        theo_all_x.append(mz)
        theo_all_y.append(y)
        matched = r["obs_mz"] is not None
        if matched:
            theo_m_x.append(mz)
            theo_m_y.append(y)
            card_rows = [
                ["Rel. abundance", f"{ab:.2f} %"],
                ["Observed m/z", f"{r['obs_mz']:.4f}"],
                ["Δ ppm", f"{signed(r['ppm'], 1)} ppm"],
                ["Observed rel.", f"{r['obs_rel']:.1f} %"],
            ]
        else:
            theo_u_x.append(mz)
            theo_u_y.append(y)
            card_rows = [
                ["Rel. abundance", f"{ab:.2f} %"],
                ["Observed", "No match"],
            ]
        cards.append({
            "mz": mz,
            "rel": y,
            "on": matched,
            "kind": f"Theoretical · {r['label']}",
            "label": f"{mz:.4f}<br>{r['label']}",
            "rows": card_rows,
        })
    if theo_u_x:
        fig.add_trace(ms2_plot.stick_trace(theo_u_x, theo_u_y, ms2_plot.LIGHT, "Theoretical · unmatched", y0=0.0, width=width))
    if theo_m_x:
        fig.add_trace(ms2_plot.stick_trace(theo_m_x, theo_m_y, ms2_plot.DARK, "Theoretical · matched", y0=0.0, width=width))
    fig.add_trace(ms2_plot.hover_markers(theo_all_x, theo_all_y, customdata=list(range(start_idx, start_idx + len(theo_all_x)))))

    y_top = 128.0
    half_label = dict(
        xref="paper", yref="paper", x=0, xanchor="right", xshift=-44,
        yanchor="middle", textangle=-90, showarrow=False,
        font=dict(family=ms2_plot.FONT, color=colors.MUTED, size=12),
    )
    annotations = [
        dict(half_label, text="Observed · rel. %", y=0.75),
        dict(half_label, text="Theoretical · rel. %", y=0.25),
        dict(xref="paper", yref="paper", x=1.0, y=1.0, xanchor="right", yanchor="bottom", yshift=4,
             showarrow=False, text=f"{formula} {adduct} · score {sim['score']:.2f} ({resolution})",
             font=dict(family=ms2_plot.MONO, color=colors.MUTED, size=10)),
    ]
    ticks = [-100, -80, -60, -40, -20, 0, 20, 40, 60, 80, 100]
    fig.update_layout(**ms2_plot.base_layout(
        height, x_range=x_range, y_range=[-y_top, y_top], y_title=None, annotations=annotations,
        margin=dict(l=80, r=22, t=26, b=50),
        yaxis=dict(tickvals=ticks, ticktext=[str(abs(t)) for t in ticks],
                   zeroline=True, zerolinecolor=colors.AXIS, zerolinewidth=1)))
    return common.plotly(fig, peaks=cards)


class _IsotopeFilter:
    """Mass search 的同位素过滤：每个 (分子式, 加合物) 组算理论分布与观测的 Jensen-Shannon 同位素相似度。"""

    def __init__(self, observed, resolution, tol_ppm, threshold):
        self.observed, self.resolution, self.tol_ppm, self.threshold = observed, resolution, tol_ppm, threshold

    def score(self, formula, adduct):
        """(得分 或 None = 算不了, 组的 "?" 文字, pat 或 None, sim 或 None)。"""
        from mzdesk.ms1 import isotopes
        try:
            pat = isotopes.pattern(formula, adduct, self.resolution)
        except ValueError as exc:
            return None, f"No isotope score: {exc}", None, None
        sim = isotopes.similarity(pat["peaks"], self.observed, self.resolution, self.tol_ppm,
                                  mono_mz=pat["mono_mz"], charge=pat["charge"])
        lines = [f"Isotope score {sim['score']:.2f} ({self.resolution})."]
        for r in sim["rows"]:
            lines.append(f"{r['label']} {r['mz']:.4f} ({r['abundance']:.1f} %): "
                         + (f"observed {r['obs_mz']:.4f} ({signed(r['ppm'], 1)} ppm, {r['obs_rel']:.1f} %)" if r["obs_mz"] is not None else "no match"))
        for ex in sim.get("extra") or []:
            off = ex["offset"]
            off_label = "M" if off == 0 else (f"M+{off}" if off > 0 else f"M−{-off}")
            lines.append(f"Unexpected peak near {off_label}: observed {ex['mz']:.4f} ({ex['obs_rel']:.1f} %)")
        return sim["score"], lines, pat, sim


def _isotope_filter(inputs, precursor_mz, tol_ppm, warnings, tol_da=None):
    """给了有效的 isotope MS 就返回过滤器，否则 None（页面行为和以前完全一样）。"""
    from mzdesk.ms1 import isotopes
    text = common.text(inputs, "ms1")
    if not text:
        return None
    observed, notes = parse_spectrum_notes(text)
    warnings.extend(f"MS1 isotope pattern: {note}" for note in notes)
    if not observed:
        warnings.append("No valid isotope MS peaks; the isotope filter is off.")
        return None
    resolution = _resolution(inputs)
    threshold = common.number(inputs, "isotope_min", "Isotope score threshold", default=0.8, minimum=0, maximum=1)
    iso_tol_ppm = (tol_da / precursor_mz * 1e6) if tol_da is not None else tol_ppm
    tol, in_da = isotopes.match_tolerance(resolution, iso_tol_ppm)
    window = tol if in_da else precursor_mz * tol * 1e-6
    if not any(abs(m - precursor_mz) <= window for m, _ in observed):
        tol_desc = f"{tol:g} Da" if in_da else (f"{tol_da:g} Da" if tol_da is not None else f"{tol:g} ppm")
        warnings.append(f"The isotope MS has no peak within {tol_desc} of the precursor m/z {precursor_mz:.4f}; "
                        "isotope scores will be low.")
    return _IsotopeFilter(observed, resolution, iso_tol_ppm, threshold)


def run_search(inputs):
    from mzdesk.ms1 import exact_mass as em

    mz, positive, adduct = common.precursor(inputs, required=True)
    tol_unit = common.text(inputs, "tol_unit") or "ppm"
    if tol_unit not in ("ppm", "Da"):
        raise InputError(f"Tolerance unit must be ppm or Da, not {tol_unit!r}.")
    if tol_unit == "Da":
        tol_da = common.number(inputs, "tol_da", "Mass tolerance", default=0.5, positive=True, maximum=SEARCH_MAX_DA)
        tol_ppm = None
    else:
        tol_ppm = common.number(inputs, "tol_ppm", "Mass tolerance", default=5.0, positive=True, maximum=SEARCH_MAX_PPM)
        tol_da = None
    dbs = inputs.get("databases")
    dbs = ["HMDB", "PubChem"] if dbs is None else [dbs] if isinstance(dbs, str) else list(dbs)
    if not dbs:
        raise InputError("Choose at least one database.")
    if any(d not in DATABASES for d in dbs):
        raise InputError(f"Unknown database: {', '.join(d for d in dbs if d not in DATABASES)}.")
    pool = (MS1_ADDUCTS_POS if positive else MS1_ADDUCTS_NEG)[1:]
    if adduct is not None and adduct not in pool:
        raise InputError(f"{adduct} is not a {'positive' if positive else 'negative'}-mode adduct.")
    adducts = (AUTO_POS if positive else AUTO_NEG) if adduct is None else [adduct]
    if not em.mass_windows(mz, adducts, tol_ppm, tol_da=tol_da):
        raise InputError("The precursor m/z is too small for the chosen adduct.")
    warnings = []
    iso = _isotope_filter(inputs, mz, tol_ppm, warnings, tol_da=tol_da)
    try:
        res = em.search(mz, adducts, tol_ppm, dbs, tol_da=tol_da)
    except em.ExactMassError as exc:
        raise EngineError(str(exc)) from None

    groups = {}         # (formula, adduct) -> hits; the engine's order is closest first
    for h in res.hits:
        groups.setdefault((h.formula, h.adduct), []).append(h)

    svg_cache = {}

    def _svg(smiles):
        if not smiles:
            return None
        if smiles not in svg_cache:
            svg_cache[smiles] = common.depiction_svg(smiles, size=HOVER_DRAWING)
        return svg_cache[smiles]

    entries = []
    hidden_groups, hidden_compounds, unscored = 0, 0, []
    for orig_idx, ((formula, ad), hs) in enumerate(groups.items()):
        hs.sort(key=lambda h: h.order)
        clusters = _fold_connectivity(hs)
        n = len(clusters)
        rep0 = clusters[0][0]
        meta = f"m/z {rep0.mz:.4f} · Δ {signed(rep0.ppm, 1)} ppm · {n} compound{'s' if n != 1 else ''}"
        help_, score, pat, sim = None, None, None, None
        if iso:
            score, help_, pat, sim = iso.score(formula, ad)
            if score is None:
                unscored.append(f"{formula} {ad}")
                meta += " · isotope N/A"
            elif score < iso.threshold:
                hidden_groups += 1
                hidden_compounds += n
                continue
            else:
                meta += f" · isotope {score:.2f}"

        rows, reps = [], []
        for cluster in clusters:
            rep = cluster[0]
            reps.append(rep)
            merged_dbs = [db for db in em.SOURCES if any(db in h.dbs for h in cluster)]
            merged_ids = {}
            for db in merged_dbs:
                for h in cluster:
                    if db in h.ids:
                        merged_ids[db] = h.ids[db]
                        break
            smiles = next((h.smiles for h in cluster if h.smiles), "")
            svg = _svg(smiles)
            cell_help = None
            if len(cluster) > 1:
                extra_n = len(cluster) - 1
                other_cids = [str(h.cid) for h in cluster[1:]]
                other_names = []
                for h in cluster[1:]:
                    if h.name and h.name != rep.name and h.name not in other_names:
                        other_names.append(h.name)
                cell_help = [
                    f"{extra_n} other stereoisomer{'s' if extra_n != 1 else ''} sharing 2D InChIKey {rep.connectivity}: "
                    f"CID {', '.join(other_cids[:5])}{' …' if len(other_cids) > 5 else ''}."
                ]
                if other_names:
                    cell_help.append("Also listed as: " + ", ".join(other_names[:5]) + (" …" if len(other_names) > 5 else ""))
            name_cell = blocks.depicted(rep.name, svg, help=cell_help) if (svg or cell_help) else rep.name
            rows.append([
                name_cell,
                _id_cell(merged_dbs, merged_ids, rep.cid, em),
                blocks.link(str(rep.cid), em.PUBCHEM_URL.format(rep.cid)),
            ])

        group_block = blocks.group(f"{formula} · {ad}", rows, meta=meta, help=help_)
        if iso:
            sort_key = ((0, -round(score, 2), round(abs(rep0.ppm), 3), -score, orig_idx)
                        if score is not None else (1, 0.0, round(abs(rep0.ppm), 3), 0.0, orig_idx))
        else:
            sort_key = (0, 0.0, 0.0, 0.0, orig_idx)
        entries.append((sort_key, group_block, reps, formula, ad, pat, sim))

    if iso:
        entries.sort(key=lambda item: item[0])

    table = [e[1] for e in entries]
    shown = [rep for e in entries for rep in e[2]]
    if unscored:
        warnings.append(f"No isotope score for {', '.join(unscored[:5])}{' …' if len(unscored) > 5 else ''}; kept.")

    chosen = [d for d in em.SOURCES if d in dbs]
    per_db = " · ".join(f"{d} {res.totals[d]:,}" + (f" ({res.shown[d]} listed)" if res.totals[d] > res.shown[d] else "") for d in chosen)
    capped = any(res.capped.get(d, res.totals[d] > em.MAX_PER_DB) for d in chosen)
    top = shown[0] if shown else None
    notes = ([f"capped at {em.MAX_PER_DB} per database"] if capped else [])
    if hidden_groups:
        notes.append(f"{hidden_compounds} compound{'s' if hidden_compounds != 1 else ''} in {hidden_groups} formula group{'s' if hidden_groups != 1 else ''} "
                     f"hidden: isotope score below {iso.threshold:g}")
    summary = {
        "Compounds": {"value": str(len(shown)), "note": "; ".join(notes)} if notes else str(len(shown)),
        "Formulas": str(len({h.formula for h in shown})),
        "Closest hit": {"value": top.name, "note": f"{top.formula} {top.adduct} · {signed(top.ppm, 1)} ppm"} if top else common.MISSING,
        "Databases searched": {"value": ", ".join(chosen), "note": per_db},
    }
    outputs = {"summary": {"values": summary}, "hits": blocks.grouptable_data(table, count=len(shown))}
    if iso:
        top_scored = next((e for e in entries if e[5] is not None and e[6] is not None), None)
        if top_scored is not None:
            fig_data = _isotope_mirror_figure(iso.observed, top_scored[5], top_scored[6], top_scored[3], top_scored[4], iso.resolution)
            if fig_data is not None:
                outputs["isotope_plot"] = fig_data
    return {"outputs": outputs, "warnings": warnings + res.warnings}


RUNNERS = {"ms1_theory": run_theory, "ms1_search": run_search, "ms1_formula": run_formula}
