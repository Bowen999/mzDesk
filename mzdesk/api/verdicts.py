"""The one-line answer shown above a module's results ("verdict"). Built from the finished outputs, so runners stay as they are.

build(module_id, inputs, outputs) -> str | None. The text may use <b> (the page renders <sub> <sup> <i> <b> <code>).
A runner may also return its own "verdict"; that one wins. None = the page shows no verdict line.
"""
import html
import re

MINUS = "−"


def _card(outputs, block, label):
    """Value of one card (a plain string or the "value" of {"value", "note"}); None when missing or blank."""
    v = ((outputs.get(block) or {}).get("values") or {}).get(label)
    if isinstance(v, dict):
        v = v.get("value")
    return None if v in (None, "", "—") else str(v)


def _note(outputs, block, label):
    v = ((outputs.get(block) or {}).get("values") or {}).get(label)
    return v.get("note") if isinstance(v, dict) else None


def _join(items, word="and"):
    items = [i for i in items if i]
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + f" {word} " + items[-1] if items else ""


def _b(text):
    return f"<b>{text}</b>"


def _rows(outputs, block):
    rows = (outputs.get(block) or {}).get("rows") or []
    return [r["cells"] if isinstance(r, dict) else r for r in rows]


def _text(cell):
    if isinstance(cell, dict):
        return cell.get("text") or cell.get("badge") or ""
    return "" if cell is None else str(cell)


# ---------------------------------------------------------------- one function per module
def identity(i, o):
    name, formula, cid = _card(o, "resolved", "Name"), _card(o, "resolved", "Formula"), _card(o, "resolved", "PubChem CID")
    if not name and not formula:
        return None
    parts = [_b(name) if name else None, formula, f"PubChem CID {cid}" if cid else None]
    return " · ".join(p for p in parts if p)


def availability(i, o):
    tier, tier_note = _card(o, "summary", "Priority tier"), _note(o, "summary", "Priority tier")
    if not tier:
        return None
    comm = _card(o, "summary", "Commercial availability")
    lit = _card(o, "summary", "Literature & patents")
    synth, synth_note = _card(o, "summary", "Synthetic complexity"), _note(o, "summary", "Synthetic complexity")
    label = (tier_note or "").split(" · ")[0]
    head = f"{_b(tier)}" + (f" ({label})" if label else "")
    parts = [comm, lit, synth_note or (f"synthesis {synth.lower()}" if synth else None)]
    return head + ": " + " · ".join(p for p in parts if p) + "."


def properties(i, o):
    formula, mass = _card(o, "summary", "Formula"), _card(o, "summary", "Monoisotopic mass")
    if not formula:
        return None
    desc = {r[1]: r[2] for r in _rows(o, "descriptors") if len(r) >= 3}
    desc = {k: str(x).replace("-", MINUS) for k, x in desc.items()}
    extra = [f"logP {desc['logP (Crippen)']}" if desc.get("logP (Crippen)") not in (None, "—") else None,
             f"TPSA {desc['TPSA (Å²)']} Å²" if desc.get("TPSA (Å²)") not in (None, "—") else None]
    text = f"{_b(formula)}, monoisotopic mass {_b(mass + ' Da')}" if mass else _b(formula)
    extra = [e for e in extra if e]
    return text + ("; " + ", ".join(extra) if extra else "") + "."


def lipid_short_name(i, o):
    """Most specific name of each system: LIPID MAPS molecular species (else species), LIPID+ L3 (else L2, L1)."""
    plus = [_card(o, "lipid_plus", k) for k in ("L3", "L2", "L1")]
    maps = [_card(o, "lipid_maps", k) for k in ("Molecular species", "Species")]
    plus, maps = next((x for x in plus if x), None), next((x for x in maps if x), None)
    if not plus:
        return None
    if maps == plus:
        return f"{_b(plus)} in LIPID+ and LIPID MAPS."
    return f"{_b(plus)} in LIPID+" + (f", {_b(maps)} in LIPID MAPS." if maps else ".")


def platform_fit(i, o):
    tiles = (o.get("platform") or {}).get("tiles") or []
    yes = [t["label"] for t in tiles if t.get("status") == "yes"]
    partial = [t for t in tiles if t.get("status") == "partial"]
    if not yes and not partial:
        return "None of the six platforms is expected to measure it well."
    text = ("Measurable by " + _join([_b(x) for x in yes]) + ".") if yes else "No platform works directly without extra steps."
    if partial:
        parts = []
        for t in partial:
            via = f" ({', '.join(t['chips'])})" if t.get("chips") else (f" ({t['value']})" if t.get("value") else "")
            parts.append(f"{t['label']}{via}")
        text += " Partial / conditional: " + _join(parts) + "."
    return text


def separation(i, o):
    chips = (o.get("modes") or {}).get("chips") or []
    good = [c["label"] for c in chips if c.get("level") == "good"]
    possible = [c["label"] for c in chips if c.get("level") == "possible"]
    ph = i.get("ph", 2.7)
    neutral, logd, charge = _card(o, "ph_summary", "Fraction neutral"), _card(o, "ph_summary", "logD at pH"), _card(o, "ph_summary", "Dominant charge state")
    if good:
        head = f"{_join([_b(g) for g in good], 'or')} {'fits' if len(good) == 1 else 'fit'} best at pH {ph:g}"
    elif possible:
        head = f"No clear best mode at pH {ph:g}; possible: {_join([_b(p) for p in possible], 'or')}"
    else:
        head = f"No separation mode stands out at pH {ph:g}"
    state = []
    try:
        frac = float(re.sub(r"[^\d.]", "", neutral or "")) if neutral and "<" not in neutral else 0.0
    except ValueError:
        frac = 0.0
    if frac >= 50:
        state.append(f"mostly neutral ({neutral})")
    elif charge is not None:
        state.append(f"net charge {charge}")
    if logd:
        state.append(f"logD {logd}")
    return head + (": " + ", ".join(state) if state else "") + "."


def ionization(i, o):
    chips = {c["label"]: c for c in (o.get("chips") or {}).get("chips") or []}
    pol = chips.get("Polarity")
    if not pol:
        return None
    v = (pol.get("value") or "").strip()
    if pol.get("level") == "poor":
        text = "Weak ESI response in both polarities."
    elif v in ("±", "+/−", "+/-", "both"):
        text = f"Works in {_b('both ESI+ and ESI−')}."
    elif v.startswith("+"):
        text = f"Best in {_b('ESI+')}" + (f"; ESI− {chips['ESI−'].get('value')}" if chips.get("ESI−", {}).get("value") else "") + "."
    else:
        text = f"Best in {_b('ESI−')}" + (f"; ESI+ {chips['ESI+'].get('value')}" if chips.get("ESI+", {}).get("value") else "") + "."
    apci = chips.get("APCI / APPI")
    if apci and apci.get("level") in ("good", "possible") and apci.get("value") and apci["value"] != "not suited":
        if pol.get("level") == "poor":
            text += f" {_b(apci['value'])} is recommended."
        elif apci.get("level") == "good":
            text += f" {_b(apci['value'])} also suits it."
    ei, mi = chips.get("EI"), chips.get("M+•")
    if ei and ei.get("value"):
        text += f" EI {ei['value']}" + (f", molecular ion {mi['value']}" if mi and mi.get("value") else "") + "."
    return text


def adducts(i, o):
    ion, mz = _card(o, "base", "Dominant ion"), _card(o, "base", "m/z")
    if not ion:
        return None
    n = len(_rows(o, "ions"))
    likely = _note(o, "base", "Dominant ion")
    return (f"Expect {_b(ion)} at {_b('m/z ' + mz) if mz else ''} as the strongest ion" + (f" ({likely})" if likely else "")
            + (f"; {n} ions in total." if n > 1 else "."))


def non_ms(i, o):
    tiles = (o.get("detectors") or {}).get("tiles") or []
    yes = [t for t in tiles if t.get("status") == "yes"]
    partial = [t for t in tiles if t.get("status") == "partial"]
    if not yes and not partial:
        return "Not expected to be detectable without MS."
    def name(t):
        return _b(t["label"]) + (f" ({t['value']})" if t.get("value") else "")
    text = ("Detectable by " + _join([name(t) for t in yes]) + ".") if yes else "No detector works well."
    if partial:
        text += " Possible: " + _join([t["label"] + (f" ({t['value']})" if t.get("value") else "") for t in partial]) + "."
    return text


def derivatization(i, o):
    rows = _rows(o, "deriv_rows")
    if not rows:
        return "None of the selected reagents reacts with this structure."
    names = [_b(_text(r[0])) for r in rows]
    most = max(rows, key=lambda r: int(_text(r[1]) or 0))
    return f"{len(rows)} reagent{'s' if len(rows) > 1 else ''} react: {_join(names)}. Most labels: {_text(most[1])} ({_text(most[0])})."


def known_methods(i, o):
    match = (_card(o, "summary", "Match") or "").lower()
    n_exact = len(_rows(o, "exact"))
    groups = (o.get("similar") or {}).get("groups") or []
    n_sim = sum(len(g.get("rows") or []) for g in groups)
    sim = f"{n_sim} more from {len(groups)} similar compound{'s' if len(groups) != 1 else ''}" if groups else ""
    if match.startswith("exact") and n_exact:
        return f"{_b(f'{n_exact} published method' + ('s' if n_exact != 1 else ''))} for this exact compound" + (f", plus {sim}." if sim else ".")
    if groups:
        return f"No published method for the compound itself; {_b(sim)}."
    return "No published method found for it or for similar compounds."


def ms1_theory(i, o):
    mz, formula = _card(o, "theory", "Precursor m/z"), _card(o, "theory", "Ion formula")
    if not mz:
        return None
    adduct = _note(o, "theory", "Precursor m/z")
    top, top_mz = _card(o, "theory", "Most abundant peak"), _note(o, "theory", "Most abundant peak")
    n = len(_rows(o, "pattern"))
    text = f"{_b(adduct) + ' at ' if adduct else ''}{_b('m/z ' + mz)}" + (f" ({formula})" if formula else "")
    if top:
        text += f"; {n} isotope peak{'s' if n != 1 else ''}, most abundant {_b(top)}" + (f" ({top_mz})" if top_mz else "")
    return text + "."


def ms1_formula(i, o):
    top = _card(o, "summary", "Top formula")
    if not top:
        return "No formula fits the precursor within the tolerance."
    adduct = _card(o, "summary", "Adduct used")
    rows = _rows(o, "candidates")
    row0 = rows[0] if rows else []
    prob_col = 5 if len(row0) >= 8 or (len(row0) > 1 and _text(row0[1]).startswith("[")) else 4
    prob = _text(row0[prob_col]) if len(row0) > prob_col else None
    return (f"Top formula {_b(top)}" + (f" as {adduct}" if adduct else "") + (f", probability {prob}" if prob and prob != "—" else "")
            + (f"; {len(rows)} candidates." if len(rows) > 1 else "."))


def ms1_search(i, o):
    n = _card(o, "summary", "Compounds")
    if n is None:
        return None
    if str(i.get("tol_unit") or "ppm").strip() == "Da":
        try:
            window = f"{float(i.get('tol_da') or 0.5):g} Da"
        except (TypeError, ValueError):
            window = "0.5 Da"
    else:
        try:
            window = f"{float(i.get('tol_ppm') or 5):g} ppm"
        except (TypeError, ValueError):
            window = "5 ppm"
    note_all = _note(o, "summary", "Compounds") or ""
    hid = re.search(r"(\d+) compounds? in (\d+) formula groups? hidden: isotope score below ([\d.]+)", note_all)
    if n == "0" and hid:
        return f"All {hid.group(1)} compounds within {window} fail the isotope score (≥ {hid.group(3)})."
    if n == "0":
        dbs = _card(o, "summary", "Databases searched")
        return f"Nothing matched within {window}" + (f" in {_join(dbs.split(', '))}." if dbs else ".")
    name, note = _card(o, "summary", "Closest hit"), _note(o, "summary", "Closest hit")
    formulas = _card(o, "summary", "Formulas")
    capped = "capped" in note_all
    text = _b(f"{n} compound{'s' if n != '1' else ''}") + (f" ({formulas} formula{'s' if formulas != '1' else ''})" if formulas else "") + f" within {window}"
    text += ", list capped" if capped else ""
    if hid:
        text += f", {hid.group(2)} formula group{'s' if hid.group(2) != '1' else ''} hidden by isotope score"
    if name and note:
        ion, _, delta = note.partition(" · ")
        text += f"; closest: {_b(name)} {ion}" + (f" ({delta})" if delta else "")
    return text + "."


def ms2_clean(i, o):
    n_in, n_out = _card(o, "summary", "Peaks in"), _card(o, "summary", "Peaks out")
    if not n_in:
        return None
    removed = _note(o, "summary", "Removed")
    fmt = _card(o, "summary", "Detected format")
    return (f"Kept {_b(f'{n_out} of {n_in} peaks')}" + (f" ({removed} removed)" if removed and n_out != n_in else "")
            + (f"; read as {fmt}." if fmt else "."))


def ms2_ei(i, o):
    mi, base = _card(o, "summary", "Molecular ion m/z"), _card(o, "summary", "Base peak m/z")
    if not base:
        return None
    if mi and mi == base:
        return f"The molecular ion {_b('m/z ' + mi)} is the base peak."
    return f"Base peak {_b('m/z ' + base)}" + (f"; molecular ion at m/z {mi}." if mi else ".")


def ms2_esi(i, o):
    peaks, mz = _card(o, "summary", "Peaks"), _card(o, "summary", "Precursor m/z")
    if not peaks:
        return None
    engine, formula = _card(o, "summary", "Engine"), _card(o, "summary", "Ion formula")
    ev = _note(o, "summary", "Peaks")
    counts = peaks.replace(" · ", " / ")
    return (f"{_b(counts + ' predicted peaks')}" + (f" at {ev}" if ev else "") + (f" for {formula}" if formula else "")
            + (f" at m/z {mz}" if mz else "") + (f" ({engine})." if engine else "."))


_SHORT_METRIC = {"SpectralEntropy (weighted)": "entropy", "SpectralEntropy (unweighted)": "unweighted entropy"}


def ms2_library(i, o):
    n, scored = _card(o, "summary", "Hits ≥ threshold"), _card(o, "summary", "Candidates scored")
    if n is None or scored is None:
        return None
    if scored == "0":
        if i.get("spectrum_type") == "EI":
            return "The selected libraries have no EI spectra."
        return "No library spectrum has a matching precursor m/z, so nothing was scored."
    m = re.search(r"≥ ([\d.\-]+)", _note(o, "summary", "Hits ≥ threshold") or "")
    thr = m.group(1) if m else (f"{float(i.get('threshold') or 0.7):g}")
    if n == "0":
        if "no applicable metric" in (_note(o, "summary", "Hits ≥ threshold") or ""):
            return (f"No hit could be scored: none of the selected metrics is available for these {scored} candidates "
                    "(see the N/A notes below).")
        return f"No hit: none of the {scored} candidates reaches {thr} on any selected metric."
    name, note = _card(o, "summary", "Best hit"), _note(o, "summary", "Best hit")
    score, metric = _card(o, "summary", "Rank score"), _note(o, "summary", "Rank score")
    parts = [f"Best hit {_b(name)}" + (f" ({note})" if note else "") if name else None,
             f"{_SHORT_METRIC.get(metric, metric)} {score}" if score and metric else None,
             f"{n} hit{'s' if n != '1' else ''} ≥ {thr}"]
    return " · ".join(p for p in parts if p) + "."


def ms2_reference(i, o):
    n = _card(o, "summary", "Reference spectra")
    if n is None:
        return None
    libs = _card(o, "summary", "Libraries") or ""
    where = _join([part.rsplit(" ", 1)[0] for part in libs.split(" · ") if part], "or")
    if n == "0":
        return f"No recorded spectrum of this compound in {where or 'the selected libraries'}."
    kinds = _note(o, "summary", "Reference spectra")
    out = f"{_b(n + ' recorded spectr' + ('um' if n == '1' else 'a'))}" + (f": {kinds}" if kinds else "") + (f" ({libs})." if libs else ".")
    best, note = _card(o, "summary", "Best match"), _note(o, "summary", "Best match")
    if best:
        out += f" Best match with your spectrum: entropy {_b(best)}" + (f" ({note.replace(' · entropy', '')})." if note else ".")
    return out


def ms2_similarity(i, o):
    score = _card(o, "summary", "Primary score")
    try:
        s = float(score)
    except (TypeError, ValueError):
        return None
    word = "Very similar" if s >= 0.8 else "Similar" if s >= 0.6 else "Weakly similar" if s >= 0.4 else "Not similar"
    method = (_note(o, "summary", "Primary score") or "").strip()
    name = {"SpectralEntropy (weighted)": "entropy similarity",
            "SpectralEntropy (unweighted)": "unweighted entropy similarity",
            "CosineGreedy": "cosine similarity"}.get(method, method or "score")
    passed, matched = _card(o, "summary", "Metrics ≥ threshold"), _card(o, "summary", "Matched peaks")
    extra = [f"{passed} metrics above threshold" if passed else None, f"{matched} matched peaks" if matched else None]
    return f"{_b(word)}: {name} {_b(score)}" + ("; " + ", ".join(e for e in extra if e) if any(extra) else "") + "."


def ms2_fragments(i, o):
    peaks, inten = _card(o, "summary", "Explained peaks"), _card(o, "summary", "Explained intensity")
    if not peaks:
        return None
    return f"The structure explains {_b(peaks.replace(' / ', ' of ') + ' peaks')}" + (f", {_b(inten + ' %')} of the intensity." if inten else ".")


def ms2_structure(i, o):
    rows = _rows(o, "structures")
    formula = _card(o, "summary", "Top formula")
    if not rows:
        if formula:
            return f"No structure in MS-FINDER's local database for {_b(formula)} and the other top formulas; the formula table has the candidates."
        return "MS-FINDER found no molecular formula for this precursor."
    name, form, score = _text(rows[0][2]), _text(rows[0][4]), _text(rows[0][5])
    n = (_card(o, "summary", "Candidates") or "").split(" / ")[0]
    try:
        score = f"{float(score):.2f}"
    except ValueError:
        pass
    return (f"Top candidate: {_b(name)} ({form}), score {score}" + (f" · {n} candidates" if n.isdigit() and n != "1" else "") + ".")


def ms2_denovo(i, o):
    rows = _rows(o, "candidates")
    formula = _card(o, "summary", "Formula used")
    if not rows:
        return f"FRIGID generated no formula-matched structure for {_b(formula)} (see the warnings)." if formula else None
    smiles, score = _text(rows[0][2]), _text(rows[0][4])
    short = html.escape(smiles if len(smiles) <= 60 else smiles[:59] + "…")
    n = len(rows)
    return (f"Top generated candidate: {_b(short)}" + (f", similarity {score}" if score not in ("", "—") else "")
            + f" · {n} formula-matched candidate{'s' if n != 1 else ''}.")


def nca(i, o):
    t_half, auc, cl = _card(o, "summary", "t½"), _card(o, "summary", "AUC0-∞"), _card(o, "summary", "CL/F")
    if not t_half or not auc or not cl:
        return None
    return f"t½ {_b(t_half + ' h')} · AUC0-∞ {_b(auc + ' ng·h/mL')} · CL/F {_b(cl + ' L/h')}"


def stability(i, o):
    t_half = _card(o, "summary", "t½")
    if not t_half:
        return None
    system = i.get("system") or "Liver microsomes"
    unit = "µL/min/10⁶ cells" if system == "Hepatocytes" else "µL/min/mg"
    clint, clh = _card(o, "summary", "CLint"), _card(o, "summary", "Predicted hepatic CL")
    parts = [f"t½ {_b(t_half + ' min')}"]
    if clint:
        parts.append(f"CLint {_b(clint + ' ' + unit)}")
    if clh:
        parts.append(f"predicted hepatic CL {_b(clh + ' mL/min/kg')}")
    text = " · ".join(parts)
    if not clint and system == "Plasma":
        text += " · plasma stability: t½ only"
    return text + "."


def mrm(i, o):
    rows = _rows(o, "transitions")
    if not rows:
        return None
    n = len(rows)
    precursor, product, ce = _text(rows[0][0]), _text(rows[0][1]), _text(rows[0][2])
    polarity = _card(o, "summary", "Polarity")
    adduct = " for [M+H]+" if polarity == "Positive" else " for [M-H]-" if polarity == "Negative" else ""
    text = f"{n} transition{'s' if n != 1 else ''}{adduct} {_b(precursor)} → {_b(product)} (quantifier)"
    return text + (f", CE {_b(ce)}" if ce and ce != "—" else "") + "."


def ccs(i, o):
    verdict, source = _card(o, "summary", "Verdict"), _card(o, "summary", "Source")
    ref, ref_note = _card(o, "summary", "Reference CCS"), _note(o, "summary", "Reference CCS")
    adduct = i.get("adduct") or "[M+H]+"
    if source == "Not installed":
        return "CCS reference data is not installed: run <code>python -m mzdesk.orthogonal.ccs_setup</code>."
    if not verdict:
        return None
    measured = source == "Measured"
    what = "measured N₂ reference" if measured else "predicted N₂ value"
    if verdict in ("Consistent", "Inconsistent"):
        delta, delta_note = _card(o, "summary", "Δ"), _note(o, "summary", "Δ") or ""
        closest = re.search(r"closest ([\d.]+)", delta_note)
        obs = closest.group(1) if closest else (_card(o, "summary", "Observed") or "")
        tol = re.search(r"tolerance (±[\d.]+)", delta_note)
        return (f"CCS {_b(obs + ' Å²')} is {_b(verdict.lower())} with the {what} {ref} Å² "
                f"(Δ {delta.replace('-', MINUS)} %{', tolerance ' + tol.group(1) + ' %' if tol else ''}).")
    if verdict == "Not comparable":
        why = ((o.get("summary") or {}).get("values", {}).get("Verdict") or {}).get("help") or _note(o, "summary", "Verdict") or "different CCS scale"
        return f"{_b('Not comparable')}. {why}"
    if verdict == "No observed value":
        if measured:
            return f"No observed CCS entered. N₂ reference CCS for {adduct}: {_b(ref + ' Å²')} ({ref_note})."
        return f"No observed CCS entered. No reference value in the data; predicted CCS for {adduct}: {_b(ref + ' Å²')} ({ref_note})."
    return f"No reference CCS for {adduct} of this compound in the data." + (f" {_note(o, 'summary', 'Verdict')}" if _note(o, "summary", "Verdict") else "")


BUILDERS = {f.__name__: f for f in (identity, availability, properties, lipid_short_name, platform_fit, separation, ionization, adducts, non_ms, derivatization, known_methods,
                                    ms1_theory, ms1_formula, ms1_search, ms2_clean, ms2_ei, ms2_esi, ms2_library, ms2_reference, ms2_similarity, ms2_fragments,
                                    ms2_structure, ms2_denovo, nca, stability, mrm, ccs)}
NO_VERDICT = {"structure_formats", "gnps_fastmasst", "gnps_redu", "gnps_massql"}    # tables / figures are the answer


def build(module_id, inputs, outputs):
    f = BUILDERS.get(module_id)
    if not f:
        return None
    try:
        return f(inputs or {}, outputs or {})
    except Exception:            # a verdict is a convenience: never fail a run because of it
        return None
