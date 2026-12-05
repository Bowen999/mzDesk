"""Availability & Prior runner: 4-layer commercial, bio/NP prior, literature/patent, and synthetic complexity assessment."""
from __future__ import annotations

from mzdesk.api import blocks as bl
from mzdesk.api import common
from mzdesk.api.common import InputError, MISSING


def _profile_figure(report):
    """Horizontal 4-layer bar chart (0-100 sub-scores) in the mzDesk palette."""
    import plotly.graph_objects as go

    from mzdesk.shared import colors as theme

    w = report.weights
    labels = [
        f"L4 · Synthesis ({int(round(w[3] * 100))}%)",
        f"L3 · Existence ({int(round(w[2] * 100))}%)",
        f"L2 · Bio / NP prior ({int(round(w[1] * 100))}%)",
        f"L1 · Commercial ({int(round(w[0] * 100))}%)",
    ]
    values = [
        int(report.synth_score),
        int(report.existence_score),
        int(report.context_prior_score),
        int(report.commercial_score),
    ]
    bar_colors = [theme.DATA_VIOLET, theme.DATA_AMBER, theme.DATA_TEAL, theme.DATA_BLUE]
    hover = [
        f"Synthetic accessibility: {values[0]}/100 (weight {int(round(w[3] * 100))}%)",
        f"Real-world existence: {values[1]}/100 (weight {int(round(w[2] * 100))}%)",
        f"{report.context_label} prior: {values[2]}/100 (weight {int(round(w[1] * 100))}%)",
        f"Commercial availability: {values[3]}/100 (weight {int(round(w[0] * 100))}%)",
    ]

    fig = go.Figure(go.Bar(
        x=values,
        y=labels,
        orientation="h",
        marker=dict(color=bar_colors, line=dict(width=0)),
        text=[f" {v}" for v in values],
        textposition="outside",
        textfont=dict(family=theme.PLOT_MONO, size=11, color=theme.INK),
        cliponaxis=False,
        customdata=hover,
        hovertemplate="%{customdata}<extra></extra>",
    ))
    fig.update_layout(
        template="none",
        height=240,
        margin=dict(l=158, r=42, t=18, b=36),
        showlegend=False,
        paper_bgcolor=theme.SURFACE,
        plot_bgcolor=theme.SURFACE,
        font=dict(family=theme.PLOT_FONT, color=theme.INK, size=12),
        hoverlabel=dict(bgcolor=theme.PAPER, bordercolor=theme.LINE, font=dict(family=theme.PLOT_FONT, color=theme.INK, size=12)),
        xaxis=dict(
            range=[0, 108],
            dtick=25,
            showline=True,
            linecolor=theme.INK,
            linewidth=1,
            ticks="outside",
            tickcolor=theme.INK,
            ticklen=4,
            tickfont=dict(color=theme.MUTED, size=11),
            showgrid=True,
            gridcolor=theme.SURFACE_2,
            zeroline=False,
            title=dict(text="Layer score (0–100)", font=dict(color=theme.MUTED, size=11)),
        ),
        yaxis=dict(
            showline=True,
            linecolor=theme.INK,
            linewidth=1,
            ticks="",
            tickfont=dict(color=theme.INK, size=11),
            showgrid=False,
        ),
    )
    return fig


def _signed(value, nd=2):
    if value is None:
        return MISSING
    return f"{'+' if value >= 0 else '−'}{abs(value):.{nd}f}"


def _preview_list(items, limit=8):
    if not items:
        return MISSING
    shown = ", ".join(items[:limit])
    return f"{shown} (+{len(items) - limit} more)" if len(items) > limit else shown


def _build_layers_table(r):
    w = r.weights

    # L1: Commercial
    l1_tone = {
        "In-stock catalog": "good",
        "Screening / Make-on-demand": "possible",
        "Limited vendor": "warn",
        "No listed vendor": "neutral",
    }.get(r.commercial_grade, "neutral")
    if r.total_vendors:
        l1_sum = f"Catalog {len(r.catalog_vendors)} · Screening {len(r.screening_vendors)} · Other {len(r.other_vendors)}"
        if r.isomer_catalog_cids:
            l1_sum += f" · Isomer catalog hits: {len(r.isomer_catalog_cids)}"
    elif r.isomer_catalog_cids:
        l1_sum = f"No exact vendor · {len(r.isomer_catalog_cids)} stereoisomer(s) in catalog vendors"
    elif r.isomer_vendor_cids:
        l1_sum = f"No exact vendor · {len(r.isomer_vendor_cids)} stereoisomer(s) in screening/other vendors"
    else:
        l1_sum = "No PubChem Chemical Vendors listed"

    # L2: Bio / NP Prior
    if r.lotus_hit:
        l2_badge, l2_tone = "Natural product", "good"
    elif r.curated_dbs:
        l2_badge, l2_tone = "Curated DBs", "good" if len(r.curated_dbs) >= 2 else "possible"
    elif r.np_score is not None and r.np_score > 0.5:
        l2_badge, l2_tone = "NP-like scaffold", "possible"
    else:
        l2_badge, l2_tone = "No bio prior", "neutral"
    l2_parts = []
    if r.lotus_hit:
        sp = f"{r.lotus_species_count} species" if r.lotus_species_count else "record"
        kg = f" ({', '.join(r.lotus_kingdoms[:2])})" if r.lotus_kingdoms else ""
        l2_parts.append(f"LOTUS {sp}{kg}")
    if r.curated_dbs:
        l2_parts.append(", ".join(r.curated_dbs.keys()))
    if r.np_score is not None:
        l2_parts.append(f"NP_Score {_signed(r.np_score, 2)}")
    l2_sum = " · ".join(l2_parts) if l2_parts else "Not in LOTUS or curated bio-databases"

    # L3: Existence
    if r.pmid_count >= 10 or r.patent_count >= 25 or r.unichem_db_count >= 5:
        l3_badge, l3_tone = "Well documented", "good"
    elif r.has_cid or r.unichem_db_count > 0:
        l3_badge, l3_tone = "Documented", "possible"
    else:
        l3_badge, l3_tone = "Not found", "neutral"
    if r.has_cid or r.unichem_db_count > 0:
        l3_parts = []
        if r.cid is not None:
            l3_parts.append(f"CID {r.cid}")
        if r.cas_numbers:
            l3_parts.append(f"CAS {r.cas_numbers[0]}")
        l3_parts.append(f"{r.pmid_count:,} PMIDs")
        l3_parts.append(f"{r.patent_count:,} patents")
        l3_parts.append(f"{r.unichem_db_count} UniChem DBs")
        l3_sum = " · ".join(l3_parts)
    else:
        l3_sum = "No PubChem CID, CAS, literature or UniChem record"

    # L4: Synthesis
    l4_tone = {"Easy": "good", "Moderate": "possible", "Challenging": "warn", "Hard": "bad"}.get(r.synth_label, "neutral")
    sc_txt = f"SCScore {r.scscore:.2f} / 5" if r.scscore is not None else "SCScore —"
    sa_txt = f"SA_Score {r.sa_score:.2f} / 10" if r.sa_score is not None else "SA_Score —"
    l4_sum = f"{sc_txt} · {sa_txt}"

    rows = [
        ["L1 · Commercial", bl.badge(r.commercial_grade, l1_tone), f"{r.commercial_score} / 100", f"{int(round(w[0] * 100))}%", l1_sum],
        ["L2 · Bio / NP prior", bl.badge(l2_badge, l2_tone), f"{r.context_prior_score} / 100", f"{int(round(w[1] * 100))}%", l2_sum],
        ["L3 · Existence", bl.badge(l3_badge, l3_tone), f"{r.existence_score} / 100", f"{int(round(w[2] * 100))}%", l3_sum],
        ["L4 · Synthesis", bl.badge(r.synth_label, l4_tone), f"{r.synth_score} / 100", f"{int(round(w[3] * 100))}%", l4_sum],
    ]
    return bl.table_data(rows, count=len(rows))


def _build_sources_table(r):
    from mzdesk.availability.prior import DB_LINKS

    rows = []

    # Identifiers & Registry
    if r.cid is not None:
        cid_cell = bl.link(f"CID {r.cid}", DB_LINKS["PubChem"].format(r.cid))
        detail = f"Formula {r.formula}"
        if r.cid_match and r.cid_match != "exact":
            detail += f" · matched via {r.cid_match}"
        if r.same_connectivity_cids:
            detail += f" · {r.same_connectivity_cids} same-connectivity CID(s)"
        rows.append(["Registry", cid_cell, detail])
    else:
        rows.append(["Registry", "PubChem", f"No CID matched · InChIKey {r.inchikey or MISSING}"])

    if r.cas_numbers:
        cas_cell = bl.link(r.cas_numbers[0], DB_LINKS["CAS"].format(r.cas_numbers[0]))
        extra_cas = f" (+{len(r.cas_numbers) - 1} more)" if len(r.cas_numbers) > 1 else ""
        rows.append(["Registry", cas_cell, f"CAS Registry Number{extra_cas}"])

    if r.inchikey:
        ik_detail = f"Connectivity block {r.inchikey14}"
        if r.tautomer_inchikey and r.tautomer_inchikey != r.inchikey:
            ik_detail += f" · tautomer {r.tautomer_inchikey14}"
        rows.append(["Structure", r.inchikey, ik_detail])

    # Natural Product (LOTUS)
    if r.lotus_hit:
        lotus_label = r.lotus_id or "LOTUS"
        lotus_cell = bl.link(lotus_label, r.lotus_url) if r.lotus_url else lotus_label
        parts = []
        if r.lotus_match == "connectivity":
            parts.append("InChIKey14 connectivity match")
        if r.lotus_species_count:
            parts.append(f"{r.lotus_species_count} species: {_preview_list(r.lotus_species, 5)}")
        if r.lotus_kingdoms:
            parts.append("Kingdoms: " + ", ".join(r.lotus_kingdoms))
        if r.np_class or r.np_pathway:
            cls_txt = " / ".join(x for x in (r.np_pathway, r.np_superclass, r.np_class) if x)
            parts.append(cls_txt)
        rows.append(["Natural product", lotus_cell, " · ".join(parts) or "LOTUS natural product record"])
    else:
        rows.append(["Natural product", "LOTUS", "No exact or connectivity natural-product record"])

    # Curated Databases
    for db, db_id in r.curated_dbs.items():
        if db_id and db in DB_LINKS:
            src_cell = bl.link(f"{db} · {db_id}", DB_LINKS[db].format(db_id))
            detail = "Curated database match"
        elif db_id:
            src_cell = f"{db} · {db_id}"
            detail = "Curated database match"
        else:
            src_cell = db
            detail = "Listed among PubChem source depositors"
        rows.append(["Curated DB", src_cell, detail])

    if r.unichem_db_count:
        rows.append(["Cross-references", f"UniChem ({r.unichem_db_count} DBs)", _preview_list(r.unichem_sources, 10)])
    else:
        rows.append(["Cross-references", "UniChem", "No cross-database record matched"])

    if r.pubchem_flags:
        rows.append(["Classification", "PubChem depositors", ", ".join(r.pubchem_flags)])

    # Commercial Vendors
    vendor_url = f"https://pubchem.ncbi.nlm.nih.gov/compound/{r.cid}#section=Chemical-Vendors" if r.cid else None
    if r.catalog_vendors:
        src = bl.link(f"Catalog vendors ({len(r.catalog_vendors)})", vendor_url) if vendor_url else f"Catalog vendors ({len(r.catalog_vendors)})"
        rows.append(["Commercial", src, _preview_list(r.catalog_vendors, 8)])
    if r.screening_vendors:
        src = bl.link(f"Screening / make-on-demand ({len(r.screening_vendors)})", vendor_url) if vendor_url else f"Screening ({len(r.screening_vendors)})"
        rows.append(["Commercial", src, _preview_list(r.screening_vendors, 8)])
    if r.other_vendors:
        src = bl.link(f"Other vendors ({len(r.other_vendors)})", vendor_url) if vendor_url else f"Other vendors ({len(r.other_vendors)})"
        rows.append(["Commercial", src, _preview_list(r.other_vendors, 8)])
    if not r.total_vendors:
        if r.isomer_catalog_cids or r.isomer_vendor_cids:
            cids_txt = ", ".join(f"CID {c}" for c in (r.isomer_catalog_cids or r.isomer_vendor_cids))
            rows.append(["Commercial", "Stereoisomer fallback", f"No exact vendor; same-connectivity hits: {cids_txt}"])
        else:
            rows.append(["Commercial", "PubChem vendors", "No commercial vendor listing found"])

    return bl.table_data(rows, count=len(rows))


def _build_notes(r):
    w = r.weights
    notes = [
        f"Context '{r.context_label}' weights: Commercial {int(round(w[0]*100))}%, Bio/NP prior {int(round(w[1]*100))}%, "
        f"Existence {int(round(w[2]*100))}%, Synthesis {int(round(w[3]*100))}%.",
        f"Tier {r.tier} ({r.tier_label}): {r.tier_reason}.",
        "A PubChem vendor listing is not a guarantee of in-stock supply or certified standard grade.",
        "SCScore and SA_Score estimate synthetic complexity only; hard synthesis does not imply absence in nature (retrosynthesis is not run here).",
    ]
    if r.cid_match and r.cid_match != "exact":
        notes.append(f"PubChem CID {r.cid} was matched via {r.cid_match} fallback rather than exact stereochemical InChIKey.")
    if r.lotus_match == "connectivity":
        notes.append("LOTUS hit was matched by 14-character connectivity InChIKey (stereoisomer match).")
    return notes


def run_availability(inputs):
    from mzdesk.availability import prior

    warnings = []
    parsed = common.structure(inputs, warnings=warnings)
    smiles = parsed["smiles"]
    raw_struct = inputs.get("structure") or {}
    typed = str(raw_struct.get("value") or "").strip() if isinstance(raw_struct, dict) else ""
    query_name = typed if (isinstance(raw_struct, dict) and raw_struct.get("mode") == "Name / ID / Formula" and typed) else None

    try:
        context = prior.normalize_context(inputs.get("context"))
    except ValueError as exc:
        raise InputError(str(exc)) from None

    try:
        report = prior.assess(smiles, context=context, query_name=query_name)
    except ValueError as exc:
        raise InputError(f"Structure: {exc}") from None

    warnings.extend(report.warnings)

    # Summary metric cards
    comm_note = f"{len(report.catalog_vendors)} catalog · {len(report.screening_vendors)} screening · {len(report.other_vendors)} other"
    if not report.total_vendors and report.isomer_catalog_cids:
        comm_note = f"0 exact · {len(report.isomer_catalog_cids)} isomer catalog hit(s)"

    if report.cid is not None:
        lit_note = f"CID {report.cid}" + (f" · CAS {report.cas_numbers[0]}" if report.cas_numbers else "")
    else:
        lit_note = "Not in PubChem"

    sc_s = f"{report.scscore:.2f}/5" if report.scscore is not None else MISSING
    sa_s = f"{report.sa_score:.2f}/10" if report.sa_score is not None else MISSING

    outputs = {
        "summary": {"values": {
            "Priority tier": {"value": f"Tier {report.tier}", "note": f"{report.tier_label} · {report.composite_score}/100"},
            "Commercial availability": {"value": report.commercial_grade, "note": comm_note},
            "Literature & patents": {"value": f"{report.pmid_count:,} PMID · {report.patent_count:,} patents", "note": lit_note},
            "Synthetic complexity": {"value": report.synth_label, "note": f"SCScore {sc_s} · SA {sa_s}"},
        }},
        "profile": common.plotly(_profile_figure(report)),
        "layers": _build_layers_table(report),
        "sources": _build_sources_table(report),
        "notes": {"items": _build_notes(report)},
    }
    svg = common.depiction_svg(report.smiles)
    if svg:
        outputs["depiction"] = {"svg": svg}
    return {"outputs": outputs, "warnings": warnings}


RUNNERS = {"availability": run_availability}
