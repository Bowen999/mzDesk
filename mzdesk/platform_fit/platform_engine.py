"""6-tile Platform engine for the Detectability Platform page (and Targeted Method / Batch summaries).

Tiles (3x2 grid, aligned with real MS lab queues):
  1. RP LC-MS (Metabolomics)     metabolite window + ESI >= moderate + RP / Polar-RP retention
  2. HILIC LC-MS (Metabolomics)  metabolite window + ESI >= moderate + HILIC retention
  3. Lipidomics (LC-MS)          canonical lipid backbone (strict: no non-lipid logP>=3 leakage) + ESI check
  4. CIL Metabolomics            4-channel chemical isotope labeling (kept at Tier 1)
  5. LC-APCI / APPI              non-polar / weak-ESI compounds (sterols, TG/CE, vitamins, carotenoids, PAHs)
  6. GC-MS (EI)                  direct volatility or after TMS / MeOx + TMS derivatization

Note: lipid_metabolite_classifier.py itself is left untouched so MS/MS Annotation re-ranking stays 100% decoupled.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from rdkit import Chem

from mzdesk.api import blocks as bl
from mzdesk.platform_fit import apci_rules
from mzdesk.platform_fit import derivatization as deriv
from mzdesk.platform_fit import display_en as en
from mzdesk.platform_fit import ionization_rules as ir
from mzdesk.platform_fit import lipid_metabolite_classifier as clf
from mzdesk.platform_fit import pka_engine as pe
from mzdesk.platform_fit import separation_rules as sr

# Canonical lipid classes that belong primarily to Lipidomics rather than polar/RP Metabolomics queues
_STRICT_LIPID_ONLY = frozenset({
    "glycerophospholipid",
    "glycerolipid",
    "sphingolipid",
    "prenol lipid",
    "hydrocarbon/fatty alcohol",
})
_ESI_WORKABLE = {ir.STRONG, ir.MODERATE}


def _cap(text: str) -> str:
    return text[:1].upper() + text[1:] if text else ""


def _polarity_chip(pol: str) -> str:
    if pol == ir.BOTH:
        return "ESI±"
    if pol == ir.POS:
        return "ESI+"
    if pol == ir.NEG:
        return f"ESI{ir.MINUS}"
    return "ESI weak"


@dataclass
class PlatformAssessment:
    smiles: str
    tiles: list
    warnings: list
    mol: Chem.Mol
    groups: dict
    cil: dict
    gc: dict
    gc_option: str
    apci: apci_rules.ApciAssessment
    ion: ir.Assessment
    sep: pe.Analysis
    clf_res: clf.Result
    # summary fields for Targeted Method & Batch mode
    rp_status: str = "no"
    hilic_status: str = "no"
    lipid_status: str = "no"
    cil_status: str = "no"
    apci_status: str = "no"
    gc_status: str = "no"
    omics: str = ""
    best_platform: str = ""
    extra: dict = field(default_factory=dict)


def _best_mode_across_ph(sep: pe.Analysis):
    """Evaluate RP, Polar-RP and HILIC at acidic (pH 2.7) and neutral (pH 7.0) LC-MS mobile phases -> best levels."""
    arom = any(a.GetIsAromatic() for a in sep.mol.GetAtoms())
    rank = {"good": 2, "possible": 1, "poor": 0}
    best = {"RP": ("poor", 2.7, ""), "Polar-RP": ("poor", 2.7, ""), "HILIC": ("poor", 2.7, "")}
    for ph in (2.7, 7.0):
        st = sep.at(ph)
        rows = sr.mode_rows(
            ph=ph, logd=st["logd"], tpsa=sep.tpsa, mw=sep.mw, charge=st["charge"],
            f_neutral=st["f_neutral"], permanent=sep.permanent, fixed_charge=sep.fixed_charge,
            aromatic=arom,
        )
        for mode, rec, reason in rows:
            if mode in best and rank[rec] > rank[best[mode][0]]:
                best[mode] = (rec, ph, reason)
    return best


def assess(smiles: str, *, sep: pe.Analysis | None = None, ion: ir.Assessment | None = None, ph: float = 2.7) -> PlatformAssessment:
    """Run the 6-tile Platform assessment for a structure. Optional precomputed `sep` / `ion` avoid duplicate work."""
    clf_res = clf.analyze(smiles)
    f = clf_res.features
    if not f.valid:
        raise ValueError("the classifier could not parse the structure")

    mol, n_parts, neutralized = deriv.prepare(Chem.MolFromSmiles(smiles))
    warnings = [deriv.parts_note(n_parts)] if n_parts > 1 else []
    if neutralized:
        warnings.append("Input neutralized (charges removed) for the platform rules.")

    groups = deriv.find_groups(mol)
    cil = deriv.cil_assess(groups)
    gc = deriv.gc_assess(mol, groups, f.n_glycosyl)
    gc_opt = deriv.gc_option(mol, groups)

    if sep is None:
        sep = pe.analyze_with_fallback(smiles)
    if ion is None:
        # Compute ESI + APCI without redundant NEIMS work when only Platform is called
        prof = ir.profile(smiles)
        pos, neg = ir.esi_positive(prof, ph), ir.esi_negative(prof, ph)
        pol, pol_note = ir.polarity(pos, neg, prof, ph)
        apci = apci_rules.assess(smiles)
        ion = ir.Assessment(ph, prof, pos, neg, pol, pol_note, gc, ir.MolIon(""), [], [], apci=apci)
    else:
        apci = ion.apci or apci_rules.assess(smiles)

    esi_ok = ion.pos.level in _ESI_WORKABLE or ion.neg.level in _ESI_WORKABLE
    pol_chip = _polarity_chip(ion.polarity)
    modes = _best_mode_across_ph(sep)
    rp_lvl, rp_ph, rp_why = modes["RP"]
    prp_lvl, prp_ph, prp_why = modes["Polar-RP"]
    hilic_lvl, hilic_ph, hilic_why = modes["HILIC"]

    in_window = f.has_carbon and (50.0 <= f.mw <= 2000.0)
    is_canonical_lipid = bool(f.lipid_class) and in_window
    # Steroid hormones / bile acids and medium-chain FFAs can also sit in metabolomics; membrane/storage lipids stay lipidomics-only
    lipid_only = is_canonical_lipid and (
        f.lipid_class in _STRICT_LIPID_ONLY
        or (f.lipid_class == "sterol lipid" and clf_res.rule != "steroid_both")
        or (f.lipid_class == "fatty acyl" and clf_res.rule != "boundary_both")
    )
    in_metab_scope = in_window and not lipid_only

    # ---- Tile 1: RP LC-MS (Metabolomics)
    rp_help = []
    if not in_window:
        rp_status, rp_val, rp_chips = "no", "Outside LC-MS window", []
        rp_help.append(f"MW {f.mw:.1f} Da / no carbon: outside typical LC-MS metabolomics window (50–2000 Da).")
    elif lipid_only:
        rp_status, rp_val, rp_chips = "no", "Lipidomics class", []
        rp_help.append(f"{en.lipid_class_en(f)} backbone: normally measured by Lipidomics rather than Metabolomics.")
    elif not esi_ok:
        rp_status, rp_val, rp_chips = "no", "ESI response weak", []
        rp_help.append(f"ESI+ {ion.pos.level}, ESI{ir.MINUS} {ion.neg.level}: weak ESI response; consider LC-APCI / APPI, CIL or GC-MS.")
    elif rp_lvl == "good":
        rp_status, rp_val, rp_chips = "yes", "C18 / RP", [pol_chip]
        rp_help += [f"Metabolomics RP: {rp_why}.", f"ESI: {ion.polarity_note}."]
    elif prp_lvl == "good":
        rp_status, rp_val, rp_chips = "yes", "Polar-RP (T3 / PFP)", [pol_chip]
        rp_help += [f"Moderately polar metabolite: {prp_why}.", f"ESI: {ion.polarity_note}."]
    elif rp_lvl == "possible" or prp_lvl == "possible":
        rp_status, rp_val, rp_chips = "partial", "Weak RP retention", [pol_chip]
        rp_help += [f"Borderline RP retention ({rp_why if rp_lvl == 'possible' else prp_why}); HILIC may retain better.", f"ESI: {ion.polarity_note}."]
    else:
        rp_status, rp_val, rp_chips = "no", "Too polar for RP", []
        rp_help.append(f"Too polar for RP ({rp_why}); use HILIC LC-MS or CIL Metabolomics.")

    # ---- Tile 2: HILIC LC-MS (Metabolomics)
    hilic_help = []
    if not in_window:
        hilic_status, hilic_val, hilic_chips = "no", "Outside LC-MS window", []
        hilic_help.append(f"MW {f.mw:.1f} Da / no carbon: outside typical LC-MS metabolomics window (50–2000 Da).")
    elif lipid_only:
        hilic_status, hilic_val, hilic_chips = "no", "Lipidomics class", []
        hilic_help.append(f"{en.lipid_class_en(f)} backbone: use Lipidomics (class-based HILIC or RP lipidomics).")
    elif not esi_ok:
        hilic_status, hilic_val, hilic_chips = "no", "ESI response weak", []
        hilic_help.append(f"ESI+ {ion.pos.level}, ESI{ir.MINUS} {ion.neg.level}: weak ESI response; consider LC-APCI / APPI, CIL or GC-MS.")
    elif hilic_lvl == "good":
        hilic_status, hilic_val, hilic_chips = "yes", "Amide / ZIC-HILIC", [pol_chip]
        hilic_help += [f"Polar metabolite: {hilic_why}.", f"ESI: {ion.polarity_note}."]
    elif hilic_lvl == "possible":
        hilic_status, hilic_val, hilic_chips = "partial", "Moderate HILIC retention", [pol_chip]
        hilic_help += [f"{hilic_why}.", f"ESI: {ion.polarity_note}."]
    else:
        hilic_status, hilic_val, hilic_chips = "no", "Too lipophilic for HILIC", []
        hilic_help.append(f"{hilic_why}; use RP LC-MS instead.")

    # ---- Tile 3: Lipidomics (LC-MS) — strict canonical lipid backbone + ESI verification
    lipid_help = []
    if is_canonical_lipid:
        l_name = en.lipid_class_en(f)
        if esi_ok:
            lipid_status = "yes"
            lipid_val = l_name
            lipid_chips = ["RP"] + (["HILIC"] if hilic_lvl in ("good", "possible") else []) + [pol_chip]
            lipid_help = en.tile_reasons_en(clf_res)[0] + [f"ESI: {ion.polarity_note}."]
        else:
            lipid_status = "partial"
            lipid_val = f"{l_name} · weak ESI"
            lipid_chips = [apci.mode] if apci.status != "no" and apci.mode != "none" else []
            lipid_help = en.tile_reasons_en(clf_res)[0] + [
                f"ESI response is weak (ESI+ {ion.pos.level}, ESI{ir.MINUS} {ion.neg.level}): organic-phase lipid, but use LC-APCI / APPI or GC-MS instead of standard ESI."
            ]
    else:
        lipid_status, lipid_val, lipid_chips = "no", None, []
        if in_window and f.logp >= 3.0:
            lipid_help = [
                f"No canonical lipid backbone (logP {f.logp:.2f}, MW {f.mw:.1f} Da).",
                "Hydrophobic small molecule: partitions into organic extracts, but usually analyzed by RP LC-MS metabolomics or targeted methods rather than class-based lipidomics.",
            ]
        else:
            lipid_help = en.tile_reasons_en(clf_res)[0]

    # ---- Tile 4: CIL Metabolomics (retained at Tier 1)
    cil_help = [
        ("CIL rule: labelable via " + "; ".join(cil["channels"]) + ".")
        if cil["cil"] else "CIL rule: no amine, phenol, hydroxyl, carboxyl or carbonyl group."
    ]
    if cil["cil"]:
        if lipid_only:
            cil_status = "partial"
            cil_val = "Labelable (lipid)"
            cil_help.append("Canonical lipid: usually measured by lipidomics / APCI / GC rather than CIL metabolomics.")
        elif not esi_ok or hilic_lvl == "good":
            cil_status = "yes"
            cil_val = "High gain (polar / weak ESI)" if not esi_ok else "High gain (polar metabolite)"
            cil_help.append("CIL adds a hydrophobic ionizable tag: boosts RP retention and ESI+ sensitivity.")
        else:
            cil_status = "yes"
            cil_val = "Labelable"
        cil_chips = list(cil["short"])
    else:
        cil_status, cil_val, cil_chips = "no", None, []
        if lipid_only:
            cil_help.append("Canonical lipid: usually measured by lipidomics, not CIL.")

    # ---- Tile 5: LC-APCI / APPI
    apci_status = apci.status
    apci_val = apci.expected_ion if apci.status != "no" else "Not suited"
    apci_chips = [apci.mode] if apci.status != "no" and apci.mode != "none" else []
    apci_help = list(apci.reasons)

    # ---- Tile 6: GC-MS (EI)
    gc_status = {"yes": "yes", "after derivatization": "partial", "no": "no"}[gc["gc"]]
    gc_val = {"yes": "Volatile as is", "partial": "After derivatization"}.get(gc_status) or _cap(gc["volatility"])
    gc_help = [x.replace(" -> ", " → ") for x in gc["reasons"]]
    if gc_status == "yes" and "acid" in groups:
        gc_help.append("Free carboxylic acid: direct GC injection may tail or thermally degrade; TMS or FAME methylation is recommended.")
    if gc_status != "no" and gc["stability"] != "OK":
        gc_help.append(f"Thermal stability: {gc['stability']}.")
    gc_chips = [deriv.REAGENTS[gc_opt][0]] if gc_status == "partial" else []

    tiles = [
        bl.tile("RP LC-MS", rp_status, value=rp_val, chips=rp_chips, help=rp_help),
        bl.tile("HILIC LC-MS", hilic_status, value=hilic_val, chips=hilic_chips, help=hilic_help),
        bl.tile("Lipidomics", lipid_status, value=lipid_val, chips=lipid_chips, help=lipid_help),
        bl.tile("CIL Metabolomics", cil_status, value=cil_val, chips=cil_chips, help=cil_help),
        bl.tile("LC-APCI / APPI", apci_status, value=apci_val, chips=apci_chips, help=apci_help),
        bl.tile("GC-MS", gc_status, value=gc_val, chips=gc_chips, help=gc_help),
    ]

    # Omics label for Targeted Method
    metab_on = rp_status in ("yes", "partial") or hilic_status in ("yes", "partial")
    lipid_on = lipid_status in ("yes", "partial")
    omics = "lipidomics and metabolomics" if (lipid_on and metab_on) else ("lipidomics" if lipid_on else ("metabolomics" if metab_on else ""))

    # Best headline platform for Batch summary
    if lipid_status == "yes":
        best_platform = f"Lipidomics ({en.lipid_class_en(f)})"
    elif rp_status == "yes":
        best_platform = f"RP LC-MS ({rp_val})"
    elif hilic_status == "yes":
        best_platform = "HILIC LC-MS"
    elif apci_status == "yes":
        best_platform = f"LC-{apci.mode}"
    elif gc_status == "yes":
        best_platform = "GC-MS"
    elif rp_status == "partial":
        best_platform = "RP LC-MS (weak)"
    elif hilic_status == "partial":
        best_platform = "HILIC LC-MS (moderate)"
    elif gc_status == "partial":
        best_platform = f"GC-MS ({deriv.REAGENTS[gc_opt][0]})"
    elif cil_status == "yes":
        best_platform = f"CIL Metabolomics ({cil['short'][0]})"
    elif apci_status == "partial":
        best_platform = f"LC-{apci.mode}"
    else:
        best_platform = "None suitable"

    return PlatformAssessment(
        smiles=smiles, tiles=tiles, warnings=warnings, mol=mol, groups=groups, cil=cil, gc=gc, gc_option=gc_opt,
        apci=apci, ion=ion, sep=sep, clf_res=clf_res,
        rp_status=rp_status, hilic_status=hilic_status, lipid_status=lipid_status,
        cil_status=cil_status, apci_status=apci_status, gc_status=gc_status,
        omics=omics, best_platform=best_platform,
        extra={"rp_val": rp_val, "hilic_val": hilic_val, "lipid_val": lipid_val, "modes": modes},
    )
