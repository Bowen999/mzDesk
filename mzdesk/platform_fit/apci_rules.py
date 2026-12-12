"""LC-APCI / APPI suitability rules (pure RDKit + rule heuristics, no ML model).

Fills the gap for non-polar / weakly polar compounds that ionize poorly in ESI and are either
too heavy for GC-MS or would otherwise need derivatization (free sterols, steryl esters, TG/DG,
fat-soluble vitamins, carotenoids, quinones, PAHs, polyhalogenated organics).
"""
from __future__ import annotations

from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

from mzdesk.platform_fit import derivatization as deriv
from mzdesk.platform_fit import lipid_metabolite_classifier as clf
from mzdesk.platform_fit import pka_engine as pe


@dataclass(frozen=True)
class Thresholds:
    mw_min: float = 80.0
    mw_max: float = 1200.0
    max_hbd: int = 4                    # >= 5 H-bond donors (sugars, polyols) char in an APCI vaporizer
    good_logp: float = 2.0
    good_tpsa: float = 85.0
    possible_logp: float = 0.5
    possible_tpsa: float = 115.0
    possible_max_mw: float = 800.0
    thermal_warn_mw: float = 500.0
    thermal_warn_hbd: int = 3
    min_halogens_ec: int = 2            # electron-capture APCI- for polyhalogenated organics
    min_polyene_cc: int = 3             # conjugated/polyene hydrocarbons suitable for APPI


TH = Thresholds()

_NITRO_AROM = Chem.MolFromSmarts("[c][$([NX3+](=O)[O-]),$([NX3](=O)=O)]")
_QUINONE = Chem.MolFromSmarts("[#6;R]1(=O)[#6]=,:[#6][#6;R](=O)[#6]=,:[#6]1")
_ACID_OR_PHENOL = Chem.MolFromSmarts("[$([OX2H1][CX3]=O),$([OX2H1]c)]")
_PHOSPHATE_OH = Chem.MolFromSmarts("[PX4](=[OX1,SX1])[OX2H1,OX1-]")
_SULFATE_OH = Chem.MolFromSmarts("S(=O)(=O)[OX2H1,OX1-]")
_STERYL_OH = Chem.MolFromSmarts("[OX2H1][CX4;R]")
_CC_DOUBLE = Chem.MolFromSmarts("[CX3]=[CX3]")


@dataclass(frozen=True)
class ApciAssessment:
    status: str                  # "yes" | "partial" | "no"
    level: str                   # "good" | "possible" | "poor"
    mode: str                    # "APCI+" | "APCI−" | "APCI±" | "APPI" | "none"
    expected_ion: str            # e.g. "[M+H]+", "[M+H-H2O]+", "[M]+•", "[M-H]-"
    thermal_note: str = ""
    reasons: list = field(default_factory=list)
    warnings: list = field(default_factory=list)


def assess(smiles: str, th: Thresholds = TH) -> ApciAssessment:
    """Assess LC-APCI / APPI suitability from a SMILES string."""
    prep = pe.prepare(smiles)
    mol = prep.mol
    mw = float(Descriptors.MolWt(mol))
    logp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    n_c = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 6)
    n_het = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() in (7, 8, 15, 16))
    n_hal = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() in (9, 17, 35, 53))
    aromatic = any(a.GetIsAromatic() for a in mol.GetAtoms())
    n_cc = len(mol.GetSubstructMatches(_CC_DOUBLE))
    n_gly, _ = clf.detect_glycosyl(mol)
    feats = clf.extract_features(Chem.MolToSmiles(mol))
    thermal = (
        "Check thermal stability at the APCI vaporizer temperature (300–450 °C)."
        if (mw >= th.thermal_warn_mw or hbd >= th.thermal_warn_hbd) else ""
    )

    # ---- hard disqualifiers
    if n_c == 0:
        return ApciAssessment("no", "poor", "none", "", reasons=["No carbon atoms: inorganic compounds are not analyzed by APCI / APPI."])
    if prep.permanent or prep.fixed_charge != 0:
        return ApciAssessment("no", "poor", "none", "", reasons=["Permanent ionic charge: cannot vaporize intact in an APCI heater (use ESI)."])
    labile = []
    if mol.HasSubstructMatch(_PHOSPHATE_OH):
        labile.append("free phosphate / phosphonate")
    if mol.HasSubstructMatch(_SULFATE_OH):
        labile.append("sulfate / sulfonate")
    if n_gly >= 2:
        labile.append(f"{n_gly} glycosidic sugar rings")
    if hbd > th.max_hbd:
        labile.append(f"{hbd} H-bond donors (high risk of thermal charring)")
    if labile:
        return ApciAssessment("no", "poor", "none", "", reasons=[f"Thermally labile / ionic ({', '.join(labile)}): not suited for APCI / APPI (use ESI)."])
    if mw < th.mw_min or mw > th.mw_max:
        return ApciAssessment("no", "poor", "none", "", reasons=[f"MW {mw:.0f} Da is outside the typical APCI / APPI window ({th.mw_min:g}–{th.mw_max:g} Da)."])

    # ---- pure hydrocarbons (no O / N / P / S) -> APPI
    if n_het == 0 and n_hal == 0:
        if aromatic or n_cc >= th.min_polyene_cc:
            return ApciAssessment(
                "yes", "good", "APPI", "[M]+•", thermal,
                reasons=[f"Non-polar aromatic / polyene hydrocarbon (logP {logp:.1f}, no heteroatoms): APPI with dopant (toluene / acetone) ionizes via photoionization."],
            )
        return ApciAssessment(
            "partial", "possible", "APPI", "[M−H]+ / [M]+•", thermal,
            reasons=[f"Saturated hydrocarbon (logP {logp:.1f}): poor ESI and weak APCI; dopant-assisted APPI or GC-EI is preferred."],
        )

    # ---- electron-capture / negative APCI triggers
    ec_reasons = []
    if mol.HasSubstructMatch(_NITRO_AROM):
        ec_reasons.append("nitroaromatic group (electron capture)")
    if mol.HasSubstructMatch(_QUINONE):
        ec_reasons.append("quinone (electron capture)")
    if n_hal >= th.min_halogens_ec and logp >= 1.5:
        ec_reasons.append(f"{n_hal} halogen atoms (electron capture)")
    has_acid_phenol = mol.HasSubstructMatch(_ACID_OR_PHENOL)

    # ---- classic lipophilic APCI+ targets (sterols, neutral glycerolipids, fat-soluble vitamins, low-TPSA neutral organics)
    is_sterol = feats.valid and feats.lipid_class == "sterol lipid" and logp >= 2.5
    is_neutral_lipid = feats.valid and feats.lipid_class in ("glycerolipid", "prenol lipid", "hydrocarbon/fatty alcohol")
    lipophilic = logp >= th.good_logp and tpsa <= th.good_tpsa

    pos_good = is_sterol or is_neutral_lipid or (lipophilic and (n_het > 0 or aromatic))
    neg_good = bool(ec_reasons) or (lipophilic and has_acid_phenol)

    if pos_good or neg_good:
        if pos_good and neg_good:
            mode = "APCI±"
            ion = "[M+H]+ / [M−H]−" if has_acid_phenol else "[M+H]+ / [M]−•"
        elif neg_good:
            mode = "APCI−"
            ion = "[M]−•" if ec_reasons and not has_acid_phenol else "[M−H]−"
        else:
            mode = "APCI+"
            if is_sterol and mol.HasSubstructMatch(_STERYL_OH) and not mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3]=O")):
                ion = "[M+H−H2O]+"
            elif is_neutral_lipid and feats.lipid_class == "glycerolipid":
                ion = "[M+H]+ / [M+H−RCOOH]+"
            else:
                ion = "[M+H]+"
        reasons = []
        if is_sterol:
            reasons.append(f"Lipophilic sterol (logP {logp:.1f}, TPSA {tpsa:.0f} Å²): strong APCI+ response (often via [M+H−H2O]+ for free 3β-OH sterols).")
        elif is_neutral_lipid:
            reasons.append(f"Neutral lipophilic {feats.lipid_class} (logP {logp:.1f}): vaporizes cleanly in APCI+ with low matrix suppression.")
        if ec_reasons:
            reasons.append(f"High electron affinity ({', '.join(ec_reasons)}): strong APCI− response.")
        if not reasons:
            reasons.append(f"Weakly polar / lipophilic organic (logP {logp:.1f}, TPSA {tpsa:.0f} Å², MW {mw:.0f}): good LC-APCI candidate with lower matrix effects than ESI.")
        if thermal:
            reasons.append(thermal)
        return ApciAssessment("yes", "good", mode, ion, thermal, reasons=reasons)

    # ---- moderate polarity: viable APCI alternative
    if logp >= th.possible_logp and tpsa <= th.possible_tpsa and mw <= th.possible_max_mw and hbd <= 3:
        mode = "APCI−" if (has_acid_phenol and n_het <= 3 and not any(a.GetAtomicNum() == 7 for a in mol.GetAtoms())) else "APCI+"
        ion = "[M−H]−" if mode == "APCI−" else "[M+H]+"
        reasons = [f"Moderately polar small molecule (logP {logp:.1f}, TPSA {tpsa:.0f} Å²): APCI is a viable low-matrix-effect alternative to ESI."]
        if thermal:
            reasons.append(thermal)
        return ApciAssessment("partial", "possible", mode, ion, thermal, reasons=reasons)

    return ApciAssessment(
        "no", "poor", "none", "",
        reasons=[f"Too polar / hydrophilic for APCI vaporization (logP {logp:.1f}, TPSA {tpsa:.0f} Å², {hbd} H-bond donors): use ESI."],
    )
