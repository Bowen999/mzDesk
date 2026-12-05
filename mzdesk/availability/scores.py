"""Local structure canonicalization and Layer 4 / NP-likeness scorers.

Provides:
- Tautomer canonicalization and exact / tautomer / flat InChIKey + InChIKey14 computation
- SCScore (1-5, lower = easier to synthesize; Coley et al. 2018)
- RDKit SA_Score (1-10, lower = easier to synthesize; Ertl & Schuffenhauer 2009)
- RDKit NP_Score (-5 to +5, higher = more natural-product-like; Ertl et al. 2008)
"""
from __future__ import annotations

import contextlib
import importlib.util
import io
import os
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Optional

from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import Descriptors, inchi as rd_inchi, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

from mzdesk.availability import scscore as sc_engine
from mzdesk.identity import resolve as resolver
from mzdesk.platform_fit.structure_prep import largest_fragment, parts_note


@dataclass
class LocalScores:
    smiles: str
    inchi: Optional[str]
    inchikey: Optional[str]
    inchikey14: Optional[str]
    tautomer_smiles: Optional[str]
    tautomer_inchikey: Optional[str]
    tautomer_inchikey14: Optional[str]
    flat_inchikey: Optional[str]
    formula: str
    mw: float
    exact_mass: float
    heavy_atoms: int
    n_fragments: int
    formal_charge: int
    scscore: Optional[float]
    sa_score: Optional[float]
    np_score: Optional[float]
    synth_label: str
    synth_score: int
    warnings: list[str] = field(default_factory=list)


@lru_cache(maxsize=1)
def _load_sascorer():
    path = os.path.join(RDConfig.RDContribDir, "SA_Score", "sascorer.py")
    if not os.path.isfile(path):
        return None
    try:
        spec = importlib.util.spec_from_file_location("_mzdesk_rdkit_sascorer", path)
        if spec is None or spec.loader is None:
            return None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    except Exception:
        return None


@lru_cache(maxsize=1)
def _load_npscorer():
    path = os.path.join(RDConfig.RDContribDir, "NP_Score", "npscorer.py")
    if not os.path.isfile(path):
        return None, None
    try:
        spec = importlib.util.spec_from_file_location("_mzdesk_rdkit_npscorer", path)
        if spec is None or spec.loader is None:
            return None, None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            fscore = mod.readNPModel()
        return mod, fscore
    except Exception:
        return None, None


def compute_sa_score(mol: Optional[Chem.Mol]) -> Optional[float]:
    """RDKit SA_Score in [1, 10] (lower = easier to synthesize), or None if unavailable."""
    if mol is None:
        return None
    mod = _load_sascorer()
    if mod is None:
        return None
    try:
        val = float(mod.calculateScore(mol))
        return val if val == val else None
    except Exception:
        return None


def compute_np_score(mol: Optional[Chem.Mol]) -> Optional[float]:
    """RDKit NP_Score in [-5, +5] (higher = more natural-product-like), or None if unavailable."""
    if mol is None:
        return None
    mod, fscore = _load_npscorer()
    if mod is None or fscore is None:
        return None
    try:
        val = float(mod.scoreMol(mol, fscore))
        return val if val == val else None
    except Exception:
        return None


def _mol_inchi_key(mol: Chem.Mol) -> tuple[Optional[str], Optional[str]]:
    RDLogger.DisableLog("rdApp.*")
    try:
        inchi = rd_inchi.MolToInchi(mol)
        ik = rd_inchi.InchiToInchiKey(inchi) if inchi else None
        return inchi or None, ik or None
    except Exception:
        return None, None
    finally:
        RDLogger.EnableLog("rdApp.*")


def _canonical_tautomer(mol: Chem.Mol) -> Optional[Chem.Mol]:
    RDLogger.DisableLog("rdApp.*")
    try:
        te = rdMolStandardize.TautomerEnumerator()
        te.SetMaxTautomers(200)
        te.SetMaxTransforms(200)
        return te.Canonicalize(mol)
    except Exception:
        return None
    finally:
        RDLogger.EnableLog("rdApp.*")


def classify_synthesis(sc: Optional[float], sa: Optional[float]) -> tuple[str, int]:
    """Map (SCScore 1-5, SA_Score 1-10) -> (interpretive label, 0-100 accessibility sub-score).

    Higher sub-score = easier to synthesize. Thresholds align cleanly with Tier 3/4/5 rules:
      - Easy:        SC <= 2.8 and SA <= 3.5
      - Moderate:    SC <= 3.8 and SA <= 5.0
      - Challenging: SC <= 4.3 and SA <= 6.5
      - Hard:        SC > 4.3 or SA > 6.5
    """
    if sc is None and sa is None:
        return "Unknown", 50

    sc_norm = max(0.0, min(100.0, (5.0 - sc) / 4.0 * 100.0)) if sc is not None else None
    sa_norm = max(0.0, min(100.0, (10.0 - sa) / 9.0 * 100.0)) if sa is not None else None
    if sc_norm is not None and sa_norm is not None:
        sub = int(round(0.6 * sc_norm + 0.4 * sa_norm))
    else:
        sub = int(round(sc_norm if sc_norm is not None else sa_norm))

    if (sc is None or sc <= 2.8) and (sa is None or sa <= 3.5):
        label = "Easy"
    elif (sc is None or sc <= 3.8) and (sa is None or sa <= 5.0):
        label = "Moderate"
    elif (sc is None or sc <= 4.3) and (sa is None or sa <= 6.5):
        label = "Challenging"
    else:
        label = "Hard"
    return label, sub


def compute_local_scores(smiles: str) -> LocalScores:
    """Canonicalize structure and compute local SCScore, SA_Score, NP_Score, and InChIKeys."""
    mol, repaired = resolver.parse_smiles((smiles or "").strip())
    if mol is None:
        raise ValueError("The SMILES could not be parsed.")

    warnings: list[str] = []
    if repaired:
        warnings.append(f"An aromatic N in the SMILES had no H ([nH]); read as {Chem.MolToSmiles(mol)}.")

    n_fragments = len(Chem.GetMolFrags(mol))
    if n_fragments > 1:
        work_mol, _ = largest_fragment(mol)
        warnings.append(parts_note(n_fragments))
    else:
        work_mol = mol

    canonical_smiles = Chem.MolToSmiles(work_mol, isomericSmiles=True)
    inchi, ik = _mol_inchi_key(work_mol)
    ik14 = ik.split("-")[0] if ik else None

    # Stereochemistry-stripped InChIKey for connectivity fallback
    flat_mol = Chem.Mol(work_mol)
    Chem.RemoveStereochemistry(flat_mol)
    _, flat_ik = _mol_inchi_key(flat_mol)

    # Tautomer-canonical form (handles keto/enol, lactam/lactim, heterocyclic NH tautomers)
    taut_mol = _canonical_tautomer(work_mol)
    if taut_mol is not None:
        taut_smiles = Chem.MolToSmiles(taut_mol, isomericSmiles=True)
        _, taut_ik = _mol_inchi_key(taut_mol)
    else:
        taut_smiles, taut_ik = canonical_smiles, ik
    taut_ik14 = taut_ik.split("-")[0] if taut_ik else ik14

    sc_val: Optional[float] = None
    try:
        sc_val = sc_engine.score_mol(work_mol)
    except sc_engine.SCScoreError as exc:
        warnings.append(f"SCScore unavailable: {exc}")

    sa_val = compute_sa_score(work_mol)
    if sa_val is None:
        warnings.append("RDKit SA_Score could not be computed for this structure.")

    np_val = compute_np_score(work_mol)
    synth_label, synth_score = classify_synthesis(sc_val, sa_val)

    return LocalScores(
        smiles=canonical_smiles,
        inchi=inchi,
        inchikey=ik,
        inchikey14=ik14,
        tautomer_smiles=taut_smiles,
        tautomer_inchikey=taut_ik,
        tautomer_inchikey14=taut_ik14,
        flat_inchikey=flat_ik,
        formula=rdMolDescriptors.CalcMolFormula(work_mol),
        mw=float(Descriptors.MolWt(work_mol)),
        exact_mass=float(rdMolDescriptors.CalcExactMolWt(work_mol)),
        heavy_atoms=int(work_mol.GetNumHeavyAtoms()),
        n_fragments=n_fragments,
        formal_charge=int(Chem.GetFormalCharge(work_mol)),
        scscore=sc_val,
        sa_score=sa_val,
        np_score=np_val,
        synth_label=synth_label,
        synth_score=synth_score,
        warnings=warnings,
    )
