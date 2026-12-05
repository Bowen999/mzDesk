"""Pure RDKit + NumPy implementation of Coley et al. (2018) SCScore (1024bool).

Reference:
    Coley, C. W., Rogers, L., Green, W. H., & Jensen, K. F. (2018).
    SCScore: Synthetic Complexity Learned from a Reaction Corpus.
    J. Chem. Inf. Model., 58(2), 252-261. https://doi.org/10.1021/acs.jcim.7b00622

Weights:
    Converted from official `full_reaxys_model_1024bool/model.ckpt-10654.as_numpy.json.gz`
    (https://github.com/connorcoley/scscore, MIT license) to float16 compressed NPZ.
    Max absolute difference vs float32 reference across benchmark compounds is < 0.0003.
"""
from __future__ import annotations

import math
import os
from functools import lru_cache
from pathlib import Path
from typing import Optional

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator

MODEL_NAME = "full_reaxys_model_1024bool"
CHECKPOINT = "model.ckpt-10654"
SOURCE_URL = "https://github.com/connorcoley/scscore/raw/master/models/full_reaxys_model_1024bool/model.ckpt-10654.as_numpy.json.gz"
SOURCE_SHA256 = "fa90bd552307b2efd05eb1e53033bc9eadadfd5bdca682e541040982af99536b"

FP_RADIUS = 2
FP_BITS = 1024
SCORE_SCALE = 5.0
WEIGHTS_FILE = Path(__file__).resolve().parent / "data" / "scscore_1024bool.npz"

_EXPECTED_SHAPES = (
    (1024, 300), (300,),
    (300, 300), (300,),
    (300, 300), (300,),
    (300, 300), (300,),
    (300, 300), (300,),
    (300, 1), (1,),
)


class SCScoreError(RuntimeError):
    """SCScore weights are missing or corrupt."""


def weights_path() -> Path:
    """Path to the SCScore NPZ weights file (overridable via MZDESK_SCSCORE_WEIGHTS)."""
    override = os.environ.get("MZDESK_SCSCORE_WEIGHTS")
    return Path(override) if override else WEIGHTS_FILE


@lru_cache(maxsize=2)
def _load_layers(path_str: str) -> tuple[tuple[np.ndarray, np.ndarray], ...]:
    path = Path(path_str)
    if not path.is_file():
        raise SCScoreError(f"SCScore weights not found at {path}.")
    try:
        with np.load(path) as z:
            arrs = [z[f"v{i}"].astype(np.float32) for i in range(len(_EXPECTED_SHAPES))]
        for arr, expected in zip(arrs, _EXPECTED_SHAPES):
            if arr.shape != expected:
                raise ValueError(f"unexpected tensor shape {arr.shape}, expected {expected}")
    except (KeyError, ValueError, OSError) as exc:
        raise SCScoreError(f"SCScore weights at {path} are unreadable ({exc!r}).") from None
    return tuple((arrs[i], arrs[i + 1]) for i in range(0, len(arrs), 2))


@lru_cache(maxsize=1)
def _morgan_generator():
    # Identical bit vector to AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=1024, useChirality=True)
    return rdFingerprintGenerator.GetMorganGenerator(radius=FP_RADIUS, fpSize=FP_BITS, includeChirality=True)


def morgan_fp(mol: Chem.Mol) -> np.ndarray:
    """Chiral 1024-bit radius-2 Morgan fingerprint as float32 vector."""
    return _morgan_generator().GetFingerprintAsNumPy(mol).astype(np.float32)


def score_mol(mol: Optional[Chem.Mol]) -> Optional[float]:
    """Compute SCScore in [1.0, 5.0] for an RDKit Mol (lower = easier to synthesize)."""
    if mol is None:
        return None
    fp = morgan_fp(mol)
    if float(fp.sum()) == 0.0:
        return None
    layers = _load_layers(str(weights_path()))
    x = fp
    last_idx = len(layers) - 1
    for idx, (W, b) in enumerate(layers):
        x = np.matmul(x, W) + b
        if idx != last_idx:
            x = np.maximum(x, 0.0)
    logit = float(np.asarray(x).reshape(-1)[0])
    logit = max(-60.0, min(60.0, logit))
    return 1.0 + (SCORE_SCALE - 1.0) / (1.0 + math.exp(-logit))


def score_smiles(smiles: str) -> Optional[float]:
    """Compute SCScore in [1.0, 5.0] from a SMILES string (None if unparseable)."""
    if not smiles:
        return None
    RDLogger.DisableLog("rdApp.*")
    try:
        mol = Chem.MolFromSmiles(smiles)
    finally:
        RDLogger.EnableLog("rdApp.*")
    return score_mol(mol)
