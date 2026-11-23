"""Molecular fingerprints for the Properties & Groups page: PubChem CACTVS, MACCS, Klekota-Roth, ECFP4 (scikit-fingerprints)."""
import numpy as np
from rdkit import Chem

# (key, title, one-line meaning of a bit)
FINGERPRINTS = [  # shortest first
    ("maccs", "MACCS", "Bit meaning: MACCS key (166 keys; bit 0 is unused)."),
    ("pubchem", "PubChem CACTVS", "Bit meaning: PubChem substructure key."),
    ("ecfp", "Morgan/ECFP4", "Hashed circular environments (radius 2, 2048 bits); a bit has no fixed meaning."),
    ("klekota_roth", "Klekota-Roth", "Bit meaning: SMARTS of the substructure."),
]


def _make(key):
    from skfp.fingerprints import ECFPFingerprint, KlekotaRothFingerprint, MACCSFingerprint, PubChemFingerprint

    return {"pubchem": PubChemFingerprint, "maccs": MACCSFingerprint, "klekota_roth": KlekotaRothFingerprint,
            "ecfp": lambda: ECFPFingerprint(fp_size=2048, radius=2)}[key]()


def compute(smiles):
    """-> [{"key", "title", "note", "n_bits", "on": [(bit, meaning)], "bits": "0101…"}] for the 4 fingerprints, one per entry of FINGERPRINTS."""
    mol = Chem.MolFromSmiles(smiles)
    out = []
    for key, title, note in FINGERPRINTS:
        fp = _make(key)
        vec = np.asarray(fp.transform([mol]))[0]
        names = [str(n) for n in fp.get_feature_names_out()] if key != "ecfp" else None
        on = [(int(i), names[i] if names else "") for i in np.flatnonzero(vec)]
        out.append({"key": key, "title": title, "note": note, "n_bits": int(vec.size), "on": on,
                    "bits": "".join("1" if v else "0" for v in vec)})
    return out
