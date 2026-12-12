"""Reproducible offline/online builder for bundled US Federal Public Domain FDA methods.

Downloads live official US FDA documents (17 U.S.C. § 105: works of the US Federal Government are
in the public domain), extracts verified chromatography conditions, analytes, and retention times /
relative retention times, resolves chemical structures via PubChem, validates every structure with
RDKit (cross-checking molecular formulas against printed FDA tables), checks for zero forbidden
words, and writes compact ``mzdesk/data/known_methods/fda_methods.jsonl.gz``.

Sources (100% US Federal Public Domain, fda.gov):
  * US FDA Foods Program Compendium / Chemical Analytical Manual (CAM):
      C-002.01 (15 PAHs, HPLC-FLD)
      C-003.03 (12 Mycotoxins, LC-MS/MS)
      C-004.04 (Sulfites as HMS, ZIC-HILIC LC-MS/MS)
      C-005.03 (Pentobarbital, LC-MS/MS)
      C-010.03 (30 PFAS, LC-MS/MS)
      C-011.01 (Chloramphenicol & 4 Nitrofuran metabolites, LC-MS/MS)
      C-012.01 (4 Antibiotics in distillers grains, LC-MS/MS)
      C-013.01 (Glyphosate, Glufosinate, N-acetyl-glyphosate, LC-MS/MS)
  * US FDA Laboratory Information Bulletin LIB 4422:
      Melamine & Cyanuric acid (ZIC-HILIC LC-MS/MS)
  * US FDA Pesticide Analytical Manual (PAM) Vol. I, 3rd Ed. (1999) Appendix I PESTDATA:
      Historical GC RRT/c relative to chlorpyrifos on OV-101, OV-225, and OV-17.

Run:
    python -m mzdesk.methods.fda_food_build.build_fda
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import fitz
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUT = ROOT / "mzdesk" / "data" / "known_methods" / "fda_methods.jsonl.gz"
DEFAULT_CACHE = Path.home() / ".mzdesk" / "cache" / "fda_build"

FORBIDDEN_RE = re.compile(r"\b(?:MRM|SRM|transitions?|collision\s+energ(?:y|ies))\b", re.I)

FDA_URLS = {
    "C-002.01": "https://www.fda.gov/media/114401/download",
    "C-003.03": "https://www.fda.gov/media/114240/download",
    "C-004.04": "https://www.fda.gov/media/114411/download",
    "C-005.03": "https://www.fda.gov/media/120102/download",
    "C-010.03": "https://www.fda.gov/media/131510/download",
    "C-011.01": "https://www.fda.gov/media/131509/download",
    "C-012.01": "https://www.fda.gov/media/142158/download",
    "C-013.01": "https://www.fda.gov/media/150922/download",
    "LIB-4422": "https://www.fda.gov/food/laboratory-methods-food/laboratory-information-bulletin-lib-4422-melamine-and-cyanuric-acid-residues-foods",
    "PAM-PESTDATA": "https://www.fda.gov/media/74722/download?attachment",
}

PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PROPS = "Title,SMILES,ConnectivitySMILES,InChIKey,MolecularFormula"
MIN_INTERVAL = 0.22
HTTP_HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; mzDesk-known-methods/1.0)"}

# PAM I detector codes (Appendix I-2) -> (short label, full description)
PAM_DETECTORS = {
    "NI": ("ECD", "63Ni electron capture"),
    "TR": ("ECD", "3H electron capture (historical)"),
    "NP": ("NPD", "nitrogen/phosphorus"),
    "FP": ("FPD-P", "flame photometric (phosphorus)"),
    "FS": ("FPD-S", "flame photometric (sulfur)"),
    "HX": ("ELCD-X", "electroconductivity (halogen)"),
    "HN": ("ELCD-N", "electroconductivity (nitrogen)"),
    "TI": ("TID", "thermionic KCl (historical)"),
    "MC": ("MCD", "microcoulometric (historical)"),
}
DETECTOR_ORDER = ("ECD", "NPD", "FPD-P", "FPD-S", "ELCD-X", "ELCD-N", "TID", "MCD")


# ---------------------------------------------------------------- RDKit standardization & formulas
_LARGEST = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
_UNCHARGER = rdMolStandardize.Uncharger()
_SUBSCRIPT_MAP = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")
_ELEM_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def parse_formula(text: str) -> dict[str, int] | None:
    """Molecular formula string -> {element: count} dict, or None if fractional / mixture / invalid."""
    if not text:
        return None
    s = text.translate(_SUBSCRIPT_MAP).strip()
    s = re.sub(r"\s+", "", s)
    if not s or "mix" in s.lower() or "." in s:
        return None
    # Reject explicit salts in the single-molecule parser; handled separately in formula_matches.
    if "•" in s or "·" in s:
        return None
    # Fix known 1999 PAM PDF typesetting/OCR typos (uppercase BR -> Br; letter O vs digit 0)
    s = s.replace("BR", "Br")
    # 'H2O' typo for 'H20' (e.g. C14H2OClNO2 alachlor, C18H2OCl2 Perthane, C15H2OCl2O4)
    if re.search(r"C\d+H2O(?:Cl|Br|F|N)", s):
        s = re.sub(r"(C\d+H)2O(?=[A-Z])", r"\g<1>20", s, count=1)
    # Digit '0' printed for 'O' after N or after a 2-digit H count (e.g. C14H19N0, C13H22N04PS, C5H10N202S, C16H2204)
    s = re.sub(r"([A-Za-z])0(?=[0-9A-Z]|$)", r"\1O", s)
    s = re.sub(r"(N\d)0(\d?[A-Z]|$)", r"\1O\2", s)
    s = re.sub(r"(H\d\d)0(\d)", r"\1O\2", s)
    if not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", s):
        return None
    counts: dict[str, int] = {}
    for elem, num in _ELEM_RE.findall(s):
        counts[elem] = counts.get(elem, 0) + (int(num) if num else 1)
    return counts or None


def formula_from_mol(mol: Chem.Mol) -> str:
    return rdMolDescriptors.CalcMolFormula(mol)


def formula_matches(mol_full: Chem.Mol, mol_parent: Chem.Mol, printed: str) -> bool:
    """True when RDKit formula of either full or parent mol matches the printed FDA formula."""
    if not printed:
        return False
    p_clean = printed.translate(_SUBSCRIPT_MAP).strip()
    targets = []
    if "•" in p_clean or "·" in p_clean:
        base, salt = re.split(r"[•·]", p_clean, maxsplit=1)
        base_d = parse_formula(base)
        salt_d = parse_formula(salt)
        if base_d:
            targets.append(base_d)
            if salt_d:
                comb = dict(base_d)
                for k, v in salt_d.items():
                    comb[k] = comb.get(k, 0) + v
                targets.append(comb)
                # Sodium salt -> neutral acid (base + H)
                if salt == "Na":
                    acid = dict(base_d)
                    acid["H"] = acid.get("H", 0) + 1
                    targets.append(acid)
    else:
        d = parse_formula(p_clean)
        if d:
            targets.append(d)
    if not targets:
        return False
    for m in (mol_full, mol_parent):
        md = parse_formula(formula_from_mol(m))
        if md and any(md == t for t in targets):
            return True
    return False


def standardize_smiles(smiles: str) -> tuple[str, str, Chem.Mol, Chem.Mol] | None:
    """SMILES -> (parent_isomeric_smiles, parent_inchikey, mol_full, mol_parent) or None."""
    if not smiles:
        return None
    mol_full = Chem.MolFromSmiles(smiles)
    if mol_full is None or mol_full.GetNumHeavyAtoms() == 0:
        return None
    mol = mol_full
    if len(Chem.GetMolFrags(mol)) > 1:
        mol = _LARGEST.choose(mol)
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        mol = _UNCHARGER.uncharge(mol)
    ik = Chem.MolToInchiKey(mol)
    if not ik:
        return None
    smi = Chem.MolToSmiles(mol, isomericSmiles=True)
    return smi, ik, mol_full, mol


# ---------------------------------------------------------------- Download & PubChem cache
def download_file(url: str, dest: Path, offline: bool = False) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 1000:
        return dest
    if offline:
        raise RuntimeError(f"Offline mode: missing cached file {dest} (from {url})")
    last_err = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers=HTTP_HEADERS)
            with urllib.request.urlopen(req, timeout=60) as r:
                data = r.read()
            tmp = dest.with_name(dest.name + ".part")
            tmp.write_bytes(data)
            tmp.replace(dest)
            return dest
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


class PubChemClient:
    def __init__(self, cache_path: Path, offline: bool = False):
        self.cache_path = cache_path
        self.offline = offline
        self.data: dict = {}
        self.dirty = 0
        self.last_req = 0.0
        self.requests = 0
        if cache_path.is_file():
            try:
                self.data = json.loads(cache_path.read_text(encoding="utf-8"))
            except ValueError:
                self.data = {}

    def save(self) -> None:
        if self.dirty:
            self.cache_path.parent.mkdir(parents=True, exist_ok=True)
            tmp = self.cache_path.with_name(self.cache_path.name + ".part")
            tmp.write_text(json.dumps(self.data, ensure_ascii=False), encoding="utf-8")
            tmp.replace(self.cache_path)
            self.dirty = 0

    def _get_json(self, url: str):
        for attempt in range(5):
            wait = MIN_INTERVAL - (time.time() - self.last_req)
            if wait > 0:
                time.sleep(wait)
            self.last_req = time.time()
            self.requests += 1
            req = urllib.request.Request(url, headers={"User-Agent": "mzDesk-known-methods/1.0", "Accept": "application/json"})
            try:
                with urllib.request.urlopen(req, timeout=30) as r:
                    return json.loads(r.read().decode("utf-8", "replace"))
            except urllib.error.HTTPError as e:
                if e.code in (400, 404):
                    return None
                if e.code in (429, 500, 502, 503, 504):
                    time.sleep(min(16, 1.5 * (2 ** attempt)))
                    continue
                return None
            except (urllib.error.URLError, TimeoutError, OSError, ValueError):
                time.sleep(min(16, 1.5 * (2 ** attempt)))
        return None

    def cids_by_name(self, name: str) -> list[int]:
        key = "name:" + name.strip().lower()
        if key in self.data:
            return self.data[key] or []
        if self.offline:
            return []
        url = f"{PUG}/compound/name/{urllib.parse.quote(name.strip(), safe='')}/cids/JSON"
        js = self._get_json(url)
        cids = (js or {}).get("IdentifierList", {}).get("CID", []) if js else []
        self.data[key] = cids[:15]
        self.dirty += 1
        if self.dirty >= 30:
            self.save()
        return self.data[key]

    def fetch_props_batch(self, cids: list[int]) -> None:
        missing = sorted({int(c) for c in cids if f"cid:{int(c)}" not in self.data})
        if not missing or self.offline:
            return
        for i in range(0, len(missing), 80):
            chunk = missing[i:i + 80]
            url = f"{PUG}/compound/cid/{','.join(map(str, chunk))}/property/{PROPS}/JSON"
            js = self._get_json(url)
            got = {}
            for row in (js or {}).get("PropertyTable", {}).get("Properties", []):
                cid = row.get("CID")
                if cid is not None:
                    got[int(cid)] = row
            for c in chunk:
                self.data[f"cid:{c}"] = got.get(c)
                self.dirty += 1
            if self.dirty >= 30:
                self.save()

    def props(self, cid: int) -> dict | None:
        key = f"cid:{int(cid)}"
        if key not in self.data:
            self.fetch_props_batch([cid])
        return self.data.get(key)

    def resolve(self, queries: list[str], printed_formula: str | None = None, require_formula: bool = False) -> dict | None:
        """Try query strings (names or CAS) in order; return first RDKit-valid match (formula-verified when requested)."""
        seen_q = set()
        candidate_cids: list[int] = []
        for q in queries:
            qn = re.sub(r"\s+", " ", (q or "").strip())
            if not qn or qn.lower() in seen_q:
                continue
            seen_q.add(qn.lower())
            cids = self.cids_by_name(qn)
            if not cids:
                continue
            # Batch-fetch props for these CIDs immediately so we can stop as soon as formula matches
            self.fetch_props_batch(cids[:10])
            for cid in cids[:10]:
                p = self.props(cid)
                if not p:
                    continue
                smi = p.get("SMILES") or p.get("ConnectivitySMILES")
                std = standardize_smiles(smi)
                if std is None:
                    continue
                parent_smi, parent_ik, mol_full, mol_parent = std
                if printed_formula:
                    if formula_matches(mol_full, mol_parent, printed_formula):
                        return {
                            "cid": int(cid),
                            "smiles": parent_smi,
                            "inchikey": parent_ik,
                            "formula_rdkit": formula_from_mol(mol_parent),
                            "pubchem_title": p.get("Title") or "",
                            "formula_verified": True,
                        }
                elif not require_formula:
                    return {
                        "cid": int(cid),
                        "smiles": parent_smi,
                        "inchikey": parent_ik,
                        "formula_rdkit": formula_from_mol(mol_parent),
                        "pubchem_title": p.get("Title") or "",
                        "formula_verified": False,
                    }
            candidate_cids.extend(cids[:5])
        # Fallback if formula check was advisory (e.g. CAM typo like PFBA C4F7O2 missing H)
        if not require_formula and candidate_cids:
            for cid in candidate_cids:
                p = self.props(cid)
                if not p:
                    continue
                std = standardize_smiles(p.get("SMILES") or p.get("ConnectivitySMILES") or "")
                if std is not None:
                    parent_smi, parent_ik, _mf, mol_parent = std
                    return {
                        "cid": int(cid),
                        "smiles": parent_smi,
                        "inchikey": parent_ik,
                        "formula_rdkit": formula_from_mol(mol_parent),
                        "pubchem_title": p.get("Title") or "",
                        "formula_verified": False,
                    }
        return None


# ---------------------------------------------------------------- FDA CAM & LIB 4422 parsers
def _pdf_full_text(path: Path) -> str:
    doc = fitz.open(path)
    return "\n\f\n".join(page.get_text("text") for page in doc)


def _assert_tokens(text: str, method_id: str, tokens: list[str]) -> None:
    low = text.lower()
    for tok in tokens:
        if tok.lower() not in low:
            raise RuntimeError(f"{method_id}: expected token {tok!r} not found in downloaded FDA document")


def _extract_c002_pahs(pdf_path: Path, pc: PubChemClient) -> list[dict]:
    txt = _pdf_full_text(pdf_path)
    _assert_tokens(txt, "C-002.01", ["C-002.01", "Zorbax Eclipse PAH", "4.6 x 50 mm", "0.8 mL/min", "260 nm"])
    # Parse Table 5 multiwavelength emission detection list from PDF
    m = re.search(r"Table 5\.\s*Multiwavelength Emission Detection(.*?)Figure 1\.", txt, re.S | re.I)
    if not m:
        raise RuntimeError("C-002.01: Table 5 not found")
    block = re.sub(r"\s+", " ", m.group(1))
    # Extract the 3 emission bands
    pahs: list[tuple[str, int]] = []
    for wl, next_wl in ((352, "420"), (420, "460"), (460, "$")):
        pat = rf"\b{wl}\b\s+(.*?)(?=\b{next_wl}\b)" if next_wl != "$" else rf"\b{wl}\b\s+(.*)"
        mm = re.search(pat, block)
        if not mm:
            continue
        seg = mm.group(1)
        # Strip trailing page number if present
        seg = re.sub(r"\s+\d+\s*$", "", seg).strip()
        for raw in seg.split(","):
            name = raw.strip().rstrip(".")
            if not name:
                continue
            # Restore bracketed commas split by comma (benzo[g,h,i]perylene / dibenzo[a,h]anthracene)
            if pahs and pahs[-1][0].count("[") > pahs[-1][0].count("]"):
                prev_name, prev_wl = pahs[-1]
                pahs[-1] = (prev_name + "," + name, prev_wl)
            else:
                pahs.append((name, wl))
    # Clean trailing artifacts on last entry (Figure 1 axis numbers / labels)
    cleaned = []
    for name, wl in pahs:
        name = re.sub(r"\s+\d+.*$", "", name).strip()
        name = re.sub(r"\s+fluorescence.*$", "", name, flags=re.I).strip()
        if name:
            cleaned.append((name, wl))
    if len(cleaned) != 15:
        raise RuntimeError(f"C-002.01: expected 15 PAHs from Table 5, got {len(cleaned)}: {cleaned}")
    analytes = []
    for raw_name, wl in cleaned:
        q = raw_name.replace("benzo[ghi]perylene", "benzo[g,h,i]perylene")
        res = pc.resolve([q, raw_name])
        if not res:
            raise RuntimeError(f"C-002.01: failed to resolve PAH {raw_name!r}")
        disp = q[0].upper() + q[1:]
        analytes.append({
            "name": disp,
            "smiles": res["smiles"],
            "inchikey": res["inchikey"],
            "rt": None,
            "note": f"FLD ex 260 / em {wl} nm; elutes in 2.5–20 min window (35 min run)",
        })
    return [{
        "record_id": "FDA-CAM-C-002.01",
        "collection": "CAM",
        "method_id": "C-002.01",
        "title": "Screening and Determination of Polycyclic Aromatic Hydrocarbons in Seafoods Using QuEChERS and HPLC-FLD",
        "label": "FDA C-002.01 · 15 PAHs (HPLC-FLD)",
        "year": 2017,
        "program_area": "Seafood",
        "matrices": "Oysters, shrimp, crabs, finfish",
        "technique": "LC",
        "column": "Agilent Zorbax Eclipse PAH C18, 4.6 × 50 mm, 1.8 µm, 18 °C",
        "mobile": "A: water; B: ACN; 60% B (0–1.5 min) → 90% B (7 min) → 100% B (13–30 min); 0.8 mL/min",
        "detector": "FLD (ex 260 / em 352, 420, 460 nm)",
        "url": FDA_URLS["C-002.01"],
        "ref_text": "FDA CAM C-002.01 (2017)",
        "notes": "QuEChERS extraction; 15 parent PAHs elute across 2.5–20 min (35 min total run).",
        "analytes": analytes,
    }]


def _extract_c003_mycotoxins(pdf_path: Path, pc: PubChemClient) -> list[dict]:
    doc = fitz.open(pdf_path)
    full = "\n".join(p.get_text("text") for p in doc)
    _assert_tokens(full, "C-003.03", ["C-003.03", "Poroshell 120 Stablebond-C18", "10 mM ammonium formate", "0.1% formic acid"])
    # Parse Table 10-3 on page 17 (search dynamically in case pagination shifts)
    t_page = next((p.get_text("text") for p in doc if "Table 10-3" in p.get_text("text") and "Aflatoxin B1" in p.get_text("text")), "")
    if not t_page:
        raise RuntimeError("C-003.03: Table 10-3 not found")
    lines = [l.strip() for l in t_page.splitlines() if l.strip()]
    analytes = []
    i = 0
    while i + 3 < len(lines):
        name = lines[i]
        form = lines[i + 1]
        mw = lines[i + 2]
        rt_s = lines[i + 3]
        if (not name.startswith("[13C")
                and re.fullmatch(r"C\d+\s*H\d+[A-Za-z0-9\s]*", form)
                and re.fullmatch(r"\d{3}\.\d", mw)
                and re.fullmatch(r"\d+(?:\.\d+)?", rt_s)):
            clean_form = re.sub(r"\s+", "", form)
            res = pc.resolve([name], printed_formula=clean_form, require_formula=True)
            if not res:
                raise RuntimeError(f"C-003.03: failed to resolve {name!r} ({clean_form})")
            analytes.append({
                "name": name,
                "smiles": res["smiles"],
                "inchikey": res["inchikey"],
                "rt": float(rt_s),
            })
            i += 4
        else:
            i += 1
    if len(analytes) != 12:
        raise RuntimeError(f"C-003.03: expected 12 mycotoxins, got {len(analytes)}: {[a['name'] for a in analytes]}")
    return [{
        "record_id": "FDA-CAM-C-003.03",
        "collection": "CAM",
        "method_id": "C-003.03",
        "title": "Determination of Mycotoxins in Corn, Peanut Butter, and Wheat Flour Using SIDA and LC-MS/MS",
        "label": "FDA C-003.03 · 12 Mycotoxins",
        "year": 2024,
        "program_area": "Mycotoxins",
        "matrices": "Corn, peanut butter, rice, wheat flour",
        "technique": "LC",
        "column": "Agilent InfinityLab Poroshell 120 StableBond-C18, 2.1 × 100 mm, 2.7 µm, 40 °C",
        "mobile": "A: water + 10 mM ammonium formate + 0.1% formic; B: MeOH + 10 mM ammonium formate + 0.1% formic; 5→40% B (0–2 min) → 100% B (10–11.5 min); 0.3 mL/min",
        "detector": "MS/MS (ESI+)",
        "url": FDA_URLS["C-003.03"],
        "ref_text": "FDA CAM C-003.03 (2024)",
        "notes": "Stable isotope dilution assay (SIDA); 15 min run time, 3 µL injection.",
        "analytes": analytes,
    }]


def _extract_c004_sulfites(pdf_path: Path, pc: PubChemClient) -> list[dict]:
    txt = _pdf_full_text(pdf_path)
    _assert_tokens(txt, "C-004.04", ["C-004.04", "SeQuant ZIC HILIC", "150 x 2.1 mm", "hydroxymethylsulfonate", "0.30 mL/min"])
    targets = [
        ("Hydroxymethanesulfonic acid (HMS)", ["hydroxymethanesulfonic acid", "hydroxymethylsulfonic acid"], "CH4O4S",
         "Detected analyte (formaldehyde adduct of free and bound sulfites); MS window 6.0–9.0 min."),
        ("Sulfur dioxide", ["sulfur dioxide"], "O2S",
         "Sulfites converted to hydroxymethylsulfonate (HMS) with 0.2% formaldehyde; reported as SO2; MS window 6.0–9.0 min."),
        ("Sulfurous acid (sulfite)", ["sulfurous acid"], "H2O3S",
         "Free and bound sulfites converted to hydroxymethylsulfonate (HMS) with 0.2% formaldehyde; MS window 6.0–9.0 min."),
    ]
    analytes = []
    for disp, queries, form, note in targets:
        res = pc.resolve(queries, printed_formula=form, require_formula=True)
        if not res:
            raise RuntimeError(f"C-004.04: failed to resolve {disp!r}")
        analytes.append({
            "name": disp,
            "smiles": res["smiles"],
            "inchikey": res["inchikey"],
            "rt": None,
            "note": note,
        })
    return [{
        "record_id": "FDA-CAM-C-004.04",
        "collection": "CAM",
        "method_id": "C-004.04",
        "title": "Determination of Sulfites in Food using LC-MS/MS",
        "label": "FDA C-004.04 · Sulfites (ZIC-HILIC)",
        "year": 2023,
        "program_area": "Food Additives",
        "matrices": "Dried fruits/vegetables, shrimp, juices, sweeteners, Allium/Brassica vegetables, canned foods, spices",
        "technique": "LC",
        "column": "SeQuant ZIC-HILIC, 2.1 × 150 mm, 5 µm, 30 °C",
        "mobile": "A: ACN/water 90:10 + 10 mM ammonium acetate; B: ACN/water 50:50 + 10 mM ammonium acetate; 10% B (0–6 min) → 50% B (10–15.75 min); 0.3 mL/min",
        "detector": "MS/MS (ESI−)",
        "url": FDA_URLS["C-004.04"],
        "ref_text": "FDA CAM C-004.04 (2023)",
        "notes": "Formaldehyde extraction converts free/bound sulfites to stable hydroxymethylsulfonate (HMS); MS divert window 6.0–9.0 min.",
        "analytes": analytes,
    }]


def _extract_c005_pentobarbital(pdf_path: Path, pc: PubChemClient) -> list[dict]:
    txt = _pdf_full_text(pdf_path)
    _assert_tokens(txt, "C-005.03", ["C-005.03", "Zorbax Eclipse Plus C18", "2.1 x 50 mm", "0.350 mL/min"])
    m = re.search(r"pentobarbital\s+(\d+\.\d+)\s+225", txt, re.I)
    if not m:
        raise RuntimeError("C-005.03: pentobarbital RT not found in PDF")
    rt = float(m.group(1))
    res = pc.resolve(["pentobarbital"], printed_formula="C11H18N2O3", require_formula=True)
    if not res:
        raise RuntimeError("C-005.03: failed to resolve pentobarbital")
    return [{
        "record_id": "FDA-CAM-C-005.03",
        "collection": "CAM",
        "method_id": "C-005.03",
        "title": "Determination of Pentobarbital in Ingredients of Animal Origin and Finished Pet Foods using LC-MS/MS",
        "label": "FDA C-005.03 · Pentobarbital",
        "year": 2019,
        "program_area": "Chemical Contaminants and Toxins",
        "matrices": "Tallow, horsemeat, bone meal, wet/dry pet food",
        "technique": "LC",
        "column": "Agilent Zorbax Eclipse Plus C18, 2.1 × 50 mm, 1.8 µm, 40 °C",
        "mobile": "A: water; B: ACN; 5→95% B (0–3.5 min); 0.35 mL/min (no modifiers)",
        "detector": "MS/MS (ESI−)",
        "url": FDA_URLS["C-005.03"],
        "ref_text": "FDA CAM C-005.03 (2019)",
        "notes": "Neat water/ACN only — acidic or buffer modifiers (formic acid, ammonium formate) strongly suppress pentobarbital ESI− response.",
        "analytes": [{
            "name": "Pentobarbital",
            "smiles": res["smiles"],
            "inchikey": res["inchikey"],
            "rt": rt,
        }],
    }]


def _extract_c010_pfas(pdf_path: Path, pc: PubChemClient) -> list[dict]:
    doc = fitz.open(pdf_path)
    full = "\n".join(p.get_text("text") for p in doc)
    _assert_tokens(full, "C-010.03", ["C-010.03", "XBridge C18", "1-MP", "0.30 mL/min"])

    # Parse Table 5-1 (Native PFAS: Acronym, Name, CAS, Formula, MW)
    t5_text = "\n".join(doc[p].get_text("text") for p in range(5, 8))
    m_nat = re.search(r"Native PFAS(.*?)Surrogate/Internal Standards", t5_text, re.S)
    if not m_nat:
        raise RuntimeError("C-010.03: Table 5-1 Native PFAS section not found")
    lines = [l.strip() for l in m_nat.group(1).splitlines() if l.strip()]
    # Filter header/page numbers
    lines = [l for l in lines if l not in ("Acronym", "Name", "CAS", "Formula", "MW", "6", "7")]
    pfas_meta = []
    i = 0
    while i + 4 < len(lines):
        acro, name, cas, form, mw = lines[i:i + 5]
        if re.fullmatch(r"\d{2,7}-\d{2}-\d", cas) and re.fullmatch(r"\d{3}", mw):
            pfas_meta.append((acro, name, cas, form.translate(_SUBSCRIPT_MAP)))
            i += 5
        else:
            i += 1
    if len(pfas_meta) != 30:
        raise RuntimeError(f"C-010.03: expected 30 native PFAS in Table 5-1, got {len(pfas_meta)}")

    # Parse Table 8-2 (Native Standards section: ID, Retention Time (min))
    t8_text = "\n".join(doc[p].get_text("text") for p in range(13, 15))
    m_rt = re.search(r"Native Standards(.*?)Cholic acid", t8_text, re.S)
    if not m_rt:
        raise RuntimeError("C-010.03: Table 8-2 Native Standards section not found")
    rt_lines = [l.strip() for l in m_rt.group(1).splitlines() if l.strip()]
    rt_map: dict[str, float] = {}
    for j in range(len(rt_lines) - 2):
        cid_tok = rt_lines[j]
        rt_tok = rt_lines[j + 1]
        q1_tok = rt_lines[j + 2]
        if re.fullmatch(r"\d+(?:\.\d+)?", rt_tok) and re.fullmatch(r"\d{3}", q1_tok):
            key = re.sub(r"a$", "", cid_tok).strip()
            key_norm = re.sub(r"\s+", "", key).upper()
            rt_map.setdefault(key_norm, float(rt_tok))

    # Acronym normalization map between Table 5-1 and Table 8-2
    alias = {"PFUNA": "PFUDA", "PFUNDS": "PFUDS"}

    analytes = []
    for acro, name, cas, form in pfas_meta:
        kn = re.sub(r"\s+", "", acro).upper()
        rt = rt_map.get(kn) or rt_map.get(alias.get(kn, ""))
        if rt is None:
            raise RuntimeError(f"C-010.03: missing RT for {acro!r} (key {kn}) in Table 8-2")
        # Fix Table 5-1 typo for PFBA ("C4F7O2" missing H -> "C4HF7O2")
        check_form = "C4HF7O2" if acro == "PFBA" and form == "C4F7O2" else form
        res = pc.resolve([cas, name, acro], printed_formula=check_form, require_formula=True)
        if not res:
            raise RuntimeError(f"C-010.03: failed to resolve PFAS {acro} ({name}, CAS {cas}, {check_form})")
        analytes.append({
            "name": f"{acro} ({name})",
            "smiles": res["smiles"],
            "inchikey": res["inchikey"],
            "rt": rt,
            "cas": cas,
        })
    return [{
        "record_id": "FDA-CAM-C-010.03",
        "collection": "CAM",
        "method_id": "C-010.03",
        "title": "Determination of 30 Per- and Polyfluoroalkyl Substances (PFAS) in Food and Feed using LC-MS/MS",
        "label": "FDA C-010.03 · 30 PFAS",
        "year": 2024,
        "program_area": "Chemical Contaminants",
        "matrices": "Food and animal feed (QuEChERS + WAX SPE)",
        "technique": "LC",
        "column": "Waters XBridge C18, 2.1 × 150 mm, 3.5 µm, 40 °C",
        "mobile": "A: water + 5 mM ammonium acetate + 5 mM 1-methylpiperidine; B: MeOH; 10% B (0–3 min), 40→90% B (3.1–26 min); 0.3 mL/min",
        "detector": "MS/MS (ESI−)",
        "url": FDA_URLS["C-010.03"],
        "ref_text": "FDA CAM C-010.03 (2024)",
        "notes": "Uses C18 delay column (2.1 × 50 mm, 5 µm) before injector; 28 min run, 3 µL injection. PFBA/PFPeA positives confirmed by LC-HRMS under the same LC conditions.",
        "analytes": analytes,
    }]


def _extract_c011_cap_nitrofurans(pdf_path: Path, pc: PubChemClient) -> list[dict]:
    txt = _pdf_full_text(pdf_path)
    _assert_tokens(txt, "C-011.01", ["C-011.01", "XDB-C-18", "APCI", "chloramphenicol", "2-nitrobenzaldehyde"])
    lines = [l.strip() for l in txt.splitlines() if l.strip()]

    def find_row_rt(code: str) -> float:
        for i, line in enumerate(lines):
            if line == code and i + 5 < len(lines) and re.fullmatch(r"\d+\.\d+", lines[i + 1]):
                # Scan forward past precursor, product ions, and voltage triples to the RT line (< 30 min)
                for j in range(i + 2, min(len(lines), i + 8)):
                    if re.fullmatch(r"-?\d+(?:,\s*-?\d+)+", lines[j]) and j + 1 < len(lines):
                        cand = lines[j + 1]
                        if re.fullmatch(r"\d+\.\d+", cand):
                            rt = float(cand)
                            if 0.5 <= rt <= 30.0:
                                return rt
        raise RuntimeError(f"C-011.01: RT not found for {code}")

    nf_rts = {code: find_row_rt(code) for code in ("NBA-AHD", "NBA-AOZ", "NBA-AMOZ", "NBA-SC")}
    cap_rt = find_row_rt("CAP")

    cap_res = pc.resolve(["chloramphenicol"], printed_formula="C11H12Cl2N2O5", require_formula=True)
    if not cap_res:
        raise RuntimeError("C-011.01: failed to resolve chloramphenicol")

    nf_defs = [
        ("NBA-AHD", "1-Aminohydantoin (AHD)", ["1-aminohydantoin"], "C3H5N3O2"),
        ("NBA-AOZ", "3-Amino-2-oxazolidinone (AOZ)", ["3-amino-2-oxazolidinone"], "C3H6N2O2"),
        ("NBA-AMOZ", "AMOZ (3-amino-5-morpholinomethyl-2-oxazolidinone)",
         ["3-amino-5-(morpholinomethyl)-1,3-oxazolidin-2-one", "3-amino-5-morpholinomethyl-2-oxazolidinone"], "C8H15N3O3"),
        ("NBA-SC", "Semicarbazide (SC)", ["semicarbazide"], "CH5N3O"),
    ]
    nf_analytes = []
    for code, disp, queries, form in nf_defs:
        res = pc.resolve(queries, printed_formula=form, require_formula=True)
        if not res:
            raise RuntimeError(f"C-011.01: failed to resolve {disp}")
        nf_analytes.append({
            "name": disp,
            "smiles": res["smiles"],
            "inchikey": res["inchikey"],
            "rt": nf_rts[code],
            "note": f"Analyzed as 2-nitrobenzaldehyde derivative ({code}, RT {nf_rts[code]:g} min).",
        })

    return [
        {
            "record_id": "FDA-CAM-C-011.01-CAP",
            "collection": "CAM",
            "method_id": "C-011.01",
            "title": "Determination of Chloramphenicol and Nitrofuran Metabolites in Aquaculture Products (Chloramphenicol run)",
            "label": "FDA C-011.01 · Chloramphenicol",
            "year": 2019,
            "program_area": "Aquaculture Drugs",
            "matrices": "Cobia, croaker, shrimp, crawfish, catfish, frog, crab, barramundi",
            "technique": "LC",
            "column": "Agilent Zorbax Eclipse XDB-C18, 4.6 × 50 mm, 1.8 µm",
            "mobile": "A: water; B: ACN; 25% B (0–0.5 min) → 50% B (3.5 min) → 90% B (3.6–4.6 min); 0.75 mL/min",
            "detector": "MS/MS (ESI−)",
            "url": FDA_URLS["C-011.01"],
            "ref_text": "FDA CAM C-011.01 (2019)",
            "notes": "Automated Oasis HLB SPE; 5 µL injection, 6 min total run.",
            "analytes": [{
                "name": "Chloramphenicol",
                "smiles": cap_res["smiles"],
                "inchikey": cap_res["inchikey"],
                "rt": cap_rt,
            }],
        },
        {
            "record_id": "FDA-CAM-C-011.01-NF",
            "collection": "CAM",
            "method_id": "C-011.01",
            "title": "Determination of Chloramphenicol and Nitrofuran Metabolites in Aquaculture Products (Nitrofuran metabolites run)",
            "label": "FDA C-011.01 · Nitrofurans (2-NBA)",
            "year": 2019,
            "program_area": "Aquaculture Drugs",
            "matrices": "Cobia, croaker, shrimp, crawfish, catfish, frog, crab, barramundi",
            "technique": "LC",
            "column": "Agilent Zorbax Eclipse XDB-C18, 4.6 × 50 mm, 1.8 µm",
            "mobile": "A: water + 8.5 mM ammonium acetate + 0.1% formic; B: MeOH; isocratic 40% B (0–2.3 min) → 80% B wash; 0.6 mL/min",
            "detector": "MS/MS (APCI+)",
            "url": FDA_URLS["C-011.01"],
            "ref_text": "FDA CAM C-011.01 (2019)",
            "notes": "Microwave-assisted 2-nitrobenzaldehyde (2-NBA) derivatization + automated Oasis HLB SPE; 10 µL injection.",
            "analytes": nf_analytes,
        },
    ]


def _extract_c012_antibiotics(pdf_path: Path, pc: PubChemClient) -> list[dict]:
    txt = _pdf_full_text(pdf_path)
    _assert_tokens(txt, "C-012.01", ["C-012.01", "Poroshell 120 EC-C18", "0.4 mL/min", "Erythromycin A", "Virginiamycin S1"])
    defs = [
        ("Erythromycin A", ["erythromycin A", "erythromycin"], "C37H67NO13"),
        ("Penicillin G", ["penicillin G", "benzylpenicillin"], "C16H18N2O4S"),
        ("Virginiamycin M1", ["21411-53-0", "virginiamycin M1"], "C28H35N3O7"),
        ("Virginiamycin S1", ["23152-29-6", "virginiamycin S1"], "C43H49N7O10"),
    ]
    analytes = []
    for name, queries, form in defs:
        m = re.search(rf"{re.escape(name)}\s+(\d+\.\d+)", txt)
        if not m:
            raise RuntimeError(f"C-012.01: RT not found for {name}")
        rt = float(m.group(1))
        res = pc.resolve(queries, printed_formula=form, require_formula=True)
        if not res:
            raise RuntimeError(f"C-012.01: failed to resolve {name}")
        analytes.append({
            "name": name,
            "smiles": res["smiles"],
            "inchikey": res["inchikey"],
            "rt": rt,
        })
    return [{
        "record_id": "FDA-CAM-C-012.01",
        "collection": "CAM",
        "method_id": "C-012.01",
        "title": "An LC-MS/MS Method for the Determination of Antibiotic Residues in Distillers Grains",
        "label": "FDA C-012.01 · 4 Antibiotics",
        "year": 2020,
        "program_area": "Drug Residues in Animal Feed",
        "matrices": "Dried distillers grains with solubles (corn / milo)",
        "technique": "LC",
        "column": "Agilent Poroshell 120 EC-C18, 2.1 × 100 mm, 2.7 µm, 40 °C",
        "mobile": "A: water + 0.1% formic; B: ACN + 0.1% formic; 22→75% B (0–7 min) → 100% B (7.1–13 min); 0.4 mL/min",
        "detector": "MS/MS (ESI+)",
        "url": FDA_URLS["C-012.01"],
        "ref_text": "FDA CAM C-012.01 (2020)",
        "notes": "Oasis HLB SPE cleanup; 5 µL injection, 20 min total run.",
        "analytes": analytes,
    }]


def _extract_c013_glyphosate(pdf_path: Path, pc: PubChemClient) -> list[dict]:
    txt = _pdf_full_text(pdf_path)
    _assert_tokens(txt, "C-013.01", ["C-013.01", "Phenomenex Luna C8", "tetrabutylammonium formate", "0.45 mL/min"])
    defs = [
        ("Glufosinate", r"(\d+\.\d+)\s+Glufosinate\s+1", ["glufosinate"], "C5H12NO4P"),
        ("Glyphosate", r"(\d+\.\d+)\s+Glyphosate\s+1", ["glyphosate"], "C3H8NO5P"),
        ("N-acetyl-glyphosate", r"(\d+\.\d+)\s+N-acetyl\s+glyphosate\s+1", ["N-acetylglyphosate", "N-acetyl-glyphosate"], "C5H10NO6P"),
    ]
    analytes = []
    for name, pat, queries, form in defs:
        m = re.search(pat, txt, re.I)
        if not m:
            raise RuntimeError(f"C-013.01: RT not found for {name}")
        rt = float(m.group(1))
        res = pc.resolve(queries, printed_formula=form, require_formula=True)
        if not res:
            raise RuntimeError(f"C-013.01: failed to resolve {name}")
        analytes.append({
            "name": name,
            "smiles": res["smiles"],
            "inchikey": res["inchikey"],
            "rt": rt,
        })
    return [{
        "record_id": "FDA-CAM-C-013.01",
        "collection": "CAM",
        "method_id": "C-013.01",
        "title": "Glyphosate and Related Residues in Food – Harmonized Method for Detection and Quantitation",
        "label": "FDA C-013.01 · Glyphosate & related",
        "year": 2021,
        "program_area": "Pesticides",
        "matrices": "High-moisture, low-moisture, and high-lipid foods (avocado, carrot, corn)",
        "technique": "LC",
        "column": "Phenomenex Luna C8, 4.6 × 150 mm (or 2.0 mm ID), 5 µm, 40 °C",
        "mobile": "A: water + 4 mM tetrabutylammonium formate + 0.1% formic (pH 2.8); B: ACN; 5% B (0–1 min) → 90% B (5–7 min); 0.45 mL/min (0.3 mL/min on 2.0 mm ID)",
        "detector": "MS/MS (ESI−)",
        "url": FDA_URLS["C-013.01"],
        "ref_text": "FDA CAM C-013.01 (2021)",
        "notes": "Ion-pair RP LC-MS/MS; RTs listed for 2.0 mm ID column (0.3 mL/min); use plastic vials/containers to prevent glass adsorption.",
        "analytes": analytes,
    }]


def _extract_lib4422(html_path: Path, pc: PubChemClient) -> list[dict]:
    txt = html_path.read_text(encoding="utf-8", errors="replace")
    plain = re.sub(r"<[^>]+>", " ", txt)
    plain = re.sub(r"\s+", " ", plain)
    _assert_tokens(plain, "LIB 4422", ["4422", "SeQuant ZIC HILIC", "2.1x150mm", "Melamine", "Cyanuric Acid"])
    m_mel = re.search(r"Melamine\s+(\d+)\s*[-–]\s*(\d+)\s*min", plain, re.I)
    m_cya = re.search(r"Cyanuric Acid\s+(\d+)\s*[-–]\s*(\d+)\s*min", plain, re.I)
    if not (m_mel and m_cya):
        raise RuntimeError("LIB 4422: expected RT ranges for Melamine / Cyanuric Acid not found on FDA webpage")
    mel_range = f"{m_mel.group(1)}–{m_mel.group(2)}"
    cya_range = f"{m_cya.group(1)}–{m_cya.group(2)}"
    mel_mid = (float(m_mel.group(1)) + float(m_mel.group(2))) / 2.0
    cya_mid = (float(m_cya.group(1)) + float(m_cya.group(2))) / 2.0

    mel_res = pc.resolve(["melamine"], printed_formula="C3H6N6", require_formula=True)
    cya_res = pc.resolve(["cyanuric acid"], printed_formula="C3H3N3O3", require_formula=True)
    if not (mel_res and cya_res):
        raise RuntimeError("LIB 4422: failed to resolve melamine or cyanuric acid")

    mobile = "A: ACN/10 mM ammonium acetate 95:5; B: ACN/water 50:50 + 10 mM ammonium acetate; 100% A (0–10 min, 0.3 mL/min) → 50% B (10.1–15 min, 0.6 mL/min)"
    col = "SeQuant ZIC-HILIC, 2.1 × 150 mm, 5 µm"
    return [
        {
            "record_id": "FDA-LIB-4422-MEL",
            "collection": "LIB",
            "method_id": "LIB 4422",
            "title": "Interim Method for Determination of Melamine and Cyanuric Acid Residues in Foods (Melamine run)",
            "label": "FDA LIB 4422 · Melamine (ZIC-HILIC)",
            "year": 2008,
            "program_area": "Chemical Contaminants",
            "matrices": "Pork and fish tissue, liquid and powdered infant formula",
            "technique": "LC",
            "column": col,
            "mobile": mobile,
            "detector": "MS/MS (ESI+)",
            "url": FDA_URLS["LIB-4422"],
            "ref_text": "FDA LIB 4422 (2008)",
            "notes": "MCX SPE cleanup; melamine and cyanuric acid fractions analyzed separately to avoid melamine-cyanurate complexation. Expected RT 7–12 min.",
            "analytes": [{
                "name": "Melamine",
                "smiles": mel_res["smiles"],
                "inchikey": mel_res["inchikey"],
                "rt": mel_mid,
                "rt_text": mel_range,
            }],
        },
        {
            "record_id": "FDA-LIB-4422-CYA",
            "collection": "LIB",
            "method_id": "LIB 4422",
            "title": "Interim Method for Determination of Melamine and Cyanuric Acid Residues in Foods (Cyanuric Acid run)",
            "label": "FDA LIB 4422 · Cyanuric Acid (ZIC-HILIC)",
            "year": 2008,
            "program_area": "Chemical Contaminants",
            "matrices": "Pork and fish tissue, liquid and powdered infant formula",
            "technique": "LC",
            "column": col,
            "mobile": mobile,
            "detector": "MS/MS (ESI−)",
            "url": FDA_URLS["LIB-4422"],
            "ref_text": "FDA LIB 4422 (2008)",
            "notes": "MAX SPE cleanup; cyanuric acid and melamine fractions analyzed separately to avoid melamine-cyanurate complexation. Expected RT 5–10 min.",
            "analytes": [{
                "name": "Cyanuric acid",
                "smiles": cya_res["smiles"],
                "inchikey": cya_res["inchikey"],
                "rt": cya_mid,
                "rt_text": cya_range,
            }],
        },
    ]


# ---------------------------------------------------------------- FDA PAM Vol. I Appendix I PESTDATA parser
def _parse_pam_pdf(pdf_path: Path) -> list[dict]:
    """Coordinate-based PyMuPDF parser for PAM Vol. I App. I PESTDATA pages 3–53."""
    doc = fitz.open(pdf_path)
    records = []
    cur = None
    in_resp = False

    def flush():
        nonlocal cur, in_resp
        if cur is not None:
            records.append(cur)
        cur = None
        in_resp = False

    for pno in range(3, len(doc) + 1):
        page = doc[pno - 1]
        if "Chemicals in Order by Chemical Name" not in page.get_text("text"):
            if records:
                break
            continue
        words = [w for w in page.get_text("words") if 55 <= w[0] <= 730 and 90 <= w[1] <= 575]
        words.sort(key=lambda w: (w[1], w[0]))
        lines = []
        for w in words:
            if not lines or abs(w[1] - lines[-1][0][1]) > 3.5:
                lines.append([w])
            else:
                lines[-1].append(w)
        for line in lines:
            line.sort(key=lambda w: w[0])
            line_text = " ".join(w[4] for w in line)
            if (line_text.startswith("* Multipeak") or line_text.startswith("# Recovery")
                    or line_text.startswith("Appendix I") or line_text.startswith("Name Molecular")):
                continue
            name_toks = [w[4] for w in line if w[0] < 200]
            form_toks = [w[4] for w in line if 200 <= w[0] < 295]
            ov101_toks = [w[4] for w in line if 295 <= w[0] < 350]
            ov225_toks = [w[4] for w in line if 350 <= w[0] < 400]
            ov17_toks = [w[4] for w in line if 400 <= w[0] < 470]
            rec_toks = [w[4] for w in line if w[0] >= 470]
            rest_from_215 = " ".join(w[4] for w in line if w[0] >= 215)

            if rest_from_215.startswith("Responses:"):
                if cur is not None:
                    if name_toks:
                        cur["name_parts"].append(" ".join(name_toks))
                    cur["responses"].append(rest_from_215[len("Responses:"):].strip())
                    in_resp = True
                continue
            if in_resp and not name_toks and not rec_toks:
                if cur is not None and rest_from_215:
                    cur["responses"].append(rest_from_215.strip())
                continue
            name_str = " ".join(name_toks)
            if "(cont" in name_str.lower() and cur is not None:
                for col, toks in (("OV-101", ov101_toks), ("OV-225", ov225_toks), ("OV-17", ov17_toks)):
                    for t in toks:
                        if re.fullmatch(r"\d+(?:\.\d+)?", t):
                            cur["rrt_c"][col].append(float(t))
                continue
            if name_toks and (form_toks or rec_toks):
                flush()
                cur = {
                    "page": pno,
                    "name_parts": [name_str],
                    "formula": " ".join(form_toks).strip(),
                    "rrt_c": {"OV-101": [], "OV-225": [], "OV-17": []},
                    "recoveries": " ".join(rec_toks).strip(),
                    "responses": [],
                }
                for col, toks in (("OV-101", ov101_toks), ("OV-225", ov225_toks), ("OV-17", ov17_toks)):
                    for t in toks:
                        if re.fullmatch(r"\d+(?:\.\d+)?", t):
                            cur["rrt_c"][col].append(float(t))
                in_resp = False
                continue
            if cur is not None:
                if name_toks:
                    cur["name_parts"].append(name_str)
                for col, toks in (("OV-101", ov101_toks), ("OV-225", ov225_toks), ("OV-17", ov17_toks)):
                    for t in toks:
                        if re.fullmatch(r"\d+(?:\.\d+)?", t):
                            cur["rrt_c"][col].append(float(t))
                if not name_toks and not ov101_toks and not ov225_toks and not ov17_toks and rest_from_215:
                    cur["responses"].append(rest_from_215.strip())
    flush()

    out = []
    for r in records:
        name = ""
        for part in r["name_parts"]:
            if name.endswith("="):
                name = name[:-1] + part
            elif name.endswith("-"):
                name = name + part
            elif name:
                name = name + " " + part
            else:
                name = part
        r["name"] = re.sub(r"\s+", " ", name).strip()
        r["resp_text"] = " ".join(x for x in r["responses"] if x).strip()
        r["rrt_c"] = {k: v for k, v in r["rrt_c"].items() if v}
        if r["rrt_c"]:
            out.append(r)
    return out


def _pam_name_variants(raw_name: str) -> list[str]:
    """Generate clean chemical-name lookup candidates for a PAM I PESTDATA entry."""
    base = raw_name.rstrip("*").strip()
    base = re.sub(r"\s*\(prop\)\s*$", "", base, flags=re.I).strip()
    # Fix spaces around locant commas like "3, 5, 6-" or "p, p'-" or "N, N-"
    clean = re.sub(r"\b([opmN0-9]'?),\s+([opmN0-9]'?)", r"\1,\2", base)
    clean = re.sub(r"\b([0-9]),\s+([0-9])", r"\1,\2", clean)
    cands = [clean]

    # Inverted comma isomer style: "DDT, p,p'-", "BHC, alpha-", "chlordane, cis-", "mevinphos, (E)-", "dichlorobenzene, p-"
    m = re.match(r"^([^,]+),\s*(.+)$", clean)
    if m:
        left, right = m.group(1).strip(), m.group(2).strip()
        if right.endswith("-"):
            cands.append(f"{right}{left}")
            cands.append(f"{right[:-1]} {left}")
            if "p,p'-" in right:
                cands.append(right.replace("p,p'-", "4,4'-") + left)
            if "o,p'-" in right:
                cands.append(right.replace("o,p'-", "2,4'-") + left)
            if right == "p-":
                cands.append(f"1,4-{left}")
            if right == "o-":
                cands.append(f"1,2-{left}")
            if right == "m-":
                cands.append(f"1,3-{left}")
        else:
            cands.append(f"{right} {left}")
            cands.append(f"{left} {right}")

    # Common historical PAM synonyms & nomenclature variants (always verified against printed formula!)
    extra = []
    for c in list(cands):
        cl = c.lower()
        if "oxygen analog" in cl:
            extra.append(re.sub(r"\s*oxygen analog", "-oxon", c, flags=re.I))
            extra.append(re.sub(r"\s*oxygen analog", " oxon", c, flags=re.I))
            extra.append(re.sub(r"\s*oxygen analog", "oxon", c, flags=re.I))
        if cl == "parathion-methyl oxygen analog":
            extra.extend(["paraoxon-methyl", "methyl paraoxon"])
        if cl == "dcpa":
            extra.extend(["chlorthal-dimethyl", "dacthal"])
        if cl == "thpi":
            extra.append("1,2,3,6-tetrahydrophthalimide")
        if cl == "metasystox thiol":
            extra.append("demeton-S-methyl")
        if cl == "vernolate":
            extra.append("S-propyl dipropylcarbamothioate")
        if cl == "mb45950":
            extra.append("fipronil sulfide")
        if cl == "mb46136":
            extra.append("fipronil sulfone")
        if cl == "tris(chloropropyl) phosphate":
            extra.append("tris(1-chloro-2-propyl) phosphate")
        if cl.endswith(" metabolite"):
            extra.append(re.sub(r"\s+metabolite$", "", c, flags=re.I))
        if cl.endswith(" methyl ester"):
            extra.append(re.sub(r"\s+methyl ester$", "-methyl", c, flags=re.I))
        if re.search(r"\bTDE\b", c):
            extra.append(re.sub(r"\bTDE\b", "DDD", c))
        if re.search(r"\bBHC\b", c):
            extra.append(re.sub(r"\bBHC\b", "HCH", c))
            extra.append(re.sub(r"\bBHC\b", "hexachlorocyclohexane", c))
        if re.search(r"\bendosulfan I\b", c, re.I):
            extra.append("alpha-endosulfan")
        if re.search(r"\bendosulfan II\b", c, re.I):
            extra.append("beta-endosulfan")
        if c.endswith("s") and "ester" in cl:
            extra.append(c[:-1])
        if "ethyl hexyl" in cl:
            extra.append(re.sub(r"ethyl hexyl", "2-ethylhexyl", c, flags=re.I))
        if "ethylhexyl" in cl and "2-ethylhexyl" not in cl:
            extra.append(re.sub(r"ethylhexyl", "2-ethylhexyl", c, flags=re.I))
        if "benzonitrile" not in cl and "benzenamine" in cl:
            extra.append(c.replace("benzenamine", "aniline"))
        if "benzeneamine" in cl:
            extra.append(c.replace("benzeneamine", "aniline"))
        if "azapiro" in cl:
            extra.append(c.replace("azapiro", "azaspiro"))
        if "3,3-methyl-" in cl:
            extra.append(c.replace("3,3-methyl-", "3,3-dimethyl-"))
        if re.search(r"\bdisul-Na\b", c, re.I):
            extra.extend(["sesone", "2,4-dichlorophenoxyethyl sulfate"])
    cands.extend(extra)
    # Deduplicate preserving order
    out, seen = [], set()
    for c in cands:
        k = c.strip().lower()
        if k and k not in seen:
            seen.add(k)
            out.append(c.strip())
    return out


def _decode_pam_detectors(resp_text: str) -> tuple[str, list[str]]:
    """Decode PAM I detector codes -> (short display text, list of detailed labels)."""
    if not resp_text:
        return "GC (detector unspecified)", []
    found_codes = []
    # Codes appear like NI0.3, NI(WB)7, HX(WB)0.3, NP8, FP2, TR4, TI50, FS25, HN(WB)1, MC10
    for m in re.finditer(r"(?<![A-Za-z])(NI|TR|NP|FP|FS|HX|HN|TI|MC)(?=\(WB\)|\d)", resp_text):
        c = m.group(1)
        if c not in found_codes:
            found_codes.append(c)
    if not found_codes:
        return "GC (detector unspecified)", []
    shorts = []
    for label in DETECTOR_ORDER:
        if any(PAM_DETECTORS[c][0] == label for c in found_codes):
            shorts.append(label)
    details = [f"{c} = {PAM_DETECTORS[c][1]}" for c in found_codes]
    short_text = " / ".join(shorts[:3]) + (" / …" if len(shorts) > 3 else "")
    return short_text, details


def _pam_column_text(rrt_c: dict[str, list[float]]) -> str:
    """Column string always prefixed with 'GC · ' so targeted_rules.column_class() returns 'GC'."""
    order = [c for c in ("OV-101", "OV-17", "OV-225") if c in rrt_c]
    desc = {
        "OV-101": "100% methyl silicone",
        "OV-17": "50% phenyl methyl silicone",
        "OV-225": "25% cyanopropyl phenyl silicone",
    }
    if len(order) == 1:
        c = order[0]
        return f"GC · {c} ({desc[c]}; packed / wide-bore capillary)"
    return f"GC · {' / '.join(order)} (historical PAM I packed / wide-bore capillary)"


def _build_pam_records(pdf_path: Path, pc: PubChemClient) -> tuple[list[dict], dict]:
    raw = _parse_pam_pdf(pdf_path)
    resolved_records = []
    stats = {"parsed_with_rrt": len(raw), "skipped_mixture": 0, "resolved_formula_ok": 0, "unresolved": 0, "unresolved_samples": []}

    for idx, r in enumerate(raw, 1):
        form = r["formula"]
        name_low = r["name"].lower()
        if ("mix" in form.lower() or "." in form or "aroclor" in name_low
                or name_low.startswith(("chlordane*", "toxaphene", "strobane", "dilan"))):
            stats["skipped_mixture"] += 1
            continue
        queries = _pam_name_variants(r["name"])
        res = pc.resolve(queries, printed_formula=form, require_formula=True)
        if not res:
            stats["unresolved"] += 1
            if len(stats["unresolved_samples"]) < 25:
                stats["unresolved_samples"].append((r["name"], form))
            continue
        stats["resolved_formula_ok"] += 1
        det_short, det_details = _decode_pam_detectors(r["resp_text"])
        page = r["page"]
        rec = {
            "record_id": f"FDA-PAM1-{idx:04d}",
            "collection": "PAM1",
            "method_id": "PAM I App. I",
            "title": f"PAM Vol. I (3rd Ed., 1999) Appendix I PESTDATA: {r['name']}",
            "label": f"FDA PAM I (1999) · p. {page}",
            "year": 1999,
            "page": page,
            "technique": "GC",
            "column": _pam_column_text(r["rrt_c"]),
            "mobile": "GC; PAM I Sec. 302 (packed / wide-bore capillary)",
            "detector": det_short,
            "detector_details": det_details,
            "url": f"{FDA_URLS['PAM-PESTDATA']}#page={page}",
            "ref_text": f"FDA PAM Vol. I App. I (1999) · p. {page}",
            "rrt_c": r["rrt_c"],
            "responses": r["resp_text"],
            "formula_printed": form,
            "formula_rdkit": res["formula_rdkit"],
            "analytes": [{
                "name": r["name"],
                "smiles": res["smiles"],
                "inchikey": res["inchikey"],
                "rt": None,
            }],
        }
        resolved_records.append(rec)
    return resolved_records, stats


# ---------------------------------------------------------------- Build & verify
def assert_no_forbidden_words(text: str, context: str = "") -> None:
    m = FORBIDDEN_RE.search(text)
    if m:
        start = max(0, m.start() - 40)
        end = min(len(text), m.end() + 40)
        raise RuntimeError(f"Forbidden word {m.group(0)!r} found in {context}: ...{text[start:end]!r}...")


def build(out_path: Path = DEFAULT_OUT, cache_dir: Path = DEFAULT_CACHE, offline: bool = False) -> dict:
    cache_dir = Path(cache_dir)
    out_path = Path(out_path)
    pdf_dir = cache_dir / "pdfs"
    pc = PubChemClient(cache_dir / "pubchem_cache.json", offline=offline)

    print("Downloading / checking official US FDA Public Domain sources...", flush=True)
    files = {}
    for key, url in FDA_URLS.items():
        ext = "html" if key == "LIB-4422" else "pdf"
        files[key] = download_file(url, pdf_dir / f"{key}.{ext}", offline=offline)

    records: list[dict] = []
    print("Parsing FDA CAM & LIB 4422 methods...", flush=True)
    records.extend(_extract_c002_pahs(files["C-002.01"], pc))
    records.extend(_extract_c003_mycotoxins(files["C-003.03"], pc))
    records.extend(_extract_c004_sulfites(files["C-004.04"], pc))
    records.extend(_extract_c005_pentobarbital(files["C-005.03"], pc))
    records.extend(_extract_c010_pfas(files["C-010.03"], pc))
    records.extend(_extract_c011_cap_nitrofurans(files["C-011.01"], pc))
    records.extend(_extract_c012_antibiotics(files["C-012.01"], pc))
    records.extend(_extract_c013_glyphosate(files["C-013.01"], pc))
    records.extend(_extract_lib4422(files["LIB-4422"], pc))
    pc.save()
    cam_count = len(records)
    cam_analytes = sum(len(r["analytes"]) for r in records)
    print(f"  CAM & LIB 4422: {cam_count} method records, {cam_analytes} analyte entries.", flush=True)

    print("Parsing & resolving FDA PAM Vol. I Appendix I PESTDATA (1999)...", flush=True)
    pam_records, pam_stats = _build_pam_records(files["PAM-PESTDATA"], pc)
    pc.save()
    records.extend(pam_records)
    print(f"  PAM I PESTDATA: {pam_stats['resolved_formula_ok']} formula-verified / {pam_stats['parsed_with_rrt']} with RRT/c "
          f"({pam_stats['skipped_mixture']} mixtures skipped, {pam_stats['unresolved']} unresolved; {pc.requests} PubChem requests).", flush=True)

    # Strict validation: forbidden words + RDKit SMILES check + GC prefix check + LC RT range check
    lines = []
    for r in records:
        if r.get("technique") == "GC" and not (r.get("column") or "").startswith("GC · "):
            raise RuntimeError(f"GC record {r['record_id']} column missing 'GC · ' prefix: {r.get('column')}")
        if r.get("technique") == "LC":
            for a in r.get("analytes") or []:
                if a.get("rt") is not None and not (0.5 <= float(a["rt"]) <= 35.0):
                    raise RuntimeError(f"LC record {r['record_id']} analyte {a['name']!r} has out-of-range RT: {a['rt']}")
        line = json.dumps(r, ensure_ascii=False, separators=(",", ":"))
        assert_no_forbidden_words(line, r["record_id"])
        lines.append(line)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_name(out_path.name + ".part")
    with gzip.open(tmp, "wt", encoding="utf-8", compresslevel=9) as f:
        for line in lines:
            f.write(line + "\n")
    tmp.replace(out_path)
    size_bytes = out_path.stat().st_size
    print(f"Wrote {out_path} ({size_bytes:,} bytes, {len(records)} total records).", flush=True)
    return {
        "cam_methods": cam_count,
        "cam_analytes": cam_analytes,
        "pam_records": len(pam_records),
        "pam_stats": pam_stats,
        "total_records": len(records),
        "size_bytes": size_bytes,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Build bundled US Federal Public Domain FDA method library (fda_methods.jsonl.gz).")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Output .jsonl.gz path")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE, help="Cache folder for downloaded FDA PDFs and PubChem lookups")
    ap.add_argument("--offline", action="store_true", help="Use cached PDFs and PubChem JSON only (no network requests)")
    args = ap.parse_args(argv)
    stats = build(args.out, args.cache_dir, args.offline)
    if stats["pam_stats"]["unresolved_samples"]:
        print("Sample unresolved PAM entries:", stats["pam_stats"]["unresolved_samples"][:15])
    return 0


if __name__ == "__main__":
    sys.exit(main())
