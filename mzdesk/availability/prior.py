"""Four-layer Availability & Prior engine with context-aware Tier 1-5 ranking.

Layers:
  1. Commercial In-Stock: PubChem PUG View Chemical Vendors (catalog vs screening/make-on-demand),
     with stereoisomer (same_connectivity) fallback up to 3 isomers.
  2. Natural Product & Metabolite Prior: LOTUS (exact InChIKey + InChIKey14 fallback), UniChem
     curated bio/chemical databases, PubChem SourceCategories classification flags, and local NP_Score.
  3. Real-World Existence: PubChem CID, CAS numbers, PubMed literature count, patent count,
     same-connectivity CIDs, and UniChem cross-database breadth.
  4. Synthetic Accessibility: Local SCScore (1-5) and RDKit SA_Score (1-10).

All network calls go through `mzdesk.identity.resolve._http` / `_get_json` so mzDesk's SQLite
cache, rate limit, timeout, and offline test monkeypatching apply everywhere.
"""
from __future__ import annotations

import json
import math
import urllib.parse
from dataclasses import dataclass, field
from typing import Optional

from mzdesk.availability import scores as local_scores
from mzdesk.identity import enrich, resolve as resolver

CONTEXT_LABELS = {
    "general": "General / Standard library",
    "natural_product": "Plant / Natural product",
    "human": "Human / Clinical metabolome",
    "exposome": "Environmental / Exposome",
}
CONTEXT_OPTIONS = list(CONTEXT_LABELS.values())

# Context weights for (commercial, prior, existence, synthesis); always sum to 1.0.
CONTEXT_WEIGHTS = {
    "general": (0.35, 0.25, 0.25, 0.15),
    "natural_product": (0.20, 0.45, 0.25, 0.10),
    "human": (0.25, 0.40, 0.25, 0.10),
    "exposome": (0.25, 0.35, 0.30, 0.10),
}

TIER_META = {
    1: ("High", "Likely in-stock or well-established standard"),
    2: ("Moderate-High", "Niche commercial or documented natural/curated record"),
    3: ("Moderate", "Known in public registries or readily synthesizable"),
    4: ("Low", "Uncatalogued and multi-step synthesis likely"),
    5: ("Very Low", "Hypothetical and hard to synthesize"),
}

CURATED_UNICHEM = {
    "hmdb": "HMDB",
    "kegg_ligand": "KEGG",
    "chebi": "ChEBI",
    "lipidmaps": "LIPID MAPS",
    "drugbank": "DrugBank",
    "comptox": "CompTox",
    "chembl": "ChEMBL",
    "surechembl": "SureChEMBL",
}
CURATED_ORDER = ("HMDB", "KEGG", "ChEBI", "LIPID MAPS", "DrugBank", "CompTox", "ChEMBL", "SureChEMBL")

DB_LINKS = {
    **resolver._LINKS,
    "SureChEMBL": "https://www.surechembl.org/chemical/{}",
    "LOTUS": "https://lotus.naturalproducts.net/compound/{}",
}

# Reputable curated PubChem depositor substrings -> high-level classification flags.
_PUBCHEM_FLAG_PATTERNS = (
    ("Natural Product", (
        "lotus", "natural products atlas", "coconut", "knapsack", "npass",
        "center for natural product", "natural product",
    )),
    ("Metabolite", (
        "human metabolome database", "hmdb", "metabolomics workbench", "kegg",
        "lipid maps", "pathbank", "bigg", "reactome",
    )),
    ("Drug / Pharmaceutical", (
        "drugbank", "fda global substance", "dailymed", "national center for advancing translational",
        "who ", "pharmacopoeia", "drugcentral",
    )),
    ("Exposome / Tox", (
        "norman suspect list", "epa dsstox", "epa toxcast", "epa substance registry",
        "comparative toxicogenomics", "tox21", "echa", "gene-tox", "carcinogenic potency",
    )),
    ("Food / Agrochemical", (
        "foodb", "food additives", "pesticide", "ppdb", "usda", "cosmetic ingredients",
    )),
)

# Depositor substring -> curated DB presence (fallback if UniChem misses or times out).
_DEPOSITOR_CURATED = (
    ("human metabolome database", "HMDB"),
    ("kegg", "KEGG"),
    ("chebi", "ChEBI"),
    ("lipid maps", "LIPID MAPS"),
    ("drugbank", "DrugBank"),
    ("epa dsstox", "CompTox"),
    ("chembl", "ChEMBL"),
)

_KINGDOM_MAP = {
    "plantae": "Plantae",
    "viridiplantae": "Plantae",
    "archaeplastida": "Plantae",
    "plant": "Plantae",
    "plants": "Plantae",
    "fungi": "Fungi",
    "bacteria": "Bacteria",
    "archaea": "Archaea",
    "animalia": "Animalia",
    "metazoa": "Animalia",
    "chromista": "Chromista",
    "protista": "Protista",
}

MAX_ISOMER_FALLBACK = 3


def normalize_context(raw: Optional[str]) -> str:
    """Accept either short key ('natural_product') or display label ('Plant / Natural product')."""
    if raw is None or not str(raw).strip():
        return "general"
    cleaned = str(raw).strip()
    low = cleaned.lower()
    if low in CONTEXT_LABELS:
        return low
    for key, label in CONTEXT_LABELS.items():
        if label.lower() == low:
            return key
    raise ValueError(f"Unknown sample context '{cleaned}'. Choose one of: {', '.join(CONTEXT_OPTIONS)}.")


@dataclass
class AvailabilityReport:
    # Identity & structure
    smiles: str
    inchi: Optional[str]
    inchikey: Optional[str]
    inchikey14: Optional[str]
    tautomer_inchikey: Optional[str]
    tautomer_inchikey14: Optional[str]
    formula: str
    mw: float
    exact_mass: float
    name: Optional[str]
    context: str
    context_label: str

    # PubChem / registry anchors
    cid: Optional[int]
    cid_match: Optional[str]                    # "exact" | "tautomer" | "connectivity" | "smiles" | "unichem" | None
    same_connectivity_cids: int
    cas_numbers: list[str]

    # Layer 1: Commercial
    catalog_vendors: list[str]
    screening_vendors: list[str]
    other_vendors: list[str]
    total_vendors: int
    isomer_catalog_cids: list[int]
    isomer_vendor_cids: list[int]
    commercial_grade: str
    commercial_score: int

    # Layer 2: Natural Product & Metabolite Prior
    lotus_hit: bool
    lotus_match: Optional[str]                  # "exact" | "connectivity" | None
    lotus_id: Optional[str]
    lotus_url: Optional[str]
    lotus_species_count: int
    lotus_species: list[str]
    lotus_kingdoms: list[str]
    np_pathway: Optional[str]
    np_superclass: Optional[str]
    np_class: Optional[str]
    unichem_db_count: int
    unichem_sources: list[str]
    curated_dbs: dict[str, Optional[str]]       # DB label -> first ID (or None if inferred from depositor only)
    pubchem_flags: list[str]
    np_score: Optional[float]
    general_prior_score: int
    context_prior_score: int

    # Layer 3: Real-World Existence
    pmid_count: int
    patent_count: int
    has_cid: bool
    has_cas: bool
    existence_score: int

    # Layer 4: Synthetic Accessibility
    scscore: Optional[float]
    sa_score: Optional[float]
    synth_label: str
    synth_score: int

    # Overall Tier 1-5
    tier: int
    tier_label: str
    tier_summary: str
    tier_reason: str
    composite_score: int
    weights: tuple[float, float, float, float]
    online_status: str                          # "ok" | "partial" | "offline"
    warnings: list[str] = field(default_factory=list)


# ---------------------------------------------------------------- PubChem helpers

def _positive_cids(payload) -> list[int]:
    cids = (payload or {}).get("IdentifierList", {}).get("CID", [])
    return [int(c) for c in cids if isinstance(c, (int, str)) and str(c).isdigit() and int(c) > 0]


def _lookup_pubchem_cid(loc: local_scores.LocalScores, timeout: float) -> tuple[Optional[int], Optional[str]]:
    """Resolve PubChem CID: exact InChIKey -> tautomer InChIKey -> flat InChIKey -> SMILES."""
    tried: set[str] = set()
    candidates = [
        (loc.inchikey, "exact"),
        (loc.tautomer_inchikey, "tautomer"),
        (loc.flat_inchikey, "connectivity"),
    ]
    for ik, mode in candidates:
        if not ik or ik in tried:
            continue
        tried.add(ik)
        try:
            js = resolver._get_json(f"{resolver.PUG}/compound/inchikey/{urllib.parse.quote(ik, safe='')}/cids/JSON", None, timeout)
            cids = _positive_cids(js)
            if cids:
                return cids[0], mode
        except resolver._NotFound:
            continue

    # Last fallback: SMILES POST (handles edge cases where InChI layers differ slightly)
    if loc.smiles:
        try:
            body = urllib.parse.urlencode({"smiles": loc.smiles}).encode()
            js = resolver._get_json(f"{resolver.PUG}/compound/smiles/cids/JSON", body, timeout)
            cids = _positive_cids(js)
            if cids:
                return cids[0], "smiles"
        except resolver._NotFound:
            pass
    return None, None


def _pubchem_same_connectivity(cid: int, timeout: float) -> list[int]:
    try:
        js = resolver._get_json(enrich.PUBCHEM_SAME_CONNECTIVITY.format(cid), None, timeout)
    except resolver._NotFound:
        return []
    return [c for c in _positive_cids(js) if c != cid]


def _pubchem_categories_payload(cid: int, timeout: float) -> dict:
    try:
        return resolver._get_json(enrich.PUBCHEM_CATEGORIES.format(cid), None, timeout) or {}
    except resolver._NotFound:
        return {}


def _parse_pubchem_categories(payload: dict) -> tuple[list[str], list[str], set[str]]:
    """Return (chemical_vendor_names, pubchem_classification_flags, depositor_curated_dbs)."""
    vendors: set[str] = set()
    all_depositors: set[str] = set()
    for cat in (payload or {}).get("SourceCategories", {}).get("Categories", []):
        cat_name = cat.get("Category") or ""
        for src in cat.get("Sources", []):
            name = enrich._clean(src.get("SourceName"))
            if not name:
                continue
            all_depositors.add(name)
            if cat_name == "Chemical Vendors":
                vendors.add(name)

    low_depositors = [d.lower() for d in all_depositors]
    flags: list[str] = []
    for label, patterns in _PUBCHEM_FLAG_PATTERNS:
        if any(pat in dep for dep in low_depositors for pat in patterns):
            flags.append(label)

    curated_from_dep: set[str] = set()
    for pat, db_label in _DEPOSITOR_CURATED:
        if any(pat in dep for dep in low_depositors):
            curated_from_dep.add(db_label)

    return sorted(vendors), flags, curated_from_dep


def _pubchem_xref_count(cid: int, xref_kind: str, field_name: str, timeout: float) -> int:
    try:
        js = resolver._get_json(f"{resolver.PUG}/compound/cid/{cid}/xrefs/{xref_kind}/JSON", None, timeout)
    except resolver._NotFound:
        return 0
    infos = (js or {}).get("InformationList", {}).get("Information", [])
    if not infos:
        return 0
    vals = infos[0].get(field_name) or []
    return len(set(vals))


# ---------------------------------------------------------------- LOTUS helper

def _query_lotus(loc: local_scores.LocalScores, timeout: float) -> dict:
    """Query LOTUS by exact InChIKey, falling back to InChIKey14 connectivity if needed."""
    def fetch(query: str) -> tuple[list, str]:
        url = enrich.LOTUS_SEARCH.format(urllib.parse.quote(query, safe=""))
        payload = resolver._get_json(url, None, timeout)
        products = payload.get("naturalProducts", []) if isinstance(payload, dict) else (payload or [])
        return (products if isinstance(products, list) else []), url

    products: list = []
    url = ""
    match_type: Optional[str] = None

    if loc.inchikey:
        products, url = fetch(loc.inchikey)
        if products:
            match_type = "exact"
    if not products and loc.tautomer_inchikey and loc.tautomer_inchikey != loc.inchikey:
        products, url = fetch(loc.tautomer_inchikey)
        if products:
            match_type = "exact"
    if not products and loc.inchikey14:
        products, url = fetch(loc.inchikey14)
        if products:
            match_type = "connectivity"

    if not products:
        return {
            "hit": False, "match": None, "lotus_id": None, "url": None,
            "species": [], "kingdoms": [], "pathway": None, "superclass": None, "class": None,
        }

    species_set: set[str] = set()
    kingdom_set: set[str] = set()
    for rec in products[:5]:
        if not isinstance(rec, dict):
            continue
        taxa = list(enrich._taxonomy_dicts(rec.get("taxonomyReferenceObjects", [])))
        for t in taxa:
            sp = enrich._clean(enrich._term(t.get("species")))
            if sp:
                species_set.add(sp)
            kg = enrich._clean(enrich._term(t.get("kingdom")))
            if kg:
                for part in kg.split(";"):
                    norm = _KINGDOM_MAP.get(part.strip().lower())
                    if norm:
                        kingdom_set.add(norm)
        if not species_set:
            for item in enrich._items(rec.get("allTaxa")):
                txt = enrich._clean(enrich._term(item))
                if txt and " " in txt:       # binomial species name rather than high-level rank
                    species_set.add(txt)

    first = products[0] if isinstance(products[0], dict) else {}
    lotus_id = enrich._clean(first.get("lotus_id")) or None
    lotus_url = DB_LINKS["LOTUS"].format(lotus_id) if lotus_id else url
    return {
        "hit": True,
        "match": match_type,
        "lotus_id": lotus_id,
        "url": lotus_url,
        "species": sorted(species_set, key=str.casefold),
        "kingdoms": sorted(kingdom_set),
        "pathway": enrich._term(first.get("chemicalTaxonomyNPclassifierPathway")) or None,
        "superclass": enrich._term(first.get("chemicalTaxonomyNPclassifierSuperclass")) or None,
        "class": enrich._term(first.get("chemicalTaxonomyNPclassifierClass")) or None,
    }


# ---------------------------------------------------------------- UniChem helper

def _parse_unichem_sources(sources: list) -> tuple[list[str], dict[str, str], Optional[int]]:
    """Extract unique database shortNames, curated DB IDs, and optional PubChem CID."""
    seen_short: list[str] = []
    seen_low: set[str] = set()
    curated: dict[str, str] = {}
    cid: Optional[int] = None

    for s in sources or []:
        if not isinstance(s, dict):
            continue
        short_raw = str(s.get("shortName") or "").strip()
        short = short_raw.lower()
        val = str(s.get("compoundId") or "").strip()
        if not short:
            continue
        if short not in seen_low:
            seen_low.add(short)
            seen_short.append(short_raw)
        if short == "pubchem" and val.isdigit() and cid is None:
            cid = int(val)
        label = CURATED_UNICHEM.get(short)
        if label and label not in curated and val:
            if label == "ChEBI" and not val.upper().startswith("CHEBI:"):
                val = "CHEBI:" + val
            curated[label] = val
    return seen_short, curated, cid


def _query_unichem(loc: local_scores.LocalScores, timeout: float) -> tuple[list[str], dict[str, str], Optional[int]]:
    """Query UniChem /compounds (exact -> tautomer -> flat), then /connectivity if still empty."""
    tried: set[str] = set()
    for ik in (loc.inchikey, loc.tautomer_inchikey, loc.flat_inchikey):
        if not ik or ik in tried:
            continue
        tried.add(ik)
        sources = resolver._unichem_by_key(ik, timeout)
        if sources:
            return _parse_unichem_sources(sources)

    # Connectivity fallback only when the InChIKey has stereochemistry / isotope / charge layers;
    # for flat neutral molecules (*-UHFFFAOYSA-N), /compounds already covers exact connectivity.
    if loc.inchikey and not loc.inchikey.endswith("-UHFFFAOYSA-N"):
        try:
            body = json.dumps({"type": "inchikey", "compound": loc.inchikey}).encode()
            js = resolver._get_json(f"{resolver.UNICHEM}/connectivity", body, min(timeout, 4.0))
            sources = (js or {}).get("sources") or []
            if sources:
                return _parse_unichem_sources(sources)
        except (resolver._NotFound, resolver.ResolveError):
            pass
    return [], {}, None


# ---------------------------------------------------------------- Scoring & Tier 1-5

def _score_commercial(catalog: int, screening: int, other: int,
                      isomer_cat: int, isomer_any: int) -> tuple[str, int]:
    total = catalog + screening + other
    if catalog >= 1:
        grade = "In-stock catalog"
    elif screening >= 1:
        grade = "Screening / Make-on-demand"
    elif other >= 1 or isomer_cat >= 1 or isomer_any >= 1:
        grade = "Limited vendor"
    else:
        grade = "No listed vendor"

    if catalog >= 10:
        score = min(100, 92 + min(8, (catalog - 10) // 2))
    elif catalog >= 3:
        score = 82 + round(10 * (catalog - 3) / 7)
    elif catalog >= 1:
        score = min(80, 68 + 6 * (catalog - 1) + min(4, total // 5))
    elif screening >= 3 or total >= 5:
        score = min(62, 50 + min(12, total))
    elif total >= 1:
        score = min(48, 32 + total * 4)
    elif isomer_cat >= 1:
        score = 28
    elif isomer_any >= 1:
        score = 18
    else:
        score = 0
    return grade, int(score)


def _score_prior(context: str, lotus_hit: bool, lotus_species_count: int,
                 curated_dbs: dict, unichem_db_count: int,
                 pubchem_flags: list[str], np_score: Optional[float]) -> tuple[int, int]:
    """Return (general_prior_score, context_prior_score) in [0, 100]."""
    db_keys = set(curated_dbs)
    flags = set(pubchem_flags)

    # Structural NP-likeness gives only a small soft nudge (never fakes a database hit)
    np_nudge = 0
    if np_score is not None and np_score > 0.3:
        np_nudge = min(12, int(round((np_score - 0.3) * 5.0)))

    # General prior
    gen = 0
    if lotus_hit:
        gen += 25 + min(20, int(round(12.0 * math.log10(1 + max(1, lotus_species_count)))))
    gen += min(45, len(db_keys) * 9)
    gen += min(15, int(round(8.0 * math.log10(1 + unichem_db_count))))
    if gen == 0:
        gen = min(8, np_nudge)
    gen = min(100, gen)

    if context == "general":
        return gen, gen

    if context == "natural_product":
        score = 0
        if lotus_hit:
            score += 62 + min(28, int(round(20.0 * math.log10(1 + max(1, lotus_species_count)))))
        if "Natural Product" in flags and not lotus_hit:
            score += 35
        if db_keys & {"ChEBI", "KEGG", "HMDB", "LIPID MAPS"}:
            score += min(16, 8 * len(db_keys & {"ChEBI", "KEGG", "HMDB", "LIPID MAPS"}))
        if np_score is not None and np_score > 0.0:
            score += min(10, int(round(np_score * 5.0))) if lotus_hit else np_nudge
        return gen, min(100, score)

    if context == "human":
        score = 0
        if "HMDB" in db_keys:
            score += 45
        if "KEGG" in db_keys:
            score += 20
        if "DrugBank" in db_keys:
            score += 25
        if "LIPID MAPS" in db_keys:
            score += 25
        if "ChEBI" in db_keys:
            score += 12
        if "ChEMBL" in db_keys:
            score += 8
        if "Metabolite" in flags and not (db_keys & {"HMDB", "KEGG", "LIPID MAPS"}):
            score += 20
        if "Drug / Pharmaceutical" in flags and "DrugBank" not in db_keys:
            score += 15
        if lotus_hit and score < 25:
            score += 10
        return gen, min(100, score)

    # exposome
    score = 0
    if "CompTox" in db_keys:
        score += 45
    if "Exposome / Tox" in flags:
        score += 25 if "CompTox" not in db_keys else 15
    if "SureChEMBL" in db_keys:
        score += 15
    if "ChEMBL" in db_keys:
        score += 10
    if "Food / Agrochemical" in flags:
        score += 15
    if "DrugBank" in db_keys:
        score += 10
    score += min(15, int(round(8.0 * math.log10(1 + unichem_db_count))))
    return gen, min(100, score)


def _score_existence(has_cid: bool, has_cas: bool, pmid_count: int, patent_count: int,
                     unichem_db_count: int, same_conn: int, lotus_hit: bool) -> int:
    if not (has_cid or unichem_db_count > 0 or lotus_hit):
        return 0
    score = 0
    if has_cid:
        score += 15
    if has_cas:
        score += 15
    if pmid_count > 0:
        score += min(35, int(round(11.0 * math.log10(1 + pmid_count))))
    if patent_count > 0:
        score += min(25, int(round(7.5 * math.log10(1 + patent_count))))
    if unichem_db_count > 0:
        score += min(15, int(round(10.0 * math.log10(1 + unichem_db_count))))
    if same_conn > 0:
        score += 5
    return min(100, score)


def _assign_tier(
    context: str,
    catalog_n: int,
    screening_n: int,
    other_n: int,
    isomer_cat_n: int,
    has_cid: bool,
    has_cas: bool,
    pmid_count: int,
    patent_count: int,
    unichem_db_count: int,
    lotus_hit: bool,
    lotus_species_count: int,
    curated_dbs: dict,
    pubchem_flags: list[str],
    sc: Optional[float],
    sa: Optional[float],
    online_status: str,
) -> tuple[int, str]:
    """Deterministic, transparent context-aware Tier 1-5 assignment and concise rationale."""
    total_vendors = catalog_n + screening_n + other_n
    in_registry = has_cid or unichem_db_count > 0 or lotus_hit
    db_keys = set(curated_dbs)
    flags = set(pubchem_flags)

    # ---- Tier 1: High (Likely in-stock / common standard)
    strong_catalog = (
        catalog_n >= 3
        or (total_vendors >= 15 and has_cas and catalog_n >= 2 and (pmid_count >= 5 or patent_count >= 10))
    )
    if strong_catalog:
        return 1, f"{catalog_n} catalog vendors ({total_vendors} total)" + (f", {pmid_count:,} PMIDs" if pmid_count else "")

    if context == "natural_product" and lotus_hit:
        if (lotus_species_count >= 5 and (total_vendors >= 1 or pmid_count >= 2)) or (lotus_species_count >= 2 and pmid_count >= 10):
            return 1, f"LOTUS hit ({lotus_species_count} species) with commercial/literature support in Plant/NP context"

    if context == "human" and (db_keys & {"HMDB", "KEGG", "DrugBank", "LIPID MAPS"}):
        if pmid_count >= 10 or catalog_n >= 1:
            matched = ", ".join(db for db in ("HMDB", "KEGG", "DrugBank", "LIPID MAPS") if db in db_keys)
            return 1, f"Curated human/metabolome record ({matched}) with catalog or literature support"

    if context == "exposome" and ("CompTox" in db_keys or "Exposome / Tox" in flags):
        if pmid_count >= 10 or patent_count >= 25 or catalog_n >= 2:
            return 1, "CompTox/exposome record with strong literature, patent or catalog support"

    # ---- Tier 2: Moderate-High (Niche commercial / documented natural or curated)
    if catalog_n >= 1:
        return 2, f"{catalog_n} catalog vendor{'s' if catalog_n != 1 else ''} ({total_vendors} total)"
    if screening_n >= 1 or other_n >= 3:
        return 2, f"{total_vendors} screening/specialty vendor listings"
    if isomer_cat_n >= 1:
        return 2, f"Catalog vendor lists {isomer_cat_n} same-connectivity stereoisomer(s)"
    if lotus_hit:
        return 2, f"Documented natural product in LOTUS ({lotus_species_count} species)"
    if context == "human" and (db_keys & {"HMDB", "KEGG", "DrugBank", "LIPID MAPS"}):
        matched = ", ".join(db for db in ("HMDB", "KEGG", "DrugBank", "LIPID MAPS") if db in db_keys)
        return 2, f"Curated metabolome/clinical database record ({matched})"
    if context == "exposome" and ("CompTox" in db_keys or "Exposome / Tox" in flags):
        return 2, "Listed in CompTox / environmental exposome sources"
    if pmid_count >= 5 or patent_count >= 10 or unichem_db_count >= 3 or (len(db_keys) >= 2 and in_registry):
        return 2, f"Documented across {unichem_db_count} UniChem DBs ({pmid_count:,} PMIDs, {patent_count:,} patents)"

    # ---- Tier 3: Moderate (Known in registry/literature or readily synthesizable)
    if in_registry:
        return 3, "Present in public chemical registries with limited vendor or literature coverage"

    # Uncatalogued (or offline): decide Tiers 3 / 4 / 5 by local synthetic accessibility
    easy_synth = (sc is None or sc <= 2.8) and (sa is None or sa <= 3.5) and (sc is not None or sa is not None)
    hard_synth = (sc is not None and sc > 3.8) or (sa is not None and sa > 5.0)
    prefix = "Online lookups unavailable; " if online_status == "offline" else "Not found in public registries; "
    if easy_synth:
        return 3, prefix + "readily synthesizable by local SCScore and SA_Score"
    if hard_synth:
        return 5, prefix + "high synthetic complexity (SCScore > 3.8 or SA_Score > 5.0)"
    return 4, prefix + "moderate synthetic complexity suggests multi-step synthesis"


# ---------------------------------------------------------------- Main entry point

def assess(smiles: str, context: str = "general", *, timeout: float = 12.0, query_name: Optional[str] = None) -> AvailabilityReport:
    """Run all 4 Availability & Prior layers and return a structured AvailabilityReport."""
    ctx = normalize_context(context)
    loc = local_scores.compute_local_scores(smiles)
    warnings = list(loc.warnings)

    attempted = 0
    succeeded = 0

    def run_online(label: str, fn, default):
        nonlocal attempted, succeeded
        attempted += 1
        before = len(warnings)
        val = enrich._attempt(label, fn, warnings, default)
        if len(warnings) == before:
            succeeded += 1
        return val

    # Step 0: PubChem CID resolution
    cid, cid_match = run_online("PubChem", lambda: _lookup_pubchem_cid(loc, timeout), (None, None))

    # Layer 2a: UniChem (can also supply a PubChem CID if PubChem lookup missed it)
    uc_sources, uc_curated, uc_cid = run_online("UniChem", lambda: _query_unichem(loc, timeout), ([], {}, None))
    if cid is None and uc_cid is not None:
        cid, cid_match = uc_cid, "unichem"

    # Layer 2b: LOTUS
    lotus = run_online("LOTUS", lambda: _query_lotus(loc, timeout), {
        "hit": False, "match": None, "lotus_id": None, "url": None,
        "species": [], "kingdoms": [], "pathway": None, "superclass": None, "class": None,
    })

    # PubChem detail lookups when CID is known
    title: Optional[str] = query_name or None
    cas_numbers: list[str] = []
    syn_ids: dict = {}
    same_conn_cids: list[int] = []
    catalog_vendors: list[str] = []
    screening_vendors: list[str] = []
    other_vendors: list[str] = []
    isomer_catalog_cids: list[int] = []
    isomer_vendor_cids: list[int] = []
    pubchem_flags: list[str] = []
    dep_curated: set[str] = set()
    pmid_count = 0
    patent_count = 0

    if cid is not None:
        if not title:
            title = run_online("PubChem title", lambda: resolver._pc_title(cid, timeout) or None, None)

        syns = run_online("PubChem synonyms", lambda: resolver._pc_synonyms(cid, timeout), [])
        syn_ids = resolver._ids_from_synonyms(syns)
        cas_numbers = syn_ids.get("CAS", [])

        same_conn_cids = run_online("PubChem connectivity", lambda: _pubchem_same_connectivity(cid, timeout), [])

        # Single PUG View Categories call powers both Chemical Vendors (L1) and Depositor Flags (L2)
        cat_payload = run_online("PubChem categories", lambda: _pubchem_categories_payload(cid, timeout), {})
        vendor_names, pubchem_flags, dep_curated = _parse_pubchem_categories(cat_payload)
        catalog_vendors, screening_vendors, other_vendors = enrich._split_vendors(vendor_names)

        # Fallback to up to 3 same_connectivity stereoisomers if exact CID has no catalog (or 0) vendors
        if not catalog_vendors and same_conn_cids:
            for iso_cid in same_conn_cids[:MAX_ISOMER_FALLBACK]:
                iso_payload = enrich._attempt(
                    f"PubChem isomer {iso_cid}",
                    lambda c=iso_cid: _pubchem_categories_payload(c, timeout),
                    warnings,
                    {},
                )
                iso_names, _, _ = _parse_pubchem_categories(iso_payload)
                if iso_names:
                    isomer_vendor_cids.append(iso_cid)
                    iso_cat, _, _ = enrich._split_vendors(iso_names)
                    if iso_cat:
                        isomer_catalog_cids.append(iso_cid)

        # Layer 3: PubMed & Patent cross-references
        pmid_count = run_online("PubChem PubMed", lambda: _pubchem_xref_count(cid, "PubMedID", "PubMedID", timeout), 0)
        patent_count = run_online("PubChem patents", lambda: _pubchem_xref_count(cid, "PatentID", "PatentID", timeout), 0)

    # Merge curated database hits (UniChem IDs > PubChem synonym IDs > PubChem depositor flags)
    curated_dbs: dict[str, Optional[str]] = {}
    for db in CURATED_ORDER:
        if db in uc_curated:
            curated_dbs[db] = uc_curated[db]
        elif syn_ids.get(db):
            curated_dbs[db] = syn_ids[db][0]
        elif db in dep_curated:
            curated_dbs[db] = None

    # Enrich PubChem classification flags from confirmed curated DBs & LOTUS
    if lotus["hit"] and "Natural Product" not in pubchem_flags:
        pubchem_flags.insert(0, "Natural Product")
    if ({"HMDB", "KEGG", "LIPID MAPS"} & set(curated_dbs)) and "Metabolite" not in pubchem_flags:
        pubchem_flags.append("Metabolite")
    if "DrugBank" in curated_dbs and "Drug / Pharmaceutical" not in pubchem_flags:
        pubchem_flags.append("Drug / Pharmaceutical")
    if "CompTox" in curated_dbs and "Exposome / Tox" not in pubchem_flags:
        pubchem_flags.append("Exposome / Tox")

    if succeeded == 0 and attempted > 0:
        online_status = "offline"
        warnings.append("All online database lookups failed; Tier reflects local synthetic complexity only.")
    elif succeeded < attempted:
        online_status = "partial"
    else:
        online_status = "ok"

    # Compute layer sub-scores
    total_vendors = len(catalog_vendors) + len(screening_vendors) + len(other_vendors)
    commercial_grade, commercial_score = _score_commercial(
        len(catalog_vendors), len(screening_vendors), len(other_vendors),
        len(isomer_catalog_cids), len(isomer_vendor_cids),
    )
    gen_prior_score, ctx_prior_score = _score_prior(
        ctx, lotus["hit"], len(lotus["species"]), curated_dbs, len(uc_sources), pubchem_flags, loc.np_score,
    )
    existence_score = _score_existence(
        cid is not None, bool(cas_numbers), pmid_count, patent_count,
        len(uc_sources), len(same_conn_cids), lotus["hit"],
    )

    weights = CONTEXT_WEIGHTS[ctx]
    composite = int(round(
        weights[0] * commercial_score
        + weights[1] * ctx_prior_score
        + weights[2] * existence_score
        + weights[3] * loc.synth_score
    ))

    tier, tier_reason = _assign_tier(
        context=ctx,
        catalog_n=len(catalog_vendors),
        screening_n=len(screening_vendors),
        other_n=len(other_vendors),
        isomer_cat_n=len(isomer_catalog_cids),
        has_cid=cid is not None,
        has_cas=bool(cas_numbers),
        pmid_count=pmid_count,
        patent_count=patent_count,
        unichem_db_count=len(uc_sources),
        lotus_hit=lotus["hit"],
        lotus_species_count=len(lotus["species"]),
        curated_dbs=curated_dbs,
        pubchem_flags=pubchem_flags,
        sc=loc.scscore,
        sa=loc.sa_score,
        online_status=online_status,
    )
    tier_label, tier_summary = TIER_META[tier]

    return AvailabilityReport(
        smiles=loc.smiles,
        inchi=loc.inchi,
        inchikey=loc.inchikey,
        inchikey14=loc.inchikey14,
        tautomer_inchikey=loc.tautomer_inchikey,
        tautomer_inchikey14=loc.tautomer_inchikey14,
        formula=loc.formula,
        mw=loc.mw,
        exact_mass=loc.exact_mass,
        name=title,
        context=ctx,
        context_label=CONTEXT_LABELS[ctx],
        cid=cid,
        cid_match=cid_match,
        same_connectivity_cids=len(same_conn_cids),
        cas_numbers=cas_numbers,
        catalog_vendors=catalog_vendors,
        screening_vendors=screening_vendors,
        other_vendors=other_vendors,
        total_vendors=total_vendors,
        isomer_catalog_cids=isomer_catalog_cids,
        isomer_vendor_cids=isomer_vendor_cids,
        commercial_grade=commercial_grade,
        commercial_score=commercial_score,
        lotus_hit=lotus["hit"],
        lotus_match=lotus["match"],
        lotus_id=lotus["lotus_id"],
        lotus_url=lotus["url"],
        lotus_species_count=len(lotus["species"]),
        lotus_species=lotus["species"][:10],
        lotus_kingdoms=lotus["kingdoms"],
        np_pathway=lotus["pathway"],
        np_superclass=lotus["superclass"],
        np_class=lotus["class"],
        unichem_db_count=len(uc_sources),
        unichem_sources=uc_sources,
        curated_dbs=curated_dbs,
        pubchem_flags=pubchem_flags,
        np_score=loc.np_score,
        general_prior_score=gen_prior_score,
        context_prior_score=ctx_prior_score,
        pmid_count=pmid_count,
        patent_count=patent_count,
        has_cid=cid is not None,
        has_cas=bool(cas_numbers),
        existence_score=existence_score,
        scscore=loc.scscore,
        sa_score=loc.sa_score,
        synth_label=loc.synth_label,
        synth_score=loc.synth_score,
        tier=tier,
        tier_label=tier_label,
        tier_summary=tier_summary,
        tier_reason=tier_reason,
        composite_score=composite,
        weights=weights,
        online_status=online_status,
        warnings=warnings,
    )
