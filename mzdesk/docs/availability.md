# Availability & Prior

Give a compound and choose a sample context. Get a four-layer assessment of commercial availability, natural-product and metabolite prior, public registry and literature existence, and local synthetic complexity, summarized into a context-aware Tier 1–5.

## Inputs

- **Compound**: Enter a structure in **Name / ID / Formula**, **SMILES / InChI**, or **Draw** mode. Multi-part salts are stripped to the largest fragment, and canonical tautomer and connectivity InChIKeys are generated locally for fallback matching.
- **Sample context**: Adjusts layer weights and Tier 1–2 criteria while always displaying raw evidence from all four layers:
  - **General / Standard library** (35% commercial, 25% prior, 25% existence, 15% synthesis): balanced for general reference standards.
  - **Plant / Natural product** (20% commercial, 45% prior, 25% existence, 10% synthesis): prioritizes LOTUS natural-product records and species breadth.
  - **Human / Clinical metabolome** (25% commercial, 40% prior, 25% existence, 10% synthesis): prioritizes HMDB, KEGG, LIPID MAPS and DrugBank records.
  - **Environmental / Exposome** (25% commercial, 35% prior, 30% existence, 10% synthesis): prioritizes CompTox, SureChEMBL and exposome or toxicology depositors.

## Results

### Summary

- **Priority tier**: Context-aware **Tier 1** (highest) to **Tier 5** (lowest), with the tier label and composite 0–100 score.

| Tier | Label | Meaning |
|---|---|---|
| Tier 1 | High | Likely in-stock catalog standard, or strongly supported biological or exposome record in the chosen context. |
| Tier 2 | Moderate-High | Screening or specialty vendor, stereoisomer catalog match, or documented natural-product or curated database record. |
| Tier 3 | Moderate | Present in public chemical registries with limited coverage, or uncatalogued but readily synthesizable locally. |
| Tier 4 | Low | Not found in public registries, with moderate synthetic complexity suggesting multi-step synthesis. |
| Tier 5 | Very Low | Not found in public registries, with high synthetic complexity (SCScore > 3.8 or SA_Score > 5.0). |

- **Commercial availability**: Grade from PubChem Chemical Vendors (**In-stock catalog**, **Screening / Make-on-demand**, **Limited vendor**, or **No listed vendor**) with vendor counts by category, or stereoisomer catalog hits when no exact listing exists.
- **Literature & patents**: Unique PubMed (PMID) and patent counts linked to the matched PubChem CID, with the CID and CAS Registry Number when available.
- **Synthetic complexity**: Local label (**Easy**, **Moderate**, **Challenging**, **Hard**) from SCScore (1–5) and RDKit SA_Score (1–10); lower values indicate easier synthesis.

### 2D depiction and 4-layer profile

- **2D depiction** draws the standardized input structure.
- **4-layer profile** plots the 0–100 sub-score of each layer side by side with the active context weight shown on each bar: **L1 · Commercial**, **L2 · Bio / NP prior**, **L3 · Existence**, and **L4 · Synthesis**.

### Evidence breakdown

- One row per layer with its status badge, 0–100 sub-score, context weight, and raw evidence summary:
  - **L1 · Commercial**: PubChem Chemical Vendors split into catalog, screening/make-on-demand, and other vendors; checks up to 3 same-connectivity stereoisomers if no exact catalog vendor is found.
  - **L2 · Bio / NP prior**: LOTUS natural-product records (exact InChIKey, then 14-character connectivity fallback), curated databases via UniChem and PubChem depositors (HMDB, KEGG, ChEBI, LIPID MAPS, DrugBank, CompTox, ChEMBL, SureChEMBL), and local RDKit NP_Score (−5 to +5).
  - **L3 · Existence**: PubChem CID (exact, tautomer, connectivity, or SMILES fallback), CAS numbers, PubMed count, patent count, and UniChem cross-database breadth.
  - **L4 · Synthesis**: Bundled SCScore (Coley et al. 2018, 1–5) and RDKit SA_Score (Ertl & Schuffenhauer 2009, 1–10), both computed locally.

### Matched databases & vendors

- Lists the matched registry identifiers (PubChem CID, CAS, InChIKey), LOTUS accession with reported species and NPClassifier taxonomy, curated database links, UniChem cross-references, PubChem depositor classifications, and grouped PubChem vendor listings.

### Context & caveats

- Lists the active context weights, the rule that assigned the Tier, and any tautomer or connectivity fallback match.
- A PubChem vendor listing is a link-out, not a guarantee of in-stock supply, purity, or certified standard grade.
- SCScore and SA_Score measure general synthetic complexity only; full multi-step retrosynthesis is not run here.
- Hard-to-synthesize natural products are not penalized when biologically documented: complex scaffolds recorded in LOTUS or curated bio-databases still receive Tier 1–2 priority even with high SCScore or SA_Score.
- When public database lookups are unavailable or offline, local synthetic complexity still runs and Tiers 3–5 reflect Layer 4 alone.
