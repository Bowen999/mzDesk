# Identity

Give a compound. Get its names, database IDs, synonyms, classification and background.

## Results

For commercial vendor availability, natural-product and curated database prior, literature counts, and synthetic complexity, see [Availability & Prior](/docs/availability).

### Classification

- ClassyFire and LOTUS records are source annotations; NPClassifier is a natural-product-oriented structure classifier.
- LIPID MAPS rows appear for LMSD records. mzDesk rows come from the local lipid / metabolite rules. Different systems need not agree.

### Origin

- Evidence of association or occurrence, not proof of exclusive origin. Human-associated records do not by themselves prove endogenous biosynthesis.

### Pathways

- KEGG, Reactome and HMDB / SMPDB annotations. Reactome uses the numeric ChEBI identifier and human pathway projection.

### Biofluid concentrations

- Read from a local HMDB XML only; values are never inferred. Set MZDESK_HMDB_XML to the unzipped HMDB metabolites XML path.
- Normal ranges depend on cohort, matrix, method and units. Check the linked HMDB record before reuse.

### Species

- Reported species-level LOTUS occurrences, deduplicated across taxonomic providers. Absence of a row is not evidence of absence.

### GHS safety

- Reporter-specific GHS classifications from PubChem. Reports can differ by jurisdiction, impurities and additives.

### Run notes

- Human-associated means an HMDB metabolite record exists.
- When no exact stereoisomer matches, UniChem IDs are matched on the first InChIKey block (connectivity only) and may belong to a stereoisomer.
