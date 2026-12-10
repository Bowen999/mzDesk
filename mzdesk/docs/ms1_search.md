# Mass Search

Give a precursor m/z, and optionally an isotope pattern. Get the database compounds that match.

## Inputs

- **Precursor m/z**: Observed m/z, ion mode and adduct. Positive adducts include `[M+H]+`, `[M+Na]+`, `[M+K]+`, `[M+NH4]+`, `[M]+`, `[M+H-H2O]+`, `[M+H-2H2O]+`, `[M+ACN+H]+`, `[2M+H]+` and `[M+2H]2+`; negative adducts include `[M-H]-`, `[M+Cl]-`, `[M+HCOO]-`, `[M+CH3COO]-`, `[M]-`, `[M-H-H2O]-`, `[M-H-CO2]-`, `[2M-H]-` and `[M-2H]2-`. **Auto** tries every adduct of the ion mode.
- **Tolerance unit**: Relative **ppm** (up to 100 ppm) or fixed **Da** (up to 1 Da, useful for unit-mass instruments).
- **MS1 isotope pattern (optional)**: Peak list (`m/z intensity` per line) used to score, rank and filter formula groups; reveals the **Resolution** and **Isotope score threshold** controls.

## Results

### Summary

- **Compounds**: Counted per 2D connectivity — stereoisomers sharing the first 14 characters of their InChIKey are folded into one row.
- **Formulas**: Different molecular formulas among the passing hits.
- **Closest hit**: The compound with the smallest |Δ ppm| (or top-ranked group when an isotope pattern is given); among equals, one listed in a chosen database comes first.
- **Databases searched**: Compounds PubChem finds in the mass window, per database (before the 100-per-database limit).

### Isotope comparison · top group

- Shown when an MS1 isotope pattern is given and at least one group passes the threshold.
- Mirror plot comparing the observed MS1 spectrum (up) with the theoretical isotope pattern of the top-ranked passing group (down).

### Exact-mass hits

- Every database is searched through PubChem, so hits come from PubChem's copy of each database (HMDB, DrugBank, ChEBI, KEGG, LIPID MAPS; NORMAN is its Suspect List Exchange, which includes SusDat).
- One group per formula and adduct. Δ ppm = (observed m/z − theoretical m/z) / theoretical m/z × 10<sup>6</sup>; the theoretical m/z comes from the compound's monoisotopic mass and the adduct, as on the Theoretical page.
- Each hit is filtered for chemical feasibility: a compound only matches adducts its formula can actually form (for example, a formula without oxygen cannot form a water or CO<sub>2</sub> loss). Permanently charged ions (such as choline or carboxylate anions) match only their exact charge state (`[M]+` or `[M]-`). Under **Auto**, each compound is listed once under its best-fitting adduct.
- Compounds sharing the same 2D InChIKey (first 14 characters) are folded into one row with stereoisomer notes. Hover a compound name to preview its 2D structure.
- At most 100 compounds are listed per database. PubChem alone can have thousands: compounds deposited by more PubChem sources come first (depositor count), then lower CIDs (older, usually better known).
- IDs are the databases' own IDs, taken from PubChem cross-references; PubChem has no ID for NORMAN.
- Without an MS1 pattern, groups are ordered closest first (|Δ ppm|). With an MS1 pattern, each group's theoretical pattern (IsoSpecPy, merged to the chosen resolution) is compared against the observed peaks: theoretical peaks are matched strongest-first to the most intense observed peak within the mass tolerance (Unit mass: 0.5 Da), each observed peak used at most once, and unmatched theoretical peaks count as 0.
- The isotope score (`0–1`) is the Jensen-Shannon similarity between the normalized theoretical and observed distributions. Unmatched observed peaks inside the candidate's isotope envelope (at least 2 % of the strongest matched peak) are penalized, helping distinguish Cl, Br, B, S and carbon count; peaks outside the envelope are ignored.
- When MS1 is provided, groups are ranked by isotope fit and mass accuracy. Groups below the threshold are hidden; groups whose formula cannot be scored (e.g. isotope labels) are kept and marked N/A.
