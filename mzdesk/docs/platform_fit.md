# Platform

Give a compound (or a batch list). Get which analytical platforms suit it: **RP LC-MS**, **HILIC LC-MS**, **Lipidomics**, **CIL Metabolomics**, **LC-APCI / APPI** and **GC-MS**.

## Results

### Platform

- Rule-based screen of six lab platforms, not a measurement.
- **Yes**: expected to work directly. **Partial**: possible, conditional, or after derivatization. **No**: not expected. The `?` on each tile explains the rule hits.
- **RP LC-MS** and **HILIC LC-MS** evaluate retention from pH-dependent logD (MolGpKa finite-ion partition model) combined with ESI response.
- **CIL Metabolomics** remains a first-class tile showing open chemical isotope labelling channels (amine/phenol, hydroxyl, carboxyl, carbonyl).
- **LC-APCI / APPI** screens gas-phase ionization for low-polarity molecules (sterols, fat-soluble vitamins, PAHs, carotenoids) that respond poorly in ESI.

### Why and how

- Shown when CIL Metabolomics or GC-MS applies. Choosing a reagent highlights only its reactive sites and shows the complete substrate and product structures, expected ion, monoisotopic mass and product SMILES actions.

### Batch mode

- Switch to **Batch list** to screen multiple compounds at once (hosted limit: up to 100 SMILES / InChI or 30 names; local limit: up to 500 SMILES / InChI or 100 names) with CSV and TSV export.
