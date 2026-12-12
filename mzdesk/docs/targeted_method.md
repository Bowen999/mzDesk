# Targeted Method

Give one compound (or switch to **Batch list** for multiple compounds). Get a rule-based method sheet: can it be measured, platform, column, mobile phase / pH, polarity, main ion, theoretical `m/z`, derivatization, non-MS alternative and published methods — plus downloadable CSV and TSV exports.

## Inputs

- **Compound**: Name, database ID, SMILES or InChI.
- **pH**: Mobile-phase pH. Leave blank (`Auto`) to match the typical aqueous pH of the chosen mobile-phase additive (e.g. 2.7 for formic acid, 6.8 for ammonium acetate, 9.5 for ammonium bicarbonate / NH₄OH).
- **Mobile-phase additive**: 9 common LC-MS mobile phases (including formic/acetic acid, buffered ammonium formate/acetate, high-pH ammonium bicarbonate/NH₄OH, TFA 0.1%, or None).
- **Sodium / potassium present**: Controls whether `[M+Na]+` / `[M+K]+` adducts are included in Step 5.
- **Instrument**: `Any` (best platform overall, including LC-ESI, LC-APCI / APPI, or GC-MS), `LC-MS (ESI)`, `LC-MS (APCI / APPI)`, or `GC-MS`.

## Results

### Method sheet & batch mode

- Single-compound runs produce a 9-step transparent audit trail, a 10-row method sheet, and 1-click **CSV / TSV** downloads.
- **Batch list** mode screens multiple compounds into a single filterable summary table (including main ion, theoretical `m/z`, second ion, platform, column, verdict and warnings) with full **CSV / TSV** export and 1-click open in Single mode.
  - Hosted limit (`mzdesk.com`): up to **100** SMILES / InChI or **30** names per batch.
  - Local limit: up to **500** SMILES / InChI or **100** names per batch.

### Run notes

- The method sheet is a rule-based starting point built from the nine steps — it does not predict quantitative limits of detection, matrix suppression or MS/MS instrument parameters.
- A structure without carbon is outside the organic small-molecule rules: inorganic ions are usually measured by ion chromatography or ICP-MS.
