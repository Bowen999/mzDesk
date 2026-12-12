# Adducts

Give a compound, an ion mode, a mobile-phase additive and an optional pH (or a batch list). Get the expected ESI ions, strongest first. Rule-based: pKa sites (MolGpKa) and lipid class conventions.

## Inputs

- **Mobile phase additive**: 9 common LC-MS mobile phases — Formic acid, Ammonium formate + Formic acid, Ammonium formate, Ammonium acetate + Acetic acid, Ammonium acetate, Acetic acid, Ammonium bicarbonate / NH₄OH, TFA (0.1%), or None.
- **Mobile phase pH (optional)**: Leave blank to use the typical aqueous pH of the chosen additive, or enter a custom pH (e.g. when buffering ammonium formate/acetate at a specific pH).

## Results

### Ions

- Ranked by expected intensity: a rule score (`high` / `medium` / `low`), not a measured intensity.
- TFA (0.1%) triggers an explicit ESI− ion-suppression penalty and warning.

### Run notes

- Solution ionization only fine-tunes the scores (× 0.8–1): in ESI, acids still give `[M-H]-` from acidic eluents and bases give `[M+H]+` from neutral ones.
- Lipid classes use class conventions (LIPID MAPS / MS-DIAL / LipidSearch practice) instead of the pKa rules.
- Exact `m/z` and ion formulas use `mzdesk.ms1.isotopes.ion_mz` (the same engine as Theoretical, supporting elements such as B and Se).
- Matrix suppression (beyond TFA), source settings and concentration are not modelled; dimers (`[2M+X]`) are concentration dependent.
- Batch mode supports up to 100 SMILES / 30 names hosted (500 SMILES / 100 names locally) with CSV and TSV export.
