# Non-MS Detection

Give a compound and a mobile phase. Get how well UV/PDA, fluorescence (FLD) and universal detectors (CAD / ELSD / RI) suit it. Rule-based.

## Inputs

- **Mobile phase**: Four common HPLC / LC-MS choices — Water/acetonitrile + formic acid (default volatile, 210 nm cutoff), Water/acetonitrile + phosphate (non-volatile, 200 nm cutoff), Water/acetonitrile + TFA (volatile, 205 nm cutoff), or Water/methanol + formic acid (volatile, 215 nm cutoff).

## Results

### Detectors

- `yes` = good, `partial` = possible, `no` = poor.
- **UV/PDA**: chromophore strength and estimated λmax (`strong`: aromatic or ≥ 2 conjugated π units; `weak`: isolated C=O, C=C, amide, etc.; `none`: no π system).
- **FLD**: native fluorescence (`likely` / `possible` / `unlikely`).
- **CAD / ELSD**: requires both non-volatility and a **volatile mobile phase**. Selecting non-volatile phosphate buffer automatically downgrades CAD and ELSD to `no` (poor).
- Rules and thresholds: `mzdesk/platform_fit/non_ms_rules.py`.

### Chromophores

- Blue: strong, amber: weak; numbers are atom indices (from 1 as in SMILES).

### Run notes

- Fluorescence is a structural alert only: quantum yield depends on solvent, pH and quenchers.
- λmax values are class rules, not predictions (±10–20 nm); ionization can shift phenols, anilines, acids and pyridines by 20–50 nm.
- RI detection limits are typically in the µg range (100–1000× worse than UV for a strong chromophore) and require isocratic elution.
- CAD and ELSD need a volatile mobile phase (formic acid, acetic acid, TFA, ammonium formate/acetate; no phosphate).
