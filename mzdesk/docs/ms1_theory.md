# Theoretical

Give a compound or formula and an adduct. Get the precursor m/z and the isotope pattern.

## Inputs

- **Compound or formula**: Enter a name/ID, draw a structure, paste SMILES/InChI, or switch to the dedicated **Formula** mode. **Formula** mode parses formulas locally with no online lookup and supports neutral formulas, no-digit formulas (such as `CO` or `HCl`), and charged formulas (such as `C5H14NO+` or `C2H3O2-`; choose `[M]+` or `[M]-` when the input is already the observed ion).
- **Adduct**: Supports positive (`[M+H]+`, `[M+Na]+`, `[M+K]+`, `[M+NH4]+`, `[M]+`, `[M+H-H2O]+`, `[M+H-2H2O]+`, `[M+ACN+H]+`, `[2M+H]+`, `[M+2H]2+`) and negative (`[M-H]-`, `[M+Cl]-`, `[M+HCOO]-`, `[M+CH3COO]-`, `[M]-`, `[M-H-H2O]-`, `[M-H-CO2]-`, `[2M-H]-`, `[M-2H]2-`) adducts, including `[M]-` and doubly charged ions (`[M+2H]2+`, `[M-2H]2-`).
- **Resolution**: Sets how fine-structure isotope peaks are merged:
  - **Orbitrap 60k / 120k / 240k**: resolving power referenced to m/z 200, scaling as R(m/z) = R<sub>200</sub> × √(200 / m/z).
  - **FT-ICR 200k**: resolving power referenced to m/z 200, scaling as R(m/z) = R<sub>200</sub> × (200 / m/z).
  - **Q-TOF 30k**: constant resolving power across m/z.
  - **Unit mass**: merges peaks by nominal mass.

## Results

### Theory

- **Precursor m/z**: m/z of the ion made of the most abundant isotope of each element (M), as the Mass Search page uses it.

### Isotope pattern

- Computed with IsoSpecPy from the ion formula (isotope fine structure), then merged to the chosen resolution: fine-structure peaks are clustered strongest-first within the local FWHM (`m/z ÷ R(m/z)`), producing intensity-weighted m/z and summed abundance; **Unit mass** merges by nominal mass.
- M is the ion with the most abundant isotope of every element (<sup>11</sup>B, <sup>79</sup>Br, <sup>35</sup>Cl …). Lighter peaks are M−1 (e.g. <sup>10</sup>B).
- Peaks that stay apart at the chosen resolution carry (a), (b) after the label. Peaks below 0.1 % of the largest are dropped.

### Theoretical isotope pattern

- Hover a peak for its m/z and relative abundance.
