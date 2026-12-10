# Formula Annotation

Give a precursor m/z. Add an MS1 isotope pattern and an MS2 spectrum to sharpen the ranking. Get ranked molecular formulas (BUDDY).

## Inputs

- **Precursor m/z**: Required unless the MS2 spectrum header carries it. BUDDY supports m/z 1–1500. Under **Auto**, BUDDY evaluates and ranks all adducts of the chosen ion mode (`[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M+K]+`, `[M+H-H2O]+` in positive mode; `[M-H]-`, `[M+Cl]-`, `[M+HCOO]-`, `[M+CH3COO]-`, `[M+Br]-` in negative mode) using MS2 diagnostic signals, isotope fit, mass accuracy and adduct priors.
- **MS1 isotope pattern (optional)**: Peak list (`m/z intensity` per line) around the precursor. Must include at least two peaks: the precursor within the MS1 tolerance and at least one isotope peak in M+1 to M+4 (0.5–4.5 Da above the precursor). Single-peak, missing-precursor or precursor-only MS1 lists are ignored with a warning.
- **Instrument**: Choose **Orbitrap** (5 / 10 ppm), **Q-TOF** (10 / 20 ppm), **FT-ICR** (2 / 5 ppm), or **Custom** to set explicit **MS1 tolerance (ppm)** and **MS2 tolerance (ppm)** values.
- **Formula (optional)**: If given, formula ranking is skipped and the supplied neutral formula (no charge) is used to explain the MS2 spectrum. When an MS1 isotope pattern is also supplied, its MS1 isotope similarity is computed for that formula with IsoSpecPy. Clear this field to rank candidates with BUDDY.
- **Include halogens (F, Cl, Br, I)**: Only used when **Formula** is blank; widens BUDDY's element search.
- **Explain MS2 with candidate #**: Only used when **Formula** is blank; chooses which ranked candidate (1–10) is used to annotate the MS2 spectrum and fragment table.

## Results

### Formula candidates

- Lists ranked candidates with an **Adduct** column (showing the adduct for each candidate under **Auto**, or the chosen adduct), theoretical m/z, Δ ppm, BUDDY probability, FDR and MS1 isotope similarity.

### MS2 fragment formulas · selected candidate

- Shows explained (dark) and unexplained (light) MS2 peaks for the selected candidate (from **Explain MS2 with candidate #**, or the input **Formula**) with interactive hover cards and zoom-adaptive peak labels.
- Hover a peak for its fragment formula, Δ ppm, neutral loss (mass and formula) and alternative fits.

### MS2 fragments

- Lists each MS2 peak with its best-fitting subformula, Δ ppm, neutral loss mass, **NL formula** (neutral loss formula) and **Other fits**.
- Subformula assignment prefers even-electron ions and supports saturated even-electron ions down to RDBE ≥ −0.5 (such as the phosphocholine headgroup ion at m/z 184.0733, `C5H15NO4P+`).
