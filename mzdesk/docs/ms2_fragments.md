# Fragment Explanation

Give a candidate structure and an MS2 spectrum. Get the peaks the structure explains and the fragment behind each (MetFrag).

## Inputs

- **Precursor m/z (optional; blank = theoretical)**: Blank = theoretical m/z from the structure and adduct. A measured value is used for neutral losses and a mismatch warning. Supports 10 native MetFrag adducts (`[M+H]+`, `[M+Na]+`, `[M+K]+`, `[M+NH4]+`, `[M]+`, `[M-H]-`, `[M+Cl]-`, `[M+HCOO]-`, `[M+CH3COO]-` and `[M+Na-2H]-`) plus 5 proxy adducts (`[M+H-H2O]+`, `[M+H-2H2O]+`, `[M+C3H10N]+`, `[M+2Na-H]+` and `[M-CH3]-`).
- **MS2 spectrum**: The measured MS2 spectrum; MetFrag annotates its peaks.
- **Tree depth (bond cleavages)**: Bond cleavages considered by MetFrag; higher is slower and can over-explain.

## Results

### Observed spectrum

- Hover a peak: fragment formula, Δ ppm, neutral loss and fragment structure.
- Click an explained peak in the spectrum, or any fragment structure in the **Peaks** table, to open an enlarged detail modal with a zoomable, draggable vector 2D structure (100%–250%) above a single grouped table of peak measurements, formula and SMILES.

### Run notes

- Where the same fragment fits several places (symmetric or repeated units), the drawing marks the one whose hydrogen counts agree best; the card says how many other places fit equally well.
- A fragment is not placed on the structure when it has no fit or its atoms do not match the ion formula; the fragment's own structure is drawn instead.
- For `[M+NH4]+`, `[M+Na]+`, `[M+K]+` and `[M+2Na-H]+` spectra, a sequential protonated (`[M+H]+`) companion MetFrag pass also checks peaks left unannotated or matched adduct-free so `-NH3` (`[M+H]+`), `[DAG+H]+` and protonated headgroup ions (such as PC `184.0733` and PE `142.0264`) are explained cleanly without overwriting ammoniated, sodiated or potassiated fragments.
- `[M+Na-2H]-` runs natively in MetFrag. The five non-native proxy adducts (`[M+H-H2O]+`, `[M+H-2H2O]+`, `[M+C3H10N]+`, `[M+2Na-H]+` and `[M-CH3]-`) annotate peaks below the active precursor (or below `[M+H]+` for `[M+C3H10N]+`) in `[M+H]+`, `[M+Na]+`/`[M+H]+` or `[M-H]-` mode with a run warning; for `[M-CH3]-` on neutral choline zwitterions, one N-methyl is removed in silico so MetFrag's `[M'-H]-` ion matches the exact `[M-CH3]-` precursor.
