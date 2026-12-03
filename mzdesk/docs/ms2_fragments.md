# Fragment Explanation

Give a candidate structure and an MS2 spectrum. Get the peaks the structure explains and the fragment behind each (MetFrag).

## Inputs

- **Precursor m/z (optional; blank = theoretical)**: Blank = theoretical m/z from the structure and adduct. A measured value is used for neutral losses and a mismatch warning.
- **MS2 spectrum**: The measured MS2 spectrum; MetFrag annotates its peaks.
- **Tree depth (bond cleavages)**: Bond cleavages considered by MetFrag; higher is slower and can over-explain.

## Results

### Observed spectrum

- Hover a peak: fragment formula, Δ ppm, neutral loss and fragment structure.
- Click an explained peak in the spectrum, or any fragment structure in the **Peaks** table, to open an enlarged detail modal with a zoomable, draggable vector 2D structure (100%–250%) above a single grouped table of peak measurements, formula and SMILES.

### Run notes

- Where the same fragment fits several places (symmetric or repeated units), the drawing marks the one whose hydrogen counts agree best; the card says how many other places fit equally well.
- A fragment is not placed on the structure when it has no fit or its atoms do not match the ion formula; the fragment's own structure is drawn instead.
