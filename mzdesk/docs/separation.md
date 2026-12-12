# Separation

Give a compound and a mobile-phase pH (or a batch list). Get the dominant charge, finite-ion logD and suitable separation modes (pKa from MolGpKa with structural adjustments).

## Results

### Interactive pH explorer

- Drag the pH slider, type a value, or pick a common LC-MS buffer preset (2.7 FA, 3.2 NH₄FA+FA, 4.7 NH₄OAc+AcOH, 6.8 NH₄OAc, 9.5 high-pH) to update logD, dominant charge, fraction neutral, the curve marker and all five separation modes immediately without re-running the server.

### pH behaviour

- **logD at pH**: logP (Crippen) combined with the finite ionic-partition model across all charge microstates (so permanently charged surfactants like PFOS or zwitterionic lipids like POPC keep realistic logD values instead of collapsing to −∞).
- **Dominant charge state**: Most probable net charge at this pH, summed over the predicted sites (a zwitterion is net 0).
- **Fraction neutral**: Share of the molecules with no charge at all; a zwitterion counts as charged.

### logD and net charge vs pH

- Solid line, left axis: logD. Dashed line, right axis: net charge. Dotted line: chosen pH.

### Ionizable sites on the structure

- Coral: acid site. Teal: base site. Violet: both. Label: atom and pKa.

### Separation mode

- Five chromatographic modes: **RP**, **Polar-RP (T3 / PFP)**, **HILIC**, **Ion-pair**, and **Mixed-mode / IEX** (thresholds: `mzdesk/platform_fit/separation_rules.py`).
- Stereocentres are reported as a note rather than a mode chip; size-exclusion (SEC) is only shown for macromolecules (MW > 5000).
- Green: good. Amber: possible. Grey: poor. Hover or click a mode for its reason.

### Run notes

- Structural post-adjustments handle phosphate/phosphonate di-OH pKa2 coupling, aryl-piperazine N coupling, strong guanidine/biguanide pseudo-acid NH filtering, and boronic acid / benzoxaborole B–OH sites.
- Base sites on amide, sulfonamide and pyrrole-type aromatic N are dropped as not basic.
- Predicted pKa values carry errors of about one unit, sometimes more (`validation/molgpka`).
- A site is more than 99 % one form outside pKa ± 2. Near a site's pKa a small pH shift changes charge and retention, so buffer well or move away from that pKa.
