# Ionization

Give a compound and a mobile-phase pH. Get the better ESI polarity for LC-MS, **LC-APCI / APPI** gas-phase suitability, and whether EI works for GC-MS.

## Results

### Ionization

- **Polarity**: the better ESI mode (`+`, `−`, or `both`); `poor` = weak in both.
- **ESI+ / ESI−**: qualitative strength (`strong` / `moderate` / `weak`) at the chosen pH from MolGpKa sites (with structural adjustments) and functional-group rules.
- **APCI / APPI**: screens low-polarity molecules (`APCI+`, `APCI−`, `APCI±`, `APPI`) that ionize cleanly in gas-phase corona discharge or photoionization even when ESI is weak.
- **EI** and **M+•**: GC amenability and molecular-ion visibility predicted by NEIMS. When GC requires derivatization (`after derivatization`), M+• is predicted on the actual TMS or MeOx+TMS derivative rather than the underivatized parent.
- Thresholds: `mzdesk/platform_fit/ionization_rules.py` and `mzdesk/platform_fit/apci_rules.py`.

### Ionizable sites

- Coral: acid site. Teal: base site. Violet: both. Label: atom and pKa (acids above pKa 10 are omitted).

### Run notes

- Solution pKa carries an error of about one unit; gas-phase proton affinity and droplet chemistry can shift weak bases and acids at low pH.
- Response strength is qualitative (relative to typical small molecules), not absolute sensitivity or matrix suppression.
- NEIMS M+• intensity is a neural-network prediction and is more uncertain for single peaks than for full spectral patterns; where NEIMS weights are missing or out of domain, a rule of thumb is used.
- A permanent positive charge makes ESI+ strong at any pH; phosphocholine lipids (PC / SM) also respond moderately in ESI− as formate/acetate anion adducts.
