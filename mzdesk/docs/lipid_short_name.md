# Lipid Short Name

Give a lipid shorthand name. Get its LIPID+ and LIPID MAPS names, an illustrative structure and the structure as CXSMILES.

## Supported notations and classes

- **LIPID+ & LIPID MAPS shorthands** across all 305 LIPID+ lipid classes plus `CoQ` (`CoQ1`–`CoQ13`), covering glycerophospholipids, glycerolipids, sphingolipids, fatty acyls, sterols, bile acids and prenols.
- **Common external aliases and syntaxes**:
  - Acyl conjugates: `CoA 16:0`, `Acyl-CoA 16:0`, `FA-CoA 16:0`, `16:0-CoA`, `18:1(9Z)-CoA`, `CoA-16:0`, `Acyl-AMP 16:0`, `16:0-CAR`, `CAR-16:0`, `AcCa 16:0`, `ACar 16:0`, `Acyl-CAR 16:0`.
  - Sterols & bile acid conjugates: `ST 27:1;O`, `ST 24:1;O5`, `ST 24:1;O4;Gly`, `ST 24:1;O4;Tau`, `ST 24:1;O4;Phe` (and all 20 amino-acid conjugates `ST-Ala`–`ST-Xle`, plus `ST-sulf`, `ST-Hex`, `ST-Gly-sulf`, `ST-Tau-sulf`, `CE`/`ChE`/`CholE`).
  - Glycerolipids & phospholipids: `TAG`/`DAG`/`MAG` (including `-O`/`-P`), `PtdCho`/`PtdEtn`/`PtdSer`/`PtdIns`/`PtdGro`/`PtdOH`, `LysoPC-O`/`LysoPE-P`, `PEt`/`PMe`, `LCL`/`LysoCL`, `CDPDAG`/`CDPDG`, `cPA`, `PIP1` and phosphoinositide regioisomer names `PI(3)P`–`PI(3,4,5)P3`, `LPE-N`, `MGCC`.
  - Sphingolipids, FAHFA & prenols: `LysoSM`/`SPC`, `C1P`/`Cer1P`, `Sulfatide`, `MIP2C`, Shorthand 2020 `S1P 18:1;O2` / `Sph 18:1;O2`, nested FAHFA `FAHFA 18:0;9O(FA 16:0)` and `FA 18:0;9O(FA 16:0)`, and `UQ10`/`CoQ-10`/`Co(Q10)`.
- **Illustrative structures**: 198 of 306 classes have verified 2D structure templates — including all non-oligosaccharide classes (`CoA`, `AMP`, `VAE`, `CoQ`, all 28 sterol / bile-acid / `ST-<AA>` classes, all 23 `FA-<AA>` / lipoamino-acid / cysteinyl-leukotriene classes, all glycerophospholipids including `PT`, `PnC`, `PnE`, `CDP-DAG`, `CPA`, `PG-phos`, `PA-phos`, `CL-lyso2`, `BMP-oacyl`, `PIM1`–`PIM6`, `As-PL`, `TG-oacyl`, `WD`, `SM-lyso`, `SL`, `SHexCer`, `M(IP)2C`, `AHexCer`) plus 20 canonical gangliosides and globosides (`Gb3`, `GM4`, `GM3`–`GT3`, `GA2`, `GM2`–`GT2`, `GA1`, `GM1`–`GP1`). Only complex multi-branch oligosaccharide glycosphingolipids (`Cer-Hex4+` with 4–15 sugar residues) remain name-only because they have no single representative 2D scaffold.

## Results

### LIPID+

- Chains in ascending carbon number, double bonds and oxygen/modifications (ether chain first at L3), no sn positions. A level is — when the name does not give it.

### LIPID MAPS

- LIPID MAPS shorthand. A name is — when it cannot be written from this input; the ? gives the reason.

### Illustrative structure

- One structure that fits the name, built from templates. Shaded parts are assumed: the name does not give them.
- C=C positions, C=C geometry and OH/ester positions written in the name are drawn. `PC 18:1(11Z)/16:0` has its C=C at C11; `FA 18:1(9Z);12OH` is ricinoleic acid; `FAHFA 18:0;9O(FA 16:0)` places the ester at C9.
- A C=C whose position is written without geometry is drawn Z (the sphingoid base C4=C5 is drawn E), and **Assumptions** says so. A C=C whose position is not written is shaded and drawn the same way.
- When a chain's positions cannot be used, as in `FA 18:1(20Z)`, that chain gets the default positions and **Assumptions** names it.
- Group positions work for OH (and nested ester `;nO(FA ...)` on `FAHFA` and `TG-oacyl`) only. Names with oxo, Ep, OOH or COOH positions are not accepted.
- For sterols, bile acids (`ST`, `ST-<AA>`, `ST-sulf`, `ST-Hex`), PIMs and gangliosides, a canonical biological skeleton and substituent placement are drawn and explicitly noted under **Assumptions**.

### Structure as CXSMILES

- **Illustrative**: the drawn structure as plain SMILES, which is a CXSMILES with no `|...|` part, so any SMILES reader takes it. Defaults fill what the name does not give.
- **From the name**: only what the name gives. When the name gives everything (for example `CoA 16:0`, `18:1(9Z)-CoA`, `CoQ10` or `FAHFA 18:0;9O(FA 16:0)`), it is the same as **Illustrative**.
- C=C geometry not given: the C=C has no `/` or `\`.
- C=C positions not given: the C=C carbons and the end CH3 are fixed, and each CH2 stretch between them is an `Sg:n` run with its own label. `constrain(a+b=14)` gives the chain's CH2 total; a run can be 0. `FA 18:1` is `CCC=CCC(=O)O |Sg:n:1:a:ht,Sg:n:4:b:ht| constrain(a+b=14)`.
- Group position not given: the group is a separate `*` part (`*O` for OH, `*=O` for oxo, `*OO` for OOH) with an `m:` bond to the carbons that can carry it.
- sn order not given (`_`): the glycerol oxygens that can carry a chain get `$sn1$`, `$sn2$` … labels, and `swappable(sn1,sn2)` says the chains can be exchanged. Glycerol C2 then has no configuration. Ether chains stay at sn-1. When nothing can be exchanged (the same chain on every position, or one position left after the ether chain), there are no labels and glycerol C2 keeps its natural configuration.
- `Sg:`, `m:` and `$...$` are standard CXSMILES. `constrain(...)` and `swappable(...)` follow the [LipidOracle notation](https://zamboni-lab.github.io/lipidoracle/nomenclature.html); other software may drop them.
- **From the name** is missing when the string would say more than the name. The page gives the reason, for example: only the sum composition (`PC 34:1`), an assumed sterol/bile-acid or glycan scaffold (`ST 24:1;O4;Phe`, `GM3 d18:1/16:0`, `SHexCer d18:1/16:0`), no sugar named (`HexCer`), a sugar the template does not draw (`GalCer`), a FAHFA with two OH (which one carries the ester is not given), an epoxide or COOH without a position, or positions that cannot be used (`FA 18:1(20Z)`).
