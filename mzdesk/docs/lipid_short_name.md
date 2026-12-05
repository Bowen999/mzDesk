# Lipid Short Name

Give a lipid shorthand name. Get its LIPID+ and LIPID MAPS names, an illustrative structure and the structure as CXSMILES.

## Results

### LIPID+

- Chains in ascending carbon number, double bonds and oxygen/modifications (ether chain first at L3), no sn positions. A level is — when the name does not give it.

### LIPID MAPS

- LIPID MAPS shorthand. A name is — when it cannot be written from this input; the ? gives the reason.

### Illustrative structure

- One structure that fits the name, built from templates. Shaded parts are assumed: the name does not give them.
- C=C positions, C=C geometry and OH positions written in the name are drawn. `PC 18:1(11Z)/16:0` has its C=C at C11; `FA 18:1(9Z);12OH` is ricinoleic acid.
- A C=C whose position is written without geometry is drawn Z (the sphingoid base C4=C5 is drawn E), and **Assumptions** says so. A C=C whose position is not written is shaded and drawn the same way.
- When a chain's positions cannot be used, as in `FA 18:1(20Z)`, that chain gets the default positions and **Assumptions** names it.
- Group positions work for OH only. Names with oxo, Ep, OOH or COOH positions are not accepted.

### Structure as CXSMILES

- **Illustrative**: the drawn structure as plain SMILES, which is a CXSMILES with no `|...|` part, so any SMILES reader takes it. Defaults fill what the name does not give.
- **From the name**: only what the name gives. When the name gives everything, it is the same as **Illustrative**.
- C=C geometry not given: the C=C has no `/` or `\`.
- C=C positions not given: the C=C carbons and the end CH3 are fixed, and each CH2 stretch between them is an `Sg:n` run with its own label. `constrain(a+b=14)` gives the chain's CH2 total; a run can be 0. `FA 18:1` is `CCC=CCC(=O)O |Sg:n:1:a:ht,Sg:n:4:b:ht| constrain(a+b=14)`.
- Group position not given: the group is a separate `*` part (`*O` for OH, `*=O` for oxo, `*OO` for OOH) with an `m:` bond to the carbons that can carry it.
- sn order not given (`_`): the glycerol oxygens that can carry a chain get `$sn1$`, `$sn2$` … labels, and `swappable(sn1,sn2)` says the chains can be exchanged. Glycerol C2 then has no configuration. Ether chains stay at sn-1. When nothing can be exchanged (the same chain on every position, or one position left after the ether chain), there are no labels and glycerol C2 keeps its natural configuration.
- `Sg:`, `m:` and `$...$` are standard CXSMILES. `constrain(...)` and `swappable(...)` follow the [LipidOracle notation](https://zamboni-lab.github.io/lipidoracle/nomenclature.html); other software may drop them.
- **From the name** is missing when the string would say more than the name. The page gives the reason, for example: only the sum composition (`PC 34:1`), no sugar named (`HexCer`), a sugar the template does not draw (`GalCer`), a FAHFA with two OH (which one carries the ester is not given), an epoxide or COOH without a position, or positions that cannot be used (`FA 18:1(20Z)`).
