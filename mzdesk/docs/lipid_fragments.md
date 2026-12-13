# Lipid Fragment Explanation

Give a lipid, as a short name or a structure, and its MS2 spectrum. Get the LIPID+ and LIPID MAPS names, an illustrative structure, and the peaks explained by MetFrag and LipidMatch-based exact-mass lipid fragment rules.

## Inputs

- **Lipid**: a short name such as `PC 16:0/18:1`, a SMILES or a drawing. Only a short name gives the names and lipid class fragment rules.
- **Precursor m/z (optional)**: Blank = theoretical m/z. **Auto** matches the 10 common adducts (`[M+H]+`, `[M+Na]+`, `[M+K]+`, `[M+NH4]+`, `[M+H-H2O]+`, `[M-H]-`, `[M+Cl]-`, `[M+HCOO]-`, `[M+CH3COO]-` and `[M-CH3]-`) within 10 ppm or 0.01 Da; permanently charged (`[M]+`) and uncommon adducts (`[M+H-2H2O]+`, `[M+C3H10N]+`, `[M+2Na-H]+` and `[M+Na-2H]-`) must be chosen manually. With no precursor, or none that fits, Auto uses `[M+H]+` or `[M-H]-` (with no precursor, negative PC, SM and Cer scan `[M+HCOO]-`, `[M+CH3COO]-` and `[M+Cl]-` with PC/SM defaulting to `[M+HCOO]-`; positive ammonium-preferring neutral and glycolipid/acidic classes — TG, DG, MG, CE, MGDG, DGDG, SQDG, GlcADG, PMeOH, PEtOH and BMP — scan `[M+NH4]+`, `[M+Na]+`, `[M+K]+` and `[M+H]+`).
- **MS2 spectrum**: the measured spectrum. A precursor in the file header is used when the field is blank.
- **Tree depth (bond cleavages)**: default 3. Higher is slower and can over-explain.

## Results

### LIPID+ and LIPID MAPS

- The same names as [Lipid Short Name](/docs/lipid_short_name). A SMILES or a drawing gives — here.

### Illustrative structure

- One structure that fits the name. The shaded parts are assumed: the C=C positions, group positions or chain split the name does not give. C=C and OH positions written in the name are drawn.
- A name at the sum level (PC 34:1) is split into chains by the default rule. The spectrum does not choose the split.
- A recognized class without a 2D structure template (for example giant multi-branch oligosaccharide glycosphingolipids such as `Cer-Hex4-HexNAc2-Fuc-NeuAc`) has no illustrative structure or MetFrag substructures, but rule-based diagnostic and tail-chain annotation still runs. Enter the structure as SMILES or draw it to run MetFrag as well.

### Fragment explanation

- Combines [Fragment Explanation](/docs/ms2_fragments) (MetFrag on the structure above) with exact-mass lipid fragment rules derived from LipidMatch v3.0.0 (Koelmel et al., *BMC Bioinformatics* 2017, doi:10.1186/s12859-017-1744-3) when a recognized lipid short name is given. For `[M+NH4]+`, `[M+Na]+`, `[M+K]+` and `[M+2Na-H]+` spectra, a sequential protonated (`[M+H]+`) companion MetFrag pass automatically checks peaks left unannotated or matched adduct-free so `-NH3` (`[M+H]+`), `[DAG+H]+` and protonated headgroup ions (such as PC `184.0733` and PE `142.0264`) are explained cleanly without overwriting ammoniated, sodiated or potassiated fragments. `[M+Na-2H]-` runs natively in MetFrag.
- **Proxy MetFrag mode** (`[M+H-H2O]+`, `[M+H-2H2O]+`, `[M+C3H10N]+`, `[M+2Na-H]+` and `[M-CH3]-`): MetFrag does not support these five adducts natively, so peaks below the active precursor (or below `[M+H]+` for `[M+C3H10N]+`) are annotated in `[M+H]+`, `[M+Na]+`/`[M+H]+` or `[M-H]-` proxy mode with a run warning. For `[M-CH3]-` on neutral choline zwitterions (PC, LPC, SM and CAR), one N-methyl is removed in silico so MetFrag's `[M'-H]-` ion matches the exact `[M-CH3]-` precursor. Exact-mass lipid fragment rules still annotate adduct-specific ions such as `[C3H10N]+` (`60.0808`) and disodiated headgroups.
- **Diagnostic fragments** (green): class-specific headgroup ions and precursor headgroup neutral losses across `[M+H]+`, `[M+NH4]+`, `[M+Na]+`, `[M+K]+`, dehydrated (`[M+H-H2O]+`, `[M+H-2H2O]+`), `[M+C3H10N]+`, `[M+2Na-H]+` and negative adducts (`[M-H]-`, `[M+HCOO]-`, `[M+CH3COO]-`, `[M+Cl]-`, `[M-CH3]-`, `[M+Na-2H]-`), plus universal glycerophospholipid phosphate backbone ions (`PO3-`, `H2PO4-`, `G3P-H2O` and sodiated `NaHPO4-`, labelled as backbone). Covers glycerophospholipids (`PC`, `PE`, `PG`, `PI`, `PS`, `PA`, `PT`, `PnC`, `PnE`, `CDP-DAG`, `CPA`, `CL`, `BMP`, `PIM1`–`PIM6`), glycerolipids, sphingolipids, sulfonolipids (`SL`), acyl-CoAs (`CoA`, including neutral loss `506.9958 Da` and `m/z 428.0367` / `408.0116`), acyl-AMPs, retinyl esters (`VAE`), acylcarnitines, `FA-<AA>` / `FA-etn` / bacterial lipoamino acids, cysteinyl leukotrienes, sterols and all 22 amino-acid-conjugated bile acids (`ST-Gly`, `ST-Tau`, `ST-Ala`–`ST-Xle`, plus sulfated/hexosylated conjugates) and `CoQ`.
- **Tail chain fragments**: matched across all chemically feasible tail chains for that lipid class within the input lipid's total carbon, double-bond and oxygen bounds (from the 206-chain C4–C36 acyl catalog plus ether and `m`/`d`/`t` sphingoid base catalogs — including trihydroxy `[Sph-3H2O+H]+`/`[Sph+H]+`, 1-deoxy `[Sph-H2O+H]+`/`[Sph+H]+`, and both `t`-LCB and `d`-LCB + `FA;O` candidates for sum-level `O≥3` ceramides), covering `[M+NH4]+`, `[M+Na]+`, `[M+K]+`, `[M+2Na-H]+`, dehydrated, `[M+C3H10N]+`, `[M-CH3]-` and `[M+Na-2H]-` acyl ions and neutral losses. For positive sphingolipids, exact-mass collisions (such as `[Sph-H2O+H]+` vs `[FAA+H]+` or `[Sph-2H2O+H]+` vs `[Sph-CH4O2+H]+`) prioritize LCB chains corroborated by companion LCB ions elsewhere in the spectrum. Fragments matching the input lipid's own chains are highlighted as **Input tail** (amber); fragments matching other feasible chains of the same class are highlighted separately as **Class tail (other)** (purple). Multi-rule peak hover tooltips include each rule's specific ion type so isomer collisions are clear at a glance.
- **Explained peaks and intensity**: counts MetFrag fragments, diagnostic ions and input-chain tail fragments. Non-input (**Other class tails**) matches are highlighted and summarized separately without inflating the input lipid's **Explained peaks** or **Explained intensity** (unless MetFrag also explains that peak).
- **Click to enlarge**: click any explained or annotated peak in the MS2 spectrum, or any fragment structure or annotated **Kind** tag in the **Peaks** table, to open an enlarged detail modal with a zoomable, draggable vector 2D structure (100%–250%, when available) above a single grouped table of peak measurements, formula, SMILES and matched lipid rules.

### Run notes

- The MetFrag explanation is only as good as the structure. A fragment that depends on an assumed C=C position or chain split is not evidence for that position or split.
- A formula-consistency guard checks MetFrag's ion formula against matched input-lipid diagnostic and tail rules and hides a contradicting MetFrag structure so the peak displays its rule-based annotation instead.
- **Other class tails** can reveal co-eluting isomers or alternative chain compositions for the same lipid class, so they are shown on the spectrum and in the **Peaks** table without counting toward the input lipid's explained coverage.
