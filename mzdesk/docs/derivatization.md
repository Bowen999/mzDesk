# Derivatization

Give a compound and reagents. Get the reactive groups, derivative formula, monoisotopic mass, **expected LC-MS / GC-EI ion**, product structure and product SMILES — covering GC-MS, CIL Metabolomics, LC-MS targeted reagents and LC-UV / FLD.

## Inputs

### Supported reagents (16)

- **GC-MS (5)**: TMS (MSTFA / BSTFA), MeOx + TMS, TBDMS (MTBSTFA), Acylation (TFAA), Methylation (BF₃-MeOH / FAME).
- **CIL Metabolomics (4)**: Dansyl chloride (amine / phenol), Dansyl chloride base-activated (hydroxyl), DmPA bromide (carboxyl), Dansylhydrazine (carbonyl).
- **LC-MS (4)**: 3-NPH (carboxyl / carbonyl, ESI−), Girard's T (carbonyl, permanent `+1` charge per label for ESI+), BzCl (amine / phenol, RP retention + ESI+), NEM (thiol blocking + ESI+).
- **UV / FLD (3)**: OPA + 2-mercaptoethanol, FMOC-Cl, DNPH.

## Results

### Derivatives

- Full derivatization, one row per selected reagent that finds a reactive group (including boronic acid `B–OH` for silylation).
- **Expected ion (m/z)**: shows the main expected ion (`[M+H]+`, `[M+2H]2+` + Δheavy for multi-labeled CIL, `[M−H]−` for 3-NPH, `[M]+` for Girard's T, or `M+•` / `M−15` / `M−57` for GC-MS).
- The `?` on each row lists labelled groups, EI key ions, and caveats — including common incomplete silylation (`−1 TMS` / `−1 TBDMS`) formulas and masses for hindered poly-protic substrates.

### Reactions

- Every reagent renders complete substrate and product structures alongside the functional-group scheme.
- Use **Copy product SMILES** or **Send product to: Adducts / Theoretical / EI-MS Prediction** to carry the derivatized product directly into downstream calculations.
