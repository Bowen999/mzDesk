# Changelog

This page lists what changed in each version of mzDesk, newest first.

## v1.2.20 (2026-12-13)

- [Lipid Short Name](/docs/lipid_short_name) and [Lipid Fragment Explanation](/docs/lipid_fragments): major expansion of lipid shorthand parsing, illustrative 2D structure templates, CXSMILES output and exact-mass MS2 fragment rules:
  - **2D structure templates expanded from 78 to 198 of 306 lipid classes** (+120 classes, covering 100% of all non-oligosaccharide classes plus 20 canonical gangliosides/globosides): added `CoA` (acyl-CoA), `AMP` (acyl-AMP), `VAE` (retinyl esters), `CoQ` (`CoQ1`–`CoQ13`), all 28 sterol / bile-acid / amino-acid-conjugated bile-acid classes (`ST`, `ST-sulf`, `ST-Hex`, `ST-oacyl2`, `ST-Gly`, `ST-Tau`, `ST-Gly-sulf`, `ST-Tau-sulf`, and all 20 `ST-Ala`–`ST-Xle`), all 17 `FA-<AA>` / `FA-Tau`, 3 bacterial lipoamino acids (`FA-Gly-oacyl`, `FA-GlySer-oacyl`, `FA-Orn-oacyl`), 3 cysteinyl leukotrienes (`FA-GSH`, `FA-SCys`, `FA-SCysGly`), remaining glycerophospholipids and glycerolipids (`PT`, `PnC`, `PnE`, `CDP-DAG`, `CPA`, `PG-phos`, `PA-phos`, `CL-lyso2`, `BMP-oacyl`, `PE-nacyl-lyso2`, `PS-nacyl(-lyso)`, `PA-Hex(-lyso/-ac)`, `PE-Hex(-ether)`, `PIM1`–`PIM6` / `LPIM1`–`LPIM6` / `Ac3PIM2` / `Ac4PIM2`, `As-PL`, `DG-Hex-sulf-ether`, `DG-HexA-oacyl`, `TG-oacyl(2)`, `WD`), and remaining sphingolipids (`SM-lyso`, `SM-oacyl`, `SL`, `SHexCer`, `M(IP)2C`, `Cer-oacyl(2)`, `AHexCer`, plus `Gb3`, `GM4`, `GM3`–`GT3`, `GA2`, `GM2`–`GT2`, `GA1`, `GM1`–`GP1`). Every template passes RDKit sanitization, exact-mass verification against the LIPID+ class constants, and canonical stereochemistry checks against PubChem references.
  - **Common external aliases & notations** (preserving 100% compatibility with all 421 LIPID+ golden cases): added `Acyl-CoA`/`FA-CoA`, chain-first and hyphenated `16:0-CoA`/`18:1(9Z)-CoA`/`CoA-16:0`/`16:0-CAR`/`CAR-16:0`, `UQ1`–`UQ13`/`CoQ-10`/`Co(Q10)`, `TAG`/`DAG`/`MAG` (with `-O`/`-P`), `PtdCho`–`PtdOH`, `LysoPC-O`/`LysoPE-P`, `PEt`/`PMe`, `LCL`/`LysoCL`, `CDPDAG`/`CDPDG`, `cPA`, `PIP1` and `PI(3)P`–`PI(3,4,5)P3`, `LPE-N`, `MGCC`, `LysoSM`/`SPC`, `C1P`/`Cer1P`, `Sulfatide`, `MIP2C`, `CholE`, Shorthand 2020 `S1P 18:1;O2` / `Sph 18:1;O2`, and nested FAHFA notation `FAHFA 18:0;9O(FA 16:0)` / `FA 18:0;9O(FA 16:0)` (with ester-position reading).
  - **CXSMILES (`From the name`) & MS2 fragment rules**: aligned `From the name` CXSMILES across all 120 newly drawn classes (producing exact SMILES or `Sg:`/`m:`/`$sn$` encodings for unambiguous classes such as `CoA`, `AMP`, `CoQ`, `FA-<AA>`, `PT`, `PnC`, `PnE`, `CDP-DAG`, `CPA`, `PA-phos`, `SM-lyso`, `SL` and nested `FAHFA`, and explicit `head_group`/`chain_role` reasons whenever scaffolds or sites are assumed); added exact-mass MS2 diagnostic and tail-chain rules for `CoA` (`-507`, `428.0367`, `408.0116`), all 22 `ST-<AA>` conjugates (positive `[AA+H]+`/immonium/`-AA` and negative `[AA-H]-`), `ST-sulf`/`ST-Hex`/`ST-Gly-sulf`/`ST-Tau-sulf`, `AMP`, `CDP-DAG`, `PT`, `PnC`, `PnE`, `CPA`, `PG-phos`, `PA-phos`, `PI-Hex*`, `VAE`, `WE`, `SL`, `FA-etn`, `FA-<AA>`, `FA-*-oacyl`, cysteinyl leukotrienes, and fixed theoretical precursor m/z for `CoQ`.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.19 (2026-12-12)

- **Detectability overhaul** (all 7 modules and [Targeted Method](/docs/targeted_method)):
  - [Platform](/docs/platform_fit): upgraded to a 6-tile dashboard (**RP LC-MS**, **HILIC LC-MS**, **Lipidomics**, **CIL Metabolomics**, **LC-APCI / APPI**, **GC-MS**) backed by a shared MolGpKa assessment engine; added a standalone APCI/APPI rules module (`apci_rules.py`) for sterols, carotenoids, PAHs and low-polarity compounds.
  - [Separation](/docs/separation): added finite ionic-partitioning `logD(pH)` (including permanent ions), a 5th **Polar-RP** (HSS T3 / PFP) mode, zwitterion and diastereomer/meso stereochemistry notes, and an interactive pH / logD curve + species fraction explorer with clickable preset pH buffers.
  - [Ionization](/docs/ionization) and [Adducts](/docs/adducts): decoupled Detectability scoring from `MS/MS Annotation` (`rerank.py` untouched); expanded to 9 real-world LC-MS mobile-phase additives (including buffered ammonium formate/acetate, high-pH ammonium bicarbonate/NH₄OH and 0.1% TFA with ESI− suppression awareness), a sodium/potassium toggle, pH-aware adduct scoring, auto-matched additive pH, and direct APCI / APPI chip and route support.
  - [Non-MS Detection](/docs/non_ms) and [Derivatization](/docs/derivatization): expanded Woodward-Fieser / extended-chromophore UV/PDA λmax estimation with mobile-phase UV cutoff checks and 3-tier fluorescence rules; expanded Derivatization to 16 reagents (5 GC-MS, 4 CIL, 4 LC-MS, 3 UV/FLD) with expected LC-MS / GC-EI ion columns, boronic-acid silylation, incomplete-silylation caveats and 1-click product SMILES transfer.
  - **Batch screening & compound transfer**: added **Batch list** mode to [Targeted Method](/docs/targeted_method) (up to 100 SMILES / 30 names on mzdesk.com; 500 / 100 locally) with filterable summary table and CSV/TSV export, plus cross-module 1-click **Open in** transfer bars across Detectability pages.
- [Known Methods](/docs/known_methods): expanded from 2 to **7 method libraries** — bundled US Federal Public Domain **EPA & NIOSH** (312 methods, 1,085 compounds: SW-846, PFAS 1633A/533/537.1/8327, PPCPs 1694, NMAM) and **US FDA** (11 CAM / LIB 4422 methods + 547 formula-verified PAM I GC pesticides), on-demand open-license **MassBank** (`AC$CHROMATOGRAPHY`, 6,481 compounds, 152 LC/GC/CZE methods), **GC-MS Metabolomics** (MoNA FiehnLib + Osaka Univ. FukusakiLab, 1,068 parent compounds) and **Open Food** (Zenodo Identificands QuEChERS + AAFC Mycotoxins S26, 738 compounds), plus opt-in non-commercial **WHO Ph.Int.** 13th ed. (`CC BY-NC-SA 3.0 IGO`, never bundled, unchecked by default). Added `RT / RI` column, LC-only void-RT flagging (`< 2 min`), quick filter bar (**All**, **MS only**, **RP**, **HILIC**, **GC**, **Hide void RT**), and desktop first-use one-click setup dialog integration (with explicit non-commercial confirmation for WHO Ph.Int.).
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.18 (2026-12-11)

- [Lipid Fragment Explanation](/docs/lipid_fragments): enforced precursor total carbon, double-bond and oxygen feasibility bounds on all chain-intrinsic tail ions across all lipid classes (eliminating impossible isomer collisions such as `d19:2` on `Cer 38:1;O2`, `24:6` on `PG 36:2`, or `22:6` on `LPC 16:0`); added trihydroxy `t`-LCB `[Sph-3H2O+H]+` and `[Sph+H]+` ions (covering `Cer-AP` base peaks such as `m/z 262.2529`), dual `t`-LCB and `d`-LCB + `FA;O` matching for sum-level `O≥3` ceramides (covering `Cer-AS`), and 1-deoxy `m`-LCB parsing/ions (`[Sph+H]+`, `[Sph-H2O+H]+`) without spurious `-2H2O` losses; added spectrum-level companion-ion corroboration when ranking exact-mass sphingolipid collisions (preserving `d18:1` on `m/z 282.279` and `FA amide` on uncorroborated chains); updated spectrum hover tooltips to show each rule's ion type whenever a peak has multiple annotations.
- On mzdesk.com and in the local version (`mzdesk update`).

## v1.2.17 (2026-12-09)

- [Mass Search](/docs/ms1_search): redesigned isotope scoring (Jensen-Shannon similarity with in-envelope unexpected-peak penalty) so Cl, Br, B, S and carbon-count mismatches are reliably distinguished; isotope score now ranks passing groups and renders a mirror comparison plot; added 2D InChIKey connectivity grouping with hover 2D structure preview, fixed `Da` tolerance unit (up to 1 Da), expanded adducts (including `[M]-` and doubly charged ions) with chemical feasibility and strict charge filtering, `NCBI_API_KEY` support, TTL caching and bounded xref concurrency; decoupled from `msbuddy` via a pure-Python `adduct_math` module.
- [Theoretical](/docs/ms1_theory): added a dedicated local-only **Formula** input mode (supporting neutral, no-digit such as `CO`/`HCl`, and charged formulas such as `C5H14NO+`/`C2H3O2-`), expanded adducts (including `[M]-` and doubly charged ions), instrument-dependent resolution scaling (`Orbitrap 60k/120k/240k` as `R_200 × √(200 / m/z)`, `FT-ICR 200k` as `200 / m/z`, `Q-TOF 30k`, `Unit mass`), bounded `IsoOrderedGenerator` to prevent multi-isotope OOM, and non-chaining descending-intensity peak merging.
- [Formula Annotation](/docs/ms1_formula): moved back under **MS1** (with updated catalog diagram and docs); **Auto** adduct mode now ranks the ion mode's adducts and displays an **Adduct** column; added **Custom** MS1/MS2 tolerance (ppm) inputs, **Explain MS2 with candidate #** (1–10), neutral-loss formulas (**NL formula**), interactive `ms2_plot` hover cards and zoom-adaptive labels, and IsoSpecPy MS1 isotope scoring when a neutral formula is supplied; fixed `dbe_cutoff=-0.5` (correctly annotating saturated ions such as phosphocholine `m/z 184.0733`), `Na`/`K` even-electron fragment ordering, single-peak/non-isotope MS1 probability collapse, smarter halogen M+2 warnings, and `Msbuddy` singleton reuse (~200× faster warm runs).
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.16 (2026-12-05)

- [Identity](/docs/identity): removed the **Standards & availability** section (commercial vendor availability and context-aware prior tiers are now covered by [Availability & Prior](/docs/availability)).
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.15 (2026-12-05)

- New module: [Availability & Prior](/docs/availability), under Compound. Enter a compound and choose a sample context (General / Standard library, Plant / Natural product, Human / Clinical metabolome, or Environmental / Exposome) to assess four layers — commercial vendor availability (PubChem), natural-product and curated bio-database prior (LOTUS, UniChem, RDKit NP_Score), literature and patent existence (PubMed, patents, CAS), and local synthetic complexity (bundled SCScore and RDKit SA_Score) — summarized into a context-aware Tier 1–5.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.14 (2026-12-05)

- [Fragment Explanation](/docs/ms2_fragments) and [Lipid Fragment Explanation](/docs/lipid_fragments): added six adducts — native `[M+Na-2H]-`, plus `[M+H-H2O]+`, `[M+H-2H2O]+`, `[M+C3H10N]+`, `[M+2Na-H]+` and `[M-CH3]-` in MetFrag proxy mode (filtering peaks above the active precursor and demethylating choline zwitterions in silico for `[M-CH3]-`) — and extended the sequential `[M+H]+` companion MetFrag pass to `[M+K]+` and `[M+2Na-H]+`.
- [Lipid Fragment Explanation](/docs/lipid_fragments): completed `[M+K]+` and added diagnostic and tail-chain fragment rules for all six new adducts across glycerophospholipids, sphingolipids, glycerolipids, sterols, acylcarnitines and FAHFA. **Auto** adduct matching now covers the 10 common adducts (adding `[M+H-H2O]+` and `[M-CH3]-` while keeping uncommon adducts and `[M]+` manual-only), skips impossible subtractive adducts on oxygen-free structures, and adds `[M+K]+` to blank-precursor scanning for positive neutral and glycolipid/acidic classes.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.13 (2026-12-05)

- [Lipid Short Name](/docs/lipid_short_name) and [Lipid Fragment Explanation](/docs/lipid_fragments): the illustrative structure now uses the C=C positions, C=C geometry and OH positions written in the name (e.g. `PC 18:1(11Z)/16:0` gets its C=C at C11, not the default C9). When a chain's positions cannot be used, that chain gets the defaults and **Assumptions** names it.
- [Lipid Short Name](/docs/lipid_short_name): new **Structure as CXSMILES** in two versions. **Illustrative** is the drawn structure as plain SMILES. **From the name** writes only what the name gives, in a LipidOracle-style encoding: open C=C positions as `Sg:` runs with `constrain(...)`, open group positions as `m:` bonds, open sn order as `$sn$` labels with `swappable(...)`.
- [Lipid Short Name](/docs/lipid_short_name) and [Lipid Fragment Explanation](/docs/lipid_fragments): the drawing now follows a `/` order when chains differ only in OH (e.g. `PC 18:0;12OH/18:0`), and **Assumptions** now says when the free OH of DG, the chain pairs of CL, or the P- chain of `PE-P`/`PC-P` is assumed.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.12 (2026-12-03)

- [Lipid Short Name](/docs/lipid_short_name) and [Lipid Fragment Explanation](/docs/lipid_fragments): LIPID+ tail chains now sort in ascending order (ether chain first at L3, then carbon count, double bonds, and modifications from fewest to most, e.g. `PC 16:0_18:1` and `PE-ether O-18:0_16:1`), aligned with LIPID MAPS molecular-species order.
- [Lipid Fragment Explanation](/docs/lipid_fragments): added LipidMatch to the page's **Based on** line (`LIPID+, MetFrag, LipidMatch, RDKit`), session report versions, and documentation.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.11 (2026-12-03)

- Every workflow, module, and documentation page now has its own page title, description, canonical link, and social preview card (`og-image.png`), while browser tab titles stay in sync as you navigate.
- Clarified the [Overview](/docs/overview) and [FAQ](/docs/faq) pages.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.10 (2026-12-03)

- [Lipid Short Name](/docs/lipid_short_name) and [Lipid Fragment Explanation](/docs/lipid_fragments): redesigned the **Illustrative structure** layout and legend. The highlight legend now sits outside the SVG in a centered, hairline-separated HTML bar translated across all interface languages (consistent 12.5 px typography regardless of molecule size), structures automatically orient horizontally along their principal axis while preserving stereochemistry, and dark-mode highlight shades are balanced so OH and bond labels remain clear.
- [Lipid Short Name](/docs/lipid_short_name) now shows the `?` help popover on **Illustrative structure**, and Step 2 of [Lipid Fragment Explanation](/docs/lipid_fragments) removes the duplicate note line and nested double card border.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.9 (2026-12-02)

- [Fragment Explanation](/docs/ms2_fragments) and [Lipid Fragment Explanation](/docs/lipid_fragments): `[M+NH4]+` and `[M+Na]+` spectra now run a sequential protonated (`[M+H]+`) companion MetFrag pass for unannotated or adduct-free peaks, explaining `-NH3` (`[M+H]+`), `[DAG+H]+` and protonated headgroup ions (such as PC `184.0733` and PE `142.0264`) cleanly without overwriting sodiated or ammoniated fragments.
- [Lipid Fragment Explanation](/docs/lipid_fragments): added a formula-consistency guard so contradicting MetFrag structures are not shown on matched input-lipid diagnostic or tail peaks, expanded `[M+NH4]+` and `[M+Na]+` diagnostic and tail-chain rules, and added blank-precursor positive Auto-adduct scanning (`[M+NH4]+`, `[M+Na]+`, `[M+H]+`) for ammonium-preferring neutral and glycolipid/acidic classes (TG, DG, MG, CE, MGDG, DGDG, SQDG, GlcADG, PMeOH, PEtOH and BMP).
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.8 (2026-12-02)

- [Lipid Fragment Explanation](/docs/lipid_fragments) and [Fragment Explanation](/docs/ms2_fragments): redesigned the peak detail modal into an enlarged, minimalist layout featuring a larger vector fragment structure (520×300 RDKit SVG, ~3.4× area), interactive 100%–250% zoom and drag-panning, and a single grouped table below the structure that eliminates duplicate m/z and formula readouts.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.7 (2026-12-02)

- [Lipid Fragment Explanation](/docs/lipid_fragments) and [Fragment Explanation](/docs/ms2_fragments): click any explained or annotated peak in the MS2 spectrum, or any fragment structure (or annotated **Kind** badge) in the **Peaks** table, to open an enlarged detail modal with a crisp vector 2D structure, SMILES, matched rules and peak measurements.
- [Lipid Fragment Explanation](/docs/lipid_fragments): now adds exact-mass LipidMatch fragment annotation alongside MetFrag — **Diagnostic fragments** (headgroup ions, precursor headgroup neutral losses, and universal phospholipid phosphate backbone ions) and **Tail chain fragments** across all possible tail chains for that lipid class (206-chain C4–C36 catalog), distinguishing **Input tail** chains from **Class tail (other)** chains on the spectrum, in the **Peaks** table and in the summary without inflating **Explained peaks** or **Explained intensity**. Recognized lipid classes without a 2D structure template now still run rule-based diagnostic and tail-chain annotation.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.6 (2026-12-01)

- Every workflow and module now has one example button that names its input, such as **example: Caffeine**, translated into the six interface languages.
- Module pages no longer show grey placeholder boxes before a run or while a run is in progress, matching the workflows.
- Buttons, tabs, chips, sidebar links and table controls now give immediate press feedback when clicked.
- [Privacy and Internet Search](/docs/privacy): usage counts now also record a two-letter country code (resolved in memory without storing IP addresses) and anonymous conversion counts for the maintainer statistics page.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.5 (2026-11-25)

- [Spectrum in Which Set](/docs/gnps_fastmasst): when the GNPS2 fastMASST API address (api.fasst.gnps2.org) fails, mzDesk now runs the same search on the address the fastMASST web page uses (fasst.gnps2.org). Since 2026-11-25 the API address no longer resolves, so searches failed although the web page worked. These searches have no task ID. The run information says which address answered.
- If both addresses fail, the error names fasst.gnps2.org, the address tried last. It no longer says GNPS2 is down for maintenance when only the API address is gone.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.4 (2026-11-25)

- [Lipid Short Name](/docs/lipid_short_name) and [Lipid Fragment Explanation](/docs/lipid_fragments): the structure drawing now labels the glycerol carbons sn-1, sn-2 (and sn-3). When the name uses "_" and the sn positions are assumed, these carbons are highlighted and the key reads "sn position assumed". When the name gives the order with "/", the labels are plain.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.3 (2026-11-25)

- [Lipid Short Name](/docs/lipid_short_name) and [Lipid Fragment Explanation](/docs/lipid_fragments): 35 more lipid classes now get an illustrative structure (78 of 305), so their fragments can be explained: MGDG, DGDG, SQDG, GlcADG and their MG and ether forms; DGTS, DGTA, DGCC, LDGTS, LDGCC; PE-NMe, PE-NMe2, PEtOH, PMeOH; NAPE and LNAPE; PIP, PIP2, PIP3; BMP; MLCL; CerP, PE-Cer, IPC, MIPC, S1P; WE; FAL. When the name does not say which sugar, phosphate position or chain role, the drawing uses the common natural form and says so under Assumptions (for example "Hexose drawn as β-galactose (MGDG)").
- sn positions: when the name uses "_" (sn unknown), the Assumptions now say where each chain was put, for example "sn positions assumed: sn-1 18:0, sn-2 18:2", and the Assumptions are shown open. In Lipid Fragment Explanation the answer line names them too.
- A name with "/" (sn known), such as `PC 18:1/16:0`, is now drawn in that order, and the LIPID MAPS card shows a new **Structural species** row that keeps the "/" (`PC 18:2/18:2` stays `PC 18:2/18:2`). LIPID+ levels and Molecular species still have no sn positions, as before.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.2 (2026-11-25)

- [Spectrum in Which Set](/docs/gnps_fastmasst): when the GNPS2 fastMASST server is down or busy, the error now says so in plain words (address does not resolve, HTTP 502/503/504, timeout, no answer), once, with "Please try again later." It no longer shows the raw network error for each library.
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.1 (2026-11-22)

- [Properties & Groups](/docs/properties): new **Fingerprints** blocks with PubChem CACTVS, MACCS, Klekota-Roth and Morgan/ECFP4 (scikit-fingerprints): a summary, the set bits of each fingerprint, and two downloads (set bits as CSV, full 0/1 strings).
- On mzdesk.com now. The local version gets it in a later update.

## v1.2.0 (2026-11-17)

- [ESI MS/MS Annotation](/docs/esi_ms2_annotation): new **Force merge** under Advanced. MS-FINDER and FRIGID also run after a library hit, and all candidates are ranked together. Ticked in the local version, unticked on mzdesk.com, because a run takes longer.
- One score instead of Base and Final: **Score** is the evidence score, lowered by up to 10 % when the structure is unlikely to be detected. Candidates are ordered by it, so rank 1 has the highest score (an observed CCS can still move a candidate). The evidence score is in the detail line.
- On mzdesk.com and in the local version (`mzdesk update`).

## v1.1.5 (2026-11-16)

- [ESI MS/MS Annotation](/docs/esi_ms2_annotation): the ranked-candidates table shows the final score only for candidates within 10 % of the best base score, where detectability set the order. The others show "—" and their base score is in the detail line. The ranking is unchanged.
- On mzdesk.com now. The local version gets it in a later update.

## v1.1.4 (2026-11-14)

- [Spectrum in Which Set](/docs/gnps_fastmasst): the blocks now run Searches, Where it occurs, Pan-ReDU enrichment, Passing hits by dataset, names, Diagnostic verification, and the downloads last.
- **Pan-ReDU enrichment**: within each property (sample type, sample subtype, organism, body part, disease, health status), values found in at least 2 datasets come first, ranked by dataset-weighted enrichment. Single-dataset and missing values come last. Values show 2 decimals; the TSV keeps full precision. A new Background datasets column and column help were added, and columns that are the same in every row are hidden.
- **Passing hits by dataset**: a cap on the hits shown is now a note under the title, not a warning. Each group line reads counts, best cosine, sample type, organism, body part, then status. tissueMASST categories read like "Mus musculus · caecum · healthy · male".
- All tables: numbers are right-aligned, short labels stay on one line, group lines sit under the title, empty cells and group lines are easier to read, and rows are easier to tap on a phone.
- On mzdesk.com now. The local version gets it in a later update.

## v1.1.3 (2026-11-14)

- [Spectrum in Which Set](/docs/gnps_fastmasst): the passing hits now come in one folded group per dataset, with the dataset title, a link to its page, the hit count, the number of files, the best cosine and the main sample type, organism and body part. The flat Top datasets table is gone.
- New block **Where it occurs**: how many hit files and datasets fall under each sample type, organism, body part and disease (Pan-ReDU), each species (GNPS2 Explorer), and each domain-MASST category (microbe, plant, tissue, food, personal care product). Two new downloads hold the dataset list and these counts.
- **Join Pan-ReDU metadata** is now on by default. Without the Pan-ReDU metadata on your computer, the page warns and still runs.
- On mzdesk.com now. The local version gets it in a later update.

## v1.1.2 (2026-11-14)

- [Reference Spectra](/docs/ms2_reference): click a row of the table to show that spectrum below it, without a new run. You see the record, the plot (the mirror plot and the scores when you gave your spectrum), the peak list and the spectrum as text.
- On mzdesk.com now. The local version gets it in a later update.

## v1.1.1 (2026-11-14)

- Fixed: a hard scroll past the top or bottom of a page no longer drags the sidebar along and shows a blank strip. The sidebar and the Docs contents list now scroll on their own.
- On mzdesk.com now. The local version gets it in a later update.

## v1.1.0 (2026-11-14)

- New page: [Reference Spectra](/docs/ms2_reference), under Spectrum. Enter a compound and get its recorded MassBank and GNPS spectra. Add your own spectrum to score them and see a mirror plot.
- On mzdesk.com now. The local version gets it in a later update.

## v1.0.0 (2026-11-14)

- First public release. mzDesk brings the everyday tools of small-molecule mass spectrometry into one place: compound identity, MS1 formula and database search, MS2 annotation, spectral library search and similarity, structure elucidation, separation, ionization and adduct prediction, GNPS searches, and more. See [Workflows and Modules](/docs/workflows-and-modules).
- Use it on mzdesk.com, or install the local version on macOS (Apple silicon and Intel), Linux or Windows. See [Local Version](/docs/local-version).
