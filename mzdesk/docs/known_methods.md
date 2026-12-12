# Known Methods

Give a compound. Get its published chromatography methods across pharmacopoeia, regulatory, metabolomics and spectral-repository libraries, or, if there are none, the methods of the most similar compounds.

## Inputs

### Bundled (always available offline)

- **Japanese Pharmacopoeia (JP18)**: 18th edition (English version) with Supplements I and II — 1,924 LC and GC methods from MHLW official monographs (Ministerial Notification; not protected by copyright under Article 13 of the Japanese Copyright Act).
- **EPA & NIOSH**: Official US EPA (SW-846, Drinking Water, Clean Water Act, PFAS `1633A`/`533`/`537.1`/`8327`, PPCPs `1694`) and CDC/NIOSH NMAM 5th & 4th edition LC/GC methods (US Federal Public Domain, 17 U.S.C. § 105).
- **FDA & Food (FDA portion)**: US FDA Foods Program Compendium (CAM: PAHs, mycotoxins, PFAS, antibiotics, glyphosate, sulfites), LIB 4422 (melamine / cyanuric acid) and historical 1999 PAM Vol. I Appendix I PESTDATA GC RRT/c tables (US Federal Public Domain, 17 U.S.C. § 105).

### On-demand open-license indexes (downloaded once into `~/.mzdesk/data/methods/`)

- **RepoRT**: Small-molecule LC retention times (`python -m mzdesk.methods.report_setup`; CC BY-SA 4.0).
- **MassBank**: Native `AC$CHROMATOGRAPHY` LC-MS, GC-MS and CE-MS methods from MassBank-data (`python -m mzdesk.methods.massbank_setup`; permissive CC0 / CC BY / CC BY-SA records only by default).
- **GC-MS Metabolomics**: MoNA FiehnLib (RTX5 MeOx+TMS & Volatile underivatized), MoNA Honey Bee / Dairy GC-HRMS (CC BY 4.0) and Osaka Univ. FukusakiLab H₂ & He GC-MS libraries (Zenodo `11649994`, CC BY 4.0 / CC BY-SA) (`python -m mzdesk.methods.gcms_setup`).
- **FDA & Food (OpenFood portion)**: Zenodo Identificands QuEChERS LC-HRMS (`10.5281/zenodo.19135094`) and NORMAN-SLE S26 AAFC Mycotoxins (`10.5281/zenodo.2648815`) (`python -m mzdesk.methods.food_setup`; CC BY 4.0).

### Opt-in non-commercial source (excluded by default)

- **WHO Ph.Int.**: The International Pharmacopoeia, 13th edition (2025, `https://doi.org/10.2471/B09310`), licensed under **CC BY-NC-SA 3.0 IGO (non-commercial use only)**. Never bundled with mzDesk and unchecked by default; users who confirm non-commercial use can build a local index with `python -m mzdesk.methods.phint_setup --accept-non-commercial-license` and tick **WHO Ph.Int.** in the Sources selector.

## Results

### Summary

- **Match**: Exact: the compound itself has a published method. Similar: only similar compounds do. None: neither.
- **Methods found**: Exact matches plus the methods listed under the similar compounds.
- **Sources**: Which sources were searched, counts, setup commands for optional indexes, and licence / citation notices.

### Exact matches

- Same connectivity key (first 14 characters of the InChIKey after largest fragment and neutralisation); stereo is noted in the row's `?`.
- **Sorting & void-time flag**: Retained MS / HRMS methods are ranked first, followed by other retained LC/GC methods (UV, FLD, FID, ECD, etc.). LC retention times in minutes below `2.0 min` are flagged with `(void?)` and placed after retained methods so void-volume C18 hits do not bury real HILIC / retained RP methods. GC retention indices (`Kovats`, `FAME`) and FDA PAM I `RRT/c` ratios are never flagged as void RT.
- Use the quick filter bar (**All**, **MS only**, **RP**, **HILIC**, **GC**, **Hide void RT**) and text search to narrow long exact-match lists immediately.

### Similar compounds

- Click a compound to expand its methods; hover or click the **2D** pill next to any compound name to inspect its 2D structure.

### Run notes

- JP18 parameters were extracted from the PDF text layer of the 'Operating conditions' blocks, with the printed page. Check the printed page before relying on a value.
- RepoRT citation: F. Kretschmer, E.-M. Harrieder, M. A. Hoffmann, S. Böcker, M. Witting. RepoRT: a comprehensive repository for small molecule retention times. *Nat. Methods* 21, 153–155 (2024). https://doi.org/10.1038/s41592-023-02143-z (CC BY-SA 4.0).
- MassBank citation: H. Horai et al. MassBank: a public repository for sharing mass spectral data for life sciences. *J. Mass Spectrom.* 45, 703–714 (2010). https://doi.org/10.1002/jms.1777.
- FiehnLib citation: T. Kind et al. FiehnLib: Mass Spectral and Retention Index Libraries for Metabolomics Based on Quadrupole and Time-of-Flight GC/MS. *Anal. Chem.* 81, 10038–10048 (2009). https://doi.org/10.1021/ac9019522.
- Similarity score = 0.6 × Tanimoto (Morgan radius 2, 2048 bits) + 0.4 × the mean of five property terms (logP, TPSA, MW, charge class at pH 2.7 and 7.4). At most 10 compounds, 3 methods per compound and 2 per dataset are shown.
