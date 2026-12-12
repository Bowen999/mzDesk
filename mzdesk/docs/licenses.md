# Licenses and Based On

This page gives the license of mzDesk and of the tools, models and data that its pages rely on.

## mzDesk

mzDesk is free software under the MIT License. Copyright (c) 2026 mzDesk contributors.

- You may use, copy, change and share it, also commercially.
- Keep the copyright line and the license text in every copy.
- The full text is the `LICENSE` file of the [source code](https://github.com/Bowen999/mzDesk).

## Based on

The foot of every page reads **Based on**, then the names of what the page relies on, most important first, at most four. **mzDesk** in that list means the page also uses mzDesk's own rules.

- The [Session report](/docs/session-report) records the version of each name.
- The tables below give the license of each name.
- When you reuse data from a source, for example a library spectrum, the license of that source applies.

## Tools and models

| Name | Used by | License | Link |
|---|---|---|---|
| BUDDY (msbuddy) | Formula Annotation, De Novo Structure, MS/MS Annotation | Apache-2.0 | [GitHub](https://github.com/Philipbear/msbuddy) |
| MS-FINDER | Structure Prediction, MS/MS Annotation | Program CC BY 4.0, source code LGPL-3.0 | [GitHub](https://github.com/systemsomicslab/MsdialWorkbench) |
| FRIGID | De Novo Structure, MS/MS Annotation | Code and DLM checkpoint Apache-2.0; MIST checkpoint MIT | [GitHub](https://github.com/coleygroup/FRIGID) |
| MetFrag | Fragment Explanation, Alternative Explanations, Lipid Fragment Explanation, the fragment view | | |
| CFM-ID and MSRB | MS/MS Prediction | | |
| NEIMS | EI-MS Prediction, Ionization, EI MS Annotation | Original code Apache-2.0 | [GitHub](https://github.com/brain-research/deep-molecular-massspec) |
| MolGpKa | Separation, Ionization, Adducts, Targeted Method | MIT | [GitHub](https://github.com/Xundrug/MolGpKa) |
| matchms | Similarity, Library Search | Apache-2.0 | [GitHub](https://github.com/matchms/matchms) |
| ms_entropy | Similarity, Library Search | Apache-2.0 | [GitHub](https://github.com/YuanyueLi/MSEntropy) |
| MS2DeepScore | Similarity | Apache-2.0 | [GitHub](https://github.com/iomega/ms2deepscore) |
| Spec2Vec | Similarity | | [GitHub](https://github.com/iomega/spec2vec) |
| RDKit | Structure & Formats, Properties & Groups, Lipid Short Name, Availability & Prior, Platform, Separation, Non-MS Detection, Derivatization, Known Methods, EI MS Annotation | BSD-3-Clause | [GitHub](https://github.com/rdkit/rdkit) |
| SCScore | Availability & Prior | MIT | [GitHub](https://github.com/connorcoley/scscore) |
| scikit-fingerprints | Properties & Groups (fingerprints) | MIT | [GitHub](https://github.com/scikit-fingerprints/scikit-fingerprints) |
| IsoSpecPy | Mass Search, Theoretical, Calculator | BSD-2-Clause | [GitHub](https://github.com/MatteoLacki/IsoSpec) |
| pyOpenMS | Fragment Pattern (reads mzML and mzXML) | BSD-3-Clause | [Project page](https://pyopenms.readthedocs.io) |
| MassQL | Fragment Pattern | mzDesk runs its own code for the MS2 part of the query language. | |
| LIPID+ | Lipid Short Name, Lipid Fragment Explanation | Ships inside mzDesk | |
| LipidMatch | Lipid Fragment Explanation | Exact-mass rules derived from LipidMatch v3.0.0, built into mzDesk | [GitHub](https://github.com/GarrettLab-UF/LipidMatch) |

- MetFrag ships inside mzDesk.
- SCScore ships inside mzDesk as float16 NumPy weights converted from `full_reaxys_model_1024bool` (Coley et al., *J. Chem. Inf. Model.* 2018, 58, 252–261; MIT License).
- The **From the name** CXSMILES of Lipid Short Name uses the `constrain(...)` and `swappable(...)` extensions of the [LipidOracle notation](https://zamboni-lab.github.io/lipidoracle/nomenclature.html). mzDesk writes them with its own code; it uses the published notation only, not LipidOracle's software.
- In the local version, MS-FINDER, FRIGID, NEIMS and MolGpKa are downloaded from their official sources the first time a page needs them. CFM-ID and MSRB come as a Docker image from their authors. See [First-use downloads](/docs/local-version#first-use-downloads).

## Data and online services

| Name | Used by | License or terms | Link |
|---|---|---|---|
| MassBank | Library Search, MS/MS Annotation, EI MS Annotation, Known Methods, Targeted Method | Set per record. Spectral examples and the default Known Methods index use permissive CC0 / CC BY / CC BY-SA records only. | [MassBank](https://massbank.eu) |
| GNPS spectral libraries | Library Search, MS/MS Annotation | | [GNPS](https://gnps.ucsd.edu) |
| fastMASST, Pan-ReDU (GNPS2) | Spectrum in Which Set, Dataset Finder | | [Pan-ReDU](https://redu.gnps2.org) |
| GNPS2 Explorer | Spectrum in Which Set (dataset titles and species) | | [Explorer](https://explorer.gnps2.org) |
| Domain MASST file lists (microbe_masst) | Spectrum in Which Set | MIT | [GitHub](https://github.com/robinschmid/microbe_masst) |
| PubChem | Identity, Availability & Prior, Mass Search, Alternative Explanations, Targeted Method, name and ID lookup | | [PubChem](https://pubchem.ncbi.nlm.nih.gov) |
| UniChem | Identity, Availability & Prior, name and ID lookup | | [UniChem](https://www.ebi.ac.uk/unichem/) |
| ClassyFire | Identity | | |
| LOTUS | Identity, Availability & Prior | | [LOTUS](https://lotus.naturalproducts.net) |
| CCSbase source data (c3sdb) | CCS; MS/MS Annotation with an observed CCS | MIT | [GitHub](https://github.com/dylanhross/c3sdb) |
| RepoRT | Known Methods, Targeted Method | CC BY-SA 4.0 | [GitHub](https://github.com/michaelwitting/RepoRT) |
| Japanese Pharmacopoeia, 18th edition | Known Methods, Targeted Method | Not protected by copyright (Japanese Copyright Act, Article 13). | [MHLW](https://www.mhlw.go.jp) |
| US EPA analytical methods (SW-846, CWA, DW, PFAS) & CDC/NIOSH NMAM | Known Methods, Targeted Method | US Federal Public Domain (17 U.S.C. § 105) | [EPA](https://www.epa.gov/hw-sw846) |
| US FDA Foods Program Compendium (CAM), LIB 4422 & PAM Vol. I PESTDATA | Known Methods, Targeted Method | US Federal Public Domain (17 U.S.C. § 105) | [FDA](https://www.fda.gov/food/laboratory-methods-food) |
| MoNA FiehnLib / Honey Bee GC-HRMS & Osaka Univ. FukusakiLab GC-MS libraries | Known Methods, Targeted Method (on-demand) | CC BY 4.0 / CC BY-SA | [MoNA](https://mona.fiehnlab.ucdavis.edu) |
| Identificands QuEChERS LC-HRMS & NORMAN-SLE S26 AAFC Mycotoxins | Known Methods, Targeted Method (on-demand) | CC BY 4.0 | [Zenodo](https://doi.org/10.5281/zenodo.19135094) |
| WHO International Pharmacopoeia (Ph.Int., 13th ed., 2025) | Known Methods (opt-in on-demand only; never bundled) | CC BY-NC-SA 3.0 IGO (non-commercial use only) | [WHO Ph.Int.](https://doi.org/10.2471/B09310) |

### Domain MASST file lists

Spectrum in Which Set ships a reduced copy of the file lists of microbeMASST, plantMASST, tissueMASST, foodMASST and personalCareProductMASST: dataset, file name, domain and category. They come from [github.com/robinschmid/microbe_masst](https://github.com/robinschmid/microbe_masst) (MIT License, Copyright (c) 2023 Robin Schmid), snapshot commit `5dd2a0f6981697d9a10c26750c45013ca50ab328` of 14 August 2026. Blank and QC files are dropped. The notice is in `THIRD_PARTY_NOTICES.md`.

If you use these results, cite the tools:

- microbeMASST: [Nature Microbiology 2024, doi:10.1038/s41564-023-01575-9](https://doi.org/10.1038/s41564-023-01575-9).
- plantMASST: [bioRxiv, doi:10.1101/2024.05.13.593988](https://doi.org/10.1101/2024.05.13.593988).
- tissueMASST: [bioRxiv, doi:10.1101/2025.04.28.651123](https://doi.org/10.1101/2025.04.28.651123).
- foodMASST: [npj Science of Food, doi:10.1038/s41538-022-00137-3](https://doi.org/10.1038/s41538-022-00137-3).

The repository lists these as the publications of the search tools. It lists no paper for personalCareProductMASST.

## In the interface

| Name | For | License |
|---|---|---|
| Ketcher | Drawing structures | Apache-2.0 |
| Plotly.js | Spectra and figures | MIT |
| 3Dmol.js | 3D structures | |
| React | The interface | MIT |

## Other packages

mzDesk also uses FastAPI (MIT), Uvicorn (BSD-3-Clause), NumPy and SciPy (BSD), scikit-learn (BSD-3-Clause, the CCS model), gensim (LGPL-2.1, for Spec2Vec), Plotly for Python (MIT) and Matplotlib (Matplotlib license). The local version gets a Java runtime from the jdk4py package, used by MetFrag.
