#!/usr/bin/env python3
"""Offline reproducible builder for mzdesk/data/known_methods/epa_niosh_methods.jsonl.gz.

Extracts 100% US Federal Public Domain (17 U.S.C. § 105) analytical chromatography methods from:
  1. US EPA SW-846 Determinative Chromatography Methods (live Master Index HTML + official EPA PDFs)
  2. US EPA Core PFAS, Drinking Water, and Clean Water Act Methods (official EPA PDFs:
     1633A, 533, 537.1, 8327, 524.2, 525.2, 531.2, 549.2, 624.1, 625.1, 1613B, 1694,
     plus 1698, 1699, 608.3, 8330B)
  3. CDC/NIOSH Manual of Analytical Methods (NMAM 5th Edition preferred + 4th Edition HTML
     indexes and Page-1 MEASUREMENT boxes parsed from official CDC PDFs)

Resolves CAS Registry Numbers to RDKit-validated organic small-molecule structures via
the US EPA Substance Registry Services (SRS) REST API with PubChem PUG REST fallback.

Usage:
    python3 mzdesk/methods/epa_niosh_build/build.py [--cache-dir DIR] [--out PATH]
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import fitz
import requests
from bs4 import BeautifulSoup
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUT = ROOT / "mzdesk" / "data" / "known_methods" / "epa_niosh_methods.jsonl.gz"
DEFAULT_CACHE = Path("/tmp/mzdesk_epa_niosh_cache")

USER_AGENT = "mzDesk-MethodsBuilder/1.0 (scientific research tool)"
HEADERS_HTML = {
    "User-Agent": USER_AGENT,
    "Accept": "text/html,application/xhtml+xml,application/xml;q=0.9,*/*;q=0.8",
    "Accept-Language": "en-US,en;q=0.9",
}
HEADERS_PDF = {
    "User-Agent": USER_AGENT,
    "Accept": "application/pdf,*/*;q=0.8",
    "Accept-Language": "en-US,en;q=0.9",
}

SW846_INDEX_URL = "https://www.epa.gov/hw-sw846/basic-information-about-how-use-sw-846"
NIOSH5_NUMBER_URL = "https://www.cdc.gov/niosh/nmam/number.html"
NIOSH5_CAS_URL = "https://www.cdc.gov/niosh/nmam/cas.html"
NIOSH4_LIST_URLS = [
    "https://www.cdc.gov/niosh/nmam/nmam4th/method-2000.html",
    "https://www.cdc.gov/niosh/nmam/nmam4th/method-4000.html",
    "https://www.cdc.gov/niosh/nmam/nmam4th/method-6000.html",
    "https://www.cdc.gov/niosh/nmam/nmam4th/method-8000.html",
    "https://www.cdc.gov/niosh/nmam/nmam4th/method-9999.html",
]
NIOSH4_CAS_URL = "https://www.cdc.gov/niosh/nmam/nmam4th/method-casall.html"

EPA_SRS_URL = "https://cdxapps.epa.gov/oms-substance-registry-services/rest-api/substance/cas/{cas}"
PUBCHEM_CAS_URL = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{cas}"
    "/property/SMILES,ConnectivitySMILES,InChIKey,Title/JSON"
)

CAS_RE = re.compile(r"(?<!\d)(\d{2,7}-\d{2}-\d)(?!\d)")
FORBIDDEN_RE = re.compile(r"\b(?:mrm|srm|transitions?|collision\s+energ(?:y|ies))\b", re.I)

# Isotope-label name markers (secondary guard in addition to RDKit atom isotope check)
ISOTOPE_NAME_RE = re.compile(
    r"(?:\b13C\d*|\b15N\d*|\b18O\d*|\b37Cl\d*|\[13C|\[2H|\[15N|-d\d+\b|\bd\d+-|deuterated|labeled\b|labelled\b)",
    re.I,
)

# Common reagents / derivatizing agents / solvents that should never be misparsed from PDF prose
REAGENT_CAS_EXCLUDE = {
    "7732-18-5",  # water
    "1310-73-2",  # NaOH
    "1336-21-6",  # NH4OH
    "631-61-8",   # ammonium acetate
    "10043-35-3", # boric acid
    "1303-96-4",  # sodium tetraborate
    "7664-93-9",  # H2SO4
    "7647-01-0",  # HCl
    "7697-37-2",  # HNO3
    "7664-38-2",  # H3PO4
    "643-79-8",   # o-phthalaldehyde (OPA post-column reagent)
    "13242-44-9", # N,N-dimethyl-2-mercaptoethylamine HCl (OPA reagent)
    "672-99-1",   # BDMC surrogate in 531.2
}


# ----------------------------------------------------------------------------
# Verified chromatographic conditions from official US EPA method PDFs
# (Each entry verified directly against the downloaded official epa.gov PDF.)
# ----------------------------------------------------------------------------
SW846_CONDITIONS = {
    "8011": {
        "technique": "GC",
        "column": "GC · 100% dimethylpolysiloxane (DB-1), 0.32 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He; 40 °C (4 min) → 200 °C",
        "detector": "ECD",
        "notes": "Microextraction with hexane; dual-column confirmation recommended.",
    },
    "8015C": {
        "technique": "GC",
        "column": "GC · PEG (DB-Wax) or 5% phenyl-methylpolysiloxane (DB-5), 0.53 mm × 30 m, 1.0 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "FID",
        "notes": "Covers nonhalogenated volatile and semivolatile organics (alcohols, ketones, ethers, glycols, DRO/GRO).",
    },
    "8021B": {
        "technique": "GC",
        "column": "GC · VOCOL or DB-624 wide-bore capillary, 0.75 mm × 60 m, 1.5 µm",
        "mobile": "GC; carrier gas He; purge-and-trap; 10 °C → 160 °C temperature programme",
        "detector": "PID / ELCD",
        "notes": "Photoionization (PID) and electrolytic conductivity (ELCD) detectors in series for aromatic and halogenated VOCs.",
    },
    "8031": {
        "technique": "GC",
        "column": "GC · Porapak Q packed glass column, 1.8 m (6 ft), 80/100 mesh",
        "mobile": "GC; carrier gas He; isothermal / temperature programme",
        "detector": "NPD",
        "notes": "Microextraction or direct aqueous injection for acrylonitrile.",
    },
    "8032A": {
        "technique": "GC",
        "column": "GC · 10% FFAP on Chromosorb W (or DB-Wax capillary), 1.8 m",
        "mobile": "GC; carrier gas He or Ar/CH4; temperature programme",
        "detector": "ECD",
        "notes": "Bromination derivatization of acrylamide to 2,3-dibromopropionamide prior to GC-ECD.",
    },
    "8033": {
        "technique": "GC",
        "column": "GC · PEG (DB-Wax), 0.53 mm × 15 m, 1.0 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "NPD",
        "notes": "Direct aqueous injection or purge-and-trap for acetonitrile.",
    },
    "8041A": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5) / 14% cyanopropylphenyl (DB-1701), 0.53 mm × 30 m, 0.83–1.5 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "FID / ECD",
        "notes": "Free phenols by GC-FID or pentafluorobenzyl bromide (PFBBr) derivatives by GC-ECD.",
    },
    "8061A": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5) / DB-1701, 0.53 mm × 30 m, 1.5 µm",
        "mobile": "GC; carrier gas He; 150 °C → 270 °C temperature programme",
        "detector": "ECD",
        "notes": "Dual-column capillary GC-ECD for phthalate esters.",
    },
    "8070A": {
        "technique": "GC",
        "column": "GC · 10% Carbowax 20M / 2% KOH on Chromosorb W-AW, 4 mm × 1.8 m (or DB-Wax capillary)",
        "mobile": "GC; carrier gas He; 110 °C → 210 °C temperature programme",
        "detector": "NPD / ELCD",
        "notes": "Determination of nitrosamines with nitrogen-phosphorus or reductive Hall electrolytic conductivity detection.",
    },
    "8081B": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5) / 14% cyanopropylphenyl (DB-1701), 0.32–0.53 mm × 30 m",
        "mobile": "GC; carrier gas He or H2; dual-column temperature programme",
        "detector": "ECD",
        "notes": "Organochlorine pesticides by dual-column capillary GC-ECD or ELCD.",
    },
    "8082A": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5 / SE-54), 0.25–0.53 mm × 30 m, 0.25–1.0 µm",
        "mobile": "GC; carrier gas He or H2; 100 °C → 280 °C temperature programme",
        "detector": "ECD",
        "notes": "Polychlorinated biphenyls (PCBs) as Aroclors or individual congeners by capillary GC-ECD.",
    },
    "8085": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5) / 50% phenyl (DB-17), 0.32 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "AED",
        "notes": "Compound-independent elemental quantitation of pesticides by GC with atomic emission detection (C, Cl, N, P, S, F, Br).",
    },
    "8091": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5) / DB-1701, 0.53 mm × 30 m, 0.83–1.5 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "ECD / NPD",
        "notes": "Nitroaromatics and cyclic ketones (isophorone) by dual-column capillary GC.",
    },
    "8095": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (HP-5 / DB-5), 0.53 mm × 15 m, 1.5 µm (confirm: DB-1701 or Rtx-200)",
        "mobile": "GC; carrier gas He or H2; 100 °C → 250 °C temperature programme",
        "detector": "ECD",
        "notes": "Nitroaromatic, nitramine, and nitrate ester explosives by capillary GC-ECD.",
    },
    "8100": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (SE-54 / DB-5), 0.25 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He; 100 °C → 280 °C temperature programme",
        "detector": "FID",
        "notes": "Polynuclear aromatic hydrocarbons (PAHs) by capillary GC-FID.",
    },
    "8111": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5) / DB-1701, 0.53 mm × 30 m, 0.83–1.5 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "ECD / ELCD",
        "notes": "Haloethers by dual-column capillary GC with ECD or ELCD.",
    },
    "8121": {
        "technique": "GC",
        "column": "GC · 50% trifluoropropyl-methylpolysiloxane (DB-210) / DB-5, 0.53 mm × 30 m",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "ECD",
        "notes": "Chlorinated hydrocarbons by dual-column capillary GC-ECD.",
    },
    "8131": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (SE-54 / DB-5), 0.25 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "NPD",
        "notes": "Aniline and selected substituted anilines by capillary GC-NPD.",
    },
    "8141B": {
        "technique": "GC",
        "column": "GC · 50% trifluoropropyl (DB-210) / 5% phenyl-methylpolysiloxane (DB-5), 0.53 mm × 30 m, 1.0 µm",
        "mobile": "GC; carrier gas He; dual-column temperature programme",
        "detector": "FPD / NPD",
        "notes": "Organophosphorus pesticides and triazine herbicides by capillary GC with flame photometric or nitrogen-phosphorus detection.",
    },
    "8151A": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5) / DB-1701, 0.25 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "ECD",
        "notes": "Chlorinated acid herbicides derivatized by methylation (diazomethane) or PFBBr esterification.",
    },
    "8260D": {
        "technique": "GC",
        "column": "GC · 6% cyanopropylphenyl-94% dimethylpolysiloxane (DB-624 / VOCOL), 0.25 mm × 30 m, 1.4 µm",
        "mobile": "GC; carrier gas He; purge-and-trap or headspace; 35–45 °C → 220 °C temperature programme",
        "detector": "MS (GC-EI)",
        "notes": "Core SW-846 GC-MS method for volatile organic compounds (70 eV EI, full scan m/z 35–260).",
    },
    "8261": {
        "technique": "GC",
        "column": "GC · VOCOL fused-silica capillary, 0.53 mm × 60 m, 3.0 µm",
        "mobile": "GC; carrier gas He; vacuum distillation introduction; temperature programme",
        "detector": "MS (GC-EI)",
        "notes": "Volatile and semivolatile organics by vacuum distillation coupled to GC-MS.",
    },
    "8270E": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5ms), 0.25 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He; 40 °C → 320 °C temperature programme; 1.0 mL/min",
        "detector": "MS (GC-EI)",
        "notes": "Core SW-846 GC-MS method for semivolatile organic compounds (70 eV EI, full scan m/z 35–500).",
    },
    "8275A": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5ms), 0.25 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He; thermal extraction (340 °C); temperature programme",
        "detector": "MS (GC-EI)",
        "notes": "Thermal extraction capillary GC-MS for PAHs and PCBs in soils, sludges, and solid wastes.",
    },
    "8276": {
        "technique": "GC",
        "column": "GC · DB-XLB fused-silica capillary, 0.25 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He; methane reagent gas (NICI); temperature programme",
        "detector": "MS (GC-NICI)",
        "notes": "Toxaphene and toxaphene congeners by capillary GC with negative-ion chemical ionization MS.",
    },
    "8280B": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5), 0.25 mm × 60 m, 0.25 µm (confirm: SP-2331 / DB-225)",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "MS (GC-EI)",
        "notes": "Polychlorinated dibenzo-p-dioxins (PCDDs) and dibenzofurans (PCDFs) by HRGC/LRMS.",
    },
    "8290A": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5), 0.25 mm × 60 m, 0.25 µm (confirm: DB-225 / SP-2331)",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "MS (GC-EI, HRMS)",
        "notes": "Isotope dilution HRGC/HRMS (resolution ≥10,000) for 2,3,7,8-substituted PCDDs and PCDFs.",
    },
    "8310": {
        "technique": "LC",
        "column": "C18 (HC-ODS Sil-X), 2.6 × 250 mm, 5 µm",
        "mobile": "A: water; B: ACN; 40% B (5 min) → 100% B gradient; 0.5–1.0 mL/min",
        "detector": "UV 254 nm / FLD",
        "notes": "Polynuclear aromatic hydrocarbons (16 priority PAHs) by RP-HPLC with UV (254 nm) and fluorescence (ex 280 / em >389 nm) detection.",
    },
    "8315A": {
        "technique": "LC",
        "column": "C18 (Zorbax ODS), 4.6 × 250 mm, 5 µm",
        "mobile": "A: water; B: ACN; 60→100% B gradient; 1.0–1.5 mL/min",
        "detector": "UV 360 nm",
        "notes": "Carbonyl compounds (aldehydes and ketones) derivatized with 2,4-dinitrophenylhydrazine (DNPH) before RP-HPLC-UV.",
    },
    "8316": {
        "technique": "LC",
        "column": "C18 (Zorbax ODS), 4.6 × 250 mm, 10 µm, 25 °C",
        "mobile": "isocratic 100% degassed water; 2.0 mL/min",
        "detector": "UV 195 nm",
        "notes": "Direct aqueous injection RP-HPLC-UV for acrylamide, acrylonitrile, and acrolein (195 nm / 210 nm).",
    },
    "8318A": {
        "technique": "LC",
        "column": "C18, 4.6 × 250 mm, 5 µm, 30–42 °C",
        "mobile": "A: water; B: ACN; 15→70% B gradient; 1.0 mL/min",
        "detector": "FLD (ex 330 / em 465 nm)",
        "notes": "N-methylcarbamates by RP-HPLC with post-column alkaline hydrolysis and o-phthalaldehyde (OPA) fluorescence detection.",
    },
    "8321B": {
        "technique": "LC",
        "column": "C18, 2.0–4.6 × 150–250 mm, 3–5 µm",
        "mobile": "A: 50–100 mM ammonium acetate in water; B: MeOH or ACN; gradient; 0.2–1.0 mL/min",
        "detector": "MS (LC-TS/ESI) / UV",
        "notes": "Solvent-extractable nonvolatile compounds (chlorinated phenoxyacid herbicides, organophosphates, dyes, carbamates) by HPLC-MS or UV.",
    },
    "8325": {
        "technique": "LC",
        "column": "C18 (Waters Nova-Pak C18), 2.0 × 150–200 mm, 4 µm",
        "mobile": "A: 10 mM ammonium acetate in water; B: MeOH; gradient; 0.2–0.4 mL/min",
        "detector": "MS (LC-PB-EI)",
        "notes": "Solvent-extractable nonvolatile compounds (benzidines, azo dyes) by HPLC with particle-beam EI-MS.",
    },
    "8330B": {
        "technique": "LC",
        "column": "C18 (Supelco LC-18), 4.6 × 250 mm, 5 µm (confirm: CN or Phenyl-Hexyl)",
        "mobile": "isocratic MeOH/water (50:50); 1.5 mL/min",
        "detector": "UV 254 nm",
        "notes": "Nitroaromatics, nitramines, and nitrate ester explosives (HMX, RDX, TNT, DNT, PETN, NG) by RP-HPLC-UV.",
    },
    "8331": {
        "technique": "LC",
        "column": "C18 (Supelco LC-18), 4.6 × 250 mm, 5 µm",
        "mobile": "isocratic MeOH/water (55:45) + 1-decanesulfonic acid (ion-pair); 1.0 mL/min",
        "detector": "UV 280 nm",
        "notes": "Tetrazene by ion-pair reversed-phase HPLC-UV.",
    },
    "8332": {
        "technique": "LC",
        "column": "CN (Waters Radial-Pak CN), 10 µm (confirm: C18, 4.6 × 250 mm, 5 µm)",
        "mobile": "isocratic ACN/water; 1.0–1.5 mL/min",
        "detector": "UV 214 nm",
        "notes": "Nitroglycerine by HPLC-UV at 214 nm.",
    },
    "8410": {
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5), 0.32 mm × 30 m, 1.0 µm",
        "mobile": "GC; carrier gas He; 40 °C → 300 °C temperature programme",
        "detector": "FT-IR",
        "notes": "Semivolatile organics by capillary GC with vapor-phase FT-IR spectrometry.",
    },
    "8430": {
        "technique": "GC",
        "column": "GC · PEG (DB-Wax Megabore), 0.53 mm × 30 m, 1.0 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "FT-IR",
        "notes": "Bis(2-chloroethyl) ether and hydrolysis products by direct aqueous injection capillary GC-FT-IR.",
    },
}

# Core high-value EPA PFAS, Drinking Water, and Clean Water methods (official PDFs)
CORE_EPA_METHODS = [
    {
        "method_id": "1633A",
        "label": "EPA 1633A (PFAS)",
        "program": "CWA / PFAS",
        "title": "Analysis of Per- and Polyfluoroalkyl Substances (PFAS) in Aqueous, Solid, Biosolids, and Tissue Samples by LC-MS/MS",
        "technique": "LC",
        "column": "C18 (Waters ACQUITY UPLC BEH C18), 2.1 × 50 mm, 1.7 µm, 40 °C",
        "mobile": "A: 2 mM ammonium acetate in 95:5 water/ACN; B: ACN; 2→95% B in 10 min; 0.35–0.40 mL/min",
        "detector": "MS/MS (ESI−)",
        "matrix": "wastewater, surface water, groundwater, soil, sediment, biosolids, tissue",
        "edition": "Rev. A (Dec 2024)",
        "pdf_url": "https://www.epa.gov/system/files/documents/2024-12/method-1633a-december-5-2024-508-compliant.pdf",
        "notes": "40 target PFAS across 9 classes; WAX SPE + carbon cleanup; isotope dilution; C18 guard and delay columns.",
        "extract": {"pages": [58, 59]},
    },
    {
        "method_id": "533",
        "label": "EPA 533 (PFAS)",
        "program": "DW / PFAS",
        "title": "Determination of Per- and Polyfluoroalkyl Substances in Drinking Water by Isotope Dilution Anion Exchange SPE and LC/MS/MS",
        "technique": "LC",
        "column": "C18 (Phenomenex Gemini C18), 2.0 × 50 mm, 3.0 µm",
        "mobile": "A: 20 mM ammonium acetate in water; B: MeOH; 5→95% B in 20 min; 0.25 mL/min",
        "detector": "MS/MS (ESI−)",
        "matrix": "drinking water",
        "edition": "Nov 2019 (EPA 815-B-19-020)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2019-12/documents/method-533-815b19020.pdf",
        "notes": "25 short- and medium-chain PFAS (C4–C12, ether carboxylates/sulfonates, fluorotelomers); WAX SPE and isotope dilution.",
        "extract": {"pages": [5]},
    },
    {
        "method_id": "537.1",
        "label": "EPA 537.1 (PFAS)",
        "program": "DW / PFAS",
        "title": "Determination of Selected Per- and Polyfluorinated Alkyl Substances in Drinking Water by SPE and LC/MS/MS",
        "technique": "LC",
        "column": "C18 (Waters Atlantis dC18), 2.1 × 150 mm, 5.0 µm",
        "mobile": "A: 20 mM ammonium acetate in water; B: MeOH; 40→90% B in 25 min; 0.30 mL/min",
        "detector": "MS/MS (ESI−)",
        "matrix": "drinking water",
        "edition": "Ver. 2.0 (Mar 2020, EPA/600/R-20/006)",
        "pdf_url": "https://cfpub.epa.gov/si/si_public_file_download.cfm?p_download_id=539984&Lab=CESER",
        "notes": "18 drinking-water PFAS including PFOS, PFOA, PFHxS, PFNA, HFPO-DA (GenX), ADONA, 9Cl-PF3ONS, 11Cl-PF3OUdS; SDVB SPE.",
        "extract": {"pages": [2], "stop_pat": r"^a\s+Some PFAS"},
    },
    {
        "method_id": "8327",
        "label": "EPA 8327 (PFAS)",
        "program": "SW-846 / PFAS",
        "title": "Per- and Polyfluoroalkyl Substances (PFAS) by Liquid Chromatography/Tandem Mass Spectrometry (LC/MS/MS)",
        "technique": "LC",
        "column": "C18 (Agilent ZORBAX RRHD SB-C18 or equiv.), 2.1 × 100 mm, 1.8 µm, 35–50 °C",
        "mobile": "A: 20 mM ammonium acetate in water; B: ACN; 0→100% B in 14 min; 0.30–0.40 mL/min",
        "detector": "MS/MS (ESI−)",
        "matrix": "groundwater, surface water, wastewater effluent",
        "edition": "Rev. 0 (Jul 2021, SW-846 Update VII)",
        "pdf_url": "https://www.epa.gov/system/files/documents/2021-07/8327.pdf",
        "notes": "24 target PFAS by direct injection (1:1 aqueous/MeOH + 0.1% acetic acid) with isolator column.",
        "extract": {"pages": [2, 3]},
    },
    {
        "method_id": "524.2",
        "label": "EPA 524.2",
        "program": "Drinking Water",
        "title": "Measurement of Purgeable Organic Compounds in Water by Capillary Column GC/MS",
        "technique": "GC",
        "column": "GC · VOCOL (0.75 mm × 60 m, 1.5 µm) or DB-624 (0.53 mm × 30 m, 3.0 µm)",
        "mobile": "GC; carrier gas He; purge-and-trap; 10 °C → 160–220 °C temperature programme",
        "detector": "MS (GC-EI)",
        "matrix": "drinking water, surface water, groundwater",
        "edition": "Rev. 4.1 (1995)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2015-06/documents/epa-524.2.pdf",
        "notes": "Purgeable volatile organic compounds (VOCs) in drinking water by capillary GC-MS (70 eV EI).",
        "extract": {"pages": [2, 3, 4]},
    },
    {
        "method_id": "525.2",
        "label": "EPA 525.2",
        "program": "Drinking Water",
        "title": "Determination of Organic Compounds in Drinking Water by Liquid-Solid Extraction and Capillary Column GC/MS",
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5ms), 0.25 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He (33 cm/s); 45 °C (1 min) → 130 °C → 320 °C multi-ramp",
        "detector": "MS (GC-EI)",
        "matrix": "drinking water, source water",
        "edition": "Rev. 2.0 (1995)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2015-10/documents/method_525-2_rev-2_1995.pdf",
        "notes": "Semivolatile organics (pesticides, triazines including atrazine, PAHs, phthalates, PCBs) by C18 SPE and GC-MS (70 eV EI).",
        "extract": {"pages": [3, 4, 5, 6]},
    },
    {
        "method_id": "531.2",
        "label": "EPA 531.2",
        "program": "Drinking Water",
        "title": "Measurement of N-Methylcarbamoyloximes and N-Methylcarbamates in Water by Direct Aqueous Injection HPLC with Postcolumn Derivatization",
        "technique": "LC",
        "column": "C18 (Waters Carbamate C18), 3.9 × 150 mm, 4.0 µm, 30 °C",
        "mobile": "A: water; B: MeOH; C: ACN; 12% B → 25% B / 25% C in 16 min; 1.5 mL/min",
        "detector": "FLD (ex 340 / em 465 nm)",
        "matrix": "drinking water",
        "edition": "Rev. 1.0 (Sep 2001)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2015-06/documents/epa-531.2.pdf",
        "notes": "Direct aqueous injection RP-HPLC with post-column alkaline hydrolysis (80 °C) and OPA fluorescence detection.",
        "extract": {"pages": [2]},
    },
    {
        "method_id": "549.2",
        "label": "EPA 549.2",
        "program": "Drinking Water",
        "title": "Determination of Diquat and Paraquat in Drinking Water by Liquid-Solid Extraction and HPLC with UV Detection",
        "technique": "LC",
        "column": "C18 / polymer-RP (Phenomenex Spherisorb 4.6 × 100 mm, 3 µm or RP-C18), 35 °C",
        "mobile": "isocratic aqueous ion-pair (H3PO4 + diethylamine + 1-hexanesulfonate); 2.0 mL/min",
        "detector": "UV/PDA 257 / 308 nm",
        "matrix": "drinking water",
        "edition": "Rev. 1.0 (Jun 1997)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2015-06/documents/epa-549.2.pdf",
        "notes": "C8 SPE + ion-pair HPLC with photodiode array detection (paraquat 257 nm, diquat 308 nm).",
        "extract": {"pages": [2]},
    },
    {
        "method_id": "624.1",
        "label": "EPA 624.1",
        "program": "Clean Water Act",
        "title": "Purgeables by GC/MS (40 CFR Part 136)",
        "technique": "GC",
        "column": "GC · 6% cyanopropylphenyl-94% dimethylpolysiloxane (DB-624 / VOCOL), 0.25–0.53 mm × 30–60 m",
        "mobile": "GC; carrier gas He or H2; purge-and-trap; temperature programme",
        "detector": "MS (GC-EI)",
        "matrix": "wastewater, industrial discharge",
        "edition": "Dec 2016 (EPA 821-R-16-008)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2017-08/documents/method_624-1_2016.pdf",
        "notes": "Clean Water Act 40 CFR Part 136 method for purgeable volatile organic priority pollutants by GC-MS.",
        "extract": {"pages": [28, 29, 30, 31]},
    },
    {
        "method_id": "625.1",
        "label": "EPA 625.1",
        "program": "Clean Water Act",
        "title": "Base/Neutrals and Acids by GC/MS (40 CFR Part 136)",
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5ms), 0.25 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He or H2; 40 °C → 320 °C temperature programme",
        "detector": "MS (GC-EI)",
        "matrix": "wastewater, industrial discharge",
        "edition": "Dec 2016 (EPA 821-R-16-009)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2017-08/documents/method_625-1_2016.pdf",
        "notes": "Clean Water Act 40 CFR Part 136 method for base/neutral and acid semivolatile organic compounds by GC-MS.",
        "extract": {"pages": [37, 38, 39, 40, 41, 42, 43, 44, 45]},
    },
    {
        "method_id": "1613B",
        "label": "EPA 1613B",
        "program": "Clean Water Act",
        "title": "Tetra- through Octa-Chlorinated Dioxins and Furans by Isotope Dilution HRGC/HRMS",
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5), 0.25 mm × 60 m (confirm: DB-225, 0.25 mm × 30 m)",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "MS (GC-EI, HRMS)",
        "matrix": "wastewater, soil, sediment, biosolids, tissue",
        "edition": "Rev. B (Oct 1994)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2015-08/documents/method_1613b_1994.pdf",
        "notes": "17 toxic 2,3,7,8-substituted PCDD/PCDF congeners by isotope dilution HRGC/HRMS (resolution ≥10,000, 28–40 eV EI).",
        "extract": {"pages": [65], "x_max": 290, "exclude_line_pat": r"Total[- ]|13C|37Cl"},
    },
    {
        "method_id": "1698",
        "label": "EPA 1698",
        "program": "Clean Water Act",
        "title": "Steroids and Hormones in Water, Soil, Sediment, and Biosolids by HRGC/HRMS",
        "technique": "GC",
        "column": "GC · 5% phenyl-methylpolysiloxane (DB-5ms), 0.25 mm × 30 m, 0.25 µm",
        "mobile": "GC; carrier gas He; temperature programme (TMS derivatization)",
        "detector": "MS (GC-EI, HRMS)",
        "matrix": "water, soil, sediment, biosolids",
        "edition": "Dec 2007 (EPA-821-R-08-003)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2015-10/documents/method_1698_2007.pdf",
        "notes": "27 natural and synthetic steroids and hormones derivatized to trimethylsilyl (TMS) ethers/esters and analyzed by isotope dilution HRGC/HRMS.",
        "extract": {"pages": [54], "x_max": 300},
    },
    {
        "method_id": "1699",
        "label": "EPA 1699",
        "program": "Clean Water Act",
        "title": "Pesticides in Water, Soil, Sediment, Biosolids, and Tissue by HRGC/HRMS",
        "technique": "GC",
        "column": "GC · 50% phenyl-methylpolysiloxane (DB-17), 0.25 mm × 60 m, 0.10 µm",
        "mobile": "GC; carrier gas He; temperature programme",
        "detector": "MS (GC-EI, HRMS)",
        "matrix": "water, soil, sediment, biosolids, tissue",
        "edition": "Dec 2007 (EPA-821-R-08-001)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2015-10/documents/method_1699_2007.pdf",
        "notes": "Organochlorine, organophosphorus, triazine, and pyrethroid pesticides by isotope dilution HRGC/HRMS.",
        "extract": {"pages": [68, 69], "x_max": 300},
    },
    {
        "method_id": "608.3",
        "label": "EPA 608.3",
        "program": "Clean Water Act",
        "title": "Organochlorine Pesticides and PCBs by GC/HSD (40 CFR Part 136)",
        "technique": "GC",
        "column": "GC · DB-608 / DB-1701 capillary, 0.53 mm × 30 m, 0.83–1.0 µm",
        "mobile": "GC; carrier gas He or H2; temperature programme",
        "detector": "ECD",
        "matrix": "wastewater, industrial discharge",
        "edition": "Dec 2016 (EPA 821-R-16-005)",
        "pdf_url": "https://www.epa.gov/sites/default/files/2017-08/documents/method_608-3_2016.pdf",
        "notes": "Clean Water Act 40 CFR Part 136 method for organochlorine pesticides and PCBs by capillary GC with halogen-specific detection (ECD/ELCD).",
        "extract": {"pages": [47, 48, 49]},
    },
]

EPA_1694_PDF_URL = "https://www.epa.gov/sites/default/files/2015-10/documents/method_1694_2007.pdf"
EPA_1694_GROUPS = {
    "G1": {
        "method_id": "1694-G1",
        "label": "EPA 1694 (PPCPs · ESI+)",
        "program": "CWA / PPCPs",
        "title": "Pharmaceuticals and Personal Care Products in Water, Soil, Sediment, and Biosolids by HPLC/MS/MS (Group 1: Acidic SPE, ESI+)",
        "technique": "LC",
        "column": "C18 (Waters XTerra C18), 2.1 × 100 mm, 3.5 µm, 40 °C",
        "mobile": "A: water + 0.3% formic acid + 0.1% ammonium formate; B: ACN/MeOH (1:1); 5→88% B in 22.5 min; 0.15–0.30 mL/min",
        "detector": "MS/MS (ESI+)",
        "matrix": "water, soil, sediment, biosolids",
        "edition": "Dec 2007 (EPA-821-R-08-002)",
        "pdf_url": EPA_1694_PDF_URL,
        "notes": "Group 1 PPCPs (e.g. caffeine, acetaminophen, carbamazepine, fluoroquinolones, macrolides, sulfonamides) by HLB SPE (pH 2) and RP-LC-MS/MS in ESI+.",
    },
    "G2": {
        "method_id": "1694-G2",
        "label": "EPA 1694 (PPCPs · Tetracyclines)",
        "program": "CWA / PPCPs",
        "title": "Pharmaceuticals and Personal Care Products in Water, Soil, Sediment, and Biosolids by HPLC/MS/MS (Group 2: Tetracyclines, ESI+)",
        "technique": "LC",
        "column": "C18 (Waters XTerra C18), 2.1 × 100 mm, 3.5 µm, 40 °C",
        "mobile": "A: water + 5 mM oxalic acid; B: ACN/MeOH (1:1) + 5 mM oxalic acid; 10→90% B in 20 min; 0.20–0.23 mL/min",
        "detector": "MS/MS (ESI+)",
        "matrix": "water, soil, sediment, biosolids",
        "edition": "Dec 2007 (EPA-821-R-08-002)",
        "pdf_url": EPA_1694_PDF_URL,
        "notes": "Group 2 tetracyclines and epimers/anhydro degradates by HLB SPE (pH 2, EDTA) and oxalic acid RP-LC-MS/MS in ESI+.",
    },
    "G3": {
        "method_id": "1694-G3",
        "label": "EPA 1694 (PPCPs · ESI−)",
        "program": "CWA / PPCPs",
        "title": "Pharmaceuticals and Personal Care Products in Water, Soil, Sediment, and Biosolids by HPLC/MS/MS (Group 3: Acidic SPE, ESI−)",
        "technique": "LC",
        "column": "C18 (Waters XTerra MS C18), 2.1 × 100 mm, 3.5 µm, 40 °C",
        "mobile": "A: water + 0.1% ammonium acetate + 0.1% acetic acid; B: MeOH/ACN (1:1); 40→100% B in 7 min; 0.20 mL/min",
        "detector": "MS/MS (ESI−)",
        "matrix": "water, soil, sediment, biosolids",
        "edition": "Dec 2007 (EPA-821-R-08-002)",
        "pdf_url": EPA_1694_PDF_URL,
        "notes": "Group 3 acidic PPCPs (gemfibrozil, ibuprofen, naproxen, triclocarban, triclosan, warfarin) by HLB SPE (pH 2) and RP-LC-MS/MS in ESI−.",
    },
    "G4": {
        "method_id": "1694-G4",
        "label": "EPA 1694 (PPCPs · HILIC)",
        "program": "CWA / PPCPs",
        "title": "Pharmaceuticals and Personal Care Products in Water, Soil, Sediment, and Biosolids by HPLC/MS/MS (Group 4: Basic SPE, HILIC ESI+)",
        "technique": "LC",
        "column": "HILIC (Waters Atlantis HILIC), 2.1 × 100 mm, 3.0 µm, 40 °C",
        "mobile": "A: water + 0.1% acetic acid/ammonium acetate buffer; B: ACN; 98→70% B in 5 min; 0.25 mL/min",
        "detector": "MS/MS (ESI+)",
        "matrix": "water, soil, sediment, biosolids",
        "edition": "Dec 2007 (EPA-821-R-08-002)",
        "pdf_url": EPA_1694_PDF_URL,
        "notes": "Group 4 polar basic PPCPs (albuterol, cimetidine, metformin, ranitidine) by HLB SPE (pH 10) and HILIC-MS/MS in ESI+.",
    },
}


# ----------------------------------------------------------------------------
# HTTP helpers (GET-only, polite rate limiting, local disk caching)
# ----------------------------------------------------------------------------
def fetch_cached(
    session: requests.Session,
    url: str,
    dest: Path,
    *,
    is_pdf: bool = False,
    delay: float = 0.2,
    retries: int = 4,
) -> bool:
    if dest.exists() and dest.stat().st_size > (800 if is_pdf else 200):
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    headers = HEADERS_PDF if is_pdf else HEADERS_HTML
    for attempt in range(retries):
        try:
            r = session.get(url, headers=headers, timeout=40)
            if r.status_code == 200:
                if is_pdf and r.content[:4] != b"%PDF":
                    return False
                dest.write_bytes(r.content)
                time.sleep(delay)
                return True
            if r.status_code in (403, 429, 500, 502, 503, 504):
                time.sleep(1.5 * (attempt + 1))
                continue
            return False
        except requests.RequestException:
            time.sleep(1.5 * (attempt + 1))
    return False


def scrub_forbidden(text: str) -> str:
    """Remove forbidden MS acquisition terms cleanly."""
    if not text:
        return ""
    s = re.sub(r"\(\s*(?:mrm|srm)\s*\)", "", text, flags=re.I)
    s = re.sub(r"\b(?:mrm|srm)\s+mode\b", "MS/MS", s, flags=re.I)
    s = re.sub(r"\b(?:multiple|selected)\s+reaction\s+monitoring\b", "tandem MS", s, flags=re.I)
    s = re.sub(r"\b(?:mrm|srm)\b", "MS/MS", s, flags=re.I)
    s = re.sub(r"\bcollision\s+energ(?:y|ies)\b", "fragmentation setting", s, flags=re.I)
    s = re.sub(r"\btransitions?\b", "ion pair", s, flags=re.I)
    return re.sub(r"\s+", " ", s).strip()


def clean_space(text: str) -> str:
    if not text:
        return ""
    s = text.replace("\u00ad", "").replace("\u200b", "").replace("\xa0", " ")
    s = re.sub(r"\s+", " ", s).strip()
    return s


# ----------------------------------------------------------------------------
# Part 1: US EPA SW-846 Master Index + Core EPA PFAS / DW / CWA PDFs
# ----------------------------------------------------------------------------
def build_sw846_methods(session: requests.Session, cache_dir: Path) -> list[dict]:
    html_path = cache_dir / "sw846_basic.html"
    if not fetch_cached(session, SW846_INDEX_URL, html_path, is_pdf=False, delay=0.2):
        raise RuntimeError(f"Failed to fetch SW-846 Master Index: {SW846_INDEX_URL}")

    soup = BeautifulSoup(html_path.read_text(encoding="utf-8", errors="replace"), "lxml")
    table = soup.find("table")
    if table is None:
        raise RuntimeError("SW-846 Master Index HTML has no table")

    pdf_map_path = cache_dir / "sw846_pdf_urls.json"
    pdf_map: dict[str, str] = json.loads(pdf_map_path.read_text()) if pdf_map_path.exists() else {}

    out = []
    for tr in table.find_all("tr")[1:]:
        tds = tr.find_all("td")
        if len(tds) < 7:
            continue
        vals = [td.get_text(" ", strip=True) for td in tds]
        mid_raw, title, mtype, _analyte, cas_raw, _tech, matrix = vals[:7]
        date_str = vals[7] if len(vals) > 7 else ""
        mid = mid_raw.lstrip("#").strip()

        if mid == "8330A":
            # Upgraded to Rev. 2 Method 8330B (parsed live from epa-8330b.pdf below)
            continue
        if mid not in SW846_CONDITIONS:
            continue
        if "determinative" not in mtype.lower():
            continue

        cas_list = list(dict.fromkeys(CAS_RE.findall(cas_raw)))
        if not cas_list:
            continue

        link = tds[0].find("a", href=True) or tds[1].find("a", href=True)
        page_href = link["href"] if link else ""
        page_url = ("https://www.epa.gov" + page_href) if page_href.startswith("/") else page_href

        pdf_url = pdf_map.get(mid, "")
        if not pdf_url and page_url:
            page_file = cache_dir / "sw846_pages" / f"{mid}.html"
            if fetch_cached(session, page_url, page_file, is_pdf=False, delay=0.1):
                ps = BeautifulSoup(page_file.read_text(encoding="utf-8", errors="replace"), "lxml")
                for a in ps.find_all("a", href=True):
                    ah = a["href"]
                    if ".pdf" in ah.lower() and ("method" in a.get_text().lower() or mid.lower()[:4] in ah.lower()):
                        pdf_url = ("https://www.epa.gov" + ah) if ah.startswith("/") else ah
                        break
                if not pdf_url:
                    for a in ps.find_all("a", href=True):
                        if ".pdf" in a["href"].lower():
                            ah = a["href"]
                            pdf_url = ("https://www.epa.gov" + ah) if ah.startswith("/") else ah
                            break
            if pdf_url:
                pdf_map[mid] = pdf_url

        cond = SW846_CONDITIONS[mid]
        out.append({
            "agency": "EPA",
            "method_id": mid,
            "label": f"EPA {mid}",
            "program": "SW-846",
            "title": clean_space(title),
            "technique": cond["technique"],
            "column": cond["column"],
            "mobile": cond["mobile"],
            "detector": cond["detector"],
            "matrix": clean_space(matrix),
            "edition": f"SW-846 ({date_str})" if date_str else "SW-846",
            "pdf_url": pdf_url or page_url,
            "notes": cond["notes"],
            "cas_list": [c for c in cas_list if c not in REAGENT_CAS_EXCLUDE],
        })

    pdf_map_path.write_text(json.dumps(pdf_map, indent=2, sort_keys=True))

    # Add Method 8330B (Rev. 2, parsed directly from official EPA PDF)
    pdf_8330b = cache_dir / "epa_pdfs" / "8330B.pdf"
    url_8330b = "https://www.epa.gov/sites/default/files/2015-07/documents/epa-8330b.pdf"
    if fetch_cached(session, url_8330b, pdf_8330b, is_pdf=True, delay=0.15):
        cas_8330b = extract_pdf_cas(pdf_8330b, pages=[1])
        cond = SW846_CONDITIONS["8330B"]
        out.append({
            "agency": "EPA",
            "method_id": "8330B",
            "label": "EPA 8330B",
            "program": "SW-846",
            "title": "Nitroaromatics, Nitramines, and Nitrate Esters by High Performance Liquid Chromatography (HPLC)",
            "technique": cond["technique"],
            "column": cond["column"],
            "mobile": cond["mobile"],
            "detector": cond["detector"],
            "matrix": "water, soil, sediment",
            "edition": "Rev. 2 (Oct 2006, SW-846)",
            "pdf_url": url_8330b,
            "notes": cond["notes"],
            "cas_list": cas_8330b,
        })

    return out


def extract_pdf_cas(
    pdf_path: Path,
    pages: list[int],
    x_max: float | None = None,
    stop_pat: str | None = None,
    exclude_line_pat: str | None = None,
) -> list[str]:
    doc = fitz.open(pdf_path)
    found: list[str] = []
    seen: set[str] = set()
    for pno in pages:
        if pno < 1 or pno > len(doc):
            continue
        page = doc[pno - 1]
        if x_max is not None:
            words = page.get_text("words")
            lines: dict[int, list[tuple[float, str]]] = {}
            for x0, y0, _x1, _y1, w, *_ in words:
                if x0 > x_max:
                    continue
                lines.setdefault(round(y0 / 3.0), []).append((x0, w))
            text_lines = [" ".join(w for _, w in sorted(v)) for _, v in sorted(lines.items())]
        else:
            text_lines = page.get_text("text").splitlines()
        for line in text_lines:
            if stop_pat and re.search(stop_pat, line, re.I):
                doc.close()
                return found
            if exclude_line_pat and re.search(exclude_line_pat, line, re.I):
                continue
            for m in CAS_RE.finditer(line):
                c = m.group(1)
                if c not in seen and c not in REAGENT_CAS_EXCLUDE:
                    seen.add(c)
                    found.append(c)
    doc.close()
    return found


def build_epa_1694_methods(session: requests.Session, cache_dir: Path) -> list[dict]:
    pdf_path = cache_dir / "epa_pdfs" / "1694.pdf"
    if not fetch_cached(session, EPA_1694_PDF_URL, pdf_path, is_pdf=True, delay=0.2):
        raise RuntimeError(f"Failed to download EPA 1694 PDF: {EPA_1694_PDF_URL}")

    doc = fitz.open(pdf_path)
    # Extract (compound name, CAS) from Table 1 (pages 47-48), left native columns (x0 <= 330)
    t1_items: list[tuple[str, str]] = []
    for pno in (47, 48):
        words = doc[pno - 1].get_text("words")
        lines: dict[int, list[tuple[float, str]]] = {}
        for x0, y0, _x1, _y1, w, *_ in words:
            if x0 > 330:
                continue
            lines.setdefault(round(y0 / 4.0), []).append((x0, w))
        prev = ""
        for _, v in sorted(lines.items()):
            line = " ".join(w for _, w in sorted(v))
            if "Other standards" in line:
                break
            m = CAS_RE.search(line)
            if m:
                cas = m.group(1)
                name = line[: m.start()].strip()
                if not name and prev:
                    name = prev
                if cas not in REAGENT_CAS_EXCLUDE:
                    t1_items.append((name, cas))
                prev = ""
            elif not re.match(r"^(December|Method|Table|Compound|CAS|23\.0|\d+$)", line):
                prev = line

    def _norm(s: str) -> str:
        return re.sub(r"[^a-z0-9]", "", s.lower())

    # Group retention-time tables (native target sections before labeled compounds)
    def _native_section(pages_1b: list[int]) -> str:
        parts = []
        for pno in pages_1b:
            t = doc[pno - 1].get_text("text")
            # Cut off labeled internal standard section if present
            cut = re.split(r"\bLabeled\s+compounds?\b|\bInstrument\s+internal\s+standards?\b", t, maxsplit=1, flags=re.I)[0]
            parts.append(cut)
        return _norm("\n".join(parts))

    g_texts = {
        "G1": _native_section([50, 51, 52]),
        "G2": _native_section([54]),
        "G3": _native_section([56]),
        "G4": _native_section([58]),
    }
    doc.close()

    # Known tetracyclines/epimers belong to Group 2; all 4 polar bases (albuterol, cimetidine, metformin, ranitidine) to Group 4
    g_cas: dict[str, list[str]] = {"G1": [], "G2": [], "G3": [], "G4": []}
    for name, cas in t1_items:
        base = re.sub(r"\s*\([^)]*\)\s*", "", name).strip()
        n_key = _norm(base)
        low = base.lower()
        if any(k in low for k in ("tetracycline", "doxycycline", "demeclocycline", "minocycline")):
            grp = "G2"
        elif any(k in low for k in ("albuterol", "cimetidine", "metformin", "ranitidine")):
            grp = "G4"
        elif n_key and (n_key in g_texts["G3"] or (len(n_key) >= 7 and n_key[:9] in g_texts["G3"])):
            grp = "G3"
        elif n_key and (n_key in g_texts["G2"] or (len(n_key) >= 7 and n_key[:9] in g_texts["G2"])):
            grp = "G2"
        elif n_key and (n_key in g_texts["G4"]):
            grp = "G4"
        else:
            grp = "G1"
        if cas not in g_cas[grp]:
            g_cas[grp].append(cas)

    out = []
    for gkey in ("G1", "G2", "G3", "G4"):
        spec = dict(EPA_1694_GROUPS[gkey])
        spec["agency"] = "EPA"
        spec["cas_list"] = g_cas[gkey]
        out.append(spec)
    return out


def build_core_epa_methods(session: requests.Session, cache_dir: Path) -> list[dict]:
    out = []
    for spec in CORE_EPA_METHODS:
        mid = spec["method_id"]
        pdf_path = cache_dir / "epa_pdfs" / f"{mid}.pdf"
        if not fetch_cached(session, spec["pdf_url"], pdf_path, is_pdf=True, delay=0.15):
            raise RuntimeError(f"Failed to download EPA {mid} PDF: {spec['pdf_url']}")
        ext = spec["extract"]
        cas_list = extract_pdf_cas(
            pdf_path,
            pages=ext["pages"],
            x_max=ext.get("x_max"),
            stop_pat=ext.get("stop_pat"),
            exclude_line_pat=ext.get("exclude_line_pat"),
        )
        rec = {k: v for k, v in spec.items() if k != "extract"}
        rec["agency"] = "EPA"
        rec["cas_list"] = cas_list
        out.append(rec)
    out.extend(build_epa_1694_methods(session, cache_dir))
    return out


# ----------------------------------------------------------------------------
# Part 2: CDC/NIOSH NMAM (5th Edition preferred + 4th Edition)
# ----------------------------------------------------------------------------
NIOSH_CHROM_RE = re.compile(
    r"GAS\s+CHROM[AO]TOGRAPH|LIQUID\s+CHROM[AO]TOGRAPH|HIGH[- ]?PERFORMANCE\s+LIQUID|"
    r"HPLC|UHPLC|UPLC|\bGC\b|GC[-/]|LC[-/]|ION\s+CHROM[AO]TOGRAPH|\bIC\b",
    re.I,
)


def _collapse_spaced(s: str) -> str:
    return re.sub(r"(?:\b[A-Za-z]\s+){3,}[A-Za-z]\b", lambda m: re.sub(r"\s+", "", m.group(0)), s)


def _extract_niosh_meas_box(doc: fitz.Document) -> tuple[str, str]:
    """Return (header_text, measurement_box_text) from Page 1 (plus Page 2 continuation if needed)."""
    page = doc[0]
    w, h = page.rect.width, page.rect.height
    words = page.get_text("words")
    if not words:
        return "", ""

    meas_w = [x for x in words if x[4].upper().rstrip(":") == "MEASUREMENT"]
    if not meas_w:
        return page.get_text("text"), ""
    mx0, my0 = meas_w[0][0], meas_w[0][1]

    # Header text = everything above SAMPLING / MEASUREMENT
    header_words = [x for x in words if x[1] < my0 - 4]
    header_words.sort(key=lambda t: (round(t[1] / 4.0), t[0]))
    header_text = " ".join(t[4] for t in header_words)

    # Compute vertical bottom of SAMPLING/MEASUREMENT box first
    stop_y = h
    for x0, y0, _x1, _y1, word, *_ in words:
        if y0 > my0 + 25 and word.upper().rstrip(":") in ("APPLICABILITY", "INTERFERENCES"):
            if x0 < w * 0.35:
                stop_y = min(stop_y, y0 - 2.0)

    # Left boundary of the right-hand MEASUREMENT column: use leftmost uppercase measurement label
    label_words = {
        "TECHNIQUE", "ANALYTE", "ANALYTES", "COLUMN", "COLUMNS",
        "CARRIER", "MOBILE", "ELUENT", "DETECTOR", "TEMPERATURE", "TEMPERATURES",
    }
    meas_labels = [
        x for x in words
        if my0 - 2.0 <= x[1] < stop_y
        and x[0] > w * 0.42
        and (x[4].rstrip(":") in label_words or (x[4].rstrip(":") == "METHOD" and x[1] <= my0 + 40.0))
    ]
    if meas_labels:
        x_min = min(t[0] for t in meas_labels) - 1.5
    elif mx0 > w * 0.35:
        x_min = w * 0.46
    else:
        x_min = 0.0

    def _words_to_lines(wlist: list) -> str:
        wlist.sort(key=lambda t: (t[1], t[0]))
        grouped: list[list] = []
        for bw in wlist:
            if grouped and abs(bw[1] - grouped[-1][0]) <= 3.5:
                grouped[-1][1].append(bw)
            else:
                grouped.append([bw[1], [bw]])
        lines_out = []
        for _, lw in grouped:
            lw.sort(key=lambda t: t[0])
            lines_out.append(_collapse_spaced(" ".join(t[4] for t in lw)))
        return "\n".join(lines_out)

    box_words = [x for x in words if x[0] >= x_min and my0 - 2.0 <= x[1] < stop_y]
    box_text = _words_to_lines(box_words)

    # Some 5th-ed methods (e.g. 3900, 8322, 8327) overflow MEASUREMENT onto top of Page 2
    if len(doc) > 1 and not re.search(r"\b(?:COLUMN|MOBILE\s+PHASE|CARRIER\s+GAS|DETECTOR)\b", box_text, re.I):
        p2 = doc[1]
        p2_words = p2.get_text("words")
        # Stop before APPLICABILITY / REAGENTS / EQUIPMENT / 1.
        p2_stop = p2.rect.height * 0.6
        for x0, y0, _x1, _y1, word, *_ in p2_words:
            if word.upper().rstrip(":") in ("APPLICABILITY", "INTERFERENCES", "REAGENTS", "EQUIPMENT"):
                p2_stop = min(p2_stop, y0 - 2.0)
        p2_box = [x for x in p2_words if x[0] >= x_min - 5 and 25.0 <= x[1] < p2_stop]
        if p2_box:
            box_text = box_text + "\n" + _words_to_lines(p2_box)

    return header_text, box_text


# Ordered regex field keys inside a NIOSH MEASUREMENT box
_NIOSH_KEYS = [
    ("technique", r"(?:TECHNIQUE|METHOD)\s*:?"),
    ("analyte", r"ANALYTES?\s*:"),
    ("desorption", r"(?:DESORPTION|EXTRACTION|TREATMENT|WORKUP|PROCEDURE|PREPARATION|SAMPLE\s+PREP)\s*:"),
    ("injection", r"(?:INJECTION(?:\s+VOLUME)?|PRECONCENTRATION(?:\s+VOLUME|\s+CONDITIONS)?)\s*:"),
    ("column", r"(?:(?:HPLC|GC|IC|CAPILLARY)\s*[-–]?\s*)?COLUMNS?(?:\s*\([^)]*\))?\s*:"),
    ("separation", r"SEPARATION\s*:"),
    ("mobile_phase", r"(?:MOBILE\s+PHASES?|ELUENTS?)\s*:"),
    ("flow_rate", r"FLOW\s+RATE\s*:"),
    ("gradient", r"GRADIENT\s*:"),
    ("carrier_gas", r"(?:GASES\s*[-–]\s*CARRIER|CARRIER\s+GAS(?:ES)?)\s*:"),
    ("temperature", r"TEMPERATURES?(?:\s*[-–]\s*(?:INJECTION|INJECTOR|DETECTOR|COLUMN|OVEN|PROGRAM))?\s*:"),
    ("ionization", r"IONIZATION(?:\s+SOURCE)?\s*:"),
    ("detector", r"(?:DETECTORS?(?:\s*\([^)]*\))?|GRAPHITE\s+FURNACE|ICP)\s*:"),
    ("wavelength", r"WAVELENGTH\s*:"),
    ("calibration", r"(?:CALIBRATION|STANDARDS?)\s*:"),
    ("range", r"(?:RANGE|WORKING\s+RANGE)\s*:"),
    ("lod", r"(?:ESTIMATED\s+)?LOD\s*:"),
    ("precision", r"(?:PRECISION|ACCURACY|QUALITY\s+CONTROL|TOTAL\s+RUN\s+TIME|MULTIPLE\s+REACTION)\s*:?"),
]

_ANY_KEY_RE = re.compile(
    r"(?:^|\n)\s*(?:" + "|".join(f"(?P<k{i}>{pat})" for i, (_, pat) in enumerate(_NIOSH_KEYS)) + r")",
)


def _parse_niosh_fields(box_text: str) -> dict[str, str]:
    # Join wrapped uppercase field headers like "COLUMNS\n(IN PARALLEL):" or "INJECTION\nVOLUME:" or "MOBILE\nPHASE:"
    norm_box = re.sub(r"\n(?=\([A-Z\s]+\):)", " ", box_text)
    norm_box = re.sub(r"\b(INJECTION)\n(VOLUME:)", r"\1 \2", norm_box)
    norm_box = re.sub(r"\b(MOBILE)\n(PHASES?:)", r"\1 \2", norm_box)
    norm_box = re.sub(r"\b(CARRIER)\n(GAS(?:ES)?:)", r"\1 \2", norm_box)
    norm_box = re.sub(r"\b(TEMPERATURES?)\n(\s*[-–]?(?:INJECTION|INJECTOR|DETECTOR|COLUMN|OVEN|PROGRAM):)", r"\1 \2", norm_box)
    matches = list(_ANY_KEY_RE.finditer(norm_box))
    fields: dict[str, str] = {}
    in_temp = False
    for idx, m in enumerate(matches):
        name = ""
        for i, (kname, _) in enumerate(_NIOSH_KEYS):
            if m.group(f"k{i}") is not None:
                name = kname
                break
        start = m.end()
        end = matches[idx + 1].start() if idx + 1 < len(matches) else len(norm_box)
        val = clean_space(norm_box[start:end])
        hdr = clean_space(m.group(0))
        # A bare "COLUMN: 50 °C..." right after "TEMPERATURE:" is the oven temp, not the column phase!
        if name == "column" and in_temp and re.search(r"°\s*C|º\s*C|\bEC\b|\bmin\b", val) and not re.search(r"\b(?:mm|µm|um|cm|capillary|DB-|C18|glass|steel|fused)\b", val, re.I):
            name = "temperature"
            val = f"-COLUMN: {val}"
        in_temp = (name == "temperature")
        if name == "temperature":
            val = clean_space(hdr + " " + val)
        if name not in fields:
            fields[name] = val
        else:
            fields[name] = clean_space(fields[name] + "; " + val)
    if not fields.get("column") and fields.get("separation"):
        fields["column"] = fields["separation"]
    return fields


def _normalize_niosh_detector(tech: str, det: str, ion: str, wl: str, technique_class: str) -> str:
    combined = f"{tech} {det} {ion} {wl}"
    cl = combined.lower()

    if "ms/ms" in cl or "tandem mass" in cl or "triple quad" in cl:
        pos = bool(re.search(r"positive|esi\+", cl))
        neg = bool(re.search(r"negative|esi[-−]", cl))
        if pos and neg:
            return "MS/MS (ESI+/−)"
        if neg:
            return "MS/MS (ESI−)"
        if pos:
            return "MS/MS (ESI+)"
        return "MS/MS"

    if re.search(r"\bmass\s+spectrom|\bgc[-/ ]?ms\b|\blc[-/ ]?ms\b|\bmsd\b|\bms\b", cl):
        if technique_class == "GC":
            if "nci" in cl or "nici" in cl or "negative chemical" in cl:
                return "MS (GC-NICI)"
            return "MS (GC-EI)"
        pos = bool(re.search(r"positive|esi\+", cl))
        neg = bool(re.search(r"negative|esi[-−]", cl))
        if pos and not neg:
            return "MS (ESI+)"
        if neg and not pos:
            return "MS (ESI−)"
        return "MS (LC-ESI)"

    if technique_class == "IC" or "ion chromatograph" in cl:
        if "conductivity" in cl or "conductimetric" in cl or re.search(r"\bic\b", cl):
            if "uv" in cl:
                m_nm = re.search(r"(\d{3})\s*nm", combined, re.I)
                return f"UV {m_nm.group(1)} nm / IC-CD" if m_nm else "IC-CD / UV"
            if "amperometr" in cl or "electrochem" in cl:
                return "IC-PAD"
            return "IC-CD"

    # Specific optical & GC detectors
    dets = []
    if re.search(r"fluorescen|\bfld\b", cl):
        m_ex = re.search(r"(?:ex(?:citation)?[^0-9]{0,12})(\d{3})\s*nm", combined, re.I)
        m_em = re.search(r"(?:em(?:ission)?[^0-9]{0,12})(\d{3})\s*nm", combined, re.I)
        if m_ex and m_em:
            dets.append(f"FLD (ex {m_ex.group(1)} / em {m_em.group(1)} nm)")
        else:
            dets.append("FLD")
    if re.search(r"\buv\b|ultraviolet|photodiode|\bpda\b|\bdad\b|absorbance", cl):
        nms = re.findall(r"\b([1-6]\d{2})\s*nm\b", combined, re.I)
        uniq_nm = list(dict.fromkeys(nms))[:2]
        if uniq_nm:
            dets.append("UV " + " / ".join(uniq_nm) + " nm")
        else:
            dets.append("UV")
    if re.search(r"electrochem|\becd\b(?=.*hplc)|amperometr|\bpad\b", cl) and technique_class == "LC":
        dets.append("Electrochemical")
    if re.search(r"refractive\s+index|\bri\b", cl) and technique_class == "LC":
        dets.append("RI")
    if re.search(r"icp[- ]?aes|inductively\s+coupled", cl):
        dets.append("ICP-AES")
    if re.search(r"atomic\s+absorption|graphite\s+furnace|\bgfaas\b", cl):
        dets.append("GFAAS")
    if technique_class == "GC":
        if re.search(r"\bfid\b|flame\s+ionization", cl):
            dets.append("FID")
        if re.search(r"\becd\b|electron\s+capture|63ni", cl):
            dets.append("ECD")
        if re.search(r"\bpid\b|photoionization", cl):
            dets.append("PID")
        if re.search(r"\bnpd\b|nitrogen[- ]phosphorus|thermionic", cl):
            dets.append("NPD")
        if re.search(r"\bfpd\b|flame\s+photometric", cl):
            dets.append("FPD")
        if re.search(r"\belcd\b|electrolytic\s+conductivity|\bhall\b", cl):
            dets.append("ELCD")
        if re.search(r"\btcd\b|thermal\s+conductivity", cl):
            dets.append("TCD")
        if re.search(r"\btea\b|thermal\s+energy\s+analyzer", cl):
            dets.append("TEA")
        if re.search(r"atomic\s+emission|\baed\b", cl):
            dets.append("AED")

    if dets:
        return " / ".join(dict.fromkeys(dets))
    return "FID" if technique_class == "GC" else ("IC-CD" if technique_class == "IC" else "UV")


def _format_niosh_column(col_raw: str, tech_class: str) -> str:
    s = scrub_forbidden(clean_space(col_raw))
    # Trim trailing boilerplate like "or equivalent" / long guard-column prose
    s = re.sub(r"\s*\([^)]*part\s+no[^)]*\)", "", s, flags=re.I)
    s = re.sub(r",?\s*or\s+equivalent\.?$", "", s, flags=re.I).strip(" ,;.")
    # Standardize x / µm / °C formatting (legacy 1994 PDFs sometimes encode °C as EC and µm as :m)
    s = re.sub(r"\b(\d+(?:\.\d+)?)\s*[xX]\s*(\d+(?:\.\d+)?)", r"\1 × \2", s)
    s = re.sub(r"(\d+(?:\.\d+)?)\s*-?:m\b", r"\1 µm", s)
    s = re.sub(r"\b(\d+(?:\.\d+)?)\s*[Eo]C\b", r"\1 °C", s)
    s = s.replace("ºC", "°C")
    s = re.sub(r"\bC-18\b", "C18", s)
    s = re.sub(r"\bC-8\b", "C8", s)
    if len(s) > 130:
        s = s[:127].rstrip(" ,;-") + "…"
    if tech_class == "GC":
        if not s:
            return "GC · capillary column (see PDF)"
        if not re.match(r"^GC(?:\b|-)", s, re.I):
            return f"GC · {s}"
        return s
    if not s:
        return "Ion-exchange column (see PDF)" if tech_class == "IC" else "C18 / HPLC column (see PDF)"
    if tech_class == "IC" and "exchange" not in s.lower() and "ion" not in s.lower():
        return f"Ion-exchange · {s}"
    return s


def _format_niosh_mobile(fields: dict[str, str], tech_class: str) -> str:
    parts: list[str] = []
    if tech_class == "GC":
        parts.append("GC")
        cg = scrub_forbidden(clean_space(fields.get("carrier_gas", "")))
        if cg:
            cg = re.sub(r"^(?:carrier\s+gas\s*:?\s*)", "", cg, flags=re.I)
            if len(cg) > 55:
                cg = cg[:52].rstrip(" ,;") + "…"
            parts.append(f"carrier gas {cg}")
        temp = scrub_forbidden(clean_space(fields.get("temperature", "")))
        # Extract column/oven temperature part specifically
        m_col = re.search(
            r"(?:[-–]\s*(?:COLUMN|OVEN|PROGRAM)\s*:?\s*)(.+?)(?=(?:[-–]\s*(?:INJ|DET)|$))",
            temp,
            re.I,
        )
        if m_col:
            t_col = clean_space(m_col.group(1)).strip(" ;,")
            if len(t_col) > 75:
                t_col = t_col[:72].rstrip(" ,;") + "…"
            if t_col:
                parts.append(t_col)
    else:
        mp = scrub_forbidden(clean_space(fields.get("mobile_phase", "")))
        if mp:
            # Format A = ... B = ... cleanly as A: ...; B: ...
            mp = re.sub(r"\b([A-D])\s*=\s*", r"\1: ", mp)
            mp = re.sub(r"\s+([B-D]):\s*", r"; \1: ", mp)
            if len(mp) > 130:
                mp = mp[:127].rstrip(" ,;") + "…"
            parts.append(mp)
        fl = scrub_forbidden(clean_space(fields.get("flow_rate", "")))
        if fl and fl.lower() not in (mp.lower() if mp else ""):
            fl = fl[:40].rstrip(" ,;")
            parts.append(fl)
        gr = scrub_forbidden(clean_space(fields.get("gradient", "")))
        if gr and "gradient" not in (mp.lower() if mp else ""):
            parts.append("gradient elution")
    out_s = "; ".join(p for p in parts if p) or ("GC" if tech_class == "GC" else "HPLC")
    out_s = re.sub(r"\b(\d+(?:\.\d+)?)\s*EC\b", r"\1 °C", out_s)
    out_s = re.sub(r"(\d+(?:\.\d+)?)\s*-?:m\b", r"\1 µm", out_s)
    return out_s.replace("ºC", "°C")


def _clean_niosh_title(title: str, mid: str) -> str:
    t = clean_space(title)
    t = re.sub(r"\s+Now\s+available\s+in\s+NMAM.*$", "", t, flags=re.I)
    t = re.sub(r"\s+" + re.escape(mid) + r"$", "", t).strip()
    t = re.sub(r"\s+\d{4}$", "", t).strip()
    # Convert ALL-CAPS titles to clean sentence/title style while preserving chemical prefixes
    if t.isupper() and len(t) > 6:
        t = t.title()
        # Restore common acronyms & prefixes
        for pat, rep in [
            (r"\bGc\b", "GC"), (r"\bHplc\b", "HPLC"), (r"\bLc\b", "LC"), (r"\bMs\b", "MS"),
            (r"\bIc\b", "IC"), (r"\bUv\b", "UV"), (r"\bFid\b", "FID"), (r"\bEcd\b", "ECD"),
            (r"\bN,N-", "N,N-"), (r"\bO-", "o-"), (r"\bM-", "m-"), (r"\bP-", "p-"),
            (r"\bPcbs\b", "PCBs"), (r"\bPahs\b", "PAHs"), (r"\bVocs\b", "VOCs"),
            (r"\bOf\b", "of"), (r"\bIn\b", "in"), (r"\bBy\b", "by"), (r"\bAnd\b", "and"),
            (r"\bOn\b", "on"), (r"\bTo\b", "to"), (r"\bAs\b", "as"),
        ]:
            t = re.sub(pat, rep, t)
    return t


def build_niosh_methods(session: requests.Session, cache_dir: Path) -> list[dict]:
    # 1. Fetch & parse live NIOSH 5th Edition and 4th Edition HTML index pages
    idx_files = {
        "niosh5_number.html": NIOSH5_NUMBER_URL,
        "niosh5_cas.html": NIOSH5_CAS_URL,
        "niosh4_casall.html": NIOSH4_CAS_URL,
    }
    for u in NIOSH4_LIST_URLS:
        idx_files[f"niosh4_{u.split('method-')[1]}"] = u

    for fname, url in idx_files.items():
        if not fetch_cached(session, url, cache_dir / fname, is_pdf=False, delay=0.35):
            raise RuntimeError(f"Failed to fetch NIOSH index page: {url}")

    # Parse 5th Edition first (preferred when method ID exists in both editions)
    m5: dict[str, dict] = {}
    soup5n = BeautifulSoup((cache_dir / "niosh5_number.html").read_text(encoding="utf-8", errors="replace"), "lxml")
    for tr in soup5n.find_all("tr")[1:]:
        tds = tr.find_all("td")
        if len(tds) < 2:
            continue
        mid = tds[0].get_text(" ", strip=True)
        title = tds[1].get_text(" ", strip=True)
        a = tr.find("a", href=True)
        if a and ".pdf" in a["href"].lower():
            href = a["href"]
            url = ("https://www.cdc.gov" + href) if href.startswith("/") else href
            m5[mid] = {"id": mid, "title": title, "pdf_url": url, "edition": "5th", "cas": set()}

    soup5c = BeautifulSoup((cache_dir / "niosh5_cas.html").read_text(encoding="utf-8", errors="replace"), "lxml")
    for tr in soup5c.find_all("tr")[1:]:
        tds = tr.find_all("td")
        if len(tds) < 5:
            continue
        cas = (tds[0].get_text(strip=True) + tds[1].get_text(strip=True) + tds[2].get_text(strip=True)).strip()
        mid = tds[3].get_text(" ", strip=True)
        title = tds[4].get_text(" ", strip=True)
        a = tr.find("a", href=True)
        if a and ".pdf" in a["href"].lower():
            href = a["href"]
            url = ("https://www.cdc.gov" + href) if href.startswith("/") else href
            if mid not in m5:
                m5[mid] = {"id": mid, "title": title, "pdf_url": url, "edition": "5th", "cas": set()}
            if CAS_RE.fullmatch(cas):
                m5[mid]["cas"].add(cas)

    # Parse 4th Edition
    m4: dict[str, dict] = {}
    for u in NIOSH4_LIST_URLS:
        fname = f"niosh4_{u.split('method-')[1]}"
        soup = BeautifulSoup((cache_dir / fname).read_text(encoding="utf-8", errors="replace"), "lxml")
        for tr in soup.find_all("tr")[1:]:
            tds = tr.find_all("td")
            if len(tds) < 2:
                continue
            mid = tds[0].get_text(" ", strip=True)
            title = tds[1].get_text(" ", strip=True)
            links = [a["href"] for a in tr.find_all("a", href=True) if ".pdf" in a["href"].lower()]
            if not links:
                continue
            l5 = [h for h in links if "/niosh/nmam/pdf/" in h.lower()]
            if l5:
                url = ("https://www.cdc.gov" + l5[0]) if l5[0].startswith("/") else l5[0]
                if mid not in m5:
                    m5[mid] = {"id": mid, "title": title, "pdf_url": url, "edition": "5th", "cas": set()}
                continue
            url = ("https://www.cdc.gov" + links[0]) if links[0].startswith("/") else links[0]
            m4[mid] = {"id": mid, "title": title, "pdf_url": url, "edition": "4th", "cas": set()}

    soup4c = BeautifulSoup((cache_dir / "niosh4_casall.html").read_text(encoding="utf-8", errors="replace"), "lxml")
    for tr in soup4c.find_all("tr")[1:]:
        tds = tr.find_all("td")
        if len(tds) < 3:
            continue
        cas = tds[0].get_text(strip=True)
        mid = tds[1].get_text(strip=True)
        title = tds[2].get_text(" ", strip=True)
        a = tr.find("a", href=True)
        if not a or ".pdf" not in a["href"].lower():
            continue
        url = ("https://www.cdc.gov" + a["href"]) if a["href"].startswith("/") else a["href"]
        target = m5[mid] if mid in m5 else m4.setdefault(mid, {"id": mid, "title": title, "pdf_url": url, "edition": "4th", "cas": set()})
        if CAS_RE.fullmatch(cas):
            target["cas"].add(cas)

    merged: dict[str, dict] = {}
    for mid, rec in m4.items():
        if mid not in m5:
            merged[mid] = rec
    for mid, rec in m5.items():
        merged[mid] = rec

    # Exclude non-NIOSH cross-refs (OSHA-58), typos (500124-D), and non-chrom 0xxx / 7xxx series
    candidates = [
        rec for mid, rec in sorted(merged.items())
        if not mid.startswith(("0", "7"))
        and not mid.upper().startswith("OSHA")
        and mid != "500124-D"
    ]

    ndir = cache_dir / "niosh_all_pdfs"
    out: list[dict] = []
    for rec in candidates:
        mid = rec["id"]
        safe_mid = re.sub(r"[^A-Za-z0-9._-]", "_", mid)
        pdf_path = ndir / f"{rec['edition']}_{safe_mid}.pdf"
        if not fetch_cached(session, rec["pdf_url"], pdf_path, is_pdf=True, delay=0.18):
            continue
        try:
            doc = fitz.open(pdf_path)
            header_text, box_text = _extract_niosh_meas_box(doc)
            doc.close()
        except Exception:
            continue
        if not box_text:
            continue

        fields = _parse_niosh_fields(box_text)
        tech = fields.get("technique", "")
        if not NIOSH_CHROM_RE.search(tech):
            continue

        tl = tech.lower()
        if re.search(r"high[- ]?performance\s+liquid|liquid\s+chromat|\bhplc\b|\buhplc\b|\buplc\b|\blc[-/]", tl):
            tech_class = "LC"
        elif re.search(r"ion\s+chromat|\bic\b", tl):
            tech_class = "IC"
        else:
            tech_class = "GC"

        cas_set = set(rec["cas"])
        # Also include CAS numbers printed in the Page-1 top header (above SAMPLING/MEASUREMENT)
        for m in CAS_RE.finditer(header_text):
            cas_set.add(m.group(1))
        cas_list = sorted(c for c in cas_set if c not in REAGENT_CAS_EXCLUDE)
        if not cas_list:
            continue

        title_clean = _clean_niosh_title(rec["title"], mid)
        column = _format_niosh_column(fields.get("column", ""), tech_class)
        mobile = _format_niosh_mobile(fields, tech_class)
        detector = _normalize_niosh_detector(
            tech,
            fields.get("detector", ""),
            fields.get("ionization", ""),
            fields.get("wavelength", ""),
            tech_class,
        )

        # Normalize CDC HTML typo '252080' -> '2520' (Methyl Bromide, METHOD: 2520 in PDF)
        disp_mid = "2520" if mid == "252080" else mid

        # Clean label: "NIOSH 1501", or "NIOSH 5001 (2,4,5-T)" for suffixed PDFs
        base_num = re.match(r"^(\d{4})", disp_mid)
        if base_num and disp_mid != base_num.group(1):
            short_t = title_clean[:24].strip()
            label = f"NIOSH {base_num.group(1)} ({short_t})"
        else:
            label = f"NIOSH {disp_mid}"

        desorp = scrub_forbidden(clean_space(fields.get("desorption", "")))
        notes = f"Sample prep: {desorp[:110]}" if desorp else ""

        out.append({
            "agency": "NIOSH",
            "method_id": disp_mid,
            "label": label,
            "program": f"NMAM {rec['edition']} ed.",
            "title": scrub_forbidden(title_clean),
            "technique": "LC" if tech_class == "IC" else tech_class,
            "column": scrub_forbidden(column),
            "mobile": scrub_forbidden(mobile),
            "detector": scrub_forbidden(detector),
            "matrix": "workplace air / biological / surface",
            "edition": f"NMAM {rec['edition']} ed.",
            "pdf_url": rec["pdf_url"],
            "notes": notes,
            "cas_list": cas_list,
        })

    return out


# ----------------------------------------------------------------------------
# Part 3: CAS -> RDKit-validated organic SMILES / InChIKey resolution
# ----------------------------------------------------------------------------
_LARGEST = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
_UNCHARGER = rdMolStandardize.Uncharger()


def _validate_organic_smiles(smiles: str, name: str = "") -> dict | None:
    if not smiles:
        return None
    if name and ISOTOPE_NAME_RE.search(name):
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        return None
    # Reject isotope-labeled internal standards / surrogates (13C, 2H, 15N, 37Cl, ...)
    if any(a.GetIsotope() != 0 for a in mol.GetAtoms()):
        return None
    # Largest fragment & neutralise (matching compound_index.normalize)
    if len(Chem.GetMolFrags(mol)) > 1:
        mol = _LARGEST.choose(mol)
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        try:
            mol = _UNCHARGER.uncharge(mol)
        except Exception:
            pass
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        return None
    # Require organic small molecule (has carbon; excludes elemental metals & inorganic mineral ions)
    if not any(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
        return None
    ik = Chem.MolToInchiKey(mol)
    if not ik:
        return None
    return {
        "smiles": Chem.MolToSmiles(mol),
        "ik": ik,
    }


def _resolve_one_cas(cas: str) -> dict | None:
    s = requests.Session()
    s.headers["User-Agent"] = USER_AGENT

    srs_name = ""
    # 1. US EPA SRS REST API (authoritative for EPA CAS including PFAS)
    for attempt in range(3):
        try:
            r = s.get(EPA_SRS_URL.format(cas=cas), timeout=15)
            if r.status_code == 200:
                data = r.json()
                if isinstance(data, list) and data:
                    rec = data[0]
                    srs_name = clean_space(rec.get("epaName") or rec.get("systematicName") or "")
                    if srs_name and ISOTOPE_NAME_RE.search(srs_name):
                        return None
                    smi_raw = rec.get("smilesNotation") or ""
                    if smi_raw:
                        v = _validate_organic_smiles(smi_raw, srs_name)
                        if v:
                            return {"cas": cas, "name": srs_name, **v, "src": "epa_srs"}
                    inchi = (rec.get("inchiNotation") or "").strip()
                    if inchi:
                        inchi_full = inchi if inchi.startswith("InChI=") else f"InChI={inchi}"
                        mol = Chem.MolFromInchi(inchi_full)
                        if mol is not None:
                            v = _validate_organic_smiles(Chem.MolToSmiles(mol), srs_name)
                            if v:
                                return {"cas": cas, "name": srs_name, **v, "src": "epa_srs"}
                break
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.0 * (attempt + 1))
                continue
            break
        except Exception:
            time.sleep(0.8 * (attempt + 1))

    # 2. PubChem PUG REST fallback
    for attempt in range(3):
        try:
            r = s.get(PUBCHEM_CAS_URL.format(cas=cas), timeout=15)
            if r.status_code == 200:
                props = (r.json().get("PropertyTable") or {}).get("Properties") or []
                if props:
                    p = props[0]
                    title = clean_space(p.get("Title") or srs_name)
                    smi = p.get("SMILES") or p.get("ConnectivitySMILES") or ""
                    v = _validate_organic_smiles(smi, title)
                    if v:
                        return {"cas": cas, "name": srs_name or title, **v, "src": "pubchem"}
                break
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.2 * (attempt + 1))
                continue
            break
        except Exception:
            time.sleep(0.8 * (attempt + 1))

    return None


def resolve_all_cas(cas_numbers: set[str], cache_dir: Path, workers: int = 8) -> dict[str, dict | None]:
    cache_file = cache_dir / "cas_resolved_cache.json"
    resolved: dict[str, dict | None] = json.loads(cache_file.read_text()) if cache_file.exists() else {}
    todo = sorted(c for c in cas_numbers if c not in resolved)
    print(f"[CAS] {len(cas_numbers)} unique CAS total; {len(resolved)} cached; {len(todo)} to resolve...")

    if todo:
        done = 0
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = {pool.submit(_resolve_one_cas, c): c for c in todo}
            for fut in as_completed(futs):
                c = futs[fut]
                try:
                    resolved[c] = fut.result()
                except Exception:
                    resolved[c] = None
                done += 1
                if done % 100 == 0 or done == len(todo):
                    cache_file.write_text(json.dumps(resolved))
                    ok_n = sum(1 for v in resolved.values() if v)
                    print(f"[CAS] Progress {done}/{len(todo)} (total resolved organic={ok_n})", flush=True)

    return resolved


# ----------------------------------------------------------------------------
# Assembly, validation, and compact JSONL.GZ output
# ----------------------------------------------------------------------------
def _method_sort_key(rec: dict) -> tuple:
    agency_rank = 0 if rec["agency"] == "EPA" else 1
    m = re.match(r"^(\d+)(?:\.(\d+))?(.*)$", rec["method_id"])
    if m:
        return (agency_rank, int(m.group(1)), int(m.group(2) or 0), m.group(3))
    return (agency_rank, 999999, 0, rec["method_id"])


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build bundled US EPA & CDC/NIOSH Public Domain methods JSONL.GZ")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE, help="Directory for cached HTML, PDFs, and CAS resolutions")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Output .jsonl.gz file")
    ap.add_argument("--workers", type=int, default=8, help="Concurrent workers for CAS API resolution")
    args = ap.parse_args(argv)

    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    session = requests.Session()
    session.headers["User-Agent"] = USER_AGENT

    print("[1/4] Parsing US EPA SW-846 Master Index & official PDFs...")
    sw846 = build_sw846_methods(session, cache_dir)
    print(f"      -> {len(sw846)} SW-846 determinative chromatography methods")

    print("[2/4] Parsing US EPA core PFAS / Drinking Water / Clean Water Act PDFs...")
    core_epa = build_core_epa_methods(session, cache_dir)
    print(f"      -> {len(core_epa)} core EPA methods")

    print("[3/4] Parsing CDC/NIOSH NMAM (5th ed. preferred + 4th ed.) PDFs...")
    niosh = build_niosh_methods(session, cache_dir)
    print(f"      -> {len(niosh)} NIOSH chromatography methods")

    raw_methods = sw846 + core_epa + niosh
    all_cas = {c for m in raw_methods for c in m["cas_list"]}

    print("[4/4] Resolving CAS numbers to RDKit-validated organic structures...")
    resolved = resolve_all_cas(all_cas, cache_dir, workers=args.workers)

    # Assemble final records (deduplicate analytes per method by InChIKey-14)
    final_records: list[dict] = []
    uniq_ik14: set[str] = set()
    total_links = 0

    for m in sorted(raw_methods, key=_method_sort_key):
        analytes = []
        seen_k14: set[str] = set()
        for cas in m["cas_list"]:
            info = resolved.get(cas)
            if not info:
                continue
            k14 = info["ik"][:14]
            if k14 in seen_k14:
                continue
            seen_k14.add(k14)
            uniq_ik14.add(k14)
            analytes.append({
                "cas": cas,
                "name": scrub_forbidden(info["name"]),
                "smiles": info["smiles"],
                "ik": info["ik"],
            })
        if not analytes:
            continue
        total_links += len(analytes)
        rec = {
            "agency": m["agency"],
            "method_id": m["method_id"],
            "label": scrub_forbidden(m["label"]),
            "program": scrub_forbidden(m["program"]),
            "title": scrub_forbidden(m["title"]),
            "technique": m["technique"],
            "column": scrub_forbidden(m["column"]),
            "mobile": scrub_forbidden(m["mobile"]),
            "detector": scrub_forbidden(m["detector"]),
            "matrix": scrub_forbidden(m["matrix"]),
            "edition": scrub_forbidden(m["edition"]),
            "pdf_url": m["pdf_url"],
            "notes": scrub_forbidden(m.get("notes", "")),
            "analytes": analytes,
        }
        # Enforce GC prefix contract
        if rec["technique"] == "GC" and not re.match(r"^GC(?:\b|-)", rec["column"], re.I):
            rec["column"] = f"GC · {rec['column']}"
        final_records.append(rec)

    # Hard check: zero forbidden words anywhere in serialized output
    lines = [json.dumps(r, ensure_ascii=False, separators=(",", ":")) for r in final_records]
    blob = "\n".join(lines) + "\n"
    bad = FORBIDDEN_RE.findall(blob)
    if bad:
        raise RuntimeError(f"Forbidden terms detected in serialized JSONL: {sorted(set(bad))}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.out, "wt", encoding="utf-8", compresslevel=9) as f:
        f.write(blob)

    n_epa = sum(1 for r in final_records if r["agency"] == "EPA")
    n_niosh = sum(1 for r in final_records if r["agency"] == "NIOSH")
    size_kb = args.out.stat().st_size / 1024.0
    print(
        f"\nDONE -> {args.out}\n"
        f"  Methods: {len(final_records)} total ({n_epa} EPA, {n_niosh} NIOSH)\n"
        f"  Unique resolved organic compounds (InChIKey-14): {len(uniq_ik14)}\n"
        f"  Total method-compound entries: {total_links}\n"
        f"  Compressed size: {size_kb:.1f} KB"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
