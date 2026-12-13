# lipid_name_map (vendored)

- What: the lipid name normalization package of the LIPID+ project, version 0.4.0 (`__version__`), copied in on 2026-10-31.
- Changes (2026-12-03): chain ordering in `nosn.py`, `labels.py`, and `selfcheck.py` switched from descending to ascending to align with LIPID MAPS molecular-species order (ether chains `O-`/`P-` first in L3, then remaining chains ascending by `(C, DB, oxygen valence, token-kind count, first-token char, rendered chain)`; L2 ascending by `(C, DB)`). Otherwise identical to 0.4.0 with its `data/` files; only `__pycache__` / `.pyc` files are left out.
- Changes (mzDesk 1.2.20): added unambiguous external lipid-class aliases and common notations while keeping the 305+1 (`CoQ`) class vocabulary, `__version__ = "0.4.0"`, and all 421 golden-fixture cases intact:
  - `data/alias/{fa,gl,gpl,sl,tools}.csv` & `data/commonname/allow_words.csv`: `Acyl-CoA`/`FA-CoA`, `Acyl-AMP`/`FA-AMP`, `AcylCar`/`Acyl-CAR`/`ACar`/`AcCa`, `NEFA`, `NATau`, `CholE`, `TAG`/`DAG`/`MAG` (plus `-O`/`-P`), `MGCC`, `PtdCho`..`PtdOH`, `LysoPC`..`LysoPA` `-O`/`-P`, `PEt`/`PMe`, `LCL`/`LysoCL`, `CDPDAG`/`CDPDG`, `PIP1`, `PI(3)P`..`PI(3,4,5)P3`, `cPA`, `LPE-N`, `LysoSM`/`SPC`, `C1P`/`Cer1P`, `MIP2C`, `Sulfatide`, and Shorthand 2020 `S1P`/`Sph`/`Sph1P` without a `d` prefix.
  - `decorations.py`: chain-first/hyphenated single-chain conjugates (`16:0-CoA`, `18:1(9Z)-CoA`, `16:0 CoA`, `CoA-16:0`, `16:0-CAR`, `CAR-16:0`, etc.).
  - `fixed.py`: `UQ1`–`UQ13`, `CoQ-1`–`CoQ-13`, and `Co(Q1)`–`Co(Q13)`.
  - `lm.py`: added `CholE` to `CE_HEADS`.
  - `semantics/families/fa.py`: LIPID MAPS Shorthand 2020 nested FAHFA notation `FAHFA x:y;nO(FA u:v)` and `FA x:y;nO(FA u:v)`.
  Submodules use relative imports and find their data with `Path(__file__).parent / "data"`, so the package works under `mzdesk.lipid_name_map`.
- Python: standard library only. The source targets Python >= 3.12; the code uses no syntax newer than 3.10, and it was tested on 3.10 and 3.12 with the same results.
- Use: `from mzdesk.lipid_name_map import normalize`. The Lipid Short Name page (`mzdesk/api/runners/lipid.py`) and the illustrative structures (`mzdesk/lipid/`) use it.
- Packaging: the package data in `pyproject.toml` includes `lipid_name_map/data/**/*`.
- Upgrade: copy the new source folder over this one, update the version and date above, and run `tests/test_lipid_short_name.py`
  (its version check and golden comparison flag changes; new reason codes or flags need texts in `mzdesk/lipid/texts.py`).
