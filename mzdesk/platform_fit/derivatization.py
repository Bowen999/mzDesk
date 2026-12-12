"""Derivatization：找反应基团，按试剂算衍生物的分子式和单同位素质量，并给 Platform 页判断 CIL / GC-MS 适用性。

母体取中性化后的最大片段（盐和混合物只看主成分，见 prepare）；季铵 N+ 保留，衍生物是阳离子时分子式和质量是离子的（m/z）。质量全部用精确同位素质量（不用平均质量）。
每个试剂还带一份官能团反应式（SCHEMES）；四个 CIL Channel 均生成完整产物结构，Platform 和 Derivatization 两页的 reaction 块共用。
"""
from __future__ import annotations

import re
from collections import Counter
from typing import Dict, List, Optional

from rdkit import Chem
from rdkit.Chem import Descriptors, rdCoordGen
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.rdBase import BlockLogs

from mzdesk.platform_fit.structure_prep import largest_fragment, neutralize_anions, parts_note  # noqa: F401 (parts_note: the runners' warning)
from mzdesk.shared import colors as _theme, depict as _depict

C13_SHIFT = 1.0033548          # 13C - 12C
ELECTRON = 0.00054857990946    # 阳离子 m/z = 原子质量和 - 电子质量（与 ms1.isotopes 一致）
PROTON = 1.007276466621        # H+ 质量
PT = Chem.GetPeriodicTable()

# 基团：key -> (名称, SMARTS, 代表原子在 SMARTS 里的序号)
GROUPS = {
    "acid": ("carboxylic acid", "[CX3](=O)[OX2H1]", 2),
    "phenol": ("phenol OH", "[OX2H1][c]", 0),
    "alcohol": ("alcohol OH", "[OX2H1][CX4]", 0),
    "boronic": ("boronic acid / borole OH", "[OX2H1][#5]", 0),
    "amine1": ("primary amine", "[NX3;H2;!$(N[#6]=[O,S,N]);!$(NS(=O)=O)]", 0),
    "amine2": ("secondary amine", "[NX3;H1;!$(N[#6]=[O,S,N]);!$(NS(=O)=O);!$(N=*)]", 0),
    "amide": ("amide / imide NH", "[NX3;H1,H2;$(N[#6]=[O,S,N])]", 0),
    "arom_nh": ("aromatic NH", "[nH]", 0),                                    # 只用于 TMS 的活泼氢
    "arom_nh_cil": ("aromatic NH (not next to C=O)", "[nX3;H1,H2;!$(nc=O)]", 0),   # CIL 通道（Zhao 2019）
    "thiol": ("thiol", "[SX2H1]", 0),
    "enol": ("enol OH", "[CX3,NX2]=[CX3][OX2H1]", 2),
    "aldehyde": ("aldehyde", "[CX3H1](=O)[#6]", 0),
    "ketone": ("ketone", "[#6][CX3](=O)[#6]", 1),
    "ketone_ar": ("ketone (aromatic C=O)", "[#6][cX3](=O)[#6]", 1),
}
_PATTERNS = {k: Chem.MolFromSmarts(v[1]) for k, v in GROUPS.items()}
_HEAD = ("acid", "phenol", "alcohol", "boronic", "enol", "amine1", "amine2", "amide", "arom_nh", "arom_nh_cil", "thiol",
         "aldehyde", "ketone", "ketone_ar")
# TMS 取代的 H；每个原子只属于其中一类，arom_nh_cil 是 arom_nh 的子集，所以不放进来
ACTIVE_H = ("acid", "phenol", "alcohol", "boronic", "enol", "amine1", "amine2", "amide", "arom_nh", "thiol")
CARBONYL = ("aldehyde", "ketone", "ketone_ar")
_TERTIARY_AMINE = Chem.MolFromSmarts("[NX3;H0;!$(N[#6]=[O,S,N]);!$(NS(=O)=O);!$(N-[a])]")
_HEMIACETAL = Chem.MolFromSmarts("[OX2H1][CX4;R][OX2;R]")

TMS, MEOX, TBDMS = {"C": 3, "H": 8, "Si": 1}, {"C": 1, "H": 3, "N": 1}, {"C": 6, "H": 14, "Si": 1}
TFAA = {"C": 2, "H": -1, "F": 3, "O": 1}                    # CF3CO 取代 H
FAME = {"C": 1, "H": 2}                                     # CH3 取代 H (R-COOH -> R-COOCH3)
DANSYL = {"C": 12, "H": 11, "N": 1, "O": 2, "S": 1}         # Dns(C12H12NO2S) 取代 H
DMPA = {"C": 10, "H": 11, "N": 1, "O": 1}
DNS_HYDRAZINE = {"C": 12, "H": 13, "N": 3, "O": 1, "S": 1}  # C12H15N3O2S - H2O
NPH3 = {"C": 6, "H": 5, "N": 3, "O": 1}                     # 3-NPH (C6H7N3O2) - H2O
GIRARD_T = {"C": 5, "H": 12, "N": 3}                        # Girard's T cation (C5H14N3O+) - H2O (adds +1 charge per label)
BZCL = {"C": 7, "H": 4, "O": 1}                             # C6H5CO 取代 H
NEM = {"C": 6, "H": 7, "N": 1, "O": 2}                      # N-ethylmaleimide Michael addition to R-SH
# OPA(C8H6O2) + 2-巯基乙醇(C2H6OS) + RNH2 - 2 H2O：净增 C10H12O3S - H4O2 = C10H8OS（异吲哚）
OPA = {"C": 10, "H": 8, "O": 1, "S": 1}
FMOC = {"C": 15, "H": 10, "O": 2}                           # C15H11ClO2 - HCl
DNPH = {"C": 6, "H": 4, "N": 4, "O": 3}                     # C6H6N4O4 - H2O

# 试剂：(名称, 反应基团 {key: "H" 按氢数 / "atom" 按原子数 / int 固定每原子标记数}, delta, 是否 CIL 同位素标记)
_ALL_H = {k: "H" for k in ACTIVE_H}
REAGENTS = {
    "GC · TMS (MSTFA / BSTFA)": ("TMS", _ALL_H, TMS, False),
    "GC · MeOx + TMS": ("MeOx + TMS", _ALL_H, TMS, False),
    "GC · TBDMS (MTBSTFA)": ("TBDMS", _ALL_H, TBDMS, False),
    "GC · Acylation (TFAA)": ("TFAA", {"alcohol": "atom", "phenol": "atom", "amine1": 1, "amine2": "atom", "thiol": "atom"}, TFAA, False),
    "GC · Methylation (BF3-MeOH / FAME)": ("FAME / Methyl ester", {"acid": "atom"}, FAME, False),
    "CIL · Dansyl chloride (amine / phenol)": ("Dansyl chloride", {"amine1": 1, "amine2": "atom", "phenol": "atom", "arom_nh_cil": "atom"}, DANSYL, True),
    "CIL · Dansyl chloride, base-activated (hydroxyl)": ("Dansyl chloride (base)", {"alcohol": "atom", "enol": "atom", "thiol": "atom", "phenol": "atom",
                                                                              "amine1": 1, "amine2": "atom", "arom_nh_cil": "atom"}, DANSYL, True),
    "CIL · DmPA bromide (carboxyl)": ("DmPA bromide", {"acid": "atom"}, DMPA, True),
    "CIL · Dansylhydrazine (carbonyl)": ("Dansylhydrazine", {k: "atom" for k in CARBONYL}, DNS_HYDRAZINE, True),
    "LC · 3-NPH (carboxyl / carbonyl)": ("3-NPH", {"acid": "atom", **{k: "atom" for k in CARBONYL}}, NPH3, False),
    "LC · Girard's T (carbonyl)": ("Girard's T", {k: "atom" for k in CARBONYL}, GIRARD_T, False),
    "LC · BzCl (amine / phenol)": ("BzCl", {"amine1": 1, "amine2": "atom", "phenol": "atom", "thiol": "atom"}, BZCL, False),
    "LC · NEM (thiol)": ("NEM", {"thiol": "atom"}, NEM, False),
    "UV/FLD · OPA + 2-mercaptoethanol (primary amine)": ("OPA + 2-ME", {"amine1": 1}, OPA, False),
    "UV/FLD · FMOC-Cl (amine)": ("FMOC-Cl", {"amine1": 1, "amine2": "atom", "phenol": "atom"}, FMOC, False),
    "UV/FLD · DNPH (carbonyl)": ("DNPH", {k: "atom" for k in CARBONYL}, DNPH, False),
}
CHARGE_PER_LABEL = {"Girard's T": 1}
DEFAULT_REAGENTS = [k for k in REAGENTS if k.startswith("CIL")] + list(REAGENTS)[:2]


def platform_of(option: str) -> str:
    """"GC" / "CIL" / "LC" / "UV/FLD": the part of the reagent key before the first " · "."""
    return option.split(" · ", 1)[0]


def reagent_label(option: str) -> str:
    """Short label of a reagent, shared by the Derivatization table and the reaction options: "GC · MeOx + TMS", "CIL · Dansyl chloride (base)"."""
    return f"{platform_of(option)} · {REAGENTS[option][0]}"


# ---------------------------------------------------------------- functional-group reaction schemes
def _silyl(tag):
    return [("acid", "R–COOH", f"R–COO–{tag}"), ("phenol", "Ar–OH", f"Ar–O–{tag}"), ("alcohol", "R–OH", f"R–O–{tag}"),
            ("boronic", "B–OH", f"B–O–{tag}"), ("enol", "C=C–OH", f"C=C–O–{tag}"), ("amine1", "R–NH₂", f"R–N({tag})₂"),
            ("amine2", "R₂NH", f"R₂N–{tag}"), ("amide", "R–CO–NH–", f"R–CO–N({tag})–"), ("arom_nh", "Ar–NH", f"Ar–N–{tag}"),
            ("thiol", "R–SH", f"R–S–{tag}")]


def _with(reagent, rows):
    return [(key, reagent, frm, to) for key, frm, to in rows]


_DNS = [("amine1", "R–NH₂", "R–NH–Dns"), ("amine2", "R₂NH", "R₂N–Dns"), ("phenol", "Ar–OH", "Ar–O–Dns"), ("arom_nh_cil", "Ar–NH", "Ar–N–Dns")]
_DNS_BASE = [("alcohol", "R–OH", "R–O–Dns"), ("enol", "C=C–OH", "C=C–O–Dns"), ("thiol", "R–SH", "R–S–Dns")] + _DNS
_DNS_DEF = "Dns = dansyl, 5-(dimethylamino)naphthalene-1-sulfonyl"
_MEOX = [("carbonyl", "MeOx", "R₂C=O", "R₂C=N–OCH₃"), ("hemiacetal", "MeOx", "ring hemiacetal", "R–CH=N–OCH₃")]

SCHEMES = {
    "TMS": {"abbr": "TMS = –Si(CH₃)₃", "steps": _with("MSTFA / BSTFA", _silyl("TMS"))},
    "MeOx + TMS": {"abbr": "MeOx = methoxyamine (CH₃O–NH₂), TMS = –Si(CH₃)₃; a reducing sugar's ring opens",
                   "steps": _MEOX + _with("MSTFA / BSTFA", _silyl("TMS"))},
    "TBDMS": {"abbr": "TBDMS = –Si(CH₃)₂C(CH₃)₃", "steps": _with("MTBSTFA", _silyl("TBDMS"))},
    "TFAA": {"abbr": "COCF₃ = trifluoroacetyl",
             "steps": _with("TFAA", [("phenol", "Ar–OH", "Ar–O–COCF₃"), ("alcohol", "R–OH", "R–O–COCF₃"), ("amine1", "R–NH₂", "R–NH–COCF₃"),
                                     ("amine2", "R₂NH", "R₂N–COCF₃"), ("thiol", "R–SH", "R–S–COCF₃")])},
    "FAME / Methyl ester": {"abbr": "BF₃–MeOH / TMS-diazomethane methylates carboxylic acids (fatty acid methyl esters)",
                            "steps": _with("BF₃–MeOH", [("acid", "R–COOH", "R–COOCH₃")])},
    "Dansyl chloride": {"abbr": _DNS_DEF, "steps": _with("Dns-Cl", _DNS)},
    "Dansyl chloride (base)": {"abbr": _DNS_DEF + "; the base also lets it label amines and phenols", "steps": _with("Dns-Cl + base", _DNS_BASE)},
    "DmPA bromide": {"abbr": "DmPA = –CH₂–CO–C₆H₄–N(CH₃)₂ (4-dimethylaminophenacyl ester)", "steps": _with("DmPA-Br", [("acid", "R–COOH", "R–COO–DmPA")])},
    "Dansylhydrazine": {"abbr": _DNS_DEF, "steps": _with("Dns-NHNH₂", [("carbonyl", "R₂C=O", "R₂C=N–NH–Dns")])},
    "3-NPH": {"abbr": "3-NPH = 3-nitrophenylhydrazine (with EDC/pyridine for acids); strong ESI− response",
              "steps": _with("3-NPH", [("acid", "R–COOH", "R–CONH–NH–Ar"), ("carbonyl", "R₂C=O", "R₂C=N–NH–Ar")])},
    "Girard's T": {"abbr": "Girard's T = –N–NH–CO–CH₂–N⁺(CH₃)₃; adds a permanent positive charge for ESI+",
                   "steps": _with("Girard's T", [("carbonyl", "R₂C=O", "R₂C=N–NH–CO–CH₂–N⁺Me₃")])},
    "BzCl": {"abbr": "Bz = benzoyl (–CO–C₆H₅); boosts RP retention and ESI+ response for amines / phenols",
             "steps": _with("BzCl", [("amine1", "R–NH₂", "R–NH–Bz"), ("amine2", "R₂NH", "R₂N–Bz"), ("phenol", "Ar–OH", "Ar–O–Bz"), ("thiol", "R–SH", "R–S–Bz")])},
    "NEM": {"abbr": "NEM = N-ethylmaleimide; blocks oxidation and adds an ESI+ tag to free thiols",
            "steps": _with("NEM", [("thiol", "R–SH", "R–S–NEM")])},
    "OPA + 2-ME": {"abbr": "OPA = o-phthalaldehyde, 2-ME = 2-mercaptoethanol; the product is a fluorescent isoindole",
                   "steps": _with("OPA + 2-ME", [("amine1", "R–NH₂", "R–N–isoindole")])},
    "FMOC-Cl": {"abbr": "Fmoc = 9-fluorenylmethoxycarbonyl",
                "steps": _with("FMOC-Cl", [("amine1", "R–NH₂", "R–NH–Fmoc"), ("amine2", "R₂NH", "R₂N–Fmoc"), ("phenol", "Ar–OH", "Ar–O–Fmoc")])},
    "DNPH": {"abbr": "DNP = 2,4-dinitrophenyl", "steps": _with("DNPH", [("carbonyl", "R₂C=O", "R₂C=N–NH–DNP")])},
}
assert set(SCHEMES) == {v[0] for v in REAGENTS.values()}

HIGHLIGHT = _theme.HL_REACTIVE


# ---------------------------------------------------------------- 分子式 / 质量
def parent_formula(mol) -> Counter:
    mh = Chem.AddHs(mol)
    return Counter(a.GetSymbol() for a in mh.GetAtoms())


def formula_string(f) -> str:
    f = {k: v for k, v in f.items() if v}
    order = ([e for e in ("C", "H") if e in f] + sorted(e for e in f if e not in ("C", "H"))) if "C" in f else sorted(f)
    return "".join(e + (str(f[e]) if f[e] != 1 else "") for e in order)


def formula_mass(f) -> float:
    return sum(PT.GetMostCommonIsotopeMass(e) * n for e, n in f.items())


def ion_mass(f, charge=0) -> float:
    """Monoisotopic mass of formula ``f``; for an ion (``charge`` != 0) its m/z: (atoms - charge x electron) / |charge|. No H is added or removed."""
    m = formula_mass(f)
    return (m - charge * ELECTRON) / abs(charge) if charge else m


def parse_formula(s: str) -> Counter:
    return Counter({e: int(n or 1) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", s)})


def _add(f, delta, n):
    out = Counter(f)
    for e, v in delta.items():
        out[e] += v * n
    return out


# ---------------------------------------------------------------- 基团
def neutralize(mol):
    """去掉羧酸盐、两性离子等可中和的电荷 -> (中性分子, 是否改动)。季铵 N+ 保留；它旁边的 O- 先质子化（Uncharger 遇到季铵会放着不管）。"""
    neutral, _ = neutralize_anions(mol)
    neutral = rdMolStandardize.Uncharger().uncharge(neutral)
    return neutral, Chem.MolToSmiles(neutral) != Chem.MolToSmiles(mol)


def prepare(mol):
    """The molecule the CIL / GC rules and the derivatization engine work on: the largest fragment of a salt or mixture, neutralized
    -> (mol, number of parts, neutralized). The same choice as the pKa / Ionization / Adducts / Separation pages (structure_prep)."""
    mol, n_parts = largest_fragment(mol)
    mol, neutralized = neutralize(mol)
    return mol, n_parts, neutralized


def find_groups(mol) -> Dict[str, dict]:
    """key -> {"atoms": [0 基序号], "h": 活泼氢总数}（只含 count > 0 的基团）。"""
    found = {}
    taken = set()          # 烯醇 OH 不和酸 / 酚 / 醇重复计
    for key, patt in _PATTERNS.items():
        idx = GROUPS[key][2]
        atoms = sorted({m[idx] for m in mol.GetSubstructMatches(patt)} - (taken if key == "enol" else set()))
        if key in ("acid", "phenol", "alcohol"):
            taken.update(atoms)
        if atoms:
            h = sum(mol.GetAtomWithIdx(i).GetTotalNumHs() for i in atoms)
            found[key] = {"atoms": atoms, "h": h}
    return found


def group_text(groups) -> List[str]:
    """["alcohol OH ×5", "primary amine ×1", ...] in display order: every reactive group found."""
    return [f"{GROUPS[key][0]} ×{len(groups[key]['atoms'])}" for key in _HEAD if key in groups]


def reacting_groups(results, groups) -> Dict[str, dict]:
    """The part of ``groups`` that at least one of the derivatization ``results`` labels: what a structure picture should highlight."""
    used = set()
    for r in results:
        if r["n"]:
            used.update(r["labels"])
            if r["name"] == "MeOx + TMS":
                used.update(CARBONYL)
    return {k: g for k, g in groups.items() if k in used}


def reaction_steps(name, rule, groups, n_hemi=0) -> List[tuple]:
    """[(from, reagent, to, count)]: the functional-group scheme of reagent ``name`` for the groups it labels (``rule`` = its REAGENTS rule)."""
    counts = {}
    for key, g in groups.items():
        if key in rule:
            sk = "carbonyl" if key in CARBONYL else key
            counts[sk] = counts.get(sk, 0) + len(g["atoms"])
    if name == "MeOx + TMS":                      # MeOx takes the carbonyls (not part of the TMS rule) and opens ring hemiacetals
        counts["carbonyl"] = sum(len(groups[k]["atoms"]) for k in CARBONYL if k in groups)
        counts["hemiacetal"] = n_hemi
    return [(frm, reagent, to, counts[key]) for key, reagent, frm, to in SCHEMES[name]["steps"] if counts.get(key)]


def _labels(rule, groups):
    """-> {group key: 标记数}"""
    out = {}
    for key, how in rule.items():
        g = groups.get(key)
        if not g:
            continue
        out[key] = g["h"] if how == "H" else len(g["atoms"]) * (1 if how == "atom" else how)
    return out


def highlight_svg(mol, groups, size=(560, 420)) -> Optional[str]:
    atoms = sorted({i for g in groups.values() for i in g["atoms"]})
    drawer = _depict.svg_drawer(*size)
    drawer.DrawMolecule(mol, highlightAtoms=atoms, highlightAtomColors={i: HIGHLIGHT for i in atoms})
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def _product_sites(result, groups, reagent):
    targets = [i for key in result["labels"] for i in groups[key]["atoms"]]
    if not targets or len(targets) != result["n"]:
        raise ValueError(f"{reagent} product sites do not agree with the label count.")
    return targets


def _without_site_hydrogens(mol, targets, reagent):
    """Explicit Hs make the leaving H unambiguous for N / O / S and aromatic [nH]; heavy-atom indices stay unchanged."""
    work = Chem.RWMol(Chem.AddHs(mol))
    leaving = []
    for i in targets:
        hs = [n.GetIdx() for n in work.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() == 1]
        if not hs:
            raise ValueError(f"{reagent} reaction site {i} has no removable hydrogen.")
        leaving.append(hs[0])
    for i in sorted(leaving, reverse=True):
        work.RemoveAtom(i)
    return work.GetMol()


def _attach_at_sites(product, targets, tag, anchor, bond_type):
    for target in targets:
        offset = product.GetNumAtoms()
        product = Chem.CombineMols(product, tag)
        edit = Chem.RWMol(product)
        edit.AddBond(target, offset + anchor, bond_type)
        product = edit.GetMol()
    return product


def _clean_product(product):
    Chem.SanitizeMol(product)
    product = Chem.RemoveHs(product)
    Chem.SanitizeMol(product)
    return product


def _dansyl_chloride_product(mol, result, groups):
    targets = _product_sites(result, groups, "Dansyl chloride")
    product = _without_site_hydrogens(mol, targets, "Dansyl chloride")
    # PubChem CID 11801. Remove Cl, then join every amine / phenol / hydroxyl / thiol / aromatic NH site to sulfur.
    tag = Chem.RWMol(Chem.MolFromSmiles("CN(C)C1=CC=CC2=C1C=CC=C2S(=O)(=O)Cl"))
    cl = next(a.GetIdx() for a in tag.GetAtoms() if a.GetAtomicNum() == 17)
    sulfur = next(a.GetIdx() for a in tag.GetAtoms() if a.GetAtomicNum() == 16)
    tag.RemoveAtom(cl)
    if cl < sulfur:
        sulfur -= 1
    product = _attach_at_sites(product, targets, tag.GetMol(), sulfur, Chem.BondType.SINGLE)
    return _clean_product(product)


def _dmpa_product(mol, result, groups):
    targets = _product_sites(result, groups, "DmPA bromide")
    product = _without_site_hydrogens(mol, targets, "DmPA bromide")
    # PubChem CID 142225. Remove Br, then join every carboxyl O to the phenacyl CH2 carbon, forming the complete ester.
    tag = Chem.RWMol(Chem.MolFromSmiles("CN(C)C1=CC=C(C=C1)C(=O)CBr"))
    bromine = next(a.GetIdx() for a in tag.GetAtoms() if a.GetAtomicNum() == 35)
    anchor = next(n.GetIdx() for n in tag.GetAtomWithIdx(bromine).GetNeighbors() if n.GetAtomicNum() == 6)
    tag.RemoveAtom(bromine)
    if bromine < anchor:
        anchor -= 1
    product = _attach_at_sites(product, targets, tag.GetMol(), anchor, Chem.BondType.SINGLE)
    return _clean_product(product)


def _hydrazone_product(mol, result, groups, reagent, tag_smiles):
    """Every C=O of the carbonyl channel becomes C=N–NH–tag; the carbonyl O leaves as water. ``tag_smiles`` is the hydrazine with its terminal NH2."""
    targets = _product_sites(result, groups, reagent)
    product = Chem.AddHs(mol)
    carbonyl_o = []
    for i in targets:
        oxygen = [n.GetIdx() for n in product.GetAtomWithIdx(i).GetNeighbors()
                  if n.GetAtomicNum() == 8 and product.GetBondBetweenAtoms(i, n.GetIdx()).GetBondType() == Chem.BondType.DOUBLE]
        if len(oxygen) != 1:
            raise ValueError(f"{reagent} reaction site {i} is not a carbonyl carbon.")
        carbonyl_o.append(oxygen[0])

    # The terminal NH2 of the hydrazine loses two H and forms the C=N double bond.
    tag = Chem.RWMol(Chem.AddHs(Chem.MolFromSmiles(tag_smiles)))
    terminal = next(a for a in tag.GetAtoms() if a.GetAtomicNum() == 7
                    and sum(n.GetAtomicNum() == 1 for n in a.GetNeighbors()) == 2
                    and any(n.GetAtomicNum() == 7 for n in a.GetNeighbors()))
    anchor = terminal.GetIdx()
    leaving = [n.GetIdx() for n in terminal.GetNeighbors() if n.GetAtomicNum() == 1]
    for i in sorted(leaving, reverse=True):
        tag.RemoveAtom(i)
    product = _attach_at_sites(product, targets, tag.GetMol(), anchor, Chem.BondType.DOUBLE)
    edit = Chem.RWMol(product)
    for i in sorted(carbonyl_o, reverse=True):
        edit.RemoveAtom(i)
    return _clean_product(edit.GetMol())


def _dansylhydrazine_product(mol, result, groups):
    # PubChem CID 94442: Dns-SO2-NH-NH2.
    return _hydrazone_product(mol, result, groups, "Dansylhydrazine", "CN(C)C1=CC=CC2=C1C=CC=C2S(=O)(=O)NN")


def _dnph_product(mol, result, groups):
    # PubChem CID 3772977: 2,4-dinitrophenylhydrazine.
    return _hydrazone_product(mol, result, groups, "DNPH", "NNC1=C(C=C(C=C1)[N+](=O)[O-])[N+](=O)[O-]")


def _acyl_product(mol, result, groups, reagent, tag_smiles):
    """One H of every labelled N / O / S site is replaced by the acyl group of ``tag_smiles`` (atom 0 = the carbonyl C that bonds to the site)."""
    targets = _product_sites(result, groups, reagent)
    product = _without_site_hydrogens(mol, targets, reagent)
    product = _attach_at_sites(product, targets, Chem.MolFromSmiles(tag_smiles), 0, Chem.BondType.SINGLE)
    return _clean_product(product)


def _tfaa_product(mol, result, groups):
    # Trifluoroacetyl, CF3CO–: TFAA (PubChem CID 9845) gives the ester / amide / thioester, CF3COOH leaves.
    return _acyl_product(mol, result, groups, "TFAA", "C(=O)C(F)(F)F")


def _fmoc_product(mol, result, groups):
    # Fmoc, 9-fluorenylmethoxycarbonyl: FMOC-Cl (PubChem CID 34367) gives the carbamate / carbonate, HCl leaves.
    return _acyl_product(mol, result, groups, "FMOC-Cl", "C(=O)OCC1C2=CC=CC=C2C3=CC=CC=C13")


def _opa_product(mol, result, groups):
    """OPA + 2-mercaptoethanol: every primary amine N becomes the ring N of a 1-(2-hydroxyethylthio)-2-R-isoindole (both N–H leave)."""
    targets = _product_sites(result, groups, "OPA + 2-ME")
    work = Chem.RWMol(Chem.AddHs(mol))
    leaving = []
    for i in targets:
        hs = [n.GetIdx() for n in work.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() == 1]
        if len(hs) != 2:
            raise ValueError(f"OPA reaction site {i} is not a primary amine.")
        leaving += hs
    for i in sorted(leaving, reverse=True):
        work.RemoveAtom(i)
    product = work.GetMol()
    ring = Chem.MolFromSmiles("C1=C2C=CC=CC2=C(SCCO)N1")         # 2H-isoindole; its N is replaced by the amine N
    ring_n = next(a.GetIdx() for a in ring.GetAtoms() if a.GetAtomicNum() == 7)
    ring_c = [n.GetIdx() for n in ring.GetAtomWithIdx(ring_n).GetNeighbors()]
    for target in targets:
        offset = product.GetNumAtoms()
        edit = Chem.RWMol(Chem.CombineMols(product, ring))
        for c in ring_c:
            edit.AddBond(target, offset + c, ring.GetBondBetweenAtoms(ring_n, c).GetBondType())
        edit.RemoveAtom(offset + ring_n)
        product = edit.GetMol()
    return _clean_product(product)


def _fame_product(mol, result, groups):
    """GC Methylation (FAME): every R-COOH becomes R-COOCH3."""
    targets = _product_sites(result, groups, "FAME / Methyl ester")
    product = _without_site_hydrogens(mol, targets, "FAME / Methyl ester")
    product = _attach_at_sites(product, targets, Chem.MolFromSmiles("C"), 0, Chem.BondType.SINGLE)
    return _clean_product(product)


def _bzcl_product(mol, result, groups):
    """Benzoyl chloride: replaces one H on amine / phenol / thiol with -C(=O)Ph."""
    return _acyl_product(mol, result, groups, "BzCl", "C(=O)c1ccccc1")


def _nem_product(mol, result, groups):
    """N-ethylmaleimide Michael addition to free thiols (R-SH -> R-S-succinimide-Et)."""
    targets = _product_sites(result, groups, "NEM")
    product = _without_site_hydrogens(mol, targets, "NEM")
    # 1-ethylpyrrolidine-2,5-dione with open valence on ring C3 (atom index 4 in CCN1C(=O)CCC1=O)
    tag = Chem.MolFromSmiles("CCN1C(=O)CCC1=O")
    anchor = next(a.GetIdx() for a in tag.GetAtoms() if a.GetAtomicNum() == 6 and a.IsInRing()
                  and not any(b.GetBondType() == Chem.BondType.DOUBLE for b in a.GetBonds()))
    product = _attach_at_sites(product, targets, tag, anchor, Chem.BondType.SINGLE)
    return _clean_product(product)


def _girard_t_product(mol, result, groups):
    """Girard's T hydrazone on carbonyls: adds permanent quaternary ammonium charge (+1 per carbonyl)."""
    return _hydrazone_product(mol, result, groups, "Girard's T", "C[N+](C)(C)CC(=O)NN")


def _nph3_product(mol, result, groups):
    """3-NPH: carboxyl R-COOH -> R-CO-NH-NH-C6H4NO2; carbonyl R2C=O -> R2C=N-NH-C6H4NO2."""
    nph_smiles = "NNC1=CC(=CC=C1)[N+](=O)[O-]"
    acid_atoms = [i for i in groups.get("acid", {"atoms": []})["atoms"]] if "acid" in result["labels"] else []
    carb_atoms = [i for k in CARBONYL if k in result["labels"] for i in groups[k]["atoms"]]
    product = Chem.AddHs(mol)
    remove_atoms = []
    # Carboxyl OH -> remove O and its H, bond carbonyl C to terminal NH of 3-NPH (single bond)
    acid_carbons = []
    for o_idx in acid_atoms:
        o_atom = product.GetAtomWithIdx(o_idx)
        c_nb = [n.GetIdx() for n in o_atom.GetNeighbors() if n.GetAtomicNum() == 6]
        if len(c_nb) != 1:
            raise ValueError(f"3-NPH acid site {o_idx} is not attached to carbonyl C.")
        acid_carbons.append(c_nb[0])
        remove_atoms.append(o_idx)
        remove_atoms += [n.GetIdx() for n in o_atom.GetNeighbors() if n.GetAtomicNum() == 1]
    # Carbonyl C=O -> remove O, bond C to terminal N of 3-NPH (double bond)
    for c_idx in carb_atoms:
        oxy = [n.GetIdx() for n in product.GetAtomWithIdx(c_idx).GetNeighbors()
               if n.GetAtomicNum() == 8 and product.GetBondBetweenAtoms(c_idx, n.GetIdx()).GetBondType() == Chem.BondType.DOUBLE]
        if len(oxy) != 1:
            raise ValueError(f"3-NPH carbonyl site {c_idx} is not a C=O carbon.")
        remove_atoms.append(oxy[0])

    if acid_carbons:
        tag1 = Chem.RWMol(Chem.AddHs(Chem.MolFromSmiles(nph_smiles)))
        term1 = next(a for a in tag1.GetAtoms() if a.GetAtomicNum() == 7
                     and sum(n.GetAtomicNum() == 1 for n in a.GetNeighbors()) == 2
                     and any(n.GetAtomicNum() == 7 for n in a.GetNeighbors()))
        anchor1 = term1.GetIdx()
        h1 = next(n.GetIdx() for n in term1.GetNeighbors() if n.GetAtomicNum() == 1)
        tag1.RemoveAtom(h1)
        if h1 < anchor1:
            anchor1 -= 1
        product = _attach_at_sites(product, acid_carbons, tag1.GetMol(), anchor1, Chem.BondType.SINGLE)
    if carb_atoms:
        tag2 = Chem.RWMol(Chem.AddHs(Chem.MolFromSmiles(nph_smiles)))
        term2 = next(a for a in tag2.GetAtoms() if a.GetAtomicNum() == 7
                     and sum(n.GetAtomicNum() == 1 for n in a.GetNeighbors()) == 2
                     and any(n.GetAtomicNum() == 7 for n in a.GetNeighbors()))
        anchor2 = term2.GetIdx()
        hs2 = sorted((n.GetIdx() for n in term2.GetNeighbors() if n.GetAtomicNum() == 1), reverse=True)
        for h in hs2:
            tag2.RemoveAtom(h)
            if h < anchor2:
                anchor2 -= 1
        product = _attach_at_sites(product, carb_atoms, tag2.GetMol(), anchor2, Chem.BondType.DOUBLE)

    edit = Chem.RWMol(product)
    for idx in sorted(set(remove_atoms), reverse=True):
        edit.RemoveAtom(idx)
    return _clean_product(edit.GetMol())


def _silyl_product(mol, result, groups):
    """GC TMS / MeOx + TMS / TBDMS: the derivative that derivatize() builds."""
    return Chem.MolFromSmiles(derivatize(Chem.MolToSmiles(mol), result["reagent"])["smiles"])


_PRODUCTS = {"Dansyl chloride": _dansyl_chloride_product, "Dansyl chloride (base)": _dansyl_chloride_product, "DmPA bromide": _dmpa_product,
             "Dansylhydrazine": _dansylhydrazine_product, "TMS": _silyl_product, "MeOx + TMS": _silyl_product, "TBDMS": _silyl_product,
             "TFAA": _tfaa_product, "FAME / Methyl ester": _fame_product, "3-NPH": _nph3_product, "Girard's T": _girard_t_product,
             "BzCl": _bzcl_product, "NEM": _nem_product, "OPA + 2-ME": _opa_product, "FMOC-Cl": _fmoc_product, "DNPH": _dnph_product}
assert set(_PRODUCTS) == set(SCHEMES)


def reaction_product(mol, result, groups):
    """Complete product of any reagent (CIL, GC, LC, UV / FLD); None when nothing reacts."""
    if not result["n"]:
        return None
    return _PRODUCTS[result["name"]](mol, result, groups)


def reaction_product_smiles(mol, result, groups) -> Optional[str]:
    """Canonical SMILES of the complete derivative product (None if nothing reacts or formula check fails)."""
    product = reaction_product(mol, result, groups)
    if product is None or formula_string(parent_formula(product)) != result["formula"]:
        return None
    return Chem.MolToSmiles(product)


def reaction_product_svg(mol, result, groups, size=(640, 480)) -> Optional[str]:
    """Full-product depiction; None when nothing reacts, or when the drawn product's formula is not the one derive() reports (never show a wrong picture)."""
    product = reaction_product(mol, result, groups)
    if product is None or formula_string(parent_formula(product)) != result["formula"]:
        return None
    rdCoordGen.AddCoords(product)       # keeps multiple large labels separated
    drawer = _depict.svg_drawer(*size)
    drawer.DrawMolecule(product)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


# ---------------------------------------------------------------- 衍生化
def count_hemiacetal(mol) -> int:
    """环状半缩醛碳（还原糖的异头碳）个数；甲氧胺化会把环打开成 C=N-OCH3。"""
    return len({m[1] for m in mol.GetSubstructMatches(_HEMIACETAL)})


def _notes(name, labels, groups, mol, n_carbonyl, n_h_labels):
    """-> (key EI ions, caveats), each a list of short strings."""
    n, notes = [], []
    if name in ("TMS", "MeOx + TMS", "TBDMS"):
        if name == "TBDMS":
            n.append("M−57 (base); M−15")
        else:
            n.append("m/z 73; M−15" + ("; 147 (≥2 TMS)" if n_h_labels >= 2 else ""))
            if name == "MeOx + TMS" and n_carbonyl:
                n.append("M−31")
        if "amine1" in labels:
            notes.append("primary amine may take only 1 silyl group")
        if any(k in labels for k in ("amide", "arom_nh")):
            notes.append("amide / imide / aromatic NH often derivatizes incompletely")
        if name == "MeOx + TMS" and n_carbonyl:
            notes.append("MeOx gives syn / anti double peaks per carbonyl")
        if n_carbonyl and name != "MeOx + TMS":
            notes.append("carbonyl not protected (use MeOx first)")
    elif name == "TFAA":
        n.append("m/z 69 (CF3+)")
        if "acid" in groups:
            notes.append("COOH not acylated")
    elif name == "FAME / Methyl ester":
        n.append("m/z 74 (McLafferty); M−31 (OCH3 loss)")
    elif name == "3-NPH":
        notes.append("typically detected as [M−H]− in negative ESI")
    elif name == "Girard's T":
        notes.append("carries a permanent +1 charge per carbonyl ([M]+ / [M]2+ in ESI+)")
    elif name in ("BzCl", "NEM"):
        notes.append("typically detected as [M+H]+ in positive ESI")
    else:
        if mol.HasSubstructMatch(_TERTIARY_AMINE):
            notes.append("tertiary amine not labelled")
        if "amide" in groups:
            notes.append("amide not labelled")
    n_oh = len(groups.get("alcohol", {"atoms": []})["atoms"])
    sugar = (n_carbonyl and n_oh >= 3) or mol.HasSubstructMatch(_HEMIACETAL)
    if sugar and name in ("TMS", "MeOx + TMS", "TBDMS"):
        notes.append("reducing sugar: ring / open-chain forms give several peaks")
    return n, notes


def expected_ion_text(res) -> str:
    """Short expected MS ion + m/z string for a derivative result (ESI+ / ESI- / EI)."""
    if not res["n"] or res["mass"] is None:
        return ""
    name, plat, mass, charge, n = res["name"], res["platform"], res["mass"], res["charge"], res["n"]
    if plat == "GC":
        m_dot = mass - ELECTRON
        if name in ("TMS", "MeOx + TMS"):
            return f"M+• {m_dot:.4f}; M−15 {m_dot - 15.0235:.4f}"
        if name == "TBDMS":
            return f"M−57 {m_dot - 57.0704:.4f}; M+• {m_dot:.4f}"
        if name == "FAME / Methyl ester":
            return f"M+• {m_dot:.4f}; M−31 {m_dot - 31.0184:.4f}"
        return f"M+• {m_dot:.4f}"
    if charge > 0:
        lbl = "[M]+" if charge == 1 else f"[M]{charge}+"
        return f"{lbl} {mass:.4f}"
    if name == "3-NPH":
        return f"[M−H]− {mass - PROTON:.4f}"
    if plat == "CIL":
        mh = mass + PROTON
        if n >= 2:
            m2h = (mass + 2 * PROTON) / 2.0
            heavy_shift2 = (2 * C13_SHIFT * n) / 2.0
            return f"[M+H]+ {mh:.4f}; [M+2H]2+ {m2h:.4f} (Δheavy +{heavy_shift2:.4f})"
        return f"[M+H]+ {mh:.4f}"
    return f"[M+H]+ {mass + PROTON:.4f}"


def derive(smiles, reagents=None) -> dict:
    """-> {"groups", "results", "n", "neutralized", "n_parts", "mol"}: of the neutral form of the largest fragment (a salt or mixture: prepare();
    ``n_parts`` is how many parts the input had). ``results`` has one dict per known reagent, in order (``n`` is the list of their label counts):
    reagent (key), name, platform, n (labels), labels, formula / mass / heavy (None when n = 0), charge (net charge of the derivative),
    expected_ion (formatted m/z string), text (groups labelled), ions (EI key ions), warns (caveats), steps (functional-group scheme)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("RDKit could not parse the structure.")
    mol, n_parts, neutralized = prepare(mol)
    base_charge = Chem.GetFormalCharge(mol)
    groups = find_groups(mol)
    base = parent_formula(mol)
    n_carbonyl = sum(len(groups[k]["atoms"]) for k in CARBONYL if k in groups)
    n_hemi = count_hemiacetal(mol)
    ns, results = [], []
    for option in (reagents if reagents is not None else DEFAULT_REAGENTS):
        if option not in REAGENTS:
            continue
        name, rule, delta, cil = REAGENTS[option]
        labels = _labels(rule, groups)
        n = sum(labels.values())
        charge = base_charge + CHARGE_PER_LABEL.get(name, 0) * n
        res = {"reagent": option, "name": name, "platform": platform_of(option), "n": n, "labels": labels, "formula": None, "mass": None, "heavy": None,
               "charge": charge, "expected_ion": "", "text": "", "ions": [], "warns": [], "steps": []}
        text = "; ".join(f"{GROUPS[k][0]} ×{v}" for k, v in labels.items())
        if name == "MeOx + TMS":
            n_meox = n_carbonyl + n_hemi        # 开环后的活泼氢数不变：异头 OH 变 C=O，环 O 变 OH
            res["n_meox"], res["n_tms"] = n_meox, n
            n_total = n + n_meox
            meox_text = ([f"carbonyl ×{n_carbonyl} (MeOx)"] if n_carbonyl else []) + \
                        ([f"hemiacetal ×{n_hemi} (ring opened, MeOx)"] if n_hemi else [])
            text = "; ".join(meox_text + ([text] if text else []))
            f = _add(_add(base, MEOX, n_meox), delta, n)
            res["n"] = n = n_total
        else:
            f = _add(base, delta, n)
        if n:
            m = ion_mass(f, charge)
            heavy = m + 2 * C13_SHIFT * n / abs(charge or 1) if cil else None
            res.update(formula=formula_string(f), mass=m, heavy=heavy, text=text,
                       steps=reaction_steps(name, rule, groups, n_hemi if name == "MeOx + TMS" else 0))
            res["ions"], res["warns"] = _notes(name, labels, groups, mol, n_carbonyl + (n_hemi if name == "MeOx + TMS" else 0), res.get("n_tms", n))
            res["expected_ion"] = expected_ion_text(res)
            # Partial GC silylation note (common N-1 TMS / TBDMS side peak for primary amines / amides / aromatic NH)
            n_h_labels = res.get("n_tms", n)
            if name in ("TMS", "MeOx + TMS", "TBDMS") and n_h_labels >= 2 and any(k in labels for k in ("amine1", "amide", "arom_nh")):
                f_partial = _add(f, {k: -v for k, v in delta.items()}, 1)
                m_partial = ion_mass(f_partial, charge)
                tag = "TBDMS" if name == "TBDMS" else "TMS"
                res["warns"].append(f"common incomplete derivative (−1 {tag}): {formula_string(f_partial)}, {m_partial:.4f} Da")
        ns.append(res["n"])
        results.append(res)
    return {"groups": groups, "results": results, "n": ns, "neutralized": neutralized, "n_parts": n_parts, "mol": mol}


# ---------------------------------------------------------------- Platform 页：CIL / GC-MS
# CIL channels (Zhao 2019): key, short name, long name (reagent in brackets), reagent key, the group keys that open the channel
CHANNELS = [
    ("amine_phenol", "amine / phenol", "amine / phenol (dansyl)", "CIL · Dansyl chloride (amine / phenol)", ("amine1", "amine2", "phenol", "arom_nh_cil")),
    ("hydroxyl", "hydroxyl", "hydroxyl (base-activated dansyl)", "CIL · Dansyl chloride, base-activated (hydroxyl)", ("alcohol", "enol", "thiol")),   # 论文把硫醇归入羟基
    ("carboxyl", "carboxyl", "carboxyl (DmPA)", "CIL · DmPA bromide (carboxyl)", ("acid",)),
    ("carbonyl", "carbonyl", "carbonyl (dansylhydrazine)", "CIL · Dansylhydrazine (carbonyl)", CARBONYL),
]


def cil_assess(groups) -> dict:
    """-> {"cil": bool, "channels": [long names], "short": [short names], "options": [reagent keys]}, the three lists aligned (one entry per channel that applies)."""
    open_ = [c for c in CHANNELS if any(k in groups for k in c[4])]
    return {"cil": bool(open_), "channels": [c[2] for c in open_], "short": [c[1] for c in open_], "options": [c[3] for c in open_]}


def gc_option(mol, groups) -> str:
    """The GC reagent whose product the Platform page shows: MeOx + TMS when there is a carbonyl or a reducing-sugar ring, else TMS."""
    n_meox = sum(len(groups[k]["atoms"]) for k in CARBONYL if k in groups) + count_hemiacetal(mol)
    return "GC · MeOx + TMS" if n_meox else "GC · TMS (MSTFA / BSTFA)"


_CHARGED_OK = Chem.MolFromSmarts("[$([N+](=O)[O-]),$([O-][N+]=O)]")      # 硝基不算离子
# 磷酸 / 膦酸只有带游离 P-OH（或 P-O-）才算不挥发：磷酸三酯、膦酸酯（敌敌畏、磷酸三乙酯、DMMP）没有酸性 OH，可以直接进 GC
_LABILE = [("quaternary ammonium", "[NX4+]"), ("phosphate / phosphonate (free P–OH)", "[PX4](=[OX1,SX1])[OX2H1,OX1-]"),
           ("sulfate / sulfonate", "S(=O)(=O)[OX2H1,O-]")]


def gc_assess(mol, groups, n_glycosyl=0) -> dict:
    """mol 应是中和后的分子。-> {"gc": "yes" / "after derivatization" / "no", "volatility", "stability", "reasons"}"""
    reasons, bad = [], []
    for name, sma in _LABILE:
        if mol.HasSubstructMatch(Chem.MolFromSmarts(sma)):
            bad.append(name)
    nitro = {i for m in mol.GetSubstructMatches(_CHARGED_OK) for i in m}
    if any(a.GetFormalCharge() and a.GetIdx() not in nitro for a in mol.GetAtoms()):
        bad.append("formal charge (ionic)")
    if n_glycosyl >= 2:
        bad.append(f"{n_glycosyl} glycosidic sugar rings")
    mw = Descriptors.MolWt(mol)
    if bad:
        why = ", ".join(dict.fromkeys(bad))
        reasons.append(f"Rule: {why} -> not volatile, thermally labile")
        return {"gc": "no", "volatility": "not volatile", "stability": f"labile / ionic: {why}", "reasons": reasons}
    n_h = sum(groups[k]["h"] for k in ACTIVE_H if k in groups)
    n_carbonyl = sum(len(groups[k]["atoms"]) for k in CARBONYL if k in groups)
    ok = "OK"
    if n_h == 0 and not n_carbonyl:
        reasons.append(f"Rule: no active H, no carbonyl, MW {mw:.0f}")
        if mw <= 500:
            return {"gc": "yes", "volatility": "volatile as is", "stability": ok, "reasons": reasons}
        return {"gc": "no", "volatility": f"too heavy for GC (MW {mw:.0f})", "stability": ok, "reasons": reasons}
    if mw <= 250 and n_h <= 1:
        reasons.append(f"Rule: small molecule (MW {mw:.0f}), {n_h} active H -> often run directly; derivatization also works")
        return {"gc": "yes", "volatility": "volatile as is (derivatization optional)", "stability": ok, "reasons": reasons}
    base = parent_formula(mol)
    n_meox = n_carbonyl + count_hemiacetal(mol)         # 还原糖环会被 MeOx 打开
    f = _add(_add(base, MEOX, n_meox), TMS, n_h)
    mass = formula_mass(f)
    label = "MeOx + TMS" if n_meox else "TMS"
    reasons.append(f"Rule: {n_h} active H" + (f", {n_meox} carbonyl / opened hemiacetal" if n_meox else "") + f" -> {label} product {mass:.2f} Da")
    if mass <= 600:
        return {"gc": "after derivatization", "stability": ok, "reasons": reasons,
                "volatility": f"needs derivatization ({label}, {n_h} TMS → {mass:.2f} Da)"}
    return {"gc": "no", "volatility": f"derivative too heavy ({mass:.0f} Da)", "stability": ok, "reasons": reasons}


# ---------------------------------------------------------------- GC derivative structures (EI MS Annotation workflow)
# derive() above only counts labels and gives a formula; the EI workflow needs the derivative STRUCTURE (a SMILES for the NEIMS prediction) and the
# way back (a library entry stored as its derivative -> the original compound). Same sites, same counts as derive(): the formula of the structure
# built here equals derive()'s formula for the same reagent (asserted in tests/test_derivatization.py).
EI_MODES = {"TMS": "GC · TMS (MSTFA / BSTFA)", "MeOx + TMS": "GC · MeOx + TMS", "TBDMS": "GC · TBDMS (MTBSTFA)"}
_SILYL_TAG = {"TMS": "C[Si](C)C", "MeOx + TMS": "C[Si](C)C", "TBDMS": "C[Si](C)C(C)(C)C"}      # open valence on Si: the bond to the O / N / S site
_OXIME_ETHER = Chem.MolFromSmarts("[#6X3]=[NX2]-[OX2]-[CH3]")                                    # C=N-OCH3, what MeOx makes of C=O
_HETERO = (7, 8, 16)


def _bond_neighbors(atom, atomic_num, bond_type=None):
    """Indices of the neighbours of ``atom`` with this atomic number (and, if given, joined by this bond type)."""
    mol = atom.GetOwningMol()
    return [n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == atomic_num
            and (bond_type is None or mol.GetBondBetweenAtoms(atom.GetIdx(), n.GetIdx()).GetBondType() == bond_type)]


def _meox_edit(work, groups, mol, sites):
    """MeOx on the editable molecule ``work`` (heavy-atom indices as in ``mol``): every C=O becomes C=N-OCH3 and every cyclic hemiacetal (the
    anomeric carbon of a reducing sugar) is opened to C=N-OCH3, its ring oxygen becoming an OH. ``sites`` ({atom: silyl count}) and the
    hydrogens to delete are updated: the anomeric OH is gone, the ring oxygen is a new silylation site. -> (list of H atoms to delete, new sites)"""
    delete_h, new_sites = [], {}
    carbonyl_c = [i for key in CARBONYL if key in groups for i in groups[key]["atoms"]]
    kekulize = any(work.GetAtomWithIdx(i).GetIsAromatic() for i in carbonyl_c)
    if kekulize:
        Chem.Kekulize(work, clearAromaticFlags=True)
    targets = []                                                                    # (nitrogen atom) that gets the O-CH3
    for c in carbonyl_c:
        oxygen = _bond_neighbors(work.GetAtomWithIdx(c), 8, Chem.BondType.DOUBLE)
        if len(oxygen) != 1:
            raise ValueError(f"MeOx reaction site {c} is not a carbonyl carbon.")
        work.GetAtomWithIdx(oxygen[0]).SetAtomicNum(7)
        targets.append(oxygen[0])
    for match in mol.GetSubstructMatches(_HEMIACETAL):
        oh, c, ring_o = match[0], match[1], match[2]
        if oh not in sites:
            continue
        delete_h += _bond_neighbors(work.GetAtomWithIdx(oh), 1)
        work.GetAtomWithIdx(oh).SetAtomicNum(7)
        work.GetBondBetweenAtoms(c, oh).SetBondType(Chem.BondType.DOUBLE)
        work.RemoveBond(c, ring_o)
        targets.append(oh)
        new_sites[ring_o] = 1
        sites.pop(oh)
    for n in targets:
        o_new, c_new = work.AddAtom(Chem.Atom(8)), work.AddAtom(Chem.Atom(6))
        work.AddBond(n, o_new, Chem.BondType.SINGLE)
        work.AddBond(o_new, c_new, Chem.BondType.SINGLE)
    return delete_h, new_sites


def derivatize(smiles, reagent) -> dict:
    """The derivative of ``smiles`` with a GC reagent (a key of EI_MODES.values(), e.g. "GC · TMS (MSTFA / BSTFA)").

    -> {"smiles", "formula", "mass" (monoisotopic; the m/z of the cation when "charge" is not 0), "charge", "n_silyl", "n_meox", "n_labels" (what derive()
    reports as ``n``: silyl groups, plus MeOx for MeOx + TMS), "neutralized"}. A salt or mixture is derivatized by its largest fragment (prepare()).
    Sites and counts are derive()'s: every active-H atom of ACTIVE_H takes as many silyl groups as it has hydrogens
    (a primary amine N(TMS)2, a primary amide too); MeOx first turns every C=O into C=N-OCH3 and opens the ring of a reducing sugar (the open-chain
    oxime is the product, as derive() assumes); the silyl groups go on afterwards. No site: the (neutralised) parent comes back unchanged.
    ValueError: unparsable SMILES or an unknown reagent."""
    mode = next((m for m, option in EI_MODES.items() if option == reagent), None)
    if mode is None:
        raise ValueError(f"{reagent!r} is not a GC silylation reagent; use one of {', '.join(EI_MODES.values())}.")
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        raise ValueError("RDKit could not parse the structure.")
    with BlockLogs():                                                               # the Uncharger logs "Running Uncharger" at INFO
        mol, _, neutralized = prepare(mol)
    groups = find_groups(mol)
    rule = REAGENTS[reagent][1]
    labels = _labels(rule, groups)
    sites = {}                                                                      # atom -> silyl groups it takes (= its hydrogens)
    for key in labels:
        for i in groups[key]["atoms"]:
            sites[i] = mol.GetAtomWithIdx(i).GetTotalNumHs()
    if sum(sites.values()) != sum(labels.values()):
        raise ValueError(f"{reagent}: the silylation sites do not agree with the label count.")
    work = Chem.RWMol(Chem.AddHs(mol))
    delete_h, n_meox = [], 0
    attach = dict(sites)
    if mode == "MeOx + TMS":
        n_meox = sum(len(groups[k]["atoms"]) for k in CARBONYL if k in groups) + count_hemiacetal(mol)
        extra_h, new_sites = _meox_edit(work, groups, mol, attach)
        delete_h += extra_h
        attach.update(new_sites)
        sites = {i: n for i, n in sites.items() if i in attach}                     # the anomeric OH is a nitrogen now: nothing to delete there
    for i, n in sites.items():
        hydrogens = _bond_neighbors(work.GetAtomWithIdx(i), 1)
        if len(hydrogens) < n:
            raise ValueError(f"{reagent} reaction site {i} has no removable hydrogen.")
        delete_h += hydrogens[:n]
    tag = Chem.MolFromSmiles(_SILYL_TAG[mode])
    anchor = next(a.GetIdx() for a in tag.GetAtoms() if a.GetAtomicNum() == 14)
    targets = [i for i, n in attach.items() for _ in range(n)]
    product = work.GetMol()
    if targets:
        for i in sorted(set(delete_h), reverse=True):                               # hydrogens come last in the atom list: heavy-atom indices stay valid
            edit = Chem.RWMol(product)
            edit.RemoveAtom(i)
            product = edit.GetMol()
        product = _attach_at_sites(product, targets, tag, anchor, Chem.BondType.SINGLE)
    elif delete_h:
        raise ValueError("Hydrogens were removed without a silyl group to replace them.")
    product = _clean_product(product)
    formula, charge = parent_formula(product), Chem.GetFormalCharge(product)
    return {"smiles": Chem.MolToSmiles(product), "formula": formula_string(formula), "mass": ion_mass(formula, charge), "charge": charge, "n_silyl": len(targets),
            "n_meox": n_meox, "n_labels": len(targets) + n_meox, "neutralized": neutralized}


def derivative_smiles(smiles, reagent):
    """-> (derivative SMILES, number of labels): see derivatize()."""
    d = derivatize(smiles, reagent)
    return d["smiles"], d["n_labels"]


def _silyl_groups(mol):
    """[(Si atom, 'TMS' | 'TBDMS', heteroatom)] for every Si(CH3)3 / Si(CH3)2C(CH3)3 that sits on an O, N or S."""
    found = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 14 or atom.GetDegree() != 4:
            continue
        hetero = [n for n in atom.GetNeighbors() if n.GetAtomicNum() in _HETERO]
        carbons = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 6]
        if len(hetero) != 1 or len(carbons) != 3:
            continue
        if not any(n.GetAtomicNum() not in (1, 14) for n in hetero[0].GetNeighbors()):
            continue                                                                # Si-O-Si, Si-N-Si, Si-OH: a siloxane, silazane or silanol (reagent, column bleed), not a derivative of water or ammonia
        methyl = [c for c in carbons if c.GetDegree() == 1]
        tert = [c for c in carbons if c.GetDegree() == 4 and sum(1 for n in c.GetNeighbors() if n.GetAtomicNum() == 6 and n.GetDegree() == 1) == 3]
        if len(methyl) == 3:
            found.append((atom, "TMS", hetero[0]))
        elif len(methyl) == 2 and len(tert) == 1:
            found.append((atom, "TBDMS", hetero[0]))
    return found


def underivatize_info(smiles) -> dict:
    """Undo the GC derivatization of a SMILES -> {"parent" (SMILES), "n_tms", "n_tbdms", "n_meox", "mode" (None | "TMS" | "TBDMS" | "MeOx" |
    "MeOx + TMS" | "MeOx + TBDMS"), "changed"}. Every O/N/S-Si(CH3)3 and O/N/S-Si(CH3)2C(CH3)3 becomes O/N/S-H, every C=N-OCH3 becomes C=O. A cyclic sugar
    that MeOx opened comes back as its open chain (a different InChIKey from the ring form). A plain organosilane (Si-C bonds only) is not a
    derivative and stays as it is. ValueError: unparsable SMILES."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        raise ValueError("RDKit could not parse the structure.")
    silyl = _silyl_groups(mol)
    oximes = mol.GetSubstructMatches(_OXIME_ETHER)
    work = Chem.RWMol(mol)
    drop = set()
    for si, kind, hetero in silyl:
        drop.add(si.GetIdx())
        for c in si.GetNeighbors():
            if c.GetAtomicNum() == 6:
                drop.add(c.GetIdx())
                if c.GetDegree() == 4:                                              # the tert-butyl carbon takes its methyls with it
                    drop.update(n.GetIdx() for n in c.GetNeighbors() if n.GetIdx() != si.GetIdx())
        h = work.GetAtomWithIdx(hetero.GetIdx())
        h.SetNumExplicitHs(h.GetNumExplicitHs() + 1)
    for c, n, o, me in oximes:
        work.GetAtomWithIdx(n).SetAtomicNum(8)
        drop.update((o, me))
    for i in sorted(drop, reverse=True):
        work.RemoveAtom(i)
    parent = work.GetMol()
    Chem.SanitizeMol(parent)
    n_tms, n_tbdms, n_meox = sum(1 for s in silyl if s[1] == "TMS"), sum(1 for s in silyl if s[1] == "TBDMS"), len(oximes)
    kind = "TBDMS" if n_tbdms else "TMS" if n_tms else None
    mode = " + ".join(x for x in ("MeOx" if n_meox else None, kind) if x) or None
    return {"parent": Chem.MolToSmiles(parent), "n_tms": n_tms, "n_tbdms": n_tbdms, "n_meox": n_meox, "mode": mode,
            "changed": bool(silyl or oximes)}


def underivatize(smiles) -> str:
    """The original compound behind a GC derivative SMILES (see underivatize_info())."""
    return underivatize_info(smiles)["parent"]


def nominal_mass(formula) -> int:
    """Nominal mass of a formula ("C11H29NO2Si3" or a Counter): the sum of the integer masses of the most abundant isotopes (what an EI molecular ion is quoted as)."""
    counts = parse_formula(formula) if isinstance(formula, str) else formula
    return sum(PT.GetMostCommonIsotope(element) * n for element, n in counts.items())


def carbonyl_count(smiles) -> int:
    """C=O groups MeOx would turn into C=N-OCH3 (aldehydes, ketones, and the cyclic hemiacetal carbon of a reducing sugar); 0 for an unparsable SMILES."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return 0
    with BlockLogs():
        mol, _, _ = prepare(mol)
    groups = find_groups(mol)
    return sum(len(groups[k]["atoms"]) for k in CARBONYL if k in groups) + count_hemiacetal(mol)
