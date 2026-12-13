"""扩展脂质类的示意结构模板与分子构建辅助（由 mzdesk/lipid/structure.py 调用）。

覆盖的类别（在 structure.py 原有 78 类基础上新增 120 类，共 198 / 306 类）：
- 酰基缀合物：CoA、AMP、VAE、CoQ、17 种 FA-<AA>/FA-Tau、3 种细菌脂氨基酸（FA-Gly/GlySer/Orn-oacyl）、3 种半胱氨酰白三烯（FA-GSH/SCys/SCysGly）
- 固醇与胆汁酸全族（28 类）：ST、ST-sulf、ST-Hex、ST-oacyl2、全部 22 种 ST-<AA>（含 ST-Gly/Tau/Ala..Xle）、ST-Gly-sulf、ST-Tau-sulf
- 其余甘油磷脂与甘油脂：PT、PnC、PnE、PG-phos、PA-phos、CDP-DAG、CPA、PS-nacyl(-lyso)、PA-Hex(-lyso/-ac)、PE-Hex(-ether)、PE-nacyl-lyso2、
  CL-lyso2、BMP-oacyl、14 种 PI-Hex*(PIM1–6 / LPIM1–6 / Ac3PIM2 / Ac4PIM2)、As-PL、DG-Hex-sulf-ether、DG-HexA-oacyl、TG-oacyl(2)、WD
- 其余鞘脂与主要命名糖鞘脂：SM-lyso、SM-oacyl、SL、Cer-Hex-sulf、Cer-Hex-Ins2-phos2、Cer-oacyl(2)、Cer-Hex-oacyl、以及 20 种主要神经节苷脂/球三糖苷（Gb3 / GM4 / GM3 / GD3 / GT3 / GA2 / GM2 / GD2 / GT2 / GA1 / GM1 / GD1 / GT1 / GQ1 / GP1 等）
"""
from __future__ import annotations

# ------------------------------------------------------------------ 环编号辅助
def _r(n: int) -> str:
    return str(n) if n < 10 else f"%{n}"


# ------------------------------------------------------------------ 糖构建块（均已与 PubChem canonical isomeric SMILES 逐中心核对）
def sugar_glc_b(c4: str = "O", c6: str = "O", r: int = 1) -> str:
    rn = _r(r)
    return f"[C@@H]{rn}O[C@H](C{c6})[C@@H]({c4})[C@H](O)[C@H]{rn}O"


def sugar_gal_b(c3: str = "O", c4: str = "O", r: int = 1) -> str:
    rn = _r(r)
    return f"[C@@H]{rn}O[C@H](CO)[C@H]({c4})[C@H]({c3})[C@H]{rn}O"


def sugar_gal_a(r: int = 1) -> str:
    rn = _r(r)
    return f"[C@H]{rn}O[C@H](CO)[C@H](O)[C@H](O)[C@H]{rn}O"


def sugar_galnac_b(c3: str = "O", r: int = 1) -> str:
    rn = _r(r)
    return f"[C@@H]{rn}O[C@H](CO)[C@H](O)[C@H]({c3})[C@H]{rn}NC(=O)C"


def sugar_neu(acyl: str = "C", c8: str = "O", r: int = 1) -> str:
    """α-Neu5Ac (acyl='C') / α-Neu5Gc (acyl='CO')，C2 异头碳起。"""
    rn = _r(r)
    return f"[C@]{rn}(C(=O)O)C[C@H](O)[C@@H](NC(=O){acyl})[C@H]([C@H](O)[C@H]({c8})CO)O{rn}"


def sugar_man_a(c2: str = "O", c6: str = "O", r: int = 1) -> str:
    rn = _r(r)
    return f"[C@H]{rn}O[C@H](C{c6})[C@@H](O)[C@H](O)[C@@H]{rn}{c2}"


def myo_ins(c2: str = "O", c3: str = "O", c6: str = "O", r: int = 1) -> str:
    """1D-myo-肌醇（C1 接磷酸，同 structure.MYO）。"""
    rn = _r(r)
    return f"[C@H]{rn}[C@H]({c6})[C@@H](O)[C@H](O)[C@@H]({c3})[C@H]{rn}{c2}"


# ------------------------------------------------------------------ 酰基头基（CoA / AMP / VAE / L-氨基酸 / 半胱氨酰白三烯）
# Palmitoyl-CoA (CID 644109): 5 个手性中心与 PubChem 逐一核对一致
COA_TAIL = "SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)(O)OP(=O)(O)OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)(O)O"
# Adenosine 5'-monophosphate (CID 6083): 4 个手性中心与 PubChem 逐一核对一致
AMP_TAIL = "OP(=O)(O)OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O"
# all-trans-retinyl (O 接酰基羰基)
VAE_TAIL = "OC/C=C(\\C)/C=C/C=C(\\C)/C=C/C1=C(C)CCCC1(C)C"

# L-氨基酸酰胺尾（从酰胺 N 起，接在酰基 C(=O) 之后；全部 22 种均经 RDKit CIP 核对：除 L-Cys 为 R、L-Thr 为 2S,3R 外，余均为 S）
L_AA_TAILS: dict[str, str] = {
    "Gly": "NCC(=O)O",
    "Tau": "NCCS(=O)(=O)O",
    "Ala": "N[C@@H](C)C(=O)O",
    "Arg": "N[C@@H](CCCNC(=N)N)C(=O)O",
    "Asn": "N[C@@H](CC(=O)N)C(=O)O",
    "Asp": "N[C@@H](CC(=O)O)C(=O)O",
    "Cit": "N[C@@H](CCCNC(=O)N)C(=O)O",
    "Cys": "N[C@@H](CS)C(=O)O",
    "Gln": "N[C@@H](CCC(=O)N)C(=O)O",
    "Glu": "N[C@@H](CCC(=O)O)C(=O)O",
    "His": "N[C@@H](Cc1c[nH]cn1)C(=O)O",
    "Lys": "N[C@@H](CCCCN)C(=O)O",
    "Met": "N[C@@H](CCSC)C(=O)O",
    "Orn": "N[C@@H](CCCN)C(=O)O",
    "Phe": "N[C@@H](Cc1ccccc1)C(=O)O",
    "Pro": "N1CCC[C@H]1C(=O)O",
    "Ser": "N[C@@H](CO)C(=O)O",
    "Thr": "N[C@@H]([C@H](O)C)C(=O)O",
    "Trp": "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
    "Tyr": "N[C@@H](Cc1ccc(O)cc1)C(=O)O",
    "Val": "N[C@@H](C(C)C)C(=O)O",
    "Xle": "N[C@@H](CC(C)C)C(=O)O",
}

# 17 种单链 FA-<AA> / FA-Tau（词表 v0.2.11）
FA_AA_CLASSES: frozenset[str] = frozenset(
    f"FA-{aa}" for aa in ("Ala", "Arg", "Asn", "Gln", "Glu", "His", "Lys", "Met", "Phe", "Pro", "Ser", "Tau", "Thr", "Trp", "Tyr", "Val", "Xle")
)
# 3 种两链细菌脂氨基酸（N-(3-O-酰基-羟基酰基)-氨基酸/二肽）
FA_OACYL_HEADS: dict[str, str] = {
    "FA-Gly-oacyl": "NCC(=O)O",
    "FA-GlySer-oacyl": "NCC(=O)N[C@@H](CO)C(=O)O",
    "FA-Orn-oacyl": "N[C@@H](CCCN)C(=O)O",
}
# 3 种半胱氨酰白三烯硫醚侧基（从 S 起接在碳链上，均为天然 L-构型，与 PubChem CID 124886 核对一致）
FA_SCONJ_TAILS: dict[str, str] = {
    "FA-SCys": "SC[C@H](N)C(=O)O",
    "FA-SCysGly": "SC[C@H](N)C(=O)NCC(=O)O",
    "FA-GSH": "SC[C@H](NC(=O)CC[C@H](N)C(=O)O)C(=O)NCC(=O)O",
}

# 22 种胆汁酸-氨基酸结合物 + 2 种双结合物
ST_AA_CLASSES: frozenset[str] = frozenset(f"ST-{aa}" for aa in L_AA_TAILS)
ST_SULF_AA_CLASSES: dict[str, str] = {"ST-Gly-sulf": "Gly", "ST-Tau-sulf": "Tau"}


# ------------------------------------------------------------------ 磷脂 / 糖脂扩展头基
CDP_HEAD = "P(=O)(O)OP(=O)(O)OC[C@H]1O[C@@H](n2ccc(N)nc2=O)[C@H](O)[C@@H]1O"     # PubChem CID 6132 核对一致
ASPL_HEAD = "P(=O)(O)OCC(O)CO[C@@H]1O[C@H](C[As](=O)(C)C)[C@@H](O)[C@H]1O"      # AsPL958 型二甲基胂酰核糖甘油磷酸
GAL3S_B = sugar_gal_b(c3="OS(=O)(=O)O", r=1)                                    # 3-O-sulfo-β-D-Gal（脑硫脂 / 精脂）
GLC6AC_B = sugar_glc_b(c6="OC(=O)C", r=1)                                       # 6-O-acetyl-β-D-Glc（PA-Hex-ac）
AMADORI_PE = "P(=O)(O)OCCNCC(=O)[C@@H](O)[C@H](O)[C@H](O)CO"                    # 1-deoxy-D-fructos-1-yl-PE（PE-Hex）
MIP2C_HEAD = "OP(=O)(O)O" + myo_ins(c2="O" + sugar_man_a(c6="OP(=O)(O)O" + myo_ins(r=3), r=2), r=1)


def pim_head(n_hex: int, oacyl1: str | None = None, oacyl2: str | None = None) -> str:
    """结核分枝杆菌型 PIM1–PIM6（及 Ac3PIM2 / Ac4PIM2）头基，从 P 起。"""
    c2_man = "O" + sugar_man_a(c6=("O" + oacyl1) if oacyl1 else "O", r=2)
    c3 = ("O" + oacyl2) if oacyl2 else "O"
    if n_hex == 1:
        c6 = "O"
    else:
        k = n_hex - 1
        m6 = min(k, 3)
        m2 = max(0, k - 3)
        tip = "O"
        for j in range(m2):
            tip = "O" + sugar_man_a(c2=tip, r=10 + j)
        chain = tip
        for j in range(m6):
            if j == 0:
                chain = "O" + sugar_man_a(c2=tip, r=3 + m6 - 1)
            else:
                chain = "O" + sugar_man_a(c6=chain, r=3 + m6 - 1 - j)
        c6 = chain
    return "P(=O)(O)O" + myo_ins(c2=c2_man, c3=c3, c6=c6, r=1)


# ------------------------------------------------------------------ 主要神经节苷脂 / 球三糖苷头基（20 类，从 Cer C1-O 起）
def _neu_chain(kinds: tuple[str, ...], r0: int) -> str:
    s = "O"
    for k, acyl in enumerate(reversed(kinds)):
        s = "O" + sugar_neu(acyl, c8=s, r=r0 + len(kinds) - 1 - k)
    return s


def _ganglio_head(
    inner: tuple[str, ...] = (),
    outer: tuple[str, ...] = (),
    has_galnac: bool = True,
    has_term_gal: bool = True,
) -> str:
    """标准神经节苷脂核：Gal(β1→3)GalNAc(β1→4)[inner-Neu]Gal(β1→4)Glcβ-O-Cer。"""
    c3_inner = _neu_chain(inner, r0=6) if inner else "O"
    if not has_galnac:
        c4_gal = "O"
    else:
        c3_galnac = ("O" + sugar_gal_b(c3=_neu_chain(outer, r0=12) if outer else "O", r=5)) if has_term_gal else "O"
        c4_gal = "O" + sugar_galnac_b(c3=c3_galnac, r=4)
    return "O" + sugar_glc_b(c4="O" + sugar_gal_b(c3=c3_inner, c4=c4_gal, r=2), r=1)


GSL_HEADS: dict[str, tuple[str, str]] = {
    # (head_smiles_starting_with_O, assumption_note)
    "Cer-Hex3": ("O" + sugar_glc_b(c4="O" + sugar_gal_b(c4="O" + sugar_gal_a(r=3), r=2), r=1),
                 "Trihexose drawn as Gb3: Gal(α1→4)Gal(β1→4)Glcβ"),
    "Cer-Hex-NeuAc": ("O" + sugar_gal_b(c3="O" + sugar_neu("C", r=2), r=1),
                      "Glycan drawn as GM4: NeuAc(α2→3)Galβ"),
    "Cer-Hex2-NeuAc": (_ganglio_head(inner=("C",), has_galnac=False),
                       "Glycan drawn as GM3: NeuAc(α2→3)Gal(β1→4)Glcβ"),
    "Cer-Hex2-NeuAc2": (_ganglio_head(inner=("C", "C"), has_galnac=False),
                        "Glycan drawn as GD3: NeuAc(α2→8)NeuAc(α2→3)Gal(β1→4)Glcβ"),
    "Cer-Hex2-NeuAc3": (_ganglio_head(inner=("C", "C", "C"), has_galnac=False),
                        "Glycan drawn as GT3: (NeuAc)3-Lacβ"),
    "Cer-Hex2-HexNAc": (_ganglio_head(has_galnac=True, has_term_gal=False),
                        "Glycan drawn as GA2: GalNAc(β1→4)Gal(β1→4)Glcβ"),
    "Cer-Hex2-HexNAc-NeuAc": (_ganglio_head(inner=("C",), has_galnac=True, has_term_gal=False),
                              "Glycan drawn as GM2"),
    "Cer-Hex2-HexNAc-NeuAc2": (_ganglio_head(inner=("C", "C"), has_galnac=True, has_term_gal=False),
                               "Glycan drawn as GD2"),
    "Cer-Hex2-HexNAc-NeuAc3": (_ganglio_head(inner=("C", "C", "C"), has_galnac=True, has_term_gal=False),
                               "Glycan drawn as GT2"),
    "Cer-Hex2-HexNAc-NeuGc": (_ganglio_head(inner=("CO",), has_galnac=True, has_term_gal=False),
                              "Glycan drawn as GM2 (NeuGc)"),
    "Cer-Hex3-HexNAc": (_ganglio_head(has_galnac=True, has_term_gal=True),
                        "Glycan drawn as GA1 (asialo-GM1)"),
    "Cer-Hex3-HexNAc-NeuAc": (_ganglio_head(inner=("C",), has_galnac=True, has_term_gal=True),
                              "Glycan drawn as GM1a"),
    "Cer-Hex3-HexNAc-NeuAc2": (_ganglio_head(inner=("C",), outer=("C",), has_galnac=True, has_term_gal=True),
                               "Glycan drawn as GD1a"),
    "Cer-Hex3-HexNAc-NeuAc3": (_ganglio_head(inner=("C", "C"), outer=("C",), has_galnac=True, has_term_gal=True),
                               "Glycan drawn as GT1b"),
    "Cer-Hex3-HexNAc-NeuAc4": (_ganglio_head(inner=("C", "C"), outer=("C", "C"), has_galnac=True, has_term_gal=True),
                               "Glycan drawn as GQ1b"),
    "Cer-Hex3-HexNAc-NeuAc5": (_ganglio_head(inner=("C", "C", "C"), outer=("C", "C"), has_galnac=True, has_term_gal=True),
                               "Glycan drawn as GP1c"),
    "Cer-Hex3-HexNAc-NeuGc": (_ganglio_head(inner=("CO",), has_galnac=True, has_term_gal=True),
                              "Glycan drawn as GM1a (NeuGc)"),
    "Cer-Hex3-HexNAc-NeuGc2": (_ganglio_head(inner=("CO",), outer=("CO",), has_galnac=True, has_term_gal=True),
                               "Glycan drawn as GD1a (NeuGc2)"),
    "Cer-Hex3-HexNAc-NeuAc-NeuGc": (_ganglio_head(inner=("C",), outer=("CO",), has_galnac=True, has_term_gal=True),
                                    "Glycan drawn as GD1a (NeuAc, NeuGc)"),
    "Cer-Hex3-HexNAc-NeuAc2-NeuGc": (_ganglio_head(inner=("C", "C"), outer=("CO",), has_galnac=True, has_term_gal=True),
                                     "Glycan drawn as GT1b (NeuAc2, NeuGc)"),
}


# ------------------------------------------------------------------ 辅酶 Q（CoQ1–CoQ13）
def build_coq(sm: dict) -> str:
    """CoQ <9+5n>:<n+2>;O4 -> 全反式泛醌 SMILES。"""
    c, db, o = sm.get("C", 0), sm.get("DB", 0), sm.get("O", 0)
    n = db - 2
    if o != 4 or not (1 <= n <= 13) or c != 9 + 5 * n:
        raise ValueError(f"unsupported CoQ composition {c}:{db};O{o}")
    prenyl = "CC=C(C)C" if n == 1 else ("C" + "/C=C(\\C)CC" * (n - 1) + "/C=C(C)C")
    return f"COc1c(OC)c(=O)c(C)c({prenyl})c1=O"


# ------------------------------------------------------------------ 胆汁酸与固醇骨架（全部 28 个 ST* 类）
_GLC3_TAIL = "O" + sugar_glc_b(r=5)
_SULF3_TAIL = "OS(=O)(=O)O"

# 20R-胆甾侧链（以 C[C@H](...) 起，放在 sterol_d5 / sterol_sat 开头与 PubChem 逐中心一致）
_STEROL_SIDE_HEAD: dict[tuple[int, int], tuple[str, int]] = {
    # (C, DB_total) -> (side_chain_smiles, ring_db_used)
    (27, 0): ("C[C@H](CCCC(C)C)", 0),
    (27, 1): ("C[C@H](CCCC(C)C)", 1),
    (27, 2): ("C[C@H](CCC=C(C)C)", 1),
    (27, 3): ("C[C@H](CCC=C(C)C)", 2),
    (28, 0): ("C[C@H](CC[C@H](C)C(C)C)", 0),
    (28, 1): ("C[C@H](CC[C@H](C)C(C)C)", 1),
    (28, 2): ("C[C@H](/C=C/[C@H](C)C(C)C)", 1),
    (28, 3): ("C[C@H](/C=C/[C@H](C)C(C)C)", 2),
    (29, 0): ("C[C@H](CC[C@@H](CC)C(C)C)", 0),
    (29, 1): ("C[C@H](CC[C@@H](CC)C(C)C)", 1),
    (29, 2): ("C[C@H](/C=C/[C@@H](CC)C(C)C)", 1),
    (29, 3): ("C[C@H](/C=C/[C@@H](CC)C(C)C)", 2),
}


def build_bile_acid_smiles(
    C: int,
    DB: int,
    O: int,
    *,
    aa: str | None = None,
    sulf3: bool = False,
    hex3: bool = False,
    n_oxo: int = 0,
    flag_fg: int = 2,
    flag_db: int = 1,
) -> str:
    """5β-胆烷-24-酰基（C=20..30）胆汁酸及其氨基酸/硫酸/葡萄糖结合物。

    O 为 L1 氧数（其中 2 个在 C24 羧基/酰胺上，其余 O-2 个在甾环上；含 -sulf 时 3-O-SO3H 占去 1 个环氧）。
    DB 为 L1 不饱和度（其中 1 个是 C24 羰基 C=O，n_oxo 个是酮基，余下放 Δ5 等 C=C）。
    """
    if not (20 <= C <= 30):
        raise ValueError(f"bile acid C={C} out of range 20..30")
    ring_o = O - 2
    if ring_o < (1 if (sulf3 or hex3) else 0):
        raise ValueError(f"bile acid O={O} too small")
    n_oh = ring_o - n_oxo - (1 if (sulf3 or hex3) else 0)
    extra_cc = DB - 1 - n_oxo
    if n_oh < 0 or extra_cc < 0:
        raise ValueError(f"bile acid DB={DB}, O={O}, oxo={n_oxo} inconsistent")

    # 侧链：C24 -> C[C@H](CCC(=O)<end>)；C20..21 退化为直连酰基；C22..30 为 C[C@H]((CH2)_{C-22} C(=O)<end>)
    end = L_AA_TAILS[aa] if aa else "O"
    side_cc = 0
    d5 = False
    if extra_cc >= 1:
        d5 = True
        side_cc = extra_cc - 1
    if C >= 22:
        n_mid = C - 22
        if side_cc == 0:
            mid = "C" * n_mid
        elif side_cc == 1 and n_mid >= 2:
            # Δ22E 侧链双键（C22=C23）
            mid = f"[CH:{flag_db}]=[CH:{flag_db}]" + "C" * (n_mid - 2)
        else:
            raise ValueError(f"cannot place {extra_cc} extra C=C in C{C} bile acid")
        tail = f"C[C@H]({mid}C(=O){end})"
    elif C == 21 and side_cc == 0:
        tail = f"C(C(=O){end})"
    elif C == 20 and side_cc == 0:
        tail = f"C(=O)({end})"
    else:
        raise ValueError(f"cannot build C{C} bile acid with {side_cc} side C=C")

    # 环上取代位点顺序：3α -> 7α -> 12α -> 6α -> 1β -> 2β（Δ5 时 C6 已成 =CH，不可再挂 OH/oxo）
    sites = [3, 7, 12, 1, 2] if d5 else [3, 7, 12, 6, 1, 2]
    avail = [p for p in sites if not (p == 3 and (sulf3 or hex3))]
    if n_oxo + n_oh > len(avail):
        raise ValueError(f"too many ring oxygens ({ring_o}) for bile acid")
    # 酮基优先放 3 -> 7 -> 12 -> 6；羟基放剩余经典位点
    oxo_pos: set[int] = set()
    oh_pos: set[int] = set()
    for p in avail:
        if len(oxo_pos) < n_oxo:
            oxo_pos.add(p)
        elif len(oh_pos) < n_oh:
            oh_pos.add(p)

    def slot(pos: int, stereo_oh: str) -> str:
        if pos == 3 and sulf3:
            return f"[C@H:{flag_fg}]({_SULF3_TAIL})"
        if pos == 3 and hex3:
            return f"[C@H:{flag_fg}]({_GLC3_TAIL})"
        if pos in oxo_pos:
            return f"[C:{flag_fg}](=[O:{flag_fg}])"
        if pos in oh_pos:
            return f"{stereo_oh[:-1]}:{flag_fg}]([OH:{flag_fg}])"
        return "C"

    c7 = slot(7, "[C@H]")
    c6 = slot(6, "[C@H]")
    c3 = slot(3, "[C@H]")
    c2 = slot(2, "[C@@H]")
    c1 = slot(1, "[C@H]")
    c12 = slot(12, "[C@H]")
    if d5:
        return f"{tail}[C@H]1CC[C@H]2[C@@H]3{c7}[CH:{flag_db}]=[C:{flag_db}]4C{c3}{c2}{c1}[C@]4(C)[C@H]3C{c12}[C@]12C"
    return f"{tail}[C@H]1CC[C@H]2[C@@H]3{c7}{c6}[C@@H]4C{c3}{c2}{c1}[C@]4(C)[C@H]3C{c12}[C@]12C"


def build_free_sterol_smiles(
    C: int,
    DB: int,
    O: int,
    *,
    sulf3: bool = False,
    hex3: bool = False,
    n_oxo: int = 0,
    flag_fg: int = 2,
    flag_db: int = 1,
) -> tuple[str, str]:
    """游离 ST / ST-sulf / ST-Hex -> (SMILES, assumption_note)。

    按碳数自动选最典型的天然固醇/类固醇/胆汁酸骨架：
    - C22..C26（且 DB>=1, O>=2）或 C27（DB>=1, O>=4）：5β-胆烷酸类胆汁酸
    - C27..C29：胆甾/豆甾/麦角甾烷型固醇与羟固醇
    - C18：雌甾烷（芳香 A 环，DB>=3）
    - C19：雄甾烷（DHEA / 睾酮 / 雄烯二酮型）
    - C21：孕甾烷（孕酮 / 孕烯醇酮 / 皮质醇型）
    """
    c3_group = _SULF3_TAIL if sulf3 else (_GLC3_TAIL if hex3 else "O")

    # 1. C22..C26 胆汁酸（以及 C27 胆汁酸如 THCA: 27:1;O5）
    if ((22 <= C <= 26 and DB >= 1 and O >= 2) or (C == 27 and DB >= 1 and O >= 4)):
        smi = build_bile_acid_smiles(C, DB, O, sulf3=sulf3, hex3=hex3, n_oxo=n_oxo, flag_fg=flag_fg, flag_db=flag_db)
        return smi, "Bile acid skeleton (5β-cholanoic acid) and substituent positions assumed"

    # 2. C27..C29 固醇与羟固醇
    if 27 <= C <= 29 and O >= 1:
        # 若有酮基或高 DB：先按未计 oxo 的骨架 DB 选侧链
        skel_db = DB - n_oxo
        # 若未显式标 oxo 且 DB 超出固醇常见范围但 O>=2，可把多余 DB 转为 7-oxo
        extra_oxo = n_oxo
        while skel_db > 3 and extra_oxo + 1 <= O - 1:
            skel_db -= 1
            extra_oxo += 1
        if (C, skel_db) in _STEROL_SIDE_HEAD:
            side, ring_db = _STEROL_SIDE_HEAD[(C, skel_db)]
            rem_oh = O - 1 - extra_oxo
            if rem_oh < 0:
                raise ValueError("not enough O for oxo")
            # 额外官能团位点（C7、C12、C1、C2）
            c3 = f"[C@@H:{flag_fg}]({c3_group})" if (sulf3 or hex3) else "[C@@H](O)"
            if ring_db == 2:
                # Δ5,7（麦角甾醇 / 7-脱氢胆固醇）：C7 已成双键，只能用 C12/C1/C2
                avail = [12, 1, 2]
            else:
                avail = [7, 12, 1, 2]
            if extra_oxo + rem_oh > len(avail):
                raise ValueError(f"too many extra oxygens on C{C} sterol")
            oxo_p, oh_p = set(), set()
            for p in avail:
                if len(oxo_p) < extra_oxo:
                    oxo_p.add(p)
                elif len(oh_p) < rem_oh:
                    oh_p.add(p)

            def slot(pos: int, stereo: str) -> str:
                if pos in oxo_p:
                    return f"[C:{flag_fg}](=[O:{flag_fg}])"
                if pos in oh_p:
                    return f"{stereo[:-1]}:{flag_fg}]([OH:{flag_fg}])"
                return "C"

            c7, c12, c1, c2 = slot(7, "[C@H]"), slot(12, "[C@H]"), slot(1, "[C@H]"), slot(2, "[C@@H]")
            if ring_db == 0:
                smi = f"{side}[C@H]1CC[C@H]2[C@@H]3{c7}C[C@H]4C{c3}{c2}{c1}[C@]4(C)[C@H]3C{c12}[C@]12C"
            elif ring_db == 1:
                smi = f"{side}[C@H]1CC[C@H]2[C@@H]3{c7}C=C4C{c3}{c2}{c1}[C@]4(C)[C@H]3C{c12}[C@]12C"
            else:
                smi = f"{side}[C@H]1CC[C@H]2C3=CC=C4C{c3}{c2}{c1}[C@]4(C)[C@H]3C{c12}[C@]12C"
            note = "Sterol skeleton from the carbon count (cholestane/cholest-5-ene type)"
            if sulf3:
                note += "; sulfate assumed at C3"
            elif hex3:
                note += "; β-glucoside assumed at C3"
            return smi, note

    # 3. C18 雌甾类（芳香 A 环 = 3 DB，3-OH + 17β-OH/17-oxo + 可选 16α-OH/2-OH）
    if C == 18 and DB >= 3 and O >= 1:
        # 18:4;O2 = 雌二醇（注意：苯环 3 DB + 0 = 3？不对！核对：ST CLASS_CONST=(0,-6,0,0,0,0) ->
        # 雌二醇 C18H24O2: H = -6 + 36 - 2*DB = 30 - 2*DB = 24 => DB = 3！！
        # 雌酮 C18H22O2: DB = 4！！雌三醇 C18H24O3: DB = 3, O = 3！！）
        # 检验：芳香 A 环有 3 个双键（相对于饱和甾烷少了 6H），所以雌二醇 DB=3，雌酮 DB=4！
        extra_db = DB - 3
        c17_oxo = (extra_db >= 1 and (O >= 2 or (not sulf3 and not hex3)))
        if c17_oxo:
            extra_db -= 1
        if extra_db != 0:
            raise ValueError(f"unsupported C18 steroid DB={DB}")
        used_o = 1 + (1 if c17_oxo else 0)
        rem_oh = O - used_o
        if rem_oh < 0:
            raise ValueError(f"C18 steroid O={O} too small")
        c17_oh = False
        if not c17_oxo and rem_oh >= 1:
            c17_oh = True
            rem_oh -= 1
        c16_oh = False
        if rem_oh >= 1:
            c16_oh = True
            rem_oh -= 1
        c2_oh = False
        if rem_oh >= 1:
            c2_oh = True
            rem_oh -= 1
        if rem_oh != 0:
            raise ValueError(f"too many oxygens on C18 steroid O={O}")
        c3_s = f"c({c3_group})" if (sulf3 or hex3) else "c(O)"
        c2_s = f"c([OH:{flag_fg}])" if c2_oh else "c"
        c16_s = f"[C@H:{flag_fg}]([OH:{flag_fg}])" if c16_oh else "C"
        c17_s = f"[C:{flag_fg}](=[O:{flag_fg}])" if c17_oxo else (f"[C@H:{flag_fg}]([OH:{flag_fg}])" if c17_oh else "C")
        smi = f"C[C@]12CC[C@H]3[C@H]([C@@H]1C{c16_s}{c17_s}2)CCc4c{c3_s}{c2_s}cc34"
        return smi, "Steroid skeleton assumed (estrane type) and substituent positions assumed"

    # 4. C19 雄甾类（饱和雄甾烷 C19H32 -> DB=0；DHEA C19H28O2 -> DB=2；睾酮 C19H28O2 -> DB=2；雄烯二酮 C19H26O2 -> DB=3）
    if C == 19 and 0 <= DB <= 3 and O >= 1:
        # sulf3 / hex3 需要 C3 为 OH，所以用 Δ5 (DHEA/androstenediol 型)；其余可用 Δ4-3-oxo 或 Δ5-3-OH
        # 优先保持 C3 为 -OH/-sulf/-Hex，若 DB 够且无 sulf3/hex3 且 O>=2 用 17-oxo / 3-oxo
        d5 = DB >= 1
        rem_db = DB - (1 if d5 else 0)
        c17_oxo = rem_db >= 1 and (O >= 2 or (not sulf3 and not hex3))
        if c17_oxo:
            rem_db -= 1
        c3_oxo = rem_db >= 1 and (not sulf3 and not hex3)
        if c3_oxo:
            rem_db -= 1
        if rem_db != 0:
            raise ValueError(f"unsupported C19 steroid DB={DB}")
        rem_oh = O - 1 - (1 if c17_oxo else 0)
        if rem_oh < 0:
            raise ValueError(f"C19 steroid O={O} too small")
        c17_oh = False
        if not c17_oxo and rem_oh >= 1:
            c17_oh = True
            rem_oh -= 1
        c11_oh = False
        if rem_oh >= 1:
            c11_oh = True
            rem_oh -= 1
        c7_oh = False
        if rem_oh >= 1:
            c7_oh = True
            rem_oh -= 1
        if rem_oh != 0:
            raise ValueError(f"too many oxygens on C19 steroid O={O}")
        c3_s = f"[C:{flag_fg}](=[O:{flag_fg}])" if c3_oxo else f"[C@@H:{flag_fg}]({c3_group})"
        c17_s = f"[C:{flag_fg}](=[O:{flag_fg}])" if c17_oxo else (f"[C@H:{flag_fg}]([OH:{flag_fg}])" if c17_oh else "C")
        c11_s = f"[C@H:{flag_fg}]([OH:{flag_fg}])" if c11_oh else "C"
        c7_s = f"[C@H:{flag_fg}]([OH:{flag_fg}])" if c7_oh else "C"
        if d5 and c3_oxo:
            smi = f"{c17_s}1CC[C@H]2[C@@H]3{c7_s}CC4=C{c3_s}CC[C@]4(C)[C@H]3{c11_s}C[C@]12C"
        elif d5:
            smi = f"{c17_s}1CC[C@H]2[C@@H]3{c7_s}C=C4C{c3_s}CC[C@]4(C)[C@H]3{c11_s}C[C@]12C"
        else:
            smi = f"{c17_s}1CC[C@H]2[C@@H]3{c7_s}C[C@H]4C{c3_s}CC[C@]4(C)[C@H]3{c11_s}C[C@]12C"
        return smi, "Steroid skeleton assumed (androstane type) and substituent positions assumed"

    # 5. C21 孕甾类（孕烯醇酮 C21H32O2 -> DB=2；孕酮 C21H30O2 -> DB=3；皮质醇 C21H30O5 -> DB=3, O=5；可的松 C21H28O5 -> DB=4, O=5）
    if C == 21 and 0 <= DB <= 4 and O >= 1:
        d5 = DB >= 1
        rem_db = DB - (1 if d5 else 0)
        c20_oxo = rem_db >= 1 and (O >= 2 or (not sulf3 and not hex3))
        if c20_oxo:
            rem_db -= 1
        c3_oxo = rem_db >= 1 and (not sulf3 and not hex3)
        if c3_oxo:
            rem_db -= 1
        c11_oxo = rem_db >= 1 and (O >= 3)
        if c11_oxo:
            rem_db -= 1
        if rem_db != 0:
            raise ValueError(f"unsupported C21 steroid DB={DB}")
        used_o = 1 + (1 if c20_oxo else 0) + (1 if c11_oxo else 0)
        rem_oh = O - used_o
        if rem_oh < 0:
            raise ValueError(f"C21 steroid O={O} too small")
        c21_oh = c17_oh = c11_oh = c20_oh = False
        if not c20_oxo and rem_oh >= 1:
            c20_oh = True
            rem_oh -= 1
        if rem_oh >= 1:
            c21_oh = True
            rem_oh -= 1
        if rem_oh >= 1:
            c17_oh = True
            rem_oh -= 1
        if not c11_oxo and rem_oh >= 1:
            c11_oh = True
            rem_oh -= 1
        if rem_oh != 0:
            raise ValueError(f"too many oxygens on C21 steroid O={O}")
        c21 = f"C[OH:{flag_fg}]" if c21_oh else "C"
        if c20_oxo:
            side = f"[C:{flag_fg}](=[O:{flag_fg}]){c21}"
        elif c20_oh:
            side = f"[C@H:{flag_fg}]([OH:{flag_fg}]){c21}"
        else:
            side = f"C{c21}"
        c17_s = f"[C@@:{flag_fg}]1({side})([OH:{flag_fg}])" if c17_oh else f"[C@H]1({side})"
        c3_s = f"[C:{flag_fg}](=[O:{flag_fg}])" if c3_oxo else f"[C@@H:{flag_fg}]({c3_group})"
        c11_s = f"[C:{flag_fg}](=[O:{flag_fg}])" if c11_oxo else (f"[C@H:{flag_fg}]([OH:{flag_fg}])" if c11_oh else "C")
        if d5 and c3_oxo:
            smi = f"{c17_s}CC[C@H]2[C@@H]3CCC4=C{c3_s}CC[C@]4(C)[C@H]3{c11_s}C[C@]12C"
        elif d5:
            smi = f"{c17_s}CC[C@H]2[C@@H]3CC=C4C{c3_s}CC[C@]4(C)[C@H]3{c11_s}C[C@]12C"
        else:
            smi = f"{c17_s}CC[C@H]2[C@@H]3CC[C@H]4C{c3_s}CC[C@]4(C)[C@H]3{c11_s}C[C@]12C"
        return smi, "Steroid skeleton assumed (pregnane type) and substituent positions assumed"

    raise ValueError(f"unsupported sterol/steroid composition C={C}, DB={DB}, O={O}")


# ------------------------------------------------------------------ 扩展类常数（均与 class_vocab_v0211.json class_head_mass 误差 <0.0001 Da 核对一致）
# 格式：(C, H, N, O, P, S) 或 7 元组 (C, H, N, O, P, S, As)
EXTRA_CLASS_CONST: dict[str, tuple[int, ...]] = {
    # 单链酰基缀合物 / 辅酶 / 维生素 A
    "CoA": (21, 34, 7, 17, 3, 1),
    "AMP": (10, 12, 5, 8, 1, 0),
    "VAE": (20, 28, 0, 2, 0, 0),
    "CoQ": (0, -4, 0, 0, 0, 0),
    # 17 种 FA-<AA> / FA-Tau
    "FA-Ala": (3, 5, 1, 3, 0, 0),
    "FA-Arg": (6, 12, 4, 3, 0, 0),
    "FA-Asn": (4, 6, 2, 4, 0, 0),
    "FA-Gln": (5, 8, 2, 4, 0, 0),
    "FA-Glu": (5, 7, 1, 5, 0, 0),
    "FA-His": (6, 7, 3, 3, 0, 0),
    "FA-Lys": (6, 12, 2, 3, 0, 0),
    "FA-Met": (5, 9, 1, 3, 0, 1),
    "FA-Phe": (9, 9, 1, 3, 0, 0),
    "FA-Pro": (5, 7, 1, 3, 0, 0),
    "FA-Ser": (3, 5, 1, 4, 0, 0),
    "FA-Tau": (2, 5, 1, 4, 0, 1),
    "FA-Thr": (4, 7, 1, 4, 0, 0),
    "FA-Trp": (11, 10, 2, 3, 0, 0),
    "FA-Tyr": (9, 9, 1, 4, 0, 0),
    "FA-Val": (5, 9, 1, 3, 0, 0),
    "FA-Xle": (6, 11, 1, 3, 0, 0),
    # 3 种两链脂氨基酸 + 3 种半胱氨酰白三烯
    "FA-Gly-oacyl": (2, 1, 1, 4, 0, 0),
    "FA-GlySer-oacyl": (5, 6, 2, 6, 0, 0),
    "FA-Orn-oacyl": (5, 8, 2, 4, 0, 0),
    "FA-GSH": (10, 15, 3, 8, 0, 1),
    "FA-SCys": (3, 5, 1, 4, 0, 1),
    "FA-SCysGly": (5, 8, 2, 5, 0, 1),
    # 固醇 / 胆汁酸 / 22 种 ST-<AA> / 双结合物 / 固醇双酯
    "ST": (0, -6, 0, 0, 0, 0),
    "ST-sulf": (0, -6, 0, 3, 0, 1),
    "ST-Hex": (6, 4, 0, 5, 0, 0),
    "ST-oacyl2": (0, -10, 0, 2, 0, 0),
    "ST-Gly": (2, -3, 1, 1, 0, 0),
    "ST-Tau": (2, -1, 1, 2, 0, 1),
    "ST-Gly-sulf": (2, -3, 1, 4, 0, 1),
    "ST-Tau-sulf": (2, -1, 1, 5, 0, 2),
    "ST-Ala": (3, -1, 1, 1, 0, 0),
    "ST-Arg": (6, 6, 4, 1, 0, 0),
    "ST-Asn": (4, 0, 2, 2, 0, 0),
    "ST-Asp": (4, -1, 1, 3, 0, 0),
    "ST-Cit": (6, 5, 3, 2, 0, 0),
    "ST-Cys": (3, -1, 1, 1, 0, 1),
    "ST-Gln": (5, 2, 2, 2, 0, 0),
    "ST-Glu": (5, 1, 1, 3, 0, 0),
    "ST-His": (6, 1, 3, 1, 0, 0),
    "ST-Lys": (6, 6, 2, 1, 0, 0),
    "ST-Met": (5, 3, 1, 1, 0, 1),
    "ST-Orn": (5, 4, 2, 1, 0, 0),
    "ST-Phe": (9, 3, 1, 1, 0, 0),
    "ST-Pro": (5, 1, 1, 1, 0, 0),
    "ST-Ser": (3, -1, 1, 2, 0, 0),
    "ST-Thr": (4, 1, 1, 2, 0, 0),
    "ST-Trp": (11, 4, 2, 1, 0, 0),
    "ST-Tyr": (9, 3, 1, 2, 0, 0),
    "ST-Val": (5, 3, 1, 1, 0, 0),
    "ST-Xle": (6, 5, 1, 1, 0, 0),
    # 其余甘油磷脂与甘油脂
    "PT": (7, 12, 1, 10, 1, 0),
    "PnC": (8, 16, 1, 7, 1, 0),
    "PnE": (5, 10, 1, 7, 1, 0),
    "PG-phos": (6, 12, 0, 13, 2, 0),
    "PA-phos": (3, 6, 0, 11, 2, 0),
    "CDP-DAG": (12, 17, 3, 15, 2, 0),
    "CPA": (3, 5, 0, 6, 1, 0),
    "CL-lyso2": (9, 18, 0, 15, 2, 0),
    "PE-nacyl-lyso2": (5, 12, 1, 7, 1, 0),
    "PS-nacyl": (6, 8, 1, 11, 1, 0),
    "BMP-oacyl": (6, 9, 0, 11, 1, 0),
    "PA-Hex": (9, 15, 0, 13, 1, 0),
    "PA-Hex-ac": (11, 17, 0, 14, 1, 0),
    "PE-Hex": (11, 20, 1, 13, 1, 0),
    "PI-Hex": (15, 25, 0, 18, 1, 0),
    "PI-Hex2": (21, 35, 0, 23, 1, 0),
    "PI-Hex3": (27, 45, 0, 28, 1, 0),
    "PI-Hex4": (33, 55, 0, 33, 1, 0),
    "PI-Hex5": (39, 65, 0, 38, 1, 0),
    "PI-Hex6": (45, 75, 0, 43, 1, 0),
    "PI-Hex2-oacyl": (21, 33, 0, 24, 1, 0),
    "PI-Hex2-oacyl2": (21, 31, 0, 25, 1, 0),
    "As-PL": (13, 24, 0, 14, 1, 0, 1),
    "DG-Hex-sulf": (9, 14, 0, 13, 0, 1),          # 经 ether 规则自动得 DG-Hex-sulf-ether: (9, 16, 0, 12, 0, 1)
    "DG-HexA-oacyl": (9, 10, 0, 12, 0, 0),
    "TG-oacyl": (3, 0, 0, 7, 0, 0),
    "TG-oacyl2": (3, -2, 0, 8, 0, 0),
    "WD": (0, -2, 0, 4, 0, 0),
    # 其余鞘脂与 20 种主要糖鞘脂
    "SL": (0, 1, 1, 4, 0, 1),
    "SM-oacyl": (5, 11, 2, 5, 1, 0),
    "Cer-Hex-sulf": (6, 11, 1, 9, 0, 1),
    "Cer-Hex-Ins2-phos2": (18, 33, 1, 22, 2, 0),
    "Cer-oacyl": (0, -1, 1, 2, 0, 0),
    "Cer-oacyl2": (0, -3, 1, 3, 0, 0),
    "Cer-Hex-oacyl": (6, 9, 1, 7, 0, 0),
    "Cer-Hex3": (18, 31, 1, 16, 0, 0),
    "Cer-Hex-NeuAc": (17, 28, 2, 14, 0, 0),
    "Cer-Hex2-NeuAc": (23, 38, 2, 19, 0, 0),
    "Cer-Hex2-NeuAc2": (34, 55, 3, 27, 0, 0),
    "Cer-Hex2-NeuAc3": (45, 72, 4, 35, 0, 0),
    "Cer-Hex2-HexNAc": (20, 34, 2, 16, 0, 0),
    "Cer-Hex2-HexNAc-NeuAc": (31, 51, 3, 24, 0, 0),
    "Cer-Hex2-HexNAc-NeuAc2": (42, 68, 4, 32, 0, 0),
    "Cer-Hex2-HexNAc-NeuAc3": (53, 85, 5, 40, 0, 0),
    "Cer-Hex2-HexNAc-NeuGc": (31, 51, 3, 25, 0, 0),
    "Cer-Hex3-HexNAc": (26, 44, 2, 21, 0, 0),
    "Cer-Hex3-HexNAc-NeuAc": (37, 61, 3, 29, 0, 0),
    "Cer-Hex3-HexNAc-NeuAc2": (48, 78, 4, 37, 0, 0),
    "Cer-Hex3-HexNAc-NeuAc3": (59, 95, 5, 45, 0, 0),
    "Cer-Hex3-HexNAc-NeuAc4": (70, 112, 6, 53, 0, 0),
    "Cer-Hex3-HexNAc-NeuAc5": (81, 129, 7, 61, 0, 0),
    "Cer-Hex3-HexNAc-NeuGc": (37, 61, 3, 30, 0, 0),
    "Cer-Hex3-HexNAc-NeuGc2": (48, 78, 4, 39, 0, 0),
    "Cer-Hex3-HexNAc-NeuAc-NeuGc": (48, 78, 4, 38, 0, 0),
    "Cer-Hex3-HexNAc-NeuAc2-NeuGc": (59, 95, 5, 46, 0, 0),
}
