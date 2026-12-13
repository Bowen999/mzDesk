"""脂质名字 -> 示意结构（Lipid Short Name 页）。

输入是 mzdesk.lipid_name_map.normalize() 的返回字典（或直接给名字）。名字写到哪一级，结构就按这一级拼：写不到的部分按默认规则猜，
猜出来的原子打上标记，画图时高亮（draw.py）。结构只是"一个与名字相符的示意"，不是实测结构；分子式与名字一致。
名字里写的 C=C 位置（18:1(11Z)）和 OH 位置（;12OH）normalize 不保留，由 positions.py 从原文读回来，能用就照着画（不高亮）；
用不了的链按默认画，假设列表里说明（POSITIONS_NOT_USED_FOR）。

SMILES 里的原子序号（atom map）是位标记，读回来后清零：
  FLAG_DB    1  默认 C=C 位置（名字没写位置）
  FLAG_FG    2  默认官能团位置（OH / oxo / OOH / COOH / 环氧）
  FLAG_SPLIT 4  按默认规则拆出来的链（名字只给了总量或没有顺序的链）
  FLAG_SN    8  带链的甘油碳（sn-1、sn-2、……）；第 4 位起是 SN_LABELS 里的序号 + 1。画图时标 "sn-1" 之类，sn 位置是假设的（_sn_note 有说明）时再高亮

支持的类：甘油磷脂（PC PE PS PG PI PA，含 lyso / ether）、DG TG MG（含 ether）、CL、Cer SM SPB Cer-Hex Cer-Hex2、
FA FOH CAR FA-etn FA-amide、胆固醇型固醇酯（ST-oacyl，CE / SE）、FAHFA。
糖甘油脂 DG/MG-Hex、-Hex2、-HexA、-sq（MGDG DGDG GlcADG SQDG 及其 MG / ether 形式）；甘油三甲基甜菜碱类 DGTS DGTA DGCC（含 lyso）；
PE-me PE-me2 PA-OEt PA-OMe PE-nacyl（NAPE，含 lyso / ether）PI-phos(2,3)、BMP、CL-lyso；
Cer-phos Cer-phos-etn Cer-Ins-phos Cer-Hex-Ins-phos SPB-phos；WE FAL。其余类没有示意结构（NoStructureForClass）。

出图前有一道分子式核对（illustrate）：画出来的 C、H、N、O、P、S 个数必须等于"类常数 + LIPID+ 解析出的总量 (C, DB, O)"，对不上就不出图（Unsupported），
这样链太短丢了 C=C、未分型的氧没画上或多画了之类的拼装错误不会变成一张和名字不符的图。
带甲基支链的名字（flag branch_dropped：iso- / anteiso- / (15Me)）不画（BranchedChain）：模板只会拼直链，而且 iso / anteiso 的碳数口径下直链分子式照样核对得上。
"""
import contextvars
import math
import re
from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from mzdesk.lipid import positions, templates as tmpl
from mzdesk.lipid_name_map import normalize

FLAG_DB, FLAG_FG, FLAG_SPLIT, FLAG_SN = 1, 2, 4, 8
SN_SHIFT = 4
SN_LABELS = ("sn-1", "sn-2", "sn-3", "sn-1'", "sn-2'")


def _sn_atom(i, atom):
    """带 sn 位置标记的甘油碳（SMILES 里的方括号原子）：i 是 SN_LABELS 的序号，atom 如 "CH2"、"C@@H"。"""
    return "[%s:%d]" % (atom, FLAG_SN | ((i + 1) << SN_SHIFT))


SN_ASSUMED_TEXTS = ("sn positions assumed", "sn order in the name is not used")      # _sn_note 的两种说明：画的 sn 位置不是名字给定的
MAX_SUM_C, MAX_SUM_DB = 120, 30            # 拆总量的动态规划随 C、DB 变大而变慢；超过这个范围不画


class Unsupported(Exception):
    """这个名字画不出示意结构（链太短、记号不支持……）。"""


class NoStructureForClass(Unsupported):
    """这个类没有示意结构。"""


class BranchedChain(Unsupported):
    """名字里有甲基支链（iso / anteiso / (15Me)）：支链位置和 C 数口径对不上直链模板，只会画成一条直链，所以不画。"""


@dataclass
class Illustration:
    mol: Chem.Mol
    smiles: str
    formula: str
    db_atoms: list = field(default_factory=list)       # 默认 C=C 位置的原子
    fg_atoms: list = field(default_factory=list)       # 默认官能团位置的原子
    split_atoms: list = field(default_factory=list)    # 按默认规则拆出来的链的原子
    sn_atoms: list = field(default_factory=list)       # 带链的甘油碳 [(原子序号, "sn-1"), ...]；非甘油类为空
    sn_assumed: bool = False                           # sn 位置是假设的（_sn_note 有说明）：画图时高亮并进色标；否则只标字
    assumptions: list = field(default_factory=list)    # 简短英文，给页面的 Assumptions 用
    level: int = 0
    cls: str = ""


# ------------------------------------------------------------------ 默认位置
def default_db_positions(C, DB, kind):
    """一条 C 个碳、DB 个 C=C 的链的默认双键位置 [(位置, 'Z'|'E'), ...]。kind: acyl / alkyl / vinyl / base（鞘氨醇碱基）。"""
    if DB == 0:
        return []
    if kind == "vinyl":
        if DB == 1:
            return [(1, "Z")]
        rest = default_db_positions(C, DB - 1, "alkyl")
        rest = [(max(p, 4 + 3 * i), z) for i, (p, z) in enumerate(rest)]
        return [(1, "Z")] + rest
    if kind == "base":
        return [(4, "E")] + [(8 + 3 * k, "Z") for k in range(DB - 1)][:DB]
    lo = 2
    if DB == 1:
        p = 9 if C <= 18 else C - 9
        return [(max(lo, min(p, C - 2)), "Z")]
    anchor = 6 if DB in (2, 4) else 3
    pos = [C - anchor - 3 * k for k in range(DB)][::-1]
    if pos[0] < 3:
        for step in (3, 2):
            pos = [3 + step * k for k in range(DB)]
            if pos[-1] <= C - 2:
                break
        else:
            raise Unsupported("chain too short for %d C=C" % DB)
    return [(p, "Z") for p in pos]


# ------------------------------------------------------------------ 一条链的 SMILES 片段
def build_fragment(kind, C, dbs, subs, split, given_db=(), given_sub=()):
    """从连接碳写到甲基端的片段。kind: acyl（C1 是 C(=O)）、alkyl（C1 接 O）、vinyl（C1=C2 接 O）、base（鞘氨醇，从 C4 起）。
    dbs {位置: Z/E}；subs {位置: OH / oxo / OOH / Ep / COOH / ('OX', 酰基片段)}；split：整条链标成"默认拆分"。
    given_db / given_sub：名字里写了的 C=C / 官能团位置，不标成默认（不高亮）。"""
    fsplit = FLAG_SPLIT if split else 0
    start = {"acyl": 2, "alkyl": 1, "vinyl": 1, "base": 4}[kind]
    if any(p < start or p + 1 > C for p in dbs):
        raise Unsupported("C=C does not fit in a chain of %d carbons" % C)
    ep = {p for p, s in subs.items() if s == "Ep"}
    ep2 = {p + 1 for p in ep}
    # bonds[j] = 原子 j 和 j+1 之间的键符号；立体标记只在双键两端都有外侧邻居时写。
    # 名字给了位置的链：共轭的两个双键（9Z,11E）共用中间的单键，后一个双键沿用这个键已有的方向符号，再按自己的 Z / E 定另一侧。
    # 名字没给位置的链保持原来的写法（只给不和别的双键挨着的写构型），这些名字画出来和以前一样
    conj = bool(given_db or given_sub)
    bonds = {p: "=" for p in dbs}
    for p, z in sorted(dbs.items()):
        has_before = p - 1 >= start - 1
        has_after = p + 2 <= C
        if kind == "acyl" and p == 1 or not (has_before and has_after):
            continue
        if conj and bonds.get(p - 1) != "=" and bonds.get(p + 1) != "=":
            left = bonds.setdefault(p - 1, "/")
            bonds[p + 1] = left if z == "E" else ("\\" if left == "/" else "/")
        elif not conj and (p - 1) not in bonds and (p + 1) not in bonds:
            bonds[p - 1] = "/"
            bonds[p + 1] = "\\" if z == "Z" else "/"
    # 醚键旁的乙烯基双键（P- 链的 C1=C2）是名字规定的，不算猜的；名字写了位置的也不算
    guessed = {p for p in dbs if not (kind == "vinyl" and p == 1) and p not in given_db}
    out = []
    if kind == "acyl":
        out.append("[C:%d](=O)" % fsplit if fsplit else "C(=O)")
    for i in range(start, C + 1):
        s = subs.get(i)
        prev_bo = 2 if bonds.get(i - 1) == "=" else 1
        next_bo = 0 if i == C else (2 if bonds.get(i) == "=" else 1)
        flag = fsplit
        if i in guessed or (i - 1) in guessed:
            flag |= FLAG_DB
        branch, sub_bo = "", 0
        phyto_oh = s == "OH" and kind == "base" and i == 4     # 植物鞘氨醇的 4-OH 是碱基本身规定的，不是猜的
        if phyto_oh:
            branch, sub_bo = "(O)", 1
        elif s == "OH" and i in given_sub:                   # 名字写了位置的 OH：不标
            branch, sub_bo = "(O)", 1
        elif s == "OH":
            branch, sub_bo, flag = "([OH:2])", 1, flag | FLAG_FG
        elif s == "oxo":
            branch, sub_bo, flag = "(=[O:2])", 2, flag | FLAG_FG
        elif s == "OOH":
            branch, sub_bo, flag = "(O[OH:2])", 1, flag | FLAG_FG
        elif isinstance(s, tuple) and s[0] == "OX":          # 酯化的酰基（FAHFA）；酯位写在名字里时不标
            branch, sub_bo = "(O" + s[1] + ")", 1
            if i not in given_sub:
                flag |= FLAG_FG
        elif isinstance(s, tuple) and s[0] == "SC":          # 硫醚缀合物（FA-GSH / FA-SCys / FA-SCysGly）
            branch, sub_bo = "(" + s[1] + ")", 1
            flag |= FLAG_FG
        elif s == "COOH":
            out.append(bonds.get(i - 1, "") + "[C:%d](=O)[OH:%d]" % (flag | FLAG_FG, flag | FLAG_FG))
            continue
        if i in ep:                                          # 环氧：两个相邻碳 + 一个 O
            flag |= FLAG_FG
            out.append(bonds.get(i - 1, "") + "[CH:%d]1" % flag)
            out.append("[O:2]")
            continue
        if i in ep2:
            out.append("[CH:%d]1" % (flag | FLAG_FG))
            continue
        h = 4 - prev_bo - next_bo - sub_bo
        if h < 0:
            raise Unsupported("valence at C%d" % i)
        hs = "" if h == 0 else ("H" if h == 1 else "H%d" % h)
        atom = ("[C%s:%d]" % (hs, flag)) if flag else "C"
        if phyto_oh:                                         # 天然构型 4R
            atom = "[C@H:%d]" % flag if flag else "[C@H]"
        out.append(bonds.get(i - 1, "") + atom + branch)
    return "".join(out)


# 名字版 CXSMILES（cxsmiles.py）借用本模块的整套拼装（类模板、sn 顺序、默认位置）：设了 CHAIN_WRITER 时，_place 不调 build_fragment，
# 而是把这条链（默认位置已放好）交给 writer.fragment() 写。没设时（示意结构）一切照旧。
CHAIN_WRITER = contextvars.ContextVar("lipid_chain_writer", default=None)


class PositionUse:
    """名字里写的一条链（positions.ChainPositions）在这次画图里用上没有。chain_fragment 填 outcome / geometry，build 据此写说明。"""

    def __init__(self, cp):
        self.cp = cp
        self.outcome = ""        # used：按名字的位置画了；failed：位置用不了，按默认画；空：这条链没按链画（没对上、或是固醇之类）
        self.geometry = {}       # 名字只写了位置、没写构型、画图时补的 {位置: "Z"|"E"}


def _db_ok(ps, lo, hi):
    """C=C 位置都在 [lo, hi] 里、不重复、不相邻（相邻是累积双键）。"""
    ps = sorted(ps)
    return len(set(ps)) == len(ps) and all(lo <= p <= hi for p in ps) and all(b - a >= 2 for a, b in zip(ps, ps[1:]))


def _db_range(kind, C, n_cooh):
    """C=C 的起止位置：酰基 C2 起（C1 是羰基），醚链 C1 起（C1 接 O），鞘氨醇碱基 C4 起；ω-COOH 的碳不能在 C=C 上。"""
    return {"acyl": 2, "alkyl": 1, "vinyl": 1, "base": 4}[kind], C - 1 - (1 if n_cooh else 0)


def _given_positions(kind, C, cc, n_oh, n_cooh, cp):
    """名字给的位置能不能用在这条链上：能 -> (C=C {位置: Z/E} 或 None（名字没写 C=C 位置）, OH 位置列表, 补的构型 {位置: Z/E})；不能 -> None。
    C=C：个数 = 这条链的 C=C 数（标签 DB 减去 oxo、环氧、COOH）；范围见 _db_range；不能相邻（累积双键）。
    P- 链名字写的列表不含 C1=C2，这里补上（写了 1 也认）。没写构型的画 Z（鞘氨醇碱基的 C4=C5 画天然的 E）；
    末端的 C=C（=CH2）没有构型可言（build_fragment 不写），不算补了构型。
    OH：酰基 / 醚链 C2 起、乙烯基醚 C3 起，可以到 C（ω-OH）；鞘氨醇碱基的 1-、3-OH 是模板里的，其余从 C4 起；不能在 C=C 碳上；
    个数不超过这条链的 OH 数（没写位置的 OH 按默认放）。oxo / OOH / 环氧 / COOH 的位置（normalize 不收这种写法）一律不用。"""
    dbs, geometry = None, {}
    if cp.db:
        db = list(cp.db)
        if kind == "vinyl":
            vinyl = [g for p, g in db if p == 1 and g]
            db = [(1, vinyl[0] if vinyl else "Z")] + [(p, g) for p, g in db if p != 1]
        if len(db) != cc or not _db_ok([p for p, _ in db], *_db_range(kind, C, n_cooh)):
            return None
        dbs = {}
        for p, g in db:
            if g is None:
                g = "E" if (kind == "base" and p == 4) else "Z"
                if p + 2 <= C:                               # 同 build_fragment：C=C 两端都有外侧邻居才有构型
                    geometry[p] = g
            dbs[p] = g
    if any(k != "OH" for _, k in cp.groups):
        return None
    ohs = [p for p, _ in cp.groups]
    if kind == "base":
        if 2 in ohs:
            return None
        ohs = [p for p in ohs if p not in (1, 3)]
    on_cc = set(dbs or ()) | {p + 1 for p in dbs or ()}
    olo = {"acyl": 2, "alkyl": 2, "vinyl": 3, "base": 4}[kind]
    ohi = C - (1 if n_cooh else 0)
    if len(set(ohs)) != len(ohs) or len(ohs) > n_oh or any(not olo <= p <= ohi or p in on_cc for p in ohs):
        return None
    return dbs, ohs, geometry


def _avoid(dbp, blocked, lo, hi):
    """默认 C=C 位置避开名字给的 OH 碳：撞上的那个挪到最近的空位（仍是默认位置，照样高亮）。挪不开 -> None。"""
    out = list(dbp)
    for k, (p, g) in enumerate(out):
        if p not in blocked and p + 1 not in blocked:
            continue
        others = [q for j, (q, _) in enumerate(out) if j != k]
        for q in sorted(range(lo, hi + 1), key=lambda q: (abs(q - p), -q)):
            if q not in blocked and q + 1 not in blocked and _db_ok(others + [q], lo, hi):
                out[k] = (q, g)
                break
        else:
            return None
    return out


def chain_fragment(kind, ch, split=False, extra_OH=0, oh_pos=None, fahfa_acyl=None, report=None, ester_default=9, sconj=None):
    """一条链 ch = {C, DB, toks[, pos]} -> SMILES 片段。ch["pos"]（PositionUse）是名字里给这条链写的位置：能用就用（不高亮），
    用不了（位置超出链长、个数对不上……）整条链按默认画，并记在 pos.outcome 里。report：见 _place。"""
    C, DB = ch["C"], ch["DB"]
    toks = dict(ch.get("toks") or {})
    for k in toks:
        if k not in ("OH", "oxo", "OOH", "Ep", "COOH", "O"):
            raise Unsupported("chain modifier " + k)
    n_oh = toks.get("OH", 0) + toks.get("O", 0) + extra_OH
    n_oxo, n_ooh, n_ep, n_cooh = toks.get("oxo", 0), toks.get("OOH", 0), toks.get("Ep", 0), toks.get("COOH", 0)
    if n_cooh > 1 or n_ep > 1:
        raise Unsupported("more than one COOH / epoxide")
    # 数据集约定：标签里的 DB = C=C + oxo 个数 + 环氧个数 + COOH 个数
    cc = DB - n_ep - n_oxo - n_cooh
    if cc < 0:
        raise Unsupported("C=C count below the number of oxo / epoxide / COOH")
    if kind == "acyl" and C < 2:
        raise Unsupported("acyl chain shorter than C2")
    use = ch.get("pos")
    args = (kind, C, cc, n_oh, n_oxo, n_ooh, n_ep, n_cooh, split, oh_pos, fahfa_acyl, ch.get("t"))
    if use is None or not use.cp.has_positions:
        return _place(*args, None, report, ester_default=ester_default, sconj=sconj)
    # 别名各段写的位置对不上（positions 已清空、标了 conflict）：不用
    given = None if use.cp.conflict else _given_positions(kind, C, cc, n_oh + (1 if fahfa_acyl is not None else 0), n_cooh, use.cp)
    if given is not None:
        try:
            frag = _place(*args, given, report, ester_default=ester_default, sconj=sconj)
        except Unsupported:                                  # 名字的位置放不下（比如占了默认官能团要的位置）：这条链按默认画
            pass
        else:
            use.outcome, use.geometry = "used", given[2]
            return frag
    use.outcome = "failed"
    return _place(*args, None, report, ester_default=ester_default, sconj=sconj)


def _place(kind, C, cc, n_oh, n_oxo, n_ooh, n_ep, n_cooh, split, oh_pos, fahfa_acyl, t, given, report=None, ester_default=9, sconj=None):
    """放 C=C 和官能团，拼片段。given：_given_positions 的结果（名字给的位置），None 时全按默认。
    report：给了 dict 时记下 FAHFA 的酯放在哪个碳上（report["ester"]）。"""
    ohs = list(given[1]) if given is not None else []
    if given is not None and given[0] is not None:
        dbs = dict(given[0])
    else:
        dbp = default_db_positions(C, cc, kind)
        if kind == "base" and t:
            dbp = [(p, "Z") for p in (8, 11, 14, 17, 20)[:cc]]
        if ohs:                                              # 名字只写了 OH 位置：默认的 C=C 不能落在这些碳上（乙烯基醚的 C1=C2 不动）
            lo, hi = _db_range(kind, C, n_cooh)
            fixed_db = [x for x in dbp if kind == "vinyl" and x[0] == 1]
            moved = _avoid([x for x in dbp if x not in fixed_db], set(ohs), 3 if kind == "vinyl" else lo, hi)
            if moved is None:
                raise Unsupported("default C=C collides with a given group")
            dbp = fixed_db + moved
        dbs = dict(dbp)
    given_db = set(dbs) if given is not None and given[0] is not None else ()
    taken = set(dbs) | {p + 1 for p in dbs}
    subs = {}
    first = 2 if kind != "base" else 4
    if ohs and fahfa_acyl is not None:                       # FAHFA：名字写的第一个 OH 位置就是酯位
        if report is not None:
            report["ester"] = ohs[0]
        subs[ohs.pop(0)] = ("OX", fahfa_acyl)
        fahfa_acyl = None
    for p in ohs:
        subs[p] = "OH"
        n_oh -= 1
    fixed = set(subs)
    if n_cooh and C in subs:
        raise Unsupported("ω-carbon taken")

    def free(p0):
        p = p0
        while p <= C - 1 and (p in taken or p in subs):
            p += 1
        return p

    if oh_pos:
        for p in oh_pos:
            if n_oh <= 0:
                break
            if p <= C - 1 and p not in taken and p not in subs:
                subs[p] = "OH"
                n_oh -= 1
    for group, n in (("OH", n_oh), ("oxo", n_oxo), ("OOH", n_ooh)):
        for _ in range(n):
            p = free(first)
            if p > C - 1:
                raise Unsupported("no room for a group")
            subs[p] = group
    if fahfa_acyl is not None:                               # 默认 C9（FAHFA）/ C3（脂氨基酸）/ ω（EOS）；被 C=C 占了就往后挪
        if ester_default == "omega":
            p = C if (C not in taken and C not in subs and not n_cooh) else free(first)
        else:
            p0 = ester_default if C > ester_default + 1 else first
            p = free(p0)
            if p > C - 1:
                p = free(first)
        if p > C - (0 if ester_default == "omega" and not n_cooh else 1):
            raise Unsupported("no room for the ester")
        subs[p] = ("OX", fahfa_acyl)
        if report is not None:
            report["ester"] = p
    if sconj is not None:                                    # 半胱氨酰白三烯硫醚位点（默认 C6，否则首个空闲碳）
        p = free(6 if C >= 10 else first)
        if p > C - 1:
            p = free(first)
        if p > C - 1:
            raise Unsupported("no room for the S-conjugate")
        subs[p] = ("SC", sconj)
        if report is not None:
            report["sconj"] = p
    if n_cooh:
        subs[C] = "COOH"
    if n_ep:
        p = C - 3
        while p > 2 and (p in taken or p + 1 in taken or p in subs or p + 1 in subs):
            p -= 1
        if p <= 2:
            raise Unsupported("no room for the epoxide")
        subs[p] = "Ep"
    writer = CHAIN_WRITER.get()
    if writer is not None:                                   # 名字版 CXSMILES：片段由 cxsmiles.py 写；这里放好的默认位置交给它当"默认选择"
        return writer.fragment(kind, C, dbs, subs, given, given_db, fixed)
    return build_fragment(kind, C, dbs, subs, split, given_db=given_db, given_sub=fixed)


# ------------------------------------------------------------------ 只知道总量时的默认拆分
# 常见链的权重（越大越典型）；表外的链：偶数碳优于奇数碳，DB 越多越罕见
COMMON = {(16, 0): 10, (18, 0): 9, (18, 1): 10, (16, 1): 6, (18, 2): 8, (20, 4): 8, (22, 6): 7, (20, 3): 5, (22, 5): 5,
          (14, 0): 5, (18, 3): 5, (20, 0): 4, (22, 0): 4, (24, 0): 4, (24, 1): 4, (22, 4): 4, (20, 5): 5, (20, 2): 3,
          (22, 1): 3, (20, 1): 3, (12, 0): 3, (15, 0): 3, (17, 0): 3, (17, 1): 2, (22, 2): 2, (14, 1): 2, (10, 0): 2, (8, 0): 2}


def chain_w(c, d):
    if (c, d) in COMMON:
        return math.log(COMMON[(c, d)])
    if d > max(0, (c - 3) // 3 + (1 if c > 6 else 0)):
        return -50.0
    w = 1.0 if c % 2 == 0 else 0.3
    return math.log(w) - 0.5 * d


def split_sum(tot_c, tot_db, n):
    """总量 (C, DB) 拆成 n 条链，取最典型的一组（对常见链表做动态规划）；返回按 (DB, C) 升序的 [(C, DB), ...]。"""
    if tot_c > MAX_SUM_C or tot_db > MAX_SUM_DB:
        raise Unsupported("sum composition too large to split")
    cand = [(c, d) for c in range(2, 45) for d in range(0, 13)]
    best = {(0, 0): (0.0, [])}
    for _ in range(n):
        nxt = {}
        for (c0, d0), (score, chains) in best.items():
            for c, d in cand:
                c1, d1 = c0 + c, d0 + d
                if c1 > tot_c or d1 > tot_db:
                    continue
                s = score + chain_w(c, d)
                if (c1, d1) not in nxt or s > nxt[(c1, d1)][0]:
                    nxt[(c1, d1)] = (s, chains + [(c, d)])
        best = nxt
    if (tot_c, tot_db) not in best:
        raise Unsupported("no default split")
    return sorted(best[(tot_c, tot_db)][1], key=lambda x: (x[1], x[0]))      # DB 少的、短的在前


def chains_of(r):
    return [dict(C=c["C"], DB=c["DB"], toks=dict(c["toks"]), ether=c.get("ether", "")) for c in r["meta"].get("chains") or []]


# ------------------------------------------------------------------ 头基
PL_HEAD = {
    "PC": "P(=O)([O-])OCC[N+](C)(C)C", "PE": "P(=O)(O)OCCN", "PS": "P(=O)(O)OC[C@H](N)C(=O)O",
    "PG": "P(=O)(O)OCC(O)CO", "PI": "P(=O)(O)OC1C(O)C(O)C(O)C(O)C1O", "PA": "P(=O)(O)O",
    "PT": "P(=O)(O)O[C@H](C)[C@H](N)C(=O)O", "PnC": "P(=O)([O-])CC[N+](C)(C)C", "PnE": "P(=O)(O)CCN",
    "CDP-DAG": tmpl.CDP_HEAD, "As-PL": tmpl.ASPL_HEAD,
}
# 头基变体（类名里 base 之后那一段）：PL_VARIANT[(base, 变体)] = P 起头的头基；{N} 是 NAPE / NAPS 的 N-酰基链
PL_VARIANT = {
    ("PE", "me"): "P(=O)(O)OCCNC", ("PE", "me2"): "P(=O)(O)OCCN(C)C", ("PE", "nacyl"): "P(=O)(O)OCCN{N}",
    ("PE", "Hex"): tmpl.AMADORI_PE,
    ("PS", "nacyl"): "P(=O)(O)OC[C@H](N{N})C(=O)O",
    ("PG", "phos"): "P(=O)(O)OCC(O)COP(=O)(O)O",
    ("PA", "OEt"): "P(=O)(O)OCC", ("PA", "OMe"): "P(=O)(O)OC", ("PA", "phos"): "P(=O)(O)OP(=O)(O)O",
    ("PA", "Hex"): "P(=O)(O)O" + tmpl.sugar_glc_b(r=1), ("PA", "Hex-ac"): "P(=O)(O)O" + tmpl.GLC6AC_B,
    # 磷酸化的肌醇：环从 C1（接甘油磷酸）数起，PIP = PI4P，PIP2 = PI(4,5)P2，PIP3 = PI(3,4,5)P3；肌醇和 PI 一样不标构型
    ("PI", "phos"): "P(=O)(O)OC1C(O)C(O)C(OP(=O)(O)O)C(O)C1O",
    ("PI", "phos2"): "P(=O)(O)OC1C(O)C(O)C(OP(=O)(O)O)C(OP(=O)(O)O)C1O",
    ("PI", "phos3"): "P(=O)(O)OC1C(O)C(OP(=O)(O)O)C(OP(=O)(O)O)C(OP(=O)(O)O)C1O",
    # 磷脂酰肌醇甘露糖苷 PIM1–PIM6（天然 D-myo-肌醇 + α-D-甘露糖典型连接）
    **{("PI", "Hex" if k == 1 else f"Hex{k}"): tmpl.pim_head(k) for k in range(1, 7)},
}
VARIANT_NOTES = {
    ("PI", "phos"): "Phosphate position assumed: 4-", ("PI", "phos2"): "Phosphate positions assumed: 4,5-",
    ("PI", "phos3"): "Phosphate positions assumed: 3,4,5-",
    ("PG", "phos"): "Phosphate position assumed at head-group sn-1'",
    ("PA", "Hex"): "Hexose drawn as β-glucose",
    ("PA", "Hex-ac"): "Hexose drawn as 6-O-acetyl-β-glucose",
    ("PE", "Hex"): "Hexose drawn as 1-deoxyfructosyl (Amadori-PE)",
    **{("PI", "Hex" if k == 1 else f"Hex{k}"): "Inositol drawn as myo-inositol; hexoses drawn as canonical PIM mannoses" for k in range(1, 7)},
}
# 糖基（接在 sn-3 的 O 上，从异头碳写起）。名字只写 Hex / Hex2 / HexA，画天然的那一种（LIPID MAPS 的 MGDG / DGDG / GlcADG / SQDG 就是这些）。
GAL_B = "[C@@H]1O[C@H](CO)[C@H](O)[C@H](O)[C@H]1O"                       # β-D-吡喃半乳糖苷（β-D-葡萄糖的 C4 翻转）
GAL_A = "[C@H]1O[C@H](CO)[C@H](O)[C@H](O)[C@H]1O"                        # α-D-吡喃半乳糖苷
GALGAL = "[C@@H]1O[C@H](CO%s)[C@H](O)[C@H](O)[C@H]1O" % GAL_A.replace("1", "2")      # α-D-Gal-(1→6)-β-D-Gal
GLCA_A = "[C@H]1O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]1O"                  # α-D-吡喃葡萄糖醛酸苷（α-D-葡萄糖的 C6 氧化成 COOH）；LIPID MAPS LMGL05010088、Okazaki 2013 都是 α
SQ_A = "[C@H]1O[C@H](CS(=O)(=O)O)[C@@H](O)[C@H](O)[C@H]1O"               # 6-脱氧-6-磺基-α-D-吡喃葡萄糖苷（磺酸基中性写法）
MAN_A = "[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@@H]1O"                      # α-D-吡喃甘露糖苷（α-D-葡萄糖的 C2 翻转）
SN3_TAIL = {"Hex": GAL_B, "Hex2": GALGAL, "HexA": GLCA_A, "sq": SQ_A, "Hex-sulf": tmpl.GAL3S_B}
SN3_NOTES = {"Hex": "Hexose drawn as β-galactose (MGDG)", "Hex2": "Dihexose drawn as Gal(α1→6)Gal (DGDG)",
             "HexA": "Hexuronic acid drawn as α-glucuronic acid", "Hex-sulf": "Hexose drawn as 3-sulfo-β-galactose (seminolipid)"}
# 甜菜碱型头基（接在 sn-3 的 O 上）。头基里的手性碳不标构型（LIPID MAPS 也不标）
BETAINE = {"DGTS": "CCC(C(=O)[O-])[N+](C)(C)C",                           # 4'-O-(N,N,N-三甲基)高丝氨酸
           "DGTA": "CC(C[N+](C)(C)C)C(=O)[O-]",                           # 2'-(羟甲基)-N,N,N-三甲基-β-丙氨酸
           "DGCC": "C(C(=O)[O-])OCC[N+](C)(C)C"}                          # 羧基(羟甲基)胆碱：甘油-O-CH(COO-)-O-CH2CH2N+Me3
MYO = "[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@H]1O"                  # D-肌-肌醇（C1 接磷酸，最后一个环原子是 C2），和 LIPID MAPS 的 PI 同一写法
GLC = "O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"
HEX2 = "OC1OC(CO)C(OC2OC(CO)C(O)C(O)C2O)C(O)C1O"
GLYCEROL_C2 = "[C@@H]"          # 天然 sn-甘油：磷脂的甘油 C2 是 (R)


def _total_o(chains):
    """链上已写明的氧个数（OH oxo Ep O 各 1，OOH COOH 各 2）。"""
    return sum(c["toks"].get("OH", 0) + c["toks"].get("oxo", 0) + c["toks"].get("Ep", 0) + 2 * c["toks"].get("OOH", 0)
               + 2 * c["toks"].get("COOH", 0) + c["toks"].get("O", 0) for c in chains)


def _given_sig(c):
    """名字给这条链写的位置（C=C、官能团，书写顺序不算）；没写为 ()。C:DB 相同、位置不同的两条链是两种链。"""
    use = c.get("pos")
    return use.cp.sig if use is not None and (use.cp.db or use.cp.groups) else ()


def _by_src(hits, last=False):
    """C:DB 相同的几条链里取一条：名字给它们写的位置不同时，取书写最靠前（last：最靠后）的那条；位置相同（或都没写）时取第一条，和以前一样。"""
    if len({_given_sig(c) for c in hits}) == 1:
        return hits[0]
    src = [c["pos"].cp.index if c.get("pos") is not None else (-1 if last else 10 ** 6) for c in hits]
    return hits[src.index(max(src) if last else min(src))]


def _chain_key(c):
    """一条画的链是哪种链：C、DB、官能团、醚、名字写的位置。两条链这个一样，换位置是同一个分子。"""
    return c["C"], c["DB"], tuple(sorted(c["toks"].items())), c["ether"], _given_sig(c)


def _distinct(chains):
    """不同的链有几种（链全相同时，sn 位置换不换都是同一个分子）。"""
    return len({_chain_key(c) for c in chains})


# ------------------------------------------------------------------ sn 顺序
_CHAIN_TOKEN = re.compile(r"(\d+):(\d+)")


def name_sn_order(raw):
    """名字里用 / 给出的链顺序 [(C, DB), ...]（0:0 占位也算）；没有用 / 连接的链（或不足两条）时为 None。
    别名各段用 / 给的顺序互相矛盾（PC 16:0/18:1 | PC 18:1/16:0，positions.order_conflict）时也是 None：名字没定下顺序，按没给顺序画、说明。"""
    text = str(raw).split("|")[0]
    toks = list(_CHAIN_TOKEN.finditer(text))
    if len(toks) < 2 or any("/" not in text[a.end():b.start()] for a, b in zip(toks, toks[1:])):
        return None
    if positions.order_conflict(raw):
        return None
    return [(int(t.group(1)), int(t.group(2))) for t in toks]


def _chain_label(c):
    """一条链在 sn 说明里的写法：[O-|P-]C:DB[;OH…]（P- 链的 DB 按名字的写法，不含乙烯基 C=C）。
    名字给的位置画上了的链照名字原文写（18:1(11Z)），C:DB 相同的两条链才分得清哪条在哪。"""
    use = c.get("pos")
    if use is not None and use.outcome == "used":
        return use.cp.text
    # 只有个数、没有位置：一个写 ;OH，几个写 LIPID+ 的 ;(OH)2（;2OH 是 C2 上的 OH）；只写了个数的氧写 ;O2
    mods = "".join(";" + (k if v == 1 else ("O%d" % v if k == "O" else "(%s)%d" % (k, v))) for k, v in sorted(c["toks"].items()) if v)
    return "%s%d:%d%s" % (c["ether"] + "-" if c["ether"] in ("O", "P") else "", c["C"], c["DB"] - (1 if c["ether"] == "P" else 0), mods)


def _sn_assumed_text(chs, positions):
    """"sn positions assumed: sn-1 18:0, sn-2 18:2"：画出来的每个位置上是哪条链。chs 已按画的顺序排好。"""
    return "sn positions assumed: " + ", ".join("%s %s" % (p, _chain_label(c)) for p, c in zip(positions, chs))


def _sn_key(c):
    """sn 说明里比顺序用的 (C, DB)：名字里 P- 链的 DB 不含乙烯基 C=C；空位（None）是 (0, 0)。"""
    return (0, 0) if c is None else (c["C"], c["DB"] - (1 if c["ether"] == "P" else 0))


def _written_slot(c):
    """画的这条链对上的书写链（positions.match）：读的是名字第 0 段（name_sn_order 读的那段）时它的书写顺序，否则 None。"""
    use = c.get("pos")
    return use.cp.index if use is not None and use.cp.segment == 0 else None


def _by_written(chs):
    """每条链都对上了名字第 0 段的一条书写链（各不相同）时，按书写顺序排好的链；否则 None。"""
    slots = [_written_slot(c) for c in chs]
    if None in slots or len(set(slots)) != len(chs):
        return None
    return [c for _, c in sorted(zip(slots, chs), key=lambda x: x[0])]


def _same_written(c, cp, loose_ether):
    """画的链 c 是不是名字写的这条链 cp（C:DB 另比）：氧个数（画上的，含未分型的氧画成的 OH）、醚、写的位置都一样。
    loose_ether：醚只写在类名里（书写链都没有 O- / P-）时，画成醚链的那条对得上没写醚的书写链。"""
    sig = cp.sig if (cp.db or cp.groups) else ()
    return _total_o([c]) == cp.n_o and (c["ether"] == cp.ether or (loose_ether and not cp.ether)) and _given_sig(c) == sig


def _follows(raw, given, drawn):
    """画的 sn-1、sn-2、……（drawn：链，空位 None）是不是名字用 / 写的顺序。C:DB 逐格对上还不够（PC 18:0;12OH/18:0 两格都是 18:0）：
    每一格上画的链要就是名字写在这一格的链（_same_written：氧个数、醚、写的位置）。读不出名字第 0 段的书写链时，
    名字里 C:DB 和它相同的几条画的链要全是同一种链（_chain_key），才算对上。"""
    drawn = list(drawn) + [None] * (len(given) - len(drawn))
    if [_sn_key(c) for c in drawn[:len(given)]] != list(given):
        return False
    slots = [k for k, g in enumerate(given) if g != (0, 0)]          # 第 j 条书写链在第 slots[j] 格
    cps = positions.parse(raw) or []
    if len(cps) == len(slots) and all(cp.segment == 0 for cp in cps):
        loose = not any(cp.ether for cp in cps)
        return all(_same_written(drawn[k], cp, loose) for k, cp in zip(slots, cps))
    return all(len({_chain_key(c) for c in drawn if c is not None and _sn_key(c) == given[k]}) == 1 for k in slots)


def _sn_note(raw, drawn, assumed, placed=None):
    """sn 位置的说明：名字用 / 给了顺序 -> 画的顺序和名字一致（_follows）就不说，不一致说"名字里的顺序没用上"；没给顺序 -> assumed 为真时说"sn 位置是假设的"，
    并说明每个位置画了哪条链（placed 是那段文字）。
    drawn：画出来的 sn-1、sn-2、…… 位置上的链，空位 None。"""
    given = name_sn_order(raw) if raw else None
    if given is None:
        return (placed or "sn positions assumed") if assumed else None
    return None if _follows(raw, given, drawn) else "sn order in the name is not used"


SN_POSITIONS = ("sn-1", "sn-2", "sn-3")


def _written_order(raw, chs, n, base, lyso, given=None):
    """名字用 / 给全了链的顺序（没有 0:0 占位）时，按写的顺序放链（sn-1、sn-2、sn-3）；否则 None（用默认顺序）。
    每条链都对上了名字第 0 段的一条书写链（positions.match 按 C、DB、醚、氧个数配对）时照书写的先后排：C:DB 相同、OH 或写的位置不同的
    两条链（PC 18:0;12OH/18:0）也分得清。有链没对上时按 C:DB 对：C:DB 相同的几条链不是同一种链又分不清先后时 None。
    醚链（O- / P-）只能在 sn-1：写的顺序把它放在别处时也是 None。"""
    given = given if given is not None else (name_sn_order(raw) if raw else None)
    if given is None or lyso or base == "MG" or len(given) != n or len(chs) != n or any(g == (0, 0) for g in given):
        return None
    out = _by_written(chs)
    if out is not None:
        if [_sn_key(c) for c in out] != list(given):
            return None
    else:
        pool, out = list(chs), []
        for g in given:
            hits = [c for c in pool if _sn_key(c) == g]
            if not hits:
                return None
            if len({_chain_key(c) for c in hits}) > 1:             # C:DB 相同、别的不同：只有都对上了书写链才分得清先后
                if any(_written_slot(c) is None for c in hits):
                    return None
                hit = min(hits, key=_written_slot)
            else:
                hit = hits[0]
            out.append(hit)
            pool.remove(hit)
    if any(c["ether"] for c in out[1:]):
        return None
    return out


# ------------------------------------------------------------------ 各类的拼装；每个函数返回 (SMILES, 假设列表, 是否用了默认拆分)
def _pick_nacyl(raw, chs, follows=None):
    """NAPE 的 N-酰基链：名字里 C:DB 写到的最后一条（SwissLipids 的第三格）；名字没给顺序（或对不上）时取最饱和、最短的酰基链。
    -> (下标, 是不是猜的, 是不是按书写链取的：取的就是名字里写在最后的那条，未分型的氧要放在写了它的书写链上)
    C:DB 和最后一条相同的有几条时：都对上了书写链、取写在最后的那条后甘油上的链照名字 / 的顺序画（follows(下标) 为真）-> 取它
    （OH、未分型的氧、写的位置不同也分得清）；名字给它们写的位置不同 -> 取写在最后的那条；否则同 1.2.12 取第一条（未分型的氧也照 1.2.12 放）。"""
    cand = [i for i, c in enumerate(chs) if not c["ether"]]
    if not cand:
        raise Unsupported("no acyl chain left for the N-acyl")
    toks = [(int(a), int(b)) for a, b in _CHAIN_TOKEN.findall(str(raw).split("|")[0]) if (a, b) != ("0", "0")] if raw else []
    if len(toks) == len(chs):
        hits = [i for i in cand if (chs[i]["C"], chs[i]["DB"]) == toks[-1]]
        if hits:
            slots = [_written_slot(chs[i]) for i in hits]
            if None not in slots and max(slots) == len(toks) - 1:
                i = hits[slots.index(max(slots))]
                if follows is not None and follows(i):
                    return i, False, True
            pick = _by_src([chs[i] for i in hits], last=True)                # C:DB 相同、写的位置不同：取名字里写在最后的那条
            return next(i for i in hits if chs[i] is pick), False, len({_given_sig(chs[i]) for i in hits}) > 1
    return min(cand, key=lambda i: (chs[i]["DB"], chs[i]["C"])), True, False


def _order_given(raw, nacyl, n, n_all):
    """名字用 / 给的甘油上的链顺序；NAPE 的最后一格是 N-酰基链，去掉。"""
    given = name_sn_order(raw) if raw else None
    if nacyl and given is not None:                          # 名字里的顺序最后一格是 N-酰基链
        given = given[:n] if len(given) == n_all else None
    return given


def _glycerolipid(cf, base, mods, chs, sm, assump, linkage="", raw=None, p_named=False):
    """甘油磷脂 / 甘油脂。p_named：醚只写在类名里（PE-P）、几条链都写了、normalize 不知道乙烯基 C=C 落在哪条上（flag p_landing_ambiguous），
    只给了总量：画的时候照总量拆链，P- 链是拆出来的（说明里要说）。"""
    tot_c, tot_db, tot_o = sm.get("C"), sm.get("DB"), sm.get("O", 0)
    ether, lyso = "ether" in mods, "lyso" in mods
    v = None if base == cf else ("-".join(m for m in cf.split("-")[1:] if m not in ("ether", "lyso")) or None)
    if v is not None and not ((base in PL_HEAD and (base, v) in PL_VARIANT) or (base in ("DG", "MG") and v in SN3_TAIL)):
        raise NoStructureForClass("class " + cf)
    nacyl = v == "nacyl"
    n = {"MG": 1, "DG": 2, "TG": 3}.get(base, 2)             # 甘油上的链数
    if lyso and (base in PL_HEAD or base in BETAINE):
        n = 1
    n_all = n + (1 if nacyl else 0)                          # 加上 N-酰基链
    plas = linkage == "P"                                    # 缩醛（P-）：醚链是 O-CH=CH-R，C1=C2 是名字规定的，标签里的 DB 含它
    split = False
    if chs is None:                                          # L1：只有总量，拆链
        split = True
        if ether:
            best = None
            ether_c = [(tot_c, tot_db)] if n_all == 1 else [(16, 0), (18, 0), (18, 1), (16, 1), (20, 0), (14, 0), (18, 2)]
            for ec in ether_c:
                if plas and n_all != 1:
                    ec = (ec[0], ec[1] + 1)
                if plas and ec[1] < 1:
                    continue
                if n_all == 1:
                    rest = []
                else:
                    try:
                        rest = split_sum(tot_c - ec[0], tot_db - ec[1], n_all - 1)
                    except Unsupported:
                        continue
                score = chain_w(ec[0], ec[1] - (1 if plas else 0)) + sum(chain_w(*x) for x in rest)
                if best is None or score > best[0]:
                    best = (score, ec, rest)
            if best is None:
                raise Unsupported("no default split for the ether chain")
            chs = [dict(C=best[1][0], DB=best[1][1], toks={}, ether="P" if plas else "O")] + [dict(C=c, DB=d, toks={}, ether="") for c, d in best[2]]
            if not plas:
                assump.append("Ether chain drawn as O-alkyl")
            elif p_named and n_all > 1:                      # PE-P 18:0_20:4：名字给的两条链里哪条是 P- 链没说，画的链是照总量拆的
                assump.append("Ether chain assumed: chains split from the total by the default rule")
        else:
            chs = [dict(C=c, DB=d, toks={}, ether="") for c, d in split_sum(tot_c, tot_db, n_all)]
        if nacyl:
            i, _, _ = _pick_nacyl(None, chs)
            chs[i]["nacyl"] = True
            assump.append("N-acyl chain assumed to be the most saturated one")
        if tot_o:                                            # 多出来的氧：放在最后一条（最不饱和的）酰基链上当 OH
            acyl_idx = [i for i, c in enumerate(chs) if not c["ether"]] or [0]
            chs[acyl_idx[-1]]["toks"] = {"OH": tot_o}
            assump.append("Untyped O drawn as OH")
    else:
        if len(chs) != n_all:
            raise Unsupported("chain count %d, class needs %d" % (len(chs), n_all))
        by_written = False                                   # NAPE 的 N-酰基链是按书写链取的（_pick_nacyl）

        def follows(k):                                      # N-酰基链取 chs[k] 时，甘油上剩下的链照 / 的顺序画（醚只写在类名里的不算：醚链还没定）
            plain = chs[:k] + chs[k + 1:]
            return (not ether or any(c["ether"] for c in chs)) and _by_written(plain) is not None and \
                _written_order(raw, plain, n, base, lyso, _order_given(raw, nacyl, n, n_all)) is not None
        if nacyl:
            i, guessed, by_written = _pick_nacyl(raw, chs, follows)
            chs[i]["nacyl"] = True
            if guessed:
                split = True
                assump.append("N-acyl chain assumed to be the most saturated one")
            else:
                assump.append("N-acyl chain taken as the last chain in the name")
        if ether and not any(c["ether"] for c in chs):       # L2 的醚类：不知道哪条是醚链，取最饱和、最短的（P- 的取带 C=C 里最饱和的）
            pool = [k for k in range(len(chs)) if not chs[k].get("nacyl") and (chs[k]["DB"] >= 1 or not plas)]
            if not pool:
                raise Unsupported("no chain can carry the vinyl ether")
            i = min(pool, key=lambda k: (chs[k]["DB"], chs[k]["C"]))
            chs[i]["ether"] = "P" if plas else "O"
            split = True
            assump.append("Ether chain assumed to be the most saturated one" + ("" if plas else ", drawn as O-alkyl"))
        if (not ether) and any(c["ether"] for c in chs):
            raise Unsupported("ether chain in a non-ether class")
        if tot_o and _total_o(chs) < tot_o:                  # 链上没写明的氧 -> 酰基链上的 OH
            acyl_idx = [i for i, c in enumerate(chs) if not c["ether"]] or [0]
            plain = [c for c in chs if not c.get("nacyl")]
            if by_written if nacyl else (_by_written(plain) is not None and _written_order(raw, plain, n, base, lyso, _order_given(raw, nacyl, n, n_all))):
                # 照 / 的顺序画（每条链都对上了书写链）：氧先放在名字里写了它的那条链上（PC 18:0;O/18:0 的 sn-1、醚链、N-酰基链也算），
                # 它才在名字说的位置；剩下的照旧放在最后一条酰基链上。NAPE：N-酰基链按书写链取的（照 / 的顺序，或写的位置分得清）时这样放，
                # 剩下的不放在 N-酰基链上（名字给它写的氧上面已经放了）；不是时（LNAPE、用 _ 写、有 0:0、醚链不在 sn-1……）照 1.2.12 全放在最后一条酰基链上
                if nacyl:
                    acyl_idx = [k for k in acyl_idx if not chs[k].get("nacyl")] or acyl_idx
                for c in chs:
                    use = c.get("pos")
                    add = min(use.cp.n_o - _total_o([c]), tot_o - _total_o(chs)) if use is not None and use.cp.segment == 0 else 0
                    if add > 0:
                        c["toks"] = dict(c["toks"])
                        c["toks"]["OH"] = c["toks"].get("OH", 0) + add
            if _total_o(chs) < tot_o:
                last = chs[acyl_idx[-1]]
                last["toks"] = dict(last["toks"])
                last["toks"]["OH"] = last["toks"].get("OH", 0) + tot_o - _total_o(chs)
            assump.append("Untyped O drawn as OH")
    nac = [c for c in chs if c.get("nacyl")]
    chs = [c for c in chs if not c.get("nacyl")]

    def frag(c):
        if c["ether"] == "P":
            return chain_fragment("vinyl", c, split)
        if c["ether"] == "O":
            return chain_fragment("alkyl", c, split)
        return chain_fragment("acyl", c, split)

    chs = _written_order(raw, chs, n, base, lyso, _order_given(raw, nacyl, n, n_all)) or sorted(chs, key=lambda c: (0 if c["ether"] else 1, c["DB"], c["C"]))        # 醚链在 sn-1；其余 DB 少的在前
    fr = [frag(c) for c in chs]
    sn1 = _sn_atom(0, "CH2")                                 # 甘油碳：sn-1 接第一条链；C2 的手性写法同 GLYCEROL_C2，溶血 / MG 的 C2 是游离 OH，不标
    c2 = _sn_atom(1, "C@@H") if n >= 2 else GLYCEROL_C2
    if base in PL_HEAD:
        head = PL_VARIANT[(base, v)] if v else PL_HEAD[base]
        if nacyl:
            head = head.replace("{N}", chain_fragment("acyl", nac[0], split))
        tail3 = "O" + head
    elif base in BETAINE:
        tail3 = "O" + BETAINE[base]
    elif base == "TG":
        tail3 = "O" + fr[2]
    else:
        tail3 = "O" + SN3_TAIL.get(v, "")
    sn3 = _sn_atom(2, "CH2") if base == "TG" else "C"
    smi = ("O(%s)%s%s(O)C%s" % (fr[0], sn1, c2, tail3)) if n == 1 else ("O(%s)%s%s(O%s)%s%s" % (fr[0], sn1, c2, fr[1], sn3, tail3))
    if base == "PI" and not (v or "").startswith("Hex"):
        assump.append("Inositol drawn without stereochemistry")
    elif base == "PG":
        assump.append("Head-group glycerol drawn without stereochemistry")
    elif base in BETAINE:
        assump.append("Head-group stereocentre drawn without stereochemistry")
    elif base == "As-PL":
        assump.append("Head-group drawn as dimethylarsinoyl-ribosyl-glycerol (AsPL)")
    for note in (SN3_NOTES.get(v), VARIANT_NOTES.get((base, v))):
        if note:
            assump.append(note)
    acyl = [c for c in chs if not c["ether"]]                # 醚链（O- / P-）按约定在 sn-1，位置不是猜的
    # DG（不带糖头）的 sn-3 是游离 OH，也能和酰基链换位置（1,2- 还是 1,3-）：有酰基链就是假设的（同名字版 CXSMILES 标 sn1 sn2 sn3）
    free_oh = base == "DG" and v is None and len(acyl) >= 1
    assumed = (len(acyl) >= 2 and _distinct(acyl) > 1) or (n == 1 and not ether) or free_oh
    drawn = list(chs) + [None] * ({"MG": 3, "DG": 3, "TG": 3}.get(base, 2) - len(chs)) + nac
    note = _sn_note(raw, drawn, assumed, _sn_assumed_text(chs, SN_POSITIONS))
    if note:
        assump.append(note)
    return smi, assump, split


def _cardiolipin(chs, sm, assump, raw=None, lyso=0):
    n = {0: 4, 1: 3, 2: 2}[int(lyso)]
    split = chs is None
    if split:
        chs = [dict(C=c, DB=d, toks={}, ether="") for c, d in split_sum(sm.get("C"), sm.get("DB"), n)]
    elif len(chs) != n:
        raise Unsupported("CL needs %d chains" % n)
    tot_o = sm.get("O", 0)
    if tot_o > _total_o(chs):                                # 未分型的氧 -> 最后一条链上的 OH
        chs[-1]["toks"] = dict(chs[-1]["toks"])
        chs[-1]["toks"]["OH"] = chs[-1]["toks"].get("OH", 0) + tot_o - _total_o(chs)
        assump.append("Untyped O drawn as OH")
    fr = [chain_fragment("acyl", c, split) for c in chs]
    if int(lyso) == 2:                                       # DLCL：两个外侧甘油各留 sn-1、sn-1' 酰基（sn-2、sn-2' 为游离 OH）
        smi = "O(%s)%s[C@@H](O)COP(=O)(O)OCC(O)COP(=O)(O)OC[C@H](O)%sO%s" % (fr[0], _sn_atom(0, "CH2"), _sn_atom(3, "CH2"), fr[1])
        assump.append("Missing acyl positions assumed at sn-2 and sn-2'")
        placed = _sn_assumed_text(chs, ("sn-1", "sn-1'"))
    elif lyso:                                               # MLCL：第二个甘油的 sn-2' 位是游离 OH
        smi = "O(%s)%s%s(O%s)COP(=O)(O)OCC(O)COP(=O)(O)OC[C@H](O)%sO%s" % (fr[0], _sn_atom(0, "CH2"), _sn_atom(1, "C@@H"), fr[1], _sn_atom(3, "CH2"), fr[2])
        assump.append("Missing acyl position assumed at sn-2'")
        placed = _sn_assumed_text(chs, ("sn-1", "sn-2", "sn-1'"))
    else:
        # 两个外侧甘油都是 sn-1,2-二酰基-sn-甘油-3-磷酸（都是 R；第二个从磷酸端写，标记要翻过来）；中间的甘油不标构型
        smi = "O(%s)%s%s(O%s)COP(=O)(O)OCC(O)COP(=O)(O)OC%s(O%s)%sO%s" % (
            fr[0], _sn_atom(0, "CH2"), _sn_atom(1, "C@@H"), fr[1], _sn_atom(4, "C@H"), fr[2], _sn_atom(3, "CH2"), fr[3])
        placed = _sn_assumed_text([chs[0], chs[1], chs[3], chs[2]], ("sn-1", "sn-2", "sn-1'", "sn-2'"))        # the SMILES writes the second glycerol from its C2 chain
    note = _sn_note(raw, chs, _distinct(chs) > 1, placed)
    if note is None and not lyso and raw and name_sn_order(raw) is not None and not _cl_pairs_given(raw):
        note = placed                                        # / 的顺序照画了，但同一个甘油上哪条在 sn-1 约定不明（名字版 CXSMILES 也不照写）
    if note:
        assump.append(note)
    return smi, assump, split


def _cl_pairs_given(raw):
    """CL 名字用 / 写的四条链：1、2 条在一个甘油上，3、4 条在另一个上（大家都这么读），同一个甘油上哪条在 sn-1 约定不明（画的把第 4 条放在 sn-1'）。
    每个甘油上的两条链（连同写的位置，ident）一样时排列才是名字定了的（同 cxsmiles._cl_order_given）。"""
    cps = positions.parse(raw) if raw else None
    return bool(cps) and len(cps) == 4 and cps[0].ident == cps[1].ident and cps[2].ident == cps[3].ident


def _bmp(chs, sm, assump, oacyl=False):
    """BMP（LBPA）或 BMP-oacyl（Hemi-BMP）：sn-1-甘油磷酸-sn-1'-甘油（S,S），2,2'-二酰基或 2,2',3'-三酰基。"""
    n = 3 if oacyl else 2
    split = chs is None
    if split:
        chs = [dict(C=c, DB=d, toks={}, ether="") for c, d in split_sum(sm.get("C"), sm.get("DB"), n)]
    elif len(chs) != n:
        raise Unsupported("BMP needs %d chains" % n)
    tot_o = sm.get("O", 0)
    if tot_o > _total_o(chs):
        chs[-1]["toks"] = dict(chs[-1]["toks"])
        chs[-1]["toks"]["OH"] = chs[-1]["toks"].get("OH", 0) + tot_o - _total_o(chs)
        assump.append("Untyped O drawn as OH")
    fr = [chain_fragment("acyl", c, split) for c in chs]
    if oacyl:
        smi = "OC[C@H](O%s)COP(=O)(O)OC[C@@H](O%s)CO%s" % tuple(fr)
        assump.append("BMP drawn as S,S 2,2',3'-triacyl; acyl positions assumed")
    else:
        smi = "OC[C@H](O%s)COP(=O)(O)OC[C@@H](O%s)CO" % tuple(fr)
        assump.append("BMP drawn as S,S 2,2'-diacyl; acyl positions assumed")
    return smi, assump, split


def _cpa(chs, sm, assump):
    """环磷脂酸 CPA：1-酰基-sn-甘油-2,3-环磷酸（天然 2R）。"""
    tot_c, tot_db, tot_o = sm.get("C"), sm.get("DB"), sm.get("O", 0)
    if chs is None:
        toks = {"OH": tot_o} if tot_o else {}
        if tot_o:
            assump.append("Untyped O drawn as OH")
        chs, split = [dict(C=tot_c, DB=tot_db, toks=toks, ether="")], True
    else:
        split = False
        if len(chs) != 1:
            raise Unsupported("CPA needs 1 chain")
        if tot_o > _total_o(chs):
            chs[0]["toks"] = dict(chs[0]["toks"])
            chs[0]["toks"]["OH"] = chs[0]["toks"].get("OH", 0) + tot_o - _total_o(chs)
            assump.append("Untyped O drawn as OH")
    f = chain_fragment("acyl", chs[0], split)
    return "O(%s)%s[C@@H]1COP(=O)(O)O1" % (f, _sn_atom(0, "CH2")), assump, split


def _pe_nacyl_lyso2(chs, sm, assump):
    """GP-NAE（PE-nacyl-lyso2）：sn-甘油-3-磷酸-N-酰基乙醇胺（天然 2R）。"""
    tot_c, tot_db, tot_o = sm.get("C"), sm.get("DB"), sm.get("O", 0)
    if chs is None:
        toks = {"OH": tot_o} if tot_o else {}
        if tot_o:
            assump.append("Untyped O drawn as OH")
        chs, split = [dict(C=tot_c, DB=tot_db, toks=toks, ether="")], True
    else:
        split = False
        if len(chs) != 1:
            raise Unsupported("PE-nacyl-lyso2 needs 1 chain")
        if tot_o > _total_o(chs):
            chs[0]["toks"] = dict(chs[0]["toks"])
            chs[0]["toks"]["OH"] = chs[0]["toks"].get("OH", 0) + tot_o - _total_o(chs)
            assump.append("Untyped O drawn as OH")
    f = chain_fragment("acyl", chs[0], split)
    return "OC[C@@H](O)COP(=O)(O)OCCN%s" % f, assump, split


def _oacyl_sugar_gl(cf, chs, sm, assump):
    """糖基 O-酰基甘油脂/磷脂：DG-HexA-oacyl（ADGGA，3 链）、PI-Hex2-oacyl（Ac3PIM2，3 链）、PI-Hex2-oacyl2（Ac4PIM2，4 链）。"""
    n_extra = 2 if cf == "PI-Hex2-oacyl2" else 1
    n_total = 2 + n_extra
    split = chs is None
    if split:
        chs = [dict(C=c, DB=d, toks={}, ether="") for c, d in split_sum(sm.get("C"), sm.get("DB"), n_total)]
    elif len(chs) != n_total:
        raise Unsupported("%s needs %d chains" % (cf, n_total))
    tot_o = sm.get("O", 0)
    if tot_o > _total_o(chs):
        chs[-1]["toks"] = dict(chs[-1]["toks"])
        chs[-1]["toks"]["OH"] = chs[-1]["toks"].get("OH", 0) + tot_o - _total_o(chs)
        assump.append("Untyped O drawn as OH")
    ordered = sorted(chs, key=lambda c: (c["DB"], c["C"]))
    gly_chs, extra_chs = ordered[:2], ordered[2:]
    fr_gly = [chain_fragment("acyl", c, split) for c in gly_chs]
    fr_ext = [chain_fragment("acyl", c, split) for c in extra_chs]
    sn1, c2 = _sn_atom(0, "CH2"), _sn_atom(1, "C@@H")
    if cf == "DG-HexA-oacyl":
        # 2'-O-acyl-α-D-GlcA-DG（植物 ADGGA 经典结构）
        head = "O[C@H]1O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]1O%s" % fr_ext[0]
        assump.append("Hexuronic acid drawn as 2'-O-acyl-α-glucuronic acid (ADGGA)")
    else:
        head = "O" + tmpl.pim_head(2, oacyl1=fr_ext[0], oacyl2=fr_ext[1] if n_extra == 2 else None)
        assump.append("Inositol drawn as myo-inositol; hexoses drawn as canonical PIM mannoses")
    if _distinct(chs) > 1:
        assump.append("Sugar O-acyl chain assignment assumed")
        assump.append(_sn_assumed_text(gly_chs, ("sn-1", "sn-2")))
    return "O(%s)%s%s(O%s)C%s" % (fr_gly[0], sn1, c2, fr_gly[1], head), assump, split


def _tg_oacyl(cf, chs, sm, assump, raw=None):
    """O-酰基甘油三酯（estolide TG）：TG-oacyl（4 链 = 3 主链 + 1 嵌套 O-酰基）、TG-oacyl2（5 链 = 3 主链 + 2 嵌套 O-酰基）。"""
    n_est = 2 if cf == "TG-oacyl2" else 1
    n_total = 3 + n_est
    tot_o = sm.get("O", 0)
    if tot_o < n_est:
        raise Unsupported("%s needs at least %d O" % (cf, n_est))
    split = chs is None
    if split:
        chs = [dict(C=c, DB=d, toks={}, ether="") for c, d in split_sum(sm.get("C"), sm.get("DB"), n_total)]
    elif len(chs) != n_total:
        raise Unsupported("%s needs %d chains" % (cf, n_total))
    hosts = [i for i, c in enumerate(chs) if c["toks"].get("OH", 0) >= 1]
    if len(hosts) < n_est:
        # L1/L2 未指明羟基链：挑最长的链作为宿主羟基链
        cands = sorted([i for i in range(n_total) if i not in hosts], key=lambda i: (-chs[i]["C"], chs[i]["DB"]))
        for idx in cands[:n_est - len(hosts)]:
            chs[idx]["toks"] = dict(chs[idx]["toks"])
            chs[idx]["toks"]["OH"] = chs[idx]["toks"].get("OH", 0) + 1
            hosts.append(idx)
        assump.append("Hydroxy acyl host chain assumed")
    hosts = hosts[:n_est]
    host_set = set(hosts)
    rest = [c for i, c in enumerate(chs) if i not in host_set]
    # 额外氧补到非宿主链末尾
    if tot_o > _total_o(chs):
        rest[-1]["toks"] = dict(rest[-1]["toks"])
        rest[-1]["toks"]["OH"] = rest[-1]["toks"].get("OH", 0) + tot_o - _total_o(chs)
        assump.append("Untyped O drawn as OH")
    # 挑最饱和的 n_est 条非宿主链作为 O-酰基支链，其余非宿主链 + 宿主链占甘油 sn-1/2/3
    rest_sorted = sorted(rest, key=lambda c: (c["DB"], c["C"]))
    oacyl_chs = rest_sorted[:n_est]
    plain_chs = rest_sorted[n_est:]
    if _distinct(rest) > 1:
        assump.append("Estolide O-acyl chain assignment assumed")
    gly_frags = [chain_fragment("acyl", c, split) for c in plain_chs]
    gly_chs = list(plain_chs)
    for h_idx, oa in zip(hosts, oacyl_chs):
        h = chs[h_idx]
        ht = dict(h["toks"])
        ht["OH"] = ht.get("OH", 0) - 1
        if ht["OH"] <= 0:
            ht.pop("OH")
        oa_f = chain_fragment("acyl", oa, split)
        drawn = {}
        hf = chain_fragment("acyl", dict(C=h["C"], DB=h["DB"], toks=ht, pos=h.get("pos")), split, fahfa_acyl=oa_f, report=drawn)
        use = h.get("pos")
        if use is None or use.outcome != "used" or len(use.cp.groups) != 1 or ht.get("OH", 0) + ht.get("O", 0) > 0:
            assump.append("Ester position assumed at C%d" % drawn["ester"])
        gly_frags.append(hf)
        gly_chs.append(h)
    sn1, c2, sn3 = _sn_atom(0, "CH2"), _sn_atom(1, "C@@H"), _sn_atom(2, "CH2")
    if _distinct(gly_chs) > 1:
        assump.append(_sn_assumed_text(gly_chs, SN_POSITIONS))
    return "O(%s)%s%s(O%s)%sO%s" % (gly_frags[0], sn1, c2, gly_frags[1], sn3, gly_frags[2]), assump, split


def _wax_diester(chs, sm, assump):
    """蜡双酯 WD（通常仅给总量）：画作 1,2-烷二醇双酯。"""
    tot_c, tot_db, tot_o = sm.get("C"), sm.get("DB"), sm.get("O", 0)
    if chs is None:
        parts = split_sum(tot_c, tot_db, 3)
        chs = [dict(C=c, DB=d, toks={}, ether="") for c, d in parts]
        split = True
    elif len(chs) == 3:
        split = False
    else:
        raise Unsupported("WD needs sum composition or 3 chains")
    if tot_o > _total_o(chs):
        chs[-1]["toks"] = dict(chs[-1]["toks"])
        chs[-1]["toks"]["OH"] = chs[-1]["toks"].get("OH", 0) + tot_o - _total_o(chs)
        assump.append("Untyped O drawn as OH")
    # 挑最短（或 >=4 C）的一条作为 1,2-烷二醇骨架，另两条作酰基
    diol_idx = max(range(3), key=lambda i: (chs[i]["C"] >= 4, -chs[i]["DB"], chs[i]["C"]))
    diol = chs[diol_idx]
    if diol["C"] < 3:
        raise Unsupported("WD alkanediol chain too short")
    acyls = [c for i, c in enumerate(chs) if i != diol_idx]
    f1 = chain_fragment("acyl", acyls[0], split)
    f2 = chain_fragment("acyl", acyls[1], split)
    # 1,2-烷二醇：C1-O(f1) - CH(O(f2)) - (剩余 C-2 个碳链)
    tail_c = dict(C=diol["C"] - 2, DB=diol["DB"], toks=dict(diol["toks"]), ether="")
    ft = chain_fragment("alkyl", tail_c, split)
    assump.append("Wax diester drawn as 1,2-alkanediol diester; chain roles assumed")
    return "O(%s)CC(O%s)%s" % (f1, f2, ft), assump, split


def _wax_ester(chs, sm, assump):
    """蜡酯：脂肪酸 + 脂肪醇。名字只给两条链（LIPID+ 里无序），哪条是酸、哪条是醇名字没说：取 DB 少的作酸（相同取短的），两条相同则不需要假设。
    依据：LIPID MAPS 的蜡酯（295 个有结构的）里，两链 DB 不同时 C=C 在醇一侧的有 153 个、在酸一侧的 52 个。"""
    split = chs is None
    if split:
        chs = [dict(C=c, DB=d, toks={}, ether="") for c, d in split_sum(sm.get("C"), sm.get("DB"), 2)]
    elif len(chs) != 2:
        raise Unsupported("WE needs 2 chains")
    tot_o = sm.get("O", 0)
    acid, alc = sorted(chs, key=lambda c: (c["DB"], c["C"]))
    if tot_o > _total_o(chs):                                # 未分型的氧 -> 酸链上的 OH
        acid["toks"] = dict(acid["toks"])
        acid["toks"]["OH"] = acid["toks"].get("OH", 0) + tot_o - _total_o(chs)
        assump.append("Untyped O drawn as OH")
    if (acid["C"], acid["DB"], sorted(acid["toks"].items()), _given_sig(acid)) != (alc["C"], alc["DB"], sorted(alc["toks"].items()), _given_sig(alc)):
        split = True
        assump.append("Fatty acid and fatty alcohol chains assumed: the more saturated chain as the acid")
    return "O(%s)%s" % (chain_fragment("acyl", acid, split), chain_fragment("alkyl", alc, split)), assump, split


def _sphingolipid(cf, chs, sm, assump):
    tot_c, tot_db, tot_o = sm.get("C"), sm.get("DB"), sm.get("O", 0)
    is_sl = cf == "SL"
    min_base_oh = 1 if is_sl else 2
    has_acyl = cf not in ("SPB", "SPB-phos", "SM-lyso")
    split = False
    if chs is None:
        split = True
        if tot_o < min_base_oh:
            raise Unsupported("sphingolipid with fewer than %d O" % min_base_oh)
        if has_acyl:
            bd = 1 if (not is_sl and tot_db >= 1) else 0
            ac, ad = tot_c - 18, tot_db - bd
            if ac < 2:
                raise Unsupported("acyl chain too short")
            chs = [dict(C=18, DB=bd, toks={"OH": min_base_oh}, ether="B"),
                   dict(C=ac, DB=ad, toks={"OH": tot_o - min_base_oh} if tot_o > min_base_oh else {}, ether="")]
            if is_sl:
                assump.append("Sphingoid base assumed capnine 18:%d;O, the rest as N-acyl chain" % bd)
            else:
                assump.append("Sphingoid base assumed d18:%d, the rest as N-acyl chain" % bd)
        else:
            chs = [dict(C=tot_c, DB=tot_db, toks={"OH": tot_o}, ether="B")]
    else:
        if len(chs) != (2 if has_acyl else 1):
            raise Unsupported("sphingolipid chain count")
        if has_acyl:
            def base_score(c):
                return (c["toks"].get("OH", 0) >= min_base_oh) * 10 + (14 <= c["C"] <= 20) * 3 + (c["DB"] <= 2) * 3 + (c["DB"] >= 1) * 1 - c["C"] * 0.01
            if chs[0]["toks"].get("OH", 0) != chs[1]["toks"].get("OH", 0):
                ib = max(range(2), key=lambda k: chs[k]["toks"].get("OH", 0))          # 羟基多的那条是碱基
            else:
                ib = max(range(2), key=lambda k: base_score(chs[k]))
                split = True
                assump.append("Sphingoid base chain guessed")
            chs = [chs[ib], chs[1 - ib]]
            if chs[0]["toks"].get("OH", 0) < min_base_oh:    # L2：氧没写成 OH，碱基按 d 型（SL 按 1 OH），多出来的氧放在酰基链上
                chs[0]["toks"] = dict(chs[0]["toks"])
                chs[0]["toks"]["OH"] = min_base_oh
                if tot_o - min_base_oh > chs[1]["toks"].get("OH", 0):
                    chs[1]["toks"] = dict(chs[1]["toks"])
                    chs[1]["toks"]["OH"] = tot_o - min_base_oh
                assump.append("Sphingoid base drawn as capnine (1 OH)" if is_sl else "Sphingoid base drawn as d type (2 OH)")
        elif chs[0]["toks"].get("OH", 0) < 1:
            chs[0]["toks"] = {"OH": max(tot_o, 2)}
    b = chs[0]
    n_oh = b["toks"].get("OH", 0)
    if is_sl:
        if n_oh < 1 or n_oh > 2:
            raise Unsupported("sulfonolipid base with %d OH" % n_oh)
        bt = dict(b["toks"])
        bt.pop("OH", None)
        if n_oh == 2:
            bt["OH"] = 1
        fb = chain_fragment("base", dict(C=b["C"], DB=b["DB"], toks=bt, t=(n_oh == 2), pos=b.get("pos")), split)
    else:
        if n_oh < 2 or n_oh > 3:
            raise Unsupported("sphingoid base with %d OH" % n_oh)
        bt = dict(b["toks"])
        bt.pop("OH", None)
        if n_oh == 3:                                        # 植物鞘氨醇：1,3-二醇在模板里，这里只加 4-OH
            bt["OH"] = 1
        fb = chain_fragment("base", dict(C=b["C"], DB=b["DB"], toks=bt, t=(n_oh == 3), pos=b.get("pos")), split)
    ins = "OP(=O)(O)O" + MYO
    head_map = {
        "Cer": "O", "SM": "OP(=O)([O-])OCC[N+](C)(C)C", "SM-lyso": "OP(=O)([O-])OCC[N+](C)(C)C",
        "SPB": "O", "SL": "S(=O)(=O)O", "Cer-Hex": GLC, "Cer-Hex2": HEX2, "Cer-Hex-sulf": "O" + tmpl.GAL3S_B,
        "Cer-phos": "OP(=O)(O)O", "Cer-phos-etn": "OP(=O)(O)OCCN", "SPB-phos": "OP(=O)(O)O",
        "Cer-Ins-phos": ins, "Cer-Hex-Ins-phos": ins[:-1] + "O" + MAN_A, "Cer-Hex-Ins2-phos2": tmpl.MIP2C_HEAD,
    }
    head = tmpl.GSL_HEADS[cf][0] if cf in tmpl.GSL_HEADS else head_map[cf]
    assump.append("Natural configuration at the sphingoid base")
    if cf == "Cer-Hex":
        assump.append("Hexose drawn as β-glucose")
    elif cf == "Cer-Hex2":
        assump.append("Sugars drawn without stereochemistry")
    elif cf == "Cer-Hex-sulf":
        assump.append("Hexose drawn as 3-sulfo-β-galactose (sulfatide)")
    elif cf in ("Cer-Ins-phos", "Cer-Hex-Ins-phos"):
        assump.append("Inositol drawn as myo-inositol, phosphate at C1")
        if cf == "Cer-Hex-Ins-phos":
            assump.append("Hexose drawn as α-mannose on inositol O2 (MIPC)")
    elif cf == "Cer-Hex-Ins2-phos2":
        assump.append("Inositol drawn as myo-inositol; glycan drawn as M(IP)2C")
    elif cf in tmpl.GSL_HEADS:
        assump.append(tmpl.GSL_HEADS[cf][1])
    if not has_acyl:
        return "N[C@@H](C%s)[C@H](O)%s" % (head, fb), assump, split
    fa = chain_fragment("acyl", chs[1], split, oh_pos=[2])
    return "N(%s)[C@@H](C%s)[C@H](O)%s" % (fa, head, fb), assump, split


def _sphingo_oacyl(cf, chs, sm, assump):
    """O-酰基鞘脂：SM-oacyl（3-O-acyl SM）、Cer-Hex-oacyl（6'-O-acyl GlcCer）、Cer-oacyl（1-O-acyl 或 EOS ω-O-acyl）、Cer-oacyl2（4 链）。"""
    n_oacyl = 2 if cf == "Cer-oacyl2" else 1
    n_total = 2 + n_oacyl
    tot_c, tot_db, tot_o = sm.get("C"), sm.get("DB"), sm.get("O", 0)
    if tot_o < 2:
        raise Unsupported("%s needs at least 2 O" % cf)
    split = chs is None
    if split:
        bd = 1 if tot_db >= 1 else 0
        rest = split_sum(tot_c - 18, tot_db - bd, n_total - 1)
        chs = [dict(C=18, DB=bd, toks={"OH": 2}, ether="B")] + [dict(C=c, DB=d, toks={}, ether="") for c, d in rest]
        if tot_o > 2:
            # 多出的氧（如 EOS 的 3 个氧）放在最长的酰基链上
            idx = max(range(1, n_total), key=lambda k: chs[k]["C"])
            chs[idx]["toks"] = {"OH": tot_o - 2}
        assump.append("Sphingoid base assumed d18:%d, remaining chains assigned by length" % bd)
    else:
        if len(chs) != n_total:
            raise Unsupported("%s needs %d chains" % (cf, n_total))
        # 挑碱基：OH>=2 且最像鞘氨醇（C 14..20），否则用 base_score
        def bscore(c):
            return (c["toks"].get("OH", 0) >= 2) * 10 + (14 <= c["C"] <= 20) * 3 + (c["DB"] <= 2) * 2 - c["C"] * 0.01
        ib = max(range(n_total), key=lambda k: bscore(chs[k]))
        b_ch = chs[ib]
        others = [c for k, c in enumerate(chs) if k != ib]
        if b_ch["toks"].get("OH", 0) < 2:
            b_ch["toks"] = dict(b_ch["toks"])
            b_ch["toks"]["OH"] = 2
            assump.append("Sphingoid base drawn as d type (2 OH)")
        if tot_o > _total_o([b_ch] + others):
            longest = max(others, key=lambda c: c["C"])
            longest["toks"] = dict(longest["toks"])
            longest["toks"]["OH"] = longest["toks"].get("OH", 0) + tot_o - _total_o([b_ch] + others)
            assump.append("Untyped O drawn as OH")
        chs = [b_ch] + others
    b = chs[0]
    n_oh = b["toks"].get("OH", 0)
    if n_oh < 2 or n_oh > 3:
        raise Unsupported("sphingoid base with %d OH" % n_oh)
    bt = dict(b["toks"])
    bt.pop("OH", None)
    if n_oh == 3:
        bt["OH"] = 1
    fb = chain_fragment("base", dict(C=b["C"], DB=b["DB"], toks=bt, t=(n_oh == 3), pos=b.get("pos")), split)
    acyls = chs[1:]
    # N-酰基链：若有带 OH 的链且为 Cer-oacyl*（EOS 型）取带 OH 且最长者，否则取最长者作 N-酰基
    eos_cands = [i for i, c in enumerate(acyls) if c["toks"].get("OH", 0) >= 1]
    if cf in ("Cer-oacyl", "Cer-oacyl2") and eos_cands:
        i_n = max(eos_cands, key=lambda k: acyls[k]["C"])
        n_ch = acyls[i_n]
        o_chs = [c for k, c in enumerate(acyls) if k != i_n]
        nt = dict(n_ch["toks"])
        nt["OH"] = nt.get("OH", 0) - 1
        if nt["OH"] <= 0:
            nt.pop("OH")
        oa_f = chain_fragment("acyl", o_chs[0], split)
        drawn = {}
        fa = chain_fragment("acyl", dict(C=n_ch["C"], DB=n_ch["DB"], toks=nt, pos=n_ch.get("pos")), split,
                            fahfa_acyl=oa_f, report=drawn, ester_default="omega")
        head = ("O" + chain_fragment("acyl", o_chs[1], split)) if cf == "Cer-oacyl2" else "O"
        assump.append("Natural configuration at the sphingoid base")
        assump.append("O-acyl ceramide drawn as ω-O-acyl (EOS type); chain assignment assumed")
        return "N(%s)[C@@H](C%s)[C@H](O)%s" % (fa, head, fb), assump, split
    i_n = max(range(len(acyls)), key=lambda k: (acyls[k]["C"], -acyls[k]["DB"]))
    n_ch = acyls[i_n]
    o_chs = [c for k, c in enumerate(acyls) if k != i_n]
    fa = chain_fragment("acyl", n_ch, split, oh_pos=[2])
    fo = [chain_fragment("acyl", c, split) for c in o_chs]
    assump.append("Natural configuration at the sphingoid base")
    if cf == "SM-oacyl":
        assump.append("O-acyl SM drawn as 3-O-acyl; chain assignment assumed")
        return "N(%s)[C@@H](COP(=O)([O-])OCC[N+](C)(C)C)[C@H](O%s)%s" % (fa, fo[0], fb), assump, split
    if cf == "Cer-Hex-oacyl":
        assump.append("Hexose drawn as 6'-O-acyl-β-glucose (AHexCer); chain assignment assumed")
        head = "O" + tmpl.sugar_glc_b(c6="O" + fo[0], r=1)
        return "N(%s)[C@@H](C%s)[C@H](O)%s" % (fa, head, fb), assump, split
    if cf == "Cer-oacyl":
        assump.append("O-acyl ceramide drawn as 1-O-acyl; chain assignment assumed")
        return "N(%s)[C@@H](CO%s)[C@H](O)%s" % (fa, fo[0], fb), assump, split
    assump.append("Di-O-acyl ceramide drawn as 1,3-di-O-acyl; chain assignment assumed")
    return "N(%s)[C@@H](CO%s)[C@H](O%s)%s" % (fa, fo[0], fo[1], fb), assump, split


def _single_chain(cf, chs, sm, assump):
    tot_c, tot_db, tot_o = sm.get("C"), sm.get("DB"), sm.get("O", 0)
    if chs is None:
        toks = {}
        if tot_o:
            toks = {"OH": tot_o}
            assump.append("Untyped O drawn as OH")
        chs, split = [dict(C=tot_c, DB=tot_db, toks=toks, ether="")], True
    else:
        split = False
        if len(chs) != 1:
            raise Unsupported("chain count")
        n_tok = _total_o(chs)
        if tot_o and n_tok < tot_o:
            chs[0]["toks"] = dict(chs[0]["toks"])
            chs[0]["toks"]["OH"] = chs[0]["toks"].get("OH", 0) + tot_o - n_tok
            assump.append("Untyped O drawn as OH")
    c = chs[0]
    if cf == "FOH":
        return "O" + chain_fragment("alkyl", c, split), assump, split
    if cf in tmpl.FA_SCONJ_TAILS:
        drawn = {}
        f = chain_fragment("acyl", c, split, sconj=tmpl.FA_SCONJ_TAILS[cf], report=drawn)
        assump.append("Conjugation site assumed at C%d" % drawn["sconj"])
        return "O" + f, assump, split
    f = chain_fragment("acyl", c, split)
    if cf == "FAL":                                          # 醛基碳要带一个 H（带标记的碳是方括号原子，不会自动补 H）
        return f.replace("[C:%d](=O)" % FLAG_SPLIT, "[CH:%d](=O)" % FLAG_SPLIT, 1) if split else f, assump, split
    if cf == "FA":
        return "O" + f, assump, split
    if cf == "CAR":
        return "O(%s)C(CC(=O)[O-])C[N+](C)(C)C" % f, assump, split
    if cf == "FA-etn":
        return "N(%s)CCO" % f, assump, split
    if cf == "FA-amide":
        return "N" + f, assump, split
    if cf == "CoA":
        return "S(%s)%s" % (f, tmpl.COA_TAIL[1:]), assump, split
    if cf == "AMP":
        return "O(%s)%s" % (f, tmpl.AMP_TAIL[1:]), assump, split
    if cf == "VAE":
        assump.append("Retinyl group drawn as all-trans-retinyl")
        return "O(%s)%s" % (f, tmpl.VAE_TAIL[1:]), assump, split
    if cf in tmpl.FA_AA_CLASSES:
        aa = cf.split("-", 1)[1]
        tail = tmpl.L_AA_TAILS[aa]
        if aa == "Xle":
            assump.append("Xle drawn as L-leucine")
        elif aa == "Lys":
            assump.append("Acylation site assumed at Nα")
        if aa == "Pro":
            return "N1(%s)%s" % (f, tail[2:]), assump, split
        return "N(%s)%s" % (f, tail[1:]), assump, split
    raise NoStructureForClass("class " + cf)


def _fa_oacyl(cf, chs, sm, assump):
    """细菌脂氨基酸（FA-Gly-oacyl / FA-GlySer-oacyl / FA-Orn-oacyl）：N-(3-O-酰基-羟基酰基)-氨基酸。"""
    split = False
    if chs is None:
        chs = [dict(C=c, DB=d, toks={}, ether="") for c, d in split_sum(sm.get("C"), sm.get("DB"), 2)]
        split = True
    if len(chs) != 2:
        raise Unsupported("%s needs 2 chains" % cf)
    hydroxy = [i for i, c in enumerate(chs) if c["toks"].get("OH", 0) >= 1]
    if not hydroxy:
        hydroxy = [max(range(2), key=lambda k: chs[k]["C"])]
        chs[hydroxy[0]]["toks"] = {"OH": 1}
        assump.append("Hydroxy fatty acid assumed to be the longer chain")
    if len(hydroxy) != 1:
        raise Unsupported("%s hydroxy chain unclear" % cf)
    h, a = chs[hydroxy[0]], chs[1 - hydroxy[0]]
    tot_o = sm.get("O", 0)
    if tot_o > _total_o(chs):
        a["toks"] = dict(a["toks"])
        a["toks"]["OH"] = a["toks"].get("OH", 0) + tot_o - _total_o(chs)
        assump.append("Untyped O drawn as OH")
    acyl = chain_fragment("acyl", a, split)
    ht = dict(h["toks"])
    ht["OH"] = ht.get("OH", 0) - 1
    if ht["OH"] <= 0:
        ht.pop("OH")
    drawn = {}
    hf = chain_fragment("acyl", dict(C=h["C"], DB=h["DB"], toks=ht, pos=h.get("pos")), split,
                        fahfa_acyl=acyl, report=drawn, ester_default=3)
    use = h.get("pos")
    if use is None or use.outcome != "used" or len(use.cp.groups) != 1 or ht.get("OH", 0) + ht.get("O", 0) > 0:
        assump.append("Ester position assumed at C%d" % drawn["ester"])
    if cf == "FA-Orn-oacyl":
        assump.append("Acylation site assumed at Nα")
    head = tmpl.FA_OACYL_HEADS[cf]
    return "N(%s)%s" % (hf, head[1:]), assump, split


def _sterol(cf, chs, sm, assump):
    """全部 27 个新增固醇/胆汁酸类：ST、ST-sulf、ST-Hex、22 种 ST-<AA>、ST-Gly-sulf、ST-Tau-sulf、ST-oacyl2。"""
    if cf == "ST-oacyl2":
        return _sterol_estolide(chs, sm, assump)
    if chs is not None and len(chs) != 1:
        raise Unsupported("multi-chain sterol not supported")
    tot_c, tot_db, tot_o = sm.get("C", 0), sm.get("DB", 0), sm.get("O", 0)
    toks = dict(chs[0]["toks"]) if chs else {}
    n_oxo = toks.get("oxo", 0)
    try:
        if cf in tmpl.ST_AA_CLASSES or cf in tmpl.ST_SULF_AA_CLASSES:
            sulf3 = cf in tmpl.ST_SULF_AA_CLASSES
            aa = tmpl.ST_SULF_AA_CLASSES[cf] if sulf3 else cf.split("-", 1)[1]
            smi = tmpl.build_bile_acid_smiles(tot_c, tot_db, tot_o, aa=aa, sulf3=sulf3, n_oxo=n_oxo,
                                              flag_fg=FLAG_FG, flag_db=FLAG_DB)
            note = "Bile acid skeleton (5β-cholanoyl) and ring substituent positions assumed"
            if sulf3:
                note += "; sulfate assumed at C3"
            assump.append(note)
            if aa == "Xle":
                assump.append("Xle drawn as L-leucine")
            elif aa in ("Lys", "Orn"):
                assump.append("Acylation site assumed at Nα")
            return smi, assump, False
        sulf3 = cf == "ST-sulf"
        hex3 = cf == "ST-Hex"
        smi, note = tmpl.build_free_sterol_smiles(tot_c, tot_db, tot_o, sulf3=sulf3, hex3=hex3, n_oxo=n_oxo,
                                                  flag_fg=FLAG_FG, flag_db=FLAG_DB)
        assump.append(note)
        return smi, assump, False
    except ValueError as e:
        raise Unsupported(str(e)) from e


def _sterol_estolide(chs, sm, assump):
    """ST-oacyl2（胆固醇酯内酯 / 三链固醇酯）：胆固醇 3-O-羟基酰基-O-酰基。"""
    tot_c, tot_db, tot_o = sm.get("C", 0), sm.get("DB", 0), sm.get("O", 0)
    if tot_o < 2:
        raise Unsupported("ST-oacyl2 needs at least 2 O")
    split = chs is None
    if split:
        if tot_c < 33 or tot_db < 1:
            raise Unsupported("ST-oacyl2 too small")
        rest = split_sum(tot_c - 27, tot_db - 1, 2)
        chs = [dict(C=27, DB=1, toks={"OH": 1}, ether=""),
               dict(C=rest[1][0], DB=rest[1][1], toks={"OH": 1}, ether=""),
               dict(C=rest[0][0], DB=rest[0][1], toks={}, ether="")]
        assump.append("Sterol assumed cholesterol, remaining chains split by default rule")
    if len(chs) != 3:
        raise Unsupported("ST-oacyl2 needs 3 chains")
    cands = [c for c in chs if (c["C"], c["DB"]) in STEROL_SIDE]
    if not cands:
        raise Unsupported("ST-oacyl2 sterol part is not a C27-C29 sterol")
    st = next((c for c in cands if (c["C"], c["DB"]) == (27, 1)), cands[0])
    acyls = [c for c in chs if c is not st]
    hydroxy = [i for i, c in enumerate(acyls) if c["toks"].get("OH", 0) >= 1]
    if not hydroxy:
        hydroxy = [max(range(2), key=lambda k: acyls[k]["C"])]
        acyls[hydroxy[0]]["toks"] = dict(acyls[hydroxy[0]]["toks"])
        acyls[hydroxy[0]]["toks"]["OH"] = 1
        assump.append("Hydroxy fatty acid assumed to be the longer acyl chain")
    h, a = acyls[hydroxy[0]], acyls[1 - hydroxy[0]]
    if tot_o > 1 + _total_o(acyls):
        a["toks"] = dict(a["toks"])
        a["toks"]["OH"] = a["toks"].get("OH", 0) + tot_o - 1 - _total_o(acyls)
        assump.append("Untyped O drawn as OH")
    fa = chain_fragment("acyl", a, split)
    ht = dict(h["toks"])
    ht["OH"] = ht.get("OH", 0) - 1
    if ht["OH"] <= 0:
        ht.pop("OH")
    drawn = {}
    hf = chain_fragment("acyl", dict(C=h["C"], DB=h["DB"], toks=ht, pos=h.get("pos")), split, fahfa_acyl=fa, report=drawn)
    assump.append("Sterol skeleton from the carbon count (cholest-5-en-3-ol type)")
    assump.append("Ester position assumed at C%d" % drawn["ester"])
    return STEROL_CORE % (hf, STEROL_SIDE[(st["C"], st["DB"])]), assump, split


def _coq(sm, assump):
    """辅酶 Q（CoQ1–CoQ13）。"""
    try:
        return tmpl.build_coq(sm), assump, False
    except ValueError as e:
        raise Unsupported(str(e)) from e


# 侧链（按固醇的碳数、双键数）：27:1 胆固醇、27:2 去氢胆固醇、28:1 菜油甾醇、28:2（22E，C24 构型不定）、29:1 谷甾醇、29:2 豆甾醇；母核是胆甾-5-烯-3β-醇
STEROL_SIDE = {(27, 1): "[C@H](C)CCCC(C)C", (27, 2): "[C@H](C)CCC=C(C)C", (28, 1): "[C@H](C)CC[C@@H](C)C(C)C",
               (28, 2): "[C@H](C)/C=C/C(C)C(C)C", (29, 1): "[C@H](C)CC[C@@H](CC)C(C)C", (29, 2): "[C@H](C)/C=C/[C@@H](CC)C(C)C"}
STEROL_CORE = "O(%s)[C@H]1CC[C@@]2(C)C(=CC[C@H]3[C@@H]4CC[C@H](%s)[C@@]4(C)CC[C@@H]32)C1"        # 与 PubChem 的胆固醇逐个手性中心一致（tests 核对）


def _sterol_ester(chs, sm, assump):
    split = False
    if chs is None:
        chs = [dict(C=27, DB=1, toks={"OH": 1}, ether=""), dict(C=sm.get("C") - 27, DB=sm.get("DB") - 1, toks={}, ether="")]
        split = True
        assump.append("Sterol assumed cholesterol, the rest as acyl chain")
    if len(chs) != 2:
        raise Unsupported("sterol ester needs 2 chains")
    cands = [c for c in chs if 27 <= c["C"] <= 29 and 1 <= c["DB"] <= 2 and c["toks"].get("OH", 1) == 1 and not set(c["toks"]) - {"OH"}]
    if not cands:
        raise Unsupported("sterol part is not a C27-C29 sterol with one OH")
    # 两条链都像固醇（CE 28:2 = 28:2 酰基 + 胆固醇）：带 OH 的那条是固醇，再看 27:1（胆固醇），都不是取第一条
    with_oh = [c for c in cands if c["toks"].get("OH")]
    pool = with_oh if len(with_oh) == 1 else cands
    st = next((c for c in pool if (c["C"], c["DB"]) == (27, 1)), pool[0])
    acyl = [c for c in chs if c is not st][0]
    tot_o = sm.get("O", 0)
    if tot_o > 1 + _total_o([acyl]):                         # 固醇的 OH 是类隐含的 1 个氧；再多的未分型氧 -> 酰基链上的 OH
        acyl["toks"] = dict(acyl["toks"])
        acyl["toks"]["OH"] = acyl["toks"].get("OH", 0) + tot_o - 1 - _total_o([acyl])
        assump.append("Untyped O drawn as OH")
    f = chain_fragment("acyl", acyl, split)
    side = STEROL_SIDE[(st["C"], st["DB"])]
    smi = STEROL_CORE % (f, side)
    assump.append("Sterol skeleton from the carbon count (cholest-5-en-3-ol type)")
    return smi, assump, split


def _fahfa(chs, sm, assump):
    split = False
    if chs is None:
        chs = [dict(C=c, DB=d, toks={}, ether="") for c, d in split_sum(sm.get("C"), sm.get("DB"), 2)]
        split = True
    if len(chs) != 2:
        raise Unsupported("FAHFA needs 2 chains")
    hydroxy = [i for i, c in enumerate(chs) if c["toks"].get("OH", 0) >= 1]
    if not hydroxy:
        hydroxy = [max(range(2), key=lambda k: chs[k]["C"])]
        chs[hydroxy[0]]["toks"] = {"OH": 1}
        assump.append("Hydroxy fatty acid assumed to be the longer chain")
    if len(hydroxy) != 1:
        raise Unsupported("FAHFA hydroxy chain unclear")
    h, a = chs[hydroxy[0]], chs[1 - hydroxy[0]]
    tot_o = sm.get("O", 0)
    if tot_o > _total_o(chs):                                # 未分型的氧 -> 酰基链上的 OH（羟基脂肪酸链上的 OH 已经是酯的那个氧）
        a["toks"] = dict(a["toks"])
        a["toks"]["OH"] = a["toks"].get("OH", 0) + tot_o - _total_o(chs)
        assump.append("Untyped O drawn as OH")
    acyl = chain_fragment("acyl", a, split)
    ht = dict(h["toks"])
    ht["OH"] = ht.get("OH", 0) - 1
    if ht["OH"] <= 0:
        ht.pop("OH")
    drawn = {}
    hf = chain_fragment("acyl", dict(C=h["C"], DB=h["DB"], toks=ht, pos=h.get("pos")), split, fahfa_acyl=acyl, report=drawn)
    use = h.get("pos")
    # 酯位是假设的（名字没写 OH 位置；写了几个，酯放在第一个上；或写了一个、链上还有没写位置的 OH / 画成 OH 的未分型氧）时说一声，
    # 说的是实际画的那个碳（同名字版 CXSMILES 的 ester_position）
    if use is None or use.outcome != "used" or len(use.cp.groups) != 1 or ht.get("OH", 0) + ht.get("O", 0) > 0:
        assump = assump + ["Ester position assumed at C%d" % drawn["ester"]]
    return "O" + hf, assump, split


POSITIONS_NOT_USED = "Positions given in the name are not used"      # 名字写了位置、但一条链也读不出来（极少见）
POSITIONS_NOT_USED_FOR = "Positions in the name not used for "        # + 那几条链的原文：位置超出链长、个数对不上、这条链不按链画……
GEOMETRY_Z = "C=C geometry assumed Z where the name gives none"
GEOMETRY_ANY = "C=C geometry assumed where the name gives none"       # 有鞘氨醇碱基 C4=C5 按天然的 E 补
POSITION_NOTES = (POSITIONS_NOT_USED, POSITIONS_NOT_USED_FOR, "C=C geometry assumed")             # 这几句排在假设列表最前


def _attach_positions(r, raw, chs):
    """读名字里写的位置，挂到对应的链上（ch["pos"] = PositionUse）。返回每条书写链的 PositionUse；名字读不出链时为 None。"""
    cps = positions.parse(raw) if raw else None
    if cps is None:
        return None
    uses = [PositionUse(cp) for cp in cps]
    if chs:
        for c, cp in zip(chs, positions.match(r, cps, sn_order=bool(raw) and name_sn_order(raw) is not None)):
            if cp is not None:
                c["pos"] = uses[cp.index]
    return uses


def _position_notes(uses, raw):
    """名字里写的位置用上没有：没用上的链说一声；只写了位置、没写构型的 C=C 说按什么画的。"""
    if uses is None:
        return [POSITIONS_NOT_USED] if raw and _POSITION_RE.search(str(raw)) else []
    notes = []
    unused = [u.cp.text for u in uses if u.cp.has_positions and u.outcome != "used"]
    if unused:
        notes.append(POSITIONS_NOT_USED_FOR + ", ".join(dict.fromkeys(unused)))
    geometry = {g for u in uses if u.outcome == "used" for g in u.geometry.values()}
    if geometry:
        notes.append(GEOMETRY_Z if geometry == {"Z"} else GEOMETRY_ANY)
    return notes


def build(r, raw=None):
    """normalize 结果 -> (带标记的 SMILES, 假设列表, 是否用了默认拆分)。raw 是用户输入的原文：看名字有没有用 / 给 sn 顺序，
    读名字里写的 C=C 和官能团位置（normalize 不保留它们）。位置的说明排在假设列表最前。"""
    if r["status"] != "ok":
        raise Unsupported("name not parsed")
    chs = chains_of(r) if r["level"] >= 2 else None
    chs = chs or None
    uses = _attach_positions(r, raw, chs)
    smi, assump, split = _build(r, raw, chs)
    return smi, _position_notes(uses, raw) + assump, split


_SPHINGO_DRAWN = frozenset({
    "Cer", "SM", "SM-lyso", "SPB", "SL", "Cer-Hex", "Cer-Hex2", "Cer-Hex-sulf", "Cer-phos", "Cer-phos-etn",
    "Cer-Ins-phos", "Cer-Hex-Ins-phos", "Cer-Hex-Ins2-phos2", "SPB-phos",
}) | frozenset(tmpl.GSL_HEADS)
_SPHINGO_OACYL = frozenset({"SM-oacyl", "Cer-oacyl", "Cer-oacyl2", "Cer-Hex-oacyl"})
_SINGLE_CHAIN_CLASSES = frozenset({"FA", "FOH", "CAR", "FA-etn", "FA-amide", "FAL", "CoA", "AMP", "VAE"}) | tmpl.FA_AA_CLASSES | frozenset(tmpl.FA_SCONJ_TAILS)


def _build(r, raw, chs):
    cf = r["class_full"]
    base = cf.split("-")[0]
    mods = set(cf.split("-")[1:])
    sm = r["meta"].get("sum") or {}
    assump = []
    if cf == "CPA":
        return _cpa(chs, sm, assump)
    if cf == "PE-nacyl-lyso2":
        return _pe_nacyl_lyso2(chs, sm, assump)
    if cf in ("DG-HexA-oacyl", "PI-Hex2-oacyl", "PI-Hex2-oacyl2"):
        return _oacyl_sugar_gl(cf, chs, sm, assump)
    if cf in ("TG-oacyl", "TG-oacyl2"):
        return _tg_oacyl(cf, chs, sm, assump, raw)
    if cf in ("CDP-DAG", "As-PL"):
        return _glycerolipid(cf, cf, set(), chs, sm, assump, r["meta"].get("ether_linkage", ""), raw, False)
    if base in PL_HEAD or base in ("DG", "TG", "MG") or base in BETAINE:
        p_named = "p_landing_ambiguous" in r["flags"] and not {"sum_only", "pair_sum"} & set(r["flags"])
        return _glycerolipid(cf, base, mods, chs, sm, assump, r["meta"].get("ether_linkage", ""), raw, p_named)
    if cf in ("CL", "CL-lyso", "CL-lyso2"):
        return _cardiolipin(chs, sm, assump, raw, lyso={"CL": 0, "CL-lyso": 1, "CL-lyso2": 2}[cf])
    if cf in ("BMP", "BMP-oacyl"):
        return _bmp(chs, sm, assump, oacyl=cf == "BMP-oacyl")
    if cf in _SPHINGO_OACYL:
        return _sphingo_oacyl(cf, chs, sm, assump)
    if cf in _SPHINGO_DRAWN:
        return _sphingolipid(cf, chs, sm, assump)
    if cf in _SINGLE_CHAIN_CLASSES:
        return _single_chain(cf, chs, sm, assump)
    if cf in tmpl.FA_OACYL_HEADS:
        return _fa_oacyl(cf, chs, sm, assump)
    if cf == "WE":
        return _wax_ester(chs, sm, assump)
    if cf == "WD":
        return _wax_diester(chs, sm, assump)
    if cf == "ST-oacyl":
        return _sterol_ester(chs, sm, assump)
    if cf == "ST" or cf.startswith("ST-"):
        return _sterol(cf, chs, sm, assump)
    if cf == "FAHFA":
        return _fahfa(chs, sm, assump)
    if cf == "CoQ":
        return _coq(sm, assump)
    raise NoStructureForClass("class " + cf)


# ------------------------------------------------------------------ 分子式核对
# 类常数：C=0、DB=0、O=0 的"空"类的元素个数 (C, H, N, O, P, S)。标签 (C, DB, O) 加上去：C += C，H += 2C - 2DB，O += O（每个 ;O 恰好加一个氧）。
# 数值由 LIPID+ 参考表按类拟合得到（每类 100 多到 600 个已知结构，拟合残差为 0），不是从本模块的画法推出来的；醚键和溶血各让 H +2、O -1。
CLASS_CONST = {
    "PC": (8, 16, 1, 8, 1, 0), "PE": (5, 10, 1, 8, 1, 0), "PS": (6, 10, 1, 10, 1, 0), "PG": (6, 11, 0, 10, 1, 0), "PI": (9, 15, 0, 13, 1, 0), "PA": (3, 5, 0, 8, 1, 0),
    "MG": (3, 6, 0, 4, 0, 0), "DG": (3, 4, 0, 5, 0, 0), "TG": (3, 2, 0, 6, 0, 0), "CL": (9, 14, 0, 17, 2, 0),
    "Cer": (0, 1, 1, 1, 0, 0), "SM": (5, 13, 2, 4, 1, 0), "SPB": (0, 3, 1, 0, 0, 0), "Cer-Hex": (6, 11, 1, 6, 0, 0), "Cer-Hex2": (12, 21, 1, 11, 0, 0),
    "FA": (0, 0, 0, 2, 0, 0), "FOH": (0, 2, 0, 1, 0, 0), "CAR": (7, 13, 1, 4, 0, 0), "FA-etn": (2, 5, 1, 2, 0, 0), "FA-amide": (0, 1, 1, 1, 0, 0),
    "ST-oacyl": (0, -8, 0, 1, 0, 0), "FAHFA": (0, -2, 0, 3, 0, 0),
    # 以下是后加的类，常数由已有类加上头基的分子式差得到（见下），并和 class_info 的 "class-intrinsic O" 以及 LIPID MAPS 的分子式逐个对过（tests）：
    # 糖甘油脂 = DG / MG + 糖残基（己糖 C6H10O5、二己糖 C12H20O10、己糖醛酸 C6H8O6、磺基奎诺糖 C6H10O7S）
    "DG-Hex": (9, 14, 0, 10, 0, 0), "DG-Hex2": (15, 24, 0, 15, 0, 0), "DG-HexA": (9, 12, 0, 11, 0, 0), "DG-sq": (9, 14, 0, 12, 0, 1),
    "MG-Hex": (9, 16, 0, 9, 0, 0), "MG-Hex2": (15, 26, 0, 14, 0, 0), "MG-sq": (9, 16, 0, 11, 0, 1),
    # 甜菜碱 = DG + C7H14NO2（DGTS、DGTA）或 C7H14NO3（DGCC）头基 - H
    "DGTS": (10, 17, 1, 7, 0, 0), "DGTA": (10, 17, 1, 7, 0, 0), "DGCC": (10, 17, 1, 8, 0, 0),
    # PE + CH2 / 2 CH2；PA + C2H4 / CH2；NAPE = PE + 酰基 - H；PIP = PI + HPO3（每个磷酸）；BMP 是 PG 的同分异构体
    "PE-me": (6, 12, 1, 8, 1, 0), "PE-me2": (7, 14, 1, 8, 1, 0), "PA-OEt": (5, 9, 0, 8, 1, 0), "PA-OMe": (4, 7, 0, 8, 1, 0),
    "PE-nacyl": (5, 8, 1, 9, 1, 0), "PI-phos": (9, 16, 0, 16, 2, 0), "PI-phos2": (9, 17, 0, 19, 3, 0), "PI-phos3": (9, 18, 0, 22, 4, 0),
    "BMP": (6, 11, 0, 10, 1, 0),
    # CerP = Cer + HPO3；PE-Cer = Cer + C2H6NO3P；IPC = CerP + 肌醇 - H2O；MIPC = IPC + 己糖残基；S1P = SPB + HPO3
    "Cer-phos": (0, 2, 1, 4, 1, 0), "Cer-phos-etn": (2, 7, 2, 4, 1, 0), "Cer-Ins-phos": (6, 12, 1, 9, 1, 0), "Cer-Hex-Ins-phos": (12, 22, 1, 14, 1, 0),
    "SPB-phos": (0, 4, 1, 3, 1, 0),
    "WE": (0, 0, 0, 2, 0, 0), "FAL": (0, 0, 0, 1, 0, 0),             # 蜡酯 = 酸 + 醇 - H2O（两条链的 C、DB 相加，和 FA 同常数）；醛的 O 在头里
    **tmpl.EXTRA_CLASS_CONST,
}
_ELEMENTS = "CHNOPS"
LYSO_BASES = set(PL_HEAD) | {"CL", "DGTS", "DGCC", "SM"}         # 有 lyso 形式的类（MG 本身就是单链，DG / TG 没有 lyso）


def expected_elements(r):
    """normalize 结果 -> 按 LIPID+ 总量算出的元素个数 {C, H, N, O, P, S[, As]}；类没有常数时为 None。"""
    cf = r["class_full"]
    parts = cf.split("-")
    base = parts[0]
    sm = r["meta"].get("sum") or {}
    if not {"C", "DB"} <= set(sm):
        return None
    rest = [m for m in parts[1:] if m in ("ether", "lyso")]            # ether、lyso 各 H +2、O -1
    key = "-".join(m for m in parts if m not in ("ether", "lyso"))
    if key not in CLASS_CONST:
        return None
    if ("ether" in rest and not (base in PL_HEAD or base in ("MG", "DG", "TG"))) or ("lyso" in rest and base not in LYSO_BASES):
        return None
    const = CLASS_CONST[key]
    c0, h0, n0, o0, p0, s0 = const[:6]
    for _ in rest:
        h0, o0 = h0 + 2, o0 - 1
    C, DB, O = sm["C"], sm["DB"], sm.get("O", 0)
    out = dict(zip(_ELEMENTS, (c0 + C, h0 + 2 * C - 2 * DB, n0, o0 + O, p0, s0)))
    if len(const) == 7:
        out["As"] = const[6]
    return out


def drawn_elements(mol):
    """分子里的元素个数（含氢；非 CHNOPS 的元素也会出现，核对时就会对不上）。"""
    out = dict.fromkeys(_ELEMENTS, 0)
    for a in mol.GetAtoms():
        out[a.GetSymbol()] = out.get(a.GetSymbol(), 0) + 1
        out["H"] += a.GetTotalNumHs()
    return out


def illustrate(name_or_result, raw=None):
    """名字（或 normalize 的结果）-> Illustration；画不了抛 Unsupported / NoStructureForClass。raw：用户输入的原文（给 normalize 结果时才需要）。"""
    if isinstance(name_or_result, dict):
        r = name_or_result
    else:
        r, raw = normalize(name_or_result), raw or name_or_result
    if "branch_dropped" in r["flags"]:                       # 模板只有直链：带支链的名字不画，免得悄悄画成直链（分子式核对也会因此对得上，拦不住）
        raise BranchedChain("methyl-branched chain")
    smiles, assump, _ = build(r, raw)
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise Unsupported("RDKit rejected the generated SMILES")
    flags = {FLAG_DB: [], FLAG_FG: [], FLAG_SPLIT: []}
    sn_atoms = []
    for a in mol.GetAtoms():
        m = a.GetAtomMapNum()
        if m:
            if m & FLAG_SN:
                sn_atoms.append((a.GetIdx(), SN_LABELS[(m >> SN_SHIFT) - 1]))
            for bit in flags:
                if m & bit:
                    flags[bit].append(a.GetIdx())
            a.SetAtomMapNum(0)
    Chem.SanitizeMol(mol)
    want = expected_elements(r)                              # 出图前的核对：画出来的元素个数必须等于名字（LIPID+ 总量）说的
    if want is None or drawn_elements(mol) != want:
        raise Unsupported("the drawn formula does not match the name")
    assumptions = list(assump)                               # C=C、拆分的链在图下有色标，不在这里重复
    if flags[FLAG_FG]:                                       # 排在名字位置的说明之后
        assumptions.insert(sum(1 for a in assumptions if a.startswith(POSITION_NOTES)), "Group positions assumed")
    return Illustration(mol=mol, smiles=Chem.MolToSmiles(mol), formula=CalcMolFormula(mol), db_atoms=flags[FLAG_DB], fg_atoms=flags[FLAG_FG],
                        split_atoms=flags[FLAG_SPLIT], assumptions=_ordered(assumptions), level=r["level"], cls=r["class_full"],
                        sn_atoms=sn_atoms, sn_assumed=any(a.startswith(SN_ASSUMED_TEXTS) for a in assumptions))


def _ordered(items):
    """去重，保持顺序。"""
    return list(dict.fromkeys(items))


# 名字读不出链时（positions.parse 为 None），只能用这个粗略的式子看有没有写位置
_POSITION_RE = re.compile(r"\d:\d+\(\d+[EZ]?(?:,\d+[EZ]?)*\)|;\(?\d+(?:OH|OOH|Ep|oxo|COOH)\b")


def positions_in_name(raw):
    """名字里有没有写 C=C 位置（18:1(9Z)）或官能团位置（;12OH、;(2OH)、(12OH)）。"""
    cps = positions.parse(raw)
    return positions.has_positions(cps) if cps is not None else bool(_POSITION_RE.search(str(raw)))
