"""脂质名字 -> 两种 CXSMILES（Lipid Short Name 页的 "Structure as CXSMILES"）。

  Illustrative   画出来的示意结构本身（Illustration.smiles）：普通 SMILES（也是没有 |...| 块的合法 CXSMILES），名字没给的部分按默认补。
  From the name  只写名字给了的；没给的部分按 LipidOracle（Zamboni 组，ETH Zurich，https://zamboni-lab.github.io/lipidoracle/nomenclature.html）
                 的写法标成"未定"：
      C=C 构型没给      不写构型的 C=C（标准写法）
      C=C 位置没给      Sg:n 柔性片段（标准写法）+ | 后面每条链一个 constrain(a+b+c=n)（LipidOracle 扩展）
      官能团位置没给    m: 位置变化键（标准写法）：一个 * 组分（*O 羟基、*=O 酮基、*OO 过氧羟基、*OC(=O)… FAHFA 的酯），
                        * 只有一根键，m: 列出能带这个基团的链碳
      sn 位置没给       在一个代表性排列上（和示意结构同一个排列，两版好对照），链挂的氧和能挂链的游离 OH 氧上标 $sn1$ $sn2$ ……（标准写法），
                        | 后面写 swappable(sn1,sn2)（LipidOracle 扩展）；这时甘油 C2 不写构型。没什么可标时（见下）排列是定的，C2 照示意结构
      只有总量（PC 34:1） 不写：链的拆法没给
  完全确定的结构没有 |...| 块。

C=C 位置没给的链（照 CDK cdk-cxsmiles 里 Liebisch 写法的做法，不照 LipidOracle 文档的 FA 20:4 例子：那个例子把重复单元放在 sp2 碳上，化学上不成立）：
k 个位置未定的 C=C 写成 固定原子（头原子、k 个不写构型的 C=C 的 2k 个 sp2 碳、末端 CH3）+ k+1 段，每段是一个 sp3 CH2 原子，带自己的 Sg：
    FA 20:4    OC(=O)[a]C=C[b]C=C[c]C=C[d]C=C[e]C    constrain(a+b+c+d+e=10)    20 C = C1 + 8 个 sp2 + CH3 + 10 个段内 CH2
段长可以是 0（这一段的原子去掉，两边直接相连：C=C 挨着羰基，或两个 C=C 共轭），所以所有不累积的 C=C 位置都在里面；
末端 CH3 是固定的，末端 C=C（=CH2）不在里面（天然脂质几乎没有）。段的起点：酰基 C2，醚链 C1（O- 链的 C=C 可以在 C1，即乙烯基醚），
P- 链在乙烯基 C1=C2（P- 规定的 1Z）之后，鞘氨醇碱基 C4（C1–C3 是模板）。段标签 a、b、c……按在字符串里出现的先后取，全分子唯一，z 之后是 aa、ab……
官能团位置没给时，m: 的候选是这条链上没被占的 sp3 碳（有段的链就是各段的原子和末端 CH3）；酮基只放在 CH2 上（不含末端 CH3）。
m: 不能表示"两个基团不在同一个碳上"：同一条链上两个位置未定的基团，展开时也可能落在同一个碳上。
醚链有段时，段从 C1 起，所以位置未定的 OH 的候选也含 C1 所在的那段（比示意结构的 C2 起宽一点，不会多写）。
名字给了 C=C 位置的链：没给构型的 C=C 夹在两个给了构型的共轭 C=C 之间时（18:3(9Z,11,13Z)），SMILES 写不出"中间那个不定"，不写（positions）。
P- 链挤满 C=C、示意结构的默认位置排到了末端碳（P-17:5），或乙烯基的 C=C 被 oxo / 环氧占掉（P-20:0;oxo，名字自相矛盾）时，也不写（no_structure）。

sn 位置：甘油上能挂链的位置（二酰甘油磷脂 sn1 sn2；DG、TG、MG sn1–sn3（游离 OH 也标）；带糖或甜菜碱头的 sn1 sn2；CL sn1 sn2 sn1' sn2'）
里，醚链（O- / P-）按约定在 sn-1，不参与交换；其余位置上的取代基（链或 H）不全相同时才标（有段的链连同 constrain 的总数比：18:1 和 20:1
写出来的原子一样；位置未定的基团是单独的 * 组分，连同链上有哪几个这样的基团比：18:1;OH 和 18:1 不同，两条 18:1;OH 相同）。
CL 的 swappable 覆盖四个位置，比实际（两个甘油互换不算新分子）宽，可以接受。
甘油 C2：甘油磷脂 / 甘油脂的类名本身就是天然 sn-甘油，名字用 _ 时没给的只是链的排列。所以只有标了 $snN$ 的时候 C2 不写构型；
名字用 / 给了 sn 顺序（示意结构按它画了），或者没什么可标（能交换的位置上东西全相同：PC 16:0_16:0、TG 16:0_16:0_16:0；醚链定在 sn-1 后
只剩一个位置：LPE-O 18:1(9Z)、PC O-16:0_18:1(9Z)）时，C2 照示意结构写天然构型，别的都给了时和示意结构一字不差。
sn-1、sn-3 两边一样、C2 不是立体中心时（TG 16:0/16:0/16:0）不写构型，和示意结构一致；两边在某个展开里能不一样（段、没给构型的 C=C：
TG 18:1/16:0/20:1、TG 18:1(9)/16:0/18:1(9)）时留着。两边写出来一样时 RDKit 读这个字符串会去掉 C2 的构型（CDK 不会），展开后两边不一样就又是立体中心。
两边只靠位置未定的基团（m:）落在哪边才能不一样时（TG 16:0;OH/18:0/16:0;OH、TG 16:0;OH_16:0;OH_16:0;OH）不写：两边的 * 落点互换正好是
C2 的镜像，带不带构型是同一组分子。两边的基团不一样时（TG 16:0;OH/18:0/16:0;OOH）照留。
CL 名字里 / 的顺序：两个甘油各两条链（1、2 一个甘油，3、4 另一个）大家都这么读，同一个甘油上哪条在 sn-1 约定不明（示意结构把第 4 条画在 sn-1'）：
每个甘油上的两条链（连同写的位置）一样时照写，否则不写（sn_positions）。

醚只写在类名里（PE-O 18:0/18:0、PE-P 18:0_18:0、TG-O ……）时，哪条是醚链：能当醚链的几条链（连同写的位置）全一样（换不换是同一个分子），
或者名字用 / 给了顺序、第一条就是醚链（positions._ether_roles，示意结构也这样画在 sn-1），照写；否则是示意结构挑的（chain_role）。
这几条链只差写的位置、又没用 / 定下来（PE-O 18:1(11Z)_18:1(9Z)）时，示意结构不用这些位置（"Positions in the name not used for …"），
画出来是同一种链，没挑醚链：原因码跟示意结构一致，是 positions。
FAHFA 用 _ 写、没说哪条是羟基链时同理：两条书写链一样（FAHFA 16:0_16:0）照写，不一样是示意结构挑的（chain_role）。
两版说的一致：示意结构说 sn 位置是假设的（或名字里的顺序没用上），名字版就标 $snN$ 或不写（sn_positions）；说链的角色是假设的，名字版就不写（chain_role），
反过来也一样。

写不出来的（名字只给了总量、氧没分型、哪条链是醚链 / 碱基 / N-酰基 / 酸或醇是猜的、头基没给全或模板画的不是名字给的糖、位置写了却用不上、
FAHFA 没说哪个 OH 带酯、支链……）
不给字符串，只给一个原因码（texts.CX_REASON_TEXT）：宁可不给，也不写名字没给的东西。

做法：本模块不另写模板，借 structure.build 的整套拼装（类模板、sn 顺序、默认位置），设 structure.CHAIN_WRITER 让每条链由 _Writer 写成上面的形式，
特殊原子打 atom map 标记；RDKit 读进来、去掉（标了 sn 时的）甘油 C2 和鞘氨醇 C2 / C3 的构型和不是立体中心的原子上的构型，写成 SMILES
（有 * 组分、RDKit 写的时候去掉了要留的甘油 C2 构型时，每个组分单独写），按 _smilesAtomOutputOrder 把标记换成输出序号，
再手写 |...| 块（$...$、m:、Sg:）和后面的 constrain / swappable（RDKit 2024.09 写 CXSMILES 时会丢掉 m: 和标题，不能靠它）。

对外接口
--------
``from_name(r, raw, ill=None) -> NameCx``          不会抛异常（程序错误记日志，原因码 no_structure）；runner 用它
``build_from_name(r, raw, ill=None) -> NameCx``    同上，但程序错误照样抛出（测试用）
NameCx.text 是字符串或 None；None 时 NameCx.reason 是 texts.CX_REASON_TEXT 的码。runs / picks / labels 是"展开回示意结构"的那组选择（测试用）。
"""
import logging
from dataclasses import dataclass, field

from rdkit import Chem

from mzdesk.lipid import positions, structure as ls

log = logging.getLogger("mzdesk.api")

ILLUSTRATIVE, FROM_NAME = "Illustrative", "From the name"
MARK0 = 1000                     # 本模块的原子标记从这里起；示意结构模板里的 sn 标记（FLAG_SN）都小于它


class NotWritable(Exception):
    """这个名字的名字版写不出来；code 是 texts.CX_REASON_TEXT 的码。"""

    def __init__(self, code):
        super().__init__(code)
        self.code = code


@dataclass
class NameCx:
    text: str = None
    reason: str = None
    # 展开回普通分子、正好是示意结构的那组选择（测试用）。序号都是 text 里的原子序号
    runs: dict = field(default_factory=dict)          # 段标签 -> 段长
    picks: dict = field(default_factory=dict)         # * 原子 -> (候选原子, 第几个)：候选是段原子时，段展开成 n 个 CH2，从段原子在 text 里先出现的那个邻居数起（0 起）
    labels: dict = field(default_factory=dict)        # 原子 -> "sn1" 之类
    constrains: list = field(default_factory=list)    # [([段标签], 总数), ...]
    swappable: list = field(default_factory=list)     # ["sn1", "sn2", ...]


# ------------------------------------------------------------------ 一条链
_RUN_START = {"acyl": 2, "alkyl": 1, "vinyl": 3, "base": 4}         # 段从哪个碳起（见模块说明）
_OH_START = {"acyl": 2, "alkyl": 2, "vinyl": 3, "base": 4}          # 位置未定的基团从哪个碳起（同 structure._given_positions 的 OH 范围）
_TAIL = {"OH": "O", "oxo": "=O", "OOH": "OO"}                       # * 组分：* 后面接什么


class _Writer:
    """structure.CHAIN_WRITER：每条链的片段由 fragment() 写；记下段、m: 组和 * 组分（拼在整个 SMILES 后面）。"""

    def __init__(self):
        self.last = MARK0
        self.runs = []          # [(标记, 默认段长)]
        self.chains = []        # [([段标记], 段长总数)]
        self.groups = []        # [(* 的标记, [候选标记], 默认 (候选标记, 段内第几个))]
        self.components = []    # * 组分的 SMILES
        self.tails = {}         # * 的标记 -> * 后面接的（"O"、"=O"、"OO"、FAHFA 的 "OC(=O)…"）
        self.bare = []          # 名字没给构型的 C=C（名字给了位置的链上）：其中一个 sp2 碳的标记

    def mark(self):
        self.last += 1
        return self.last

    def fragment(self, kind, C, dbs, subs, given, given_db, fixed):
        """structure._place 放好的一条链 -> 名字版片段。dbs / subs 是放好的位置（名字给的 + 默认补的）；given_db / fixed 是名字给了位置的 C=C / 基团。"""
        if kind == "vinyl" and 1 not in dbs:                 # P- 链的 C=C 被 oxo 占了（P-20:0;oxo，名字自相矛盾）：示意结构画成没有乙烯基，这里不写
            raise NotWritable("no_structure")
        open_db = sorted(p for p in dbs if p not in given_db and not (kind == "vinyl" and p == 1))
        open_groups = {p: g for p, g in subs.items() if p not in fixed}
        if any(g in ("Ep", "COOH") or (isinstance(g, tuple) and g[0] == "SC") for g in open_groups.values()):
            raise NotWritable("group_open")
        if open_db:
            if fixed:
                raise NotWritable("group_on_open_chain")
            return self._runs(kind, C, dbs, open_db, open_groups)
        # FAHFA 的羟基链：酯写在名字给的 OH 位置上（structure._place 取第一个），但这条链上还有别的 OH（名字写了几个 OH 位置，
        # 或写了一个、另一个没写）时，名字没说哪个 OH 带酯：不写（写哪个都比名字多）
        if any(isinstance(subs[p], tuple) for p in fixed) and any(g == "OH" for g in subs.values()):
            raise NotWritable("ester_position")
        filled = dict(given[2]) if given is not None else {}         # 名字只给了位置、构型是画图时补的
        geometry = {p: z for p, z in dbs.items() if p not in filled}
        return self._explicit(kind, C, dbs, geometry, subs, fixed, open_groups)

    def _group(self, group, cands, default):
        if not cands:                                        # 链上没有空着的 sp3 碳
            raise NotWritable("no_structure")
        if default[0] not in cands:
            raise RuntimeError("the drawn position of a group is not among its candidates")
        d = self.mark()
        tail = _TAIL[group] if isinstance(group, str) else "O" + group[1]       # ("OX", 酰基片段)：FAHFA 的酯
        self.components.append("[*:%d]%s" % (d, tail))
        self.groups.append((d, cands, default))
        self.tails[d] = tail

    def _explicit(self, kind, C, dbs, geometry, subs, fixed, open_groups):
        """C=C 位置都给了（或没有 C=C）：逐个碳写。构型只写名字给了的（P- 的乙烯基是 1Z）；名字给了位置的 OH / 酯写在原位，其余基团是 * 组分。"""
        start = {"acyl": 2, "alkyl": 1, "vinyl": 1, "base": 4}[kind]
        bonds = {p: "=" for p in dbs}
        for p in sorted(dbs):                                # 同 structure.build_fragment（名字给了位置的链）：共轭的两个 C=C 共用中间单键的方向
            z = geometry.get(p)
            if z is None or (kind == "acyl" and p == 1) or not (p - 1 >= start - 1 and p + 2 <= C):
                continue
            left = bonds.setdefault(p - 1, "/")
            bonds[p + 1] = left if z == "E" else ("\\" if left == "/" else "/")
        on_cc = set(dbs) | {p + 1 for p in dbs}
        free = [i for i in range(_OH_START[kind], C + 1) if i not in on_cc and i not in fixed]
        marks = {i: self.mark() for i in free} if open_groups else {}
        for p in dbs:
            if p not in geometry:                            # 构型没给的 C=C：标一个 sp2 碳，写完后核对它确实没有构型
                marks[p] = self.mark()
                self.bare.append(marks[p])
        out = ["C(=O)"] if kind == "acyl" else []
        for i in range(start, C + 1):
            prev_bo = 2 if bonds.get(i - 1) == "=" else 1
            next_bo = 0 if i == C else (2 if bonds.get(i) == "=" else 1)
            s = subs.get(i) if i in fixed else None
            branch = ""
            if s == "OH":
                branch = "(O)"
            elif isinstance(s, tuple):
                branch = "(O" + s[1] + ")"
            elif s is not None:
                raise RuntimeError("a given group that is not OH")
            h = 4 - prev_bo - next_bo - (1 if branch else 0)
            if h < 0:
                raise RuntimeError("valence at C%d" % i)
            atom = "[C%s:%d]" % ("" if h == 0 else "H" if h == 1 else "H%d" % h, marks[i]) if i in marks else "C"
            out.append(bonds.get(i - 1, "") + atom + branch)
        for p, g in sorted(open_groups.items()):
            self._group(g, [marks[i] for i in free if not (g == "oxo" and i == C)], (marks.get(p), 0))
        return "".join(out)

    def _runs(self, kind, C, dbs, open_db, open_groups):
        """C=C 位置没给：固定原子 + 段（见模块说明）。默认段长由示意结构的默认 C=C 位置算出（展开回示意结构用）。"""
        starts, counts, prev = [], [], _RUN_START[kind]
        for p in open_db:
            starts.append(prev)
            counts.append(p - prev)
            prev = p + 2
        starts.append(prev)
        counts.append(C - prev)                              # 最后一段到 C-1 为止，C 是末端 CH3
        if min(counts) < 0:                                  # 默认 C=C 落在末端碳上（极短的链）：这种写法表示不了
            raise NotWritable("no_structure")
        run_marks = [self.mark() for _ in counts]
        ch3 = self.mark()
        out = []
        if kind == "acyl":
            out.append("C(=O)")
        elif kind == "vinyl":                                # P- 链的 C1=C2：类规定的 1Z（O 和 C3 同侧）
            out.append("/C=C\\" if dbs.get(1, "Z") == "Z" else "/C=C/")
        for k, m in enumerate(run_marks):
            out.append("[CH2:%d]" % m)
            if k < len(open_db):
                out.append("C=C")
        out.append("[CH3:%d]" % ch3)
        self.runs += list(zip(run_marks, counts))
        self.chains.append((run_marks, sum(counts)))
        for p, g in sorted(open_groups.items()):
            if p == C:
                default = (ch3, 0)
            else:
                default = next(((m, p - s) for s, n, m in zip(starts, counts, run_marks) if s <= p < s + n), (None, 0))
            self._group(g, run_marks + ([] if g == "oxo" else [ch3]), default)
        return "".join(out)


# ------------------------------------------------------------------ 写不出来的原因
_UNTYPED_NOTES = {"Untyped O drawn as OH", "Sphingoid base drawn as d type (2 OH)", "Sphingoid base drawn as capnine (1 OH)"}
_ROLE_FLAGS = {"ether_chain_unknown", "base_chain_unknown", "hfa_chain_unknown", "sterol_chain_unknown", "p_landing_ambiguous"}
_ROLE_NOTES = ("Ether chain assumed", "N-acyl chain", "Sphingoid base chain guessed", "Sphingoid base assumed",
               "Fatty acid and fatty alcohol chains assumed", "Hydroxy fatty acid assumed", "Sterol assumed cholesterol",
               "Sugar O-acyl chain assignment assumed", "Hydroxy acyl host chain assumed",
               "Estolide O-acyl chain assignment assumed", "Wax diester drawn as",
               "O-acyl ceramide drawn as", "Di-O-acyl ceramide drawn as", "O-acyl SM drawn as")
# 示意结构里"头基是假设的"那几句 -> 类名写成什么时头基其实是名字给定的（大写比较）。
# MGDG / MGMG 的糖是半乳糖（β），DGDG / DGMG 是 Gal(α1→6)Gal，GlcADG / DGGA（class_info 的 DG-HexA 行：同一类）是葡萄糖醛酸（α，同 LIPID MAPS），
# GlcCer 是 β-葡萄糖：类名本身定了糖和通行的连接方式。带醚链的写法（MGDG-O、EtherMGDG、DGDG-O、EtherDGDG）糖照样是给定的。
# 只写 Hex / Hex2 / HexA（HexDG、MHDG、DHDG、DG-Hex、MG-Hex、DG-HexA、HexCer、Hex1Cer、Hex2Cer……）时糖是哪一种没给（head_group）。IPC / MIPC 的肌醇构型、
# 磷酸位置、甘露糖的连接，PIP 的磷酸位置，都是画图时假设的。固醇酯只有类名是 CE（normalize 的 implied_sterol_chain）时固醇是给定的胆固醇。
_HEAD_NOTES = {
    ls.SN3_NOTES["Hex"]: {"MGDG", "MGMG", "MGDG-O", "ETHERMGDG"},
    ls.SN3_NOTES["Hex2"]: {"DGDG", "DGMG", "DGDG-O", "ETHERDGDG"},
    ls.SN3_NOTES["HexA"]: {"GLCADG", "GLCAMG", "DGGA"},
    ls.SN3_NOTES["Hex-sulf"]: set(),
    "Hexose drawn as β-glucose": {"GLCCER", "GLCCER-D", "GLCCER-T", "GLCCER_NDS"},
    "Hexose drawn as 6-O-acetyl-β-glucose": set(),
    "Hexose drawn as 1-deoxyfructosyl (Amadori-PE)": set(),
    "Hexose drawn as 3-sulfo-β-galactose (sulfatide)": set(),
    "Hexose drawn as 6'-O-acyl-β-glucose (AHexCer); chain assignment assumed": set(),
    "Sugars drawn without stereochemistry": set(),
    "Inositol drawn as myo-inositol, phosphate at C1": set(),
    "Hexose drawn as α-mannose on inositol O2 (MIPC)": set(),
    "Inositol drawn as myo-inositol; hexoses drawn as canonical PIM mannoses": set(),
    "Inositol drawn as myo-inositol; glycan drawn as M(IP)2C": set(),
    "Hexuronic acid drawn as 2'-O-acyl-α-glucuronic acid (ADGGA)": set(),
    "Head-group drawn as dimethylarsinoyl-ribosyl-glycerol (AsPL)": set(),
    "Retinyl group drawn as all-trans-retinyl": set(),
    "Xle drawn as L-leucine": set(),
    "Acylation site assumed at Nα": set(),
}
# 类名给了糖、模板画的却是别的糖（sugar_template）：GalCer 是 β-半乳糖（同 GlcCer 的 β 约定），模板画 β-葡萄糖；LacCer 是 Gal(β1→4)Glc，
# 模板画不带立体的二己糖。PNNL 的 -d / -t 后缀（GalCer-d）只说碱基的氧，糖照样是给定的
_SUGAR_TEMPLATE = {"Hexose drawn as β-glucose": {"GALCER", "GALCER-D", "GALCER-T"},
                   "Sugars drawn without stereochemistry": {"LACCER", "LACCER-D", "LACCER-T"}}
_STEROL_NOTE = "Sterol skeleton from the carbon count"
_OPEN_HEAD_PREFIXES = ("Phosphate position", "Bile acid skeleton", "Steroid skeleton", "Trihexose drawn as ", "Glycan drawn as ")
_SPHINGO = ("Cer", "SM", "SPB", "SL")


def _untyped_off_base(r, raw):
    """有只写了个数的氧（;O、;O2），而且不在鞘氨醇碱基上（碱基的 ;O2 是 1,3-二醇模板，;O3 再加一个位置未定的 OH）。"""
    cps = positions.parse(raw) or []
    if not any(cp.untyped for cp in cps):
        return False
    chains = r["meta"].get("chains") or []
    if r["class_full"].split("-")[0] not in _SPHINGO or not chains:
        return True
    oh = [c["toks"].get("OH", 0) for c in chains]             # 碱基 = OH 最多的那条（同 structure._sphingolipid）
    if oh.count(max(oh)) > 1:
        return True
    base = positions.match(r, cps)[oh.index(max(oh))]
    return any(cp.untyped and cp is not base for cp in cps)


def _head_open(r, raw, notes):
    """头基不是名字给定的那样画的：head_group（名字没给全）、sugar_template（名字给了糖，模板画的是别的）；画的就是名字给的时 None。"""
    head = (positions.head(raw) or "").upper()
    for a in notes:
        if a in _HEAD_NOTES and head not in _HEAD_NOTES[a]:
            return "sugar_template" if head in _SUGAR_TEMPLATE.get(a, ()) else "head_group"
        if a.startswith(_OPEN_HEAD_PREFIXES):
            return "head_group"
        if a.startswith(_STEROL_NOTE) and "implied_sterol_chain" not in r["flags"]:
            return "head_group"
    return None


_ETHER_FLAGS = {"ether_chain_unknown", "p_landing_ambiguous"}


def _ether_role_given(r, raw):
    """醚只写在类名里（flag ether_chain_unknown / p_landing_ambiguous）时，名字定没定下哪条是醚链。
    normalize 把醚标在了一条链上（能当醚链的几条链 C、DB、官能团全一样，它才这样做；不一样时不标，示意结构自己挑：PE-O 18:0_20:4），而且
      书写链连同写的位置全一样（换不换是同一个分子：PE-O 18:0/18:0、PE-P 18:0_18:0、TG-O 16:0/16:0/16:0），或者
      名字用 / 给了顺序、positions._ether_roles 把第一条对到了醚链上（PE-O 18:1(11Z)/18:1(9Z)：示意结构也把它画在 sn-1）-> 定了。
    写的位置分得出这几条链、又没用 / 定下来（PE-O 18:1(11Z)_18:1(9Z)）-> 没定。"""
    meta = r["meta"].get("chains") or []
    if not raw or not any(m.get("ether") for m in meta):
        return False
    cps = positions.parse(raw)
    if not cps:
        return False
    if len({cp.ident for cp in cps}) == 1:                  # 书写链连同写的位置全一样（ChainPositions.ident）
        return True
    pre, drop = positions._ether_roles(meta, cps, ls.name_sn_order(raw) is not None)
    return bool(pre) and not drop


def _ether_positions_dropped(r, raw, ill):
    """醚只写在类名里、能当醚链的几条书写链只差写的位置、又没用 / 定下哪条在 sn-1（PE-O 18:1(11Z)_18:1(9Z)、PE-P 18:2(6,9Z)_18:2、
    TG-O 18:1_18:1(9Z)_18:1）：positions._ether_roles 不用这几条链的位置，示意结构把它们画成同一种链（换不换是同一个分子），
    只说"Positions in the name not used for …"，没挑醚链（没有醚链的说明）。名字版写不出来的是这些位置（positions），不是链的角色。
    书写链只差别名各段对不上的位置时（conflict：PE-O 18:2/18:2(12Z,15Z) | PE-O 18:2(8,11)_18:2(7Z,13Z)，那条链的位置不用）同理。"""
    meta = r["meta"].get("chains") or []
    cps = positions.parse(raw) if raw else None
    if ill is None or not cps or not any(m.get("ether") for m in meta):
        return False
    notes = ill.assumptions
    if any(a.startswith(_ROLE_NOTES) for a in notes) or not any(a.startswith((ls.POSITIONS_NOT_USED, ls.POSITIONS_NOT_USED_FOR)) for a in notes):
        return False
    pre, drop = positions._ether_roles(meta, cps, ls.name_sn_order(raw) is not None)
    if drop:
        return True
    return not pre and len({(cp.ether, cp.base, cp.C, cp.DB, cp.n_o, cp.untyped, cp.sig) for cp in cps}) == 1


def _hfa_role_given(r, raw):
    """FAHFA 用 _ 写、没说哪条是羟基链（flag hfa_chain_unknown）时，名字定没定下：normalize 把 OH 标在了一条链上，而且两条书写链
    （连同写的位置）一样（FAHFA 16:0_16:0、FAHFA 18:1(9Z)_18:1(9Z)）-> 哪条带 OH 都是同一个分子，定了（同 _ether_role_given）。
    只差写的位置（FAHFA 18:1(9Z)_18:1(11Z)）-> 示意结构不用这些位置（positions._hfa_drop），两条画成同一种链，没挑：原因码是 positions。
    两条链不一样（FAHFA 16:0_18:0）-> 是示意结构挑的（chain_role）。"""
    meta = r["meta"].get("chains") or []
    if not raw or sum(1 for m in meta if m["toks"].get("OH")) != 1:
        return False
    cps = positions.parse(raw)
    return bool(cps) and len(cps) == len(meta) and len({(cp.ether, cp.base, cp.C, cp.DB, cp.n_o, cp.untyped) for cp in cps}) == 1


def _cl_order_given(raw):
    """CL 名字用 / 给了顺序时，写出来的排列是不是名字定了的：1、2 条在一个甘油上，3、4 条在另一个上（大家都这么读）；同一个甘油上哪条在 sn-1
    约定不明（示意结构把第 4 条画在 sn-1'），所以每个甘油上的两条链（连同写的位置）一样时才算定了。
    同 structure._cl_pairs_given（示意结构这时说 sn 位置是假设的），两边都用 ChainPositions.ident 比。"""
    cps = positions.parse(raw) if raw else None
    return bool(cps) and len(cps) == 4 and cps[0].ident == cps[1].ident and cps[2].ident == cps[3].ident


def _reason(r, raw, ill, error):
    """名字版写不出来的原因码；能写时 None。"""
    flags = set(r["flags"])
    if isinstance(error, ls.NoStructureForClass):
        return "no_template"
    if "branch_dropped" in flags or isinstance(error, ls.BranchedChain):
        return "branched"
    sums = flags & {"sum_only", "pair_sum"}
    role_flags = flags & _ROLE_FLAGS
    if role_flags & _ETHER_FLAGS and (_ether_role_given(r, raw) or _ether_positions_dropped(r, raw, ill)):
        role_flags -= _ETHER_FLAGS                           # 后者：示意结构说的是位置没用上，下面按它给 positions
    if "hfa_chain_unknown" in role_flags and _hfa_role_given(r, raw):
        role_flags.discard("hfa_chain_unknown")
    if "p_landing_ambiguous" in role_flags and not sums:     # PE-P 18:0_20:4：两条链都给了（normalize 记 level 1），没给的是哪条是 P- 链
        return "chain_role"
    if r["level"] < 2 or sums:
        return "species"
    if ill is None:
        return "no_structure"
    notes = ill.assumptions
    if flags & {"oxygen_untyped", "base_oxygen_assumed"} or _UNTYPED_NOTES & set(notes) or _untyped_off_base(r, raw):
        return "untyped_oxygen"
    if role_flags or any(a.startswith(_ROLE_NOTES) for a in notes):
        return "chain_role"
    head = _head_open(r, raw, notes)
    if head:
        return head
    if "oxylipin_expanded" in flags or any(a.startswith((ls.POSITIONS_NOT_USED, ls.POSITIONS_NOT_USED_FOR)) for a in notes):
        return "positions"
    if "aldehyde_as_oxo" in flags:                           # 醛基（CHO）在链端，*=O 只放在 CH2 上，写不出来
        return "group_open"
    cf = r["class_full"]
    if cf in ("BMP", "BMP-oacyl", "TG-oacyl", "TG-oacyl2") or "sn order in the name is not used" in notes:
        return "sn_positions"
    if cf.startswith("CL") and ls.name_sn_order(raw) is not None and (cf in ("CL-lyso", "CL-lyso2") or not _cl_order_given(raw)):
        return "sn_positions"                                # CL 名字里 / 的顺序对哪个甘油的哪个位置，约定不明：不照写
    return None


# ------------------------------------------------------------------ 写
def _neighbor(mol, i, symbol, exclude=()):
    hits = [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetSymbol() == symbol and n.GetIdx() not in exclude]
    if len(hits) != 1:
        raise RuntimeError("glycerol template not as expected")
    return hits[0]


def _glycerols(mol, sn):
    """模板里的甘油：从 sn-1（和 CL 的 sn-1'）碳走出去，{位置名: (氧, 甘油碳)} 和 C2。"""
    out = []
    for c1_label, prime in (("sn-1", ""), ("sn-1'", "'")):
        if c1_label not in sn:
            continue
        c1 = sn[c1_label]
        c2 = _neighbor(mol, c1, "C")
        c3 = _neighbor(mol, c2, "C", exclude=(c1,))
        sites = {"sn1" + prime: (_neighbor(mol, c1, "O"), c1), "sn2" + prime: (_neighbor(mol, c2, "O"), c2), "sn3" + prime: (_neighbor(mol, c3, "O"), c3)}
        out.append((sites, c2))
    return out


def _side(mol, o, carbon):
    """sn 位置的氧上挂的东西：(第一个原子, 整条链的原子集合)；游离 OH 时 (None, 空集)。"""
    start = [n.GetIdx() for n in mol.GetAtomWithIdx(o).GetNeighbors() if n.GetIdx() != carbon]
    seen, todo = set(start), list(start)
    while todo:
        for n in mol.GetAtomWithIdx(todo.pop()).GetNeighbors():
            if n.GetIdx() not in seen and n.GetIdx() != o:
                seen.add(n.GetIdx())
                todo.append(n.GetIdx())
    return (start[0] if start else None), seen


def _is_acyl(mol, first):
    """链的第一个原子是酯羰基（不是醚链）。"""
    a = mol.GetAtomWithIdx(first)
    return any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(a).GetSymbol() == "O" for b in a.GetBonds())


def _sn_sites(cf):
    base, *mods = cf.split("-")
    if cf == "CPA":
        return ["sn1"]                                       # 环磷脂酸 2,3-位被环磷酸锁定，只有 sn-1 可酰化
    if cf in ("CL", "CL-lyso", "CL-lyso2"):
        return ["sn1", "sn2", "sn1'", "sn2'"]
    if base in ("DG", "MG", "TG") and not any(m in ls.SN3_TAIL for m in mods):
        return ["sn1", "sn2", "sn3"]                         # DG、MG 的游离 OH 也是能挂链的位置
    return ["sn1", "sn2"]                                    # 磷脂、带糖 / 甜菜碱头的：sn-3 是头基


def _sn_labels(mol, cf, glycerols, groups, run_total):
    """sn 顺序没给时：要标的 {氧: 位置名} 和 swappable 的位置。醚链按约定在 sn-1，不参与交换；能交换的位置上的东西全相同时不标。
    run_total：段原子 -> (第几条链, 这条链的段长总数)。有段的链在分子里只写了每段一个 CH2，链长只在 constrain 的总数里
    （18:1 和 20:1 写出来的原子一样），所以比较时带上总数。
    groups：[(候选原子集合, * 后面接的)]。位置未定的基团是单独的 * 组分，不在链的原子里（PC 18:1;OH_18:1 两条链写出来一样），
    所以比较时也带上这条链上的那几个基团（两条链都是 18:1;OH 时还是一样，不标）。"""
    sites = {}
    for g, _ in glycerols:
        sites.update(g)
    names = [s for s in _sn_sites(cf) if s in sites]
    side = {s: _side(mol, *sites[s]) for s in names}
    names = [s for s in names if not (s in ("sn1", "sn1'") and side[s][0] is not None and not _is_acyl(mol, side[s][0]))]
    sig = []
    for s in names:
        atoms = side[s][1]
        if not atoms:
            sig.append("H")
        else:
            totals = tuple(sorted(t for _, t in {run_total[a] for a in atoms if a in run_total}))
            own = tuple(sorted(tail for cands, tail in groups if cands & atoms))
            sig.append((Chem.MolFragmentToSmiles(mol, atomsToUse=sorted(atoms)), totals, own))
    if len(names) < 2 or len(set(sig)) < 2:
        return {}, []
    return {sites[s][0]: s for s in names}, names


_SPHINGO_CORE = Chem.MolFromSmarts("[NX3]-[CX4;H1](-[CH2]-[#8,#16])-[CX4;H1]-[OX2H1]")


def _probe(mol, marks):
    """副本，marks {原子: 标记号} 打上标记，重新判断立体（不动原分子：它的 _smilesAtomOutputOrder 还要用）。"""
    probe = Chem.Mol(mol)
    for i, k in marks.items():
        probe.GetAtomWithIdx(i).SetAtomMapNum(k)
    Chem.AssignStereochemistry(probe, cleanIt=True, force=True)
    return probe


def _stereo_count(mol, marks):
    """(有构型的原子数, 有构型的双键数)，在 _probe 上数（同 _drop_stray_centers 的标记：展开时能不一样的原子）。"""
    probe = _probe(mol, marks)
    return (sum(1 for a in probe.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED),
            sum(1 for b in probe.GetBonds() if b.GetStereo() != Chem.BondStereo.STEREONONE))


def _drop_stray_centers(mol, marks):
    """去掉不是立体中心的原子上的构型。读进来时模板的 sn 标记把甘油 sn-1 / sn-3 两边分开了，两边一样时（TG 16:0/16:0/16:0）
    C2 也带着构型。在副本上只给展开时能不一样的原子打标记（marks：段原子、m: 候选原子、没给构型的 C=C 的两个 sp2 碳；
    这些原子让两边可以不一样，C2 的构型有意义：TG 18:1/16:0/20:1、TG 18:1(9)/16:0/18:1(9) 展开成 sn-1 9E、sn-3 9Z），
    重新判断立体中心，判出来不是的在原分子上去掉构型。只靠 m: 候选才是立体中心的甘油 C2 接着由 _drop_c2_set_only_by_groups 去掉。"""
    probe = _probe(mol, marks)
    for a in mol.GetAtoms():
        if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED and \
                probe.GetAtomWithIdx(a.GetIdx()).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)


def _drop_c2_set_only_by_groups(mol, c2s, marks, groups):
    """甘油 C2 的两边写出来一样（段、没给构型的 C=C 也一样），只有位置未定的基团落在哪边能让两边不一样时
    （TG 16:0;OH/18:0/16:0;OH、TG 16:0;OOH_16:0;OOH_16:0;OOH）：C2 的构型不带信息——两边的 * 落点互换正好是 C2 的镜像，
    带不带构型是同一组分子——去掉（RDKit 2024.09 写带 * 组分的 SMILES 时也会按组分重新判断、把它去掉）。
    做法同 _drop_stray_centers，但 m: 候选原子不再各打一个标记，而按"是哪几种基团的候选"打（同种同号）：两边的候选一样时两边就一样。
    marks：段原子和没给构型的 C=C 的 sp2 碳的标记（照旧各一个）；groups：[(候选原子集合, * 后面接的)]。"""
    marks = dict(marks)
    kinds = {}
    for cands, tail in groups:
        for a in cands:
            kinds.setdefault(a, []).append(tail)
    ids, top = {}, max(marks.values(), default=0)
    for a, tails in kinds.items():
        if a not in marks:
            marks[a] = top + 1 + ids.setdefault(tuple(sorted(tails)), len(ids))
    probe = _probe(mol, marks)
    for c2 in c2s:
        if probe.GetAtomWithIdx(c2).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            mol.GetAtomWithIdx(c2).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)


def _to_smiles(mol, apart=False):
    """-> (SMILES, 原子输出顺序)。apart：每个组分单独写（MolFragmentToSmiles），按字符串排序拼起来（* 组分排在前，同 RDKit 写多组分时）。
    RDKit 2024.09 写多组分的分子时按组分重新判断立体（不看标记），甘油 C2 这种展开后才是立体中心的构型（段、没给构型的 C=C 让两边
    能不一样：TG 18:1;OH/16:0/20:1）会被去掉；单独写一个组分时不会。"""
    if not apart:
        smiles = Chem.MolToSmiles(mol)
        return smiles, [int(x) for x in mol.GetProp("_smilesAtomOutputOrder").strip("[]").split(",") if x]
    pieces = []
    for k, atoms in enumerate(Chem.GetMolFrags(mol)):
        s = Chem.MolFragmentToSmiles(mol, atomsToUse=list(atoms))
        pieces.append((s, k, [int(x) for x in mol.GetProp("_smilesAtomOutputOrder").strip("[]").split(",") if x]))
    pieces.sort(key=lambda p: (p[0], p[1]))
    return ".".join(p[0] for p in pieces), [a for p in pieces for a in p[2]]


def _letters(i):
    """0 -> a，25 -> z，26 -> aa……"""
    s, i = "", i + 1
    while i:
        i, k = divmod(i - 1, 26)
        s = chr(97 + k) + s
    return s


def _write(r, raw):
    w = _Writer()
    token = ls.CHAIN_WRITER.set(w)
    try:
        smi, _, split = ls.build(r, raw)
    finally:
        ls.CHAIN_WRITER.reset(token)
    if split:                                                # 默认拆分 / 猜的链：_reason 已经挡掉，走到这里是程序错误
        raise RuntimeError("a split chain reached the name version")
    marked = smi + "".join("." + c for c in w.components)
    mol = Chem.MolFromSmiles(marked)
    if mol is None:
        raise RuntimeError("RDKit rejected the name-version SMILES")
    idx, sn = {}, {}
    for a in mol.GetAtoms():
        m = a.GetAtomMapNum()
        if m >= MARK0:
            idx[m] = a.GetIdx()
        elif m:
            sn[ls.SN_LABELS[(m >> ls.SN_SHIFT) - 1]] = a.GetIdx()
        a.SetAtomMapNum(0)
    used = [m for m, _ in w.runs] + [d for d, _, _ in w.groups] + [c for _, cs, _ in w.groups for c in cs] + w.bare
    if any(m not in idx for m in used):
        raise RuntimeError("a marked atom went missing")
    cf = r["class_full"]
    labels, swappable = {}, []
    groups = [({idx[c] for c in cs}, w.tails[d]) for d, cs, _ in w.groups]
    if sn and ls.name_sn_order(raw) is None:                 # sn 顺序没用 / 给：能交换的位置标出来
        glycerols = _glycerols(mol, sn)
        run_total = {idx[m]: (k, total) for k, (marks, total) in enumerate(w.chains) for m in marks}
        labels, swappable = _sn_labels(mol, cf, glycerols, groups, run_total)
        if labels:                                           # 标了的时候甘油 C2 不写构型；没什么可标时排列是定的，C2 照示意结构（天然 sn-甘油）
            for _, c2 in glycerols:
                mol.GetAtomWithIdx(c2).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    if cf.split("-")[0] in _SPHINGO:                         # 鞘氨醇碱基 C2、C3 的构型名字不给
        hits = mol.GetSubstructMatches(_SPHINGO_CORE)
        if len(hits) != 1:
            raise RuntimeError("sphingoid template not as expected")
        for i in (hits[0][1], hits[0][4]):                  # C2、C3（SMARTS 里第 2、5 个原子）
            mol.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    side_atoms = {idx[m] for m, _ in w.runs}                 # 段原子和没给构型的 C=C 的 sp2 碳：展开时在链上能不一样的原子
    for m in w.bare:
        # 共轭的三个 C=C 里，两头的给了构型、中间的没给（18:3(9Z,11,13Z)）：中间那个两侧的单键都带方向，SMILES 写不出"中间的不定"，
        # 读进来就有了构型。这种名字不写（不能多写名字没给的构型）
        a = mol.GetAtomWithIdx(idx[m])
        double = [b for b in a.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
        if any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in double):
            raise NotWritable("positions")
        side_atoms |= {a.GetIdx()} | {b.GetOtherAtomIdx(a.GetIdx()) for b in double}       # 构型没给的 C=C：两个 sp2 碳展开时可 Z 可 E
    open_atoms = side_atoms | {c for cs, _ in groups for c in cs}
    marks = {i: k + 1 for k, i in enumerate(sorted(open_atoms))}
    _drop_stray_centers(mol, marks)
    if sn and groups:
        c2s = [c2 for _, c2 in _glycerols(mol, sn)]
        _drop_c2_set_only_by_groups(mol, c2s, {i: k for i, k in marks.items() if i in side_atoms}, groups)
    # 写出来的 SMILES 的构型不比想写的多：读回来（先不清理构型：两边原子一样的 C2，RDKit 读的时候就会去掉），同样的原子打同样的标记再数。
    # 少了（RDKit 写多组分时去掉了展开后才是立体中心的甘油 C2）就每个组分单独写；还少就算了（少写构型只是没写全，不会多写名字没给的）
    want = _stereo_count(mol, marks)
    for apart in (False, True):
        smiles, order = _to_smiles(mol, apart)
        pos = {a: k for k, a in enumerate(order)}
        again = Chem.MolFromSmiles(smiles, sanitize=False)
        Chem.SanitizeMol(again)
        have = _stereo_count(again, {pos[i]: k for i, k in marks.items()})
        if have[0] > want[0] or have[1] > want[1]:
            raise RuntimeError("the written SMILES has stereo the name does not give")
        if have == want:
            break

    out = NameCx(swappable=swappable)
    fields = []
    if labels:
        row = [""] * (max(pos[a] for a in labels) + 1)
        for a, name in labels.items():
            row[pos[a]] = name
            out.labels[pos[a]] = name
        fields.append("$" + ";".join(row) + "$")
    run_len = dict(w.runs)

    def copy(m, k):
        """段内从链头数第 k 个 CH2 -> 从段原子在字符串里先出现的那个邻居数第几个（NameCx.picks 的约定）。
        链头一侧的邻居在带标记的 SMILES 里写在段原子之前（片段从连接原子往甲基端写），序号比它小。"""
        if m not in run_len:
            return k
        head, tail = sorted(n.GetIdx() for n in mol.GetAtomWithIdx(idx[m]).GetNeighbors())
        return k if pos[head] < pos[tail] else run_len[m] - 1 - k

    for d, cands, (pick, offset) in sorted(w.groups, key=lambda g: pos[idx[g[0]]]):
        fields.append("m:%d:%s" % (pos[idx[d]], ".".join(str(k) for k in sorted(pos[idx[c]] for c in cands))))
        out.picks[pos[idx[d]]] = (pos[idx[pick]], copy(pick, offset))
    letter = {}
    for k, (m, n) in enumerate(sorted(w.runs, key=lambda x: pos[idx[x[0]]])):
        letter[m] = _letters(k)
        out.runs[letter[m]] = n
        fields.append("Sg:n:%d:%s:ht" % (pos[idx[m]], letter[m]))
    tokens = []
    for marks, total in sorted(w.chains, key=lambda c: min(pos[idx[m]] for m in c[0])):
        names = [letter[m] for m in sorted(marks, key=lambda m: pos[idx[m]])]
        out.constrains.append((names, total))
        tokens.append("constrain(%s=%d)" % ("+".join(names), total))
    if swappable:
        tokens.append("swappable(%s)" % ",".join(swappable))
    out.text = smiles + (" |%s|" % ",".join(fields) if fields else "") + "".join(" " + t for t in tokens)
    return out


def build_from_name(r, raw, ill=None):
    """normalize 结果 + 名字原文 -> NameCx。ill：已经画好的示意结构（没给时这里画；画不出来时按原因给码）。程序错误照样抛出。"""
    error = None
    if ill is None:
        try:
            ill = ls.illustrate(r, raw)
        except ls.Unsupported as e:
            error = e
    code = _reason(r, raw, ill, error)
    if code:
        return NameCx(reason=code)
    try:
        return _write(r, raw)
    except NotWritable as e:
        return NameCx(reason=e.code)


def from_name(r, raw, ill=None):
    """同 build_from_name，但不抛异常：程序错误记日志，原因码 no_structure（名字和示意结构照样是答案）。"""
    try:
        return build_from_name(r, raw, ill)
    except Exception:                       # noqa: BLE001
        log.exception("name CXSMILES failed for %r", raw)
        return NameCx(reason="no_structure")
