"""名字里写的 C=C 位置和官能团位置（normalize() 会丢掉它们，这里从原文读回来）。

链的切分用 lipid_name_map 自己的预清洗、剥装饰、词法（preclean / split_decorations / split_head / lex_body，只调用、不改），
所以哪段文字是一条链、加合物和别名怎么剥，和 normalize 完全一致；每条链原文里的位置由本模块的正则读出。

normalize 接受的位置写法（实测，lipid_name_map 0.4.0）：
  C=C   18:2(9Z,12Z)、18:2(9,12)（不写构型）、18:2(9Z,12)（部分构型）、18:1(9E)；链前后缀照常：P-18:0、O-18:1(1Z)、18:1e、d18:1(4E)
        P- 链写的列表不含乙烯基 C1=C2（P-18:1(9Z)），偶尔也写上（P-18:1(1Z,9Z)）；标签 DB 含它（normalize 的 DB = 写的 DB + 1）
  OH    ;12OH、;(12OH)、(12OH)、;(9OH,13OH)、(9OH,13OH)（每项 1 个 OH）；鞘氨醇碱基 18:1(4E);(1OH,3OH)
  其余官能团（;9oxo、;12Ep、;15OOH、;18COOH、(12oxo)）normalize 一律拒绝，不会走到画图；这里照样读出来（kind 不是 OH），画图时整条链不用位置。

对外接口
--------
``parse(raw) -> list[ChainPositions] | None``
    名字里写出来的每条链（按书写顺序，不含 0:0 占位和 12-HETE 之类的介质缩写链）；读不了（normalize 会拒绝的写法）时 None。
    别名 A | B：读 normalize 用的那段；别的段给同一种链写了矛盾的位置时，这些链的位置不用（conflict）。顺序不同、一边没写构型的不算矛盾，
    别的段写了、这段没写的构型补上（_alias_conflicts）。
``match(r, chains, sn_order=False) -> list[ChainPositions | None]``
    和 r["meta"]["chains"]（normalize 排过序）逐条对齐：第 i 项是 normalize 第 i 条链对应的书写链；对不上的为 None。
    sn_order：名字用 / 给了链的顺序（structure.name_sn_order 不为 None），醚只写在类名里时靠它定哪条书写链是醚链。
``has_positions(chains)``  有没有任何一条链写了位置。
``head(raw)``  名字里类名那一段的原文（"MGDG"、"GlcCer"）；读不了时 None。名字版 CXSMILES（cxsmiles.py）靠它分清 MGDG 和 HexDG 这类同归一个类的写法。
``order_conflict(raw)``  别名各段都用 / 写、链一样、顺序却不同（PC 16:0/18:1 | PC 18:1/16:0）：名字没定下 sn 顺序（structure.name_sn_order 据此不用顺序）。
``ChainPositions.ident``  一条书写链连同写的位置：两条链这个一样，就是名字说的同一条链（sn 顺序、CL 每个甘油上的两条链都按它比）。
"""
import re
from collections import Counter
from dataclasses import dataclass, replace
from itertools import combinations, permutations

from mzdesk.lipid_name_map import normalize
from mzdesk.lipid_name_map.config import DEFAULT
from mzdesk.lipid_name_map.decorations import split_decorations
from mzdesk.lipid_name_map.lexer import lex_body, split_head
from mzdesk.lipid_name_map.preclean import preclean
from mzdesk.lipid_name_map.types import Reject

GROUP_KINDS = ("OH", "oxo", "OOH", "Ep", "COOH")
_GROUP = "|".join(sorted(GROUP_KINDS, key=len, reverse=True))
_CORE = re.compile(r"(\d{1,3}):(\d{1,3})")
_DB_LIST = re.compile(r"\d{1,3}[EZ]?(?:,\d{1,3}[EZ]?)*")
_DB_ITEM = re.compile(r"(\d{1,3})([EZ]?)")
_GROUP_LIST = re.compile(r"\d{1,3}(?:%s)(?:,\d{1,3}(?:%s))*" % (_GROUP, _GROUP))
_GROUP_ITEM = re.compile(r"(\d{1,3})(%s)" % _GROUP)
_SEMI_GROUP = re.compile(r";(\d{1,3})(%s)(?![A-Za-z])" % _GROUP)          # ;12OH
_DASH_OH = re.compile(r"-(\d{1,3})OH(?![A-Za-z])")                          # 16:0-2OH
_NESTED_ESTER = re.compile(r";(\d{1,3})?O\(\s*FA\s+")                       # ;9O(FA 16:0) / ;O(FA 16:0)
_O_WEIGHT = {"OH": 1, "OH_pos": 1, "O_count": 1, "oxo": 1, "Ep": 1, "OOH": 2, "OO": 2, "COOH": 2}
_BASE_O = {"d": 2, "t": 3, "m": 1}


@dataclass(frozen=True)
class ChainPositions:
    """名字里写的一条链。db：C=C [(位置, 'Z'|'E'|None)]（按书写顺序，P- 链照写的，可能不含 1）；groups：[(位置, 'OH'|...)]。"""
    index: int              # 书写顺序（不数 0:0 占位和介质缩写链），即 parse() 返回列表里的下标
    text: str               # 这条链的原文，如 "18:1(9Z);12OH"、"P-18:0"、"d18:1(4E)"
    ether: str              # "O" / "P" / ""
    base: str               # 鞘氨醇碱基前缀 d / t / m，或 ""
    C: int
    DB: int                 # 字面写的 DB（P- 链不含乙烯基 C=C）
    db_label: int           # 标签口径的 DB，和 normalize 的 chains[i]["DB"] 同口径（P- +1，LipidMatch (Ke) 之类的 C=O +1）
    n_o: int                # 这条链写明的氧个数（d / t / m 碱基各算 2 / 3 / 1）：同 C:DB 的两条链靠它分开
    db: tuple = ()
    groups: tuple = ()
    untyped: int = 0        # 只写了个数、没写种类的氧（;O、;O2、;(O2)、LipidMatch (OO)）
    conflict: bool = False  # 别名各段给这条链写的位置对不上：db / groups 已清空，位置不用（照样算"写了位置"）
    segment: int = 0        # 读的是别名的第几段（parse 读 normalize 用的那段；structure.name_sn_order 读第 0 段）

    @property
    def has_positions(self):
        return bool(self.db or self.groups or self.conflict)

    @property
    def sig(self):
        """写的位置，和书写顺序无关：(C=C 按位置排, 官能团按位置排)。18:2(9Z,12Z) 和 18:2(12Z,9Z) 是同一条链；没写构型和写了 Z 不一样。"""
        return tuple(sorted(self.db, key=lambda x: (x[0], x[1] or ""))), tuple(sorted(self.groups))

    @property
    def ident(self):
        """这条链连同写的位置（书写顺序不算）：醚、碱基前缀、C、DB、氧个数、未分型的氧、别名矛盾、C=C 和官能团位置。两条链这个一样，换位置是同一个分子。"""
        return (self.ether, self.base, self.C, self.DB, self.n_o, self.untyped, self.conflict) + self.sig

    @property
    def label(self):
        """O- / P- 前缀 + 写的 C:DB，如 "P-18:0"。"""
        return "%s%d:%d" % (self.ether + "-" if self.ether else "", self.C, self.DB)


def has_positions(chains):
    return any(c.has_positions for c in chains or ())


def _close(s, i):
    """s[i] == "(" 的配对 ")"；不配对返回 -1。"""
    depth = 0
    for k in range(i, len(s)):
        if s[k] == "(":
            depth += 1
        elif s[k] == ")":
            depth -= 1
            if depth == 0:
                return k
    return -1


def _scan(text):
    """一条链的原文 -> (C=C 列表, 官能团列表)。只看 C:DB 之后的部分；嵌套的 (FA 16:0) 之类不认。"""
    m = _CORE.search(text)
    db, groups = [], []
    i = m.end() if m else len(text)
    while i < len(text):
        semi = text.startswith(";(", i)
        if text[i] == "(" or semi:
            k = i + 1 if semi else i
            j = _close(text, k)
            if j < 0:
                break
            content = text[k + 1:j]
            if not semi and _DB_LIST.fullmatch(content):
                db += [(int(p), g or None) for p, g in _DB_ITEM.findall(content)]
            elif _GROUP_LIST.fullmatch(content):
                groups += [(int(p), g) for p, g in _GROUP_ITEM.findall(content)]
            i = j + 1
            continue
        hit = _SEMI_GROUP.match(text, i) or _DASH_OH.match(text, i)
        if hit:
            groups.append((int(hit.group(1)), hit.group(2) if hit.re is _SEMI_GROUP else "OH"))
            i = hit.end()
        else:
            i += 1
    return tuple(db), tuple(groups)


def _segments(raw):
    """剥过装饰的各段文字（别名 A | B 有几段）和 normalize 用的那段的下标（层级最深，并列取靠前的）。"""
    segs = [s.text for s in split_decorations(preclean(raw, DEFAULT), DEFAULT)]
    if len(segs) == 1:
        return segs, 0
    levels = [normalize(s)["level"] for s in segs]
    return segs, levels.index(max(levels))


def head(raw):
    """名字里类名那一段的原文；读不了时 None。"""
    try:
        segs, k = _segments(raw)
        return split_head(segs[k])[0]
    except Reject:
        return None


def parse(raw):
    """名字原文 -> [ChainPositions, ...]（书写顺序）；读不了时 None。"""
    try:
        segs, k = _segments(raw)
        out, ordered = _chains(segs[k])
    except Reject:
        return None
    others = []
    for j, seg in enumerate(segs):
        if j != k:
            try:
                others.append(_chains(seg))
            except Reject:
                pass
    return [replace(cp, segment=k) for cp in _alias_conflicts(out, ordered, others)]


def _chain(rc, index):
    """词法层的一条链 -> ChainPositions。"""
    atoms = {a.kind for a in rc.atoms}
    ether = "P" if (rc.pre == "P-" or rc.suf == "p" or "P" in atoms) else ("O" if rc.pre in ("O-", "dO-") or rc.suf == "e" else "")
    bonus = 1 if (rc.pre == "P-" or rc.suf == "p") else 0           # 原生 ;P 写法的 DB 已含乙烯基 C=C
    db_label = rc.DB + bonus + sum(a.n for a in rc.atoms if a.via)
    n_o = _BASE_O.get(rc.base, 0) + sum(_O_WEIGHT.get(a.kind, 0) * a.n for a in rc.atoms)
    db, groups = _scan(rc.raw)
    untyped = sum(a.n for a in rc.atoms if a.kind in ("O_count", "O_other"))
    me = _NESTED_ESTER.search(rc.raw)
    if me is not None and all(a.kind == "O_count" for a in rc.atoms):
        n_o, untyped = 1, 0
        if me.group(1):
            groups = groups + ((int(me.group(1)), "OH"),)
    return ChainPositions(index=index, text=rc.raw, ether=ether, base=rc.base, C=rc.C, DB=rc.DB, db_label=db_label,
                          n_o=n_o, db=db, groups=groups, untyped=untyped)


def _chains(text):
    """一段文字 -> ([ChainPositions, ...], 链是不是全用 / 连的)；读不了时抛 Reject。"""
    head, body = split_head(text)
    lx = lex_body(head, body)
    out = []
    for rc in lx.chains:
        if not (rc.placeholder or rc.oxylipin):
            out.append(_chain(rc, len(out)))
    for rc in lx.nested_fa:
        out.append(_chain(rc, len(out)))
    return out, bool(lx.seps) and all(x == "/" for x in lx.seps)


def order_conflict(raw):
    """别名各段都用 / 给了顺序，链一样（同一种链的条数都一样，0:0 占位也算一格），顺序却不同（PC 16:0/18:1(9Z) | PC 18:1(9Z)/16:0、
    PC 18:0;OH/18:0 | PC 18:0/18:0;OH）：名字自相矛盾，哪种顺序都不照着画。同一种链 = 醚、碱基前缀、C、标签 DB、氧个数相同
    （写的位置不算：同一格上写的位置对不上是位置矛盾，_alias_conflicts 管）。链不一样的几段（PC 34:1 | PC 16:0/18:1）没法比，不算。"""
    if "|" not in str(raw):
        return False
    try:
        segs = [s.text for s in split_decorations(preclean(raw, DEFAULT), DEFAULT)]
    except Reject:
        return False
    orders = []
    for seg in segs:
        try:
            head_, body = split_head(seg)
            lx = lex_body(head_, body)
        except Reject:
            continue
        if not lx.seps or any(x != "/" for x in lx.seps):
            continue
        keys = []
        for rc in lx.chains:
            if rc.placeholder:
                keys.append(("0:0",))
            elif not rc.oxylipin:
                cp = _chain(rc, 0)
                keys.append((cp.ether, cp.base, cp.C, cp.db_label, cp.n_o))
        orders.append(keys)
    return any(a != b and Counter(a) == Counter(b) for a, b in combinations(orders, 2))


def _fill(a, b):
    """别名两段给同一条链写的位置合不合得上：C=C、官能团各自一边写的位置都在另一边里（一边没写也算，P- 链一边写了乙烯基 C1 一边没写也算），
    同一位置上的构型不是一 Z 一 E。合得上 -> b 补给 a 的构型 {位置: Z/E}（a 没写构型、b 写了的）；合不上 -> None。"""
    da, dbb = dict(a.db), dict(b.db)
    if not (da.keys() <= dbb.keys() or dbb.keys() <= da.keys()):
        return None
    if any(da[p] and dbb[p] and da[p] != dbb[p] for p in da.keys() & dbb.keys()):
        return None
    ga, gb = set(a.groups), set(b.groups)
    if not (ga <= gb or gb <= ga):
        return None
    return {p: dbb[p] for p in da if da[p] is None and dbb.get(p)}


def _alias_conflicts(chains, ordered, others):
    """别名各段给同一条链写的位置对不上（PC 18:1(9Z)/16:0 | PC 18:1(11Z)/16:0）：这些链的位置不用（db / groups 清空，标 conflict），
    不能只照 normalize 那段画。只有真矛盾才算对不上：位置不同、同一位置一 Z 一 E（见 _fill）；位置的书写顺序不算，一边没写构型也不算。
    同一种链 = C、标签 DB、氧个数相同。两段都用 / 写、链的排列一样时逐条比（同一个 sn 位置上写的对不上就是矛盾）；
    否则按种比：别的段写了位置的这种链，要能一一对上 normalize 那段的这种链（没写位置的链什么都对得上），对不上就是矛盾。
    合得上时，normalize 那段没写的构型由别的段补上（PC 18:1(9)/16:0 | PC 18:1(9Z)/16:0 画 9Z），链的原文也换成补了的（sn 说明照它写）；
    按种比时几种对法补的不一样，不补——normalize 那段没用 / 写、几种对法补出来的这组链一样时（molecule）照样补。
    几段补给同一个位置的构型一 Z 一 E，也算对不上。"""
    def key(cp):
        return cp.C, cp.db_label, cp.n_o

    bad, fills = set(), {}

    def add(cp, fill):
        for p, g in fill.items():
            fills.setdefault((cp.index, p), set()).add(g)

    def molecule(way, mine):
        """一种对法补完构型后，这种链各条的位置（排序后的多重集合）：normalize 那段没用 / 写时，几条链谁在哪个 sn 位置本来就没给，
        补出来的这组链一样就是同一组分子（PC 18:1(9)_18:1(9) | PC 18:1(9Z)_18:1(9E)：一条 9Z 一条 9E，谁是哪条都一样）。"""
        return sorted((tuple(sorted((p, g or way.get(cp.index, {}).get(p) or "") for p, g in cp.db)), cp.sig[1]) for cp in mine)

    for seg, seg_ordered in others:
        if ordered and seg_ordered and [key(cp) for cp in chains] == [key(cp) for cp in seg]:
            for a, b in zip(chains, seg):
                if a.has_positions and b.has_positions:
                    fill = _fill(a, b)
                    if fill is None:
                        bad.add(a.index)
                    else:
                        add(a, fill)
            continue
        for k in {key(cp) for cp in chains}:
            mine = [cp for cp in chains if key(cp) == k]
            theirs = [cp for cp in seg if key(cp) == k and cp.has_positions]
            ways = []                                    # 每种对得上的对法：{normalize 那段的链 index: 补的构型}
            for perm in permutations(mine, len(theirs)):
                got = [(a, _fill(a, b) if a.has_positions else {}) for a, b in zip(perm, theirs)]
                if all(f is not None for _, f in got):
                    ways.append({a.index: f for a, f in got if f})
            if not ways:
                bad |= {cp.index for cp in mine}
            elif all(w == ways[0] for w in ways) or (not ordered and all(molecule(w, mine) == molecule(ways[0], mine) for w in ways)):
                for cp in mine:
                    add(cp, ways[0].get(cp.index, {}))
    bad |= {i for (i, _), gs in fills.items() if len(gs) > 1}
    out = []
    for cp in chains:
        filled = {p: next(iter(gs)) for (i, p), gs in fills.items() if i == cp.index}
        if cp.index in bad and cp.has_positions:
            cp = replace(cp, db=(), groups=(), conflict=True)
        elif filled:
            db = tuple((p, g or filled.get(p)) for p, g in cp.db)
            cp = replace(cp, db=db, text=_refill(cp.text, db))
        out.append(cp)
    return out


def _refill(text, db):
    """链的原文里的 C=C 列表换成补了构型的（18:1(9) -> 18:1(9E)）：sn 说明里写的就是画的那条链。认不出列表时原样返回。"""
    m = _CORE.search(text)
    if not m or text[m.end():m.end() + 1] != "(":
        return text
    j = _close(text, m.end())
    if j < 0 or not _DB_LIST.fullmatch(text[m.end() + 1:j]):
        return text
    return text[:m.end() + 1] + ",".join("%d%s" % (p, g or "") for p, g in db) + text[j:]


_TOK_O = {"OH": 1, "oxo": 1, "Ep": 1, "O": 1, "OOH": 2, "COOH": 2}


def _fits(cp, m, strict):
    """书写链 cp 能不能是 normalize 的链 m：C、DB（标签口径）相同，醚标记相同。
    strict=False：链上没写醚标记、醚只在类名里（LPE-P 18:0）时，也可以对上醚链（P 链的 DB 多乙烯基那 1 个）。"""
    ether = m.get("ether", "")
    if cp.C != m["C"]:
        return False
    if cp.ether == ether:
        return m["DB"] == cp.db_label
    return not strict and not cp.ether and m["DB"] == cp.db_label + (1 if ether == "P" else 0)


def _kind(m):
    return m["DB"], tuple(sorted((m.get("toks") or {}).items())), m.get("ether", "")


def _ether_roles(meta, chains, sn_order):
    """醚只写在类名里（PE-O 18:1(11Z)/18:1(9Z)、PE-P ……）：链上没写醚标记、C:DB 既对得上醚链又对得上非醚链的几条书写链，哪条是醚链
    名字没直接说。它们写的位置都一样（或都没写；书写顺序不算，一边没写构型算不一样）时换不换是同一个分子，照常对。
    不一样时：名字用 / 给了顺序、第一条书写链就在其中 -> 它在 sn-1，就是醚链（示意结构把醚链画在 sn-1）；否则这几条链都不对，位置不用。
    -> ({醚链下标: 书写链}, {不对的书写链 index})"""
    pre, drop = {}, set()
    for i, m in enumerate(meta):
        if not m.get("ether") or any(cp.ether and _fits(cp, m, True) for cp in chains):
            continue
        cand = [cp for cp in chains if not cp.ether and _fits(cp, m, False) and any(_fits(cp, x, True) for x in meta if not x.get("ether"))]
        if len(cand) < 2 or len({cp.sig for cp in cand}) == 1:
            continue
        if sn_order and cand[0].index == 0:
            pre[i] = cand[0]
        else:
            drop |= {cp.index for cp in cand}
    return pre, drop


def _hfa_drop(r, chains):
    """FAHFA 用 _ 写、没说哪条是羟基链（flag hfa_chain_unknown）：两条书写链只差写的位置（FAHFA 18:1(9Z)_18:1(11Z)、FAHFA 18:1_18:1(9Z)）时，
    哪条是羟基链名字没说，两条的位置都不用（同 _ether_roles 不对的那几条）：示意结构画成同一种链，不用挑。-> 不对的书写链 index"""
    if "hfa_chain_unknown" not in r["flags"] or len(chains) != 2:
        return set()
    a, b = chains
    if (a.ether, a.base, a.C, a.DB, a.n_o, a.untyped) != (b.ether, b.base, b.C, b.DB, b.n_o, b.untyped) or a.ident == b.ident:
        return set()
    return {a.index, b.index}


def match(r, chains, sn_order=False):
    """normalize 的链（r["meta"]["chains"]）逐条对上书写链。同 C:DB 的几条链：内容完全相同时按书写顺序依次对上（换不换都是同一条链），
    不同时按写明的氧个数分；分不开的不对（None），那条链上写的位置就不用。醚只写在类名里时见 _ether_roles，FAHFA 见 _hfa_drop。"""
    meta = r["meta"].get("chains") or []
    out = [None] * len(meta)
    pre, drop = _ether_roles(meta, chains or (), sn_order)
    drop |= _hfa_drop(r, list(chains or ()))
    for i, cp in pre.items():
        out[i] = cp
        drop.add(cp.index)
    for cp in chains or ():
        if cp.index in drop:
            continue
        cand = [i for i, m in enumerate(meta) if out[i] is None and _fits(cp, m, True)] or \
               [i for i, m in enumerate(meta) if out[i] is None and _fits(cp, m, False)]
        if len({_kind(meta[i]) for i in cand}) > 1:
            cand = [i for i in cand if sum(_TOK_O.get(k, 0) * v for k, v in (meta[i].get("toks") or {}).items()) == cp.n_o]
            if len({_kind(meta[i]) for i in cand}) != 1:
                continue
        if cand:
            out[cand[0]] = cp
    return out
