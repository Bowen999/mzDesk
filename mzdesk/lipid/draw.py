"""示意结构的画法（RDKit SVG）：猜出来的部分高亮，图下一行小色标。

颜色用主题色系（蓝 / 青 / 紫的浅色调），不用琥珀、珊瑚红：强调色留给警告和报错。浅色调在深色主题下由前端 darkColors 自动换成深色调。
色标和文字都由 RDKit 画成路径，不依赖浏览器字体。
"""
import math
import re

from rdkit import Chem
from rdkit.Geometry import Point2D

from mzdesk.shared import colors as theme, depict

HL_DB = theme._rgb(theme.DATA_BLUE, .2)          # 默认 C=C 位置（亮度低于 0.62，深色主题下 darkColors 会提亮而不是压暗，两种主题都看得清）
HL_FG = theme._rgb(theme.DATA_TEAL, .25)         # 默认官能团位置
HL_SPLIT = theme._rgb(theme.DATA_VIOLET, .55)    # 按默认规则拆出来的链（只标原子，不描键：整条链描键太重）
SN_HUE = "#C03C9A"                               # sn 位置：品红（蓝 / 青 / 紫之外的另一个色相；离琥珀、珊瑚红也远，那两个留给警告）
SN_INK = "#8A2470"                               # "sn-1" 之类的字：同一色相的深色（在浅色高亮和白底上都读得清）
HL_SN = theme._rgb(SN_HUE, .35)                  # 甘油碳上的高亮
KEY = (("db", HL_DB, "C=C position assumed"), ("fg", HL_FG, "Group position assumed"), ("split", HL_SPLIT, "Chains split by default rule"),
       ("sn", HL_SN, "sn position assumed"))

UNIT_PX = 15                  # 每个坐标单位（1.5 = 一个键长）的像素数
MIN_W, MAX_W, MIN_H = 420, 980, 150
PAD = 20
LEGEND_FONT, LEGEND_ROW, SWATCH_R, ENTRY_GAP = 13, 24, 5.5, 26


SN_FONT = 12                                     # sn 标签的字号（像素，比色标字大一点：贴在键旁边，要读得清）
MARK_A, MARK_B = (0.004, 0.004, 0.004), (0.008, 0.008, 0.008)      # 夹住 sn 标签的两个记号（见 _sn_labels）
SN_CROWD = 12                                    # 字框每压进 SN_CLEAR 一个像素，等于多远一个像素
SN_STRAY = 3                                     # 标签离别的原子比离自己的碳近时，每近一个像素的代价
SN_CLEAR = 2.5                                     # 字框离键 / 原子至少这么远（像素）就算够开
SN_RADIUS = 0.42                                 # sn 高亮圈比别的高亮大一点：压在拆分的链旁边时仍分得出


def _highlights(ill):
    """原子和键的高亮颜色；优先级：官能团 > C=C > 拆分的链。C=C 和官能团连键一起描（双键、C=O 看得清），拆分的链只标原子。"""
    mol = ill.mol
    atoms, bonds = {}, {}
    sn_ids = [i for i, _ in ill.sn_atoms] if ill.sn_assumed else []
    for atom_ids, color, with_bonds in ((ill.split_atoms, HL_SPLIT, False), (ill.db_atoms, HL_DB, True), (ill.fg_atoms, HL_FG, True), (sn_ids, HL_SN, False)):
        ids = set(atom_ids)
        for i in ids:
            atoms[i] = color
        if with_bonds:
            for b in mol.GetBonds():
                if b.GetBeginAtomIdx() in ids and b.GetEndAtomIdx() in ids:
                    bonds[b.GetIdx()] = color
    return atoms, bonds


def _entries(ill):
    used = {"db": ill.db_atoms, "fg": ill.fg_atoms, "split": ill.split_atoms, "sn": ill.sn_atoms if ill.sn_assumed else []}
    return [(color, label) for name, color, label in KEY if used[name]]


def _legend_rows(entries, width):
    """色标按宽度折行；每项宽度按字数估（路径文字，没有现成的量宽接口）。"""
    rows, row, x = [], [], PAD
    for color, label in entries:
        w = 2 * SWATCH_R + 8 + 0.56 * LEGEND_FONT * len(label)
        if row and x + w > width - PAD:
            rows.append(row)
            row, x = [], PAD
        row.append((x, color, label))
        x += w + ENTRY_GAP
    if row:
        rows.append(row)
    return rows


def _box_gap(box, segs, discs):
    """字框（x0, y0, x1, y1）到各线段（取样）和圆（圆心, 半径）的最小间距。"""
    x0, y0, x1, y1 = box
    gap = 1e9
    for (ax, ay), (bx, by) in segs:
        for k in range(9):
            t = k / 8
            px, py = ax + (bx - ax) * t, ay + (by - ay) * t
            gap = min(gap, math.hypot(max(x0 - px, 0, px - x1), max(y0 - py, 0, py - y1)))
    for (cx, cy), r in discs:
        gap = min(gap, math.hypot(max(x0 - cx, 0, cx - x1), max(y0 - cy, 0, cy - y1)) - r)
    return gap


def _sn_labels(drawer, mol, ill):
    """在带链的甘油碳旁边写 "sn-1" 等：试一圈方向和几个距离，取字框离键、原子（含高亮圈）和已写的标签最远的位置，够远（SN_CLEAR）的取最近的。
    文字由 RDKit 画成路径（黑色）；前后各放一个记号，_sn_label_colour 按记号把中间的字换成 sn 的颜色。"""
    if not ill.sn_atoms:
        return
    pos = {a.GetIdx(): drawer.GetDrawCoords(a.GetIdx()) for a in mol.GetAtoms()}
    pos = {i: (p.x, p.y) for i, p in pos.items()}
    segs = [(pos[b.GetBeginAtomIdx()], pos[b.GetEndAtomIdx()]) for b in mol.GetBonds()]
    bond_px = sum(math.hypot(a[0] - b[0], a[1] - b[1]) for a, b in segs) / max(len(segs), 1)
    discs = [(pos[a.GetIdx()], 0.34 * bond_px) for a in mol.GetAtoms() if a.GetSymbol() != "C"]        # O / N / P 的字
    if ill.sn_assumed:
        discs += [(pos[i], SN_RADIUS * bond_px * 0.8) for i, _ in ill.sn_atoms]
    else:
        discs += [(pos[i], 0.1 * bond_px) for i, _ in ill.sn_atoms]
    drawer.SetFontSize(SN_FONT)
    marks, marks_boxes = [], []
    for i, label in ill.sn_atoms:
        w, h = 0.6 * SN_FONT * len(label) + 2, SN_FONT * 0.9
        px, py = pos[i]
        best = None
        for step in range(8):
            r = (0.25 + 0.1 * step) * bond_px + w / 2 * 0.6
            for k in range(24):
                ang = 2 * math.pi * k / 24
                cx, cy = px + r * math.cos(ang), py + r * math.sin(ang)
                box = (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
                gap = _box_gap(box, segs, discs)
                if any(box[0] < q[2] + 2 and q[0] < box[2] + 2 and box[1] < q[3] + 1 and q[1] < box[3] + 1 for q in marks_boxes):
                    continue                                 # 两个标签不重叠
                near = {j: math.hypot(max(box[0] - q[0], 0, q[0] - box[2]), max(box[1] - q[1], 0, q[1] - box[3])) for j, q in pos.items()}
                stray = max(0.0, near[i] - min(d for j, d in near.items() if j != i) + 2)        # 离别的原子比离自己的碳还近：读起来像标在别处
                cost = r + SN_CROWD * max(0.0, SN_CLEAR - gap) + SN_STRAY * stray            # 离得近是好事，但压到键上、像标在别处都要付代价
                if best is None or cost < best[0]:
                    best = (cost, cx, cy, step, box)
        gap, cx, cy, _, box = best
        marks_boxes.append(box)
        marks.append((label, cx, cy))
    drawer.SetFillPolys(True)
    drawer.SetColour(MARK_A)
    drawer.DrawEllipse(Point2D(0, 0), Point2D(0.1, 0.1), True)
    for label, cx, cy in marks:
        drawer.DrawString(label, Point2D(cx, cy), 0, True)
    drawer.SetColour(MARK_B)
    drawer.DrawEllipse(Point2D(0, 0), Point2D(0.1, 0.1), True)


def _sn_label_colour(svg, ill):
    """sn 标签的字（两个记号之间）换成颜色：sn 位置是假设的 -> 品红深色，否则（只标字）和别的字同色（后面统一换成次要文字色）；去掉记号。"""
    a, b = (re.escape("#%02X%02X%02X" % tuple(round(255 * c) for c in m)) for m in (MARK_A, MARK_B))
    pat = re.compile(r"<ellipse[^>]*fill:%s[^>]*/>\n(.*?)<ellipse[^>]*fill:%s[^>]*/>\n" % (a, b), re.S)
    return pat.sub(lambda m: m.group(1).replace("fill='#000000'", "fill='%s'" % SN_INK) if ill.sn_assumed else m.group(1), svg)


def illustration_svg(ill):
    """Illustration -> SVG 字符串。画布按分子的长宽比定，图下留一行（或几行）色标。"""
    mol = Chem.Mol(ill.mol)
    Chem.rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    xs = [conf.GetAtomPosition(i).x for i in range(mol.GetNumAtoms())]
    ys = [conf.GetAtomPosition(i).y for i in range(mol.GetNumAtoms())]
    ext_w, ext_h = max(xs) - min(xs), max(ys) - min(ys)
    width = int(min(MAX_W, max(MIN_W, ext_w * UNIT_PX + 2 * PAD)))
    scale = (width - 2 * PAD) / max(ext_w, 1e-6)
    height = int(max(MIN_H, ext_h * scale + 2 * PAD))
    rows = _legend_rows(_entries(ill), width)
    legend_h = LEGEND_ROW * len(rows) + (10 if rows else 0)

    drawer = depict.svg_drawer(width, height + legend_h)
    opts = drawer.drawOptions()
    opts.highlightRadius = 0.3
    opts.padding = 0.03
    opts.baseFontSize = 0.72
    opts.highlightBondWidthMultiplier = 7
    if rows:
        opts.legendFraction = legend_h / (height + legend_h)
    atoms, bonds = _highlights(ill)
    radii = {i: SN_RADIUS for i, _ in ill.sn_atoms} if ill.sn_assumed else {}
    drawer.DrawMolecule(mol, legend=" " if rows else "", highlightAtoms=list(atoms), highlightAtomColors=atoms,
                        highlightBonds=list(bonds), highlightBondColors=bonds, highlightAtomRadii=radii)
    _sn_labels(drawer, mol, ill)
    drawer.SetFontSize(LEGEND_FONT)
    for r, row in enumerate(rows):
        y = height + 10 + LEGEND_ROW * r + LEGEND_ROW / 2
        for x, color, label in row:
            drawer.SetFillPolys(True)
            drawer.SetColour(color)
            drawer.DrawEllipse(Point2D(x, y - SWATCH_R), Point2D(x + 2 * SWATCH_R, y + SWATCH_R), True)
            drawer.DrawString(label, Point2D(x + 2 * SWATCH_R + 8, y), 1, True)
    drawer.FinishDrawing()
    # DrawString 的文字固定画成黑色（SetColour 和各种 colour 选项都不管它），而分子的原子标签用的是调色板颜色，所以整张图里 #000000 只有色标文字：换成次要文字色
    svg = _sn_label_colour(drawer.GetDrawingText(), ill)
    return svg.replace("fill='#000000'", f"fill='{theme.MUTED}'")
