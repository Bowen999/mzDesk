"""示意结构的画法（RDKit SVG）：猜出来的部分高亮，分子自动横排以适应宽卡片。

颜色用主题色系（蓝 / 青 / 紫 + 品红的浅色调，HSL 亮度均 ≥ 0.72），不用琥珀、珊瑚红：强调色留给警告和报错。
四色亮度一致处于 0.73–0.80，深色主题下前端 darkColors 会统一压暗为柔和深色光晕，不冲淡白键与 OH 标签。
前端页面使用结构化 legend_items() 渲染 HTML 图例；直接调用 illustration_svg(ill) 默认仍可附带居中 SVG 色标（legend=True）。
"""
import math
import re

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Geometry import Point2D

from mzdesk.shared import colors as theme, depict

HL_DB = theme._rgb(theme.DATA_BLUE, 0.50)        # 默认 C=C 位置（#95ACE7，L=0.745；深色下统一转为柔和深蓝光晕）
HL_FG = theme._rgb(theme.DATA_TEAL, 0.60)        # 默认官能团位置（#A5D0CB，L=0.731；深色下不冲淡 OH 标签）
HL_SPLIT = theme._rgb(theme.DATA_VIOLET, 0.55)   # 按默认规则拆出来的链（#C0B3E3，L=0.796；只标原子，不描键）
SN_HUE = "#C03C9A"                               # sn 位置：品红（蓝 / 青 / 紫之外的另一个色相；离琥珀、珊瑚红也远，那两个留给警告）
SN_INK = "#AD2E8C"                               # "sn-1" 之类的字：浅底对比度 5.9:1，深底（darkColors -> #C66DAE）对比度 5.1:1
HL_SN = theme._rgb(SN_HUE, 0.50)                 # 甘油碳上的高亮（#DF9DCC，L=0.745）
KEY = (("db", HL_DB, "C=C position assumed"), ("fg", HL_FG, "Group position assumed"), ("split", HL_SPLIT, "Chains split by default rule"),
       ("sn", HL_SN, "sn position assumed"))

UNIT_PX = 16                  # 每个坐标单位（1.5 = 一个键长）的目标像素数
MIN_W, MAX_W, MIN_H, MAX_H = 420, 920, 150, 380
PAD = 18
LEGEND_FONT, LEGEND_ROW, SWATCH_R, ENTRY_GAP = 13, 24, 5.5, 24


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


def _rgb_hex(rgb):
    """RDKit (r, g, b) in 0..1 -> '#RRGGBB' matching MolDraw2DSVG's 8-bit truncation."""
    return "#%02X%02X%02X" % tuple(int(255 * c) for c in rgb)


def _active_keys(ill):
    used = {"db": ill.db_atoms, "fg": ill.fg_atoms, "split": ill.split_atoms, "sn": ill.sn_atoms if ill.sn_assumed else []}
    return [(name, color, label) for name, color, label in KEY if used[name]]


def _entries(ill):
    return [(color, label) for _, color, label in _active_keys(ill)]


def legend_items(ill):
    """Structured legend payload for frontend HTML rendering: [{"key", "color", "label"}, ...]."""
    return [{"key": name, "color": _rgb_hex(color), "label": label} for name, color, label in _active_keys(ill)]


def _label_px(label, font_px=LEGEND_FONT):
    """Approximate proportional width of RDKit DrawString text (narrow glyphs like l/i/t take far less width than m/w/=)."""
    units = 0.0
    for ch in label:
        if ch in "iltfrj1I|":
            units += 0.28
        elif ch == " ":
            units += 0.30
        elif ch in "mwMW=":
            units += 0.72
        else:
            units += 0.52
    return font_px * units


def _legend_rows(entries, width):
    """色标按宽度折行并每行水平居中；宽度按比例字符宽估（路径文字，没有现成的量宽接口）。"""
    grouped, row, x = [], [], 0.0
    max_row = max(1.0, width - 2 * PAD)
    for color, label in entries:
        w = 2 * SWATCH_R + 8 + _label_px(label, LEGEND_FONT)
        if row and x + ENTRY_GAP + w > max_row:
            grouped.append((row, x))
            row, x = [], 0.0
        row.append((color, label, w))
        x = w if len(row) == 1 else x + ENTRY_GAP + w
    if row:
        grouped.append((row, x))
    out = []
    for items, row_w in grouped:
        cur = max(float(PAD), (width - row_w) / 2.0)
        positioned = []
        for color, label, w in items:
            positioned.append((cur, color, label))
            cur += w + ENTRY_GAP
        out.append(positioned)
    return out


def _rot2d(coords, theta):
    c, s = math.cos(theta), math.sin(theta)
    return [(x * c - y * s, x * s + y * c) for x, y in coords]


def _bbox(coords):
    xs = [p[0] for p in coords]
    ys = [p[1] for p in coords]
    return max(xs) - min(xs), max(ys) - min(ys)


def _orient_landscape(mol):
    """Proper SO(2) 2D rotation (det=+1, preserves chirality and E/Z stereo): align horizontally for wide cards, with polar headgroup on top (+y)."""
    conf = mol.GetConformer()
    n = mol.GetNumAtoms()
    if n < 2:
        return
    coords = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in range(n)]
    mx = sum(x for x, _ in coords) / n
    my = sum(y for _, y in coords) / n
    centered = [(x - mx, y - my) for x, y in coords]
    # 1. Align PCA principal axis horizontally if RDKit left it notably off-axis
    cxx = sum(x * x for x, _ in centered)
    cyy = sum(y * y for _, y in centered)
    cxy = sum(x * y for x, y in centered)
    pca = 0.5 * math.atan2(2 * cxy, cxx - cyy)
    if abs(pca) > 0.05:
        centered = _rot2d(centered, -pca)
    # 2. Snap to crisp 30° multiples maximizing width/height (keep 0° unless a 30° multiple improves aspect >= 5%)
    w0, h0 = _bbox(centered)
    best_asp = w0 / max(h0, 1e-6)
    best_th = 0.0
    for deg in (30, 60, 90, 120, 150):
        th = math.radians(deg)
        w, h = _bbox(_rot2d(centered, th))
        asp = w / max(h, 1e-6)
        if asp > best_asp * 1.05:
            best_asp, best_th = asp, th
    if best_th:
        centered = _rot2d(centered, best_th)
    # Edge-case fallback: if still portrait, search 5° increments
    w, h = _bbox(centered)
    if w < h:
        best_asp, best_th = w / max(h, 1e-6), 0.0
        for deg in range(5, 180, 5):
            th = math.radians(deg)
            rw, rh = _bbox(_rot2d(centered, th))
            asp = rw / max(rh, 1e-6)
            if asp > best_asp:
                best_asp, best_th = asp, th
        if best_th:
            centered = _rot2d(centered, best_th)
    # 3. Deterministic upright orientation (180° proper rotation): polar headgroup (P/N/S, else heteroatoms) at top (+y in conformer = top of SVG)
    core = [i for i in range(n) if mol.GetAtomWithIdx(i).GetSymbol() in ("P", "N", "S")]
    if not core:
        core = [i for i in range(n) if mol.GetAtomWithIdx(i).GetSymbol() != "C"]
    ys = [y for _, y in centered]
    mid_y = (min(ys) + max(ys)) / 2.0
    if core:
        hy = sum(centered[i][1] for i in core) / len(core)
        if hy < mid_y - 0.15:
            centered = [(-x, -y) for x, y in centered]
    for i, (x, y) in enumerate(centered):
        conf.SetAtomPosition(i, (x, y, 0.0))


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


def _sn_labels(drawer, mol, ill, *, width=None, height=None):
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
    sn_font = max(10.0, min(float(SN_FONT), bond_px * 0.65))
    drawer.SetFontSize(sn_font)
    marks, marks_boxes = [], []
    for i, label in ill.sn_atoms:
        w, h = 0.6 * sn_font * len(label) + 2, sn_font * 0.9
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
                clip = 0.0
                if width is not None and height is not None:
                    clip = max(0.0, 4.0 - box[0]) + max(0.0, box[2] - (width - 4.0)) + max(0.0, 4.0 - box[1]) + max(0.0, box[3] - (height - 4.0))
                cost = r + SN_CROWD * max(0.0, SN_CLEAR - gap) + SN_STRAY * stray + 20.0 * clip  # 离得近是好事，但压到键上、像标在别处或出界都要付代价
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
    """sn 标签的字（两个记号之间）换成颜色：sn 位置是假设的 -> 品红深色，否则（只标字）用次要文字色；去掉记号。
    RDKit 在 legend='' 时不会把文字画笔重置为黑色，可能沿用最后一个杂原子的颜色，因此统一替换两个记号之间的所有 fill。"""
    a, b = (re.escape("#%02X%02X%02X" % tuple(round(255 * c) for c in m)) for m in (MARK_A, MARK_B))
    pat = re.compile(r"<ellipse[^>]*fill:%s[^>]*/>\n(.*?)<ellipse[^>]*fill:%s[^>]*/>\n" % (a, b), re.S)
    colour = SN_INK if ill.sn_assumed else theme.MUTED
    return pat.sub(lambda m: re.sub(r"fill='#[0-9A-Fa-f]{6}'", f"fill='{colour}'", m.group(1)), svg)


def illustration_svg(ill, *, legend: bool = True):
    """Illustration -> SVG 字符串。分子旋转至横向且极性头基朝上；画布按长宽比自适应并限制最大高度；legend=True 时图下附居中色标。"""
    mol = Chem.Mol(ill.mol)
    rdDepictor.Compute2DCoords(mol)
    _orient_landscape(mol)
    conf = mol.GetConformer()
    xs = [conf.GetAtomPosition(i).x for i in range(mol.GetNumAtoms())]
    ys = [conf.GetAtomPosition(i).y for i in range(mol.GetNumAtoms())]
    ext_w, ext_h = max(xs) - min(xs), max(ys) - min(ys)
    scale = min(
        UNIT_PX,
        (MAX_W - 2 * PAD) / max(ext_w, 1e-6),
        (MAX_H - 2 * PAD) / max(ext_h, 1e-6),
    )
    width = int(round(max(MIN_W, ext_w * scale + 2 * PAD)))
    height = int(round(max(MIN_H, ext_h * scale + 2 * PAD)))
    rows = _legend_rows(_entries(ill), width) if legend else []
    legend_h = LEGEND_ROW * len(rows) + (10 if rows else 0)

    drawer = depict.svg_drawer(width, height + legend_h)
    opts = drawer.drawOptions()
    opts.highlightRadius = 0.3
    opts.padding = 0.04
    opts.baseFontSize = 0.72
    opts.highlightBondWidthMultiplier = 7
    if rows:
        opts.legendFraction = legend_h / (height + legend_h)
    atoms, bonds = _highlights(ill)
    radii = {i: SN_RADIUS for i, _ in ill.sn_atoms} if ill.sn_assumed else {}
    drawer.DrawMolecule(mol, legend=" " if rows else "", highlightAtoms=list(atoms), highlightAtomColors=atoms,
                        highlightBonds=list(bonds), highlightBondColors=bonds, highlightAtomRadii=radii)
    _sn_labels(drawer, mol, ill, width=width, height=height)
    if rows:
        drawer.SetFontSize(LEGEND_FONT)
        for r, row in enumerate(rows):
            y = height + 10 + LEGEND_ROW * r + LEGEND_ROW / 2
            for x, color, label in row:
                drawer.SetFillPolys(True)
                drawer.SetColour(color)
                drawer.DrawEllipse(Point2D(x, y - SWATCH_R), Point2D(x + 2 * SWATCH_R, y + SWATCH_R), True)
                drawer.DrawString(label, Point2D(x + 2 * SWATCH_R + 8, y), 1, True)
    drawer.FinishDrawing()
    # DrawString 的文字固定画成黑色（SetColour 和各种 colour 选项都不管它），而分子的原子标签用的是调色板颜色，所以整张图里 #000000 只有 sn 标签与色标文字：换成次要文字色
    svg = _sn_label_colour(drawer.GetDrawingText(), ill)
    return svg.replace("fill='#000000'", f"fill='{theme.MUTED}'")
