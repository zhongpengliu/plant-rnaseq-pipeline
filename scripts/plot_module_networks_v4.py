#!/usr/bin/env python3
"""WGCNA module networks, version 4: concentric-ring layout.

Official v22 entry: plot already-exported Cytoscape tables into
results/wgcna/cytoscape_figures/. Scientific export parameters are not
changed. The original cytoscape/{module}/block_001 tables are read-only.
"""
from __future__ import annotations

import argparse
import math
import shutil
from pathlib import Path

import colorsys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, to_hex, to_rgb
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch
from PIL import Image, ImageDraw, ImageFont

MODULES = ["tan", "green", "darkolivegreen", "lightcyan", "skyblue3", "darkgrey"]

MODULE_HEX = {
    "tan": "#C4A574",
    "green": "#3B8C4A",
    "darkolivegreen": "#556B2F",
    "lightcyan": "#4F9EA8",
    "skyblue3": "#5B94BF",
    "darkgrey": "#5E5E5E",
}

EXPORT_DIR = Path(".")
FIG_DIR = Path(".")
FONT_DIR = Path(".")
FONT_REG = FONT_DIR / "texgyretermes-regular.otf"
FONT_BOLD = FONT_DIR / "texgyretermes-bold.otf"
FONT_CJK = Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
FONT_CJK_BOLD = Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc")

DPI = 300
FIGSIZE = 8.8
MAX_EDGES = 6000
# Slightly below 6000 if a first pass looks like a black smear; raised if sparse.

# 3 visual bands (内核 / 中圈 / 外圈), implemented as packed sub-rings
# so the core has no hollow gap (1 + 6 + 12 = 19, within the requested 12–20).
SEED = 20261125

# 6 layers fill the disk (内核 1+6+12=19, then two intermediate rings, then outer).
# Explicit radii are set later so the previous hollow "moat" is filled.
RING_PLAN = {
    200: [1, 6, 12, 24, 48, 109],
    167: [1, 6, 12, 22, 40, 86],
}
# Target ring radii after scaling (outer ring = 1). Chosen so consecutive
# rings nearly fill the disk, with modest gaps for intermediate labels.
RING_RADII = {
    6: [0.0, 0.180, 0.345, 0.540, 0.755, 1.000],
}
RING_BAND = ["center", "inner", "inner2", "mid_inner", "middle", "outer"]
BAND_CN = {
    "center": "中心",
    "inner": "内核内环",
    "inner2": "内核外环",
    "mid_inner": "次中圈",
    "middle": "中圈",
    "outer": "外圈",
}
# Relative size preference within the clearance budget of each ring.
BAND_SIZE = {
    "center": 1.00,
    "inner": 0.78,
    "inner2": 0.58,
    "mid_inner": 0.44,
    "middle": 0.34,
    "outer": 0.22,
}


def shade(hex_color: str, sat_scale: float, val_target: float) -> str:
    r, g, b = to_rgb(hex_color)
    h, s, v = colorsys.rgb_to_hsv(r, g, b)
    return to_hex(colorsys.hsv_to_rgb(h, min(1.0, max(0.0, s * sat_scale)), val_target))


def module_cmap(hex_color: str) -> LinearSegmentedColormap:
    pale = shade(hex_color, 0.28, 0.94)
    mid = hex_color
    dark = shade(hex_color, 1.15, 0.42)
    return LinearSegmentedColormap.from_list("mod", [pale, mid, dark], N=256)


def fp(path: Path | str, size: float, *, weight: str | None = None) -> font_manager.FontProperties:
    return font_manager.FontProperties(fname=str(path), size=size)


def setup_fonts() -> None:
    for path in (FONT_REG, FONT_BOLD):
        if not Path(path).is_file():
            raise FileNotFoundError(f"Times-compatible font missing: {path}")
        try:
            font_manager.fontManager.addfont(str(path))
        except Exception:
            pass
    plt.rcParams.update({
        "font.family": "TeX Gyre Termes",
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.bbox": "standard",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.facecolor": "white",
    })


def load_module(module: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    base = EXPORT_DIR / module / "block_001"
    nodes = pd.read_csv(base / "nodes.tsv", sep="\t")
    edges = pd.read_csv(base / "edges.tsv", sep="\t")
    nodes["gene_id"] = nodes["nodeName"].astype(str)
    nodes["abs_kME"] = nodes["kME"].astype(float).abs()
    nodes = nodes.sort_values(
        ["abs_kME", "gene_id"], ascending=[False, True], kind="mergesort"
    ).reset_index(drop=True)
    return nodes, edges


def assign_rings(nodes: pd.DataFrame) -> tuple[pd.DataFrame, list[int]]:
    n = len(nodes)
    if n not in RING_PLAN:
        rest = n - 19
        n_outer = min(110, max(rest - 70, int(round(rest * 0.58))))
        n_mid = rest - n_outer
        n_mid_inner = min(24, max(18, n_mid // 3))
        n_mid = n_mid - n_mid_inner
        plan = [1, 6, 12, n_mid_inner, n_mid, n_outer]
        if sum(plan) != n or min(plan) <= 0:
            raise ValueError(f"Cannot build ring plan for n={n}")
    else:
        plan = list(RING_PLAN[n])
    if sum(plan) != n:
        raise ValueError(f"Ring plan {plan} does not sum to {n}")

    tbl = nodes.copy()
    bands, ring_ix, ring_slot, ring_n = [], [], [], []
    rng = np.random.RandomState(SEED)
    for k, count in enumerate(plan):
        slots = np.arange(count)
        # Shuffle angles within the ring so |kME| does not sweep clockwise.
        if count > 1:
            rng.shuffle(slots)
        for j, slot in enumerate(slots):
            bands.append(RING_BAND[k])
            ring_ix.append(k)
            ring_slot.append(int(slot))
            ring_n.append(count)
    tbl["band"] = bands
    tbl["ring"] = ring_ix
    tbl["ring_slot"] = ring_slot
    tbl["ring_n"] = ring_n
    tval = (tbl["abs_kME"] - tbl["abs_kME"].min()) / (
        tbl["abs_kME"].max() - tbl["abs_kME"].min() + 1e-12
    )
    tbl["kME_t"] = tval
    base = tbl["band"].map(BAND_SIZE).astype(float)
    local = []
    for k, count in enumerate(plan):
        sl = tbl.loc[tbl["ring"] == k, "kME_t"]
        lo, hi = sl.min(), sl.max()
        local.append((sl - lo) / (hi - lo + 1e-12))
    tbl["t_band"] = pd.concat(local).sort_index()
    tbl["size_rel"] = base * (0.92 + 0.14 * tbl["t_band"])
    return tbl, plan


def concentric_positions(tbl: pd.DataFrame, plan: list[int]) -> pd.DataFrame:
    """Place nodes on preset concentric radii that fill the unit disk."""
    n_rings = len(plan)
    if n_rings in RING_RADII:
        radii = list(RING_RADII[n_rings])
    else:
        radii = [0.0] + [i / (n_rings - 1) for i in range(1, n_rings)]
        # keep outer at 1
        radii[-1] = 1.0

    xs = np.zeros(len(tbl))
    ys = np.zeros(len(tbl))
    for k, count in enumerate(plan):
        r = radii[k]
        offset = -math.pi / 2.0
        if k % 2 == 0 and k > 0:
            offset += math.pi / count
        mask = tbl["ring"] == k
        for idx in tbl.index[mask]:
            j = int(tbl.at[idx, "ring_slot"])
            ang = offset + 2.0 * math.pi * j / count
            xs[idx] = r * math.cos(ang)
            ys[idx] = r * math.sin(ang)

    # Desired radii decrease from core to rim (do NOT grow a ring just
    # because its angular slot is wide). Then cap by actual clearance.
    TARGET_R = {
        "center": 0.098,
        "inner": 0.074,
        "inner2": 0.050,
        "mid_inner": 0.035,
        "middle": 0.0255,
        "outer": 0.0165,
    }
    r_node = np.zeros(len(tbl))
    size_rel = tbl["size_rel"].to_numpy()
    max_allowed = []
    for k, count in enumerate(plan):
        r = radii[k]
        if count <= 1:
            circ = 0.16
        else:
            chord = 2.0 * r * math.sin(math.pi / count) if r > 0 else 0.16
            circ = 0.5 * chord - 0.004
        rad_clear = []
        if k > 0:
            rad_clear.append((radii[k] - radii[k - 1]) * 0.42)
        if k < n_rings - 1:
            rad_clear.append((radii[k + 1] - radii[k]) * 0.38)
        rad = min(rad_clear) if rad_clear else circ
        max_allowed.append(max(0.012, min(circ, rad)))

    for k, count in enumerate(plan):
        sl = tbl["ring"] == k
        band = RING_BAND[k]
        target = TARGET_R[band]
        rel = size_rel[sl]
        # size_rel already includes a small within-band |kME| term
        desired = target * (rel / (BAND_SIZE[band] * 1.06 + 1e-12))
        cap = 0.92 * max_allowed[k]
        r_node[sl] = np.minimum(desired, cap)

    out = tbl.copy()
    out["x"] = xs
    out["y"] = ys
    out["r_node"] = r_node
    out["ring_radius"] = out["ring"].map({k: radii[k] for k in range(n_rings)})
    return out


def select_edges(edges: pd.DataFrame, ids: set[str], max_edges: int) -> pd.DataFrame:
    sub = edges[
        edges["fromNode"].astype(str).isin(ids) & edges["toNode"].astype(str).isin(ids)
    ].copy()
    sub = sub[sub["fromNode"].astype(str) != sub["toNode"].astype(str)]
    sub = sub.sort_values(
        ["weight", "fromNode", "toNode"], ascending=[False, True, True], kind="mergesort"
    )
    if len(sub) > max_edges:
        sub = sub.head(max_edges)
    return sub.reset_index(drop=True)


def radial_text(ax, x, y, text, font, color="#1A1A1A", zorder=10):
    angle = math.degrees(math.atan2(y, x))
    if -90.0 <= angle <= 90.0:
        rot, ha = angle, "left"
    else:
        rot, ha = angle + 180.0, "right"
    ax.text(
        x, y, text,
        fontproperties=font,
        color=color,
        rotation=rot,
        rotation_mode="anchor",
        ha=ha, va="center",
        zorder=zorder,
        clip_on=False,
    )


def plot_module(module: str, nodes: pd.DataFrame, edges: pd.DataFrame, out_dir: Path) -> dict:
    base = MODULE_HEX[module]
    cmap = module_cmap(base)
    dark = shade(base, 1.20, 0.32)
    ids = set(nodes["gene_id"])
    eplot = select_edges(edges, ids, MAX_EDGES)

    out_dir.mkdir(parents=True, exist_ok=True)
    nodes_out = out_dir / "nodes_for_plot.tsv"
    edges_out = out_dir / "edges_for_plot.tsv"
    # Keep a stable column set for reuse.
    cols_n = [
        "gene_id", "kME", "abs_kME", "kME_t", "band", "ring", "ring_slot",
        "ring_n", "x", "y", "r_node", "ring_radius",
    ]
    nodes[cols_n].to_csv(nodes_out, sep="\t", index=False)
    eplot[["fromNode", "toNode", "weight"]].to_csv(edges_out, sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(FIGSIZE, FIGSIZE), facecolor="white")
    ax.set_facecolor("white")
    ax.set_aspect("equal")
    ax.axis("off")

    # Pale circular wash under the disk of nodes (slightly past the outer ring).
    wash_r = 1.0 + float(nodes.loc[nodes["band"] == "outer", "r_node"].max()) + 0.03
    wash = Ellipse(
        (0.0, 0.0), 2 * wash_r, 2 * wash_r,
        facecolor=base, edgecolor="none", alpha=0.055, zorder=0,
    )
    ax.add_patch(wash)

    # Edges: very thin, light gray, semi-transparent straight segments.
    pos = {gid: (x, y) for gid, x, y in zip(nodes["gene_id"], nodes["x"], nodes["y"])}
    segs = []
    for a, b in zip(eplot["fromNode"].astype(str), eplot["toNode"].astype(str)):
        if a in pos and b in pos:
            segs.append([pos[a], pos[b]])
    edge_color = (0.28, 0.28, 0.28, 0.085)
    lc = LineCollection(
        segs,
        colors=[edge_color],
        linewidths=0.20,
        linestyles="solid",
        capstyle="butt",
        joinstyle="miter",
        zorder=1,
        rasterized=False,
    )
    ax.add_collection(lc)

    # Nodes: shade and size already follow |kME|. Subtle drop shadow, thin white rim.
    for _, row in nodes.iterrows():
        x, y, rr, t = row["x"], row["y"], row["r_node"], row["kME_t"]
        face = cmap(t)
        ax.add_patch(Circle(
            (x + 0.006, y - 0.006), rr,
            facecolor="black", edgecolor="none", alpha=0.07, zorder=2,
        ))
        ax.add_patch(Circle(
            (x, y), rr,
            facecolor=face, edgecolor="white", linewidth=0.55, zorder=3,
        ))

    # Labels.
    # On-node (内核): center / inner / inner2.
    on_node_size = {"center": 6.2, "inner": 5.2, "inner2": 4.35}
    stroke = {"center": 1.35, "inner": 1.15, "inner2": 0.95}
    for band, fsz in on_node_size.items():
        sub = nodes[nodes["band"] == band]
        font = fp(FONT_BOLD if band == "center" else FONT_REG, fsz)
        for _, row in sub.iterrows():
            txt = ax.text(
                row["x"], row["y"], row["gene_id"],
                fontproperties=font,
                color="#111111",
                ha="center", va="center",
                zorder=5,
                clip_on=False,
            )
            txt.set_path_effects([
                pe.withStroke(linewidth=stroke[band], foreground="white", capstyle="round")
            ])

    # Intermediate rings: radial labels just outside each node.
    inter_fonts = {"mid_inner": fp(FONT_REG, 4.25), "middle": fp(FONT_REG, 4.40)}
    inter_gap = {"mid_inner": 0.010, "middle": 0.012}
    for band, font in inter_fonts.items():
        sub = nodes[nodes["band"] == band]
        gap = inter_gap[band]
        for _, row in sub.iterrows():
            x, y, rr = row["x"], row["y"], row["r_node"]
            r = math.hypot(x, y)
            if r < 1e-9:
                continue
            ux, uy = x / r, y / r
            px, py = x + ux * (rr + gap), y + uy * (rr + gap)
            radial_text(ax, px, py, row["gene_id"], font, color="#1A1A1A", zorder=6)

    # Outer: radial caption ring just outside the disk.
    outer_font = fp(FONT_REG, 4.55)
    outer = nodes[nodes["band"] == "outer"]
    for _, row in outer.iterrows():
        x, y, rr = row["x"], row["y"], row["r_node"]
        r = math.hypot(x, y)
        ux, uy = x / r, y / r
        px, py = x + ux * (rr + 0.016), y + uy * (rr + 0.016)
        radial_text(ax, px, py, row["gene_id"], outer_font, color="#222222", zorder=6)

    # Title: module name only, Times-compatible, above the disk.
    # Outer labels of 10-char ~0.12 data units; title sits clear of them.
    title_y = 1.0 + 0.22
    ax.text(
        0.0, title_y, module,
        fontproperties=fp(FONT_BOLD, 17.5),
        color=dark,
        ha="center", va="bottom",
        zorder=8,
        clip_on=False,
    )

    # Minimal |kME| legend, bottom center, unobtrusive.
    leg_y = -1.0 - 0.20
    legend_ts = [0.95, 0.55, 0.12]
    legend_rs = [0.028, 0.022, 0.016]
    labels_l = ["high |kME|", "", "low |kME|"]
    xs_l = [-0.22, 0.0, 0.22]
    for x, t, rr, lab in zip(xs_l, legend_ts, legend_rs, labels_l):
        ax.add_patch(Circle(
            (x, leg_y), rr,
            facecolor=cmap(t), edgecolor="white", linewidth=0.5, zorder=8, clip_on=False,
        ))
        if lab:
            ax.text(
                x, leg_y - 0.055, lab,
                fontproperties=fp(FONT_REG, 6.2),
                color="#444444", ha="center", va="top", zorder=8, clip_on=False,
            )

    # Limits: leave room for title, outer labels and tiny legend.
    lim = 1.42
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-1.36, 1.48)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.03, top=0.97)

    png = out_dir / f"{module}_network.png"
    pdf = out_dir / f"{module}_network.pdf"
    fig.savefig(png, dpi=DPI, facecolor="white")
    fig.savefig(pdf, dpi=DPI, facecolor="white")
    plt.close(fig)

    plan = [int((nodes["ring"] == k).sum()) for k in sorted(nodes["ring"].unique())]
    return {
        "module": module,
        "n_nodes": int(len(nodes)),
        "n_edges": int(len(eplot)),
        "n_labels": int(len(nodes)),
        "n_exported_edges": int(len(edges)),
        "ring_plan": plan,
        "ring_plan_str": "+".join(str(x) for x in plan),
        "kernel": int((nodes["band"].isin(["center", "inner", "inner2"])).sum()),
        "mid_inner": int((nodes["band"] == "mid_inner").sum()),
        "middle": int((nodes["band"] == "middle").sum()),
        "outer": int((nodes["band"] == "outer").sum()),
        "abs_kME_min": float(nodes["abs_kME"].min()),
        "abs_kME_max": float(nodes["abs_kME"].max()),
        "png": str(png),
        "pdf": str(pdf),
        "png_w": int(Image.open(png).size[0]),
        "png_h": int(Image.open(png).size[1]),
        "font_regular": str(FONT_REG),
        "font_bold": str(FONT_BOLD),
    }


def make_collage(fig_dir: Path, modules: list[str]) -> Path:
    images = []
    for m in modules:
        im = Image.open(fig_dir / m / f"{m}_network.png").convert("RGB")
        images.append(im)
    w, h = images[0].size
    # Downscale each cell slightly so the collage stays manageable, still sharp.
    # Keep native resolution and tile 2x3 — 3*w may be huge (~7900 px).
    # Scale cells to 1400 px wide.
    cell_w = 1400
    cell_h = int(round(h * cell_w / w))
    cells = [im.resize((cell_w, cell_h), Image.Resampling.LANCZOS) for im in images]
    pad = 24
    header = 90
    cols, rows = 3, 2
    W = cols * cell_w + (cols + 1) * pad
    H = header + rows * cell_h + (rows + 1) * pad
    canvas = Image.new("RGB", (W, H), "white")
    draw = ImageDraw.Draw(canvas)
    # Header in CJK; module names already sit on each panel in Termes.
    try:
        font_h = ImageFont.truetype(str(FONT_CJK_BOLD if FONT_CJK_BOLD.is_file() else FONT_CJK), 36)
    except Exception:
        font_h = ImageFont.load_default()
    title = "六个模块的共表达网络（第4版）"
    # Center the title.
    bbox = draw.textbbox((0, 0), title, font=font_h)
    tw = bbox[2] - bbox[0]
    draw.text(((W - tw) / 2, 24), title, fill="#222222", font=font_h)
    for i, im in enumerate(cells):
        r, c = divmod(i, cols)
        x = pad + c * (cell_w + pad)
        y = header + pad + r * (cell_h + pad)
        canvas.paste(im, (x, y))
    out = fig_dir / "六模块对照.png"
    canvas.save(out, "PNG", dpi=(300, 300))
    return out


def write_readme(fig_dir: Path, rows: list[dict]) -> None:
    font_reg = FONT_REG.name
    font_bold = FONT_BOLD.name
    lines = [
        "# WGCNA 模块网络图（第4版）",
        "",
        "本目录为第4版出图结果。只使用已经导出的 Cytoscape 节点/边表绘图，没有改分析流程、没有重跑 WGCNA、没有改科学参数，也没有覆盖第1–3版图或原始 `cytoscape/{module}/block_001` 表。",
        "",
        "## 版式",
        "",
        "按用户提供的多层同心环参考图学习**结构**（不抄参考图的红–橙色带，也不使用其中的基因名）：",
        "",
        "- 全部节点收在一个圆盘内，按 |kME| 从高到低分成内核、中圈、外圈，等角度紧密排布，不用力导向。",
        "- 内核为经典密铺：中心 1 个最大最深的枢纽，其外 6 个、再外 12 个（共 19 个，落在建议的 12–20 个范围内），避免中心出现空洞。内核之外再设次中圈、中圈，把圆盘铺满，避免只剩一圈中点而中间空出一圈“护城河”。",
        "- 中圈中等大小与深度；其余基因在最外圈，更小、更浅。",
        "- 几乎全部节点都有标签，使用原始基因 ID。内核短字号写在节点上；中圈、外圈标签在节点外侧沿径向排列，形成干净的字幕圈，不用长引线。",
        "- 边为节点之间权重最高的一批 TOM 边（目标约 4000–8000 条），极细、浅灰、半透明直线，追求丝绒质感，而不是第2、3版的稀疏上限。",
        "- 白底，加上模块浅色圆形晕底。标题仅为模块名。图例只保留极简的 high / low |kME| 三点示意。",
        "",
        "## 颜色与字体",
        "",
        "节点颜色与浅色晕底沿用第2、3版的模块本色（green 已降饱和，lightcyan 已加深），深浅和面积随该模块内 |kME| 变化：中心最深最大，外圈更浅更小。不使用参考图的红–橙渐变，也不使用 viridis。",
        "",
        "模块本色：",
        "",
        "| 模块 | 颜色 |",
        "| --- | --- |",
        "| tan | `#C4A574` |",
        "| green | `#3B8C4A` |",
        "| darkolivegreen | `#556B2F` |",
        "| lightcyan | `#4F9EA8` |",
        "| skyblue3 | `#5B94BF` |",
        "| darkgrey | `#5E5E5E` |",
        "",
        f"本环境没有正版 Times New Roman，也无法安装 `ttf-mscorefonts-installer`（box 无 apt 写权限）。按约定改用度量接近的 Times 兼容体 **TeX Gyre Termes**（GUST 官方发布，Times 风格）。",
        "",
        f"- 正体：`fonts/{font_reg}`（源文件 `/workspace/wgcna_78027/fonts/{font_reg}`，来自 https://www.gust.org.pl/projects/e-foundry/tex-gyre/termes/qtm2.004otf.zip）",
        f"- 粗体：`fonts/{font_bold}`",
        "- PDF 使用 `pdf.fonttype = 42` 嵌入字体。",
        "",
        "## 基因与边",
        "",
        "六个模块不变。每个模块使用已导出的全部基因（多为 |kME| 最高的 200 个；skyblue3 为全部 167 个），没有另选，也没有退回 20 或 50 个。边在这些节点之间按 TOM 权重从高到低截取，目标 6000 条（不足则全用）。",
        "",
        "## 各模块出图统计",
        "",
        "| 模块 | 节点 | 边 | 标签 | 分圈（中心+内核内环+内核外环+中圈+外圈） | 内核 | 中圈 | 外圈 | \\|kME\\| 范围 | PNG |",
        "| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- |",
    ]
    for r in rows:
        lines.append(
            f"| {r['module']} | {r['n_nodes']} | {r['n_edges']} | {r['n_labels']} "
            f"| {r['ring_plan_str']} | {r['kernel']} | {r['mid_inner']} | {r['middle']} | {r['outer']} "
            f"| {r['abs_kME_min']:.3f}–{r['abs_kME_max']:.3f} | {r['png_w']}×{r['png_h']} |"
        )
    lines += [
        "",
        "## 文件说明",
        "",
        "- `{模块}/{模块}_network.png`、`{模块}/{模块}_network.pdf`：主图。",
        "- `{模块}/nodes_for_plot.tsv`、`{模块}/edges_for_plot.tsv`：本版实际入图的节点与边（不改原始导出表）。",
        "- `六模块对照.png`：六模块一页对照。",
        "- `plot_summary.tsv`：统计表。",
        "- `plot_module_networks_v4.py`：本版绘图脚本。",
        "- `fonts/`：本版实际使用的 TeX Gyre Termes 字体文件。",
        "",
        "## 路径",
        "",
        "- 本图目录：本 README 所在目录（流程默认为 `results/wgcna/cytoscape_figures/`）。",
        "- 导出表源：对应项目的 `results/wgcna/cytoscape/`。本脚本只读该目录，不覆盖导出表。",
        "",
        "若以后更换 `top_genes` 等导出参数，应重新导出并另存归档（例如 `cytoscape_release_v2/`），不要覆盖已确认的 `cytoscape_release_v1/`。",
        "",
    ]
    (fig_dir / "README.md").write_text("\n".join(lines), encoding="utf-8")


def discover_modules(export_dir: Path) -> list[str]:
    found = []
    for child in sorted(export_dir.iterdir()):
        if child.is_dir() and (child / "block_001" / "nodes.tsv").is_file() and (child / "block_001" / "edges.tsv").is_file():
            found.append(child.name)
    if not found:
        raise FileNotFoundError(f"在 {export_dir} 下没有找到 */block_001/nodes.tsv 与 edges.tsv")
    return found


def parse_args() -> argparse.Namespace:
    here = Path(__file__).resolve()
    default_fonts = here.parents[1] / "resources" / "fonts" / "texgyre-termes"
    p = argparse.ArgumentParser(
        description="根据已导出的 Cytoscape 表绘制同心环网络图（第4版版式）。不修改导出表或科学参数。"
    )
    p.add_argument("--export-dir", required=True, help="Cytoscape 导出目录（含各模块 block_001 表）")
    p.add_argument("--out-dir", required=True, help="作图输出目录，例如 results/wgcna/cytoscape_figures")
    p.add_argument("--font-dir", default=str(default_fonts), help="TeX Gyre Termes 字体目录")
    p.add_argument(
        "--modules",
        default="",
        help="逗号分隔的模块名；默认使用导出目录中实际存在的模块",
    )
    return p.parse_args()


def main() -> None:
    global EXPORT_DIR, FIG_DIR, FONT_DIR, FONT_REG, FONT_BOLD, MODULES
    args = parse_args()
    EXPORT_DIR = Path(args.export_dir).expanduser().resolve()
    FIG_DIR = Path(args.out_dir).expanduser().resolve()
    FONT_DIR = Path(args.font_dir).expanduser().resolve()
    FONT_REG = FONT_DIR / "texgyretermes-regular.otf"
    FONT_BOLD = FONT_DIR / "texgyretermes-bold.otf"
    if not EXPORT_DIR.is_dir():
        raise FileNotFoundError(f"找不到导出目录：{EXPORT_DIR}")
    requested = [m.strip() for m in args.modules.split(",") if m.strip()]
    available = discover_modules(EXPORT_DIR)
    if requested:
        missing = [m for m in requested if m not in available]
        if missing:
            raise FileNotFoundError(f"导出目录中缺少模块：{missing}；已有：{available}")
        MODULES = requested
    else:
        MODULES = available

    setup_fonts()
    fig_dir = FIG_DIR
    fig_dir.mkdir(parents=True, exist_ok=True)
    font_dst = fig_dir / "fonts"
    font_dst.mkdir(parents=True, exist_ok=True)
    for p in (FONT_REG, FONT_BOLD):
        target = font_dst / p.name
        if p.resolve() != target.resolve():
            shutil.copy2(p, target)

    rows = []
    for module in MODULES:
        nodes_raw, edges = load_module(module)
        nodes, plan = assign_rings(nodes_raw)
        nodes = concentric_positions(nodes, plan)
        out_dir = fig_dir / module
        info = plot_module(module, nodes, edges, out_dir)
        rows.append(info)
        print(
            f"{module}: nodes={info['n_nodes']} edges={info['n_edges']} "
            f"labels={info['n_labels']} rings={info['ring_plan_str']} "
            f"png={info['png_w']}x{info['png_h']}",
            flush=True,
        )

    summary = pd.DataFrame(rows)
    summary.to_csv(fig_dir / "plot_summary.tsv", sep="\t", index=False)
    collage = make_collage(fig_dir, MODULES)
    print(f"collage: {collage}", flush=True)
    write_readme(fig_dir, rows)
    src = Path(__file__).resolve()
    dst = fig_dir / "plot_module_networks_v4.py"
    if src != dst:
        shutil.copy2(src, dst)
    print("done", flush=True)


if __name__ == "__main__":
    main()
