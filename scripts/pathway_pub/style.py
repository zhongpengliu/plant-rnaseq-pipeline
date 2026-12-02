#!/usr/bin/env python3
"""Shared publication style for simplified metabolic pathway figures.

Visual specification is locked to the approved flavonoid template:
white background, no outer frame, Source Sans Pro, ColorBrewer RdBu
with vmin=-2 / vmax=2, two-segment arrows that do not cross enzyme boxes.
"""

import os
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager, gridspec
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.cm import ScalarMappable


def _discover_font_dir() -> Path | None:
    env = os.environ.get("PATHWAY_PUB_FONT_DIR")
    candidates = []
    if env:
        candidates.append(Path(env))
    here = Path(__file__).resolve().parent
    candidates.extend([
        here / "fonts" / "Source Sans Pro",
        here / "fonts" / "SourceSansPro",
        Path("/usr/share/fonts/truetype/sand-box/custom/Source Sans Pro"),
    ])
    needed = "SourceSansPro-Regular.ttf"
    for d in candidates:
        if (d / needed).is_file():
            return d
    return None


FONT_DIR = _discover_font_dir()
FONT_WARNINGS = []
if FONT_DIR is not None:
    for fname in [
        "SourceSansPro-Regular.ttf",
        "SourceSansPro-Semibold.ttf",
        "SourceSansPro-Bold.ttf",
        "SourceSansPro-Light.ttf",
    ]:
        fp = FONT_DIR / fname
        if fp.is_file():
            font_manager.fontManager.addfont(str(fp))
    FAMILY = "Source Sans Pro"
else:
    FAMILY = "DejaVu Sans"
    FONT_WARNINGS.append(
        "Source Sans Pro not found; falling back to DejaVu Sans. "
        "Bundle fonts under scripts/pathway_pub/fonts/Source Sans Pro/."
    )
    print("WARNING:", FONT_WARNINGS[-1])
plt.rcParams.update({
    "font.family": FAMILY,
    "font.size": 9,
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
    "savefig.edgecolor": "none",
    "figure.facecolor": "white",
})

CMAP = LinearSegmentedColormap.from_list(
    "rdbu_pub",
    ["#2166ac", "#67a9cf", "#d1e5f0", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"],
    N=256,
)
VMIN, VMAX = -2.0, 2.0
NORM = Normalize(vmin=VMIN, vmax=VMAX)

INK = "#1c1c1c"
MUTED = "#5c5c5c"
ARROW = "#3f3f3f"
NS_FILL = "#f2f2f2"
NS_EDGE = "#9a9a9a"
MET_EDGE = "#cfcfcf"
SIDE_INPUT = "#5c5c5c"

EW, EH = 0.98, 0.40   # default enzyme box
MW, MH = 2.48, 0.46   # default metabolite box

FOOTNOTE = (
    "Gray dashed boxes: enzyme not detected or not differentially expressed in this contrast."
)
MIXED_NOTE = "Asterisk: significant isoforms of this enzyme have opposite log2FC signs; the box is coloured with the mean."


def lfc_colors(lfc):
    if lfc is None:
        return NS_FILL, NS_EDGE, MUTED, True
    rgba = CMAP(NORM(np.clip(lfc, VMIN, VMAX)))
    fill = tuple(rgba[:3])
    lum = 0.2126 * fill[0] + 0.7152 * fill[1] + 0.0722 * fill[2]
    text = "#ffffff" if lum < 0.55 else INK
    return fill, "#2a2a2a", text, False


def new_figure(figsize, head_ratio=0.09, left=0.06, right=0.97, top=0.96, bottom=0.05, hspace=0.04):
    fig = plt.figure(figsize=figsize)
    gs = gridspec.GridSpec(
        2, 1, height_ratios=[head_ratio, 1 - head_ratio], hspace=hspace,
        left=left, right=right, top=top, bottom=bottom,
    )
    head = fig.add_subplot(gs[0])
    ax = fig.add_subplot(gs[1])
    head.set_xlim(0, 1)
    head.set_ylim(0, 1)
    head.axis("off")
    ax.axis("off")
    return fig, head, ax


def add_header(fig, head, title, subtitle, cbar_left=0.62, cbar_width=0.33):
    head.text(
        0.0, 0.62, title,
        fontsize=16, fontweight="semibold", color=INK,
        ha="left", va="center", fontname=FAMILY, transform=head.transAxes,
    )
    head.text(
        0.0, 0.08, subtitle,
        fontsize=8.6, color=MUTED, ha="left", va="center",
        fontname=FAMILY, transform=head.transAxes,
    )
    cax = head.inset_axes([cbar_left, 0.38, cbar_width, 0.22])
    cb = fig.colorbar(ScalarMappable(norm=NORM, cmap=CMAP), cax=cax, orientation="horizontal")
    cb.set_ticks([-2, -1, 0, 1, 2])
    cb.ax.tick_params(labelsize=7, length=2.2, color="#666666", labelcolor=MUTED, pad=1.5)
    cb.outline.set_visible(False)
    cax.set_title(r"log$_2$ fold change (LL / NL)", fontsize=7.2, color=MUTED, pad=3, fontname=FAMILY)


def add_footnote(ax, x, y, text=FOOTNOTE, ha="left", va="top"):
    ax.text(
        x, y, text,
        fontsize=6.5, color="#8a8a8a", ha=ha, va=va, fontname=FAMILY,
        clip_on=False,
    )


def add_metabolite(ax, xy, name, width=None, height=None, fontsize=8.5):
    x, y = xy
    width = MW if width is None else width
    height = MH if height is None else height
    ax.add_patch(FancyBboxPatch(
        (x - width / 2, y - height / 2), width, height,
        boxstyle="round,pad=0.02,rounding_size=0.11",
        linewidth=0.7, edgecolor=MET_EDGE, facecolor="white",
        zorder=4, mutation_aspect=0.65,
    ))
    ax.text(x, y, name, ha="center", va="center", fontsize=fontsize,
            color=INK, fontname=FAMILY, zorder=5)


def add_enzyme(ax, xy, name, lfc, genes="", gene_side="left",
               mixed=False, width=None, height=None, fontsize=7.8, gene_size=6.2):
    x, y = xy
    width = EW if width is None else width
    height = EH if height is None else height
    fill, edge, text, dashed = lfc_colors(lfc)
    ax.add_patch(FancyBboxPatch(
        (x - width / 2, y - height / 2), width, height,
        boxstyle="round,pad=0.016,rounding_size=0.10",
        linewidth=0.55, edgecolor=edge, facecolor=fill,
        linestyle=(0, (1.5, 0.9)) if dashed else "solid",
        zorder=6, mutation_aspect=0.7,
    ))
    label = name + ("*" if mixed and not dashed else "")
    ax.text(x, y, label, ha="center", va="center", fontsize=fontsize,
            color=text, fontname=FAMILY, fontweight="semibold", zorder=7)
    if genes:
        if gene_side == "left":
            ax.text(x - width / 2 - 0.10, y, genes, ha="right", va="center",
                    fontsize=gene_size, color=MUTED, fontname=FAMILY, zorder=7)
        elif gene_side == "right":
            ax.text(x + width / 2 + 0.10, y, genes, ha="left", va="center",
                    fontsize=gene_size, color=MUTED, fontname=FAMILY, zorder=7)
        else:
            ax.text(x, y - height / 2 - 0.16, genes, ha="center", va="top",
                    fontsize=gene_size, color=MUTED, fontname=FAMILY, zorder=7)


def add_cofactor(ax, xy, name, fontsize=7.4, ha="left", va="center"):
    x, y = xy
    ax.text(x, y, name, fontsize=fontsize, color=SIDE_INPUT,
            ha=ha, va=va, fontname=FAMILY, zorder=5)


def _arrow(ax, x0, y0, x1, y1, lw=1.15, scale=9.5, color=None):
    ax.add_patch(FancyArrowPatch(
        (x0, y0), (x1, y1),
        arrowstyle="-|>", mutation_scale=scale,
        linewidth=lw, color=color or ARROW,
        shrinkA=0, shrinkB=0, zorder=2,
    ))


def arrow_direct(ax, p0, p1, lw=1.15, scale=9.5):
    _arrow(ax, p0[0], p0[1], p1[0], p1[1], lw=lw, scale=scale)


def v_reaction(ax, x, y_top, y_bot, name, status, gene_side="left",
               ew=None, eh=None, met_h=None):
    """Two-segment vertical arrow with enzyme at the midpoint."""
    mid = (y_top + y_bot) / 2
    ew = EW if ew is None else ew
    eh = EH if eh is None else eh
    met_h = MH if met_h is None else met_h
    gap = eh / 2 + 0.04
    met_gap = met_h / 2 + 0.02
    _arrow(ax, x, y_top - met_gap, x, mid + gap)
    _arrow(ax, x, mid - gap, x, y_bot + met_gap)
    add_enzyme(
        ax, (x, mid), name, status.lfc, genes=status.gene_label,
        gene_side=gene_side, mixed=status.mixed_sig, width=ew, height=eh,
    )


def h_reaction(ax, x_left, x_right, y, name, status, gene_side="below",
               ew=None, eh=None, met_w=None, left_w=None, right_w=None):
    mid = (x_left + x_right) / 2
    ew = EW if ew is None else ew
    eh = EH if eh is None else eh
    left_w = (MW if met_w is None else met_w) if left_w is None else left_w
    right_w = (MW if met_w is None else met_w) if right_w is None else right_w
    gap = ew / 2 + 0.05
    _arrow(ax, x_left + left_w / 2 + 0.02, y, mid - gap, y)
    _arrow(ax, mid + gap, y, x_right - right_w / 2 - 0.02, y)
    add_enzyme(
        ax, (mid, y), name, status.lfc, genes=status.gene_label,
        gene_side=gene_side, mixed=status.mixed_sig, width=ew, height=eh,
    )


def save_figure(fig, out_base: Path):
    out_base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_base.with_suffix(".png"), dpi=300)
    fig.savefig(out_base.with_suffix(".pdf"))
    fig.savefig(out_base.with_suffix(".svg"))
    plt.close(fig)
    return out_base.with_suffix(".png")


def add_notes(ax, x, y, mixed=False):
    text = FOOTNOTE
    if mixed:
        text = FOOTNOTE + "\n" + MIXED_NOTE
    ax.text(x, y, text, fontsize=6.5, color="#8a8a8a", ha="left", va="top",
            fontname=FAMILY, clip_on=False, linespacing=1.35)
