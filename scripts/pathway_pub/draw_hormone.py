"""ko04075 — plant hormone signalling cascades (not a linear metabolic map)."""

from . import style as S
from . import maps
from .collect import collect_pairs, has_mixed


def collect(table):
    blocks = {}
    for hormone, pairs in maps.HORMONES.items():
        blocks[hormone] = collect_pairs(table, "ko04075", pairs)
    return blocks


def _cascade(ax, x, y, w, h, title, names, statuses):
    ax.add_patch(S.FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.02,rounding_size=0.10",
        linewidth=0.6, edgecolor="#d0d0d0", facecolor="#fbfbfb",
        zorder=1, mutation_aspect=0.8,
    ))
    ax.text(x + 0.16, y + h - 0.28, title, ha="left", va="center",
            fontsize=8.2, color=S.INK, fontname=S.FAMILY, fontweight="semibold")
    n = len(names)
    # horizontal cascade
    left = x + 0.35
    right = x + w - 0.20
    cy = y + (h - 0.28) / 2 + 0.08
    xs = [left + (i + 0.5) * (right - left) / n for i in range(n)]
    ew = min(1.15, (right - left) / n - 0.28)
    for i, name in enumerate(names):
        st = statuses[name]
        S.add_enzyme(ax, (xs[i], cy), name, st.lfc, genes=st.gene_label,
                     gene_side="below", mixed=st.mixed_sig,
                     width=ew, height=0.38, fontsize=6.4, gene_size=5.4)
        if i < n - 1:
            S.arrow_direct(ax, (xs[i] + ew / 2 + 0.04, cy), (xs[i + 1] - ew / 2 - 0.04, cy), lw=1.0, scale=8)


def draw(table, out_base):
    blocks = collect(table)
    fig, head, ax = S.new_figure((11.4, 10.2), left=0.03, right=0.99, bottom=0.055, head_ratio=0.09)
    S.add_header(fig, head, "Plant hormone signal transduction", table.subtitle, cbar_left=0.66, cbar_width=0.30)
    ax.set_xlim(-0.1, 13.6)
    ax.set_ylim(-0.4, 10.0)

    order = [
        "Auxin", "Cytokinin", "Gibberellin", "Abscisic acid",
        "Ethylene", "Jasmonate", "Salicylic acid", "Brassinosteroid",
    ]
    # 4 rows x 2 cols, but auxin/ethylene/BR need more width — use 8 stacked rows (full width)
    row_h = 1.18
    top = 9.85
    for i, hormone in enumerate(order):
        y = top - (i + 1) * row_h
        names = [p[0] for p in maps.HORMONES[hormone]]
        _cascade(ax, 0.15, y, 13.2, row_h - 0.08, hormone, names, blocks[hormone])

    all_st = {}
    for block in blocks.values():
        all_st.update(block)
    S.add_notes(ax, 0.15, -0.12, mixed=has_mixed(all_st))
    png = S.save_figure(fig, out_base)
    return png, all_st, {}
