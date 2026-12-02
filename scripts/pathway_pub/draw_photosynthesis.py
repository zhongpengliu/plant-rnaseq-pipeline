"""ko00195 — thylakoid linear electron transport and ATP synthase."""

from . import style as S
from . import maps
from .collect import collect_map, has_mixed


def collect(table):
    blocks = {
        "PSII": collect_map(table, "ko00195", maps.PSII),
        "Cyt b6f": collect_map(table, "ko00195", maps.CYTB6F),
        "PSI": collect_map(table, "ko00195", maps.PSI),
        "ET": collect_map(table, "ko00195", maps.PSI_ET),
        "ATP": collect_map(table, "ko00195", maps.ATP_SYN),
    }
    return blocks


def _complex(ax, x, y, w, h, title, members, statuses, ncols):
    ax.add_patch(S.FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.02,rounding_size=0.10",
        linewidth=0.6, edgecolor="#d0d0d0", facecolor="#fbfbfb",
        zorder=1, mutation_aspect=0.8,
    ))
    ax.text(x + w / 2, y + h - 0.28, title, ha="center", va="center",
            fontsize=8.2, color=S.INK, fontname=S.FAMILY, fontweight="semibold", zorder=3)
    n = len(members)
    nrows = (n + ncols - 1) // ncols
    # grid inside the box, below the title
    pad_x, pad_y = 0.16, 0.16
    grid_top = y + h - 0.50
    grid_bot = y + pad_y
    grid_left = x + pad_x
    grid_right = x + w - pad_x
    ew, eh = 0.86, 0.34
    for i, name in enumerate(members):
        r, c = divmod(i, ncols)
        if ncols == 1:
            cx = (grid_left + grid_right) / 2
        else:
            cx = grid_left + (c + 0.5) * (grid_right - grid_left) / ncols
        cy = grid_top - (r + 0.5) * (grid_top - grid_bot) / nrows
        st = statuses[name]
        S.add_enzyme(ax, (cx, cy), name, st.lfc, genes="", gene_side="below",
                     mixed=st.mixed_sig, width=ew, height=eh, fontsize=6.4)


def draw(table, out_base):
    blocks = collect(table)
    fig, head, ax = S.new_figure((11.0, 7.2), left=0.03, right=0.99, bottom=0.08, head_ratio=0.11)
    S.add_header(fig, head, "Photosynthesis", table.subtitle, cbar_left=0.66, cbar_width=0.30)
    ax.set_xlim(-0.1, 13.4)
    ax.set_ylim(-0.35, 7.15)

    # Complexes along the membrane
    # PSII
    _complex(ax, 0.15, 3.15, 4.55, 3.70, "Photosystem II",
             list(maps.PSII.keys()), blocks["PSII"], ncols=4)
    # Cyt b6f
    _complex(ax, 5.15, 3.55, 2.55, 2.90, "Cyt b\u2086f",
             ["PetA", "PetB", "PetC", "PetD"], blocks["Cyt b6f"], ncols=2)
    # PSI
    _complex(ax, 8.15, 3.15, 3.20, 3.70, "Photosystem I",
             list(maps.PSI.keys()), blocks["PSI"], ncols=3)
    # ATP synthase
    _complex(ax, 0.15, 0.15, 4.55, 2.35, "ATP synthase",
             list(maps.ATP_SYN.keys()), blocks["ATP"], ncols=4)

    # Mobile carriers
    S.add_enzyme(ax, (6.42, 2.85), "PC", blocks["Cyt b6f"]["PC"].lfc,
                 genes=blocks["Cyt b6f"]["PC"].gene_label, gene_side="below",
                 mixed=blocks["Cyt b6f"]["PC"].mixed_sig, width=0.90, height=0.36, fontsize=7.0)
    S.add_enzyme(ax, (12.15, 5.35), "Fd", blocks["ET"]["Fd"].lfc,
                 genes=blocks["ET"]["Fd"].gene_label, gene_side="right",
                 mixed=blocks["ET"]["Fd"].mixed_sig, width=0.90, height=0.36, fontsize=7.0)
    S.add_enzyme(ax, (12.15, 4.15), "FNR", blocks["ET"]["FNR"].lfc,
                 genes=blocks["ET"]["FNR"].gene_label, gene_side="right",
                 mixed=blocks["ET"]["FNR"].mixed_sig, width=0.90, height=0.36, fontsize=7.0)

    # Electron flow arrows between complexes (not through subunit boxes)
    S.arrow_direct(ax, (4.80, 5.00), (5.10, 5.00))
    S.arrow_direct(ax, (7.75, 5.00), (8.10, 5.00))
    S.arrow_direct(ax, (11.40, 5.35), (11.68, 5.35))
    S.arrow_direct(ax, (12.15, 5.15), (12.15, 4.38))
    ax.text(6.42, 6.95, "Linear electron transport", ha="center", fontsize=7.2,
            color=S.MUTED, fontname=S.FAMILY)

    all_st = {}
    for block in blocks.values():
        all_st.update(block)
    S.add_notes(ax, 0.15, -0.12, mixed=has_mixed(all_st))
    png = S.save_figure(fig, out_base)
    return png, all_st, {}
