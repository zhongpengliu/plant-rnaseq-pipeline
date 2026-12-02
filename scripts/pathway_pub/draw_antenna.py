"""ko00196 — LHC antenna proteins of PSI and PSII."""

from . import style as S
from . import maps
from .collect import collect_map, has_mixed


def collect(table):
    return {
        "LHCI": collect_map(table, "ko00196", maps.ANTENNA_LHCI),
        "LHCII": collect_map(table, "ko00196", maps.ANTENNA_LHCII),
    }


def _panel(ax, x, y, w, h, title, mapping, statuses):
    ax.add_patch(S.FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.03,rounding_size=0.12",
        linewidth=0.6, edgecolor="#d0d0d0", facecolor="#fbfbfb",
        zorder=1, mutation_aspect=0.8,
    ))
    ax.text(x + w / 2, y + h - 0.40, title, ha="center", va="center",
            fontsize=11, color=S.INK, fontname=S.FAMILY, fontweight="semibold")
    names = list(mapping.keys())
    n = len(names)
    ncols = n if n <= 5 else 4
    nrows = (n + ncols - 1) // ncols
    top = y + h - 0.85
    bot = y + 0.55
    for i, name in enumerate(names):
        r, c = divmod(i, ncols)
        cx = x + w * (c + 0.5) / ncols
        cy = top if nrows == 1 else top - r * (top - bot) / (nrows - 1)
        st = statuses[name]
        S.add_enzyme(ax, (cx, cy), name, st.lfc, genes=st.gene_label,
                     gene_side="below", mixed=st.mixed_sig, width=1.10, height=0.42, fontsize=7.2)


def draw(table, out_base):
    blocks = collect(table)
    fig, head, ax = S.new_figure((9.4, 6.6), left=0.04, right=0.98, bottom=0.10, head_ratio=0.13)
    S.add_header(fig, head, "Photosynthesis \u2013 antenna proteins", table.subtitle, cbar_left=0.64, cbar_width=0.32)
    ax.set_xlim(-0.1, 11.5)
    ax.set_ylim(-0.35, 6.2)
    _panel(ax, 0.20, 3.35, 11.0, 2.55, "PSI antenna (LHCI)", maps.ANTENNA_LHCI, blocks["LHCI"])
    _panel(ax, 0.20, 0.20, 11.0, 2.95, "PSII antenna (LHCII)", maps.ANTENNA_LHCII, blocks["LHCII"])
    all_st = {**blocks["LHCI"], **blocks["LHCII"]}
    S.add_notes(ax, 0.20, -0.12, mixed=has_mixed(all_st))
    png = S.save_figure(fig, out_base)
    return png, all_st, {}
