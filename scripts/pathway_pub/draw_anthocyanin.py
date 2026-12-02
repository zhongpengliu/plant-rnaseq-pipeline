"""ko00942 — anthocyanidin glycosylation (downstream of flavonoid)."""

from . import style as S
from . import maps
from .collect import collect_map, has_mixed


def collect(table):
    return collect_map(table, "ko00942", maps.ANTHOCYANIN)


def draw(table, out_base):
    st = collect(table)
    fig, head, ax = S.new_figure((7.2, 7.6), bottom=0.07)
    S.add_header(fig, head, "Anthocyanin biosynthesis", table.subtitle)
    ax.set_xlim(-0.2, 10.0)
    ax.set_ylim(-0.3, 9.4)

    # Three anthocyanidins feeding a shared 3GT step.
    pel = (1.55, 8.15)
    cya = (5.00, 8.15)
    delp = (8.45, 8.15)
    gluc = (5.00, 5.35)
    ggt = (5.00, 2.85)
    further = (5.00, 0.55)

    # 3GT from cyanidin (central), plus contributions from the two sides.
    S.v_reaction(ax, 5.00, cya[1], gluc[1], "3GT", st["3GT"], gene_side="right")
    # Side anthocyanidins also feed the shared 3GT step (not the glucoside box directly).
    mid_3gt = (cya[1] + gluc[1]) / 2
    S.arrow_direct(ax, (pel[0] + 1.05, pel[1] - 0.28), (5.00 - 0.70, mid_3gt))
    S.arrow_direct(ax, (delp[0] - 1.05, delp[1] - 0.28), (5.00 + 0.70, mid_3gt))
    S.v_reaction(ax, 5.00, gluc[1], ggt[1], "3GGT", st["3GGT"], gene_side="right")
    S.v_reaction(ax, 5.00, ggt[1], further[1], "UGT", st["UGT"], gene_side="right")

    S.add_metabolite(ax, pel, "Pelargonidin", width=2.15)
    S.add_metabolite(ax, cya, "Cyanidin", width=2.00)
    S.add_metabolite(ax, delp, "Delphinidin", width=2.15)
    S.add_metabolite(ax, gluc, "Anthocyanidin\n3-O-glucosides", width=2.70, height=0.62, fontsize=8.0)
    S.add_metabolite(ax, ggt, "3-O-glucoside\n2'''-O-glucosides", width=2.70, height=0.62, fontsize=8.0)
    S.add_metabolite(ax, further, "Further glycosylated\nanthocyanins", width=2.80, height=0.62, fontsize=8.0)

    S.add_notes(ax, 0.0, -0.12, mixed=has_mixed(st))
    png = S.save_figure(fig, out_base)
    return png, st, {}
