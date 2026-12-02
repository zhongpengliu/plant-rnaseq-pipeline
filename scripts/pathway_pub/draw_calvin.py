"""ko00710 — core Calvin–Benson cycle, with a small C4/CAM sidebar."""

from . import style as S
from . import maps
from .collect import collect_map, has_mixed


def collect(table):
    core = collect_map(table, "ko00710", maps.CALVIN)
    side = collect_map(table, "ko00710", maps.CALVIN_SIDE)
    return core, side


def draw(table, out_base):
    st, side = collect(table)
    fig, head, ax = S.new_figure((9.2, 8.5), left=0.035, right=0.99, bottom=0.065)
    S.add_header(fig, head, "Carbon fixation (Calvin–Benson cycle)", table.subtitle, cbar_left=0.64, cbar_width=0.32)
    ax.set_xlim(-0.15, 11.7)
    ax.set_ylim(-0.40, 11.20)

    # Left column: carboxylation and reduction
    x1 = 2.15
    left = {
        "RuBP": (x1, 10.45),
        "3-PGA": (x1, 8.55),
        "1,3-BPG": (x1, 6.65),
        "G3P": (x1, 4.75),
    }
    dhap = (4.70, 4.75)
    # Lower middle: FBP / F6P
    x2 = 4.70
    fbp = (x2, 2.85)
    f6p = (x2, 1.05)
    # Right: E4P -> SBP -> S7P, then R5P and Xu5P, then Ru5P
    x3 = 7.15
    e4p = (x3, 1.05)
    sbp = (x3, 2.85)
    s7p = (x3, 4.75)
    r5p = (6.55, 6.65)
    xu5p = (8.15, 6.65)
    ru5p = (7.35, 10.45)

    # Reduction
    S.v_reaction(ax, x1, left["RuBP"][1], left["3-PGA"][1], "Rubisco", st["Rubisco"], "right")
    S.v_reaction(ax, x1, left["3-PGA"][1], left["1,3-BPG"][1], "PGK", st["PGK"], "left")
    S.v_reaction(ax, x1, left["1,3-BPG"][1], left["G3P"][1], "GAPDH", st["GAPDH"], "left")
    S.h_reaction(ax, left["G3P"][0], dhap[0], left["G3P"][1], "TPI", st["TPI"],
                 gene_side="above", left_w=1.60, right_w=1.45)
    # ALDO: G3P + DHAP -> FBP (arrow down from DHAP; contribution from G3P)
    S.v_reaction(ax, x2, dhap[1], fbp[1], "ALDO", st["ALDO"], "left")
    S.arrow_direct(ax, (x1 + 0.80, left["G3P"][1] - 0.28), (x2 - S.EW / 2 - 0.08, (dhap[1] + fbp[1]) / 2))
    S.v_reaction(ax, x2, fbp[1], f6p[1], "FBPase", st["FBPase"], "left")

    # TKL (1): F6P + G3P -> E4P + Xu5P
    S.h_reaction(ax, f6p[0], e4p[0], f6p[1], "TKL", st["TKL"],
                 gene_side="below", left_w=1.45, right_w=1.45)

    # ALDO (same enzyme): E4P + DHAP -> SBP
    S.v_reaction(ax, x3, e4p[1], sbp[1], "ALDO", st["ALDO"], "right")
    S.v_reaction(ax, x3, sbp[1], s7p[1], "SBPase", st["SBPase"], "right")

    # TKL (2): S7P + G3P -> R5P + Xu5P. Place TKL between S7P and the R5P/Xu5P pair.
    tkl_y = (s7p[1] + r5p[1]) / 2
    S.add_enzyme(ax, (x3, tkl_y), "TKL", st["TKL"].lfc, genes=st["TKL"].gene_label,
                 gene_side="right", mixed=st["TKL"].mixed_sig)
    S.arrow_direct(ax, (x3, s7p[1] + 0.28), (x3, tkl_y - S.EH / 2 - 0.04))
    S.arrow_direct(ax, (x3 - 0.15, tkl_y + S.EH / 2 + 0.04), (r5p[0], r5p[1] - 0.28))
    S.arrow_direct(ax, (x3 + 0.15, tkl_y + S.EH / 2 + 0.04), (xu5p[0], xu5p[1] - 0.28))

    # RPI: R5P -> Ru5P ; RPE: Xu5P -> Ru5P
    S.add_enzyme(ax, (6.55, (r5p[1] + ru5p[1]) / 2), "RPI", st["RPI"].lfc,
                 genes=st["RPI"].gene_label, gene_side="left", mixed=st["RPI"].mixed_sig)
    mid_rpi = (r5p[1] + ru5p[1]) / 2
    S.arrow_direct(ax, (r5p[0], r5p[1] + 0.28), (6.55, mid_rpi - S.EH / 2 - 0.04))
    S.arrow_direct(ax, (6.55, mid_rpi + S.EH / 2 + 0.04), (ru5p[0] - 0.55, ru5p[1] - 0.20))

    S.add_enzyme(ax, (8.15, (xu5p[1] + ru5p[1]) / 2), "RPE", st["RPE"].lfc,
                 genes=st["RPE"].gene_label, gene_side="right", mixed=st["RPE"].mixed_sig)
    mid_rpe = (xu5p[1] + ru5p[1]) / 2
    S.arrow_direct(ax, (xu5p[0], xu5p[1] + 0.28), (8.15, mid_rpe - S.EH / 2 - 0.04))
    S.arrow_direct(ax, (8.15, mid_rpe + S.EH / 2 + 0.04), (ru5p[0] + 0.55, ru5p[1] - 0.20))

    # PRK closes the cycle on the same level as RuBP / Ru5P
    S.h_reaction(ax, ru5p[0], left["RuBP"][0], left["RuBP"][1], "PRK", st["PRK"],
                 gene_side="above", left_w=1.50, right_w=1.55)

    rub_y = (left["RuBP"][1] + left["3-PGA"][1]) / 2
    S.add_cofactor(ax, (0.05, rub_y), "CO\u2082")
    S.arrow_direct(ax, (0.55, rub_y), (x1 - S.EW / 2 - 0.08, rub_y))

    mets = {
        **left, "DHAP": dhap, "FBP": fbp, "F6P": f6p,
        "E4P": e4p, "SBP": sbp, "S7P": s7p, "R5P": r5p, "Xu5P": xu5p, "Ru5P": ru5p,
    }
    widths = {"1,3-BPG": 1.70, "RuBP": 1.55, "3-PGA": 1.55, "G3P": 1.45, "DHAP": 1.50,
              "FBP": 1.45, "F6P": 1.45, "E4P": 1.45, "SBP": 1.45, "S7P": 1.45,
              "R5P": 1.45, "Xu5P": 1.50, "Ru5P": 1.50}
    for name, xy in mets.items():
        S.add_metabolite(ax, xy, name, width=widths[name])

    ax.text(10.45, 10.60, "C4 / CAM\n(not in the core cycle)",
            ha="center", va="center", fontsize=7.0, color=S.MUTED, fontname=S.FAMILY)
    sy = 9.55
    for name in ["PEPC", "PPDK", "NADP-ME", "NADP-MDH", "PEPCK", "cyt. GAPDH"]:
        S.add_enzyme(ax, (10.45, sy), name, side[name].lfc,
                     genes=side[name].gene_label, gene_side="below",
                     mixed=side[name].mixed_sig, width=1.55, height=0.38,
                     fontsize=6.8, gene_size=5.6)
        sy -= 1.35

    S.add_notes(ax, 0.0, -0.16, mixed=has_mixed({**st, **side}))
    png = S.save_figure(fig, out_base)
    return png, st, side
