"""ko00906 — plant carotenoid backbone plus ABA branch and xanthophyll cycle."""

from . import style as S
from . import maps
from .collect import collect_map, has_mixed


def collect(table):
    return collect_map(table, "ko00906", maps.CAROTENOID)


def draw(table, out_base):
    st = collect(table)
    fig, head, ax = S.new_figure((9.4, 10.0), left=0.05, right=0.98, bottom=0.055)
    S.add_header(fig, head, "Carotenoid biosynthesis", table.subtitle, cbar_left=0.64, cbar_width=0.32)
    ax.set_xlim(-0.15, 12.2)
    ax.set_ylim(-0.85, 12.70)

    x = 3.15
    nodes = {
        "GGPP": (x, 12.20),
        "Phytoene": (x, 11.00),
        "cis-\u03b6-Carotene": (x, 9.80),
        "\u03b6-Carotene": (x, 8.60),
        "Prolycopene": (x, 7.40),
        "Lycopene": (x, 6.20),
        "\u03b2-Carotene": (x, 4.70),
        "Zeaxanthin": (x, 3.30),
        "Violaxanthin": (x, 1.90),
        "Neoxanthin": (x, 0.55),
        "\u03b4-Carotene": (6.85, 6.20),
        "\u03b1-Carotene": (6.85, 4.70),
        "Lutein": (6.85, 3.30),
        "Xanthoxin": (8.25, 1.90),
        "ABA-aldehyde": (8.25, 0.70),
        "ABA": (8.25, -0.50),
    }

    S.v_reaction(ax, x, nodes["GGPP"][1], nodes["Phytoene"][1], "PSY", st["PSY"], "left")
    S.v_reaction(ax, x, nodes["Phytoene"][1], nodes["cis-\u03b6-Carotene"][1], "PDS", st["PDS"], "left")
    S.v_reaction(ax, x, nodes["cis-\u03b6-Carotene"][1], nodes["\u03b6-Carotene"][1], "Z-ISO", st["Z-ISO"], "left")
    S.v_reaction(ax, x, nodes["\u03b6-Carotene"][1], nodes["Prolycopene"][1], "ZDS", st["ZDS"], "left")
    S.v_reaction(ax, x, nodes["Prolycopene"][1], nodes["Lycopene"][1], "CRTISO", st["CRTISO"], "left")
    # Two cyclizations from lycopene
    S.v_reaction(ax, x, nodes["Lycopene"][1], nodes["\u03b2-Carotene"][1], "LCYB", st["LCYB"], "left")
    S.h_reaction(ax, x, nodes["\u03b4-Carotene"][0], nodes["Lycopene"][1],
                 "LCYE", st["LCYE"], gene_side="above", left_w=1.85, right_w=1.85)
    S.v_reaction(ax, nodes["\u03b1-Carotene"][0], nodes["\u03b4-Carotene"][1],
                 nodes["\u03b1-Carotene"][1], "LCYB", st["LCYB"], "right")
    S.v_reaction(ax, nodes["Lutein"][0], nodes["\u03b1-Carotene"][1],
                 nodes["Lutein"][1], "LUT1", st["LUT1"], "right")

    S.v_reaction(ax, x, nodes["\u03b2-Carotene"][1], nodes["Zeaxanthin"][1], "CHY", st["CHY"], "left")
    S.v_reaction(ax, x, nodes["Zeaxanthin"][1], nodes["Violaxanthin"][1], "ZEP", st["ZEP"], "left")
    # Xanthophyll cycle reverse (VDE)
    vde_x = x - 1.55
    z_y, v_y = nodes["Zeaxanthin"][1], nodes["Violaxanthin"][1]
    mid = (z_y + v_y) / 2
    S.add_enzyme(ax, (vde_x, mid), "VDE", st["VDE"].lfc, genes=st["VDE"].gene_label,
                 gene_side="left", mixed=st["VDE"].mixed_sig)
    S.arrow_direct(ax, (x - 0.90, v_y), (vde_x + S.EW / 2 + 0.05, mid - 0.06))
    S.arrow_direct(ax, (vde_x + S.EW / 2 + 0.05, mid + 0.06), (x - 0.90, z_y))

    S.arrow_direct(ax, (x, nodes["Violaxanthin"][1] - 0.28), (x, nodes["Neoxanthin"][1] + 0.28))
    ax.text(x + 0.75, (nodes["Violaxanthin"][1] + nodes["Neoxanthin"][1]) / 2,
            "NSY\nnot assigned", fontsize=6.2, color=S.MUTED, fontname=S.FAMILY,
            ha="left", va="center")

    # ABA branch: violaxanthin --NCED--> xanthoxin --ABA2--> ABA-aldehyde --AAO3--> ABA
    S.h_reaction(ax, x, nodes["Xanthoxin"][0], nodes["Xanthoxin"][1],
                 "NCED", st["NCED"], gene_side="above", left_w=1.95, right_w=1.90)
    S.v_reaction(ax, nodes["Xanthoxin"][0], nodes["Xanthoxin"][1],
                 nodes["ABA-aldehyde"][1], "ABA2", st["ABA2"], "right")
    S.v_reaction(ax, nodes["ABA"][0], nodes["ABA-aldehyde"][1],
                 nodes["ABA"][1], "AAO3", st["AAO3"], "right")

    S.add_enzyme(ax, (10.85, nodes["ABA"][1]), "CYP707A", st["CYP707A"].lfc,
                 genes=st["CYP707A"].gene_label, gene_side="below",
                 mixed=st["CYP707A"].mixed_sig, width=1.25)
    S.arrow_direct(ax, (nodes["ABA"][0] + 1.05, nodes["ABA"][1]), (10.85 - 0.70, nodes["ABA"][1]))
    S.add_metabolite(ax, (10.85, nodes["ABA-aldehyde"][1]), "Phaseic acid", width=1.90)
    S.arrow_direct(ax, (10.85, nodes["ABA"][1] + 0.22), (10.85, nodes["ABA-aldehyde"][1] - 0.28))

    wide = {
        "cis-\u03b6-Carotene", "\u03b6-Carotene", "Prolycopene", "\u03b2-Carotene",
        "Violaxanthin", "Neoxanthin", "\u03b4-Carotene", "\u03b1-Carotene",
        "Xanthoxin", "ABA-aldehyde",
    }
    for name, xy in nodes.items():
        S.add_metabolite(ax, xy, name, width=2.05 if name in wide else 1.80)

    S.add_notes(ax, 0.0, -0.70, mixed=has_mixed(st))
    png = S.save_figure(fig, out_base)
    return png, st, {}
