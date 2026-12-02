"""ko00860 — chlorophyll biosynthesis core, heme branch, and catabolism."""

from matplotlib.patches import FancyBboxPatch

from . import style as S
from . import maps
from .collect import collect_map, has_mixed


def collect(table):
    return collect_map(table, "ko00860", maps.PORPHYRIN)


def draw(table, out_base):
    st = collect(table)
    fig, head, ax = S.new_figure((9.4, 9.6), left=0.04, right=0.98, bottom=0.055)
    S.add_header(fig, head, "Porphyrin and chlorophyll metabolism", table.subtitle,
                 cbar_left=0.64, cbar_width=0.32)
    ax.set_xlim(-0.2, 12.0)
    ax.set_ylim(-0.45, 12.55)

    # Left column: tetrapyrrole assembly to protoporphyrin IX
    x1 = 2.45
    left_seq = [
        ("Glu-tRNA", 12.05),
        ("Glu-1-semialdehyde", 10.70),
        ("ALA", 9.35),
        ("PBG", 8.00),
        ("HMB", 6.65),
        ("Uroporphyrinogen III", 5.30),
        ("Coproporphyrinogen III", 3.95),
        ("Protoporphyrinogen IX", 2.60),
        ("Protoporphyrin IX", 1.25),
    ]
    left = {n: (x1, y) for n, y in left_seq}
    left_enz = [
        ("Glu-tRNA", "Glu-1-semialdehyde", "GluTR"),
        ("Glu-1-semialdehyde", "ALA", "GSA"),
        ("ALA", "PBG", "ALAD"),
        ("PBG", "HMB", "PBGD"),
        ("HMB", "Uroporphyrinogen III", "UROS"),
        ("Uroporphyrinogen III", "Coproporphyrinogen III", "UROD"),
        ("Coproporphyrinogen III", "Protoporphyrinogen IX", "CPOX"),
        ("Protoporphyrinogen IX", "Protoporphyrin IX", "PPOX"),
    ]
    for a, b, e in left_enz:
        S.v_reaction(ax, x1, left[a][1], left[b][1], e, st[e], gene_side="left")

    # Right column: chlorophyll branch, downward from Mg-PPIX
    x2 = 7.72
    right_seq = [
        ("Mg-protoporphyrin IX", 12.05),
        ("Divinyl protochlorophyllide", 10.35),
        ("Protochlorophyllide", 8.65),
        ("Chlorophyllide a", 6.95),
        ("Chlorophyll a", 5.25),
        ("Chlorophyll b", 3.55),
    ]
    right = {n: (x2, y) for n, y in right_seq}
    S.v_reaction(ax, x2, right["Mg-protoporphyrin IX"][1], right["Divinyl protochlorophyllide"][1],
                 "CRD1", st["CRD1"], "right")
    S.v_reaction(ax, x2, right["Divinyl protochlorophyllide"][1], right["Protochlorophyllide"][1],
                 "DVR", st["DVR"], "right")
    S.v_reaction(ax, x2, right["Protochlorophyllide"][1], right["Chlorophyllide a"][1],
                 "POR", st["POR"], "right")
    S.v_reaction(ax, x2, right["Chlorophyllide a"][1], right["Chlorophyll a"][1],
                 "CHLG", st["CHLG"], "right")
    S.v_reaction(ax, x2, right["Chlorophyll a"][1], right["Chlorophyll b"][1],
                 "CAO", st["CAO"], "right")

    # CHLM acts between Mg-PPIX and divinyl protochlorophyllide (methylation step;
    # monomethyl ester is omitted in this simplified scheme).
    chlm_y = (right["Mg-protoporphyrin IX"][1] + right["Divinyl protochlorophyllide"][1]) / 2
    S.add_enzyme(ax, (x2 - 1.55, chlm_y), "CHLM", st["CHLM"].lfc, genes=st["CHLM"].gene_label,
                 gene_side="left", mixed=st["CHLM"].mixed_sig, width=0.90)

    long = {
        "Glu-1-semialdehyde", "Uroporphyrinogen III", "Coproporphyrinogen III",
        "Protoporphyrinogen IX", "Protoporphyrin IX", "Mg-protoporphyrin IX",
        "Divinyl protochlorophyllide", "Protochlorophyllide",
        "Chlorophyllide a", "Chlorophyll a", "Chlorophyll b",
    }
    chl_branch = {
        "Mg-protoporphyrin IX", "Divinyl protochlorophyllide", "Protochlorophyllide",
        "Chlorophyllide a", "Chlorophyll a", "Chlorophyll b",
    }
    for name, xy in {**left, **right}.items():
        if name in chl_branch:
            w = 2.15
        elif name in long:
            w = 2.45
        else:
            w = 1.70
        S.add_metabolite(ax, xy, name, width=w, height=0.44, fontsize=7.6)

    # Elbow: PPIX across to a mid-column riser, then up to Mg-PPIX.
    # Mg-chelatase subunits (CHLH, CHLI, CHLD) sit on this step.
    xr = 4.85
    S.arrow_direct(ax, (x1 + 1.25, left["Protoporphyrin IX"][1]), (xr, left["Protoporphyrin IX"][1]))
    S.add_enzyme(ax, (xr, 5.15), "CHLH", st["CHLH"].lfc, genes=st["CHLH"].gene_label,
                 gene_side="left", mixed=st["CHLH"].mixed_sig)
    # CHLI / CHLD form the Mg-chelatase complex with CHLH (same step), in the mid-gap.
    ax.text(xr + 1.15, 6.10, "Mg-chelatase", ha="center", va="center",
            fontsize=6.4, color=S.MUTED, fontname=S.FAMILY)
    S.add_enzyme(ax, (xr + 1.15, 5.60), "CHLI", st["CHLI"].lfc, genes=st["CHLI"].gene_label,
                 gene_side="right", mixed=st["CHLI"].mixed_sig, width=0.88)
    S.add_enzyme(ax, (xr + 1.15, 4.45), "CHLD", st["CHLD"].lfc, genes=st["CHLD"].gene_label,
                 gene_side="right", mixed=st["CHLD"].mixed_sig, width=0.88)
    S.arrow_direct(ax, (xr, left["Protoporphyrin IX"][1]), (xr, 5.15 - S.EH / 2 - 0.04))
    S.arrow_direct(ax, (xr, 5.15 + S.EH / 2 + 0.04), (xr, right["Mg-protoporphyrin IX"][1]))
    S.arrow_direct(ax, (xr, right["Mg-protoporphyrin IX"][1]), (x2 - 1.25, right["Mg-protoporphyrin IX"][1]))

    # Heme branch, kept below the chlorophyll column so it does not cross CHLH.
    hy = 0.15
    S.arrow_direct(ax, (x1, left["Protoporphyrin IX"][1] - 0.28), (x1, hy))
    S.add_enzyme(ax, (5.55, hy), "HEMH", st["HEMH"].lfc, genes=st["HEMH"].gene_label,
                 gene_side="above", mixed=st["HEMH"].mixed_sig, width=1.00)
    S.arrow_direct(ax, (x1, hy), (5.55 - 0.55, hy))
    S.arrow_direct(ax, (5.55 + 0.55, hy), (8.55, hy))
    S.add_metabolite(ax, (9.55, hy), "Heme", width=1.50)
    S.add_enzyme(ax, (9.55, 1.25), "HO", st["HO"].lfc, genes=st["HO"].gene_label,
                 gene_side="right", mixed=st["HO"].mixed_sig, width=0.90)
    S.arrow_direct(ax, (9.55, hy + 0.28), (9.55, 1.25 - 0.22))
    S.add_metabolite(ax, (9.55, 2.40), "Biliverdin", width=1.80)
    S.arrow_direct(ax, (9.55, 1.25 + 0.22), (9.55, 2.40 - 0.28))

    # Catabolism panel, upper right, clear of the chlorophyll column
    ax.add_patch(FancyBboxPatch(
        (9.10, 6.20), 2.70, 5.90,
        boxstyle="round,pad=0.02,rounding_size=0.10",
        linewidth=0.6, edgecolor="#d0d0d0", facecolor="#fbfbfb",
        zorder=1, mutation_aspect=0.8,
    ))
    ax.text(10.45, 11.80, "Chlorophyll catabolism", ha="center", va="center",
            fontsize=7.4, color=S.INK, fontname=S.FAMILY, fontweight="semibold")
    cy = 10.90
    for name in ["CLH", "NYC1", "SGR", "PAO", "RCCR"]:
        S.add_enzyme(ax, (10.45, cy), name, st[name].lfc, genes=st[name].gene_label,
                     gene_side="below", mixed=st[name].mixed_sig, width=1.15, fontsize=7.0)
        cy -= 1.00

    S.add_notes(ax, 0.0, -0.22, mixed=has_mixed(st))
    png = S.save_figure(fig, out_base)
    return png, st, {}
