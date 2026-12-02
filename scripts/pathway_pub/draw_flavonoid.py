"""ko00941 — layout identical to the approved template; colours from table means."""

from . import style as S
from . import dataio
from . import maps


def collect(table):
    statuses = {}
    for name, spec in maps.FLAVONOID.items():
        statuses[name] = dataio.aggregate(
            table, "ko00941", name, spec["kos"],
            include=spec.get("include"), exclude=spec.get("exclude"),
        )
    extras = {}
    for name, spec in maps.FLAVONOID_SIDE.items():
        extras[name] = dataio.aggregate(
            table, "ko00941", name, spec["kos"],
            include=spec.get("include"), exclude=spec.get("exclude"),
        )
    return statuses, extras


def draw(table, out_base):
    st, extras = collect(table)
    fig, head, ax = S.new_figure((6.8, 8.4))
    S.add_header(fig, head, "Flavonoid biosynthesis", table.subtitle)
    ax.set_xlim(-0.2, 9.6)
    ax.set_ylim(-0.15, 11.35)

    x = 3.05
    nodes = {
        "p-Coumaroyl-CoA": (x, 10.55),
        "Naringenin chalcone": (x, 9.15),
        "Naringenin": (x, 7.75),
        "Dihydrokaempferol": (x, 6.35),
        "Dihydroquercetin": (x, 4.95),
        "Leucocyanidin": (x, 3.35),
        "Cyanidin": (x, 1.95),
        "Anthocyanins": (x, 0.55),
        "Kaempferol": (7.15, 6.35),
        "Quercetin": (7.15, 4.95),
    }
    wide = {"p-Coumaroyl-CoA", "Naringenin chalcone", "Dihydrokaempferol", "Dihydroquercetin"}

    chs_y = (nodes["p-Coumaroyl-CoA"][1] + nodes["Naringenin chalcone"][1]) / 2
    S.add_cofactor(ax, (0.05, chs_y), "Malonyl-CoA")
    S.arrow_direct(ax, (1.55, chs_y), (x - S.EW / 2 - 0.08, chs_y))

    v_pairs = [
        ("p-Coumaroyl-CoA", "Naringenin chalcone", "CHS", "right"),
        ("Naringenin chalcone", "Naringenin", "CHI", "left"),
        ("Naringenin", "Dihydrokaempferol", "F3H", "left"),
        ("Dihydrokaempferol", "Dihydroquercetin", "F3′H", "left"),
        ("Dihydroquercetin", "Leucocyanidin", "DFR", "left"),
        ("Leucocyanidin", "Cyanidin", "ANS", "left"),
        ("Cyanidin", "Anthocyanins", "UFGT", "left"),
    ]
    for a, b, e, side in v_pairs:
        S.v_reaction(ax, x, nodes[a][1], nodes[b][1], e, st[e], gene_side=side)

    S.h_reaction(ax, x, nodes["Kaempferol"][0], nodes["Kaempferol"][1], "FLS", st["FLS"],
                 gene_side="below", left_w=2.62, right_w=2.20)
    S.h_reaction(ax, x, nodes["Quercetin"][0], nodes["Quercetin"][1], "FLS", st["FLS"],
                 gene_side="below", left_w=2.62, right_w=2.20)

    for name, xy in nodes.items():
        S.add_metabolite(ax, xy, name, width=2.62 if name in wide else 2.20)

    S.add_notes(ax, 0.0, -0.05, mixed=any(s.mixed_sig and s.colored for s in st.values()))
    png = S.save_figure(fig, out_base)
    return png, st, extras
