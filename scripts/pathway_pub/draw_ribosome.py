"""ko03010 — ribosomal subunit schematic, not a linear metabolic map."""

from __future__ import annotations

import re
from collections import defaultdict

from . import style as S
from . import dataio
from .collect import has_mixed


NOISE = (
    "ugp", "udp-glucose", "snrk", "inositol", "ip5pi", "sulfite reductase", "sir1",
    "kinase superfamily",
)


def _text(hit):
    return f"{hit.symbol} {hit.genename}".lower()


def _display_label(hit):
    if hit.symbol and hit.symbol != hit.gene_id and not re.fullmatch(r"Op\d+", hit.symbol):
        raw = hit.symbol
    else:
        m = re.search(
            r"(mtRPL\d+[a-z]?|PRP[SL]\d+[a-z]?|MRP[SL]\d+[a-z]?|RP[SLa-z0-9]+|rp[sl]\w+|u[SL]\d+[a-z]?|b[SL]\d+[a-z]?|[SL]\d+[a-z]?)",
            f"{hit.symbol} {hit.genename}", re.I,
        )
        raw = m.group(1) if m else ""
    if not raw:
        return hit.ko
    return _normalize_label(raw)


def _normalize_label(raw: str) -> str:
    """Unify casual prefixes so rps3 and RPS3 collapse to one box."""
    s = raw.strip()
    # mitochondrial prefixes first
    s = re.sub(r"^mt-?", "mt", s, flags=re.I)
    s = re.sub(r"^mrpl", "MRPL", s, flags=re.I)
    s = re.sub(r"^mrps", "MRPS", s, flags=re.I)
    s = re.sub(r"^prpl", "PRPL", s, flags=re.I)
    s = re.sub(r"^prps", "PRPS", s, flags=re.I)
    s = re.sub(r"^rpsa", "RPSa", s, flags=re.I)
    s = re.sub(r"^rps", "RPS", s, flags=re.I)
    s = re.sub(r"^rpl", "RPL", s, flags=re.I)
    s = re.sub(r"^rpp", "RPP", s, flags=re.I)
    s = re.sub(r"^rplp", "RPP", s, flags=re.I)
    # keep uS / uL / bL / bS canonical casing
    s = re.sub(r"^uS", "uS", s, flags=re.I)
    s = re.sub(r"^uL", "uL", s, flags=re.I)
    s = re.sub(r"^bS", "bS", s, flags=re.I)
    s = re.sub(r"^bL", "bL", s, flags=re.I)
    return s


def _part_from_label(label: str, fallback: str) -> str:
    lab = label
    if re.search(r"(RPS|PRPS|MRPS|uS|bS)", lab, re.I) or re.match(r"S\d", lab):
        return "small"
    if re.search(r"(RPL|PRPL|MRPL|uL|bL|RPP)", lab, re.I) or re.match(r"L\d", lab):
        return "large"
    return fallback


def classify(hit: dataio.GeneHit):
    t = _text(hit)
    if any(tok in t for tok in NOISE) and not re.search(r"ribosom|\b(rps|rpl|prps|prpl|mrpl|mrps)\b", t):
        return None
    if "ubiquitin" in t and "ribosom" not in t:
        return None
    ribosomal = bool(re.search(r"ribosom|\b(rps|rpl|rpp|prps|prpl|mrpl|mrps|rpsa)\w*\b", t) or re.search(r"\b[SL]\d+", t))
    if not ribosomal:
        return None

    if re.search(r"(mrpl|mrps|mitochondr|mtrpl|mtrps)", t):
        loc = "Mitochondrial"
    elif re.search(r"\b(prpl|prps|chloroplast|plastid|30s|50s)\b", t):
        loc = "Chloroplast"
    elif re.search(r"\b(40s|60s)\b", t) or "eukaryotic" in t or re.search(r"\brp[sl]\d", t) or re.search(r"\brpsa\b", t):
        loc = "Cytosolic"
    else:
        loc = "Organelle 70S"

    if re.search(r"\b(30s|40s)\b", t) or re.search(r"\b(rps|prps|mrps)\d", t) or re.search(r"\bS\d+", t) or "small subunit" in t or re.search(r"\brpsa\b", t):
        part = "small"
    elif re.search(r"\b(50s|60s)\b", t) or re.search(r"\b(rpl|prpl|mrpl|rpp)\d", t) or re.search(r"\bL\d+", t) or "large subunit" in t:
        part = "large"
    else:
        part = "other"

    label = _display_label(hit)
    part = _part_from_label(label, part)
    return loc, part, label


def collect(table):
    # All KOs in the ribosome table; group genes, not by predefined enzyme list.
    kos = sorted({row["KO"] for row in table.gene_ko if row["Pathway"] == "ko03010"})
    hits, _ = table.hits("ko03010", kos)
    groups = defaultdict(list)  # (loc, part, label) -> list of hits
    excluded = []
    for hit in hits:
        info = classify(hit)
        if info is None:
            excluded.append(hit)
            continue
        groups[info].append(hit)

    statuses = {}  # label-key -> EnzymeStatus, also store loc/part
    meta = {}
    for (loc, part, label), hs in groups.items():
        # Aggregate the unique genes for this display label in this compartment/subunit
        key = f"{loc}|{part}|{label}"
        # Reuse aggregate by synthesizing: call a small local mean
        st = dataio.EnzymeStatus(name=label, kos=tuple(sorted({h.ko for h in hs})))
        uniq = {h.gene_id: h for h in hs}
        hs = list(uniq.values())
        lfcs = [h.lfc for h in hs]
        sig = [h for h in hs if h.significant]
        st.n_genes = len(hs)
        st.n_sig = len(sig)
        st.mean_all = sum(lfcs) / len(lfcs)
        st.mean_sig = (sum(h.lfc for h in sig) / len(sig)) if sig else None
        st.min_lfc = min(lfcs)
        st.max_lfc = max(lfcs)
        st.mixed_all = any(v > 0 for v in lfcs) and any(v < 0 for v in lfcs)
        st.mixed_sig = any(h.lfc > 0 for h in sig) and any(h.lfc < 0 for h in sig)
        st.gene_ids = [h.gene_id for h in hs]
        st.sig_ids = [h.gene_id for h in sig]
        if st.n_sig == 0:
            st.lfc = None
            st.reason_gray = "detected but not differentially expressed (padj < 0.05 and |log2FC| >= 1)"
        else:
            st.lfc = st.mean_all
        statuses[key] = st
        meta[key] = (loc, part, label)
    return statuses, meta, excluded


def _panel(ax, x, y, w, h, title, keys, statuses, meta):
    ax.add_patch(S.FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.02,rounding_size=0.10",
        linewidth=0.6, edgecolor="#d0d0d0", facecolor="#fbfbfb",
        zorder=1, mutation_aspect=0.8,
    ))
    ax.text(x + w / 2, y + h - 0.28, title, ha="center", va="center",
            fontsize=8.0, color=S.INK, fontname=S.FAMILY, fontweight="semibold")
    if not keys:
        ax.text(x + w / 2, y + h / 2, "no assigned proteins",
                ha="center", va="center", fontsize=7, color=S.MUTED, fontname=S.FAMILY)
        return
    # sort labels naturally
    def ksort(k):
        lab = meta[k][2]
        ko_last = 1 if re.fullmatch(r"K\d+", lab) else 0
        return [ko_last] + [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", lab)]
    keys = sorted(keys, key=ksort)
    n = len(keys)
    ncols = 6 if n > 12 else (4 if n > 6 else max(n, 1))
    nrows = (n + ncols - 1) // ncols
    pad = 0.12
    top = y + h - 0.50
    bot = y + pad
    left = x + pad
    right = x + w - pad
    ew = min(0.92, (right - left) / ncols - 0.08)
    eh = min(0.32, (top - bot) / nrows - 0.08)
    for i, key in enumerate(keys):
        r, c = divmod(i, ncols)
        cx = left + (c + 0.5) * (right - left) / ncols
        cy = top - (r + 0.5) * (top - bot) / nrows
        st = statuses[key]
        S.add_enzyme(ax, (cx, cy), meta[key][2], st.lfc, genes="",
                     mixed=st.mixed_sig, width=ew, height=eh, fontsize=5.7)


def draw(table, out_base):
    statuses, meta, excluded = collect(table)
    fig, head, ax = S.new_figure((11.2, 9.4), left=0.03, right=0.99, bottom=0.06, head_ratio=0.09)
    S.add_header(fig, head, "Ribosome", table.subtitle, cbar_left=0.66, cbar_width=0.30)
    ax.set_xlim(-0.1, 13.5)
    ax.set_ylim(-0.45, 9.15)

    def keys(*tags):
        # tags: sequence of (loc, part)
        return [k for k, v in meta.items() if (v[0], v[1]) in tags]

    _panel(ax, 0.15, 6.15, 6.40, 2.75, "Cytosolic 40S", keys(("Cytosolic", "small")), statuses, meta)
    _panel(ax, 6.75, 6.15, 6.40, 2.75, "Cytosolic 60S", keys(("Cytosolic", "large"), ("Cytosolic", "other")), statuses, meta)
    _panel(ax, 0.15, 3.20, 6.40, 2.75, "Chloroplast 30S", keys(("Chloroplast", "small")), statuses, meta)
    _panel(ax, 6.75, 3.20, 6.40, 2.75, "Chloroplast 50S", keys(("Chloroplast", "large"), ("Chloroplast", "other")), statuses, meta)
    _panel(ax, 0.15, 0.20, 6.40, 2.80, "Organelle 70S small (plastid or mitochondrial)",
           keys(("Organelle 70S", "small"), ("Mitochondrial", "small")), statuses, meta)
    _panel(ax, 6.75, 0.20, 6.40, 2.80, "Organelle 70S large (plastid or mitochondrial)",
           keys(("Organelle 70S", "large"), ("Organelle 70S", "other"), ("Mitochondrial", "large"), ("Mitochondrial", "other")), statuses, meta)

    n_other = sum(1 for loc, part, _ in meta.values() if loc == "Unassigned")
    S.add_notes(ax, 0.15, -0.16, mixed=has_mixed(statuses))
    if n_other:
        ax.text(0.15, -0.32,
                f"{n_other} additional proteins could not be assigned to a subunit and are listed in the accompanying table.",
                fontsize=6.5, color="#8a8a8a", ha="left", va="top", fontname=S.FAMILY, clip_on=False)

    png = S.save_figure(fig, out_base)
    return png, statuses, {"excluded": excluded, "meta": meta}
