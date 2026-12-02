#!/usr/bin/env python3
"""Load existing pathway tables and aggregate gene-level log2FC to enzymes."""

from __future__ import annotations

import csv
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

# Default input root is overridden by build.py (--input-dir / PATHWAY_PUB_INPUT).
DATA_ROOT = Path(os.environ["PATHWAY_PUB_INPUT"]) if os.environ.get("PATHWAY_PUB_INPUT") else Path(".")

# Preferred contrast order when these directory names exist under the input root.
# Other contrast directories that contain gene_ko.tsv and pathway_genes.tsv are also used.
DEFAULT_CONTRASTS = ("LL_1_vs_NL_1", "LL_2_vs_NL_2", "LL_3_vs_NL_3")
CONTRASTS = DEFAULT_CONTRASTS
SOURCES = ("eggnog5", "eggnog7")
# Optional subtitle map for well-known contrast IDs; unknown IDs fall back to the contrast name.
TIMEPOINT = {
    "LL_1_vs_NL_1": "LL vs NL, 30 days",
    "LL_2_vs_NL_2": "LL vs NL, 45 days",
    "LL_3_vs_NL_3": "LL vs NL, 60 days",
}


def discover_contrasts(root: Path, sources=SOURCES):
    found = set()
    for source in sources:
        src_dir = root / source
        if not src_dir.is_dir():
            continue
        for child in src_dir.iterdir():
            if child.is_dir() and (child / "gene_ko.tsv").is_file() and (child / "pathway_genes.tsv").is_file():
                found.add(child.name)
    ordered = [c for c in DEFAULT_CONTRASTS if c in found]
    ordered += sorted(found - set(DEFAULT_CONTRASTS))
    return tuple(ordered)


def _bool(v):
    if isinstance(v, bool):
        return v
    return str(v).strip().upper() in {"TRUE", "T", "1", "YES"}


def _float(v):
    if v is None:
        return None
    s = str(v).strip()
    if s == "" or s.lower() in {"nan", "na", "none", "."}:
        return None
    return float(s)


def _read_tsv(path: Path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@dataclass
class GeneHit:
    gene_id: str
    ko: str
    lfc: float
    padj: float | None
    significant: bool
    symbol: str
    genename: str


@dataclass
class EnzymeStatus:
    name: str
    kos: tuple[str, ...]
    n_genes: int = 0
    n_sig: int = 0
    lfc: float | None = None          # color value; None = gray dashed
    mean_all: float | None = None
    mean_sig: float | None = None
    min_lfc: float | None = None
    max_lfc: float | None = None
    mixed_all: bool = False
    mixed_sig: bool = False
    reason_gray: str = ""
    gene_label: str = ""
    symbols: list[str] = field(default_factory=list)
    gene_ids: list[str] = field(default_factory=list)
    sig_ids: list[str] = field(default_factory=list)
    dropped: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def detected(self) -> bool:
        return self.n_genes > 0

    @property
    def colored(self) -> bool:
        return self.lfc is not None


class PathwayTables:
    def __init__(self, source: str, contrast: str, root: Path = DATA_ROOT):
        self.source = source
        self.contrast = contrast
        self.subtitle = TIMEPOINT.get(contrast, contrast)
        base = root / source / contrast
        self.gene_ko = _read_tsv(base / "gene_ko.tsv")
        self.pathway_genes = _read_tsv(base / "pathway_genes.tsv")
        self.ann = {}
        for row in self.pathway_genes:
            key = (row["Pathway"], row["gene_id"])
            self.ann[key] = row

    def hits(self, pathway: str, kos: list[str] | tuple[str, ...],
             include=None, exclude=None) -> tuple[list[GeneHit], list[str]]:
        include = include or ()
        exclude = exclude or ()
        kept, dropped = [], []
        want = set(kos)
        for row in self.gene_ko:
            if row["Pathway"] != pathway or row["KO"] not in want:
                continue
            ann = self.ann.get((row["Pathway"], row["gene_id"]), {})
            symbol = ann.get("SYMBOL") or ""
            genename = ann.get("GENENAME") or ""
            text = f"{symbol} {genename}".lower()
            if exclude and any(tok.lower() in text for tok in exclude):
                dropped.append(f"{row['gene_id']} ({symbol or 'no-symbol'}: excluded)")
                continue
            if include and not any(tok.lower() in text for tok in include):
                dropped.append(f"{row['gene_id']} ({symbol or 'no-symbol'}: failed include filter)")
                continue
            lfc = _float(row["log2FoldChange"])
            if lfc is None:
                dropped.append(f"{row['gene_id']}: missing log2FC")
                continue
            padj = _float(ann.get("padj") or row.get("padj"))
            # Use the table's own significant flag (padj < 0.05 and |log2FC| >= 1).
            if "significant" in ann:
                sig = _bool(ann["significant"])
            else:
                sig = padj is not None and padj < 0.05 and abs(lfc) >= 1
            kept.append(GeneHit(
                gene_id=row["gene_id"],
                ko=row["KO"],
                lfc=lfc,
                padj=padj,
                significant=sig,
                symbol=symbol,
                genename=genename,
            ))
        # unique by gene_id (a gene may be assigned to several KOs of the same enzyme)
        uniq = {}
        for hit in kept:
            if hit.gene_id not in uniq:
                uniq[hit.gene_id] = hit
        return list(uniq.values()), dropped


def _useful_symbols(hits: list[GeneHit], enzyme_name: str) -> list[str]:
    """Return isoform / gene symbols that add information beyond the enzyme abbreviation."""
    enzyme_norm = re.sub(r"[^A-Za-z0-9]+", "", enzyme_name).upper()
    out = []
    seen = set()
    for hit in hits:
        sym = (hit.symbol or "").strip()
        if not sym or sym == hit.gene_id:
            continue
        if re.fullmatch(r"Op\d+", sym):
            continue
        key = re.sub(r"[^A-Za-z0-9]+", "", sym).upper()
        if key == enzyme_norm:
            continue  # e.g. do not print "F3H" under an F3H box
        if key not in seen:
            seen.add(key)
            out.append(sym)
    out.sort(key=lambda s: [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)])
    return out


def aggregate(table: PathwayTables, pathway: str, name: str, kos,
              include=None, exclude=None, prefer_sig_symbols=True) -> EnzymeStatus:
    hits, dropped = table.hits(pathway, kos, include=include, exclude=exclude)
    st = EnzymeStatus(name=name, kos=tuple(kos), dropped=dropped)
    if not hits:
        st.reason_gray = "not detected in this contrast / pathway table"
        return st
    lfcs = [h.lfc for h in hits]
    sig = [h for h in hits if h.significant]
    st.n_genes = len(hits)
    st.n_sig = len(sig)
    st.mean_all = sum(lfcs) / len(lfcs)
    st.mean_sig = (sum(h.lfc for h in sig) / len(sig)) if sig else None
    st.min_lfc = min(lfcs)
    st.max_lfc = max(lfcs)
    st.mixed_all = any(v > 0 for v in lfcs) and any(v < 0 for v in lfcs)
    st.mixed_sig = any(h.lfc > 0 for h in sig) and any(h.lfc < 0 for h in sig)
    st.gene_ids = [h.gene_id for h in hits]
    st.sig_ids = [h.gene_id for h in sig]
    # Colour with the unweighted mean of all genes assigned to this enzyme.
    # Gray dashed if the enzyme is not differentially expressed (no significant gene).
    if st.n_sig == 0:
        st.lfc = None
        st.reason_gray = "detected but not differentially expressed (padj < 0.05 and |log2FC| >= 1)"
    else:
        st.lfc = st.mean_all
        st.reason_gray = ""
    source = sig if (prefer_sig_symbols and sig) else hits
    # If significant symbols add nothing, fall back to all hits.
    symbols = _useful_symbols(source, name) or _useful_symbols(hits, name)
    st.symbols = symbols
    if len(symbols) > 4:
        st.gene_label = ", ".join(symbols[:3]) + ", …"
    else:
        st.gene_label = ", ".join(symbols)
    if st.mixed_sig:
        st.notes.append(
            f"significant genes have opposite directions "
            f"(range {min(h.lfc for h in sig):+.3f} to {max(h.lfc for h in sig):+.3f}); "
            f"box coloured with mean of all {st.n_genes} genes ({st.mean_all:+.3f})"
        )
    return st


def status_record(source, contrast, pathway, st: EnzymeStatus) -> dict:
    return {
        "source": source,
        "contrast": contrast,
        "pathway": pathway,
        "enzyme": st.name,
        "kos": ",".join(st.kos),
        "n_genes": st.n_genes,
        "n_sig": st.n_sig,
        "color_lfc": "" if st.lfc is None else f"{st.lfc:.6f}",
        "mean_all": "" if st.mean_all is None else f"{st.mean_all:.6f}",
        "mean_sig": "" if st.mean_sig is None else f"{st.mean_sig:.6f}",
        "min_lfc": "" if st.min_lfc is None else f"{st.min_lfc:.6f}",
        "max_lfc": "" if st.max_lfc is None else f"{st.max_lfc:.6f}",
        "mixed_all": st.mixed_all,
        "mixed_sig": st.mixed_sig,
        "gray": not st.colored,
        "reason_gray": st.reason_gray,
        "gene_label": st.gene_label,
        "sig_ids": ";".join(st.sig_ids),
        "dropped": "; ".join(st.dropped),
        "notes": " | ".join(st.notes),
    }
