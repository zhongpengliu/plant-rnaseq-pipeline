#!/usr/bin/env python3
"""Load existing pathway tables and aggregate gene-level log2FC to enzymes."""

from __future__ import annotations

import csv
import math
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

# Default input root is overridden by build.py (--input-dir / PATHWAY_PUB_INPUT).
DATA_ROOT = Path(os.environ["PATHWAY_PUB_INPUT"]) if os.environ.get("PATHWAY_PUB_INPUT") else Path(".")

SOURCES = ("eggnog5", "eggnog7")


def discover_contrasts(root: Path, sources=SOURCES):
    found = set()
    for source in sources:
        src_dir = root / source
        if not src_dir.is_dir():
            continue
        for child in src_dir.iterdir():
            if child.is_dir() and (child / "gene_ko.tsv").is_file() and (child / "pathway_genes.tsv").is_file():
                found.add(child.name)
    return tuple(sorted(found))


def _bool(v):
    flag = str(v).strip().upper()
    if flag in {"TRUE", "T", "1", "YES"}:
        return True
    if flag in {"FALSE", "F", "0", "NO"}:
        return False
    raise ValueError(f"Invalid significant flag in pathway_genes.tsv: {v!r}")


def _float(v):
    if v is None:
        return None
    s = str(v).strip()
    if s == "" or s.lower() in {"nan", "na", "none", "."}:
        return None
    return float(s)


def _read_tsv(path: Path, required=()):
    with path.open(encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path} lacks required columns {sorted(missing)}")
        return list(reader)


def _comparison(base: Path):
    """Use the recorded analysis settings even if the project YAML later changed."""
    path = base / "summary.tsv"
    rows = _read_tsv(path) if path.exists() else []
    fields = ("factor", "numerator", "denominator", "lfc_source", "gene_padj_cutoff", "min_abs_log2fc")
    metadata = dict.fromkeys(fields, "")
    if rows and "contrast_id" in rows[0]:
        if any(row["contrast_id"] != base.name for row in rows):
            raise ValueError(f"Contrast ID does not match its directory in {path}")
        for key in fields:
            values = {row.get(key) for row in rows}
            if len(values) != 1 or not rows[0].get(key):
                raise ValueError(f"Inconsistent or missing {key} in {path}")
            metadata[key] = rows[0][key]
    return metadata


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
        base = root / source / contrast
        self.metadata = _comparison(base)
        self.subtitle = contrast
        self.nonsignificant_reason = "no mapped gene marked significant in pathway_genes.tsv"
        if self.metadata["numerator"]:
            self.subtitle = "{numerator} vs {denominator} ({factor})".format(**self.metadata)
            self.nonsignificant_reason = (
                "no mapped gene passed padj < {gene_padj_cutoff} and |{lfc_source} log2FC| >= {min_abs_log2fc}"
            ).format(**self.metadata)
        self.gene_ko = _read_tsv(base / "gene_ko.tsv", ("Pathway", "gene_id", "KO", "log2FoldChange"))
        self.pathway_genes = _read_tsv(base / "pathway_genes.tsv", ("Pathway", "gene_id", "significant"))
        self.ann = {}
        for row in self.pathway_genes:
            key = (row["Pathway"], row["gene_id"])
            if key in self.ann:
                raise ValueError(f"Duplicate pathway/gene pair {key} in {base}/pathway_genes.tsv")
            row["significant"] = _bool(row["significant"])
            self.ann[key] = row
        for row in self.gene_ko:
            key = (row["Pathway"], row["gene_id"])
            if key not in self.ann:
                raise ValueError(f"Missing pathway/gene pair {key} in {base}/pathway_genes.tsv")

    def hits(self, pathway: str, kos: list[str] | tuple[str, ...],
             include=None, exclude=None) -> tuple[list[GeneHit], list[str]]:
        include = include or ()
        exclude = exclude or ()
        kept, dropped = [], []
        want = set(kos)
        for row in self.gene_ko:
            if row["Pathway"] != pathway or row["KO"] not in want:
                continue
            ann = self.ann[(row["Pathway"], row["gene_id"])]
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
            if lfc is None or not math.isfinite(lfc):
                dropped.append(f"{row['gene_id']}: missing or non-finite log2FC")
                continue
            padj = _float(ann.get("padj") or row.get("padj"))
            kept.append(GeneHit(
                gene_id=row["gene_id"],
                ko=row["KO"],
                lfc=lfc,
                padj=padj,
                significant=ann["significant"],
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
        st.reason_gray = "no mapped gene with finite log2FC in this pathway table after filtering"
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
        st.reason_gray = table.nonsignificant_reason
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
