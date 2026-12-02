#!/usr/bin/env python3
"""Build publication pathway figures from existing analysis pathway tables.

Reads gene_ko.tsv / pathway_genes.tsv under
  <input-dir>/{eggnog5,eggnog7}/{contrast}/
and writes PNG (300 dpi), PDF and SVG to
  <output-dir>/{eggnog5,eggnog7}/{contrast}/koXXXXX.{png,pdf,svg}

This entry point is offline: it does not call KEGG or Pathview, and it never
writes into results/pathways/.
"""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
# Allow `python -m` or `python build.py` from this directory or as a package.
if str(HERE.parent) not in sys.path:
    sys.path.insert(0, str(HERE.parent))

from pathway_pub import dataio
from pathway_pub.draw_flavonoid import draw as draw_flavonoid
from pathway_pub.draw_calvin import draw as draw_calvin
from pathway_pub.draw_anthocyanin import draw as draw_anthocyanin
from pathway_pub.draw_carotenoid import draw as draw_carotenoid
from pathway_pub.draw_porphyrin import draw as draw_porphyrin
from pathway_pub.draw_photosynthesis import draw as draw_photosynthesis
from pathway_pub.draw_antenna import draw as draw_antenna
from pathway_pub.draw_ribosome import draw as draw_ribosome
from pathway_pub.draw_hormone import draw as draw_hormone


DRAWERS = {
    "ko00195": ("Photosynthesis", draw_photosynthesis),
    "ko00196": ("Photosynthesis - antenna proteins", draw_antenna),
    "ko00710": ("Carbon fixation (Calvin–Benson cycle)", draw_calvin),
    "ko00860": ("Porphyrin and chlorophyll metabolism", draw_porphyrin),
    "ko00906": ("Carotenoid biosynthesis", draw_carotenoid),
    "ko00941": ("Flavonoid biosynthesis", draw_flavonoid),
    "ko00942": ("Anthocyanin biosynthesis", draw_anthocyanin),
    "ko03010": ("Ribosome", draw_ribosome),
    "ko04075": ("Plant hormone signal transduction", draw_hormone),
}

OUTPUT_README = """# Publication pathway figures

Self-drawn 300 dpi PNG + PDF/SVG figures for nine KEGG pathways, coloured with
exact log2FC from existing analysis pathway tables. Style follows the approved
flavonoid template (white background, Source Sans Pro, ColorBrewer RdBu,
vmin=-2 / vmax=2). These figures do not use Pathview or official KEGG basemaps.

## Previews

See `preview/` for a copy of one annotation source / contrast combination
(eggNOG5 plus a preferred or first available contrast, when present).

## All figures

`{eggnog5,eggnog7}/{contrast_id}/koXXXXX.{png,pdf,svg}`

Default subtitle labels for contrast IDs named `LL_*_vs_NL_*` are
LL_1 = 30 days, LL_2 = 45 days, LL_3 = 60 days. Other contrast IDs use the
contrast name as the subtitle. Override or extend this map in
`scripts/pathway_pub/dataio.py` if your experiment uses different labels.

Colour = unweighted mean log2FC of all unique genes mapped to that enzyme's KO
set in the contrast table. Grey dashed boxes: not detected, or detected but not
differentially expressed (padj < 0.05 and |log2FC| >= 1). An asterisk marks
enzymes whose significant isoforms have opposite log2FC signs; the box is still
coloured with the all-gene mean.

This directory is new output (`results/pathways_pub/`). Official Pathview and
heatmap products under `results/pathways/` are not overwritten.
"""


def _flatten_status(source, contrast, pathway, st_map):
    rows = []
    for name, st in st_map.items():
        rows.append(dataio.status_record(source, contrast, pathway, st))
    return rows


def write_tsv(path, rows):
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Draw publication-style simplified KEGG pathway figures from existing tables."
    )
    p.add_argument("--config", help="Project config.yaml; project directory is its parent.")
    p.add_argument("--project-dir", help="Analysis project directory (contains results/pathways).")
    p.add_argument("--input-dir", help="Pathway table root. Default: <project>/results/pathways")
    p.add_argument("--output-dir", help="Figure output root. Default: <project>/results/pathways_pub")
    p.add_argument(
        "--dry-run",
        action="store_true",
        help="Check input tables and output paths, do not write figures.",
    )
    return p.parse_args(argv)


def resolve_paths(args):
    project = None
    if args.config:
        cfg = Path(args.config).expanduser().resolve()
        if not cfg.is_file():
            raise SystemExit(f"--config not found: {cfg}")
        project = cfg.parent
    if args.project_dir:
        project = Path(args.project_dir).expanduser().resolve()
    if args.input_dir:
        input_dir = Path(args.input_dir).expanduser().resolve()
    elif project is not None:
        input_dir = project / "results" / "pathways"
    else:
        raise SystemExit("Please provide --config, --project-dir, or --input-dir.")
    if args.output_dir:
        output_dir = Path(args.output_dir).expanduser().resolve()
    elif project is not None:
        output_dir = project / "results" / "pathways_pub"
    else:
        raise SystemExit("Please provide --output-dir (or --config / --project-dir).")
    if output_dir.resolve() == input_dir.resolve():
        raise SystemExit("Refusing to write into the input pathways directory.")
    if input_dir.name != "pathways_pub" and output_dir.name == "pathways":
        # Extra guard: never clobber official Pathview/heatmap tree.
        raise SystemExit("Refusing to use results/pathways as --output-dir; use results/pathways_pub.")
    return project, input_dir, output_dir


def check_inputs(input_dir: Path) -> list[tuple[str, str]]:
    contrasts = dataio.discover_contrasts(input_dir)
    if not contrasts:
        raise SystemExit(
            "No contrast directories with gene_ko.tsv and pathway_genes.tsv were found under "
            f"{input_dir}/{{eggnog5,eggnog7}}/."
        )
    present = []
    missing_sources = []
    for source in dataio.SOURCES:
        source_hits = 0
        for contrast in contrasts:
            base = input_dir / source / contrast
            if (base / "gene_ko.tsv").is_file() and (base / "pathway_genes.tsv").is_file():
                present.append((source, contrast))
                source_hits += 1
        if source_hits == 0:
            missing_sources.append(source)
    if not present:
        raise SystemExit(f"No usable pathway tables under {input_dir}.")
    if missing_sources:
        print("NOTE: no complete contrast tables for: " + ", ".join(missing_sources))
    return present


def main(argv=None):
    args = parse_args(argv)
    project, input_dir, output_dir = resolve_paths(args)
    pairs = check_inputs(input_dir)
    preview = output_dir / "preview"
    notes = output_dir / "notes"
    print(f"INPUT  {input_dir}")
    print(f"OUTPUT {output_dir}")
    print(f"CONTRASTS {len(pairs)}")
    if args.dry_run:
        print("DRY RUN: inputs look complete; no figures written.")
        return 0

    all_rows = []
    side_rows = []
    written = []
    preview.mkdir(parents=True, exist_ok=True)
    notes.mkdir(parents=True, exist_ok=True)
    preview_contrast = None
    for source, contrast in pairs:
        if source == "eggnog5":
            preview_contrast = contrast
            if contrast in dataio.DEFAULT_CONTRASTS:
                # Prefer the historical mid time-point name when present, else the first eggNOG5 contrast.
                if contrast == "LL_2_vs_NL_2":
                    preview_contrast = contrast
                    break
    if preview_contrast is None and pairs:
        preview_contrast = pairs[0][1]
    preview_source = "eggnog5" if any(s == "eggnog5" and c == preview_contrast for s, c in pairs) else (pairs[0][0] if pairs else "eggnog5")

    for source, contrast in pairs:
        table = dataio.PathwayTables(source, contrast, root=input_dir)
        for ko, (title, drawer) in DRAWERS.items():
            out_base = output_dir / source / contrast / ko
            png, st, extra = drawer(table, out_base)
            written.append(png)
            all_rows.extend(_flatten_status(source, contrast, ko, st))
            # Calvin sidebar enzymes are drawn; flavonoid side enzymes are not
            # (locked main-chain template) and go to a separate table.
            if ko == "ko00710" and isinstance(extra, dict) and extra:
                all_rows.extend(_flatten_status(source, contrast, ko, extra))
            elif ko == "ko00941" and isinstance(extra, dict) and extra:
                for rec in _flatten_status(source, contrast, ko, extra):
                    rec["notes"] = (
                        ((rec.get("notes") or "") + " | not drawn (locked flavonoid template side enzyme)").strip(" |")
                    )
                    side_rows.append(rec)
            print(f"WROTE {png}")
            if source == preview_source and contrast == preview_contrast:
                dest = preview / f"{source}_{contrast}_{ko}.png"
                shutil.copy2(png, dest)
                print(f"PREVIEW {dest}")

    write_tsv(notes / "enzyme_aggregation.tsv", all_rows)
    gray = [r for r in all_rows if str(r["gray"]).lower() == "true"]
    mixed = [r for r in all_rows if str(r["mixed_sig"]).lower() == "true"]
    write_tsv(notes / "gray_dashed_enzymes.tsv", gray)
    write_tsv(notes / "mixed_direction_enzymes.tsv", mixed)
    write_tsv(notes / "flavonoid_side_enzymes_not_drawn.tsv", side_rows)

    src_uncert = HERE / "uncertainties.md"
    if src_uncert.is_file():
        shutil.copy2(src_uncert, notes / "uncertainties.md")
    (output_dir / "README.md").write_text(OUTPUT_README, encoding="utf-8")
    (notes / "README.md").write_text(
        "See ../README.md for figure conventions and uncertainties.md for layout limits.\n",
        encoding="utf-8",
    )
    print(f"figures={len(written)}  enzyme_rows={len(all_rows)}  gray={len(gray)}  mixed_sig={len(mixed)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
