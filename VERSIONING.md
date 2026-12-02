# Versioning

This public tree is **v24**, also tagged as public release **v1.0.0**. The source is a book-style Snakemake workflow. Downstream statistical defaults and existing result file names were kept stable unless a version note below says otherwise.

Do not patch a frozen official tree in place. Copy the source to a writable location, fill a new project configuration, and only then compute. Runtime environments (`.pixi/`, `.venv_pathway_pub/`, `.cytoscape_plot_env/`) and project `results/` stay outside the public source identity.

The public package and any private reports or acceptance bundles remain separate. Do not upload private FASTQ, genomes, databases, filled site paths, or results to a public repository.

## Book-style lineage (scientific behaviour)

### v20

Built on the earlier book-style template (v12). Project configuration, analysis commands and result file names were kept. Three input checks were added and remain in later versions:

- The same FASTQ must not be referenced twice (including reachable soft or hard links) when `metadata.sh` writes sample tables or `run.sh` reads them.
- Enrichment and Pathview comparisons are checked against the current contrast table; intersection-only runs use `enrichment.intersections`.
- `featurecounts` switches `primary_only`, `require_both_mapped`, `exclude_chimeric` and `count_multi_mapping` must be YAML booleans, not quoted strings.

### v21

Reliability fixes only; statistical methods were not changed.

- Intersection outputs are managed by Snakemake: a complete result is a no-op on rerun; incomplete results can resume; `--force-all` reruns the rule. Symlinks, non-directories, or unexpected files in the output path still stop the run.
- WGCNA hub descriptions depend on the chosen eggNOG annotation file and wait for it as a formal input, even when hub enrichment is off. `--wgcna-hub-only` does not start eggNOG.
- The configuration error helper is defined before use; `install_envs.sh --only r` no longer mentions a removed `--update` flag.

### v22

After Cytoscape export, the workflow can optionally draw the confirmed concentric-ring network layout (version 4) into `results/wgcna/cytoscape_figures/`, reading export tables only. Default `wgcna.cytoscape.top_genes` remains 200 and `threshold` remains 0.02. A later change of gene count should be archived as a new export release directory, not by overwriting a finished export.

### v23

Adds pre-ranked GSEA and GSVA (`--gsea-gsva-only`, results in `results/gsea_gsva/`). Ranking uses the DESeq2 Wald `stat`. Existing DE, ORA enrichment, WGCNA and Pathview defaults and file names are unchanged. For an already finished project, write a separate config and use the partial mode; do not switch the original project onto a new template and rerun the whole DAG.

### v24 (this public tree, v1.0.0)

Integrates the offline publication-style pathway figure module (`scripts/pathway_pub/`, `run.sh --pathway-pub-only`, `templates/submit_pathway_pub.slurm`). Figures are drawn from existing Pathview tables with matplotlib (PNG 300 dpi, PDF and SVG), and are written only to `results/pathways_pub/`. This module does not call KEGG or Pathview and does not modify upstream statistical results. The isolated environment is `.venv_pathway_pub/`.

v24 is the first public source layout in this repository style (top-level interface, versioning, portability and third-party notices, sanitized templates). It is a source-and-template release, not a claim that every historical private analysis was rerun on this tree.
