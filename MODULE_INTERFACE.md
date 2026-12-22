# v28 module interface

Run analyses with `bash run.sh --config /path/to/project/config.yaml`, adding at most one mode from the table. Use `new_project.sh` to create a fresh project and `metadata.sh` to generate sample and comparison tables if needed. See [deployment](PORTABILITY_VALIDATION.md) and [input requirements](config/README.md).

## Shared contract

- Relative input paths resolve against the configuration file's parent directory. Use the complete current configuration template, including the sections for modules that will remain disabled. The project must be writable. Each project's `pipeline/` directory contains the complete release. Execute these commands there or prefix the script name with `pipeline/` from the parent directory.
- `--cores` and `--memory-gb` override the configuration for local Snakemake scheduling. Match the node allocation. A dry run plans the graph and may create `.snakemake` state. `--force-all` requests recomputation within the permitted rules.
- A full run and `--core-only` start from paired reads and check the DE design, including in dry runs. Other modes consume existing project outputs. Supply the actual sample and contrast tables used for the analysis.
- eggNOG 5 and 7 have separate annotations, OrgDBs, enrichment results and pathway products. ORA requires finite `padj` and finite selected log2 fold change. Intersection ORA intersects the eligible backgrounds across the specified comparisons before restricting to each annotation category. An output directory containing unexpected files or a symlink is unsafe for an intersection rerun.
- `--pathway-pub-only` uses its isolated Python environment and existing pathway tables. It bypasses Snakemake, Pixi, Pathview and KEGG. `--dry-run` validates table inputs without drawing figures.

## Slurm execution

`--memory-mode internal` checks an automatic grant and omits memory flags. The default `explicit` requests the budget. Every Snakemake mode accepts `--slurm --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256` or equivalent YAML. Each number after the node count applies to a single host. The workflow uses one batch allocation and one controller. Within an allocation the launcher verifies the grant and reuses it. `--local` keeps execution on the current host. The offline `--pathway-pub-only` route retains its own single-node template. See [resource settings](config/README.md#cluster-submission).

## Required data and outputs

Paths in the last column are relative to the project's `results/` directory.

| Mode | Required inputs | Products |
| --- | --- | --- |
| Full run, no mode flag | Core inputs, databases and taxonomy for selected sources, inputs for enabled branches | Core, selected `annotation_mode` (default `none`) and enabled branches |
| `--core-only` | Paired FASTQ, reference genome and annotation, library type, samples, comparisons and estimable design | `reference/`, `clean/`, `qc/` including MultiQC, `aligned/`, `quanti/`, `de/` |
| `--eggnog5-only` | Representative protein FASTA, protein selection table and eggNOG 5 database | `annotations/eggnog5/` including OrgDB |
| `--eggnog7-only` | Representative protein FASTA, protein selection table, eggNOG 7 database and scratch space | `annotations/eggnog7/` including OrgDB |
| `--orgdb-only eggnog5`, `eggnog7` or `both` | Mapper annotations, protein selection table and taxonomy | `annotations/<source>/orgdb/` and classification plots |
| `--venn-only` | Contrast TSVs and enabled `venn.plots` | `venn/` |
| `--enrichment-only` | Contrast TSVs, OrgDB and KEGG mapping for specified comparisons and sources | `enrichment/` including configured intersections |
| `--intersection-enrichment-only` | Same mapping inputs and contrast tables named in `enrichment.intersections` | `enrichment/<source>/intersections/` |
| `--gsea-gsva-only` | Normalized counts, Wald contrast tables, matching design and nonempty comparison list, GO and/or KEGG mappings for the selected collections | `gsea_gsva/` with GSEA, GSVA scores, limma tests, parameter records, labelled volcanoes and optional panels |
| `--pathway-only` | DESeq2 model, contrast tables, OrgDB, KEGG mappings and map cache or KEGG access. Automatic selection also needs KEGG ORA results | `pathways/` with Pathview products, tables, heatmaps and plot status |
| `--pathway-pub-only` | `gene_ko.tsv` and `pathway_genes.tsv` under each source and contrast in `pathways/` | `pathways_pub/` with diagrams and comparison notes |
| `--wgcna-only` | Raw count matrix, sample and numeric trait tables, enabled WGCNA | `wgcna/` with network, traits, optional stability assessment and configured exports |
| `--wgcna-export-only` | Saved `network.rds`, blockwise TOM files and selected modules | `wgcna/cytoscape/` and optional figures |
| `--wgcna-figures-only` | Existing Cytoscape index and all listed blocks for each requested module | `wgcna/cytoscape_figures/modules.png`, summary, per-module PDF, PNG and plotting tables |
| `--wgcna-hub-only` | Enabled hub analysis, network and trait tables, combined DE table, chosen mapper annotations and any requested OrgDB mappings | `wgcna/hub/` |

For offline diagrams, `--project-dir` can replace `--config`. Optional `--input-dir` and `--output-dir` select separate table and figure roots. Preserve the source tables. See [diagram instructions](scripts/pathway_pub/README.md).

## Numeric outputs and figures

The model, sample statistics and each contrast's tables are independent of the plotting device. `de/sample_statistics.rds` contains PCA coordinates, variance percentages, distances, sample metadata and correlations. `de/deg/<contrast>/plot_data.rds` holds the data for that contrast’s volcano plot and heatmap. The numeric rules own the tested tables. Volcano renderers write figures, display metadata and a points cache. They read existing test results without refitting. If a figure fails, fix the cause and resume with the same command. The RDS files stay in `results/`.

| Volcano input under `results/` | Single-plot folder | Panel folder |
|---|---|---|
| `de/deg/<id>/plot_data.rds` and `de/gene_names.tsv` | `de/deg/<id>/` | `de/volcano_panels/<group>/` |
| `gsea_gsva/gsea/<source>/<id>/<collection>.tsv` | `gsea_gsva/gsea/volcano/<source>/<collection>/<id>/` | `gsea_gsva/gsea/volcano_panels/<source>/<collection>/<group>/` |
| `gsea_gsva/gsva/limma/<source>_<collection>_<id>.tsv` | `gsea_gsva/gsva/volcano/<source>/<collection>/<id>/` | `gsea_gsva/gsva/volcano_panels/<source>/<collection>/<group>/` |

Every single plot has `volcano.{pdf,svg,png}`, `volcano.labels.tsv` and `volcano.summary.tsv`. The internal `volcano.points.rds` supplies the panel renderer. Each group outputs `panels.pdf`, `index.tsv` and `page_NNN.{png,svg}`. The report includes the public products in `04_DEG` and `08_GSEA_GSVA`. It selects active groups and pages explicitly.

## Delivery

Core and full analyses create `final_results/` beside `results/` unless `final_results: false`. Open `report.html` offline or read `12_Statistics/contrasts.tsv` and `04_DEG/<contrast>/`. Figures and tables follow the selected effect size column and per-contrast padj. The working copy of the tables lives in `results/de/deg/`. Run `--report-only` after quality review. It checks the latest successful core/full snapshot, refuses changed inputs and protects files that the user has added or edited. After a partial run, first repeat the matching core/full invocation to confirm the current outputs. Offline publication diagrams remain separate.

## Provenance and review

Each non-dry Snakemake invocation creates a private `results/provenance/<run-id>/manifest.json` recording mode, execution status, resource budget, software inventory and available Git revision. It retains copies of available configuration and input tables, plus their SHA256 hashes and the lockfile hash. Core and full snapshots record the resolved file path, size and modification time for each read role and reference. A report refresh refuses changed inputs. Reference and database records use supplied release labels and file metadata. Keep independent checksums for large datasets where exact content identity is required. Keep this directory private because it contains sample information and local paths.

Inspect `logs/<sample>.alignment.log` and `results/aligned/<sample>.hisat2.log` alongside the saved library and splice-site settings. Run `bash check_run.sh /path/to/project` for a lightweight review. For detailed [quality checks](docs/quality.md), use `bash check_quality.sh /path/to/project` and add `--core-only` after a core run. A successful partial run does not validate the whole project.
