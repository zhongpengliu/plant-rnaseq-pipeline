# Plant RNA-seq workflow v28

The workflow version is recorded in [VERSION](VERSION). This tree contains the launcher, rules, analysis scripts, templates, lockfile and development checks needed for a standalone Linux x86_64 installation. Start from a clean copy of this release. No earlier checkout, installed environment or private project is required.

## Independent project layout

- `new_project.sh` copies a verified, self-contained `pipeline/` and creates a neutral configuration and two header-only TSVs. `--existing` preserves input data and existing settings. Set one reference per project. Species settings are inputs to the same analysis code.
- `metadata.sh --discover` recognizes common paired names or a custom pattern and creates a reviewable draft. The grouping and contrast tables remain under the researcher's control.
- `annotation_mode` selects none, either mapper or both. Optional branches are disabled in a fresh project. Each comparison has DEG tables, volcano and heatmap figures. Successful core and full runs export an offline index in `final_results/`. `--report-only` refreshes compatible results after QC.
- Pre-filtering, cell-specific and difference-of-change contrasts, and an identifiable model for repeated units nested within groups are configurable. Inspect `gene_filter.tsv`, `design_matrix.tsv` and `contrast_weights.tsv`. GSVA uses the same contrast definitions.

## Volcanoes in v28

- DESeq2, GSEA and GSVA each have an independent rendering step. DESeq2 keeps its configured effect column, GSEA plots NES, and GSVA plots the signed model coefficient for the score.
- Labels retain IDs, names, direction, rank, effect and adjusted P. Optional study-specific gene names take priority over the reference. The run record tracks the name file's hash.
- Named panel groups use shared axes, ordered contrasts and compact last pages. Methods, annotation sources and collections stay separate. The offline gallery and quality checks follow the current selection.
- Rerunning the same analysis after changing a label or layout option reuses the numerical model. A failed volcano job leaves the statistical tables intact.

## Local and Slurm execution

- Sites with automatic memory grants can set `slurm.memory_mode: internal`. This checks Slurm grants and visible cgroup limits without emitting explicit memory requests. The default `explicit` keeps direct memory requests.

- The default executor is local. The bundled Slurm executor runs the same rules as single-node steps under one Snakemake controller, with per-node CPU and memory limits, shared-path checks, optional retries and task placement records.
- Configure the node count and per-node budgets under `slurm` or on the command line. A dry run checks the plan without submitting a job. The batch launcher verifies the configuration digest when the allocation starts.
- The two backends share the expression model and counts. The scientific behavior described below remains in this release. Keep the locked Snakemake version for the bundled executor.

## Scientific behavior

- The `--core-only` route runs from paired reads through reference preparation, QC, alignment, quantification, MultiQC and DESeq2 without eggNOG databases.
- Snakemake tracks read roles by sample. Reversing a pair triggers fresh cleaning and alignment for that sample, then regenerates dependent counts. A grouping change alone does not invalidate read cleaning.
- The complete exon GTF supplies the gene IDs used for counting and representative protein selection. Ambiguous transcript mappings and incompatible eggNOG query IDs stop the run.
- The sample and model checks enforce unique biological units within a condition, replication, explicit pairing for repeated measures, a full-rank additive or two-factor interaction design and residual degrees of freedom. Declare continuous covariates explicitly.
- DESeq2 distinguishes the per-contrast `significant` flag from the fold-change-qualified `is_DEG` and `regulation` fields. A prespecified set of primary comparisons receives additional joint BH adjustment of finite raw p-values in `padj_primary`.
- Single and intersection ORA require finite adjusted p-values and finite selected log2 fold changes in the background. Gene sets are filtered against each annotation source separately. GSVA uses the study design for limma contrasts.
- Automatic WGCNA power selection requires the scan and network types to match. The example uses signed networks and signed TOM. Optional leave-one-out eigengene diagnostics hold module membership fixed.
- Offline pathway figures use the significance flags and comparison information in the input tables. Labels no longer infer experimental times from contrast IDs.

## Reproducible deployment

In the project copy use `bash pipeline/install_envs.sh --locked`. The Pixi R environment includes WGCNA 1.74, GSVA 2.4.9, fgsea and limma. The [installation notes](PORTABILITY_VALIDATION.md) describe the SHA256-verified BioContainers fallback for two Bioconductor data packages.

Create a new writable project with `bash new_project.sh /path/to/new-project`. Re-enter sample metadata, design, reference, database and resource settings in the current templates. Keep previous results intact. Scientific parameter changes may require fresh computation.

Each non-dry Snakemake invocation records a project-local manifest under `results/provenance/`. Use [quality checks](docs/quality.md) to review outputs and input drift. Keep private configurations, samples, raw data, databases, environments and analysis outputs out of source releases. Synthetic tests establish behavior on those fixtures only.
