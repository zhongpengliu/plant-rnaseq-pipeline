# Configuration and input identity

Replace placeholders such as `/path/to/genome.fa`, `/path/to/project`,
`CHANGE_ME` and `your_partition` with values for your project.

## Create a writable project

From the workflow root, create a new directory outside the checkout.

```
bash new_project.sh /path/to/project
```

The initializer copies the verified release into `pipeline/` and creates `config.yaml` plus header-only `samples.tsv` and `contrasts.tsv`. Run the installer inside that project copy. `--existing` preserves existing files. `--config-only` suppresses the source copy for an already provisioned setup. `--full-comments` includes the full Chinese guide in the YAML. The values are the same in both templates. Add a numeric `traits.tsv` for trait analysis. Keep one reference per project and change reference, taxonomy, resource and library settings for the next project.

Resolve relative paths from the directory containing `config.yaml`.
The launcher expands leading `~` and defined environment variables.
Choose a scratch path on the intended node-local volume.

## Project settings

`--core-only` can run through differential expression without eggNOG
databases or OrgDB settings. The default `annotation_mode: none` also supports full runs with annotation-dependent modules turned off. Choose `eggnog5`, `eggnog7` or `both` to run the selected mapper(s) and OrgDB. For a single source, enrichment, gene sets and hub annotation use that source. When using both, check each module's selection.

| Field | Template | What to put there |
| --- | --- | --- |
| `project_id` | `CHANGE_ME` | A short name for your own records (not used for grouping) |
| `library_type` | `CHANGE_ME` | `unstranded`, `FR` or `RF` from the actual library protocol |
| `fastp.detect_adapter_for_pe` | `true` | Additional PE adapter inference. Disable if the inferred adapter is a genuine transcript sequence. Overlap-based trimming and supplied adapters still apply. |
| `reference.genome` | `/absolute/path/genome.fa` | Genome FASTA |
| `reference.annotation` | `/absolute/path/annotation.gtf` | GFF3 or GTF (gzip allowed) |
| `reference.tax_id` / `genus` / `species` | `CHANGE_ME` | NCBI taxonomy id and Latin genus / species epithet for OrgDB |
| `eggnog5.database_dir` | `/absolute/path/eggnog5_5.0.2` | Official eggNOG 5 bundle for mapper v2.1.15 |
| `eggnog7.database_dir` | `/absolute/path/eggnog7_mapper_3.0` | Official eggNOG 7 bundle for mapper v3.0.0-beta6 |
| `eggnog7.scratch_dir` | `/tmp/rnaseq-eggnog7` | Fast local disk for the eggNOG 7 database copy; prefer node-local storage |
| `orgdb.author` / `maintainer` | `CHANGE_ME` | Names written into the custom OrgDB metadata |
| `samples` / `contrasts` | `samples.tsv` / `contrasts.tsv` | Paths to the tables generated or edited for this project |
| `wgcna.traits` | `traits.tsv` | Numeric trait table if WGCNA is enabled |
| `executor` | `local` | Run locally or set `slurm` to use multiple hosts |
| `resources.cores` / `total_memory_gb` | example integers | Local CPU and memory budgets |
| `slurm.nodes` / `cpus_per_node` / `memory_gb_per_node` | 2 / 64 / 256 | Homogeneous node count, CPUs and GiB per node |

For annotation, copy the relevant eggNOG path fields from `config/config.database_paths.example.yaml`
into the project `config.yaml`. The fragment contains only database paths.

`traits.simulated.example.tsv` contains clearly synthetic numbers for
layout tests only. Do not treat it as measured phenotypes.

## FASTQ discovery

In the project directory, run `bash pipeline/metadata.sh --config config.yaml --discover --raw-dir . --dry-run`. After review, omit `--dry-run` to create a new `metadata/samples.draft.tsv`. This command leaves both active tables unchanged. Standard names include `A_R1_001.fastq.gz`, `A_1.fq` and `A.R1.raw.fastq.gz` and their R2 counterparts. Single-lane Illumina suffixes such as `_L001` are stripped when followed by `_R1`. Multiple lanes for one sample must be reconciled first. Unknown names, duplicate files, missing mates and different library prefixes fail discovery.

A custom pattern must match the entire basename with named groups `sample` and `mate`. The optional `condition` group populates the draft. For example, `LIB23-A_late_2.R1.raw.fastq.gz` below yields sample `A_late_2` and condition `A_late`. Use a single-quoted YAML string so backslashes are preserved.

```yaml
raw_dir: .
metadata:
  filename_pattern: 'LIB[0-9]+-(?P<sample>(?P<condition>.+)_[0-9]+)\.R(?P<mate>[12])\.raw\.fastq\.gz'
```

Edit the existing fields of the template. The CLI option `--pattern` overrides this setting. Without an explicit group pattern, fill in conditions yourself. Review the draft before transferring confirmed rows to `samples.tsv`. Biological pairing, independence and comparison direction require study information.

## v28 samples and comparisons

You can edit the two project TSV files directly. Each row in `samples.tsv`
needs `sample_id`, `read1`, `read2` and `condition`. Combine technical lanes
before analysis. A row of `contrasts.tsv` defines `contrast_id`, `factor`,
`numerator` and `denominator`. Positive log2FC means higher expression in
the numerator. Keep IDs unique and avoid the reserved sample IDs `genes`
and `gene_id`.

Alternatively, set `metadata.sample_info` to a separate TSV containing
`sample_id`, `condition` and any covariates. Provide both read paths or
let the configured suffixes identify the pair under `raw_dir`. Review
`bash metadata.sh --config /path/to/project/config.yaml --dry-run` before
omitting `--dry-run` to generate the two tables and `metadata/groups.tsv`.

Filename inference requires `metadata.allow_inferred_groups: true`.
Use it only if a trailing `-1` or `_1` really is a replicate number.
For example, `Salt_6` and `Salt_24` would both become `Salt`, losing
any timing encoded by those numbers. Prefer explicit conditions.
Set `metadata.primary_pairs: [[treated, control]]` to generate that
direction only. An empty list generates both directions within each
`compare_within` stratum. Use `extra_comparisons` only with this automatic
mode. Generating tables and selecting a family for statistical correction
are separate steps.

## Volcano plots

Use `volcano.labels_per_direction` (0–8, default 4) for the maximum significant labels on each side. Supply a tab-separated `gene_id` and `gene_name` mapping via `volcano.gene_names` to override reference names. Unmatched IDs use the current GFF3/GTF or the original ID. An empty or duplicate key, blank name or entirely incompatible mapping fails validation.

`volcano.panels` defaults to true. `panel_columns` (1–3) and `panel_rows` (1–4) default to 2 and 3. An enabled grid must hold at least two plots. `groups: {}` follows the contrast table for genes and `gsea_gsva.comparisons` for pathways. For named panels, list at least two unique contrast IDs per group. Pathway panels preserve the listed order after filtering to enabled comparisons.

```yaml
volcano:
  labels_per_direction: 4
  gene_names: null
  panels: true
  panel_columns: 2
  panel_rows: 3
  groups:
    time: [A_change, B_change]
```

Use the IDs in your project. For pathway plots enable `gsea_gsva` with an active annotation source, collections and comparisons. See [examples and interpretation](../docs/volcano.md).

## v28 statistical scope

Full and `--core-only` runs check the model before scheduling jobs, including
during dry-runs. For paired samples with measured RNA integrity numbers
(`RIN`), adapt these fields in the existing section.

```yaml
differential_expression:
  design: '~ subject + RIN + condition'
  biological_unit: subject
  continuous: [RIN]
  min_replicates: 2
  primary_comparisons: [treated_vs_control]
  alpha: 0.05
  min_abs_log2fc: 1
```

If subject and condition completely explain `RIN`, its effect cannot
be estimated separately. The simpler paired design is `~ subject + condition`. With
independent samples, use `~ condition` or an identifiable additive design
such as `~ batch + condition`. Additive models require a full-rank matrix,
residual degrees of freedom and complete covariates. The model treats
columns as categorical unless listed in `continuous`. For time-specific effects, use cell labels in a simple condition model, or specify the interaction below.

### Two categorical factors

See [sample rows](samples.interaction.example.tsv) and [contrast rows](contrasts.interaction.example.tsv). With `design: '~ genotype * time'`, each `condition` labels one observed cell. A model can include additional additive terms such as `~ batch + genotype * time`. The crossed factors must be categorical and the matrix estimable. Each row names one `factor`, a `numerator` and a `denominator`, the second factor in `by`, its level in `at` and an optional reference level in `baseline`.

- `time, late, early, genotype, at=B` estimates late minus early within B on the log2 scale.
- Adding `baseline=A` estimates that change in B minus the corresponding change in A. The sign refers to a difference of changes.
- For the same units measured at every time within each genotype, use a globally unique `subject`, `design: '~ subject + genotype * time'`, `biological_unit: subject` and `paired_within: time`. This parameterization models individual intercepts and genotype-specific within-unit changes. It disallows between-genotype main effects. Never pair independent individuals by replicate number.

DESeq2 and GSVA/limma use the same comparison weights. See `results/de/design_matrix.tsv` and `contrast_weights.tsv`. The default `differential_expression.prefilter.mode: total` retains totals ≥ `min_total` (21). Choose `min_samples` to require at least `min_samples` observations ≥ `min_count` or `none` to disable this prefilter. DESeq2's independent filtering still applies. See `gene_filter.tsv` for decisions.

By default, `biological_unit` uses `biological_id` or `subject` when present.
Specify the column if both exist. With neither column, each sample ID is
assumed to represent an independent unit. The software cannot verify this
assumption. Repeated units need a matching blocking factor in the design.
Each condition requires at least `min_replicates` independent units and a
paired comparison needs that many shared units. The minimum of two
does not guarantee adequate power.

| DE output | Interpretation |
| --- | --- |
| `padj`, `significant` | DESeq2 adjusts per contrast. Significance requires finite `padj < alpha`. |
| `is_DEG`, `regulation` | Apply the additional absolute raw log2FC cutoff. Labels are `up`, `down`, `not_DEG` and `untested`. A negative call does not establish equivalence. |
| `primary`, `padj_primary`, `is_DEG_primary` | Predeclare IDs in `primary_comparisons` to apply one BH adjustment across finite raw p-values for all genes and selected comparisons. Use one direction per pair. Other comparisons receive NA for these adjusted results. |
| `log2FoldChange_shrunk`, `is_DEG_shrunk`, `regulation_shrunk` | With `lfc_shrink: true`, ashr gives a separate effect estimate and calls. Raw estimates and p-values remain available. |

Downstream modules use their configured thresholds and `lfc_source`.
Their usual per-contrast `padj` filters do not automatically switch to
`padj_primary`. Screening many comparisons with per-contrast thresholds
does not control pooled FDR.

Run `bash run.sh --config /path/to/project/config.yaml --core-only --dry-run`
to check the core workflow without eggNOG. For all enabled modules, omit `--core-only`.

## Cluster submission

Set `executor: slurm` and edit the `slurm` section, or provide the parameters at launch. CLI values override YAML. `--dry-run` plans without submitting. Slurm submission returns a job ID by default. Add `--wait` to propagate the batch job exit status.

```bash
bash run.sh --config /shared/project/config.yaml --slurm --core-only \
  --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256 --wait
```

Set `--partition`, `--account`, `--qos`, `--time` as required by the site. Quote times in YAML. `--retries 1` allows one extra attempt per failed task within the current allocation. Use `--local` to explicitly override a Slurm configuration on a single host. The standalone publication plotter has its own submission example.

One allocation holds exactly the requested nodes. Each task gets one `srun` step on one host with exclusive CPUs and a per-node memory budget. The default `slurm.memory_mode: explicit` requests memory from Slurm. Use `--memory-mode internal` to omit memory flags and check the site allocation before scheduling. Set per-rule `*_memory_mb` in MiB for Slurm. An oversized task fails the plan even if the combined memory of the nodes is sufficient. The main job log is `logs/slurm-<jobid>.log`. See `results/provenance/<run-id>/steps.jsonl` for task placements, requested resources, elapsed seconds and exit codes.

On an existing allocation launch a single controller directly from the batch script or allocation shell. Do not prefix the controller with `srun` or submit multiple controllers for one project. Match the node count exactly and choose the memory mode allowed by your site. The allocation must support concurrent `srun --exact` steps and expose common paths across all nodes. The bundled executor uses the locked Snakemake installation. See [multi-node template](../templates/submit_multinode.slurm).


Slurm scripts in `templates/` use `your_partition`, `/path/to/plant-rnaseq-pipeline`
and `/path/to/project`. Copy them next to the project (or into `logs/`), fill
the placeholders, and submit from a login node. Do not commit filled copies
that contain site-specific home directories.

See also `PORTABILITY_VALIDATION.md` and `MODULE_INTERFACE.md`.
