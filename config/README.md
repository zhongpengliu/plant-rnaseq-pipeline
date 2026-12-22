# Configuration and input identity

Replace placeholders such as `/path/to/genome.fa`, `/path/to/project`,
`CHANGE_ME` and `your_partition` with values for your project.

## Create a writable project

From the workflow root, create a new directory outside the checkout.

```
bash new_project.sh /path/to/project
```

This copies `config.example.yaml` → `config.yaml`, `samples.example.tsv` →
`samples.tsv` and `contrasts.example.tsv` → `contrasts.tsv`. Then edit those
three files (and, if you enable WGCNA, a `traits.tsv` based on
`traits.example.tsv`).

Resolve relative paths from the directory containing `config.yaml`.
The launcher expands leading `~` and defined environment variables.
Choose a scratch path on the intended node-local volume.

## Project settings

`--core-only` can run through differential expression without eggNOG
databases or OrgDB settings. The full workflow also requires those fields.

| Field | Template | What to put there |
| --- | --- | --- |
| `project_id` | `CHANGE_ME` | A short name for your own records (not used for grouping) |
| `library_type` | `CHANGE_ME` | `unstranded`, `FR` or `RF` from the actual library protocol |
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

Copy the eggNOG path fields from `config/config.database_paths.example.yaml`
into the project `config.yaml`. The fragment contains only database paths.

`traits.simulated.example.tsv` contains clearly synthetic numbers for
layout tests only. Do not treat it as measured phenotypes.

## v26 samples and comparisons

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

## v26 statistical scope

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
columns as categorical unless listed in `continuous`. For time-specific
effects, define an explicit condition per treatment and time combination.
These pairwise contrasts do not test interactions.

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
to check the core workflow without eggNOG. For the full analysis, set
the database and taxonomy fields and omit `--core-only`.

## Cluster submission

Set `executor: slurm` and edit the `slurm` section, or provide the parameters at launch. CLI values override YAML. `--dry-run` plans without submitting. Slurm submission returns a job ID by default. Add `--wait` to propagate the batch job exit status.

```bash
bash run.sh --config /shared/project/config.yaml --slurm --core-only \
  --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256 --wait
```

Set `--partition`, `--account`, `--qos`, `--time` as required by the site. Quote times in YAML. `--retries 1` allows one extra attempt per failed task within the current allocation. Use `--local` to explicitly override a Slurm configuration on a single host. The standalone publication plotter has its own submission example.

One allocation holds exactly the requested nodes. Each task gets one `srun` step on one host with exclusive CPUs and a memory request. Set per-rule `*_memory_mb` in MiB for Slurm. An oversized task fails the plan even if the combined memory of the nodes is sufficient. The main job log is `logs/slurm-<jobid>.log`. See `results/provenance/<run-id>/steps.jsonl` for task placements, requested resources, elapsed seconds and exit codes.

On an existing allocation launch a single controller directly from the batch script or allocation shell. Do not prefix the controller with `srun` or submit multiple controllers for one project. Match the node count exactly and use explicit `--mem`. The allocation must support concurrent `srun --exact` steps and expose common paths across all nodes. The bundled executor uses the locked Snakemake installation. See [multi-node template](../templates/submit_multinode.slurm).


Slurm scripts in `templates/` use `your_partition`, `/path/to/plant-rnaseq-pipeline`
and `/path/to/project`. Copy them next to the project (or into `logs/`), fill
the placeholders, and submit from a login node. Do not commit filled copies
that contain site-specific home directories.

See also `PORTABILITY_VALIDATION.md` and `MODULE_INTERFACE.md`.
