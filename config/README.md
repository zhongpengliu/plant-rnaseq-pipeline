# Configuration and input identity

The public archive ships reusable templates only. Paths such as
`/path/to/genome.fa`, `/path/to/project`, `CHANGE_ME` and `your_partition`
are deliberately unconfigured placeholders. They are not usable fake data
paths and will not run until you replace them with real, local values.

## Create a writable project

Do not run analyses inside a frozen copy of this repository if you want to
keep the source tree clean. From the workflow root:

```
bash new_project.sh /path/to/project
```

This copies `config.example.yaml` → `config.yaml`, `samples.example.tsv` →
`samples.tsv` and `contrasts.example.tsv` → `contrasts.tsv`. Then edit those
three files (and, if you enable WGCNA, a `traits.tsv` based on
`traits.example.tsv`).

Relative paths in `config.yaml` are resolved from the directory that contains
`config.yaml`, not from the current working directory. Leading `~` and defined
environment variables are expanded. `~/tmp` still lives in the home volume; it
is not the same as a node-local `/tmp`.

## What you must fill in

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
| `resources.cores` / `total_memory_gb` | example integers | Must match the actual Slurm (or local) allocation |

`config/config.database_paths.example.yaml` is a fragment, not a runnable
config. Copy the eggNOG path fields into the project `config.yaml`.

`traits.simulated.example.tsv` contains clearly synthetic numbers for
layout tests only. Do not treat it as measured phenotypes.

## Samples, contrasts and metadata

- `samples.example.tsv`: `sample_id`, `read1`, `read2`, `condition` with
  placeholder FASTQ paths.
- `contrasts.example.tsv`: one `treated_vs_control` contrast.
- `traits.example.tsv`: matching sample IDs and `NA` trait values to be
  replaced with real measurements before WGCNA.
- `metadata.sh` can build `samples.tsv` and `contrasts.tsv` from a sample
  information table and a raw FASTQ directory. It checks that the same FASTQ
  is not referenced twice (including soft and hard links).

Templates alone are not a completed project. Register the real genome,
annotation, FASTQ files and eggNOG databases on your system, then run
`check_envs.sh` and `./run.sh --config ... --dry-run` before a compute job.

## Cluster submission

Slurm scripts in `templates/` use `your_partition`, `/path/to/plant-rnaseq-pipeline`
and `/path/to/project`. Copy them next to the project (or into `logs/`), fill
the placeholders, and submit from a login node. Do not commit filled copies
that contain site-specific home directories.

See also `PORTABILITY_VALIDATION.md` and `MODULE_INTERFACE.md`.
