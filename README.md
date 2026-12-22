# Plant RNA-seq workflow v28

English overview. The complete Chinese manual is in [README.zh-CN.md](README.zh-CN.md).

## One project, one source tree

Each project has its own `pipeline/`, `config.yaml`, `samples.tsv`, `contrasts.tsv`, `results/` and `final_results/`. For a new plant, initialize a fresh project, point the configuration to its reference and set the applicable taxonomy and database fields. Supply the new study's reads and design tables. The same v28 release works without earlier code, indexes, environments or results.

For an existing data directory, start from that directory on Linux x86_64 with Bash, Python 3, Git and [Pixi](https://pixi.sh/).

```bash
git clone --depth 1 --branch v28 https://github.com/zhongpengliu/plant-rnaseq-pipeline.git pipeline
bash pipeline/new_project.sh --existing . --dry-run
bash pipeline/new_project.sh --existing .
```

For a new directory, run `bash new_project.sh /data/experiment` from a clean source copy and then `cd /data/experiment`. The initializer copies the files listed in the verified release manifest and creates a configuration plus header-only tables. Add `--full-comments` to include the annotated Chinese configuration. `--existing` checks the source manifest even for an in-place checkout. It preserves existing project files and stops before writing if the release is incomplete or modified.

```bash
bash pipeline/install_envs.sh --locked
bash pipeline/check_envs.sh
bash pipeline/metadata.sh --config config.yaml --discover --raw-dir . --dry-run
# Remove --dry-run to create metadata/samples.draft.tsv. Review pairs and supply groups.
# Complete config.yaml, samples.tsv and contrasts.tsv before scheduling.
bash pipeline/run.sh --config config.yaml --core-only --dry-run
bash pipeline/run.sh --config config.yaml --core-only
bash pipeline/check_quality.sh --core-only --config config.yaml
bash pipeline/run.sh --config config.yaml --report-only
```

Read the [configuration guide](config/README.md) before choosing resources, strand orientation or model. `--core-only` covers paired reads through DESeq2. Omit it from both analysis and QC to include enabled branches. Set `annotation_mode` to `none` (default), `eggnog5`, `eggnog7` or `both`. Annotation-based analyses need the selected databases, taxonomy and OrgDB metadata.

Open `final_results/report.html` after a successful core or full run. Keep the whole directory together. It includes sample statistics, matrices, PCA and correlations, per-contrast tables, volcano plots, heatmaps, model weights and selected outputs from active modules. `tested_genes.tsv` contains all retained genes including rows without an adjusted p-value. `all.tsv` lists the DEGs, split by direction in `up.tsv` and `down.tsv`. The original working files and provenance stay in `results/`. Refresh the report after QC using `--report-only`. User additions or edits inside the export prevent automatic replacement. Keep notes outside the export.

## Volcano plots and multi-contrast panels

Open the volcano section of `final_results/report.html`. DESeq2 volcanoes are part of the core run. For pathway volcanoes, set the annotation source, fill `gsea_gsva.comparisons` with contrast IDs, enable `gsea_gsva.enabled` and run the full workflow. GSEA uses NES and fgsea `padj`. GSVA uses the limma score difference and `adj.P.Val`. The gene fold-change cutoff applies only to DESeq2.

By default each direction shows up to four significant labels, ranked by adjusted P, absolute effect and ID. `volcano.gene_names` optionally points to a `gene_id` / `gene_name` TSV. Other gene labels come from the reference, with the original ID as a fallback. Pathway labels use `term_name`. The full names and values are in `volcano.labels.tsv`.

With two or more comparisons, `volcano.groups: {}` uses the configured order and a 2 × 3 grid. Set named groups or disable panels with `volcano.panels: false`. Each group has shared axes, a multipage PDF, SVG and PNG pages and `index.tsv`. See the [configuration](config/README.md#volcano-plots) and [volcano guide in Chinese](docs/volcano.md).

## Local and multi-node execution

Use `--local --cores 64 --memory-gb 256` to run on one allocated host. The Slurm executor uses one controller per project and schedules concurrent single-node steps in one allocation. Share absolute paths across hosts. Plan from the project directory, then replace `--dry-run` with `--wait` to submit and wait.

```bash
bash pipeline/run.sh --config config.yaml --core-only --slurm \
  --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256 --dry-run
```

Use `--memory-mode internal` at sites that assign memory automatically. The executor omits explicit memory flags and checks the configured budget against the grant. The default `explicit` requests memory from Slurm. See the [Slurm guide](docs/slurm.md), [internal budget template](templates/submit_internal.slurm) and [module reference](MODULE_INTERFACE.md).

## Scientific checks

- Supply explicit read pairs and groups. Automatic group inference in the legacy suffix mode requires `metadata.allow_inferred_groups`. Discovery leaves groups blank unless a named capture supplies them. Swapping mates invalidates affected cleaning, alignment, counting and downstream results. Reference protein mappings must agree with counted gene IDs and selected transcripts.
- The model preflight checks replication, confounding and rank. Ordinary contrasts compare numerator with denominator. For `~ genotype * time`, use `by`, `at` and optionally `baseline` for simple effects or differences of changes. See [interaction examples](config/contrasts.interaction.example.tsv). Review `significant`, `is_DEG`, `regulation`, optional shrinkage, joint BH for prespecified `primary_comparisons` and the separate thresholds of downstream modules.
- ORA uses finite padj and selected log2FC in both single and intersection backgrounds. Coverage reports distinguish unknown IDs from missing annotations. WGCNA defaults to signed networks. Automatic power uses a matching scan type. Optional leave-one-out stability checks keep module membership fixed.
- Each actual Snakemake invocation stores private snapshots and run metadata in `results/provenance/`. Fill in reference and database `release` fields when known. See [quality checks](docs/quality.md) and the [validation guide](validation/README.md).


## Scope

This public source archive contains the workflow programs, reusable configuration templates, validation scripts, and documentation. It does **not** contain FASTQ files, genome FASTA/GTF, aligner indexes, eggNOG databases, real-read evidence, analysis tables, private reports, pixi or Python environments, or credentials.

`/path/to/genome.fa`, `/path/to/project`, `CHANGE_ME` and `your_partition` are unconfigured placeholders, not usable fake data. Copy the source into a writable project, fill the templates (see [config/README.md](config/README.md)), install the documented tools, then run identity and resource checks. Templates alone are not a completed project. This release does not claim a one-click rerun of any private study, experimental wet-lab validation, or the absence of every software error.

Third-party tools keep their own licenses and citation requirements; see [THIRD_PARTY_NOTICE.md](THIRD_PARTY_NOTICE.md). Version history is in [VERSIONING.md](VERSIONING.md). Environment and acceptance boundaries are in [PORTABILITY_VALIDATION.md](PORTABILITY_VALIDATION.md). Module contracts are in [MODULE_INTERFACE.md](MODULE_INTERFACE.md).

## What the workflow covers

| Stage | Main tools | Outputs when enabled (under the project directory) |
| --- | --- | --- |
| Reference prep | gffread, longest-CDS selection, `map_fasta_ids` | `results/reference/` |
| QC and cleaning | FastQC, fastp, MultiQC | `results/qc/` |
| Alignment | HISAT2, samtools | `results/aligned/` |
| Quantification | featureCounts, edgeR TMM helper | `results/quanti/` |
| Differential expression | DESeq2 | `results/de/` |
| Annotation | eggNOG 5, eggNOG 7 or both, with a separate OrgDB for each | `results/annotations/` |
| Overlap plots | Venn / UpSet | `results/venn/` |
| ORA enrichment | clusterProfiler (GO / KEGG, including intersections) | `results/enrichment/` |
| GSEA / GSVA | fgsea on Wald `stat`, GSVA + limma on normalized expression | `results/gsea_gsva/` |
| Pathview maps | pathview (needs KEGG access on first use) | `results/pathways/` |
| Publication pathway figures | offline matplotlib schemes | `results/pathways_pub/` |
| WGCNA | signed blockwise WGCNA, trait correlation, Cytoscape export, concentric-ring networks, hub annotation | `results/wgcna/` |

Default DE thresholds used by downstream filters are `padj < 0.05` and `|log2FC| >= 1`, unless you change them in `config.yaml`. WGCNA uses independently filtered counts and defaults to a signed network.

## Architecture

[Vector roadmap](docs/assets/plant_rnaseq_workflow_en.svg) · [High-resolution PNG](docs/assets/plant_rnaseq_workflow_en.png)

![v28 workflow from paired reads and a reference through QC, expression and optional modules](docs/assets/plant_rnaseq_workflow_en.png)

Gene counts feed differential analysis and WGCNA independently. Functional annotation starts with the reference proteins. Enrichment, pathway mapping and hub annotation require the relevant gene mappings. The diagram groups modules by purpose. Snakemake schedules work according to the actual file dependencies.

The only analysis entry is `run.sh`. `install_envs.sh` and `check_envs.sh` manage five pixi environments (`workflow`, `tools`, `r`, `eggnog5`, `eggnog7`). Publication figures use a separate `.venv_pathway_pub` created by `scripts/pathway_pub/install_pathway_pub_env.sh`; that environment must not be installed into a pixi prefix. `new_project.sh` initializes a standalone project. `metadata.sh --discover` writes a sample draft only. See `bash pipeline/metadata.sh --help` for other modes. `check_run.sh` performs a lightweight post-run file check.

Snakemake rules live in `rules/*.smk`. Failed jobs can be resumed with the same `run.sh` command. `--dry-run` plans the graph; it may still write `.snakemake` under the project directory, so do not dry-run inside a frozen official results tree.

For optional plotting environments, run these commands inside `pipeline/`.

```bash
bash scripts/install_cytoscape_plot_env.sh
bash scripts/pathway_pub/install_pathway_pub_env.sh
```

## Common `--*-only` modes

Choose one mode. Core mode starts with reads. Other partial modes require the upstream files listed below.

| Flag | What it runs | Typical prerequisite |
| --- | --- | --- |
| *(none)* | Full DAG enabled by `config.yaml` | Filled config + FASTQ + references |
| `--core-only` | FASTQ through DESeq2 and plots | Paired reads, reference and design tables |
| `--report-only` | Refresh the offline report and selected files | Latest run succeeded in core or full mode with unchanged inputs and configuration |
| `--eggnog5-only` | eggNOG 5 annotation and OrgDB plots | Representative protein FASTA and selections |
| `--eggnog7-only` | eggNOG 7 annotation and OrgDB plots | Protein FASTA from reference prep |
| `--orgdb-only {eggnog5\|eggnog7\|both}` | Rebuild OrgDB / plots | Existing mapper annotation files |
| `--venn-only` | Venn / UpSet | DE contrast tables |
| `--enrichment-only` | ORA enrichment and intersection plots | DE tables + OrgDB |
| `--intersection-enrichment-only` | Intersection enrichment only | DE tables + OrgDB |
| `--gsea-gsva-only` | GSEA and GSVA | `normalized_counts.tsv`, contrast TSVs, OrgDB mappings; fill `gsea_gsva.comparisons` |
| `--pathway-only` | Pathview + official heatmaps | DE tables + KO maps; first-time KEGG download needs network |
| `--pathway-pub-only` | Offline publication vector figures | Existing `results/pathways/{eggnog5,eggnog7}/{contrast}/gene_ko.tsv` and `pathway_genes.tsv` |
| `--wgcna-only` | Network + traits + optional figures | `results/quanti/genes.counts.tsv`, samples and traits; `wgcna.enabled: true` |
| `--wgcna-export-only` | Cytoscape export (+ figures if enabled) | `network.rds` and blockwise TOM |
| `--wgcna-figures-only` | Concentric-ring figures only | `results/wgcna/cytoscape/` export tables |
| `--wgcna-hub-only` | Hub annotation | `trait_analysis.rds` and the chosen eggNOG annotation file |

`--pathway-pub-only` is handled before pixi or Snakemake starts. It never writes into `results/pathways/`. You may also pass `--project-dir`, `--input-dir` and `--output-dir`.

`--force-all` reruns allowed rules. Intersection directories that are symlinks, not directories, or that contain files outside the rule will stop the launcher so unrelated content is not overwritten.

## Cluster, login-node and offline notes

- **Compute nodes are often offline.** HISAT2, featureCounts, DESeq2, eggNOG (once databases are local), enrichment, WGCNA and `--pathway-pub-only` can run without the internet if the pixi environments and databases are already installed.
- **Pathview needs outbound access to KEGG** the first time a map is fetched (`pathway_visualization.kegg_cache`). Run `--pathway-only` (or a full run that includes it) on a login node or a partition with network access. After the cache exists, later Pathview jobs may reuse it.
- **Do not use Pathview on a dark compute node** and expect it to download maps. For paper figures, generate official Pathview tables where the network is available, then submit `templates/submit_pathway_pub.slurm` on an offline node.
- eggNOG 7 copies its database to `eggnog7.scratch_dir`. Prefer node-local disk and check free space before the copy (the launcher does this unless the annotation already exists).
- Keep filled Slurm scripts and site paths out of public clones.

## Layout

```
run.sh, install_envs.sh, check_envs.sh, check_run.sh, check_quality.sh, new_project.sh, metadata.sh
pixi.toml, pixi.lock, Snakefile
config/          templates and config/README.md
rules/           Snakemake modules
scripts/         analysis scripts, including scripts/pathway_pub/
templates/       generic Slurm scripts
resources/       local KEGG/COG name tables and plot fonts (not protein databases)
docs/            manuals, simulated plot previews, roadmap figures (docs/assets/)
validation/      lightweight checks (no runtime evidence dumps)
```

Vendored helpers `scripts/map_fasta_ids` and `scripts/support_scripts/run_TMM_scale_matrix.pl` are kept as-is.

## Scientific limits

Functional assignments from eggNOG (including IEA GO terms), enrichment, GSEA/GSVA, co-expression hubs and self-drawn pathway schemes are computational evidence. They are not experimental validation of regulation. WGCNA module–trait correlations are associations, not causation. Publication pathway colours are unweighted mean log2FC values over genes mapped to an enzyme's KO set; grey dashed boxes mean not detected or not differentially expressed under the configured thresholds.
