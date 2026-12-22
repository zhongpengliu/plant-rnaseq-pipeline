# Plant RNA-seq workflow v26

English overview. The complete Chinese manual is in [README.zh-CN.md](README.zh-CN.md).

## Local and multi-node execution

Run on a single host by default. For Slurm, start one controller per project. It schedules concurrent single-node job steps inside one allocation. Source, environments, inputs and project files must be accessible at the same absolute paths on all nodes.

```bash
# From the submission host after installing the workflow and preparing the project
CFG=/shared/project/config.yaml
bash run.sh --config "$CFG" --slurm --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256 --core-only --dry-run
bash run.sh --config "$CFG" --slurm --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256 --core-only
```

This example allocates two nodes with 64 CPUs and 256 GiB **each**. Up to eight alignments can run concurrently at 16 CPUs and 64 GiB per sample, subject to competing tasks and I/O. Use `--partition` to select a queue and `--wait` to wait for completion. Remove `--core-only` after configuring both annotation databases for a full run. Use `--local --cores 64 --memory-gb 256` on a single allocated machine.

See [configuration](config/README.md), [Slurm guide in Chinese](docs/slurm.md), [batch example](templates/submit_multinode.slurm) and [workflow modules](MODULE_INTERFACE.md). The [historical v24 diagram](docs/assets/plant_rnaseq_workflow_en.png) illustrates the scientific steps.

## Standalone v26

Check out or extract this source in a writable directory and create a new project from its templates. Supply your own reads, reference and databases. No earlier workflow checkout, environment, index or output tree is needed.

```bash
bash install_envs.sh --locked
bash check_envs.sh
bash new_project.sh /path/to/project
# Edit config.yaml, samples.tsv and contrasts.tsv in the new project.
bash run.sh --config /path/to/project/config.yaml --core-only --dry-run
bash run.sh --config /path/to/project/config.yaml --core-only
bash check_quality.sh --core-only /path/to/project
```

Keep the template sections in place. Core mode needs no eggNOG data. For a full run configure both eggNOG databases, taxonomy and OrgDB metadata, then omit `--core-only`.

- Supply explicit read pairs and groups. Filename inference requires `metadata.allow_inferred_groups`. Swapping mates invalidates affected cleaning, alignment, counting and downstream results. Reference protein mappings must agree with counted gene IDs and selected transcripts.
- The model preflight checks replication, confounding and rank. Positive log2FC means higher expression in the numerator. Review `significant`, `is_DEG`, `regulation`, optional shrinkage, joint BH for prespecified `primary_comparisons` and the separate thresholds of downstream modules.
- ORA uses finite padj and selected log2FC in both single and intersection backgrounds. Coverage reports distinguish unknown IDs from missing annotations. WGCNA defaults to signed networks. Automatic power uses a matching scan type. Optional leave-one-out stability checks keep module membership fixed.
- Each actual Snakemake invocation stores private snapshots and run metadata in `results/provenance/`. Fill in reference and database `release` fields when known. See [quality checks](docs/quality.md) and the [validation guide](validation/README.md).


## Scope

This public source archive contains the workflow programs, reusable configuration templates, validation scripts, and documentation. It does **not** contain FASTQ files, genome FASTA/GTF, aligner indexes, eggNOG databases, real-read evidence, analysis tables, private reports, pixi or Python environments, or credentials.

`/path/to/genome.fa`, `/path/to/project`, `CHANGE_ME` and `your_partition` are unconfigured placeholders, not usable fake data. Copy the source into a writable project, fill the templates (see [config/README.md](config/README.md)), install the documented tools, then run identity and resource checks. Templates alone are not a completed project. This release does not claim a one-click rerun of any private study, experimental wet-lab validation, or the absence of every software error.

Third-party tools keep their own licenses and citation requirements; see [THIRD_PARTY_NOTICE.md](THIRD_PARTY_NOTICE.md). Version history is in [VERSIONING.md](VERSIONING.md). Environment and acceptance boundaries are in [PORTABILITY_VALIDATION.md](PORTABILITY_VALIDATION.md). Module contracts are in [MODULE_INTERFACE.md](MODULE_INTERFACE.md).

## What the workflow covers

| Stage | Main tools | Default outputs (under the project directory) |
| --- | --- | --- |
| Reference prep | gffread, longest-CDS selection, `map_fasta_ids` | `results/reference/` |
| QC and cleaning | FastQC, fastp, MultiQC | `results/qc/` |
| Alignment | HISAT2, samtools | `results/aligned/` |
| Quantification | featureCounts, edgeR TMM helper | `results/quanti/` |
| Differential expression | DESeq2 | `results/de/` |
| Annotation | eggNOG-mapper v2 (eggNOG 5) and v3 (eggNOG 7), custom OrgDB | `results/annotations/` |
| Overlap plots | Venn / UpSet | `results/venn/` |
| ORA enrichment | clusterProfiler (GO / KEGG, including intersections) | `results/enrichment/` |
| GSEA / GSVA | fgsea on Wald `stat`, GSVA + limma on normalized expression | `results/gsea_gsva/` |
| Pathview maps | pathview (needs KEGG access on first use) | `results/pathways/` |
| Publication pathway figures | offline matplotlib schemes | `results/pathways_pub/` |
| WGCNA | signed blockwise WGCNA, trait correlation, Cytoscape export, concentric-ring networks, hub annotation | `results/wgcna/` |

Default DE thresholds used by downstream filters are `padj < 0.05` and `|log2FC| >= 1`, unless you change them in `config.yaml`. WGCNA is a separate signed network on independently filtered counts; it does not start from the DE gene list.

## Architecture

```
FASTQ + genome/GTF
        │
        ▼
  QC / fastp / HISAT2 / featureCounts
        │
        ▼
     DESeq2 ──────────────────────────► Venn / UpSet
        │
        ├─ eggNOG 5 and/or eggNOG 7 ─► OrgDB ─► ORA enrichment
        │                                 │
        │                                 ├─► GSEA / GSVA
        │                                 └─► Pathview (login node / network)
        │                                         │
        │                                         └─► pathway_pub (offline compute)
        │
        └─ raw counts ─► signed WGCNA ─► trait associations
                                      └─► export / concentric-ring figures / hubs
```

The only analysis entry is `run.sh`. `install_envs.sh` and `check_envs.sh` manage five pixi environments (`workflow`, `tools`, `r`, `eggnog5`, `eggnog7`). Publication figures use a separate `.venv_pathway_pub` created by `scripts/pathway_pub/install_pathway_pub_env.sh`; that environment must not be installed into a pixi prefix. `new_project.sh` copies the generic templates into a new project directory. `metadata.sh` can build sample and contrast tables. `check_run.sh` performs a lightweight post-run file check.

Snakemake rules live in `rules/*.smk`. Failed jobs can be resumed with the same `run.sh` command. `--dry-run` plans the graph; it may still write `.snakemake` under the project directory, so do not dry-run inside a frozen official results tree.

## Quick start

1. Install [pixi](https://pixi.sh) (or set `PIXI_BIN`) on Linux x86_64.
2. From the workflow root: `bash install_envs.sh --locked` then `bash check_envs.sh`.
3. `bash new_project.sh /path/to/project` and edit `/path/to/project/config.yaml`, `samples.tsv` and `contrasts.tsv`. Fill genome, annotation, eggNOG database paths, library type and OrgDB taxonomy fields. See [config/README.md](config/README.md).
4. Plan: `./run.sh --config /path/to/project/config.yaml --dry-run`
5. For local execution match `--cores` and `--memory-gb` to the available resources. For multi-node Slurm use the per-node settings above or the [multi-node template](templates/submit_multinode.slurm).
6. After a full (or core) run: `bash check_run.sh /path/to/project`

Optional environments:

```
bash scripts/install_cytoscape_plot_env.sh      # concentric-ring WGCNA figures
bash scripts/pathway_pub/install_pathway_pub_env.sh
```

## Common `--*-only` modes

Choose one mode. Core mode starts with reads. Other partial modes require the upstream files listed below.

| Flag | What it runs | Typical prerequisite |
| --- | --- | --- |
| *(none)* | Full DAG enabled by `config.yaml` | Filled config + FASTQ + references |
| `--core-only` | FASTQ through DESeq2 and plots | Paired reads, reference and design tables |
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
