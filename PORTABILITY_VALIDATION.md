# Portability and validation boundaries

## What this package is

A public source tree for Linux x86_64: programs, generic configuration templates, pixi lock/manifest, lightweight checks, and documentation of method scope. It is not a Git checkout of a private cluster project, and it does not include onsite FASTQ, genomes, indexes, eggNOG databases, filled absolute paths, or accepted scientific results.

Private deployments typically reuse an already installed pixi tree, local databases and a shared filesystem. Those identities belong in the onsite project configuration, not in this repository.

## Environment setup

1. Install pixi, or set `PIXI_BIN` to an existing binary. Helper `scripts/lib/pixi.sh` searches `PIXI_BIN`, then `PATH`, then `~/.pixi/bin/pixi`.
2. From the workflow root run `bash install_envs.sh`. Use `--only workflow|tools|r|eggnog5|eggnog7` to install one environment, and `--locked` to require the shipped `pixi.lock`.
3. eggNOG-mapper v3 (tag `v3.0.0-beta6`, sha256 checked) and WGCNA 1.73 (CRAN source, sha256 checked) are installed by `install_envs.sh` on top of the pixi environments. The script does not download eggNOG *databases*.
4. Run `bash check_envs.sh`. This is read-only. It checks pixi, `pixi.lock`, the five environments, required binaries, and a fixed list of R packages. Missing items are listed; the exit code is 0 only when all are present.
5. Optional, isolated environments (never written into `.pixi/`):
   - `bash scripts/pathway_pub/install_pathway_pub_env.sh` — matplotlib + numpy for `--pathway-pub-only`
   - `bash scripts/install_cytoscape_plot_env.sh` — concentric-ring figures
   - `bash scripts/install_gsea_gsva_env.sh` — GSEA/GSVA R packages if they are not already available

The first `install_envs.sh` on a new machine may need network access to conda / GitHub / CRAN. After the environments and databases are in place, most compute can be offline.

## Project checks before compute

- Copy templates with `new_project.sh` and replace every `CHANGE_ME` and `/path/to/...` placeholder. See `config/README.md`.
- `metadata.sh` (optional) builds sample and contrast tables and rejects duplicate FASTQ references.
- `./run.sh --config /path/to/project/config.yaml --dry-run` shows the plan. Do this in a writable project directory, not on a frozen results tree.
- Resource fields in `config.yaml` (or `--cores` / `--memory-gb`) must match the actual Slurm or local allocation. A large default in a comment does not override a smaller job script.
- eggNOG 7 scratch space is checked by the launcher when that annotation will run.

## After a run

`bash check_run.sh /path/to/project` looks at the latest Snakemake log for a clean completion, then checks that a small set of core files exist (reference peptide FASTA, MultiQC report, count and TPM matrices, DE table and PCA, BAM count vs samples, contrast-file count vs `contrasts.tsv`). It does not certify every optional module, and it is not a substitute for reading module logs.

`validation/` holds additional development-time scripts and notes. Runtime evidence dumps from private hosts are not part of this public tree.

## Offline cluster deployment

- Install environments and prefetch eggNOG databases, genome files and (if you use Pathview) a KEGG map cache on a machine with network access, then use those local copies on compute nodes.
- Run Pathview (`--pathway-only` or a full run that includes it) where KEGG can be reached, or after `pathway_visualization.kegg_cache` is already populated.
- Run `--pathway-pub-only` on offline compute nodes from existing `results/pathways/` tables. See `templates/submit_pathway_pub.slurm`.
- The current delivery does not fabricate unused inputs and is not a validated one-click workflow for arbitrary new datasets.

## What this release does not claim

No full biological rerun of a private project is included. No wet-lab validation is included. Passing `check_envs.sh` and `check_run.sh` means the documented environment pieces and a core file set are present, not that every figure is publication-ready or that the workflow is error-free on every genome. Report exact versions from `pixi.lock` and your local database identities with any analysis.
