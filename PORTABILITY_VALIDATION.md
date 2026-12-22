# v28 deployment and validation

## Install on Linux x86_64

Initialize a new project from an extracted release using `bash new_project.sh /path/to/project`. Use `bash new_project.sh --existing /path/to/project` to fill missing files in an existing directory. Initialization uses Python 3. Change to `/path/to/project/pipeline`. Use a writable checkout and a current [Pixi](https://pixi.sh/) binary. The shell helpers search `PIXI_BIN`, then `PATH`, then `~/.pixi/bin/pixi`. Run these commands in the workflow root.

```bash
bash install_envs.sh --locked
bash check_envs.sh
```

The installer provisions `workflow`, `tools`, `r`, `eggnog5` and `eggnog7`. To refresh one environment, add e.g. `--only r` to the install command. `check_envs.sh` checks all five environments, required programs and R package loading, even if only a subset was installed. A successful check does not verify project data.

- The locked R environment supplies WGCNA 1.74 and GSVA 2.4.9 together with fgsea, limma and the other Bioconductor dependencies. GSEA and GSVA use this same environment. The bundled R tools render labelled volcanoes. Ghostscript from the lockfile combines vector sheets with different page sizes. `check_envs.sh` verifies its availability.
- When the Bioconda post-link step leaves `GO.db` or `org.Hs.eg.db` absent, [the data installer](scripts/install_annotation_data.sh) can extract the corresponding 3.22.0 package from a pinned BioContainers layer hosted on Quay. It verifies the SHA256 digest of downloaded and cached layers, checks the package metadata and requires the SQLite file. No container runtime is needed. Set `RNASEQ_BIOCONTAINERS_CACHE` to share verified archives. An incomplete existing package directory requires inspection before reinstalling.
- The installer verifies the source archive of eggNOG-mapper `v3.0.0-beta6` against its pinned SHA256. Obtain the matching eggNOG databases separately for full annotation.
- Initial setup can require access to conda-forge, Bioconda, Bioconductor data mirrors, Quay and GitHub. Optional Python plotting installers can also use PyPI. Keep TLS and package checks enabled.

Optional publication diagrams and Cytoscape network figures have separate Python environments. Run only the relevant installer after setting up Pixi.

```bash
bash scripts/pathway_pub/install_pathway_pub_env.sh
bash scripts/install_cytoscape_plot_env.sh
```

## Slurm requirements

Use a shared installation and project with consistent absolute paths and a working Slurm client on each execution host. The bundled executor runs concurrent `srun --exact` steps inside one allocation. Validate the [resource settings](config/README.md#cluster-submission) with `--dry-run` before scheduling. See the [live two-node check](validation/README.md) for a reproducible integration test with synthetic reads.

## Validate a new project

1. Follow [the configuration guide](config/README.md). Replace placeholders and verify the genome, matching annotation, library type, independent replicates and comparison directions. Use `metadata.sh` if generating tables from a sample-information file.
2. Match CPU and memory settings to the local or Slurm allocation. Check writable space for temporary files. The eggNOG 7 launcher checks space for a database copy plus a margin when needed. Leave enough additional space for the search and outputs.
3. Plan and run the same scope. The following example requires actual paired FASTQ and reference files. To include enabled modules, omit `--core-only` from all three commands that use it. Supply only the databases selected in `annotation_mode`.

```bash
bash run.sh --config /path/to/project/config.yaml --core-only --dry-run
bash run.sh --config /path/to/project/config.yaml --core-only
bash check_run.sh /path/to/project
bash check_quality.sh --core-only /path/to/project
bash run.sh --config /path/to/project/config.yaml --report-only
```

Dry runs can create Snakemake state. Actual Snakemake runs save private [provenance records](MODULE_INTERFACE.md) in the project. `check_run.sh` reads the latest log and verifies core outputs, including exact sample, index and contrast file identities. `check_quality.sh` writes a [quality report](docs/quality.md) and compares input hashes with the most recent successful full or core run. Review warnings, inspection scope and module logs before interpreting results.

## Test scope

From the workflow root, the first command exercises positive and negative quality checks on simulated files. The second runs a small synthetic six-sample experiment through real core tools, including a repeated invocation that checks for unnecessary recomputation.

```bash
.pixi/envs/workflow/bin/python validation/quality_checks.py
.pixi/envs/workflow/bin/python validation/v28_core.py
```

See [validation](validation/README.md) for additional checks. Some tests exercise scheduling with simulated executables. A dry run, synthetic inputs or simulated software cannot establish accuracy for a new species, database release or study. This repository includes no private reads, genomes, eggNOG databases, precomputed scientific results or wet-lab validation.

## Offline use

Prefetch dependencies, genome files and annotation databases before scheduling offline jobs. Pathview requires access to KEGG for uncached maps. Offline publication diagrams use existing pathway tables and their own Python environment. See [the Slurm example](templates/submit_pathway_pub.slurm). Keep private paths and job logs outside the release.
