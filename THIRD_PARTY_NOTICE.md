# Third-party software and notices

This workflow calls external tools and R / Python packages. Those components keep their own licenses and citation requirements. This public source tree does not embed their binaries, genome indexes, sequencing data, or eggNOG protein databases. Shipping this source is not a change to any upstream license. This project does not assert a new blanket open-source license for those dependencies in this release.

Environment versions are pinned in `pixi.toml` and `pixi.lock` where pixi manages the install. Additional pinned source installs performed by `install_envs.sh` are recorded there (eggNOG-mapper v3.0.0-beta6; WGCNA 1.73).

## Workflow engines and core tools

| Component | Role | Notes |
| --- | --- | --- |
| pixi | Environment manager | https://pixi.sh |
| Snakemake | Workflow engine | `workflow` environment |
| HISAT2, samtools, Subread (featureCounts), fastp, FastQC, MultiQC, gffread, DIAMOND, MMseqs2 | QC, alignment, counting, search | versions in `pixi.lock` |
| eggNOG-mapper v2.1.15 | eggNOG 5 annotation | Bioconda package in the `eggnog5` environment |
| eggNOG-mapper v3.0.0-beta6 | eggNOG 7 annotation | Official tagged source, sha256-checked in `install_envs.sh` |
| DESeq2, edgeR, clusterProfiler, pathview, AnnotationDbi / AnnotationForge, WGCNA 1.73, GSVA / fgsea (when installed), ggplot2 and related plot packages | Statistical analysis and official figures | R environment; cite the corresponding papers |
| matplotlib, numpy | Offline publication pathway figures | isolated `.venv_pathway_pub` |

## Vendored scripts kept as-is

- `scripts/map_fasta_ids` — FASTA identifier mapping used during reference preparation.
- `scripts/support_scripts/run_TMM_scale_matrix.pl` — TMM scaling helper used with the quantification branch.

These files are included to keep the scientific analysis path reproducible. Their upstream licenses and attribution, if stated in the file headers, still apply. This release does not rewrite their analysis logic.

## Fonts bundled for plotting

- TeX Gyre Termes (Regular, Bold) in `resources/fonts/texgyre-termes/`, used when Times New Roman is not installed for official ggplot figures. License: GUST Font License. See the README in that directory and https://www.gust.org.pl/projects/e-foundry/licenses/GUST-FONT-LICENSE.txt
- Source Sans Pro (Light, Regular, Semibold, Bold) in `scripts/pathway_pub/fonts/`, used only by the v24 publication pathway figures. Upstream: https://github.com/adobe-fonts/source-sans License: SIL Open Font License 1.1

## Local name tables, not annotation databases

`resources/kegg_pathway_names.tsv` and `resources/cog_categories.tsv` are dated snapshots of public KEGG and NCBI COG *name/class* dictionaries for display and classification labels. Provenance is recorded in `resources/provenance.json`. They are not a substitute for official eggNOG or KEGG annotation databases, which you must obtain and configure locally.

## Bootstrap helper

`resources/python_wheels/get-pip.py` is the official pip bootstrap script, used only when a tools-environment Python has no pip / ensurepip and a concentric-ring plot environment must be created. Prefer the documented install scripts when pip is already available.
