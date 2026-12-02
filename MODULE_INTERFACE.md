# Module interface

The only user analysis entry is `run.sh`. Environment setup and checks are `install_envs.sh`, `check_envs.sh` and `check_run.sh`. Project scaffolding is `new_project.sh`; sample/contrast table generation is `metadata.sh`. There is no retired alternative launcher.

Standard compute is scheduled through Snakemake from `run.sh`, except `--pathway-pub-only`, which never starts Snakemake, Pathview, pixi or a KEGG network call.

## Shared contract

- `--config` points to a project `config.yaml`. The project directory is that file's parent. Relative paths are resolved from there.
- `--cores` and `--memory-gb` override `resources.cores` and `resources.total_memory_gb` when given. Allocated resources must be large enough for the enabled modules.
- `--dry-run` plans the DAG and may write `.snakemake` under the project. `--force-all` reruns allowed rules.
- Partial `--*-only` modes fail closed if required inputs are missing or `wgcna.enabled` / hub / Cytoscape module lists are not set when those modes need them. They do not start a raw FASTQ rerun.
- eggNOG 5 and eggNOG 7 annotations, OrgDB objects, enrichment and pathway figures are stored in separate trees and are never merged into one annotation set.
- Intersection output directories are managed by Snakemake. A completed intersection is a no-op on rerun; incomplete results may resume; `--force-all` reruns the rule. A symlink, a non-directory, or unexpected files in the output path stop the launcher.
- Official Pathview / heatmap products go to `results/pathways/`. Publication figures go only to `results/pathways_pub/`.

## Module inputs and outputs

| Mode or module | Required inputs | Writes |
| --- | --- | --- |
| Full run (no mode flag) | Filled `config.yaml`, `samples.tsv`, `contrasts.tsv`, FASTQ, genome, annotation, local eggNOG databases as configured | Enabled branches under `results/` |
| Reference + QC + align + quantify + DE | FASTQ, genome, annotation, library type | `results/reference/`, `results/qc/`, `results/aligned/`, `results/quanti/`, `results/de/` |
| `--eggnog7-only` | Protein FASTA from reference prep; eggNOG 7 database and scratch space | `results/annotations/eggnog7/` |
| `--orgdb-only` | `genes.emapper.annotations` for the chosen source(s) | `results/annotations/<source>/orgdb/` and OrgDB plots |
| `--venn-only` | Contrast TSVs under `results/de/contrasts/` and `deg_overlap` plot lists | `results/venn/` |
| `--enrichment-only` | DE tables, OrgDB mappings, `enrichment.comparisons` | `results/enrichment/` |
| `--intersection-enrichment-only` | The same, plus `enrichment.intersections` | `results/enrichment/<source>/intersections/` |
| `--gsea-gsva-only` | `results/de/normalized_counts.tsv`, listed contrast TSVs, `gene2go.tsv` and `kegg_pathways.tsv` for each annotation source; non-empty `gsea_gsva.comparisons` | `results/gsea_gsva/` |
| `--pathway-only` | DE tables, KO maps; KEGG network or a populated `kegg_cache` | `results/pathways/` |
| `--pathway-pub-only` | `results/pathways/{eggnog5,eggnog7}/{contrast}/gene_ko.tsv` and `pathway_genes.tsv` (discovered contrasts) | `results/pathways_pub/` only |
| `--wgcna-only` | `results/quanti/genes.counts.tsv`, samples table, traits table; `wgcna.enabled: true` | `results/wgcna/` (network, traits, optional figures) |
| `--wgcna-export-only` | `results/wgcna/network.rds` and `results/wgcna/TOM/blockwiseTOM-block.*.RData`; non-empty `wgcna.cytoscape.modules` | `results/wgcna/cytoscape/` and optional figures |
| `--wgcna-figures-only` | `results/wgcna/cytoscape/index.tsv` and module node tables | `results/wgcna/cytoscape_figures/` |
| `--wgcna-hub-only` | `results/wgcna/trait_analysis.rds` and `results/annotations/<source>/genes.emapper.annotations`; `wgcna.hub.enabled` | Hub tables under `results/wgcna/` |

`--pathway-pub-only` accepts `--config`, or `--project-dir`, plus optional `--input-dir` and `--output-dir`. It refuses to use `results/pathways` as the output directory.

## Historical data and portability

Accepted results from an earlier project are read-only inputs to partial modes. Do not overwrite them in place to “clear” a warning. A new species or dataset needs a new writable project, newly filled templates, and newly registered local paths. Site-specific absolute paths in a private deployment are not generic defaults and must not be committed to a public clone.
