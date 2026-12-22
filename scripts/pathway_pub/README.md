# pathway_pub (v26)

Offline publication-style pathway figures. Reads existing
`<project>/results/pathways/{eggnog5,eggnog7}/{contrast}/gene_ko.tsv` and
`pathway_genes.tsv`, and writes only to
`<project>/results/pathways_pub/`.

## Entry

From the workflow root:

```
./run.sh --config /path/to/project/config.yaml --pathway-pub-only
```

or equivalently:

```
./run.sh --pathway-pub-only --project-dir /path/to/project   --input-dir /path/to/project/results/pathways   --output-dir /path/to/project/results/pathways_pub
```

This mode never starts Snakemake, Pathview, or a KEGG network call, and it
does not write into `results/pathways/`. All other `run.sh` modes are unchanged.

The Python environment is `<workflow-root>/.venv_pathway_pub/` (isolated).
Create it with `scripts/pathway_pub/install_pathway_pub_env.sh`. Do not install
these packages into a pixi environment prefix.

## Contrast labels and thresholds

The `significant` flag in `pathway_genes.tsv` determines which genes pass
the original analysis thresholds. Each pathway and gene in `gene_ko.tsv`
must have exactly one matching record in `pathway_genes.tsv`. Add
`--dry-run` to validate these tables without writing figures.

New pathway tables record the comparison direction, factor, fold-change
source and thresholds in `summary.tsv`. The figure subtitle gives the
numerator vs denominator. The output `notes/comparisons.tsv` lists the
recorded settings. With older tables, the subtitle uses the contrast ID
and missing metadata fields remain blank. No sample times are inferred.
`--config` locates the project. Changes to thresholds in that file take
effect after rerunning the pathway analysis that produces the source tables.
