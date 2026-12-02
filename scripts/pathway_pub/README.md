# pathway_pub (v24)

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
