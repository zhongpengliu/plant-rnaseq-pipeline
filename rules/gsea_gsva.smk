# rules/gsea_gsva.smk — 预排序 GSEA（fgseaMultilevel）与 GSVA（gsvaParam）
# 只读取已有差异表、归一化计数和 OrgDb 注释，不重跑差异、注释、WGCNA 或 ORA 富集。
if config.get("gsea_gsva", {}).get("enabled", False) or MODE == "gsea-gsva":
    _gsea_cfg = config.get("gsea_gsva", {})
    _gsea_sources = list(_gsea_cfg.get("annotation_sources") or ["eggnog5", "eggnog7"])
    _gsea_contrasts = list(_gsea_cfg.get("comparisons") or [])

    rule gsea_gsva:
        input:
            counts="results/de/normalized_counts.tsv",
            samples=config["samples"],
            contrasts=expand("results/de/contrasts/{contrast}.tsv", contrast=_gsea_contrasts),
            go=expand("results/annotations/{source}/orgdb/gene2go.tsv", source=_gsea_sources),
            kegg=expand("results/annotations/{source}/orgdb/kegg_pathways.tsv", source=_gsea_sources),
            code=str(ROOT / "scripts/run_gsea_gsva.R"),
            runner=str(ROOT / "scripts/run_gsea_gsva.sh")
        output:
            readme="results/gsea_gsva/README.md",
            versions="results/gsea_gsva/software_versions.tsv",
            gsea_summary="results/gsea_gsva/gsea/summary.tsv",
            gsva_transform="results/gsea_gsva/gsva/expression_transform.txt"
        params:
            settings=ENV_STAMP,
            min_size=int(_gsea_cfg.get("min_size", 10)),
            max_size=int(_gsea_cfg.get("max_size", 500)),
            outdir="results/gsea_gsva"
        threads:
            config["resources"]["cores"]
        resources:
            mem_mb=max(int(config["resources"].get("r_memory_mb", 32768)), 32768)
        log:
            "logs/gsea_gsva.log"
        shell:
            """
            mkdir -p logs results/gsea_gsva
            bash {ROOT:q}/scripts/run_gsea_gsva.sh \
                --project . \
                --outdir {params.outdir:q} \
                --lib {ROOT:q}/.r_libs_gsea_gsva \
                --config {config[_config_path]:q} \
                --cores {threads} \
                --min-size {params.min_size} \
                --max-size {params.max_size} \
                > logs/gsea_gsva.log 2>&1
            """
