# rules/wgcna_hub.smk — WGCNA 关键模块与候选基因筛选（不重新建网）
# 由主 Snakefile 在 wgcna.smk 后 include；启用条件与拆分前完全相同。
if config.get("wgcna", {}).get("enabled", False):
    # 关键模块与候选基因筛选独立运行；旧项目缺少 hub 段时使用脚本默认值。
    if config["wgcna"].get("hub", {}).get("enabled", False):
        HUB_CONFIG = config["wgcna"].get("hub", {})
        HUB_SOURCE = HUB_CONFIG.get("annotation_source", "eggnog5")
        if HUB_SOURCE not in ("eggnog5", "eggnog7"):
            raise ValueError("wgcna.hub.annotation_source 只能是 eggnog5 或 eggnog7。")
        HUB_ORGDB = "results/annotations/" + HUB_SOURCE + "/orgdb/"
        HUB_ANNOTATION = "results/annotations/" + HUB_SOURCE + "/genes.emapper.annotations"

        rule wgcna_hub:
            input:
                associations="results/wgcna/module_trait_correlations.tsv",
                membership="results/wgcna/gene_module_membership.tsv",
                significance="results/wgcna/gene_trait_significance.tsv",
                genes="results/wgcna/module_genes.tsv",
                de="results/de/de_results.tsv",
                # 功能描述始终依赖所选 eggNOG 注释文件，不在解析时用 is_file() 决定。
                # 关闭 hub 富集时仍然等待该注释；局部入口不会补跑 eggNOG，由 run.sh 检查文件已存在。
                annotation=HUB_ANNOTATION,
                enrichment=([HUB_ORGDB + name for name in ("R_Library", "kegg_pathways.tsv")]
                            if HUB_CONFIG.get("enrichment", True) else []),
                dictionary=str(ROOT / "resources/kegg_pathway_names.tsv"),
                code=str(ROOT / "scripts/wgcna_hub.R"),
                style=str(ROOT / "scripts/plot_style.R"),
                lib=str(ROOT / "scripts/lib/common.R")
            output:
                directory("results/wgcna/hub")
            params:
                settings=(ENV_STAMP, HUB_CONFIG, LFC_SOURCE),
                plotting=config.get("plotting", {})
            threads: 1
            resources:
                mem_mb=node_memory(config["resources"]["r_memory_mb"])
            log:
                "logs/wgcna_hub.log"
            shell:
                """
                mkdir -p logs
                OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
                    {RUN_R} \
                    Rscript {ROOT:q}/scripts/wgcna_hub.R \
                    --plot-config {config[_config_path]:q} \
                    --wgcna-dir results/wgcna --de-results results/de/de_results.tsv \
                    --annotation-root results/annotations \
                    --kegg-dictionary {input.dictionary:q} \
                    --outdir results/wgcna/hub > logs/wgcna_hub.log 2>&1
                """
