# rules/pathways.smk — 模块11 KEGG 通路图与通路基因热图
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 11 KEGG通路图和通路基因热图
# ====================================================================
# --pathway-only只用已有结果；全流程的自动选通路可依赖模块10计算。
if config.get("pathway_visualization", {}).get("enabled", False) or MODE == "pathway":
    rule pathway_data:
        input:
            model="results/de/deseq2_dataset.rds",
            de="results/de/contrasts/{contrast}.tsv",
            contrasts=config["contrasts"],
            library="results/annotations/{eggnog}/orgdb/R_Library",
            mapping="results/annotations/{eggnog}/orgdb/kegg_pathways.tsv",
            enrichment=lambda wildcards: [] if config["pathway_visualization"]["pathways"] else [
                f"results/enrichment/{wildcards.eggnog}/{wildcards.contrast}/all/KEGG/significant.tsv"],
            dictionary=str(ROOT / "resources/kegg_pathway_names.tsv"),
            code=str(ROOT / "scripts/prepare_pathways.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            tables=["results/pathways/{eggnog}/{contrast}/" + name for name in PATHWAY_TABLES]
        wildcard_constraints:
            eggnog="eggnog5|eggnog7"
        params:
            # 追踪数据选择参数；字体、缓存路径仅属于下面的绘图规则。
            settings=(ENV_STAMP, config["pathway_visualization"]["pathways"],
                      config["pathway_visualization"]["top_n"], config["pathway_visualization"]["heatmap_genes"],
                      config["enrichment"]["gene_padj_cutoff"], config["enrichment"]["min_abs_log2fc"], LFC_SOURCE),
            # 显式auto/none保证空列表不会在Shell中丢失一个参数。
            pathways=",".join(map(str, config["pathway_visualization"]["pathways"])) or "auto",
            enrichment=lambda wildcards: "none" if config["pathway_visualization"]["pathways"] else
                f"results/enrichment/{wildcards.eggnog}/{wildcards.contrast}/all/KEGG/significant.tsv"
        threads: 1
        resources:
            mem_mb=node_memory(config["resources"]["r_memory_mb"])
        log:
            "logs/{eggnog}.{contrast}.pathway.data.log"
        shell:
            """
            mkdir -p logs
            # 从已有模型做VST并选两组样本；不重新运行DESeq差异拟合。
            {RUN_R} \
                Rscript {ROOT:q}/scripts/prepare_pathways.R \
                --model results/de/deseq2_dataset.rds \
                --de-results results/de/contrasts/{wildcards.contrast:q}.tsv \
                --contrasts {config[contrasts]:q} \
                --contrast {wildcards.contrast:q} \
                --orgdb-library results/annotations/{wildcards.eggnog:q}/orgdb/R_Library \
                --kegg-mapping results/annotations/{wildcards.eggnog:q}/orgdb/kegg_pathways.tsv \
                --kegg-dictionary {ROOT:q}/resources/kegg_pathway_names.tsv \
                --pathways {params.pathways:q} \
                --enrichment {params.enrichment:q} \
                --top-n {config[pathway_visualization][top_n]} \
                --heatmap-genes {config[pathway_visualization][heatmap_genes]:q} \
                --gene-padj-cutoff {config[enrichment][gene_padj_cutoff]} \
                --min-abs-log2fc {config[enrichment][min_abs_log2fc]} \
                --lfc-source {LFC_SOURCE} \
                --outdir results/pathways/{wildcards.eggnog:q}/{wildcards.contrast:q} \
                > logs/{wildcards.eggnog:q}.{wildcards.contrast:q}.pathway.data.log 2>&1
            """

    rule plot_pathways:
        input:
            tables=["results/pathways/{eggnog}/{contrast}/" + name for name in PATHWAY_TABLES],
            code=str(ROOT / "scripts/plot_pathways.R"),
            style=str(ROOT / "scripts/plot_style.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            native=directory("results/pathways/{eggnog}/{contrast}/pathview"),
            heatmaps=directory("results/pathways/{eggnog}/{contrast}/heatmaps"),
            status="results/pathways/{eggnog}/{contrast}/plot_status.tsv"
        wildcard_constraints:
            eggnog="eggnog5|eggnog7"
        params:
            settings=(ENV_STAMP, config.get("plotting", {}), config["pathway_visualization"]["kegg_cache"])
        threads: 1
        resources:
            mem_mb=node_memory(config["resources"]["r_memory_mb"])
        log:
            "logs/{eggnog}.{contrast}.pathway.plot.log"
        shell:
            """
            mkdir -p logs
            # 通路KGML/PNG下载后缓存；热图只读取上一步的Z-score矩阵。
            {RUN_R} \
                Rscript {ROOT:q}/scripts/plot_pathways.R \
                --data-dir results/pathways/{wildcards.eggnog:q}/{wildcards.contrast:q} \
                --outdir results/pathways/{wildcards.eggnog:q}/{wildcards.contrast:q} \
                --kegg-cache {config[pathway_visualization][kegg_cache]:q} \
                --plot-config {config[_config_path]:q} \
                > logs/{wildcards.eggnog:q}.{wildcards.contrast:q}.pathway.plot.log 2>&1
            """
