# rules/enrichment.smk — 模块10 GO/KEGG 富集与绘图
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 10 差异基因 GO／KEGG 富集：统计计算 → 独立绘图
# ====================================================================
# 全流程由 enabled 控制；--enrichment-only 只读取已有差异表和注释。
if (config.get("enrichment", {}).get("enabled", False) or MODE in ("enrichment", "intersection-enrichment") or
    (MODE == "all" and config.get("pathway_visualization", {}).get("enabled", False)
     and not config["pathway_visualization"]["pathways"])):
    rule functional_enrichment:
        input:
            de="results/de/contrasts/{contrast}.tsv",
            library="results/annotations/{eggnog}/orgdb/R_Library",
            kegg="results/annotations/{eggnog}/orgdb/kegg_pathways.tsv",
            dictionary=str(ROOT / "resources/kegg_pathway_names.tsv"),
            ora=str(ROOT / "scripts/lib/enrichment.R"),
            code=str(ROOT / "scripts/run_enrichment.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            tables=["results/enrichment/{eggnog}/{contrast}/" + name for name in ENRICHMENT_TABLES]
        wildcard_constraints:
            eggnog="eggnog5|eggnog7",
            contrast="[^/]+"
        params:
            # 只记录计算参数；plot_top_n 和 plotting 的变化不会重算富集。
            settings=(ENV_STAMP, config["enrichment"]["gene_padj_cutoff"],
                      config["enrichment"]["min_abs_log2fc"], config["enrichment"]["p_adjust_cutoff"],
                      config["enrichment"]["min_gs_size"], config["enrichment"]["max_gs_size"], LFC_SOURCE)
        threads:
            1
        resources:
            mem_mb=node_memory(config["resources"]["r_memory_mb"])
        log:
            "logs/{eggnog}.{contrast}.enrichment.log"
        shell:
            """
            mkdir -p logs
            # 同一比较的 all/up/down 共用背景；5 和 7 使用各自注释。
            {RUN_R} \
                Rscript {ROOT:q}/scripts/run_enrichment.R \
                --de-results results/de/contrasts/{wildcards.contrast:q}.tsv \
                --orgdb-library results/annotations/{wildcards.eggnog:q}/orgdb/R_Library \
                --kegg-mapping results/annotations/{wildcards.eggnog:q}/orgdb/kegg_pathways.tsv \
                --kegg-dictionary {ROOT:q}/resources/kegg_pathway_names.tsv \
                --gene-padj-cutoff {config[enrichment][gene_padj_cutoff]} \
                --min-abs-log2fc {config[enrichment][min_abs_log2fc]} \
                --lfc-source {LFC_SOURCE} \
                --p-adjust-cutoff {config[enrichment][p_adjust_cutoff]} \
                --min-gs-size {config[enrichment][min_gs_size]} \
                --max-gs-size {config[enrichment][max_gs_size]} \
                --outdir results/enrichment/{wildcards.eggnog:q}/{wildcards.contrast:q} \
                > logs/{wildcards.eggnog:q}.{wildcards.contrast:q}.enrichment.log 2>&1
            """

    rule plot_enrichment:
        input:
            tables=["results/enrichment/{eggnog}/{contrast}/" + mode + "/" + analysis + "/significant.tsv"
                    for mode in ("all", "up", "down") for analysis in ("GO_BP", "GO_CC", "GO_MF", "KEGG")],
            code=str(ROOT / "scripts/plot_enrichment.R"),
            style=str(ROOT / "scripts/plot_style.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            plots=["results/enrichment/{eggnog}/{contrast}/" + name for name in ENRICHMENT_PLOTS]
        wildcard_constraints:
            eggnog="eggnog5|eggnog7",
            contrast="[^/]+"
        params:
            settings=ENV_STAMP,
            plotting=config.get("plotting", {}),
            top_n=config["enrichment"]["plot_top_n"]
        threads:
            1
        resources:
            mem_mb=node_memory(config["resources"]["r_memory_mb"])
        log:
            "logs/{eggnog}.{contrast}.enrichment.plot.log"
        shell:
            """
            mkdir -p logs
            # 仅从显著结果表取展示条目；完整检验结果不会被截断或改写。
            {RUN_R} \
                Rscript {ROOT:q}/scripts/plot_enrichment.R \
                --plot-config {config[_config_path]:q} \
                --top-n {config[enrichment][plot_top_n]} \
                --outdir results/enrichment/{wildcards.eggnog:q}/{wildcards.contrast:q} \
                > logs/{wildcards.eggnog:q}.{wildcards.contrast:q}.enrichment.plot.log 2>&1
            """

    rule intersection_enrichment:
        input:
            de=lambda wc: [f"results/de/contrasts/{contrast}.tsv"
                for contrast in config["enrichment"]["intersections"][wc.intersection]],
            library="results/annotations/{eggnog}/orgdb/R_Library",
            kegg="results/annotations/{eggnog}/orgdb/kegg_pathways.tsv",
            dictionary=str(ROOT / "resources/kegg_pathway_names.tsv"),
            ora=str(ROOT / "scripts/lib/enrichment.R"),
            code=str(ROOT / "scripts/run_intersection_enrichment.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            tables=["results/enrichment/{eggnog}/intersections/{intersection}/" + name
                    for name in ENRICHMENT_TABLES]
        wildcard_constraints:
            eggnog="eggnog5|eggnog7",
            intersection="|".join(re.escape(name) for name in config["enrichment"].get("intersections", {})) or "(?!)"
        params:
            settings=(ENV_STAMP, config["enrichment"]["gene_padj_cutoff"],
                      config["enrichment"]["min_abs_log2fc"], config["enrichment"]["p_adjust_cutoff"],
                      config["enrichment"]["min_gs_size"], config["enrichment"]["max_gs_size"], LFC_SOURCE),
            comparisons=lambda wc: config["enrichment"]["intersections"][wc.intersection],
            project_config=config["_config_path"]
        threads:
            1
        resources:
            mem_mb=node_memory(config["resources"]["r_memory_mb"])
        log:
            "logs/{eggnog}.{intersection}.intersection_enrichment.log"
        shell:
            """
            mkdir -p logs
            {RUN_R} Rscript {ROOT:q}/scripts/run_intersection_enrichment.R \
                {params.project_config:q} {ROOT:q} {wildcards.intersection:q} {wildcards.eggnog:q} \
                > {log:q} 2>&1
            """

    rule plot_intersection_enrichment:
        input:
            tables=["results/enrichment/{eggnog}/intersections/{intersection}/" + mode + "/" + analysis + "/significant.tsv"
                    for mode in ("all", "up", "down") for analysis in ("GO_BP", "GO_CC", "GO_MF", "KEGG")],
            code=str(ROOT / "scripts/plot_enrichment.R"),
            style=str(ROOT / "scripts/plot_style.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            plots=["results/enrichment/{eggnog}/intersections/{intersection}/" + name for name in ENRICHMENT_PLOTS]
        wildcard_constraints:
            eggnog="eggnog5|eggnog7",
            intersection="|".join(re.escape(name) for name in config["enrichment"].get("intersections", {})) or "(?!)"
        params:
            settings=ENV_STAMP,
            plotting=config.get("plotting", {}),
            top_n=config["enrichment"]["plot_top_n"]
        threads:
            1
        resources:
            mem_mb=node_memory(config["resources"]["r_memory_mb"])
        log:
            "logs/{eggnog}.{intersection}.intersection_enrichment.plot.log"
        shell:
            """
            mkdir -p logs
            # 仅从显著结果表取展示条目；完整检验结果不会被截断或改写。
            {RUN_R} \
                Rscript {ROOT:q}/scripts/plot_enrichment.R \
                --plot-config {config[_config_path]:q} \
                --top-n {config[enrichment][plot_top_n]} \
                --outdir results/enrichment/{wildcards.eggnog:q}/intersections/{wildcards.intersection:q} \
                > logs/{wildcards.eggnog:q}.{wildcards.intersection:q}.intersection_enrichment.plot.log 2>&1
            """
