# rules/deseq2.smk — 模块05 DESeq2 建模、各比较结果及 PCA/距离图
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 05 全部样本建模、提取各差异比较
# ====================================================================
# 原始 counts + 样本分组 + 比较方向 → DESeq2：自行估计 size factor、拟合一次、输出各比较。
# 可改 config.differential_expression 的 design、alpha；预过滤规则见 README「表达量与差异分析」。
rule differential_expression:
    input:
        counts=rules.expression_matrices.output.counts,
        samples=config["samples"],
        contrasts=config["contrasts"],
        code=str(ROOT / "scripts/run_deseq2.R"),
        design_lib=str(ROOT / "scripts/lib/design.R"),
        lib=str(ROOT / "scripts/lib/common.R")
    output:
        counts="results/de/normalized_counts.tsv",
        combined="results/de/de_results.tsv",
        factors="results/de/size_factors.tsv",
        model="results/de/deseq2_dataset.rds",
        filter="results/de/gene_filter.tsv",
        design="results/de/design_matrix.tsv",
        weights="results/de/contrast_weights.tsv",
        contrasts=expand("results/de/contrasts/{contrast}.tsv", contrast=[r["contrast_id"] for r in CONTRAST_ROWS])
    params:
        settings=(ENV_STAMP, {k: v for k, v in config["differential_expression"].items() if k != "lfc_source"})
    threads:
        1
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/deseq2.log"
    shell:
        """
        mkdir -p logs
        # 全部输入样本一次建模；比较方向从 contrasts.tsv 逐行读取。
        {RUN_R} \
            Rscript {ROOT:q}/scripts/run_deseq2.R \
            --config {config[_config_path]:q} \
            --counts results/quanti/genes.counts.tsv \
            --samples {config[samples]:q} \
            --contrasts {config[contrasts]:q} \
            --design {config[differential_expression][design]:q} \
            --alpha {config[differential_expression][alpha]} \
            --lfc-shrink {LFC_SHRINK} \
            --threads {threads} \
            --outdir results/de > logs/deseq2.log 2>&1
        """

# 数值表和可复用的绘图数据只依赖模型。图形设备出错时 Snakemake 仅清理图片。
rule sample_statistics:
    input:
        model=rules.differential_expression.output.model,
        code=str(ROOT / "scripts/sample_statistics.R"),
        lib=str(ROOT / "scripts/lib/common.R")
    output:
        scores="results/de/pca_scores.tsv",
        correlations="results/de/sample_correlations.tsv",
        statistics="results/de/sample_statistics.rds"
    params:
        settings=ENV_STAMP
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/sample_statistics.log"
    shell:
        """
        mkdir -p logs
        {RUN_R} Rscript {input.code:q} --model {input.model:q} --outdir results/de > {log:q} 2>&1
        """

rule plot_deseq2:
    input:
        statistics=rules.sample_statistics.output.statistics,
        code=str(ROOT / "scripts/plot_deseq2.R"),
        style=str(ROOT / "scripts/plot_style.R"),
        lib=str(ROOT / "scripts/lib/common.R")
    output:
        figures=expand("results/de/{kind}.{ext}", kind=["pca", "sample_distances", "sample_correlations"],
                       ext=["pdf", "svg", "png"])
    params:
        settings=ENV_STAMP,
        plotting=config.get("plotting", {})
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/deseq2.plot.log"
    shell:
        """
        mkdir -p logs
        {RUN_R} Rscript {input.code:q} --statistics {input.statistics:q} \
            --plot-config {config[_config_path]:q} --outdir results/de > {log:q} 2>&1
        """

# A contrast has separate numeric and figure targets, each with one owner.
DE_TABLES = ["summary.tsv", "all.tsv", "up.tsv", "down.tsv", "heatmap.zscore.tsv"]
DE_FIGURES = [f"{plot}.{ext}" for plot in ("volcano", "heatmap") for ext in ("pdf", "svg", "png")]
DE_PRODUCTS = [f"results/de/deg/{row['contrast_id']}/{name}" for row in CONTRAST_ROWS
               for name in DE_TABLES + DE_FIGURES]

rule contrast_tables:
    input:
        table="results/de/contrasts/{contrast}.tsv",
        normalized=rules.differential_expression.output.counts,
        samples=config["samples"],
        contrasts=config["contrasts"],
        code=str(ROOT / "scripts/contrast_tables.R"),
        lib=str(ROOT / "scripts/lib/common.R")
    output:
        tables=["results/de/deg/{contrast}/" + name for name in DE_TABLES],
        data="results/de/deg/{contrast}/plot_data.rds"
    params:
        settings=(ENV_STAMP, LFC_SOURCE, (config.get("plotting") or {}).get("de_heatmap_top", 40)),
        dest=lambda w: "results/de/deg/" + w.contrast
    threads: 1
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/de.{contrast}.tables.log"
    shell:
        """
        mkdir -p logs
        {RUN_R} Rscript {input.code:q} --config {config[_config_path]:q} \
            --samples {input.samples:q} --contrasts {input.contrasts:q} --id {wildcards.contrast:q} \
            --table {input.table:q} --normalized {input.normalized:q} \
            --outdir {params.dest:q} > {log:q} 2>&1
        """

rule contrast_figures:
    input:
        data=rules.contrast_tables.output.data,
        code=str(ROOT / "scripts/de_figures.R"),
        style=str(ROOT / "scripts/plot_style.R"),
        lib=str(ROOT / "scripts/lib/common.R")
    output:
        figures=["results/de/deg/{contrast}/" + name for name in DE_FIGURES]
    params:
        settings=(ENV_STAMP, config.get("plotting", {})),
        dest=lambda w: "results/de/deg/" + w.contrast
    threads: 1
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/de.{contrast}.figures.log"
    shell:
        """
        mkdir -p logs
        {RUN_R} Rscript {input.code:q} --config {config[_config_path]:q} \
            --id {wildcards.contrast:q} --data {input.data:q} \
            --outdir {params.dest:q} > {log:q} 2>&1
        """
