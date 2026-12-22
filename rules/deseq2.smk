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

# 已有模型 → VST、PCA 和距离图；只改绘图设置不会重新拟合 DESeq2。
rule plot_deseq2:
    input:
        model=rules.differential_expression.output.model,
        code=str(ROOT / "scripts/plot_deseq2.R"),
        style=str(ROOT / "scripts/plot_style.R"),
        lib=str(ROOT / "scripts/lib/common.R")
    output:
        pca="results/de/pca.pdf",
        pca_svg="results/de/pca.svg",
        pca_png="results/de/pca.png",
        scores="results/de/pca_scores.tsv",
        distances="results/de/sample_distances.pdf",
        distances_svg="results/de/sample_distances.svg",
        distances_png="results/de/sample_distances.png"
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
        {RUN_R} \
            Rscript {ROOT:q}/scripts/plot_deseq2.R \
            --model results/de/deseq2_dataset.rds \
            --plot-config {config[_config_path]:q} \
            --outdir results/de > logs/deseq2.plot.log 2>&1
        """
