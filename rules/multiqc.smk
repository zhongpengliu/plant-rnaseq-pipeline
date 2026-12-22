# rules/multiqc.smk — 模块07 MultiQC 汇总报告
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 07 MultiQC 汇总：原始/清洗后 FastQC、fastp、HISAT2、featureCounts
# ====================================================================
# 明确列出报告和日志作为依赖；上游更新时自动重新汇总。
# MultiQC 负责解析工具日志，替代自写 Python；导出数据供进一步查看。
rule multiqc_report:
    input:
        raw=expand("results/qc/raw/{sample}_{mate}.raw_fastqc.zip", sample=SAMPLES, mate=[1, 2]),
        clean=expand("results/qc/clean/{sample}_{mate}.clean_fastqc.zip", sample=SAMPLES, mate=[1, 2]),
        fastp=expand("results/qc/fastp/{sample}.fastp.json", sample=SAMPLES),
        hisat=expand("results/aligned/{sample}.hisat2.log", sample=SAMPLES),
        counts=rules.feature_counts.output.summary
    output:
        html="results/qc/multiqc/multiqc_report.html",
        data=directory("results/qc/multiqc/multiqc_data")
    params:
        settings=ENV_STAMP
    threads:
        1
    resources:
        mem_mb=node_memory(config["resources"]["multiqc_memory_mb"])
    log:
        "logs/multiqc.log"
    shell:
        """
        mkdir -p logs
        # 输入列表包含两次 FastQC ZIP、fastp JSON、比对日志和计数汇总。
        {RUN_TOOLS} \
            multiqc \
            --force --no-ansi \
            --outdir results/qc/multiqc \
            {input:q} > logs/multiqc.log 2>&1
        """
