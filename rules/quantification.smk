# rules/quantification.smk — 模块04 featureCounts 计数、表达矩阵、旧 TMM 缩放与 edgeR TMM
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 04 一次计数 → 普通表达矩阵 → 旧缩放与 raw counts TMM 两条分支
# ====================================================================
# 一次输入全部 BAM；工具原表带基因位置、长度和每个 BAM 的 counts。
# -s 来自真实文库类型；-Q/--primary/-M/-B/-C 的选择均会影响计数。
rule feature_counts:
    input:
        bam=expand("results/aligned/{sample}.bam", sample=SAMPLES),
        gtf=rules.prepare_reference.output.gtf
    output:
        counts="results/quanti/featureCounts.txt",
        summary="results/quanti/featureCounts.txt.summary"
    params:
        settings=(ENV_STAMP, config["featurecounts"], config["library_type"]),
        options=FC_OPTIONS
    threads:
        config["resources"]["counts_threads"]
    resources:
        mem_mb=node_memory(config["resources"]["counts_memory_mb"])
    log:
        "logs/featurecounts.log"
    shell:
        """
        mkdir -p results/quanti logs
        # -p 指明双端，--countReadPairs 按片段计数；-s 由文库类型换算。
        # options 只包含配置开关决定的 --primary/-B/-C/-M。
        {RUN_TOOLS} \
            featureCounts \
            -T {threads} \
            -t exon \
            -g gene_id \
            -Q {config[featurecounts][min_mapq]} \
            -s {STRAND} \
            -p --countReadPairs \
            {params.options:q} \
            -a results/reference/genes.gtf \
            -o results/quanti/featureCounts.txt \
            {input.bam:q} > logs/featurecounts.log 2>&1
        """

# 工具已经生成矩阵，因此无需再逐样本计数和 Perl 合并。
# 简短 R 负责样本列对齐、长度归一化，以及保留现有单样本表格接口。
rule expression_matrices:
    input:
        counts=rules.feature_counts.output.counts,
        summary=rules.feature_counts.output.summary,
        samples=config["samples"],
        code=str(ROOT / "scripts/expression_matrices.R"),
        lib=str(ROOT / "scripts/lib/common.R")
    output:
        counts="results/quanti/genes.counts.tsv",
        tpm="results/quanti/genes.tpm.tsv",
        cpm="results/quanti/genes.cpm.tsv",
        lengths="results/quanti/gene_lengths.tsv",
        single=expand("results/quanti/{sample}.counts.tsv", sample=SAMPLES),
        summaries=expand("results/quanti/{sample}.counts.tsv.summary", sample=SAMPLES)
    params:
        settings=ENV_STAMP
    threads:
        1
    resources:
        mem_mb=node_memory(config["resources"]["counts_memory_mb"])
    log:
        "logs/expression_matrices.log"
    shell:
        """
        mkdir -p logs
        {RUN_R} \
            Rscript {ROOT:q}/scripts/expression_matrices.R \
            --feature-counts results/quanti/featureCounts.txt \
            --summary results/quanti/featureCounts.txt.summary \
            --samples {config[samples]:q} \
            --outdir results/quanti > logs/expression_matrices.log 2>&1
        """

# 项目补充：旧 TMM.TPM/TMM.CPM，原辅助脚本保持原样。
# 它在取整 TPM/CPM 上估计因子，再缩放原值；不是 raw counts 的 TMM。
rule legacy_expression_scaling:
    input:
        tpm=rules.expression_matrices.output.tpm,
        cpm=rules.expression_matrices.output.cpm,
        code=str(ROOT / "scripts/support_scripts/run_TMM_scale_matrix.pl")
    output:
        tpm="results/quanti/genes.TMM.TPM.tsv",
        cpm="results/quanti/genes.legacy.TMM.CPM.tsv",
        tpm_factors="results/quanti/legacy_tmm_tpm_factors.tsv",
        cpm_factors="results/quanti/legacy_tmm_cpm_factors.tsv"
    params:
        settings=ENV_STAMP
    threads:
        1
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/legacy_expression_scaling.log"
    shell:
        r"""
        mkdir -p logs {config[resources][tmp_dir]:q}
        exec > logs/legacy_expression_scaling.log 2>&1
        # 原 Perl 使用固定临时文件名；私有本地目录让两次缩放按顺序运行。
        work=$(mktemp -d {config[resources][tmp_dir]:q}/legacy-tmm-XXXXXX)
        trap 'rm -rf -- "$work"' EXIT
        cp {ROOT:q}/scripts/support_scripts/run_TMM_scale_matrix.pl "$work/run_TMM_scale_matrix.pl"
        cp results/quanti/genes.tpm.tsv "$work/tpm.tsv"
        cp results/quanti/genes.cpm.tsv "$work/cpm.tsv"
        (
            cd "$work"
            {RUN_R} \
                perl run_TMM_scale_matrix.pl --matrix tpm.tsv > tpm.scaled.tsv
            {RUN_R} \
                perl run_TMM_scale_matrix.pl --matrix cpm.tsv > cpm.scaled.tsv
        )
        cp "$work/tpm.scaled.tsv" results/quanti/genes.TMM.TPM.tsv
        cp "$work/cpm.scaled.tsv" results/quanti/genes.legacy.TMM.CPM.tsv
        # 两份原始系数表统一列名，数据值保持原辅助脚本计算结果。
        for kind in tpm cpm; do
            awk -F '\t' -v OFS='\t' '
                NR==1 {{print "sample_id","library_size","normalization_factor","effective_library_size"; next}}
                {{print $1,$2,$3,$4}}
            ' "$work/$kind.tsv.TMM_info.txt" > "$work/$kind.factors.tsv"
        done
        cp "$work/tpm.factors.tsv" results/quanti/legacy_tmm_tpm_factors.tsv
        cp "$work/cpm.factors.tsv" results/quanti/legacy_tmm_cpm_factors.tsv
        """

# 按书过滤 raw counts（总和 >20 且各样本 >0），再用 edgeR 的 TMM 分支。
# DESeq2 的过滤不同（只要求总 counts >20），见 README「表达量与差异分析」。
# 只输出通过过滤的基因；DESeq2 仍从原始 counts 自行过滤和建模。
rule expression_normalization:
    input:
        counts=rules.expression_matrices.output.counts,
        code=str(ROOT / "scripts/normalize_counts.R"),
        lib=str(ROOT / "scripts/lib/common.R")
    output:
        cpm="results/quanti/genes.tmm.cpm.tsv",
        logcpm="results/quanti/genes.tmm.logcpm.tsv",
        factors="results/quanti/tmm_factors.tsv"
    params:
        settings=ENV_STAMP
    threads:
        1
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/expression_normalization.log"
    shell:
        """
        mkdir -p logs
        {RUN_R} \
            Rscript {ROOT:q}/scripts/normalize_counts.R \
            --counts results/quanti/genes.counts.tsv \
            --outdir results/quanti > logs/expression_normalization.log 2>&1
        """
