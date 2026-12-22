# rules/align.smk — 模块03 HISAT2 比对、samtools 排序与 BAM 索引
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 03 比对、排序和 BAM 索引
# ====================================================================
# clean FASTQ → 已排序 BAM；索引单独生成，切换格式无需重新比对。
rule align_reads:
    input:
        r1="results/clean/{sample}_1.fastp.fq.gz",
        r2="results/clean/{sample}_2.fastp.fq.gz",
        qc=rules.fastqc_clean.output,
        index=rules.hisat2_index.output,
        splice=[HISAT2_SPLICE_FILE] if HISAT2_SPLICE else []
    output:
        bam="results/aligned/{sample}.bam",
        summary="results/aligned/{sample}.hisat2.log"
    params:
        splice=HISAT2_SPLICE_FILE if HISAT2_SPLICE else "",
        settings=(ENV_STAMP, config["library_type"], HISAT2_SPLICE,
                  config["resources"]["sort_extra_threads"], config["resources"]["sort_memory_per_thread_mb"])
    threads:
        config["resources"]["align_threads"]
    resources:
        mem_mb=node_memory(config["resources"]["align_memory_mb"])
    log:
        "logs/{sample}.alignment.log"
    shell:
        """
        mkdir -p logs results/aligned {config[resources][tmp_dir]:q}
        exec > logs/{wildcards.sample:q}.alignment.log 2>&1
        # HISAT2 与 sort 并行时共用实际分配的核数；sort 另有一个主线程。
        total={threads}
        sort_extra=$((total / 3 - 1))
        ((sort_extra >= 0)) || sort_extra=0
        ((sort_extra <= {config[resources][sort_extra_threads]})) || sort_extra={config[resources][sort_extra_threads]}
        hisat_threads=$((total - sort_extra - 1))
        ((total > 1)) || hisat_threads=1
        printf 'CPU allocation: total=%s, hisat2=%s, samtools_main=1, samtools_extra=%s\n' "$total" "$hisat_threads" "$sort_extra"
        sort_stage=$(mktemp -d {config[resources][tmp_dir]:q}/sort-XXXXXX)
        trap 'rm -rf -- "$sort_stage"' EXIT
        # Bash 数组仅用于按文库链方向和实际线程数调整命令。
        hisat=(
            {RUN_TOOLS} hisat2
            -p "$hisat_threads"
            -x results/reference/hisat2_index/genome
            -1 results/clean/{wildcards.sample:q}_1.fastp.fq.gz
            -2 results/clean/{wildcards.sample:q}_2.fastp.fq.gz
        )
        if [[ {config[library_type]:q} != unstranded ]]; then
            hisat+=(--rna-strandness {config[library_type]:q})
        fi
        # 已知剪接位点（hisat2.known_splice_sites: true 时 params.splice 为固定文件路径，否则为空）。
        # 用显式双引号而不是 :q：:q 会把空字符串展开成什么都没有，使 [[ -n ]] 成为语法错误。
        if [[ -n "{params.splice}" ]]; then
            hisat+=(--known-splicesite-infile "{params.splice}")
        fi
        sorter=(
            {RUN_TOOLS} samtools sort
            -@ "$sort_extra"
            -m {config[resources][sort_memory_per_thread_mb]}M
            -T "$sort_stage/sort"
            -o results/aligned/{wildcards.sample:q}.bam
        )
        if ((total == 1)); then
            # 一核时按顺序比对、排序，避免同时运行两个耗 CPU 的程序。
            "${{hisat[@]}}" -S "$sort_stage/alignment.sam" 2> results/aligned/{wildcards.sample:q}.hisat2.log
            "${{sorter[@]}}" "$sort_stage/alignment.sam"
        else
            "${{hisat[@]}}" 2> results/aligned/{wildcards.sample:q}.hisat2.log | "${{sorter[@]}}" -
        fi
        """

# 索引失败时只清理本规则的索引输出，已排序 BAM 由上面的规则保留。
rule bam_index:
    input:
        bam="results/aligned/{sample}.bam"
    output:
        "results/aligned/{sample}.bam." + config["bam_index_format"]
    params:
        settings=(ENV_STAMP, config["bam_index_format"]),
        index_flag={"bai": "-b", "csi": "-c"}[config["bam_index_format"]],
        other_format={"bai": "csi", "csi": "bai"}[config["bam_index_format"]]
    threads:
        config["resources"]["align_threads"]
    resources:
        mem_mb=node_memory(config["resources"]["align_memory_mb"])
    log:
        "logs/{sample}.index.log"
    shell:
        """
        mkdir -p logs
        exec > logs/{wildcards.sample:q}.index.log 2>&1
        # 沿用比对资源配置；samtools 的 -@ 是主线程之外的线程数。
        {RUN_TOOLS} \
            samtools index \
            {params.index_flag} \
            -@ "$(({threads} - 1))" \
            results/aligned/{wildcards.sample:q}.bam \
            results/aligned/{wildcards.sample:q}.bam.{config[bam_index_format]:q}
        # 只有新索引成功才删除另一种格式；失败时保留原索引。
        rm -f -- results/aligned/{wildcards.sample:q}.bam.{params.other_format}
        """
