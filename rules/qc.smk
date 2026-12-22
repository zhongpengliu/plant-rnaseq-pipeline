# rules/qc.smk — 模块02 原始 FastQC → fastp 清洗 → 清洗后 FastQC
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 02 原始 FastQC → fastp 双端清洗 → 清洗后 FastQC
# ====================================================================
# Snakemake 比较输入时会排序。把每个样本两端的角色保存在同一个参数中，
# 交换 R1/R2 也触发重算，修改分组等元数据则不影响原始质控与清洗。
def read_roles(w):
    return {mate: READS[w.sample][mate] for mate in ("read1", "read2")}

# 输入文件名由样本表决定；临时软链接统一报告名称，避免复制原始数据。
rule fastqc_raw:
    input:
        r1=lambda w: READS[w.sample]["read1"],
        r2=lambda w: READS[w.sample]["read2"]
    output:
        html1="results/qc/raw/{sample}_1.raw_fastqc.html",
        html2="results/qc/raw/{sample}_2.raw_fastqc.html",
        zip1="results/qc/raw/{sample}_1.raw_fastqc.zip",
        zip2="results/qc/raw/{sample}_2.raw_fastqc.zip"
    params:
        settings=ENV_STAMP,
        read_roles=read_roles
    threads:
        min(2, config["resources"]["fastqc_threads"])
    resources:
        mem_mb=node_memory(config["resources"]["fastqc_memory_mb"])
    log:
        "logs/{sample}.fastqc.raw.log"
    shell:
        """
        mkdir -p logs results/qc/raw {config[resources][tmp_dir]:q}
        work=$(mktemp -d {config[resources][tmp_dir]:q}/fastqc-raw-XXXXXX)
        trap 'rm -rf -- "$work"' EXIT
        # 样本表中的路径已转为绝对路径；保留 gzip/未压缩后缀供 FastQC 识别。
        r1={input.r1:q}
        r2={input.r2:q}
        extension1=.fq
        extension2=.fq
        [[ $r1 != *.gz ]] || extension1+=.gz
        [[ $r2 != *.gz ]] || extension2+=.gz
        ln -s -- "$r1" "$work/{wildcards.sample}_1.raw$extension1"
        ln -s -- "$r2" "$work/{wildcards.sample}_2.raw$extension2"
        {RUN_TOOLS} \
            fastqc \
            --threads {threads} \
            --outdir results/qc/raw \
            "$work/{wildcards.sample}_1.raw$extension1" \
            "$work/{wildcards.sample}_2.raw$extension2" > logs/{wildcards.sample:q}.fastqc.raw.log 2>&1
        """

# 仅控制 fastp 额外的双端接头序列推断。保留基于双端重叠的修剪和显式接头序列。
DETECT_PE = config["fastp"].get("detect_adapter_for_pe", True)
if type(DETECT_PE) is not bool:
    config_error("fastp.detect_adapter_for_pe 必须为 YAML 布尔值 true 或 false。")

rule trim_reads:
    input:
        r1=lambda w: READS[w.sample]["read1"],
        r2=lambda w: READS[w.sample]["read2"],
        qc=rules.fastqc_raw.output
    output:
        r1="results/clean/{sample}_1.fastp.fq.gz",
        r2="results/clean/{sample}_2.fastp.fq.gz",
        html="results/qc/fastp/{sample}.fastp.html",
        json="results/qc/fastp/{sample}.fastp.json"
    params:
        settings=(ENV_STAMP, config["fastp"]),
        adapter_detection="--detect_adapter_for_pe" if DETECT_PE else "",
        read_roles=read_roles
    threads:
        min(16, config["resources"]["fastp_threads"])
    resources:
        mem_mb=node_memory(config["resources"]["fastp_memory_mb"])
    log:
        "logs/{sample}.fastp.log"
    shell:
        """
        mkdir -p results/clean results/qc/fastp logs
        {RUN_TOOLS} \
            fastp \
            --in1 {input.r1:q} \
            --in2 {input.r2:q} \
            --out1 results/clean/{wildcards.sample:q}_1.fastp.fq.gz \
            --out2 results/clean/{wildcards.sample:q}_2.fastp.fq.gz \
            {params.adapter_detection} \
            --adapter_sequence {config[fastp][adapter_sequence]:q} \
            --adapter_sequence_r2 {config[fastp][adapter_sequence_r2]:q} \
            --qualified_quality_phred {config[fastp][qualified_quality_phred]} \
            --unqualified_percent_limit {config[fastp][unqualified_percent_limit]} \
            --n_base_limit {config[fastp][n_base_limit]} \
            --length_required {config[fastp][length_required]} \
            --thread {threads} \
            --report_title {wildcards.sample:q} \
            --html results/qc/fastp/{wildcards.sample:q}.fastp.html \
            --json results/qc/fastp/{wildcards.sample:q}.fastp.json > logs/{wildcards.sample:q}.fastp.log 2>&1
        """

# 清洗后 FastQC 单独写清楚；每端 HTML 供查看，ZIP 供 MultiQC 汇总。
rule fastqc_clean:
    input:
        r1="results/clean/{sample}_1.fastp.fq.gz",
        r2="results/clean/{sample}_2.fastp.fq.gz"
    output:
        html1="results/qc/clean/{sample}_1.clean_fastqc.html",
        html2="results/qc/clean/{sample}_2.clean_fastqc.html",
        zip1="results/qc/clean/{sample}_1.clean_fastqc.zip",
        zip2="results/qc/clean/{sample}_2.clean_fastqc.zip"
    params:
        settings=ENV_STAMP
    threads:
        min(2, config["resources"]["fastqc_threads"])
    resources:
        mem_mb=node_memory(config["resources"]["fastqc_memory_mb"])
    log:
        "logs/{sample}.fastqc.clean.log"
    shell:
        """
        mkdir -p logs results/qc/clean {config[resources][tmp_dir]:q}
        work=$(mktemp -d {config[resources][tmp_dir]:q}/fastqc-clean-XXXXXX)
        trap 'rm -rf -- "$work"' EXIT
        ln -s -- {PROJECT:q}/results/clean/{wildcards.sample:q}_1.fastp.fq.gz "$work/{wildcards.sample}_1.clean.fq.gz"
        ln -s -- {PROJECT:q}/results/clean/{wildcards.sample:q}_2.fastp.fq.gz "$work/{wildcards.sample}_2.clean.fq.gz"
        {RUN_TOOLS} \
            fastqc \
            --threads {threads} \
            --outdir results/qc/clean \
            "$work/{wildcards.sample}_1.clean.fq.gz" \
            "$work/{wildcards.sample}_2.clean.fq.gz" > logs/{wildcards.sample:q}.fastqc.clean.log 2>&1
        """
