# rules/reference.smk — 模块01 参考注释、最长 CDS 和 HISAT2 索引
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 01 参考注释、最长 CDS 和基因组索引
# ====================================================================
# 完整 GTF 用于计数；按每基因最长 CDS 转录本提取 CDS 和对应蛋白。
rule prepare_reference:
    input:
        genome=config["reference"]["genome"],
        annotation=config["reference"]["annotation"],
        extra=[config["reference"][k] for k in ("protein", "protein_map") if config["reference"].get(k)],
        code=str(ROOT / "scripts/prepare_reference.sh"),
        selector=str(ROOT / "scripts/gff_filter_longest.py"),
        mapper=str(ROOT / "scripts/map_fasta_ids")
    output:
        gtf="results/reference/genes.gtf",
        selected_gff="results/reference/genes.longest_cds.gff3",
        selected_gtf="results/reference/genes.longest_cds.gtf",
        cds="results/reference/genes.longest_cds.fa",
        protein="results/reference/genes.longest_cds.pep.fa",
        transcripts="results/reference/selected_transcripts.tsv",
        mapping="results/reference/protein_selection.tsv"
    params:
        settings=(ENV_STAMP, config["reference"]["annotation_format"], config["reference"]["protein_id_type"])
    resources:
        mem_mb=node_memory(config["resources"]["counts_memory_mb"])
    log:
        "logs/prepare_reference.log"
    shell:
        """
        mkdir -p logs
        # 输入直接来自项目配置；七个参考结果由脚本在同一目录生成。
        {RUN_TOOLS} \
            bash {ROOT:q}/scripts/prepare_reference.sh \
            --genome {config[reference][genome]:q} \
            --annotation {config[reference][annotation]:q} \
            --annotation-format {config[reference][annotation_format]:q} \
            --protein={config[reference][protein]:q} \
            --protein-map={config[reference][protein_map]:q} \
            --protein-id-type {config[reference][protein_id_type]:q} \
            --outdir results/reference > logs/prepare_reference.log 2>&1
        """

# 同一项目先建立参考索引，所有样本共用；不是每个样本各建一个索引。
rule hisat2_index:
    input:
        genome=config["reference"]["genome"]
    output:
        directory("results/reference/hisat2_index")
    params:
        settings=ENV_STAMP
    threads:
        config["resources"]["index_threads"]
    resources:
        mem_mb=node_memory(config["resources"]["index_memory_mb"])
    log:
        "logs/hisat2_index.log"
    shell:
        """
        mkdir -p logs results/reference/hisat2_index
        # 普通基因组索引：同一项目全部样本共用一次建库结果。
        {RUN_TOOLS} \
            hisat2-build \
            -p {threads} \
            {config[reference][genome]:q} \
            results/reference/hisat2_index/genome > logs/hisat2_index.log 2>&1
        """

# 已知剪接位点：由完整计数注释提取，供 HISAT2 比对使用；仅 hisat2.known_splice_sites: true 时启用。
if HISAT2_SPLICE:
    rule hisat2_splice_sites:
        input:
            gtf=rules.prepare_reference.output.gtf
        output:
            HISAT2_SPLICE_FILE
        params:
            settings=ENV_STAMP
        resources:
            mem_mb=node_memory(config["resources"]["counts_memory_mb"])
        log:
            "logs/hisat2_splice_sites.log"
        shell:
            """
            mkdir -p logs
            {RUN_TOOLS} \
                hisat2_extract_splice_sites.py {input.gtf:q} > {output:q} 2> logs/hisat2_splice_sites.log
            # 注释没有多外显子转录本时文件为空，HISAT2 不能使用空文件，提前报错。
            [[ -s {output:q} ]] || {{ echo "未提取到剪接位点：请确认注释含多外显子转录本，或把 hisat2.known_splice_sites 设为 false。" >&2; exit 1; }}
            """
