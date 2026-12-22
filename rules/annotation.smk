# rules/annotation.smk — 模块06 eggNOG 5/7 注释与自定义 OrgDB
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 06 eggNOG 5/7 注释及独立 OrgDB
# ====================================================================
# 蛋白功能注释支线与表达量计算并行；使用统一 gene_id 对应回表达矩阵。
rule eggnog5_annotation:
    input:
        protein=rules.prepare_reference.output.protein,
        annotation_db=str(Path(config["eggnog5"]["database_dir"]) / "eggnog.db"),
        taxa_db=str(Path(config["eggnog5"]["database_dir"]) / "eggnog.taxa.db"),
        diamond_db=str(Path(config["eggnog5"]["database_dir"]) / "eggnog_proteins.dmnd")
    output:
        annotation="results/annotations/eggnog5/genes.emapper.annotations",
        seeds="results/annotations/eggnog5/genes.emapper.seed_orthologs",
        orthologs="results/annotations/eggnog5/genes.emapper.orthologs"
    params:
        settings=(ENV_STAMP, config["eggnog5"])
    threads:
        config["resources"]["annotation_threads"]
    resources:
        mem_mb=node_memory(config["resources"]["eggnog5_memory_mb"])
    log:
        "logs/eggnog5.log"
    shell:
        """
        mkdir -p results/annotations/eggnog5 logs {config[resources][tmp_dir]:q}
        {RUN_EGGNOG5} \
            emapper.py \
            -m diamond \
            --itype proteins \
            -i results/reference/genes.longest_cds.pep.fa \
            --data_dir {config[eggnog5][database_dir]:q} \
            --output genes \
            --output_dir results/annotations/eggnog5 \
            --temp_dir {config[resources][tmp_dir]:q} \
            --cpu {threads} \
            --sensmode {config[eggnog5][sensitivity]:q} \
            --dmnd_iterate no \
            --evalue {config[eggnog5][evalue]} \
            --seed_ortholog_evalue {config[eggnog5][evalue]} \
            --tax_scope {config[eggnog5][tax_scope]:q} \
            --go_evidence {config[eggnog5][go_evidence]:q} \
            --report_orthologs --override > logs/eggnog5.log 2>&1
        """

rule custom_orgdb:
    input:
        annotations="results/annotations/{eggnog}/genes.emapper.annotations",
        mapping=rules.prepare_reference.output.mapping,
        code=str(ROOT / "scripts/emapperx.R"),
        lib=str(ROOT / "scripts/lib/common.R"),
        detect=str(ROOT / "scripts/detect_emapper_source.sh"),
        kegg_dictionary=str(ROOT / "resources" / "kegg_pathway_names.tsv"),
        cog_dictionary=str(ROOT / "resources" / "cog_categories.tsv")
    output:
        library=directory("results/annotations/{eggnog}/orgdb/R_Library"),
        files=["results/annotations/{eggnog}/orgdb/" + name for name in ORGDB_FILES]
    wildcard_constraints:
        eggnog="eggnog5|eggnog7"
    params:
        settings=(ENV_STAMP, config["orgdb"], config["reference"]["tax_id"],
                  config["reference"]["genus"], config["reference"]["species"]),
        source=lambda wc: orgdb_annotation_source(wc.eggnog),
        fallback=lambda wc: ORGDB_SOURCE_FALLBACK[wc.eggnog]
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/{eggnog}.orgdb.log"
    shell:
        """
        mkdir -p logs
        # eggnog 通配符只决定注释版本；5 和 7 各自保存 OrgDB 和分类表。
        # bash 分组花括号已按 Snakemake 格式化规则转义，避免被当成替换字段。
        {{
        annotation_source={params.source:q}
        fallback_source={params.fallback:q}
        # TODO: 若以后要把 mapper 版本写入 OrgDB 的 README.txt 或 stats.tsv，
        # 需要同步更新验收基准；当前只写入本任务日志，不改变科学输出表。
        if [[ "$annotation_source" == "auto" ]]; then
          if [[ "{wildcards.eggnog}" == "eggnog5" ]]; then
            source_prefix="eggNOG5/mapper"
          else
            source_prefix="eggNOG7/mapper"
          fi
          # pixi 环境名与通配符同名（eggnog5 / eggnog7）。
          annotation_source=$(bash {ROOT:q}/scripts/detect_emapper_source.sh \
            {PIXI_BIN:q} {PIXI_MANIFEST:q} {wildcards.eggnog:q} \
            "$source_prefix" "$fallback_source")
        else
          echo "OrgDB 注释来源：使用配置覆盖 $annotation_source"
        fi
        {RUN_R} \
            Rscript {ROOT:q}/scripts/emapperx.R \
            --annotations results/annotations/{wildcards.eggnog:q}/genes.emapper.annotations \
            --protein-map results/reference/protein_selection.tsv \
            --outdir results/annotations/{wildcards.eggnog:q}/orgdb \
            --annotation-source "$annotation_source" \
            --tax-id {config[reference][tax_id]} \
            --genus {config[reference][genus]:q} \
            --species {config[reference][species]:q} \
            --author {config[orgdb][author]:q} \
            --maintainer {config[orgdb][maintainer]:q} \
            --version {config[orgdb][version]:q} \
            --kegg-dictionary {ROOT:q}/resources/kegg_pathway_names.tsv \
            --cog-dictionary {ROOT:q}/resources/cog_categories.tsv
        }} > logs/{wildcards.eggnog:q}.orgdb.log 2>&1
        """

# 只读取三张分类表；绘图失败不会删除上面已建好的 OrgDB 和统计表。
rule plot_orgdb:
    input:
        go="results/annotations/{eggnog}/orgdb/go_level2.tsv",
        kegg="results/annotations/{eggnog}/orgdb/kegg_classification.tsv",
        cog="results/annotations/{eggnog}/orgdb/cog_classification.tsv",
        code=str(ROOT / "scripts/plot_orgdb.R"),
        style=str(ROOT / "scripts/plot_style.R"),
        lib=str(ROOT / "scripts/lib/common.R")
    output:
        files=["results/annotations/{eggnog}/orgdb/" + name for name in ORGDB_PLOTS],
        pages=[directory("results/annotations/{eggnog}/orgdb/" + name) for name in ORGDB_PAGE_DIRS]
    wildcard_constraints:
        eggnog="eggnog5|eggnog7"
    params:
        settings=ENV_STAMP,
        plotting=config.get("plotting", {})
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/{eggnog}.orgdb.plot.log"
    shell:
        """
        mkdir -p logs
        {RUN_R} \
            Rscript {ROOT:q}/scripts/plot_orgdb.R \
            --plot-config {config[_config_path]:q} \
            --outdir results/annotations/{wildcards.eggnog:q}/orgdb > logs/{wildcards.eggnog:q}.orgdb.plot.log 2>&1
        """

rule eggnog7_annotation:
    input:
        protein=rules.prepare_reference.output.protein,
        database=[str(Path(config["eggnog7"]["database_dir"]) / name) for name in
                  DB7_FILES]
    output:
        annotation="results/annotations/eggnog7/genes.emapper.annotations",
        seeds="results/annotations/eggnog7/genes.emapper.seed_orthologs",
        orthologs="results/annotations/eggnog7/genes.emapper.orthologs"
    params:
        settings=(ENV_STAMP, config["eggnog7"])
    threads:
        eggnog7_rule_threads()
    resources:
        # mmseqs 默认使用整台节点的预算。可在 resources.eggnog7_mmseqs_* 设置上限。
        mem_mb=node_memory(eggnog7_rule_mem_mb())
    log:
        "logs/eggnog7.log"
    shell:
        """
        mkdir -p results/annotations/eggnog7 logs {config[eggnog7][scratch_dir]:q}
        # 在真正复制数据库的节点上核对本地可用空间。
        {sys.executable:q} {ROOT:q}/scripts/lib/eggnog_space.py {config[eggnog7][scratch_dir]:q} {config[eggnog7][database_dir]:q} {config[eggnog7][search_method]:q}
        scratch=$(mktemp -d {config[eggnog7][scratch_dir]:q}/eggnog7.XXXXXX)
        trap 'rm -rf -- "$scratch"' EXIT
        mkdir -p "$scratch/data" "$scratch/work"
        # 官方注释库及搜索库复制到本地盘，避免共享盘随机查表缓慢。
        files=({input.database:q})
        for source in "${{files[@]}}"; do
            relative=${{source#{config[eggnog7][database_dir]:q}/}}
            mkdir -p "$scratch/data/$(dirname -- "$relative")"
            cp -- "$source" "$scratch/data/$relative"
        done
        # 两种搜索方式各自使用官方 mapper 参数；Bash 数组保存这组动态选项。
        if [[ {config[eggnog7][search_method]:q} == diamond ]]; then
            search_args=(
                --dmnd_sensmode {config[eggnog7][sensitivity]:q}
                --dmnd_iterate no --dmnd_block_size 4 --dmnd_index_chunks 1
            )
        else
            search_args=(
                --mmseqs_db "$scratch/data/mmseqs/mmseqs.db"
                --final_sens {config[eggnog7][mmseqs_sensitivity]}
            )
        fi
        for filename in eggnog.db.taxids.bin eggnog.db.fieldpresence.bin; do
            if [[ -s {config[eggnog7][database_dir]:q}/"$filename" ]]; then
                cp -- {config[eggnog7][database_dir]:q}/"$filename" "$scratch/data/"
            fi
        done
        {RUN_EGGNOG7} \
            emapper.py \
            -m {config[eggnog7][search_method]:q} \
            --itype proteins \
            -i results/reference/genes.longest_cds.pep.fa \
            --data_dir "$scratch/data" \
            --output genes \
            --output_dir results/annotations/eggnog7 \
            --temp_dir "$scratch" \
            --scratch_dir "$scratch/work" \
            --cpu {threads} \
            "${{search_args[@]}}" \
            --evalue {config[eggnog7][evalue]} \
            --annot_evalue {config[eggnog7][evalue]} \
            --tax_scope {config[eggnog7][tax_scope]:q} \
            --report_orthologs --override > logs/eggnog7.log 2>&1
        """
