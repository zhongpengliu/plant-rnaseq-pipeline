# rules/wgcna.smk — 模块09 WGCNA（默认不启用）
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 09 WGCNA：独立 VST → 软阈值诊断 → 分块网络 → 性状关联
# ====================================================================
# 默认不启用。只读取原始 counts 和样本表，既不读差异基因，也不取组平均。
if config.get("wgcna", {}).get("enabled", False):
    rule wgcna_prepare:
        input:
            counts="results/quanti/genes.counts.tsv",
            samples=config["samples"],
            code=str(ROOT / "scripts/wgcna_prepare.R"),
            style=str(ROOT / "scripts/plot_style.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            prepared="results/wgcna/prepared.rds",
            vst="results/wgcna/genes.vst.tsv",
            filter="results/wgcna/gene_filter.tsv",
            samples="results/wgcna/samples_used.tsv",
            factors="results/wgcna/size_factors.tsv",
            clustering="results/wgcna/sample_clustering.pdf",
            pca="results/wgcna/pca.pdf",
            scores="results/wgcna/pca_scores.tsv",
            soft_table="results/wgcna/soft_threshold.tsv",
            soft_plot="results/wgcna/soft_threshold.pdf",
            graphics=expand("results/wgcna/{figure}.{extension}",
                            figure=["sample_clustering", "pca", "soft_threshold"], extension=["svg", "png"])
        params:
            # 这一项只追踪绘图段；分析参数另外由 settings 追踪。
            plotting=config.get("plotting", {}),
            # power 不在这里：手动改 power 只需重跑下面的建网步骤。
            settings=(ENV_STAMP, config["wgcna"]["min_count"], config["wgcna"]["min_samples"],
                      config["wgcna"]["soft_threshold_network_type"], config["wgcna"]["r2_cutoff"],
                      config["wgcna"]["max_block_size"], config["wgcna"]["seed"], config["wgcna"]["exclude_samples"]),
            excluded=",".join(config["wgcna"]["exclude_samples"])
        threads:
            config["resources"]["wgcna_threads"]
        resources:
            mem_mb=node_memory(config["resources"]["wgcna_memory_mb"])
        log:
            "logs/wgcna_prepare.log"
        shell:
            """
            mkdir -p logs results/wgcna
            # WGCNA 按任务预算开线程；BLAS 设为1，避免两层线程叠加。
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
                {RUN_R} \
                Rscript {ROOT:q}/scripts/wgcna_prepare.R \
                --plot-config {config[_config_path]:q} \
                --counts results/quanti/genes.counts.tsv \
                --samples {config[samples]:q} \
                --min-count {config[wgcna][min_count]} \
                --min-samples {config[wgcna][min_samples]} \
                --network-type {config[wgcna][soft_threshold_network_type]:q} \
                --r2-cutoff {config[wgcna][r2_cutoff]} \
                --max-block-size {config[wgcna][max_block_size]} \
                --seed {config[wgcna][seed]} \
                --exclude-samples={params.excluded:q} \
                --threads {threads} \
                --outdir results/wgcna > logs/wgcna_prepare.log 2>&1
            """

    # 诊断属于上游已完成任务；auto失败时只让此任务失败，诊断图不会被删除。
    rule wgcna_network:
        input:
            prepared=rules.wgcna_prepare.output.prepared,
            diagnostics=str(ROOT / "scripts/lib/network.R"),
            code=str(ROOT / "scripts/wgcna_network.R"),
            style=str(ROOT / "scripts/plot_style.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            network="results/wgcna/network.rds",
            genes="results/wgcna/module_genes.tsv",
            sizes="results/wgcna/module_sizes.tsv",
            stability="results/wgcna/module_stability.tsv",
            eigengenes="results/wgcna/module_eigengenes.tsv",
            dendrograms="results/wgcna/module_dendrograms.pdf",
            eigengene_plot="results/wgcna/eigengene_network.pdf",
            graphics=expand("results/wgcna/{figure}.{extension}",
                            figure=["module_dendrograms", "eigengene_network"], extension=["svg", "png"]),
            pages=directory("results/wgcna/module_dendrograms.pages"),
            tom=directory("results/wgcna/TOM"),
            modules=directory("results/wgcna/modules")
        params:
            # 这一项只追踪绘图段；分析参数另外由 settings 追踪。
            plotting=config.get("plotting", {}),
            settings=(ENV_STAMP, config["wgcna"]["network_type"], config["wgcna"]["tom_type"], config["wgcna"]["max_block_size"],
                      config["wgcna"]["min_module_size"], config["wgcna"]["deep_split"],
                      config["wgcna"]["merge_cut_height"], config["wgcna"]["seed"]),
            assess=str(config["wgcna"]["assess_stability"]).lower(),
            power="auto" if config["wgcna"]["power"] is None else str(config["wgcna"]["power"])
        threads:
            config["resources"]["wgcna_threads"]
        resources:
            mem_mb=node_memory(config["resources"]["wgcna_memory_mb"])
        log:
            "logs/wgcna_network.log"
        shell:
            """
            mkdir -p logs
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
                {RUN_R} \
                Rscript {ROOT:q}/scripts/wgcna_network.R \
                --plot-config {config[_config_path]:q} \
                --prepared results/wgcna/prepared.rds \
                --assess-stability {params.assess:q} \
                --power {params.power:q} \
                --network-type {config[wgcna][network_type]:q} \
                --tom-type {config[wgcna][tom_type]:q} \
                --max-block-size {config[wgcna][max_block_size]} \
                --min-module-size {config[wgcna][min_module_size]} \
                --deep-split {config[wgcna][deep_split]} \
                --merge-cut-height {config[wgcna][merge_cut_height]} \
                --seed {config[wgcna][seed]} \
                --threads {threads} \
                --outdir results/wgcna > logs/wgcna_network.log 2>&1
            """

    rule wgcna_traits:
        input:
            network=rules.wgcna_network.output.network,
            traits=config["wgcna"]["traits"],
            code=str(ROOT / "scripts/wgcna_traits.R"),
            style=str(ROOT / "scripts/plot_style.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            values="results/wgcna/trait_values.tsv",
            associations="results/wgcna/module_trait_correlations.tsv",
            plot="results/wgcna/module_trait_relationships.pdf",
            svg="results/wgcna/module_trait_relationships.svg",
            png="results/wgcna/module_trait_relationships.png",
            pages=directory("results/wgcna/module_trait_relationships.pages"),
            membership="results/wgcna/gene_module_membership.tsv",
            significance="results/wgcna/gene_trait_significance.tsv",
            model="results/wgcna/trait_analysis.rds"
        params:
            # 这一项只追踪绘图段；分析参数另外由 settings 追踪。
            plotting=config.get("plotting", {}),
            settings=ENV_STAMP
        threads:
            1
        resources:
            mem_mb=node_memory(config["resources"]["wgcna_memory_mb"])
        log:
            "logs/wgcna_traits.log"
        shell:
            """
            mkdir -p logs
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
                {RUN_R} \
                Rscript {ROOT:q}/scripts/wgcna_traits.R \
                --plot-config {config[_config_path]:q} \
                --network results/wgcna/network.rds \
                --traits {config[wgcna][traits]:q} \
                --outdir results/wgcna > logs/wgcna_traits.log 2>&1
            """

    # 只有配置了实际模块时才加入全流程；也可单独运行 --wgcna-export-only。
    rule wgcna_export:
        input:
            network=rules.wgcna_network.output.network,
            tom=rules.wgcna_network.output.tom,
            code=str(ROOT / "scripts/wgcna_export.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            directory("results/wgcna/cytoscape")
        params:
            settings=ENV_STAMP,
            modules=",".join(config["wgcna"]["cytoscape"]["modules"]),
            top_genes="all" if config["wgcna"]["cytoscape"]["top_genes"] is None else str(config["wgcna"]["cytoscape"]["top_genes"]),
            threshold=config["wgcna"]["cytoscape"]["threshold"]
        threads:
            1
        resources:
            mem_mb=node_memory(config["resources"]["wgcna_memory_mb"])
        log:
            "logs/wgcna_export.log"
        shell:
            """
            mkdir -p logs
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
                {RUN_R} \
                Rscript {ROOT:q}/scripts/wgcna_export.R \
                --network results/wgcna/network.rds \
                --modules={params.modules:q} \
                --top-genes {params.top_genes:q} \
                --threshold {params.threshold} \
                --outdir results/wgcna/cytoscape > logs/wgcna_export.log 2>&1
            """

    # 第4版同心环网络图：只读取导出表，写入 cytoscape_figures/，不覆盖 cytoscape/。
    # 不改变 top_genes、threshold 或建网参数；默认随导出一起运行，可用 plot_networks: false 关闭。
    rule wgcna_cytoscape_figures:
        input:
            # 完整流程由导出规则管理目录。仅作图时跟踪已有的索引和分块表。
            export="results/wgcna/cytoscape",
            tables=(["results/wgcna/cytoscape/index.tsv"] + sorted(
                str(path.relative_to(PROJECT)) for module in cyto_modules
                for path in (PROJECT / "results/wgcna/cytoscape" / module).glob("block_*/*.tsv")
            ) if MODE == "wgcna-figures" else []),
            code=str(ROOT / "scripts/plot_module_networks_v4.py"),
            runner=str(ROOT / "scripts/run_cytoscape_figures.sh"),
            font_regular=str(ROOT / "resources/fonts/texgyre-termes/texgyretermes-regular.otf"),
            font_bold=str(ROOT / "resources/fonts/texgyre-termes/texgyretermes-bold.otf")
        output:
            summary="results/wgcna/cytoscape_figures/plot_summary.tsv",
            collage="results/wgcna/cytoscape_figures/modules.png",
            report="results/wgcna/cytoscape_figures/README.md",
            panels=[f"results/wgcna/cytoscape_figures/{module}/{name}"
                    for module in config["wgcna"]["cytoscape"]["modules"]
                    for name in (f"{module}_network.png", f"{module}_network.pdf",
                                 "nodes_for_plot.tsv", "edges_for_plot.tsv")]
        params:
            settings=ENV_STAMP,
            modules=",".join(config["wgcna"]["cytoscape"]["modules"]),
            font_dir=str(ROOT / "resources/fonts/texgyre-termes")
        threads:
            1
        resources:
            mem_mb=node_memory(max(int(config["resources"].get("r_memory_mb", 8192)), 8192))
        log:
            "logs/wgcna_cytoscape_figures.log"
        shell:
            """
            mkdir -p logs results/wgcna/cytoscape_figures
            bash {ROOT:q}/scripts/run_cytoscape_figures.sh \
                --export-dir results/wgcna/cytoscape \
                --out-dir results/wgcna/cytoscape_figures \
                --font-dir {params.font_dir:q} \
                --modules {params.modules:q} \
                > logs/wgcna_cytoscape_figures.log 2>&1
            """
