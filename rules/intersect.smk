# rules/intersect.smk — 模块08 差异基因集合交集（Venn / UpSet）
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
# ====================================================================
# 08 差异基因集合的交集
# ====================================================================
# 已有差异结果 → 按阈值筛选 → all/up/down 的图与独占区域名单。
# 一组图使用一个 R 入口；组合和阈值来自 config.yaml 的 venn 段。
def plot_constraint(chart):
    return "|".join(re.escape(label) for label in config["venn"]["plots"] if chart_type(label) == chart) or "(?!)"

if config["venn"]["enabled"]:
    rule deg_overlap:
        input:
            results=rules.differential_expression.output.combined,
            code=str(ROOT / "scripts/plot_deg_venn.R"),
            style=str(ROOT / "scripts/plot_style.R"),
            lib=str(ROOT / "scripts/lib/common.R")
        output:
            files=plot_files("{plot}", "venn"),
            region_dirs=[directory(path) for path in plot_dirs("{plot}")]
        wildcard_constraints:
            plot=plot_constraint("venn")
        params:
            # 这一项只追踪绘图段；分析参数另外由 settings 追踪。
            plotting=config.get("plotting", {}),
            settings=(ENV_STAMP, config["venn"]["padj_cutoff"], config["venn"]["min_abs_log2fc"], LFC_SOURCE),
            comparisons=lambda wc: ",".join(config["venn"]["plots"][wc.plot]),
            plot_type=lambda wc: chart_type(wc.plot)
        threads:
            1
        resources:
            mem_mb=node_memory(min(config["resources"]["r_memory_mb"], 4096))
        log:
            "logs/venn.{plot}.log"
        shell:
            """
            mkdir -p logs
            {RUN_R} \
                Rscript {ROOT:q}/scripts/plot_deg_venn.R \
                --plot-config {config[_config_path]:q} \
                --de-results results/de/de_results.tsv \
                --comparisons {params.comparisons:q} \
                --padj {config[venn][padj_cutoff]} \
                --min-abs-log2fc {config[venn][min_abs_log2fc]} \
                --lfc-source {LFC_SOURCE} \
                --plot-id {wildcards.plot:q} \
                --plot-type {params.plot_type:q} \
                --outdir results/venn/{wildcards.plot:q} > logs/venn.{wildcards.plot:q}.log 2>&1
            """

    # UpSet 复用同一套差异基因筛选及区域名单，只改变绘图类型。
    use rule deg_overlap as deg_overlap_upset with:
        output:
            files=plot_files("{plot}", "upset"),
            region_dirs=[directory(path) for path in plot_dirs("{plot}")]
        wildcard_constraints:
            plot=plot_constraint("upset")
