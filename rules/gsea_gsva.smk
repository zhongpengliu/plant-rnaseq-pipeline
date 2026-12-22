# GSEA / GSVA 只读取已有的 DE 表、注释和设计。在全流程和局部入口使用同一组明确的比较。
if MODE == "gsea-gsva" or (MODE == "all" and config["gsea_gsva"]["enabled"]):
    _gsea_cfg = config["gsea_gsva"]

    def gsea_list(key, allowed):
        values = _gsea_cfg[key]
        if (not isinstance(values, list) or not values or
            any(not isinstance(v, str) or v not in allowed for v in values) or
            len(set(values)) != len(values)):
            config_error(f"gsea_gsva.{key} 需要非空、无重复的列表，允许值：{sorted(allowed)}。")
        return values

    _gsea_sources = gsea_list("annotation_sources", {"eggnog5", "eggnog7"})
    _gsea_contrasts = gsea_list("comparisons", {r["contrast_id"] for r in CONTRAST_ROWS})
    _gsea_collections = gsea_list("collections", {"GO_BP", "GO_CC", "GO_MF", "KEGG"})
    if _gsea_cfg["ranking_metric"] != "stat":
        config_error("gsea_gsva.ranking_metric 仅支持 stat。")
    for _key in ("min_size", "max_size", "seed"):
        _value = _gsea_cfg.get(_key, 25)
        if type(_value) is not int or not 1 <= _value <= 2147483647:
            config_error(f"gsea_gsva.{_key} 必须是正整数。")
    if _gsea_cfg["min_size"] > _gsea_cfg["max_size"]:
        config_error("gsea_gsva.min_size 不能大于 max_size。")
    _alpha = _gsea_cfg.get("alpha", 0.05)
    if type(_alpha) not in (float, int) or not 0 < _alpha < 1:
        config_error("gsea_gsva.alpha 须在 (0,1) 范围内。")

    _gsea_outputs = [
        "README.md", "software_versions.tsv", "parameters.yaml", "gsea/summary.tsv",
        "gsva/expression_transform.txt", "gsva/sample_annotation.tsv", "gsva/limma_summary.tsv",
    ]
    for _src in _gsea_sources:
        for _coll in _gsea_collections:
            _stem = f"{_src}_{_coll}"
            _gsea_outputs.extend([f"gsva/scores/{_stem}.tsv", f"gsva/heatmaps/{_stem}.pdf",
                                  f"gsva/heatmaps/{_stem}.png"])
            for _cmp in _gsea_contrasts:
                _gsea_outputs.extend([f"gsea/{_src}/{_cmp}/{_coll}.tsv",
                                      f"gsea/{_src}/{_cmp}/{_coll}_plots.pdf",
                                      f"gsva/limma/{_stem}_{_cmp}.tsv"])

    rule gsea_gsva:
        input:
            counts="results/de/normalized_counts.tsv",
            samples=config["samples"],
            comparisons=config["contrasts"],
            contrasts=expand("results/de/contrasts/{contrast}.tsv", contrast=_gsea_contrasts),
            go=(expand("results/annotations/{source}/orgdb/gene2go.tsv", source=_gsea_sources)
                if any(name.startswith("GO_") for name in _gsea_collections) else []),
            kegg=(expand("results/annotations/{source}/orgdb/kegg_pathways.tsv", source=_gsea_sources)
                  if "KEGG" in _gsea_collections else []),
            code=str(ROOT / "scripts/run_gsea_gsva.R"),
            libs=[str(ROOT / "scripts/lib" / name) for name in ("common.R", "design.R", "gsea_gsva.R")],
            runner=str(ROOT / "scripts/run_gsea_gsva.sh")
        output:
            files=["results/gsea_gsva/" + name for name in _gsea_outputs]
        params:
            settings=(ENV_STAMP, _gsea_cfg, config["differential_expression"]),
            outdir="results/gsea_gsva"
        threads:
            config["resources"]["cores"]
        resources:
            mem_mb=node_memory(max(int(config["resources"].get("r_memory_mb", 32768)), 32768))
        log:
            "logs/gsea_gsva.log"
        shell:
            """
            mkdir -p logs results/gsea_gsva
            PIXI_BIN={PIXI_BIN:q} bash {input.runner:q} \
                --project . \
                --outdir {params.outdir:q} \
                --config {config[_config_path]:q} \
                --samples {input.samples:q} \
                --contrasts {input.comparisons:q} \
                --cores {threads} \
                > {log:q} 2>&1
            """
