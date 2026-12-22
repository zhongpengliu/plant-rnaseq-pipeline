"""One selection of annotation sources for the CLI, DAG, QC and report."""
SOURCES = ("eggnog5", "eggnog7")


def sources(config):
    chosen = config.get("annotation_mode", "none")
    if chosen == "none":
        return []
    if chosen == "both":
        return list(SOURCES)
    if chosen in SOURCES:
        return [chosen]
    raise ValueError("annotation_mode 可选 none、eggnog5、eggnog7 或 both。")


def configure(config, mode):
    active = sources(config)
    if mode == "all":
        for key in ("venn", "enrichment", "gsea_gsva", "pathway_visualization", "wgcna"):
            section = config.get(key, {})
            if not isinstance(section, dict) or type(section.get("enabled", False)) is not bool:
                raise ValueError(f"{key}.enabled 须为 YAML 布尔值 true 或 false。")
        hub = config.get("wgcna", {}).get("hub", {})
        if not isinstance(hub, dict) or type(hub.get("enabled", False)) is not bool:
            raise ValueError("wgcna.hub.enabled 须为 YAML 布尔值 true 或 false。")
    if mode == "core":
        return []
    if mode in SOURCES:
        return [mode]
    if mode.startswith("orgdb-"):
        return mode.split("-", 1)[1].split(",")
    wgcna = config.get("wgcna") or {}
    hub = wgcna.get("hub") or {}
    # Match the Snakemake and R defaults in the report and post-run checks.
    gs = config.get("gsea_gsva")
    if isinstance(gs, dict) and (gs.get("enabled") or mode == "gsea-gsva"):
        gs.setdefault("collections", ["GO_BP", "GO_CC", "GO_MF", "KEGG"])
        gs.setdefault("annotation_sources", list(SOURCES))
    if len(active) == 1:
        # One global choice also selects the R side of GSVA and the hub table.
        for key in ("enrichment", "gsea_gsva"):
            if isinstance(config.get(key), dict):
                config[key]["annotation_sources"] = active.copy()
        if wgcna.get("enabled"):
            wgcna.setdefault("hub", {})["annotation_source"] = active[0]
    if not active:
        need = mode in ("enrichment","intersection-enrichment","gsea-gsva","pathway","wgcna-hub")
        if mode == "all":
            need = (any((config.get(key) or {}).get("enabled") for key in (
                "enrichment", "gsea_gsva", "pathway_visualization"))
                or (wgcna.get("enabled") and hub.get("enabled", False)))
        if need:
            raise ValueError("annotation_mode 为 none。请选用注释库，或关闭依赖注释的富集、通路和 wgcna.hub 模块。")
    return active
