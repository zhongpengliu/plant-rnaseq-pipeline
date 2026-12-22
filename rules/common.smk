# rules/common.smk — 公共配置：路径解析、样本/比较表、各模块输出清单和最终目标 final_targets()
# 由主 Snakefile 按原顺序 include；共享 ROOT、PROJECT、config 及 common.smk 中的变量。
import csv
import hashlib
import os
import re
import shlex
import sys
import subprocess
from pathlib import Path

PROJECT = Path(config["_config_path"]).resolve().parent

# 在指定 pixi 环境里运行命令的前缀，供各规则的 shell 直接使用：{RUN_R} Rscript ...
# 由 scripts/pixi_run.sh 激活环境后原样执行命令；已按 shell 规则加引号，使用时不要再加 :q。
# pixi 可执行文件和 pixi.toml 的路径来自 run.sh 传入的配置。
PIXI_BIN = config["_pixi"]
PIXI_MANIFEST = config["_pixi_manifest"]

def _env_runner(name):
    return " ".join(shlex.quote(part) for part in
                    ("bash", str(ROOT / "scripts/pixi_run.sh"), PIXI_BIN, PIXI_MANIFEST, name))

RUN_TOOLS = _env_runner("tools")        # fastp / FastQC / HISAT2 / samtools / featureCounts / MultiQC / gffread
RUN_R = _env_runner("r")                # DESeq2 / edgeR / WGCNA / clusterProfiler / 绘图
RUN_EGGNOG5 = _env_runner("eggnog5")    # eggNOG-mapper v2
RUN_EGGNOG7 = _env_runner("eggnog7")    # eggNOG-mapper v3

# 软件环境的标记：取锁文件（没有则取清单）的哈希，写进各规则的 params。更新环境后，受影响的规则会重新运行。
_env_definition = Path(PIXI_MANIFEST).with_name("pixi.lock")
if not _env_definition.is_file():
    _env_definition = Path(PIXI_MANIFEST)
ENV_STAMP = hashlib.sha256(_env_definition.read_bytes()).hexdigest()[:12]

def project_path(value):
    path = Path(os.path.expandvars(str(value))).expanduser()
    return str((path if path.is_absolute() else PROJECT / path).resolve())

def config_error(message):
    raise ValueError("配置错误：" + message)


for key in ("samples", "contrasts"):
    config[key] = project_path(config[key])
for key in ("genome", "annotation", "protein", "protein_map"):
    if config["reference"].get(key):
        config["reference"][key] = project_path(config["reference"][key])
# 可选蛋白未填写时，用空字符串传给 Bash；项目 YAML 仍可以写 null。
for key in ("protein", "protein_map"):
    config["reference"][key] = config["reference"].get(key) or ""
for version in ("eggnog5", "eggnog7"):
    config[version]["database_dir"] = project_path(config[version]["database_dir"])
config["eggnog7"]["scratch_dir"] = project_path(config["eggnog7"]["scratch_dir"])
config["resources"]["tmp_dir"] = project_path(config["resources"]["tmp_dir"])

def read_table(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames or []
        if not header or len(set(header)) != len(header) or not all(header):
            config_error(f"{path} 的表头为空或有重复列。")
        rows = list(reader)
        if any(None in row or None in row.values() for row in rows):
            config_error(f"{path} 数据列数与表头不一致。")
        return rows

SAMPLE_ROWS = read_table(config["samples"])
CONTRAST_ROWS = read_table(config["contrasts"])
sys.path.insert(0, str(ROOT / "scripts" / "lib"))
from sample_reads import validate_sample_reads
from annotation_plan import configure
MODE = config.get("_mode", "all")
ANNOTATION_VERSIONS = configure(config, MODE)
validate_sample_reads(SAMPLE_ROWS, project_path)
for label, rows in (("sample_id", SAMPLE_ROWS), ("contrast_id", CONTRAST_ROWS)):
    ids = [row.get(label, "") for row in rows]
    if len(set(ids)) != len(ids) or any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", item) for item in ids):
        config_error(f"{label} 必须是唯一且安全的文件名。")
READS = {row["sample_id"]: row for row in SAMPLE_ROWS}
SAMPLES = list(READS)

# library_type 填错或仍是模板占位值 CHANGE_ME 时，给出可选值和判断方法，而不是裸 KeyError。
LIBRARY_TYPES = {"unstranded": 0, "FR": 1, "RF": 2}
if config.get("library_type") not in LIBRARY_TYPES:
    raise ValueError(
        f"配置错误：library_type 必须是 {list(LIBRARY_TYPES)} 之一，当前为 {config.get('library_type')!r}。"
        "请按建库方式填写：dUTP 法（TruSeq Stranded 等）为 RF，连接法为 FR，非链特异为 unstranded；"
        "不确定时取一个 BAM 分别用 featureCounts -s 1 / -s 2 试计数，Assigned 明显更高者即正确方向。"
        "详见 config/config.example.yaml 中 library_type 的注释。")
STRAND = LIBRARY_TYPES[config["library_type"]]
# 旧配置没有 hisat2 段时按 false，行为与旧版一致。
HISAT2_SPLICE = (config.get("hisat2") or {}).get("known_splice_sites", False)
if not isinstance(HISAT2_SPLICE, bool):
    config_error(f"hisat2.known_splice_sites 必须是 true 或 false，当前为 {HISAT2_SPLICE!r}。")
HISAT2_SPLICE_FILE = "results/reference/hisat2_splice_sites.txt"
# CLI 的 -p 声明双端；--countReadPairs 才是按片段计数。
# --primary 排除次比对；默认不加 -M，因此 NH>1 的多重比对仍排除。
FC_OPTIONS = []  # 仅保存 true/false 开关生成的选项；固定参数直接写在计数命令中。
for key, flag in (("primary_only", "--primary"), ("require_both_mapped", "-B"),
                  ("exclude_chimeric", "-C"), ("count_multi_mapping", "-M")):
    enabled = config["featurecounts"].get(key)
    if not isinstance(enabled, bool):
        raise ValueError(f"配置错误：featurecounts.{key} 必须是 YAML 布尔值 true 或 false（不加引号），当前为 {enabled!r}。")
    if enabled:
        FC_OPTIONS.append(flag)
from eggnog_space import database_files
DB7_FILES = database_files(config["eggnog7"]["search_method"])
ORGDB_FILES = ["custom_orgdb.tar.gz", "gene2go.tsv", "go_term_names.tsv", "annotation_stats.tsv",
    "go_level2.tsv", "kegg_pathways.tsv", "kegg_classification.tsv", "kegg_unmapped.tsv",
    "cog_annotations.tsv", "cog_classification.tsv", "cog_unmapped.tsv",
    "stats.tsv", "go_dropped.tsv", "README.txt"]
# 原 PDF 保留；SVG/PNG 为第一页，pages 目录保存分类图的全部页。
ORGDB_PLOTS = [name + extension for name in ("go_level2", "kegg_classification", "cog_classification")
               for extension in (".pdf", ".svg", ".png")]
ORGDB_PAGE_DIRS = [name + ".pages" for name in ("go_level2", "kegg_classification", "cog_classification")]

def chart_type(label):
    if config["venn"]["plot_type"] != "auto":
        return config["venn"]["plot_type"]
    if len(config["venn"]["plots"][label]) <= 4:
        return "venn"
    return "upset"

def plot_files(label, chart):
    return [f"results/venn/{label}/{mode}/{name}" for mode in ("all", "up", "down")
            for name in (chart + ".pdf", chart + ".svg", chart + ".png", "sets.tsv", "membership.tsv", "regions.tsv")]

def plot_dirs(label):
    return [f"results/venn/{label}/{mode}/{folder}" for mode in ("all", "up", "down")
            for folder in ("regions", "regions_named")]

if MODE == "venn" or (MODE == "all" and config["venn"]["enabled"]):
    venn = config["venn"]
    if not venn["enabled"]:
        config_error("--venn-only 需要配置 venn.enabled: true。")
    if venn.get("plot_type") not in ("auto", "venn", "upset"):
        config_error("venn.plot_type 应为 auto、venn 或 upset。")
    if not isinstance(venn.get("plots"), dict) or not venn["plots"]:
        config_error("请在 venn.plots 中填写图名及本项目要比较的 contrast_id。")
    available = {row["contrast_id"] for row in CONTRAST_ROWS}
    limit = 4 if venn["plot_type"] == "venn" else 9
    for label, members in venn["plots"].items():
        if not isinstance(label, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", label):
            config_error(f"venn.plots 图名不合法 {label!r}。")
        if (not isinstance(members, list) or not 2 <= len(members) <= limit or
                any(not isinstance(m, str) or m not in available for m in members)
                or len(set(members)) != len(members)):
            config_error(f"venn.plots.{label} 须含 2–{limit} 个不同且在比较表中存在的 contrast_id。")

VENN_OUTPUTS = [path for label in config["venn"]["plots"] for path in plot_files(label, chart_type(label)) + plot_dirs(label)] if config["venn"]["enabled"] else []
ALLOWED_ANNOTATION_SOURCES = ("eggnog5", "eggnog7")
ORGDB_SOURCE_FALLBACK = {
    "eggnog5": "eggNOG5/mapper2.1.15",
    "eggnog7": "eggNOG7/mapper3.0.0-beta6",
}

def config_section(name):
    value = config.get(name)
    return value if isinstance(value, dict) else {}

def require_section(name, needed_for):
    section = config.get(name)
    if not isinstance(section, dict):
        config_error(f"{needed_for}需要 config.{name} 段，但该段缺失或不是映射。"
                     "请对照 config/config.example.yaml 补全后再运行。")
    return section

def require_nonempty_list(section_name, section, key, allowed=None):
    value = section.get(key)
    if not isinstance(value, list) or len(value) == 0:
        config_error(f"{section_name}.{key} 必须是非空列表，当前为 {value!r}。"
                     "请对照 config/config.example.yaml 补全后再运行。")
    if allowed is not None:
        bad = [item for item in value if item not in allowed]
        if bad:
            config_error(f"{section_name}.{key} 含有不支持的值：{bad}。"
                         f"允许的取值：{list(allowed)}。")
    return value

def require_present(section_name, section, key):
    if key not in section or section[key] in (None, ""):
        config_error(f"{section_name}.{key} 缺失。"
                     "请对照 config/config.example.yaml 补全后再运行。")
    return section[key]

def _optional_positive_int(value, label):
    if value is None or value == "" or value is False:
        return None
    try:
        number = int(value)
    except (TypeError, ValueError):
        config_error(f"{label} 必须是正整数，或留空/0 表示不设上限；当前为 {value!r}。")
    return None if number <= 0 else number

def node_memory(value):
    """Check before Snakemake can downscale a memory request to the global pool.
    A callable defers the check to the selected rules, including in dry runs.
    """
    if config.get("_execution") != "slurm":
        return value

    def check(wildcards):
        limit = memory_budget_mb()
        if type(value) is not int or value < 1 or value > limit:
            config_error(f"该任务申请 {value} MiB，单节点内存上限为 {limit} MiB。"
                         "请核对 resources 中对应的 *_memory_mb 或提高 --memory-gb-per-node。")
        return value
    return check

def node_cpus():
    return int(config.get("_node_cpus", config["resources"]["cores"]))

def memory_budget_mb():
    return int(config.get("_memory_budget_mb", int(config["resources"]["total_memory_gb"] * 1024)))

def eggnog7_mmseqs_threads():
    total = node_cpus()
    cap = _optional_positive_int(config.get("resources", {}).get("eggnog7_mmseqs_threads"),
                                 "resources.eggnog7_mmseqs_threads")
    return min(cap, total) if cap is not None else total

def eggnog7_mmseqs_memory_mb():
    total = memory_budget_mb()
    cap = _optional_positive_int(config.get("resources", {}).get("eggnog7_mmseqs_memory_mb"),
                                 "resources.eggnog7_mmseqs_memory_mb")
    return min(cap, total) if cap is not None else total

def eggnog7_rule_threads():
    if config["eggnog7"]["search_method"] == "mmseqs":
        return eggnog7_mmseqs_threads()
    return config["resources"]["annotation_threads"]

def eggnog7_rule_mem_mb():
    if config["eggnog7"]["search_method"] == "mmseqs":
        return eggnog7_mmseqs_memory_mb()
    return config["resources"]["eggnog7_memory_mb"]

def orgdb_annotation_source(eggnog_version):
    value = config.get("orgdb", {}).get(f"annotation_source_{eggnog_version}")
    if value in (None, "", "auto"):
        return "auto"
    return str(value)

# lfc_shrink 只新增 log2FoldChange_shrunk 列；lfc_source 决定下游阈值与方向用哪一列。
LFC_SHRINK = config["differential_expression"].get("lfc_shrink", False)
LFC_SOURCE = config["differential_expression"].get("lfc_source", "raw")
if not isinstance(LFC_SHRINK, bool):
    config_error(f"differential_expression.lfc_shrink 必须是 true 或 false，当前为 {LFC_SHRINK!r}。")
if LFC_SOURCE not in ("raw", "shrunk"):
    config_error(f"differential_expression.lfc_source 必须是 raw 或 shrunk，当前为 {LFC_SOURCE!r}。")
if LFC_SOURCE == "shrunk" and not LFC_SHRINK:
    config_error("lfc_source: shrunk 需要同时设置 differential_expression.lfc_shrink: true。")

enrichment_cfg = config_section("enrichment")
pathway_cfg = config_section("pathway_visualization")
enrichment_requested = (MODE == "all" and bool(enrichment_cfg.get("enabled"))) or MODE in ("enrichment", "intersection-enrichment")
pathway_requested = (MODE == "all" and bool(pathway_cfg.get("enabled"))) or MODE == "pathway"
if enrichment_requested or pathway_requested:
    contrast_ids = {row["contrast_id"] for row in CONTRAST_ROWS}
if pathway_requested:
    pathway_cfg = require_section(
        "pathway_visualization",
        "通路图已启用，或当前使用 --pathway-only，因此")
    enrichment_cfg = require_section(
        "enrichment",
        "通路图已启用（或当前为 --pathway-only）。模块11沿用 enrichment 的注释来源、比较组合和差异基因阈值，因此")
    require_nonempty_list("enrichment", enrichment_cfg, "annotation_sources", ALLOWED_ANNOTATION_SOURCES)
    require_nonempty_list("enrichment", enrichment_cfg, "comparisons")
    require_present("enrichment", enrichment_cfg, "gene_padj_cutoff")
    require_present("enrichment", enrichment_cfg, "min_abs_log2fc")
    require_present("pathway_visualization", pathway_cfg, "kegg_cache")
    if "pathways" not in pathway_cfg:
        config_error("pathway_visualization.pathways 缺失。"
                     "需要指定通路时请填写编号列表；从模块10自动选择时请写成空列表 []。")
if enrichment_requested:
    enrichment_cfg = require_section(
        "enrichment",
        "富集分析已启用，或当前使用 --enrichment-only，因此")
    require_nonempty_list("enrichment", enrichment_cfg, "annotation_sources", ALLOWED_ANNOTATION_SOURCES)
    comparisons = enrichment_cfg.get("comparisons", [])
    intersections = enrichment_cfg.get("intersections", {})
    if not isinstance(comparisons, list) or not isinstance(intersections, dict):
        config_error("enrichment.comparisons 应为列表，intersections 应为名称到比较列表的映射。")
    if not comparisons and not intersections:
        config_error("请至少填写 enrichment.comparisons 或 enrichment.intersections。")
    if MODE == "intersection-enrichment" and not intersections:
        config_error("--intersection-enrichment-only 需要填写 enrichment.intersections。")
    for name, members in intersections.items():
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
            config_error(f"交集名称不合法：{name!r}。")
        if (not isinstance(members, list) or len(members) < 2 or
            any(not isinstance(member, str) for member in members) or len(set(members)) != len(members)):
            config_error(f"enrichment.intersections.{name} 需要至少两个不同的比较 ID。")
        unknown = set(members) - contrast_ids
        if unknown:
            config_error(f"交集 {name} 含有 contrasts.tsv 中不存在的比较：{sorted(unknown)}。")
    require_present("enrichment", enrichment_cfg, "gene_padj_cutoff")
    require_present("enrichment", enrichment_cfg, "min_abs_log2fc")

# 只核对本次要读取的逐比较结果；单独运行交集时，比较由 intersections 指定。
if MODE in ("enrichment", "pathway") or (MODE == "all" and (enrichment_requested or pathway_requested)):
    for contrast in enrichment_cfg.get("comparisons", []):
        if not isinstance(contrast, str) or contrast not in contrast_ids:
            config_error(f"enrichment.comparisons 中的 {contrast!r} 不是当前比较表 "
                         f"{config['contrasts']} 中的 contrast_id。")

if config.get("eggnog7", {}).get("search_method") == "mmseqs":
    mmseqs_threads = eggnog7_mmseqs_threads()
    mmseqs_mem = eggnog7_mmseqs_memory_mb()
    total_threads = node_cpus()
    total_mem = memory_budget_mb()
    if mmseqs_threads >= total_threads or mmseqs_mem >= total_mem:
        hint = ("未设置上限时可能占满节点；可在 resources.eggnog7_mmseqs_threads / "
                "eggnog7_mmseqs_memory_mb 填写正整数作为上限。")
    else:
        hint = "已按 resources.eggnog7_mmseqs_threads / eggnog7_mmseqs_memory_mb 截断申请值。"
    print(f"警告：eggNOG7 已选择 mmseqs 搜索，将申请 threads={mmseqs_threads}、"
          f"mem_mb={mmseqs_mem}（当前单节点预算 threads={total_threads}、mem_mb={total_mem}）。{hint}",
          file=sys.stderr)

# 富集表与图分开追踪；旧项目没有 enrichment 段时默认不接入。
ENRICHMENT_TABLES = ["summary.tsv", "background.DE.tsv"]
ENRICHMENT_TABLES += ["background." + name + ".tsv" for name in ("GO_BP", "GO_CC", "GO_MF", "KEGG")]
ENRICHMENT_TABLES += [mode + "/genes.tsv" for mode in ("all", "up", "down")]
ENRICHMENT_TABLES += [f"{mode}/{analysis}/{name}.tsv" for mode in ("all", "up", "down")
                      for analysis in ("GO_BP", "GO_CC", "GO_MF", "KEGG")
                      for name in ("all", "significant", "foreground")]
ENRICHMENT_PLOTS = [f"{mode}/{analysis}/{kind}.{extension}" for mode in ("all", "up", "down")
                     for analysis in ("GO_BP", "GO_CC", "GO_MF", "KEGG")
                     for kind in ("dotplot", "barplot") for extension in ("pdf", "svg", "png")]
ENRICHMENT_OUTPUTS = []
INTERSECTION_OUTPUTS = []
if config.get("enrichment", {}).get("enabled", False) or MODE in ("enrichment", "intersection-enrichment"):
    ENRICHMENT_OUTPUTS = [f"results/enrichment/{version}/{contrast}/{name}"
        for version in config["enrichment"]["annotation_sources"]
        for contrast in config["enrichment"].get("comparisons", [])
        for name in ENRICHMENT_TABLES + ENRICHMENT_PLOTS]
    INTERSECTION_OUTPUTS = [f"results/enrichment/{version}/intersections/{group}/{name}"
        for version in config["enrichment"]["annotation_sources"]
        for group in config["enrichment"].get("intersections", {})
        for name in ENRICHMENT_TABLES + ENRICHMENT_PLOTS]
    ENRICHMENT_OUTPUTS += INTERSECTION_OUTPUTS
# 模块11沿用模块10的注释版本、比较及差异阈值；旧项目默认不运行。
PATHWAY_TABLES = ["selected_pathways.tsv", "pathway_genes.tsv", "gene_ko.tsv", "ko_log2fc.tsv",
                  "heatmap.vst.tsv", "heatmap.zscore.tsv", "samples.tsv", "summary.tsv"]
PATHWAY_OUTPUTS = []
if config.get("pathway_visualization", {}).get("enabled", False) or MODE == "pathway":
    config["pathway_visualization"]["kegg_cache"] = project_path(config["pathway_visualization"]["kegg_cache"])
    PATHWAY_OUTPUTS = [f"results/pathways/{version}/{contrast}/{name}"
        for version in config["enrichment"]["annotation_sources"]
        for contrast in config["enrichment"]["comparisons"]
        for name in PATHWAY_TABLES + ["pathview", "heatmaps", "plot_status.tsv"]]
# 老项目没有 wgcna 段时继续原流程；启用后按项目目录解析性状文件。
if config.get("wgcna", {}).get("enabled", False):
    config["wgcna"]["traits"] = project_path(config["wgcna"]["traits"])
    wc_settings = config["wgcna"]
    network_type = wc_settings.setdefault("network_type", "signed")
    scan_type = wc_settings.setdefault("soft_threshold_network_type", network_type)
    wc_settings.setdefault("tom_type", "unsigned" if network_type == "unsigned" else "signed")
    if not isinstance(wc_settings.setdefault("assess_stability", False), bool):
        config_error("wgcna.assess_stability 必须是布尔值。")
    if MODE in ("all", "wgcna") and wc_settings.get("power") is None and scan_type != network_type:
        config_error("自动选幂要求 soft_threshold_network_type 与 network_type 相同。请统一类型或手动指定 power。")
    config["wgcna"].setdefault("cytoscape", {})
    cyto_settings = wc_settings["cytoscape"]
    cyto_modules = cyto_settings.setdefault("modules", [])
    if (not isinstance(cyto_modules, list) or
            any(not isinstance(m, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]*", m) or m == "grey"
                for m in cyto_modules) or len(set(cyto_modules)) != len(cyto_modules)):
        config_error("wgcna.cytoscape.modules 应为不重复的非灰模块名列表。")
    if not isinstance(cyto_settings.setdefault("plot_networks", True), bool):
        config_error("wgcna.cytoscape.plot_networks 必须为布尔值。")

# GSEA/GSVA 默认关闭。
# 仅在 --gsea-gsva-only 或显式 enabled: true 时加入目标；不改变差异、WGCNA 或 ORA 参数。
config.setdefault("gsea_gsva", {})
config["gsea_gsva"].setdefault("enabled", False)
config["gsea_gsva"].setdefault("annotation_sources", ["eggnog5", "eggnog7"])
config["gsea_gsva"].setdefault("comparisons", [])
config["gsea_gsva"].setdefault("collections", ["GO_BP", "GO_CC", "GO_MF", "KEGG"])
config["gsea_gsva"].setdefault("ranking_metric", "stat")
config["gsea_gsva"].setdefault("min_size", 10)
config["gsea_gsva"].setdefault("max_size", 500)

if ANNOTATION_VERSIONS and (MODE in ("all", "eggnog5", "eggnog7") or MODE.startswith("orgdb-")):
    for section, key in (("reference", "tax_id"), ("reference", "genus"), ("reference", "species"),
                         ("orgdb", "author"), ("orgdb", "maintainer")):
        value = str(config[section].get(key) or "").strip()
        if not value or "CHANGE_ME" in value or (key == "tax_id" and not re.fullmatch("[1-9][0-9]*", value)):
            config_error(f"请先填写本项目的 {section}.{key}，用于构建 OrgDB。")

# Validate the actual R design before scheduling the first expensive job, including dry-runs.
if MODE in ("all", "core"):
    design_check = subprocess.run([
        "bash", str(ROOT / "scripts/pixi_run.sh"), PIXI_BIN, PIXI_MANIFEST, "r",
        "Rscript", str(ROOT / "scripts/check_design.R"),
        "--samples", config["samples"], "--contrasts", config["contrasts"],
        "--config", config["_config_path"]])
    if design_check.returncode:
        config_error("实验设计预检未通过，请检查上面的详细错误。")

def final_targets(_):
    if MODE == "intersection-enrichment":
        return INTERSECTION_OUTPUTS
    if MODE == "enrichment":
        return ENRICHMENT_OUTPUTS
    if MODE == "pathway":
        return PATHWAY_OUTPUTS
    if MODE == "gsea-gsva":
        return list(rules.gsea_gsva.output) + PATHWAY_VOLCANO_TARGETS
    wgcna_targets = []
    if config.get("wgcna", {}).get("enabled", False):
        wgcna_targets = (list(rules.wgcna_prepare.output) + list(rules.wgcna_network.output)
                         + list(rules.wgcna_traits.output))
        if config["wgcna"]["cytoscape"]["modules"]:
            wgcna_targets += list(rules.wgcna_export.output)
            if config["wgcna"]["cytoscape"].get("plot_networks", True):
                wgcna_targets += list(rules.wgcna_cytoscape_figures.output)
    if MODE == "wgcna":
        return wgcna_targets
    if MODE == "wgcna-hub":
        return list(rules.wgcna_hub.output)
    if MODE == "all" and config.get("wgcna", {}).get("enabled", False) and config["wgcna"].get("hub", {}).get("enabled", False):
        wgcna_targets += list(rules.wgcna_hub.output)
    if MODE == "wgcna-export":
        targets = list(rules.wgcna_export.output)
        if config["wgcna"]["cytoscape"].get("plot_networks", True):
            targets += list(rules.wgcna_cytoscape_figures.output)
        return targets
    if MODE == "wgcna-figures":
        return list(rules.wgcna_cytoscape_figures.output)
    versions = ANNOTATION_VERSIONS
    annotation = [f"results/annotations/{version}/orgdb/{name}" for version in versions
                  for name in ORGDB_FILES + ORGDB_PLOTS + ORGDB_PAGE_DIRS + ["R_Library"]]
    if not MODE.startswith("orgdb-"):
        annotation += [f"results/annotations/{version}/genes.emapper.{name}" for version in versions
                       for name in ("annotations", "seed_orthologs", "orthologs")]
    if MODE == "venn":
        return VENN_OUTPUTS
    if MODE not in ("all", "core"):
        return annotation
    gsea_targets = ((list(rules.gsea_gsva.output) + PATHWAY_VOLCANO_TARGETS)
                    if MODE == "all" and config["gsea_gsva"]["enabled"] else [])
    core = (list(rules.prepare_reference.output) + list(rules.multiqc_report.output)
            + list(rules.expression_matrices.output) + list(rules.legacy_expression_scaling.output)
            + list(rules.expression_normalization.output)
            + list(rules.differential_expression.output) + list(rules.sample_statistics.output)
            + list(rules.plot_deseq2.output) + DE_PRODUCTS + GENE_VOLCANO_TARGETS
            + expand("results/qc/{phase}/{sample}_{mate}.{phase}_fastqc.{ext}",
                     phase=["raw", "clean"], sample=SAMPLES, mate=[1, 2], ext=["html", "zip"])
            + expand("results/qc/fastp/{sample}.fastp.{ext}", sample=SAMPLES, ext=["html", "json"])
            + expand("results/aligned/{sample}.bam", sample=SAMPLES)
            + expand("results/aligned/{sample}.bam." + config["bam_index_format"], sample=SAMPLES))
    if MODE == "core":
        return core
    return core + annotation + VENN_OUTPUTS + wgcna_targets + ENRICHMENT_OUTPUTS + PATHWAY_OUTPUTS + gsea_targets
