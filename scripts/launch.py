"""CLI for the plant RNA-seq workflow."""
import argparse
from contextlib import nullcontext
from lib.provenance import record_run, resolve
import os
import sys
import math
from pathlib import Path
import shutil
import subprocess
import yaml

ROOT = Path(__file__).resolve().parents[1]
VERSION = (ROOT / "VERSION").read_text().strip()
p = argparse.ArgumentParser(description=f"运行植物 RNA-seq 流程 v{VERSION}；失败后使用同一命令续跑。--pathway-pub-only 在进入 Snakemake 前处理。")
p.add_argument("--config", required=True)
p.add_argument("--env-root", help=argparse.SUPPRESS)  # 旧参数：pixi 版不再使用，下面给出明确提示
p.add_argument("--cores", type=int)
p.add_argument("--memory-gb", type=float)
p.add_argument("--dry-run", action="store_true")
p.add_argument("--force-all", action="store_true")
mode = p.add_mutually_exclusive_group()
mode.add_argument("--core-only", action="store_true", help="原始双端读段至 DESeq2 和 MultiQC，不运行注释及可选模块。")
mode.add_argument("--eggnog7-only", action="store_true")
mode.add_argument("--orgdb-only", choices=("eggnog5", "eggnog7", "both"))
mode.add_argument("--venn-only", action="store_true")
mode.add_argument("--wgcna-only", action="store_true")
mode.add_argument("--wgcna-export-only", action="store_true")
mode.add_argument("--wgcna-figures-only", action="store_true")
mode.add_argument("--wgcna-hub-only", action="store_true")
mode.add_argument("--gsea-gsva-only", action="store_true")
mode.add_argument("--enrichment-only", action="store_true")
mode.add_argument("--intersection-enrichment-only", action="store_true")
mode.add_argument("--pathway-only", action="store_true")
a = p.parse_args()
if a.env_root is not None:
    p.error("pixi 版不再使用 --env-root：环境固定在模板目录的 .pixi/ 下，请去掉此参数。")
cfg_path = Path(a.config).expanduser().resolve()
with cfg_path.open(encoding="utf-8") as handle:
    cfg = yaml.safe_load(handle)
cores = a.cores if a.cores is not None else cfg["resources"]["cores"]
memory = a.memory_gb if a.memory_gb is not None else cfg["resources"]["total_memory_gb"]
if type(cores) is not int or cores < 1 or type(memory) not in (float, int) or not math.isfinite(memory) or memory * 1024 < 1:
    p.error("需要正整数 cores 和至少 1 MiB 的可用内存。")
selected = "all"
if a.core_only:
    selected = "core"
elif a.eggnog7_only:
    selected = "eggnog7"
elif a.orgdb_only:
    selected = "orgdb-" + ("eggnog5,eggnog7" if a.orgdb_only == "both" else a.orgdb_only)
elif a.venn_only:
    selected = "venn"
elif a.gsea_gsva_only:
    selected = "gsea-gsva"
    gcfg = cfg.get("gsea_gsva") or {}
    comparisons = list(gcfg.get("comparisons") or [])
    if not comparisons:
        p.error("请先在 gsea_gsva.comparisons 填写要分析的比较，例如 treated_vs_control。不会启动差异或全流程重跑。")
    sources = list(gcfg.get("annotation_sources") or ["eggnog5", "eggnog7"])
    collections = gcfg.get("collections", ["GO_BP", "GO_CC", "GO_MF", "KEGG"])
    if not isinstance(collections, list) or not collections or any(
            name not in ("GO_BP", "GO_CC", "GO_MF", "KEGG") for name in collections):
        p.error("gsea_gsva.collections 需要非空的基因集列表。")
    required = [cfg_path.parent / "results/de/normalized_counts.tsv"]
    for field in ("samples", "contrasts"):
        required.append(resolve(cfg_path.parent, cfg[field]))
    for contrast in comparisons:
        required.append(cfg_path.parent / "results/de/contrasts" / f"{contrast}.tsv")
    for source in sources:
        orgdb = cfg_path.parent / "results/annotations" / source / "orgdb"
        if any(name.startswith("GO_") for name in collections):
            required.append(orgdb / "gene2go.tsv")
        if "KEGG" in collections:
            required.append(orgdb / "kegg_pathways.tsv")
    for path in required:
        if not path.is_file():
            p.error(f"GSEA/GSVA 入口缺少必需文件：{path}；不会启动原始数据分析。")
elif a.enrichment_only:
    selected = "enrichment"
elif a.intersection_enrichment_only:
    selected = "intersection-enrichment"
elif a.pathway_only:
    selected = "pathway"
elif a.wgcna_only or a.wgcna_export_only or a.wgcna_figures_only or a.wgcna_hub_only:
    # 运行模式的配置要求；不添加新的FASTQ/版本预检查。
    if not cfg.get("wgcna", {}).get("enabled", False):
        p.error("WGCNA局部入口需要项目配置 wgcna.enabled: true，并填写该配置段。")
    if a.wgcna_hub_only and not cfg["wgcna"].get("hub", {}).get("enabled", True):
        p.error("请先设置 wgcna.hub.enabled: true。")
    if (a.wgcna_export_only or a.wgcna_figures_only) and not cfg["wgcna"]["cytoscape"]["modules"]:
        p.error("请先在 wgcna.cytoscape.modules 填写实际非灰模块。")
    # 局部入口明确要求已有结果；Snakemake 在下游已完成时可能不追查已删除输入。
    # 作图入口只要求已有导出表，不重跑建网或导出，也不启动 hub。
    if a.wgcna_figures_only:
        prerequisite = "results/wgcna/cytoscape/index.tsv"
    elif a.wgcna_hub_only:
        prerequisite = "results/wgcna/trait_analysis.rds"
    elif a.wgcna_export_only:
        prerequisite = "results/wgcna/network.rds"
    else:
        prerequisite = "results/quanti/genes.counts.tsv"
    required = [cfg_path.parent / prerequisite]
    if a.wgcna_only:
        for value in (cfg["samples"], cfg["wgcna"]["traits"]):
            path = Path(os.path.expandvars(str(value))).expanduser()
            required.append(path if path.is_absolute() else cfg_path.parent / path)
    if a.wgcna_hub_only:
        source = cfg["wgcna"].get("hub", {}).get("annotation_source", "eggnog5")
        if source not in ("eggnog5", "eggnog7"):
            p.error("wgcna.hub.annotation_source 只能是 eggnog5 或 eggnog7。")
        required.append(cfg_path.parent / "results" / "annotations" / source / "genes.emapper.annotations")
    for path in required:
        if not path.is_file():
            p.error(f"WGCNA局部入口缺少必需文件：{path}；不会启动原始数据分析。")
    if a.wgcna_export_only:
        tom = cfg_path.parent / "results/wgcna/TOM"
        if not tom.is_dir() or not any(tom.glob("blockwiseTOM-block.*.RData")):
            p.error(f"缺少已保存的分块TOM：{tom}；请先完成WGCNA建网。")
    if a.wgcna_figures_only:
        export = cfg_path.parent / "results/wgcna/cytoscape"
        if not (export / "index.tsv").is_file() or not any(export.glob("*/block_*/nodes.tsv")):
            p.error(f"缺少 Cytoscape 导出表：{export}；请先完成 --wgcna-export-only。不会重跑建网或导出。")
    selected = ("wgcna-hub" if a.wgcna_hub_only else
                "wgcna-figures" if a.wgcna_figures_only else
                "wgcna-export" if a.wgcna_export_only else "wgcna")
# eggNOG 7 会先把数据库复制到 scratch_dir；启动前确认空间够用，避免复制到一半才失败。
# 检查放在启动器而不是规则里：改规则的 shell 命令会让已完成的注释被 Snakemake 判定为需要重跑。
# 已有 eggnog7 注释结果时跳过（--force-all 除外）；dry-run 和不涉及 eggNOG 7 的局部入口也跳过。
def check_eggnog7_scratch(cfg, project_dir, fail, force_all=False):
    section = cfg.get("eggnog7") or {}
    if not section.get("database_dir") or not section.get("scratch_dir"):
        return
    if not force_all and (project_dir / "results/annotations/eggnog7/genes.emapper.annotations").is_file():
        return
    def resolve(value):
        path = Path(os.path.expandvars(str(value))).expanduser()
        return (path if path.is_absolute() else project_dir / path).resolve()
    database, scratch = resolve(section["database_dir"]), resolve(section["scratch_dir"])
    # 与 rules/common.smk 的 DB7_FILES 保持一致：即规则实际会复制的文件。
    names = ["eggnog.db", "eggnog.taxa.db", "eggnog.taxa.db.traverse.pkl", "go-basic.obo"]
    if section.get("search_method") == "diamond":
        names += ["eggnog_proteins.dmnd"]
    else:
        names += ["mmseqs/" + n for n in ("mmseqs.db", "mmseqs.db.dbtype", "mmseqs.db.index",
                  "mmseqs.db.lookup", "mmseqs.db.source", "mmseqs.db_h", "mmseqs.db_h.dbtype", "mmseqs.db_h.index")]
    need = sum((database / n).stat().st_size for n in names if (database / n).is_file())
    probe = scratch
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    free = shutil.disk_usage(probe).free
    required = int(need * 1.1)  # 多留 10% 给搜索和注释的临时文件
    if free < required:
        fail(f"eggnog7.scratch_dir 空间不足：{scratch} 所在磁盘可用 {free / 1e9:.1f} GB，"
             f"复制数据库约需 {required / 1e9:.1f} GB（库 {need / 1e9:.1f} GB + 10%）。"
             "请换到更大的节点本地盘，或清理后重试；可用 df -hT 查看。")
if not a.dry_run and selected in ("all", "eggnog7"):
    check_eggnog7_scratch(cfg, cfg_path.parent, p.error, a.force_all)
# 交集输出由 Snakemake 管理：已完成再运行会无操作；不完整或 --force-all 时重跑本规则文件。
# 若输出路径是符号链接、不是目录，或目录里有本规则以外的文件，启动前停止，以免覆盖无关内容。
sys.path.insert(0, str(ROOT / "scripts" / "lib"))
from intersection_dir import check_intersection_output
enrichment = cfg.get("enrichment") or {}
if selected in ("enrichment", "intersection-enrichment") or (selected == "all" and enrichment.get("enabled", False)):
    intersections = enrichment.get("intersections", {})
    if not isinstance(intersections, dict):
        p.error("enrichment.intersections 应为名称到比较列表的映射；不设置交集时填写 {}。")
    for annotation in enrichment.get("annotation_sources", []):
        for name in intersections:
            output = cfg_path.parent / "results/enrichment" / str(annotation) / "intersections" / str(name)
            problem = check_intersection_output(output)
            if problem:
                p.error(problem)
cmd = ["snakemake", "--snakefile", str(ROOT / "Snakefile"),
       "--configfile", str(cfg_path), "--directory", str(cfg_path.parent),
       "--cores", str(cores), "--resources", f"mem_mb={int(memory * 1024)}",
       "--rerun-incomplete", "--printshellcmds", "--show-failed-logs", "--config",
       f"_config_path={cfg_path}", f"_pixi={os.environ['PIXI_BIN']}",
       f"_pixi_manifest={ROOT / 'pixi.toml'}",
       f"_memory_budget_mb={int(memory * 1024)}", f"_mode={selected}"]
if a.dry_run:
    cmd.append("--dry-run")
if a.force_all:
    cmd.append("--forceall")
allowed = {"eggnog7": ["eggnog7_annotation", "custom_orgdb", "plot_orgdb"],
           "enrichment": ["functional_enrichment", "plot_enrichment", "intersection_enrichment", "plot_intersection_enrichment"],
           "intersection-enrichment": ["intersection_enrichment", "plot_intersection_enrichment"],
           "pathway": ["pathway_data", "plot_pathways"],
           "gsea-gsva": ["gsea_gsva"],
           "venn": ["deg_overlap", "deg_overlap_upset"],
           "wgcna": ["wgcna_prepare", "wgcna_network", "wgcna_traits", "wgcna_export", "wgcna_cytoscape_figures"],
           "wgcna-hub": ["wgcna_hub"],
           "wgcna-export": ["wgcna_export", "wgcna_cytoscape_figures"],
           "wgcna-figures": ["wgcna_cytoscape_figures"]}.get(selected, [])
if a.orgdb_only:
    allowed = ["custom_orgdb", "plot_orgdb"]
# 关闭自动作图时不要把作图规则放进允许列表；--wgcna-figures-only 仍可单独出图。
if selected in ("wgcna", "wgcna-export") and not (cfg.get("wgcna", {}).get("cytoscape") or {}).get("plot_networks", True):
    allowed = [name for name in allowed if name != "wgcna_cytoscape_figures"]
if allowed:
    cmd += ["--allowed-rules", "all", *allowed]
context = nullcontext() if a.dry_run else record_run(ROOT, cfg_path, cfg, selected, cores, memory, a.force_all)
with context:
    result = subprocess.run(cmd)
    if result.returncode:
        raise SystemExit(result.returncode)
