"""CLI for the plant RNA-seq workflow."""
import argparse
from contextlib import nullcontext
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import signal
import subprocess
import sys

import yaml

from lib.eggnog_space import require_space
from lib.annotation_plan import configure, sources
from lib.execution import add_options, allocation_hosts, resolve_budget, submit
from lib.provenance import record_run, resolve
from lib.delivery import publish

ROOT = Path(__file__).resolve().parents[1]
VERSION = (ROOT / "VERSION").read_text().strip()
p = argparse.ArgumentParser(allow_abbrev=False, prog="bash run.sh", description=f"运行植物 RNA-seq 流程 v{VERSION}；失败后使用同一命令续跑。--pathway-pub-only 在进入 Snakemake 前处理。")
p.add_argument("--config", required=True)
p.add_argument("--env-root", help=argparse.SUPPRESS)  # 旧参数：pixi 版不再使用，下面给出明确提示
add_options(p)
p.add_argument("--version", action="version", version="v" + VERSION)
p.add_argument("--dry-run", action="store_true")
p.add_argument("--force-all", action="store_true")
mode = p.add_mutually_exclusive_group()
mode.add_argument("--report-only", action="store_true", help="根据最近一次成功的核心或完整运行刷新离线汇总。")
mode.add_argument("--core-only", action="store_true", help="原始双端读段至 DESeq2 和 MultiQC，不运行注释及可选模块。")
mode.add_argument("--eggnog5-only", action="store_true")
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
content = cfg_path.read_bytes()
config_digest = hashlib.sha256(content).hexdigest()
expected = os.environ.pop("PLANT_SUBMITTED_CONFIG_SHA256", None)
if expected and config_digest != expected:
    p.error("配置在 Slurm 排队期间发生变化，请重新提交。")
cfg = yaml.safe_load(content)
if not isinstance(cfg, dict):
    p.error("config.yaml 应是一个 YAML 配置表。")
try:
    budget = resolve_budget(a, cfg)
    sources(cfg)
    if a.gsea_gsva_only or a.wgcna_hub_only:
        configure(cfg, "gsea-gsva" if a.gsea_gsva_only else "wgcna-hub")
except ValueError as error:
    p.error(str(error))
if type(cfg.get("final_results", True)) is not bool:
    p.error("final_results 须为 true 或 false。")


def make_report(run_dir=None):
    try:
        publish(cfg_path, cfg, run_dir)
    except (ValueError, OSError, KeyError, TypeError) as error:
        p.error(f"未生成最终汇总，分析文件保留在 results/。{error}")


if a.report_only:
    if a.dry_run:
        print(f"计划从 {cfg_path.parent}/results 汇总离线报告。")
    else:
        make_report()
    raise SystemExit(0)
selected = "all"
if a.core_only:
    selected = "core"
elif a.eggnog5_only:
    selected = "eggnog5"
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
    gene_set_sources = list(gcfg.get("annotation_sources") or ["eggnog5", "eggnog7"])
    collections = gcfg.get("collections", ["GO_BP", "GO_CC", "GO_MF", "KEGG"])
    if not isinstance(collections, list) or not collections or any(
            name not in ("GO_BP", "GO_CC", "GO_MF", "KEGG") for name in collections):
        p.error("gsea_gsva.collections 需要非空的基因集列表。")
    required = [cfg_path.parent / "results/de/normalized_counts.tsv"]
    for field in ("samples", "contrasts"):
        required.append(resolve(cfg_path.parent, cfg[field]))
    for contrast in comparisons:
        required.append(cfg_path.parent / "results/de/contrasts" / f"{contrast}.tsv")
    for source in gene_set_sources:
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
    if a.wgcna_hub_only and not cfg["wgcna"].get("hub", {}).get("enabled", False):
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
try:
    selected_sources = configure(cfg, selected)
except ValueError as error:
    p.error(str(error))
hosts = []
if budget.slurm:
    pixi = shutil.which(os.environ["PIXI_BIN"])
    if not pixi:
        p.error("Slurm 作业需要共享的 Pixi 可执行文件。")
    os.environ["PIXI_BIN"] = str(Path(pixi).absolute())
    print(budget.describe(), flush=True)
    batch_cmd = budget.batch_command(cfg_path.parent, a.wait)
    try:
        if a.dry_run:
            print("预检，不提交作业：" + shlex.join(batch_cmd), flush=True)
        elif not os.environ.get("SLURM_JOB_ID"):
            raise SystemExit(submit(batch_cmd, ROOT, cfg_path, sys.argv[1:], config_digest))
        else:
            hosts = allocation_hosts(budget)
            print("Slurm 作业 " + os.environ["SLURM_JOB_ID"] + " | " + ", ".join(hosts), flush=True)
    except (ValueError, OSError, subprocess.TimeoutExpired) as error:
        p.error(str(error))

# 本地模式保留提前检查。多节点运行时主控与 worker 的本地盘可能不同，
# 真正复制时仍由 eggnog7_annotation 在执行节点上核对一次。
if not budget.slurm and not a.dry_run and selected in ("all", "eggnog7") and "eggnog7" in selected_sources:
    db = cfg.get("eggnog7") or {}
    if (db.get("database_dir") and db.get("scratch_dir") and
            (a.force_all or not (cfg_path.parent / "results/annotations/eggnog7/genes.emapper.annotations").is_file())):
        try:
            require_space(resolve(cfg_path.parent, db["scratch_dir"]),
                          resolve(cfg_path.parent, db["database_dir"]), db.get("search_method"))
        except (ValueError, OSError) as error:
            p.error(str(error))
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
       "--cores", str(budget.cores), "--resources", f"mem_mb={budget.total_mb}",
       "--rerun-incomplete", "--printshellcmds", "--show-failed-logs", "--config",
       f"_config_path={cfg_path}", f"_pixi={os.environ['PIXI_BIN']}",
       f"_pixi_manifest={ROOT / 'pixi.toml'}",
       f"_memory_budget_mb={budget.memory_mb}", f"_node_cpus={budget.cpus}",
       f"_execution={budget.backend}", f"_mode={selected}"]
if budget.slurm:
    cmd += ["--max-threads", str(budget.cpus), "--latency-wait", "60",
            "--profile", "none", "--workflow-profile", "none", "--retries", str(budget.retries)]
    if not a.dry_run:
        cmd += ["--executor", "plant-slurm"]
if a.dry_run:
    cmd.append("--dry-run")
if a.force_all:
    cmd.append("--forceall")
allowed = {"eggnog5": ["eggnog5_annotation", "custom_orgdb", "plot_orgdb"],
           "eggnog7": ["eggnog7_annotation", "custom_orgdb", "plot_orgdb"],
           "enrichment": ["functional_enrichment", "plot_enrichment", "intersection_enrichment", "plot_intersection_enrichment"],
           "intersection-enrichment": ["intersection_enrichment", "plot_intersection_enrichment"],
           "pathway": ["pathway_data", "plot_pathways"],
           "gsea-gsva": ["gsea_gsva", "volcano_single", "pathway_volcano_panels"],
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
context = nullcontext() if a.dry_run else record_run(
    ROOT, cfg_path, cfg, selected, budget.cores, budget.total_mb / 1024,
    a.force_all, execution=budget.metadata(hosts))
with context as run_dir:
    env = os.environ.copy()
    if budget.slurm and not a.dry_run:
        plugin_path = str(ROOT / "scripts/executors")
        env["PYTHONPATH"] = os.pathsep.join(filter(None, [plugin_path, env.get("PYTHONPATH")]))
        env["PLANT_SLURM_CONTEXT"] = json.dumps({
            "hosts": hosts, "cpus": budget.cpus, "memory_mb": budget.memory_mb,
            "run_dir": str(run_dir), "memory_mode": budget.memory_mode})
    with subprocess.Popen(cmd, env=env) as process:
        # Forward a batch termination request to Snakemake so it can close the
        # project lock, then mark the run failed even if no more tasks remained.
        terminated = False

        def terminate(signum, frame):
            global terminated
            terminated = True
            process.terminate()

        if budget.slurm:
            signal.signal(signal.SIGTERM, terminate)
        status = process.wait()
        if terminated or status:
            raise SystemExit(128 + signal.SIGTERM if terminated else status)

if not a.dry_run and selected in ("all", "core") and cfg.get("final_results", True):
    make_report(run_dir)
