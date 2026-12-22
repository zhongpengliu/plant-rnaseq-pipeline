"""Build a portable, offline result selection. Never follow a result-directory symlink."""
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
from html import escape
import json
import os
from pathlib import Path
import re
import shutil
from string import Template
import tempfile
from urllib.parse import quote

from . import volcano as vp
from .annotation_plan import configure
from .provenance import resolve, input_changes


LABELS = {"01_QC":"质量控制", "02_Expression":"表达量矩阵", "03_Sample_relationship":"样本关系",
          "04_DEG":"差异表达", "05_Annotation":"功能注释", "06_Venn_UpSet":"基因集合交集",
          "07_GO_KEGG":"功能富集", "08_GSEA_GSVA":"基因集分析", "09_Pathways":"通路图",
          "10_WGCNA":"共表达网络", "11_Hub_genes":"候选基因", "12_Statistics":"分析统计"}
SAFE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
FORMATS = (".tsv", ".png", ".pdf", ".svg", ".annotations")
MANIFEST = "manifest.json"


def digest(file):
    with file.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def write_table(path, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def link(rel, label):
    return f'<a href="{quote(str(rel))}">{escape(str(label))}</a>'


def sample_summary(root, rows):
    counts = records(root/"quanti/featureCounts.txt.summary")
    assigned = {}
    for field in counts[0] if counts else []:
        if field == "Status":
            continue
        values = {r["Status"]:int(r[field]) for r in counts}
        total = sum(values.values())
        if total:
            assigned[Path(field).name.removesuffix(".bam")] = values["Assigned"]/total

    def rate(x):
        return "—" if x is None else f"{x:.2%}"

    data = []
    for row in rows:
        name = row["sample_id"]
        fastp = json.loads((root/f"qc/fastp/{name}.fastp.json").read_text()).get("summary", {})
        raw = fastp.get("before_filtering",{}).get("total_reads")
        clean = fastp.get("after_filtering",{})
        log = (root/f"aligned/{name}.hisat2.log").read_text()
        found = re.search(r"(\d+(?:\.\d+)?)% overall alignment rate",log)
        data.append(dict(sample_id=name, condition=row["condition"], raw_pairs=raw//2 if raw else "—",
                         retention=rate(clean["total_reads"]/raw if raw and "total_reads" in clean else None),
                         q30=rate(clean.get("q30_rate")), alignment=rate(float(found[1])/100 if found else None),
                         assigned=rate(assigned.get(name))))
    return data


def catalog(stage, root, cfg, tests, core):
    """Select currently requested comparisons and versions, never glob historical analyses."""
    def take(rel, destination, required=True):
        src = root / rel
        if not src.is_file() and not required:
            return
        if src.resolve() != src or not src.is_relative_to(root) or ".." in src.parts:
            raise ValueError(f"不能导出链接或跨目录文件 {src}")
        if not src.is_file() or not src.stat().st_size:
            raise ValueError(f"缺少分析产物 {src}")
        target = stage/destination
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src,target)

    def tree(rel, destination, skip=()):
        folder = root / rel
        if folder.resolve() != folder or ".." in folder.parts or not folder.is_relative_to(root):
            raise ValueError(f"汇总目录无效 {folder}")
        for file in sorted(folder.rglob("*")):
            leaf = file.relative_to(folder)
            if leaf.parts[0] not in skip and file.suffix in FORMATS and file.is_file() and file.stat().st_size:
                take(file.relative_to(root), Path(destination)/leaf)

    take("qc/multiqc/multiqc_report.html","01_QC/multiqc_report.html")
    take("quanti/featureCounts.txt.summary","01_QC/featureCounts.txt.summary")
    for name in ("genes.counts","genes.tpm","genes.cpm","genes.tmm.cpm","genes.tmm.logcpm"):
        take(f"quanti/{name}.tsv",f"02_Expression/{name}.tsv")
    take("de/normalized_counts.tsv","02_Expression/normalized_counts.tsv")
    for name in ("pca_scores","sample_correlations"):
        take(f"de/{name}.tsv",f"03_Sample_relationship/{name}.tsv")
    for name in ("pca","sample_distances","sample_correlations"):
        for ext in ("png","pdf","svg"):
            take(f"de/{name}.{ext}",f"03_Sample_relationship/{name}.{ext}")
    ids = [r["contrast_id"] for r in tests]
    opts = vp.settings(cfg, ids)
    for name in ("size_factors","gene_filter","design_matrix","contrast_weights","gene_names"):
        take(f"de/{name}.tsv",f"12_Statistics/{name}.tsv")
    summaries = []
    for row in tests:
        name = row["contrast_id"]
        dest = f"04_DEG/{name}"
        take(f"de/contrasts/{name}.tsv",f"{dest}/tested_genes.tsv")
        for filename in ("all.tsv","up.tsv","down.tsv","summary.tsv","heatmap.zscore.tsv",
                         *vp.PUBLIC_FILES,"heatmap.pdf","heatmap.png","heatmap.svg"):
            take(f"de/deg/{name}/{filename}",f"{dest}/{filename}")
        summary, = records(stage/dest/"summary.tsv")
        if summary["contrast_id"] != name:
            raise ValueError(f"差异统计名称不符 {name}")
        summaries.append({**row, **summary})
    for rel in vp.panel_files(opts, ids):
        take("de/volcano_panels/"+rel, "04_DEG/_panels/"+rel)
    write_table(stage/"12_Statistics/contrasts.tsv",summaries)
    if core:
        return summaries, []
    active = configure(cfg,"all")
    for src in active:
        take(f"annotations/{src}/genes.emapper.annotations", f"05_Annotation/{src}/genes.emapper.annotations")
        tree(f"annotations/{src}/orgdb", f"05_Annotation/{src}/orgdb", ("R_Library",))
    venn = cfg.get("venn",{})
    if venn.get("enabled"):
        for group in venn["plots"]:
            tree(f"venn/{group}",f"06_Venn_UpSet/{group}")
    ora = cfg.get("enrichment",{})
    for src in ora.get("annotation_sources",[]) if active else []:
        if ora.get("enabled"):
            for group in ora.get("intersections",{}):
                tree(f"enrichment/{src}/intersections/{group}",f"07_GO_KEGG/{src}/intersections/{group}")
        for test in ora.get("comparisons",[]):
            if ora.get("enabled"):
                tree(f"enrichment/{src}/{test}",f"07_GO_KEGG/{src}/{test}")
            if cfg.get("pathway_visualization",{}).get("enabled"):
                tree(f"pathways/{src}/{test}",f"09_Pathways/{src}/{test}")
    gs = cfg.get("gsea_gsva",{})
    if gs.get("enabled"):
        for rel in ("gsea/summary.tsv","gsva/limma_summary.tsv","gsva/sample_annotation.tsv","parameters.yaml"):
            take("gsea_gsva/"+rel, "08_GSEA_GSVA/"+rel)

        def export(folder, rel):
            take(folder+"/"+rel, "08_GSEA_GSVA/"+folder.removeprefix("gsea_gsva/")+"/"+rel)

        for method, source, collection in vp.pathway_families(gs):
            for cid in gs["comparisons"]:
                for name in vp.PUBLIC_FILES:
                    export(vp.pathway_dir(method, source, collection), cid+"/"+name)
            for rel in vp.panel_files(opts, gs["comparisons"]):
                export(vp.pathway_dir(method, source, collection, panels=True), rel)
        for source in gs["annotation_sources"]:
            for collection in gs["collections"]:
                key = f"{source}_{collection}"
                files = [f"gsva/scores/{key}.tsv",f"gsva/heatmaps/{key}.pdf",f"gsva/heatmaps/{key}.png"]
                for test in gs["comparisons"]:
                    files.extend([f"gsea/{source}/{test}/{collection}.tsv",
                                  f"gsea/{source}/{test}/{collection}_plots.pdf",f"gsva/limma/{key}_{test}.tsv"])
                for rel in files:
                    take("gsea_gsva/"+rel, "08_GSEA_GSVA/"+rel)
    wg = cfg.get("wgcna",{})
    if wg.get("enabled"):
        tree("wgcna","10_WGCNA", ("TOM","hub","cytoscape","cytoscape_figures","genes.vst.tsv"))
        cyto = wg.get("cytoscape",{})
        for group in cyto.get("modules",[]):
            tree(f"wgcna/cytoscape/{group}", f"10_WGCNA/cytoscape/{group}")
            if cyto.get("plot_networks",True):
                tree(f"wgcna/cytoscape_figures/{group}",f"10_WGCNA/cytoscape_figures/{group}")
        if wg.get("hub",{}).get("enabled",False):
            tree("wgcna/hub","11_Hub_genes")
    return summaries, active


def volcano_options(stage, summaries, cfg):
    """Only look inside the newly staged selection. One image loads at a time."""
    ids = [row["contrast_id"] for row in summaries]
    opts = vp.settings(cfg, ids)
    options = []

    def section(label, dest, panels, comparisons):
        options.append(f'<optgroup label="{escape(label)}">')
        for cid in comparisons:
            path = f"{dest}/{cid}/volcano"
            options.append(f'<option value="{quote(path)}">{escape(label+" · "+cid)}</option>')
        for rel in vp.panel_files(opts, comparisons):
            if rel.endswith(".png"):
                group, name = rel[:-4].split("/")
                title = f"{label} · 拼图 {group} · 第 {int(name[5:])} 页"
                options.append(f'<option data-panel="1" value="{quote(panels+"/"+rel[:-4])}">{escape(title)}</option>')
        options.append("</optgroup>")

    section("DESeq2", "04_DEG", "04_DEG/_panels", ids)
    if (stage/"08_GSEA_GSVA").is_dir():
        gs = cfg["gsea_gsva"]
        for method, source, collection in vp.pathway_families(gs):
            base = f"08_GSEA_GSVA/{method}/"
            suffix = f"/{source}/{collection}"
            section(f"{method.upper()} · {source} · {collection}", base+"volcano"+suffix,
                    base+"volcano_panels"+suffix, gs["comparisons"])
    return "".join(options)


def render(stage, cfg, data, summaries, manifest, active, qc, run_id):
    directory = []
    glossary = []
    for part, caption in LABELS.items():
        folder = stage/part
        if not folder.is_dir():
            continue
        glossary.append(f"{part}  {caption}")
        items = [link(p.relative_to(stage),p.relative_to(folder)) for p in sorted(folder.rglob("*")) if p.is_file()]
        directory.append(f"<details><summary>{part[:2]}　{caption}　({len(items)})</summary><ul>" +
                         "".join(f"<li>{item}</li>" for item in items) + "</ul></details>")
    (stage/"README.txt").write_text("植物 RNA-seq v28\n请用浏览器打开 report.html，移动时保留整个目录。\n\n" +
        "\n".join(glossary) + "\n\n" +
        "tested_genes.tsv 保留预过滤后的基因，包括校正 P 值缺失的行。all.tsv 仅含本比较的差异基因。\n"
        "up 和 down 依据比较方向与所选 log2FC 列划分。交互效应为两个变化量之差。\n"
        "火山图按单项比较标注显著结果。volcano.labels.tsv 保留 ID 和全名，拼图的 index.tsv 记录页码、位置及坐标范围。\n"
        "热图使用 log2(DESeq2 标准化计数 + 1) 后按基因进行 z 标准化，不对重复取平均。\n"
        "— 表示无可用数据。质量核验见项目 results/quality。样本标识和 MultiQC 可能包含私有信息。\n"
        "此目录由流程管理，请将个人笔记及修改后的图表另存。\n")
    sample_rows = "".join("<tr>"+"".join(f"<td>{escape(str(v))}</td>" for v in row.values())+"</tr>" for row in data)
    figures = []
    for name, title in (("pca","主成分分析"),("sample_correlations","样本间 Pearson 相关系数")):
        src = "03_Sample_relationship/"+name
        figures.append(f'<figure><a href="{src}.pdf"><img src="{src}.png" alt="{title}"></a>'
                       f'<figcaption>{title} · PDF</figcaption></figure>')
    comparison_rows = []
    peak = max(1, max(int(r["up"])+int(r["down"]) for r in summaries))
    for row in summaries:
        name = row["contrast_id"]
        up, down = int(row["up"]), int(row["down"])
        files = "".join(link(f"04_DEG/{name}/{f}",text) for f,text in (
             ("volcano.png","火山图"),("volcano.labels.tsv","标注"),("heatmap.png","热图"),("all.tsv","差异表"),
             ("up.tsv","正向"),("down.tsv","负向"),("tested_genes.tsv","全部")))
        desc = row.get("definition") or row["numerator"]+" / "+row["denominator"]
        bar = (f'<div class="bar"><i class="up" style="width:{up/peak*100:.3f}%"></i>'
               f'<i class="down" style="width:{down/peak*100:.3f}%"></i></div>')
        comparison_rows.append(f'<tr><td><b>{escape(name)}</b><br><small>{escape(desc)}</small></td>'
                               f'<td>{int(row["tested"])}</td><td class="hot">{up}</td><td class="cool">{down}</td>'
                               f'<td>{bar}</td><td>{files}</td></tr>')
    with (stage/"02_Expression/genes.counts.tsv").open("rb") as f:
        n_genes = sum(1 for _ in f)-1
    de = cfg["differential_expression"]
    template = Template(Path(__file__).with_name("report.html").read_text())
    values = dict(project=cfg.get("project_id") or "RNA-seq", scope="核心流程" if manifest["mode"]=="core" else "配置选定的流程",
                  ns=len(data), ng=len({r["condition"] for r in data}), genes=f"{n_genes:,}", nt=len(summaries),
                  genome=Path(cfg["reference"]["genome"]).name, release=cfg["reference"].get("release") or "未填写",
                  strand=cfg["library_type"], quality=qc, design=de["design"],
                  pairing="嵌套配对因子 "+de["paired_within"] if de.get("paired_within") else "",
                  alpha=de.get("alpha",.05), cutoff=de.get("min_abs_log2fc",1),
                  lfc="使用收缩后的效应量。" if de.get("lfc_source")=="shrunk" else "使用原始效应量。",
                  sources="、".join(active) or "未运行", date=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
                  run_id=run_id)
    html = template.substitute(**{k:escape(str(v)) for k,v in values.items()},
                                volcano_options=volcano_options(stage, summaries, cfg),
                                sample_rows=sample_rows, figures="".join(figures),
                                files="".join(directory), contrast_rows="".join(comparison_rows))
    (stage/"report.html").write_text(html,encoding="utf-8")


def inventory(directory):
    hashes = {}
    for f in directory.rglob("*"):
        if f.is_symlink() or not (f.is_file() or f.is_dir()):
            raise ValueError(f"汇总目录含链接或非常规文件 {f}")
        if f.is_file() and f != directory / MANIFEST:
            hashes[str(f.relative_to(directory))] = digest(f)
    return hashes


def validate_replaceable(out):
    if out.is_symlink() or out.exists() and not out.is_dir():
        raise ValueError(f"不能覆盖链接或其他文件 {out}")
    if not out.exists() or not any(out.iterdir()):
        return
    marker = out/MANIFEST
    if marker.is_symlink() or not marker.is_file():
        raise ValueError(f"请先移走自行创建的 {out} 目录。")
    old = json.loads(marker.read_text())
    if old.get("generator") != "plant-rnaseq-v28":
        raise ValueError(f"无法确认 {out} 的来源。")
    files = old["files"]
    for name, digest_now in inventory(out).items():
        if files.get(name) != digest_now:
            raise ValueError(f"已保留用户增加或改动的文件 {out/name}，请先另存。")
    for directory in (p for p in out.rglob("*") if p.is_dir()):
        if str(directory.relative_to(out)) not in old["directories"]:
            raise ValueError(f"已保留用户创建的目录 {directory}，请先另存。")


def publish(cfg_path, cfg, run_dir=None):
    # Serialize all refreshes even when run IDs differ.
    # An exclusive flock can require a writable file descriptor on NFS.
    parent = cfg_path.parent / "results/provenance"
    if not parent.is_dir() or parent.resolve() != parent:
        raise ValueError("找不到本项目的运行记录，请先完成核心或完整流程。")
    fd = os.open(parent / ".report.lock", os.O_RDWR | os.O_CREAT | os.O_NOFOLLOW, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        _publish(cfg_path, cfg, run_dir)
    finally:
        os.close(fd)


def _publish(cfg_path, cfg, run_dir):
    project = cfg_path.parent
    root = project / "results"
    if root.is_symlink() or not root.is_dir():
        raise ValueError("缺少本项目的 results 目录。")
    if run_dir is None:
        paths = sorted((root/"provenance").glob("*/manifest.json"), reverse=True)
        if not paths:
            raise ValueError("没有可汇总的执行记录。请先完成核心或完整流程。")
        run_dir = paths[0].parent
    record = json.loads((run_dir/MANIFEST).read_text())
    if record["mode"] not in ("core","all") or record["status"] != "success" or record["version"]!="28":
        raise ValueError("最近一次执行须为成功的 v28 核心或完整流程。请先续跑以确认所有产物来自当前配置。")
    core = record["mode"]=="core"
    hashes = record["sha256"]
    paths = {"samples":resolve(project,cfg["samples"]), "contrasts":resolve(project,cfg["contrasts"]),
             "config":cfg_path, "pixi.lock":Path(__file__).resolve().parents[2]/"pixi.lock"}
    if "traits" in hashes and not core:
        paths["traits"] = resolve(project,cfg["wgcna"]["traits"])
    for key,p in paths.items():
        if digest(p)!=hashes[key]:
            raise ValueError(f"{key} 与上次运行不一致，请先重新运行分析。")
    changed = input_changes(project, cfg, record)
    if changed:
        raise ValueError("参考、名称表或读段文件与运行记录不符，请核实后续跑。变化的输入 " + ", ".join(changed[:8]))
    for key, column in (("samples","sample_id"), ("contrasts","contrast_id")):
        labels = [r[column] for r in records(paths[key])]
        if not labels or len(labels)!=len(set(labels)) or not all(SAFE.fullmatch(s) for s in labels):
            raise ValueError(f"{column} 为空、重复或含不兼容字符。")
    data = sample_summary(root,records(paths["samples"]))
    tests = records(paths["contrasts"])
    out = project / "final_results"
    # Stage the entire new selection on the same volume. Only previously
    # generated files with matching hashes can be replaced on a later run.
    with tempfile.TemporaryDirectory(dir=project,prefix=".final-results-") as folder:
        stage = Path(folder)/"current"
        stage.mkdir()
        summaries, active = catalog(stage,root,cfg,tests,core)
        write_table(stage/"12_Statistics/samples.tsv",data)
        qc = "尚未核验本次结果，建议运行 check_quality.sh。"
        summary = root/"quality/summary.json"
        if summary.is_file() and summary.resolve()==summary:
            checked = json.loads(summary.read_text())
            if (checked.get("checked_utc","") >= record["finished"] and checked.get("scope")==record["mode"]
                    and all(checked.get("sha256",{}).get(k)==hashes[k] for k in paths)):
                qc = "本次质量核验 " + checked["status"]
                if (summary.parent/"quality.tsv").is_file() and not (summary.parent/"quality.tsv").is_symlink():
                    shutil.copyfile(summary.parent/"quality.tsv",stage/"01_QC/quality.tsv")
        render(stage,cfg,data,summaries,record,active,qc,run_dir.name)
        info = dict(generator="plant-rnaseq-v28", run_id=run_dir.name, scope=record["mode"],
                    sha256=hashes, files=inventory(stage),
                    directories=sorted(str(d.relative_to(stage)) for d in stage.rglob("*") if d.is_dir()))
        (stage/MANIFEST).write_text(json.dumps(info,ensure_ascii=False,indent=2)+"\n")
        validate_replaceable(out)
        backup = Path(folder)/"previous"
        if out.exists():
            out.rename(backup)
        try:
            stage.rename(out)
        except BaseException:
            if backup.exists():
                backup.rename(out)
            raise
    print(f"最终结果 {out/'report.html'}")
