#!/usr/bin/env python3
"""Technical roadmap for the current plant-rnaseq-pipeline release (EN / ZH).

Writes docs/assets/plant_rnaseq_workflow_{en,zh}.{svg,png}.
Requires: cairosvg, pillow, and the fonts DejaVu Sans, DejaVu Sans Mono, Noto Sans CJK SC
(override font files with ROADMAP_FONT_EN / ROADMAP_FONT_ZH / ROADMAP_FONT_MONO).
Usage: python build_rnaseq_roadmap.py [OUTPUT_DIR]
"""
from __future__ import annotations

import os
import io
import sys
from pathlib import Path

import cairosvg
from PIL import Image, ImageFont

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent

# ----------------------------------------------------------------- geometry
W = 1600
PAD = 40
COL_GAP = 58
COL_W = (W - 2 * PAD - 2 * COL_GAP) / 3
HEAD_H = 36
INNER = 14          # panel inner padding
BOX_GAP = 18        # vertical gap between step boxes (holds an arrow)
ROW_GAP = 64        # vertical gap between panel rows (holds arrows + labels)

INK = "#1B1F23"
MUTED = "#454C54"
SOFT = "#6B737C"
ARROW = "#3E464F"
CANVAS = "#FFFFFF"

STAGES = {
    0: {"stroke": "#46525E", "fill": "#F1F3F5"},
    1: {"stroke": "#1F4E79", "fill": "#EAF2F9"},
    2: {"stroke": "#11666A", "fill": "#E5F3F2"},
    3: {"stroke": "#3E6B2A", "fill": "#EDF5E7"},
    4: {"stroke": "#5B3A7A", "fill": "#F3ECF8"},
    5: {"stroke": "#8A4D12", "fill": "#FAF2E6"},
}

FONT_FILES = {
    "en": {"reg": os.environ.get("ROADMAP_FONT_EN", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"), "idx": 0,
           "bold_scale": 1.06},
    "zh": {"reg": os.environ.get("ROADMAP_FONT_ZH", "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"), "idx": 2, "bold_scale": 1.0},
}
MONO_FILE = os.environ.get("ROADMAP_FONT_MONO", "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf")
FAMILY = {
    "en": "'DejaVu Sans', 'Noto Sans CJK SC', sans-serif",
    "zh": "'Noto Sans CJK SC', 'DejaVu Sans', sans-serif",
}
MONO = "'DejaVu Sans Mono', monospace"

_font_cache: dict = {}


def measure(s: str, size: float, lang: str, bold=False, mono=False) -> float:
    key = (lang, size, mono)
    if key not in _font_cache:
        path = MONO_FILE if mono else FONT_FILES[lang]["reg"]
        if not os.path.exists(path):
            # Font file not found: fall back to a rough width estimate (layout check only).
            return sum(size * (1.0 if ord(c) > 0x2E80 else 0.58) for c in s)
        if mono:
            _font_cache[key] = ImageFont.truetype(MONO_FILE, int(round(size * 10)))
        else:
            f = FONT_FILES[lang]
            _font_cache[key] = ImageFont.truetype(f["reg"], int(round(size * 10)), index=f["idx"])
    w = _font_cache[key].getlength(s) / 10.0
    if bold and not mono:
        w *= FONT_FILES[lang]["bold_scale"]
    return w


def esc(t: str) -> str:
    return t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


class Canvas:
    def __init__(self, lang: str):
        self.lang = lang
        self.parts: list[str] = []
        self.overflow: list[str] = []

    def text(self, x, y, s, size, anchor="middle", weight=400, fill=INK, mono=False, italic=False,
             max_w=None):
        fam = MONO if mono else FAMILY[self.lang]
        if max_w is not None:
            w = measure(s, size, self.lang, bold=weight >= 600, mono=mono)
            if w > max_w + 0.5:
                self.overflow.append(f"{s!r}: {w:.1f} > {max_w:.1f}")
        st = f"font-family:{fam};font-size:{size}px;font-weight:{weight};fill:{fill};"
        if italic:
            st += "font-style:italic;"
        self.parts.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" style="{st}">{esc(s)}</text>')

    def rect(self, x, y, w, h, fill, stroke, sw=1.2, r=8, dash=None, opacity=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        o = f' fill-opacity="{opacity}"' if opacity is not None else ""
        self.parts.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{r}" ry="{r}" '
                          f'fill="{fill}"{o} stroke="{stroke}" stroke-width="{sw}"{d}/>')

    def path(self, d, stroke=ARROW, sw=1.6, marker=True, dash=None):
        m = ' marker-end="url(#arrow)"' if marker else ""
        da = f' stroke-dasharray="{dash}"' if dash else ""
        self.parts.append(f'<path d="{d}" fill="none" stroke="{stroke}" stroke-width="{sw}"{da}{m}/>')

    def raw(self, s):
        self.parts.append(s)


# ----------------------------------------------------------------- content
VERSION = (Path(__file__).resolve().parents[2] / "VERSION").read_text().strip()
T = {
    "en": {
        "title": f"plant-rnaseq-pipeline v{VERSION} · technical roadmap",
        "subtitle": "Independent source tree in each project  ·  One reference in config.yaml  ·  Local execution or Slurm across one or more nodes",
        "s0": "Stage 0 · Inputs & validation",
        "inputs": [
            ("Paired-end RNA-seq", ["FASTQ (R1 / R2)"], False),
            ("Reference genome", ["FASTA + GTF / GFF3"], False),
            ("Study design", ["samples.tsv · contrasts.tsv"], False),
            ("Trait matrix", ["numeric phenotypes", "optional · WGCNA only"], True),
        ],
        "env_title": "Initialize, install and validate",
        "env_lines": ["Verify R1/R2, biological units, design rank and contrasts",
                      "Set the CPU and memory budget per node before submission"],
        "env_chips": ["new_project.sh", "install_envs.sh", "metadata.sh --discover", "run.sh --dry-run"],
        "s1": "Stage 1 · QC, alignment & quantification",
        "s1_items": [
            ("Read QC & trimming", ["fastp · FastQC · MultiQC"], []),
            ("Splice-aware alignment", ["HISAT2 → sorted BAM (samtools, BAI / CSI)"], []),
            ("Gene quantification", ["featureCounts · strand-aware", "unstranded / FR / RF"], []),
            ("Expression matrices & sample QC", ["raw counts · CPM · TPM · VST", "PCA · sample distances and correlations"], []),
        ],
        "s2": "Stage 2 · Differential expression & intersections",
        "s2_items": [
            ("DESeq2 model", ["Additive or two-factor interaction design",
                                "Independent or paired biological units"], []),
            ("Prespecified contrasts", ["Within-group effects and differences in changes",
                                          "Wald tests · optional joint BH adjustment"], []),
            ("DEG tables and plots", ["Defaults  ·  padj < 0.05 and |log2FC| ≥ 1", "DEG lists · labelled volcano panels · heatmaps"], []),
            ("Optional set comparisons", ["Venn (2–4 sets) · UpSet (2–9 sets)"], ["--venn-only"]),
        ],
        "s3": "Stage 3 · Functional annotation & enrichment",
        "s3_items": [
            ("Longest-CDS proteome", ["One representative protein per coding gene"], []),
            ("Optional functional annotation", ["Off by default · eggNOG 5, 7 or both separately"], ["--eggnog5-only", "--eggnog7-only"]),
            ("Custom OrgDb per source", ["GO · KEGG · COG mappings"], ["--orgdb-only"]),
            ("ORA · GSEA · GSVA", ["GO / KEGG over-representation + intersections",
                                  "Wald statistic for GSEA · expression for GSVA",
                                  "Labelled NES and GSVA score volcano panels"],
             ["--enrichment-only", "--intersection-enrichment-only", "--gsea-gsva-only"]),
        ],
        "s4": "Stage 4 · Optional co-expression analysis",
        "s4_items": [
            ("WGCNA in one or multiple blocks", ["independent count filter → VST",
                                            "Signed by default · automatic or fixed power"], ["--wgcna-only"]),
            ("Module–trait association", ["eigengene Pearson r · BH-adjusted", "gene significance (GS) · kME"], []),
            ("Hub genes & Cytoscape export", ["hubs annotated with eggNOG (Stage 3)"],
             ["--wgcna-hub-only", "--wgcna-export-only"]),
            ("Concentric-ring network figures", ["publication layout from export tables"], ["--wgcna-figures-only"]),
        ],
        "s5": "Stage 5 · Optional pathway visualization",
        "trackA": "A · Pathview with KEGG maps or cache",
        "trackB": "B · Offline rendering from pathway tables",
        "a_items": [
            ("Pathview KEGG mapping", ["signed log2FC on KO nodes", "KGML / map cache reused offline"], []),
            ("Paper-style pathway heatmaps", ["VST row z-scores of pathway genes"], ["--pathway-only"]),
            ("Outputs", ["results/pathways/<source>/<contrast>/"], []),
        ],
        "b_items": [
            ("Publication pathway schematics", ["Curated KEGG maps · PDF / SVG / PNG"], []),
            ("Enzyme colouring by log2FC", ["__COLORBAR__"], ["--pathway-pub-only"]),
            ("Outputs", ["results/pathways_pub/"], []),
        ],
        "cb_low": "down", "cb_high": "up", "cb_grey": "not detected / not DE",
        "ab_label": "gene_ko.tsv · pathway_genes.tsv",
        "lab_01": "FASTQ · reference · tables",
        "lab_03": "genome + annotation",
        "lab_12": "counts",
        "lab_23": "DEGs · Wald",
        "lab_14": "raw counts + traits",
        "lab_25": "log2FC",
        "lab_35": "KO / KEGG mapping",
        "delivery": [
            ("Run record", "results/provenance/ · inputs, parameters and status"),
            ("Quality checks", "check_quality.sh · then run.sh --report-only"),
            ("Offline report", "final_results/report.html · selected tables and plots"),
        ],
        "legend_solid": "data flow",
        "legend_dash": "optional input",
        "legend_chip": "run.sh module option · requires the specified upstream inputs",
    },
    "zh": {
        "title": f"plant-rnaseq-pipeline v{VERSION} · 技术路线图",
        "subtitle": "每个项目独立保存 pipeline/ 源码  ·  在 config.yaml 指定一套参考  ·  支持本地运行与 Slurm 单节点或多节点并行",
        "s0": "阶段 0 · 输入与自检",
        "inputs": [
            ("双端 RNA-seq 数据", ["FASTQ（R1 / R2）"], False),
            ("参考基因组", ["FASTA + GTF / GFF3"], False),
            ("样本表与比较表", ["samples.tsv · contrasts.tsv"], False),
            ("性状矩阵", ["数值型表型", "可选 · 仅用于 WGCNA"], True),
        ],
        "env_title": "初始化项目、安装环境并预检",
        "env_lines": ["检查双端配对、生物学重复、模型秩和比较方向",
                      "提交前确认每个节点的 CPU 和内存预算"],
        "env_chips": ["new_project.sh", "install_envs.sh", "metadata.sh --discover", "run.sh --dry-run"],
        "s1": "阶段 1 · 质控、比对与定量",
        "s1_items": [
            ("读段质控与清洗", ["fastp · FastQC · MultiQC"], []),
            ("剪接感知比对", ["HISAT2 → 排序 BAM（samtools，BAI / CSI）"], []),
            ("基因定量", ["featureCounts · 可配链特异性", "unstranded / FR / RF"], []),
            ("表达矩阵与样本质控", ["原始 counts · CPM · TPM · VST", "PCA · 样本距离与相关性"], []),
        ],
        "s2": "阶段 2 · 差异表达与交集",
        "s2_items": [
            ("DESeq2 建模", ["加性设计或双因素交互设计", "支持独立取样和明确个体编号的配对设计"], []),
            ("预先定义比较", ["材料内变化，或材料间变化量之差", "Wald 检验 · 可选跨比较联合 BH 校正"], []),
            ("差异基因判定与作图", ["默认 padj < 0.05 且 |log2FC| ≥ 1", "差异表 · 自动标注的火山图与多组拼图 · 热图"], []),
            ("可选的多组交集", ["Venn（2–4 组）· UpSet（2–9 组）"], ["--venn-only"]),
        ],
        "s3": "阶段 3 · 功能注释与富集",
        "s3_items": [
            ("最长 CDS 蛋白集", ["每个编码基因保留一条代表蛋白"], []),
            ("按需选择功能注释", ["默认跳过 · 可选 eggNOG 5、7 或两版分别计算"], ["--eggnog5-only", "--eggnog7-only"]),
            ("分版本自建 OrgDb", ["GO · KEGG · COG 映射"], ["--orgdb-only"]),
            ("ORA · GSEA · GSVA", ["GO / KEGG 过代表富集 + 交集富集",
                                  "GSEA 使用 Wald 统计量 · GSVA 使用表达量",
                                  "NES 与评分差火山图 · 自动标注和多组拼图"],
             ["--enrichment-only", "--intersection-enrichment-only", "--gsea-gsva-only"]),
        ],
        "s4": "阶段 4 · 可选共表达网络分析",
        "s4_items": [
            ("单块或分块 WGCNA 建网", ["独立 counts 过滤 → VST", "默认 signed 网络 · 可自动或手动选择软阈值"], ["--wgcna-only"]),
            ("模块–性状关联", ["特征基因 Pearson r · BH 校正", "基因显著性（GS）· kME"], []),
            ("枢纽基因与 Cytoscape 导出", ["枢纽基因使用 eggNOG 注释（阶段 3）"],
             ["--wgcna-hub-only", "--wgcna-export-only"]),
            ("同心环发表级网络图", ["基于导出表绘制，不重跑建网"], ["--wgcna-figures-only"]),
        ],
        "s5": "阶段 5 · 可选通路可视化",
        "trackA": "A · Pathview 在线取图或读取已有缓存",
        "trackB": "B · 由通路数据表离线绘图",
        "a_items": [
            ("Pathview KEGG 通路映射", ["KO 节点按带符号 log2FC 着色", "KGML / 底图缓存可离线复用"], []),
            ("论文风格通路热图", ["通路基因 VST 行 Z 分数"], ["--pathway-only"]),
            ("输出", ["results/pathways/<来源>/<比较>/"], []),
        ],
        "b_items": [
            ("发表级通路矢量示意图", ["精选 KEGG 通路 · PDF / SVG / PNG"], []),
            ("酶色块按 log2FC 着色", ["__COLORBAR__"], ["--pathway-pub-only"]),
            ("输出", ["results/pathways_pub/"], []),
        ],
        "cb_low": "下调", "cb_high": "上调", "cb_grey": "未检出 / 非显著",
        "ab_label": "gene_ko.tsv · pathway_genes.tsv",
        "lab_01": "FASTQ · 参考 · 样本表",
        "lab_03": "基因组 + 注释",
        "lab_12": "counts",
        "lab_23": "差异集 · Wald",
        "lab_14": "原始 counts + 性状",
        "lab_25": "log2FC",
        "lab_35": "KO / KEGG 映射",
        "delivery": [
            ("运行记录", "results/provenance/ · 输入、参数与运行状态"),
            ("核验并刷新报告", "先运行 check_quality.sh，再用 run.sh --report-only 更新"),
            ("离线报告", "final_results/report.html · 汇总本次选定的表格与图片"),
        ],
        "legend_solid": "数据流",
        "legend_dash": "可选输入",
        "legend_chip": "run.sh 局部运行选项 · 请先核对该模块需要的上游文件",
    },
}

TITLE_S, LINE_S, CHIP_S = 14.5, 11.8, 10.6
TITLE_LH, LINE_LH = 19, 16
CHIP_H, CHIP_GAP = 19, 6


def chip_rows(chips, max_w, lang):
    rows, cur, cur_w = [], [], 0.0
    for c in chips:
        w = measure(c, CHIP_S, lang, mono=True) + 14
        if cur and cur_w + CHIP_GAP + w > max_w:
            rows.append(cur)
            cur, cur_w = [], 0.0
        cur.append((c, w))
        cur_w += (CHIP_GAP if len(cur) > 1 else 0) + w
    if cur:
        rows.append(cur)
    return rows


def box_natural_h(item, width, lang):
    title, lines, chips = item
    h = 12 + TITLE_LH + LINE_LH * len(lines)
    if "__COLORBAR__" in lines:
        h += 14
    if chips:
        rows = chip_rows(chips, width - 24, lang)
        h += 8 + len(rows) * CHIP_H + (len(rows) - 1) * 5
    return h + 10


def draw_box(cv, x, y, w, h, item, stage, t):
    title, lines, chips = item
    col = STAGES[stage]["stroke"]
    cv.rect(x, y, w, h, "white", col, sw=1.15, r=7)
    lang = cv.lang
    content = TITLE_LH + LINE_LH * len(lines) + (14 if "__COLORBAR__" in lines else 0)
    rows = chip_rows(chips, w - 24, lang) if chips else []
    if rows:
        content += 8 + len(rows) * CHIP_H + (len(rows) - 1) * 5
    yy = y + (h - content) / 2
    cv.text(x + w / 2, yy + 14.5, title, TITLE_S, weight=650, max_w=w - 20)
    yy += TITLE_LH
    for ln in lines:
        if ln == "__COLORBAR__":
            draw_colorbar(cv, x + w / 2, yy + 2, t)
            yy += LINE_LH + 14
            continue
        cv.text(x + w / 2, yy + 12, ln, LINE_S, fill=MUTED, max_w=w - 20)
        yy += LINE_LH
    if rows:
        yy += 8
        for row in rows:
            total = sum(cw for _, cw in row) + CHIP_GAP * (len(row) - 1)
            cx = x + (w - total) / 2
            for c, cw in row:
                cv.rect(cx, yy, cw, CHIP_H, STAGES[stage]["fill"], col, sw=0.9, r=9.5)
                cv.text(cx + cw / 2, yy + 13.4, c, CHIP_S, mono=True, fill=col, weight=600)
                cx += cw + CHIP_GAP
            yy += CHIP_H + 5


def draw_colorbar(cv, cx, y, t):
    bw, bh = 150, 12
    gx = cx - (bw + 18 + 18 + 150) / 2
    cv.raw(f'<rect x="{gx:.1f}" y="{y:.1f}" width="{bw}" height="{bh}" rx="2" fill="url(#rdbu)" '
           f'stroke="#9AA1A8" stroke-width="0.6"/>')
    cv.text(gx, y + bh + 13, t["cb_low"], 10.5, anchor="start", fill=SOFT)
    cv.text(gx + bw, y + bh + 13, t["cb_high"], 10.5, anchor="end", fill=SOFT)
    cv.text(gx + bw / 2, y + bh + 13, "0", 10.5, fill=SOFT)
    bx = gx + bw + 18
    cv.rect(bx, y - 1, 18, bh + 2, "#F2F2F2", "#8C8C8C", sw=1.0, r=2, dash="3 2")
    cv.text(bx + 24, y + bh - 1.5, t["cb_grey"], 10.5, anchor="start", fill=SOFT)


def panel(cv, x, y, w, h, title, stage):
    s = STAGES[stage]
    cv.rect(x, y, w, h, s["fill"], s["stroke"], sw=1.3, r=10)
    # header bar with rounded top only
    r = 10
    cv.raw(f'<path d="M{x:.1f},{y + HEAD_H:.1f} L{x:.1f},{y + r:.1f} Q{x:.1f},{y:.1f} {x + r:.1f},{y:.1f} '
           f'L{x + w - r:.1f},{y:.1f} Q{x + w:.1f},{y:.1f} {x + w:.1f},{y + r:.1f} L{x + w:.1f},{y + HEAD_H:.1f} Z" '
           f'fill="{s["stroke"]}" stroke="{s["stroke"]}" stroke-width="1.3"/>')
    cv.text(x + w / 2, y + 23.5, title, 15, weight=650, fill="white", max_w=w - 24)


def stack(cv, x, top, w, bottom, items, stage, t):
    nat = [box_natural_h(it, w, cv.lang) for it in items]
    avail = bottom - top - BOX_GAP * (len(items) - 1)
    extra = max(0.0, (avail - sum(nat)) / len(items))
    if sum(nat) > avail + 0.5:
        cv.overflow.append(f"stack overflow stage {stage}: need {sum(nat):.0f} > {avail:.0f}")
    y = top
    for i, (it, h) in enumerate(zip(items, nat)):
        hh = h + extra
        draw_box(cv, x, y, w, hh, it, stage, t)
        y += hh
        if i < len(items) - 1:
            cv.path(f"M{x + w / 2:.1f},{y + 2:.1f} L{x + w / 2:.1f},{y + BOX_GAP - 3:.1f}",
                    stroke=STAGES[stage]["stroke"], sw=1.3)
            y += BOX_GAP


def stack_need(items, w, lang):
    return sum(box_natural_h(it, w, lang) for it in items) + BOX_GAP * (len(items) - 1)


def label(cv, x, y, s, anchor="start", bg=CANVAS):
    w = measure(s, 11, cv.lang)
    if anchor == "middle":
        x0 = x - w / 2
    elif anchor == "end":
        x0 = x - w
    else:
        x0 = x
    cv.rect(x0 - 4, y - 11.5, w + 8, 16, bg, bg, sw=0, r=3)
    cv.text(x, y, s, 11, anchor=anchor, fill=SOFT, italic=(cv.lang == "en"))


def build(lang: str):
    t = T[lang]
    cv = Canvas(lang)
    xs = [PAD + i * (COL_W + COL_GAP) for i in range(3)]
    bw = COL_W - 2 * INNER

    # ---- title
    y0 = 30
    cv.text(PAD, y0 + 14, t["title"], 22, anchor="start", weight=700)
    cv.text(PAD, y0 + 38, t["subtitle"], 12.5, anchor="start", fill=SOFT, max_w=W - 2 * PAD)

    # ---- stage 0
    s0_y = y0 + 62
    s0_h = 168
    s0_w = W - 2 * PAD
    panel(cv, PAD, s0_y, s0_w, s0_h, t["s0"], 0)
    in_top = s0_y + HEAD_H + 16
    in_h = s0_h - HEAD_H - 30
    env_w = 600
    in_area = s0_w - 2 * INNER - env_w - 34
    n_in = len(t["inputs"])
    in_gap = 14
    in_w = (in_area - in_gap * (n_in - 1)) / n_in
    in_centers = []
    for i, (title, lines, dashed) in enumerate(t["inputs"]):
        ix = PAD + INNER + i * (in_w + in_gap)
        cv.rect(ix, in_top, in_w, in_h, "white", STAGES[0]["stroke"], sw=1.15, r=7,
                dash="5 3.5" if dashed else None)
        content = TITLE_LH + LINE_LH * len(lines)
        yy = in_top + (in_h - content) / 2
        cv.text(ix + in_w / 2, yy + 14.5, title, TITLE_S, weight=650, max_w=in_w - 16)
        for j, ln in enumerate(lines):
            cv.text(ix + in_w / 2, yy + TITLE_LH + 12 + j * LINE_LH, ln, LINE_S, fill=MUTED, max_w=in_w - 16)
        in_centers.append(ix + in_w / 2)
    # env card
    ex = PAD + s0_w - INNER - env_w
    divider_x = ex - 17
    cv.raw(f'<line x1="{divider_x:.1f}" y1="{in_top:.1f}" x2="{divider_x:.1f}" y2="{in_top + in_h:.1f}" '
           f'stroke="#B8C0C8" stroke-width="1" stroke-dasharray="2 3"/>')
    cv.rect(ex, in_top, env_w, in_h, "white", STAGES[0]["stroke"], sw=1.15, r=7)
    rows = chip_rows(t["env_chips"], env_w - 24, lang)
    content = TITLE_LH + LINE_LH * len(t["env_lines"]) + 8 + len(rows) * CHIP_H + (len(rows) - 1) * 5
    yy = in_top + (in_h - content) / 2
    cv.text(ex + env_w / 2, yy + 14.5, t["env_title"], TITLE_S, weight=650)
    yy += TITLE_LH
    for ln in t["env_lines"]:
        cv.text(ex + env_w / 2, yy + 12, ln, LINE_S, fill=MUTED, max_w=env_w - 20)
        yy += LINE_LH
    yy += 8
    for row in rows:
        total = sum(cw for _, cw in row) + CHIP_GAP * (len(row) - 1)
        cx = ex + (env_w - total) / 2
        for c, cw in row:
            cv.rect(cx, yy, cw, CHIP_H, STAGES[0]["fill"], STAGES[0]["stroke"], sw=0.9, r=9.5)
            cv.text(cx + cw / 2, yy + 13.4, c, CHIP_S, mono=True, fill=STAGES[0]["stroke"], weight=600)
            cx += cw + CHIP_GAP
        yy += CHIP_H + 5

    # ---- row B (stages 1-3)
    rb_y = s0_y + s0_h + ROW_GAP
    need_b = max(stack_need(t[k], bw, lang) for k in ("s1_items", "s2_items", "s3_items"))
    rb_h = HEAD_H + INNER + need_b + INNER + 6
    for i, (sk, ik) in enumerate((("s1", "s1_items"), ("s2", "s2_items"), ("s3", "s3_items"))):
        panel(cv, xs[i], rb_y, COL_W, rb_h, t[sk], i + 1)
        stack(cv, xs[i] + INNER, rb_y + HEAD_H + INNER, bw, rb_y + rb_h - INNER, t[ik], i + 1, t)

    # ---- row C (stage 4 + stage 5)
    rc_y = rb_y + rb_h + ROW_GAP
    s5_x = xs[1]
    s5_w = W - PAD - s5_x
    track_gap = 128
    track_w = (s5_w - 2 * INNER - track_gap) / 2
    tbw = track_w - 2 * 12
    SUB_H = 28
    need_4 = stack_need(t["s4_items"], bw, lang)
    need_5 = SUB_H + 10 + max(stack_need(t["a_items"], tbw, lang), stack_need(t["b_items"], tbw, lang)) + 12
    inner_c = max(need_4, need_5 + 12)
    rc_h = HEAD_H + INNER + inner_c + INNER + 6
    panel(cv, xs[0], rc_y, COL_W, rc_h, t["s4"], 4)
    stack(cv, xs[0] + INNER, rc_y + HEAD_H + INNER, bw, rc_y + rc_h - INNER, t["s4_items"], 4, t)

    panel(cv, s5_x, rc_y, s5_w, rc_h, t["s5"], 5)
    tr_top = rc_y + HEAD_H + INNER
    tr_bot = rc_y + rc_h - INNER
    tracks = [(t["trackA"], t["a_items"], "#FFFDF9", None), (t["trackB"], t["b_items"], "#FFFDF9", None)]
    tcx = []
    for k, (tname, items, fill, _) in enumerate(tracks):
        tx = s5_x + INNER + k * (track_w + track_gap)
        cv.rect(tx, tr_top, track_w, tr_bot - tr_top, fill, "#C9A27A", sw=1.0, r=8, dash="4 3")
        # sub-header pill
        pw = measure(tname, 12.5, lang, bold=True) + 26
        cv.rect(tx + (track_w - pw) / 2, tr_top + 8, pw, 22, STAGES[5]["stroke"], STAGES[5]["stroke"], sw=0, r=11,
                opacity=0.12)
        cv.text(tx + track_w / 2, tr_top + 23.5, tname, 12.5, weight=650, fill=STAGES[5]["stroke"])
        stack(cv, tx + 12, tr_top + 8 + SUB_H + 10, tbw, tr_bot - 12, items, 5, t)
        tcx.append((tx, tx + track_w))
    # A -> B arrow
    ay = tr_top + (tr_bot - tr_top) / 2 + 14
    ax1, ax2 = tcx[0][1] + 3, tcx[1][0] - 4
    cv.path(f"M{ax1:.1f},{ay:.1f} L{ax2:.1f},{ay:.1f}", stroke=STAGES[5]["stroke"], sw=1.6)

    # A->B label: vertically stacked above arrow, inside the gap -> put rotated? keep short label above.
    lab = t["ab_label"]
    # place label above the arrow, centred on the gap, in two short lines
    parts = lab.split(" · ")
    for j, p in enumerate(parts):
        cv.text((ax1 + ax2) / 2, ay - 10 - (len(parts) - 1 - j) * 13, p, 10, mono=True, fill=STAGES[5]["stroke"],
                max_w=ax2 - ax1 - 4)

    # ---- inter-stage arrows
    s0_bot = s0_y + s0_h
    c1 = xs[0] + COL_W / 2
    c2 = xs[1] + COL_W / 2
    c3 = xs[2] + COL_W / 2
    # 0 -> 1
    cv.path(f"M{c1:.1f},{s0_bot + 2:.1f} L{c1:.1f},{rb_y - 4:.1f}")
    label(cv, c1 + 10, s0_bot + ROW_GAP / 2 + 4, t["lab_01"])
    # 0 -> 3 (reference -> proteome)
    cv.path(f"M{c3:.1f},{s0_bot + 2:.1f} L{c3:.1f},{rb_y - 4:.1f}")
    label(cv, c3 + 10, s0_bot + ROW_GAP / 2 + 4, t["lab_03"])
    # 1 -> 2, 2 -> 3
    hy = rb_y + HEAD_H + 0.42 * (rb_h - HEAD_H)
    for (xa, xb, key) in ((xs[0] + COL_W, xs[1], "lab_12"), (xs[1] + COL_W, xs[2], "lab_23")):
        cv.path(f"M{xa + 2:.1f},{hy:.1f} L{xb - 4:.1f},{hy:.1f}", sw=1.8)
        s = t[key]
        words = s.split(" · ")
        for j, wd in enumerate(words):
            cv.text((xa + xb) / 2, hy - 9 - (len(words) - 1 - j) * 13, wd, 10.5, fill=SOFT,
                    italic=(lang == "en"), max_w=COL_GAP + 30)
    rb_bot = rb_y + rb_h
    # 1 -> 4
    cv.path(f"M{c1:.1f},{rb_bot + 2:.1f} L{c1:.1f},{rc_y - 4:.1f}")
    label(cv, c1 + 10, rb_bot + ROW_GAP / 2 + 4, t["lab_14"])
    # 2 -> 5 (log2FC) and 3 -> 5 (KO)
    cv.path(f"M{c2:.1f},{rb_bot + 2:.1f} L{c2:.1f},{rc_y - 4:.1f}")
    label(cv, c2 + 10, rb_bot + ROW_GAP / 2 + 4, t["lab_25"])
    cv.path(f"M{c3:.1f},{rb_bot + 2:.1f} L{c3:.1f},{rc_y - 4:.1f}")
    label(cv, c3 + 10, rb_bot + ROW_GAP / 2 + 4, t["lab_35"])

    # ---- project outputs from a successful core or full analysis
    out_y = rc_y + rc_h + 22
    cv.rect(PAD, out_y, W - 2 * PAD, 70, "#F2F6F6", STAGES[2]["stroke"], r=10)
    for i, (title, line) in enumerate(t["delivery"]):
        cx = xs[i] + COL_W / 2
        if i:
            x = xs[i] - COL_GAP / 2
            cv.path(f"M{x:.1f},{out_y + 14:.1f} v42", stroke="#B7CCCA", sw=1, marker=False)
        cv.text(cx, out_y + 29, title, 15, weight=650, fill=STAGES[2]["stroke"], max_w=COL_W)
        cv.text(cx, out_y + 50, line, 12.5, fill=MUTED, max_w=COL_W)
    # ---- legend
    ly = out_y + 70 + 34
    lx = PAD
    cv.path(f"M{lx:.1f},{ly - 4:.1f} L{lx + 30:.1f},{ly - 4:.1f}")
    cv.text(lx + 40, ly, t["legend_solid"], 11.5, anchor="start", fill=MUTED)
    lx += 40 + measure(t["legend_solid"], 11.5, lang) + 30
    cv.rect(lx, ly - 13, 30, 16, "white", STAGES[0]["stroke"], sw=1.1, r=4, dash="5 3.5")
    cv.text(lx + 40, ly, t["legend_dash"], 11.5, anchor="start", fill=MUTED)
    lx += 40 + measure(t["legend_dash"], 11.5, lang) + 30
    cw = measure("--mode", CHIP_S, lang, mono=True) + 14
    cv.rect(lx, ly - 14, cw, CHIP_H, "#F1F3F5", ARROW, sw=0.9, r=9.5)
    cv.text(lx + cw / 2, ly - 0.6, "--mode", CHIP_S, mono=True, fill=ARROW, weight=600)
    cv.text(lx + cw + 10, ly, t["legend_chip"], 11.5, anchor="start", fill=MUTED)
    H = ly + 26

    defs = (
        '<defs>'
        '<marker id="arrow" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" '
        'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="context-stroke"/></marker>'
        '<linearGradient id="rdbu" x1="0" x2="1" y1="0" y2="0">'
        '<stop offset="0" stop-color="#2166AC"/><stop offset="0.25" stop-color="#92C5DE"/>'
        '<stop offset="0.5" stop-color="#F7F7F7"/><stop offset="0.75" stop-color="#F4A582"/>'
        '<stop offset="1" stop-color="#B2182B"/></linearGradient>'
        '</defs>'
    )
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H:.0f}" viewBox="0 0 {W} {H:.0f}">'
           f'{defs}<rect x="0" y="0" width="{W}" height="{H:.0f}" fill="{CANVAS}"/>' + "".join(cv.parts) + "</svg>")
    # cairo does not support context-stroke: use a fixed dark arrowhead
    svg = svg.replace('fill="context-stroke"', f'fill="{ARROW}"')
    return svg, cv.overflow, H


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ok = True
    for lang in ("en", "zh"):
        svg, overflow, H = build(lang)
        if overflow:
            ok = False
            print(f"[{lang}] OVERFLOW:")
            for o in overflow:
                print("   ", o)
        svg_path = OUT / f"plant_rnaseq_workflow_{lang}.svg"
        svg_path.write_text(svg, encoding="utf-8")
        scale = 3.0  # 1600 px * 3 = 4800 px wide (~300 dpi at 16 in)
        png_bytes = cairosvg.svg2png(bytestring=svg.encode("utf-8"), scale=scale, background_color="white")
        im = Image.open(io.BytesIO(png_bytes)).convert("RGB")
        png_path = OUT / f"plant_rnaseq_workflow_{lang}.png"
        im.save(png_path, dpi=(300, 300), optimize=True)
        print(f"[{lang}] {svg_path.name} + {png_path.name}  size={im.size}  H={H:.0f}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
