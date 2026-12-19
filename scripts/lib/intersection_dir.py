"""交集富集输出目录中由流程管理的文件名单，供 run.sh 启动检查使用。

统计文件与 rules/common.smk 的 ENRICHMENT_TABLES 一致，图片与 ENRICHMENT_PLOTS 一致。
已完成的结果再运行由 Snakemake 判定为无需重跑；不完整结果或 --force-all 时由本规则覆盖这些文件。
若目录中出现名单以外的文件，或输出路径是符号链接/非目录，则停止，以免覆盖无关内容。
"""
from pathlib import Path

ANALYSES = ("GO_BP", "GO_CC", "GO_MF", "KEGG")
MODES = ("all", "up", "down")

MANAGED_FILES = frozenset(
    ["summary.tsv", "background.DE.tsv"]
    + [f"background.{name}.tsv" for name in ANALYSES]
    + [f"{mode}/genes.tsv" for mode in MODES]
    + [f"{mode}/{analysis}/{name}.tsv" for mode in MODES for analysis in ANALYSES
       for name in ("all", "significant", "foreground")]
    + [f"{mode}/{analysis}/{kind}.{extension}" for mode in MODES for analysis in ANALYSES
       for kind in ("dotplot", "barplot") for extension in ("pdf", "svg", "png")]
)


def unexpected_entries(directory):
    root = Path(directory)
    if not root.exists():
        return []
    unexpected = []
    for path in root.rglob("*"):
        rel = path.relative_to(root).as_posix()
        if path.is_symlink():
            unexpected.append(rel)
        elif path.is_dir():
            continue
        elif rel not in MANAGED_FILES or not path.is_file() or path.stat().st_nlink > 1:
            unexpected.append(rel)
    return sorted(unexpected)


def check_intersection_output(directory):
    """返回错误说明；路径可用时返回 None。"""
    path = Path(directory)
    if path.is_symlink():
        return f"交集输出路径是符号链接，拒绝写入以免覆盖链接目标：{path}"
    if not path.exists():
        return None
    if not path.is_dir():
        return f"交集输出路径已存在且不是目录：{path}"
    unexpected = unexpected_entries(path)
    if unexpected:
        shown = ", ".join(unexpected[:8])
        extra = "" if len(unexpected) <= 8 else f" 等 {len(unexpected)} 个"
        return (f"交集输出目录含有非本规则管理的文件，已停止以免覆盖：{path}（{shown}{extra}）。"
                "请移走这些文件后再运行。")
    return None
