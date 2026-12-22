"""One volcano output plan for Snakemake, delivery and offline browsing."""
import re

SAFE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
DEFAULTS = dict(labels_per_direction=4, gene_names=None, panels=True,
                panel_columns=2, panel_rows=3, groups={})
PUBLIC_FILES = ("volcano.pdf", "volcano.png", "volcano.svg", "volcano.labels.tsv", "volcano.summary.tsv")
CACHE = "volcano.points.rds"


def settings(config, ids):
    section = config.get("volcano", {})
    if not isinstance(section, dict) or set(section) - DEFAULTS.keys():
        raise ValueError("volcano 须为配置表，仅允许 " + ", ".join(DEFAULTS))
    opts = {**DEFAULTS, **section}
    for key, low, high in (("labels_per_direction", 0, 8), ("panel_columns", 1, 3), ("panel_rows", 1, 4)):
        if type(opts[key]) is not int or not low <= opts[key] <= high:
            raise ValueError(f"volcano.{key} 须为 {low} 到 {high} 的整数。")
    if type(opts["panels"]) is not bool:
        raise ValueError("volcano.panels 须为布尔值。")
    if opts["panels"] and opts["panel_columns"] * opts["panel_rows"] < 2:
        raise ValueError("volcano.panels 启用时，每页须至少容纳两幅图。")
    path = opts["gene_names"]
    if path is not None and (not isinstance(path, str) or not path.strip()):
        raise ValueError("volcano.gene_names 须为文件路径或 null。")
    if not isinstance(opts["groups"], dict):
        raise ValueError("volcano.groups 须为拼图名称到比较列表的映射。")
    for group, members in opts["groups"].items():
        if not isinstance(group, str) or not SAFE.fullmatch(group):
            raise ValueError(f"volcano.groups 组名不能包含路径、空格等字符 {group!r}。")
        if (not isinstance(members, list) or len(members) < 2 or
                any(not isinstance(cid, str) or cid not in ids for cid in members) or
                len(set(members)) != len(members)):
            raise ValueError(f"volcano.groups.{group} 需要至少两个不同的有效 contrast_id。")
    return opts


def panel_groups(opts, ids):
    if not opts["panels"]:
        return {}
    eligible = set(ids)
    groups = opts["groups"] or {"all": ids}
    selected = {name: [c for c in members if c in eligible] for name, members in groups.items()}
    return {name: members for name, members in selected.items() if len(members) >= 2}


def panel_files(opts, ids):
    size = opts["panel_rows"] * opts["panel_columns"]
    files = []
    for name, members in panel_groups(opts, ids).items():
        files.extend([f"{name}/panels.pdf", f"{name}/index.tsv"])
        pages = (len(members) + size - 1) // size
        files.extend(f"{name}/page_{n:03}.{ext}" for n in range(1, pages + 1) for ext in ("svg", "png"))
    return files


def pathway_families(gs):
    for method in ("gsea", "gsva"):
        for src in gs["annotation_sources"]:
            for coll in gs["collections"]:
                yield method, src, coll


def pathway_dir(method, src, coll, panels=False):
    kind = "volcano_panels" if panels else "volcano"
    return f"gsea_gsva/{method}/{kind}/{src}/{coll}"


def pathway_table(method, src, coll, cid):
    if method == "gsea":
        return f"gsea_gsva/gsea/{src}/{cid}/{coll}.tsv"
    return f"gsea_gsva/gsva/limma/{src}_{coll}_{cid}.tsv"


def single_plan(method, src, coll, row, opts, alpha=None):
    cid = row["contrast_id"]
    desc = f'{row["numerator"]} / {row["denominator"]}'
    if row.get("by"):
        desc += f' in {row["by"]}={row["at"]}'
        if row.get("baseline"):
            desc += f' vs the same change in {row["by"]}={row["baseline"]}'
    if method == "gene":
        folder = f"de/deg/{cid}"
        data = f"{folder}/plot_data.rds"
    else:
        folder = f"{pathway_dir(method, src, coll)}/{cid}"
        data = pathway_table(method, src, coll, cid)
    return dict(kind="single", method=method, source=src, collection=coll, contrast=cid,
                definition=desc, alpha=alpha, count=opts["labels_per_direction"],
                out=f"results/{folder}", table=f"results/{data}",
                names="results/de/gene_names.tsv" if method == "gene" else None)


def panel_plan(method, src, coll, opts, ids):
    groups = panel_groups(opts, ids)
    included = list(dict.fromkeys(cid for members in groups.values() for cid in members))
    panels = "de/volcano_panels" if method == "gene" else pathway_dir(method, src, coll, panels=True)
    single = "de/deg" if method == "gene" else pathway_dir(method, src, coll)
    return dict(kind="panels", out=f"results/{panels}", rows=opts["panel_rows"], columns=opts["panel_columns"],
                groups=groups, paths={cid: f"results/{single}/{cid}/{CACHE}" for cid in included})
