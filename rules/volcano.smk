# 只读取已检验的比较结果。图形、标注和拼图不参与统计模型的拟合。
import json
import volcano as vp
from gene_names import read_map

GENE_VOLCANO_TARGETS = []
PATHWAY_VOLCANO_TARGETS = []
_v_single = {}
_v_panels = {}
_v_rows = {r["contrast_id"]: r for r in CONTRAST_ROWS}
_v_ids = list(_v_rows)
_v_style = {k: (config.get("plotting") or {}).get(k) for k in ("font_family", "font_size", "dpi")}
_v_code = str(ROOT / "scripts/volcano.R")
_v_libs = [str(ROOT / "scripts" / f) for f in ("lib/volcano.R", "lib/volcano_draw.R", "plot_style.R", "lib/common.R")]

if MODE in ("all", "core", "gsea-gsva"):
    _v_opts = vp.settings(config, _v_ids)

def _v_json(plan):
    return json.dumps(plan, ensure_ascii=False, separators=(",", ":"))

def _v_add(method, src, coll, ids, targets, alpha=None):
    for cid in ids:
        job = vp.single_plan(method, src, coll, _v_rows[cid], _v_opts, alpha)
        _v_single[job["out"]] = job
        targets.extend(job["out"] + "/" + name for name in (*vp.PUBLIC_FILES, vp.CACHE))
    panel = vp.panel_plan(method, src, coll, _v_opts, ids)
    if panel["groups"]:
        _v_panels[panel["out"]] = panel
        targets.extend(panel["out"] + "/" + name for name in vp.panel_files(_v_opts, ids))

if MODE in ("core", "all"):
    _v_mapping = []
    _v_digest = ""
    if _v_opts["gene_names"]:
        _v_map = Path(project_path(_v_opts["gene_names"]))
        if not _v_map.is_file():
            config_error(f"volcano.gene_names 文件不存在 {_v_map}")
        read_map(_v_map)
        _v_digest = hashlib.sha256(_v_map.read_bytes()).hexdigest()
        _v_mapping = [str(_v_map)]

    rule gene_names:
        input:
            code=str(ROOT / "scripts/lib/gene_names.py"),
            counts=rules.expression_matrices.output.counts,
            annotation=config["reference"]["annotation"],
            mapping=_v_mapping
        output:
            "results/de/gene_names.tsv"
        params:
            python=sys.executable,
            digest=_v_digest,
            opt="--mapping" if _v_mapping else ""
        resources:
            mem_mb=node_memory(2048)
        log:
            "logs/gene_names.log"
        shell:
            """
            mkdir -p logs
            {params.python:q} {input.code:q} --counts {input.counts:q} --annotation {input.annotation:q} \
                {params.opt} {input.mapping:q} --out {output:q} > {log:q} 2>&1
            """

    _v_add("gene", "", "", _v_ids, GENE_VOLCANO_TARGETS)

if MODE == "gsea-gsva" or (MODE == "all" and config["gsea_gsva"]["enabled"]):
    for _method, _src, _coll in vp.pathway_families(config["gsea_gsva"]):
        _v_add(_method, _src, _coll, _gsea_contrasts, PATHWAY_VOLCANO_TARGETS, _alpha)

_v_shell = """
    mkdir -p "$(dirname {log:q})"
    {RUN_R} Rscript {input.code:q} --config {config[_config_path]:q} --plan {params.plan:q} > {log:q} 2>&1
"""

rule volcano_single:
    input:
        code=_v_code, libs=_v_libs,
        table=lambda w: _v_single[w.volcano_dir]["table"],
        names=lambda w: _v_single[w.volcano_dir]["names"] or []
    output:
        ["{volcano_dir}/" + f for f in (*vp.PUBLIC_FILES, vp.CACHE)]
    wildcard_constraints:
        volcano_dir=r"results/(?:de/deg|gsea_gsva/(?:gsea|gsva)/volcano/eggnog[57]/[^/]+)/[^/]+"
    params:
        settings=(ENV_STAMP, _v_style),
        plan=lambda w: _v_json(_v_single[w.volcano_dir])
    resources:
        mem_mb=node_memory(config["resources"]["r_memory_mb"])
    log:
        "logs/volcano/{volcano_dir}.log"
    shell:
        _v_shell

if "results/de/volcano_panels" in _v_panels:
    _v_gene_panels = _v_panels["results/de/volcano_panels"]
    rule gene_volcano_panels:
        input:
            code=_v_code, libs=_v_libs,
            points=list(_v_gene_panels["paths"].values())
        output:
            ["results/de/volcano_panels/" + f for f in vp.panel_files(_v_opts, _v_ids)]
        params:
            settings=(ENV_STAMP, _v_style),
            plan=lambda w: _v_json(_v_gene_panels)
        resources:
            mem_mb=node_memory(config["resources"]["r_memory_mb"])
        log:
            "logs/volcano/gene_panels.log"
        shell:
            _v_shell

if any(key.startswith("results/gsea_gsva/") for key in _v_panels):
    rule pathway_volcano_panels:
        input:
            code=_v_code, libs=_v_libs,
            points=lambda w: list(_v_panels[w.panel_dir]["paths"].values())
        output:
            ["{panel_dir}/" + f for f in vp.panel_files(_v_opts, _gsea_contrasts)]
        wildcard_constraints:
            panel_dir=r"results/gsea_gsva/(?:gsea|gsva)/volcano_panels/eggnog[57]/[^/]+"
        params:
            settings=(ENV_STAMP, _v_style),
            plan=lambda w: _v_json(_v_panels[w.panel_dir])
        resources:
            mem_mb=node_memory(config["resources"]["r_memory_mb"])
        log:
            "logs/volcano/{panel_dir}.log"
        shell:
            _v_shell
