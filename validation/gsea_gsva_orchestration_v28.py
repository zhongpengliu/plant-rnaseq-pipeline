"""Synthetic full DESeq2 -> GSEA/GSVA regression, no network or external database."""
import csv
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import yaml
from volcano_checks import check_panels, check_single

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from lib.quality import check_volcano_family


def rows(path):
    with path.open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def verify(project):
    cfg = yaml.safe_load((ROOT / "config/config.example.yaml").read_text())
    cfg["annotation_mode"] = "both"  # Exercise both reference annotation branches.
    cfg["plotting"]["dpi"] = 120
    cfg.update(library_type="unstranded", samples="experiment samples.tsv", contrasts="design.tsv")
    cfg["differential_expression"].update(design="~ batch + condition")
    ids = ["treated-vs-control", "reverse"]
    cfg["gsea_gsva"].update(comparisons=ids, annotation_sources=["eggnog5"],
                            collections=["KEGG"], min_size=10, max_size=100, alpha=0.1, seed=99)
    for module in ("enrichment", "pathway_visualization", "venn", "wgcna"):
        cfg[module]["enabled"] = False
    config = project / "config.yaml"
    config.write_text(json.dumps(cfg) + "\n")
    samples = [f"S{i+1}" for i in range(8)]
    with (project / cfg["samples"]).open("w") as out:
        print("sample_id\tread1\tread2\tcondition\tbatch", file=out)
        for i, sample in enumerate(samples):
            group = "treated" if i >= 4 else "control"
            print(sample, sample+"_1.fq", sample+"_2.fq", group, f"B{i%2}", sep="\t", file=out)
    (project / cfg["contrasts"]).write_text(
        "contrast_id\tfactor\tnumerator\tdenominator\n"
        "treated-vs-control\tcondition\ttreated\tcontrol\n"
        "reverse\tcondition\tcontrol\ttreated\n")
    rng = random.Random(19)
    org = project / "results/annotations/eggnog5/orgdb"
    org.mkdir(parents=True)
    with (project / "counts.tsv").open("w") as out, (org / "kegg_pathways.tsv").open("w") as kegg:
        print("gene_id", *samples, sep="\t", file=out)
        print("GID\tPathway\tPathway_Name", file=kegg)
        for i in range(400):
            gene = f"{i:04d}"
            mean = rng.randint(25, 500)
            values = [int(rng.gammavariate(12, mean/12) * (4 if i < 40 and j >= 4 else 1))
                      for j in range(len(samples))]
            print(gene, *values, sep="\t", file=out)
            print(gene, f"ko{i//20:05d}", f"set {i//20}", sep="\t", file=kegg)
    cmd = ["bash", str(ROOT / "run.sh"), "--config", str(config), "--gsea-gsva-only", "--cores", "1"]

    def run(command):
        result = subprocess.run(command, cwd=project, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if result.returncode != 0:
            log = project / "logs/gsea_gsva.log"
            plots = [p.read_text()[-1000:] for p in (project / "logs/volcano").rglob("*.log")]
            raise RuntimeError(result.stdout + (log.read_text() if log.exists() else "") + "".join(plots[-5:]))
        return result.stdout

    run(["bash", str(ROOT / "scripts/pixi_run.sh"), os.environ.get("PIXI_BIN", "pixi"),
         str(ROOT / "pixi.toml"), "r", "Rscript", str(ROOT / "scripts/run_deseq2.R"),
         "--config", str(config), "--samples", cfg["samples"], "--contrasts", cfg["contrasts"],
         "--counts", "counts.tsv", "--outdir", "results/de"])
    run(cmd)
    result = project / "results/gsea_gsva"
    for name in ("gsea/summary.tsv", "gsva/limma_summary.tsv"):
        summary = rows(result / name)
        assert [r["contrast"] for r in summary] == ids
        assert all(float(r["alpha"]) == 0.1 for r in summary)
    assert [r["sample_id"] for r in rows(result / "gsva/sample_annotation.tsv")] == samples
    params = yaml.safe_load((result / "parameters.yaml").read_text())
    assert params["seed"] == 99 and params["collections"] == ["KEGG"] and params["contrasts"] == ids
    report = (result / "README.md").read_text()
    assert "~batch+condition" in report.replace(" ", "")
    assert "treated (n=4) / control (n=4)" in report and "LL_" not in report
    scores = result / "gsva/scores/eggnog5_KEGG.tsv"
    assert len(rows(scores)) == 20
    gsea = result / f"gsea/eggnog5/{ids[0]}/KEGG.tsv"
    assert len(rows(gsea)) == 20
    assert float(next(r for r in rows(gsea) if r["pathway"] == "ko00000")["NES"]) > 0
    results = [{r["pathway"]: float(r["logFC"]) for r in rows(result / f"gsva/limma/eggnog5_KEGG_{c}.tsv")}
               for c in ids]
    assert results[0]["ko00000"] > 0
    assert all(abs(v + results[1][k]) < 1e-8 for k, v in results[0].items())
    assert "rule gsea_gsva:" not in run(cmd + ["--dry-run"])
    def check_volcanoes(src, coll, chosen, limit):
        for method in ("gsea", "gsva"):
            check_volcano_family(result.parent, cfg, ids, cfg["volcano"], method, src, coll)
            sets = []
            for cid in ids:
                source = (result / f"gsea/{src}/{cid}/{coll}.tsv" if method == "gsea" else
                          result / f"gsva/limma/{src}_{coll}_{cid}.tsv")
                dest = result / method / "volcano" / src / coll / cid
                tags = check_single(dest, rows(source), method, .1, limit)
                sets.append({tag["id"]: tag for tag in tags})
            if coll == "KEGG" and limit >= 2:
                assert sets[0]["ko00000"]["direction"] == "up"
                assert sets[1]["ko00000"]["direction"] == "down"
                assert sets[1]["ko00000"]["name"] == "set 0"
            panels = result / method / "volcano_panels" / src / coll
            panel = "all" if chosen == ids else "ordered"
            index = check_panels(panels / panel, chosen)
            assert all(r["annotation_source"] == src and r["collection"] == coll for r in index)
    check_volcanoes("eggnog5", "KEGG", ids, 4)
    original = {p: (p.stat().st_mtime_ns, p.read_bytes()) for p in (gsea, scores, result/"gsea/summary.tsv")}
    # Regenerating a missing plot must not alter the ranked sets, scores or other test results.
    missing = result / f"gsea/volcano/eggnog5/KEGG/{ids[0]}/volcano.svg"
    missing.unlink()
    rerun = run(cmd)
    assert missing.exists() and "rule volcano_single:" in rerun and "rule gsea_gsva:" not in rerun
    cfg["volcano"]["groups"] = {"ordered": list(reversed(ids))}
    config.write_text(json.dumps(cfg) + "\n")
    rerun = run(cmd)
    assert "rule pathway_volcano_panels:" in rerun and "rule volcano_single:" not in rerun
    assert "rule gsea_gsva:" not in rerun
    check_volcanoes("eggnog5", "KEGG", ids[::-1], 4)
    cfg["volcano"]["labels_per_direction"] = 0
    config.write_text(json.dumps(cfg) + "\n")
    rerun = run(cmd)
    assert "rule volcano_single:" in rerun and "rule gsea_gsva:" not in rerun
    check_volcanoes("eggnog5", "KEGG", ids[::-1], 0)
    assert all((p.stat().st_mtime_ns, p.read_bytes()) == saved for p, saved in original.items())
    cfg["volcano"]["labels_per_direction"] = 4
    (org / "gene2go.tsv").write_text("GID\tGO\tEVIDENCE\n")
    cfg["gsea_gsva"]["collections"].append("GO_BP")
    config.write_text(json.dumps(cfg) + "\n")
    assert "rule gsea_gsva:" in run(cmd + ["--dry-run"])
    cfg["gsea_gsva"]["collections"] = ["KEGG"]
    config.write_text(json.dumps(cfg) + "\n")
    old = gsea.read_bytes(), scores.read_bytes()
    scores.unlink()
    assert "rule gsea_gsva:" in run(cmd + ["--dry-run"])
    run(cmd)
    assert old == (gsea.read_bytes(), scores.read_bytes())
    # One real GO collection plus an empty collection, split by annotation source.
    gene2go = "GID\tGO\tEVIDENCE\n" + "".join(
        f"{i:04d}\t{go}\tIEA\n" for start, go in [(0,"GO:0008152"),(200,"GO:0009987")]
        for i in range(start, start+40))
    for src in ("eggnog5", "eggnog7"):
        folder = result.parent / f"annotations/{src}/orgdb"
        folder.mkdir(parents=True,exist_ok=True)
        (folder / "gene2go.tsv").write_text(gene2go)
    cfg["gsea_gsva"].update(annotation_sources=["eggnog5", "eggnog7"], collections=["GO_BP", "GO_CC"])
    config.write_text(json.dumps(cfg) + "\n")
    run(cmd)
    for src in cfg["gsea_gsva"]["annotation_sources"]:
        for coll in cfg["gsea_gsva"]["collections"]:
            check_volcanoes(src, coll, ids[::-1], 4)
            tested = rows(result/f"gsea/{src}/{ids[0]}/{coll}.tsv")
            assert len(tested) == (2 if coll == "GO_BP" else 0)
            assert all(row["term_name"] != row["pathway"] for row in tested)
    assert "Nothing to be done" in run(cmd + ["--dry-run"])
    print("PASS v28 DESeq2 -> KEGG and GO, 2 sources, 2 contrasts, GSEA/GSVA labels, panels and resumption")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        verify(Path(tmp))
