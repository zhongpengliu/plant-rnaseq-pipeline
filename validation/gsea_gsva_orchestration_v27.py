"""Synthetic full DESeq2 -> GSEA/GSVA regression, no network or external database."""
import csv
import os
from pathlib import Path
import random
import subprocess
import tempfile

import yaml

ROOT = Path(__file__).resolve().parents[1]


def rows(path):
    with path.open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def verify(project):
    cfg = yaml.safe_load((ROOT / "config/config.example.yaml").read_text())
    cfg["annotation_mode"] = "both"  # Exercise both reference annotation branches.
    cfg.update(library_type="unstranded", samples="experiment samples.tsv", contrasts="design.tsv")
    cfg["differential_expression"].update(design="~ batch + condition")
    ids = ["treated-vs-control", "reverse"]
    cfg["gsea_gsva"].update(comparisons=ids, annotation_sources=["eggnog5"],
                            collections=["KEGG"], min_size=10, max_size=100, alpha=0.1, seed=99)
    for module in ("enrichment", "pathway_visualization", "venn", "wgcna"):
        cfg[module]["enabled"] = False
    config = project / "config.yaml"
    config.write_text(yaml.safe_dump(cfg))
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
            raise RuntimeError(result.stdout + (log.read_text() if log.exists() else ""))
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
    (org / "gene2go.tsv").write_text("GID\tGO\tEVIDENCE\n")
    cfg["gsea_gsva"]["collections"].append("GO_BP")
    config.write_text(yaml.safe_dump(cfg))
    assert "rule gsea_gsva:" in run(cmd + ["--dry-run"])
    cfg["gsea_gsva"]["collections"] = ["KEGG"]
    config.write_text(yaml.safe_dump(cfg))
    old = gsea.read_bytes(), scores.read_bytes()
    scores.unlink()
    assert "rule gsea_gsva:" in run(cmd + ["--dry-run"])
    run(cmd)
    assert old == (gsea.read_bytes(), scores.read_bytes())
    print("PASS v27 DESeq2 -> 20 KEGG sets x 2 contrasts, GSVA/limma, tracked collections, resumption and seeded replay")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        verify(Path(tmp))
