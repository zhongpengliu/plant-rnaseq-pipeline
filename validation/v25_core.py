"""Exercise run.sh --core-only with real tools and seeded synthetic paired reads.

Run .pixi/envs/workflow/bin/python validation/v25_core.py.
Use --project <new directory> to retain the project for manual inspection.
"""
import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import random
from statistics import median
import subprocess
import tempfile

import yaml

ROOT = Path(__file__).resolve().parents[1]
SAMPLES = {f"{group}_{rep}": group for group in ("control", "treated") for rep in range(1, 4)}
GENES = [f"g{i:04d}" for i in range(1500)]
CONTRAST = "treated_vs_control"


def setup(project):
    subprocess.run(["bash", ROOT / "new_project.sh", project], check=True)
    config = project / "config.yaml"
    cfg = yaml.safe_load(config.read_text())
    cfg.update(project_id="synthetic_core", library_type="FR")
    cfg["reference"].update(genome="genome.fa", annotation="genes.gff3")
    cfg["resources"].update(cores=3, total_memory_gb=16, tmp_dir="tmp", index_memory_mb=2000,
                            align_memory_mb=2000, counts_memory_mb=2048, r_memory_mb=4096,
                            sort_memory_per_thread_mb=512, fastqc_threads=1)
    cfg["differential_expression"]["primary_comparisons"] = [CONTRAST]
    # JSON is valid YAML and keeps numeric-looking strings quoted for R's yaml parser.
    config.write_text(json.dumps(cfg, indent=2) + "\n")
    (project / "samples.tsv").write_text(
        "sample_id\tread1\tread2\tcondition\tbiological_id\n" +
        "".join(f"{s}\t{s}_1.fq\t{s}_2.fq\t{g}\tid_{s}\n" for s, g in SAMPLES.items()))
    (project / "contrasts.tsv").write_text(
        "contrast_id\tfactor\tnumerator\tdenominator\n" + f"{CONTRAST}\tcondition\ttreated\tcontrol\n")

    # Non-overlapping, single-exon genes with valid coding sequences.
    rng = random.Random(25)
    codons = [a+b+c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a+b+c not in {"TAG", "TGA", "TAA"}]
    sequences = ["ATG" + "".join(rng.choices(codons, k=158)) + "TAA" for _ in GENES]
    with (project / "genome.fa").open("w") as fasta, (project / "genes.gff3").open("w") as gff:
        fasta.write(">chr1\n")
        gff.write("##gff-version 3\n")
        for i, (gene, seq) in enumerate(zip(GENES, sequences)):
            fasta.write(seq + "N"*80 + "\n")
            attrs = [("gene", f"ID=gene:{gene};gene_id={gene}"),
                     ("mRNA", f"ID=t{i};Parent=gene:{gene};gene_id={gene}"),
                     ("exon", f"Parent=t{i}"), ("CDS", f"Parent=t{i}")]
            for feature, attr in attrs:
                phase = "0" if feature == "CDS" else "."
                gff.write(f"chr1\tsim\t{feature}\t{i*560+1}\t{i*560+480}\t.\t+\t{phase}\t{attr}\n")

    # Inject reciprocal sixfold effects in 100 genes each. Gamma noise gives
    # nonzero within-condition variance, including for the 1,300 null genes.
    means = [rng.uniform(8, 24) for _ in GENES]
    reverse = str.maketrans("ACGT", "TGCA")
    totals = {}
    for s, group in SAMPLES.items():
        total = 0
        with (project / f"{s}_1.fq").open("w") as left, (project / f"{s}_2.fq").open("w") as right:
            for i, seq in enumerate(sequences):
                high = (i < 100 and group == "treated") or (100 <= i < 200 and group == "control")
                mean = means[i] * (6 if high else 1)
                shape = 1 / (0.05 + 1 / mean)
                count = max(5, round(rng.gammavariate(shape, mean / shape)))
                for _ in range(count):
                    total += 1
                    start = rng.randrange(241)
                    a, b = seq[start:start+90], seq[start+150:start+240][::-1].translate(reverse)
                    for mate, (handle, read) in enumerate(((left, a), (right, b)), 1):
                        handle.write(f"@{s}_{total}/{mate}\n{read}\n+\n{'I'*90}\n")
        totals[s] = total
    return totals


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_primary_bh(table):
    valid = sorted((r for r in table if r["pvalue"] != "NA"), key=lambda r: float(r["pvalue"]))
    adjusted = 1.0
    for rank, row in reversed(list(enumerate(valid, 1))):
        adjusted = min(adjusted, float(row["pvalue"]) * len(valid) / rank)
        assert math.isclose(adjusted, float(row["padj_primary"]), rel_tol=1e-8, abs_tol=1e-14)
        hit = adjusted < 0.05 and abs(float(row["log2FoldChange"])) >= 1
        assert row["is_DEG_primary"] == str(hit).upper()


def check_results(project, totals):
    out = project / "results"
    assert not (out / "annotations").exists()
    assert "MultiQC" in (out / "qc/multiqc/multiqc_report.html").read_text()
    assert {r["sample_id"] for r in rows(out / "de/pca_scores.tsv")} == set(SAMPLES)
    counts = rows(out / "quanti/genes.counts.tsv")
    assert len(counts) == len(GENES) and {r["gene_id"] for r in counts} == set(GENES)
    assert {r["gene_id"] for r in rows(out / "reference/protein_selection.tsv")} == set(GENES)
    for sample, expected in totals.items():
        observed = sum(int(r[sample]) for r in counts)
        assert observed == expected, (sample, observed, expected)
    table = rows(out / f"de/contrasts/{CONTRAST}.tsv")
    assert len(table) == len(GENES)
    check_primary_bh(table)
    by_gene = {r["gene_id"]: r for r in table}
    for genes, direction, sign in ((GENES[:100], "up", 1), (GENES[100:200], "down", -1)):
        lfc = median(float(by_gene[g]["log2FoldChange"]) for g in genes)
        hits = sum(by_gene[g]["regulation"] == direction for g in genes)
        print(f"{direction}: median log2FC {lfc:.2f}, {hits}/100 hits")
        assert sign * lfc > 2 and hits >= 80
    return {path: path.stat().st_mtime_ns for path in out.rglob("*")
            if path.is_file() and "provenance" not in path.relative_to(out).parts}


def check_quality(project):
    subprocess.run(["bash", ROOT / "check_quality.sh", "--strict", "--core-only", "--config", project / "config.yaml"],
                   cwd=project, check=True)
    report = json.loads((project / "results/quality/summary.json").read_text())
    assert report["scope"] == "core" and report["status"] == "PASS"
    assert report["checks"] and not report["counts"].get("FAIL", 0)


def run(project):
    totals = setup(project)
    config = project / "config.yaml"
    cmd = ["bash", ROOT / "run.sh", "--core-only", "--config", config, "--cores", "3", "--memory-gb", "16"]
    for invocation in (1, 2):
        log = project / f"run-{invocation}.log"
        print(f"Running core analysis, see {log}", flush=True)
        with log.open("w") as stream:
            result = subprocess.run(cmd, cwd=project, stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(log.read_text()[-5000:])
        manifests = sorted((project / "results/provenance").glob("*/manifest.json"))
        assert len(manifests) == invocation
        record = json.loads(manifests[-1].read_text())
        assert record["mode"] == "core" and record["status"] == "success" and record["finished"]
        for key, path in {"config": config, "samples": project / "samples.tsv",
                          "contrasts": project / "contrasts.tsv", "pixi.lock": ROOT / "pixi.lock"}.items():
            assert record["sha256"][key] == sha256(path.read_bytes()).hexdigest(), key
        if invocation == 1:
            before = check_results(project, totals)
        else:
            assert "Nothing to be done" in log.read_text()
            assert before == check_results(project, totals)
    check_quality(project)
    print("[PASS] Core from synthetic FASTQ through MultiQC, counts, DESeq2, PCA, provenance, no-op and QC")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, help="Create and keep a new project at this path")
    args = parser.parse_args()
    if args.project:
        run(args.project.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="rnaseq-core-") as work:
            run(Path(work) / "project")
