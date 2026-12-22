#!/usr/bin/env bash
# Real upstream regression. Needs the installed workflow, tools and r Pixi environments only.
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
source "$SCRIPT_DIR/scripts/lib/pixi.sh"
find_pixi
cd "$SCRIPT_DIR"
bash scripts/pixi_run.sh "$PIXI" "$PIXI_MANIFEST" workflow python - "$PIXI" <<'PY'
import csv
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

import yaml

root = Path.cwd()
pixi = sys.argv[1]
samples = ["S1", "S2", "S3", "S4"]


def setup(project):
    subprocess.run(["bash", "new_project.sh", project], check=True)
    shutil.copyfile(root / "config/contrasts.example.tsv", project / "contrasts.tsv")
    config = project / "config.yaml"
    cfg = yaml.safe_load(config.read_text())
    cfg.update(project_id="synthetic", library_type="FR", bam_index_format="csi")
    cfg["fastp"]["detect_adapter_for_pe"] = False
    cfg["reference"].update(genome="genome.fa", annotation="genes.gff3")
    cfg["resources"].update(cores=2, total_memory_gb=8, tmp_dir="tmp", index_memory_mb=2000,
                            align_memory_mb=2000, counts_memory_mb=2048, sort_memory_per_thread_mb=512)
    config.write_text(yaml.safe_dump(cfg))
    rng = random.Random(42)
    dna = "".join(rng.choices("ACGT", k=6000))
    codons = [dna[i:i+3] for i in range(103, 5497, 3)]
    orf = "ATG" + "".join("GTC" if c in {"TAA", "TGA", "TAG"} else c for c in codons) + "TAA"
    dna = dna[:100] + orf + dna[5500:]
    (project / "genome.fa").write_text(">chr1\n" + dna + "\n")
    features = [("gene", "ID=gene:g1;gene_id=g1"),
                ("mRNA", "ID=transcript:t1;Parent=gene:g1;gene_id=g1"),
                ("exon", "Parent=transcript:t1"), ("CDS", "Parent=transcript:t1")]
    (project / "genes.gff3").write_text("##gff-version 3\n" + "".join(
        f"chr1\tsim\t{kind}\t101\t5500\t.\t+\t{'0' if kind == 'CDS' else '.'}\t{attrs}\n"
        for kind, attrs in features))
    # The single gene is on the + strand. 800 pairs support FR and 200 support RF.
    with (project / "samples.tsv").open("w") as metadata:
        metadata.write("sample_id\tread1\tread2\tcondition\n")
        for sample, group in zip(samples, ["control", "control", "treated", "treated"]):
            metadata.write(f"{sample}\t{sample}.left.fq\t{sample}.right.fq\t{group}\n")
            with (project / f"{sample}.left.fq").open("w") as r1, (project / f"{sample}.right.fq").open("w") as r2:
                for i in range(200, 1200):
                    a = dna[i:i+100]
                    b = dna[i+150:i+250][::-1].translate(str.maketrans("ACGT", "TGCA"))
                    if i >= 1000:
                        a, b = b, a
                    for mate, (handle, seq) in enumerate(((r1, a), (r2, b)), 1):
                        handle.write(f"@{sample}_{i}/{mate}\n{seq}\n+\n{'I'*100}\n")


def run(project):
    shutil.copyfile(root / "config/contrasts.example.tsv", project / "contrasts.tsv")
    config = project / "config.yaml"
    targets = ["results/quanti/genes.counts.tsv"] + [f"results/aligned/{s}.bam.csi" for s in samples]
    result = subprocess.run(["snakemake", *targets, "--snakefile", root / "Snakefile",
                             "--configfile", config, "--directory", project, "--cores", "2",
                             "--resources", "mem_mb=8192", "--rerun-incomplete", "--show-failed-logs",
                             "--config", f"_config_path={config}", f"_pixi={pixi}",
                             f"_pixi_manifest={root / 'pixi.toml'}", "_memory_budget_mb=8192", "_mode=all"],
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        raise RuntimeError(result.stdout)
    print("Executed:", [line for line in result.stdout.splitlines() if line.startswith("localrule ")])
    with (project / targets[0]).open() as f:
        row, = csv.DictReader(f, delimiter="\t")
    assert row["gene_id"] == "g1", row
    for sample in samples:
        log = (project / f"logs/{sample}.fastp.log").read_text()
        assert "--detect_adapter_for_pe" not in log and "--adapter_sequence auto" in log
    reference = project / "results/reference"
    for name in ["selected_transcripts.tsv", "protein_selection.tsv"]:
        with (reference / name).open() as f:
            record, = csv.DictReader(f, delimiter="\t")
        assert (record["gene_id"], record["transcript_id"]) == ("g1", "transcript:t1"), record
    for name in ["genes.longest_cds.fa", "genes.longest_cds.pep.fa"]:
        assert (reference / name).read_text().splitlines()[0] == ">g1"
    return [int(row[sample]) for sample in samples]


def timestamps(project):
    outputs = ["qc/raw/{}_1.raw_fastqc.zip", "clean/{}_1.fastp.fq.gz", "aligned/{}.bam"]
    return {sample: [(project / "results" / name.format(sample)).stat().st_mtime_ns for name in outputs]
            for sample in samples}


with tempfile.TemporaryDirectory(prefix="rnaseq-v27-") as directory:
    project, fresh = Path(directory) / "project", Path(directory) / "fresh"
    setup(project)
    original = run(project)
    before = timestamps(project)
    sheet = project / "samples.tsv"
    sheet.write_text(sheet.read_text().replace("S1.left.fq\tS1.right.fq", "S1.right.fq\tS1.left.fq"))
    incremental = run(project)
    swapped = timestamps(project)
    assert all(a != b for a, b in zip(before["S1"], swapped["S1"])), (before, swapped)
    for sample in samples[1:]:
        assert before[sample] == swapped[sample], sample
    assert run(project) == incremental and timestamps(project) == swapped
    fresh.mkdir()
    for file in project.iterdir():
        if file.is_file():
            shutil.copyfile(file, fresh / file.name)
    clean = run(fresh)
    print("Original / incremental / clean:", original, incremental, clean)
    assert original == [800]*4 and incremental == clean == [200, 800, 800, 800]
    print("[PASS] R1/R2 swap, sample-specific rerun, no-op, clean rebuild and reference ID reconciliation")
PY
