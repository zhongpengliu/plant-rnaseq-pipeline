
"""A second reference, nested FASTQ folders and a full 6 x 2 experiment with two replicates."""
import argparse
from collections import Counter
import csv
import gzip
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

import yaml
from v28_core import ROOT, setup, rows
from volcano_checks import check_panels, check_single

GROUPS = [f"G{i}" for i in range(1, 7)]
GENES = [f"PlantB{i:05d}" for i in range(1200)]
CHANGES = [g + "_change" for g in GROUPS]
INTERACTION = "G2_vs_G1_change"


def study(project):
    # Reverse the seeded signal for one genotype. Each harvest uses different plants.
    ids = {f"{g}_{t}_{rep}": "treated" if (t == "48h") != (g == "G2") else "control"
           for g in GROUPS for t in ("0h", "48h") for rep in (1, 2)}
    totals = setup(project, samples=ids, genes=GENES, seed=27)
    reference = project / "reference"
    reference.mkdir()
    (project / "genome.fa").rename(reference / "plantB.fa")
    with gzip.open(reference / "plantB.gtf.gz", "wt") as out:
        for i, gene in enumerate(GENES):
            attrs = f'gene_id "{gene}"; transcript_id "tx{i}"; gene_name "SimB{i:04d}";'
            for feature in ("transcript", "exon", "CDS"):
                phase = "0" if feature == "CDS" else "."
                out.write(f"chr1\tsim\t{feature}\t{i*560+1}\t{i*560+480}\t.\t+\t{phase}\t{attrs}\n")
    # Both mates carry a library prefix. Recover the sample ID with a named pattern.
    for i, sample in enumerate(ids):
        folder = project / f"批次 {i // 8 + 1}"
        folder.mkdir(exist_ok=True)
        for mate in (1, 2):
            src = project / f"{sample}_{mate}.fq"
            dest = folder / f"LIB{i+1:03d}-{sample}.R{mate}.raw.fastq.gz"
            with src.open("rb") as inp, gzip.open(dest, "wb", compresslevel=1) as out:
                shutil.copyfileobj(inp, out)
            src.unlink()
    cfg = project / "config.yaml"
    conf = yaml.safe_load(cfg.read_text())
    conf.update(project_id="Plant_B", raw_dir=".", annotation_mode="none")
    conf["reference"].update(genome="reference/plantB.fa", annotation="reference/plantB.gtf.gz")
    conf["metadata"]["filename_pattern"] = (
        r"LIB[0-9]+-(?P<sample>(?P<condition>G[0-9]+_(?:0h|48h))_[12])\.R(?P<mate>[12])\.raw\.fastq\.gz")
    conf["differential_expression"].update(
        design="~ genotype * time", primary_comparisons=CHANGES + [INTERACTION],
        prefilter=dict(mode="min_samples", min_samples=2, min_count=10))
    conf["plotting"].update(dpi=130, de_heatmap_top=20)
    conf["quality"]["fastq_pairs"] = 0
    cfg.write_text(json.dumps(conf, indent=2) + "\n")
    return totals


def check_counts(project, counts, totals):
    # The fixture has a unique 31-base prefix for every possible R1 start.
    # Determine each fragment's gene directly from its synthetic, untrimmed R1.
    sequences = (project / "reference/plantB.fa").read_text().splitlines()[1:]
    starts = {seq[j:j+31]: gene for gene, seq in zip(GENES, sequences) for j in range(241)}
    assert len(starts) == len(GENES) * 241

    def reads(path):
        with gzip.open(path, "rt") as stream:
            for name in stream:
                seq = next(stream).strip()
                assert next(stream).startswith("+") and len(next(stream).strip()) == len(seq)
                yield name.split()[0], seq

    retained = 0
    for row in rows(project / "samples.tsv"):
        sample = row["sample_id"]
        ids = {name: starts[seq[:31]] for name, seq in reads(project / row["read1"])}
        assert len(ids) == totals[sample]
        cleaned = project / f"results/clean/{sample}_1.fastp.fq.gz"
        expected = Counter(ids.pop(name) for name, _ in reads(cleaned))
        data = json.loads((project / f"results/qc/fastp/{sample}.fastp.json").read_text())
        assert "--detect_adapter_for_pe" in (project / f"logs/{sample}.fastp.log").read_text()
        assert data["summary"]["before_filtering"]["total_reads"] == 2 * totals[sample]
        assert data["summary"]["after_filtering"]["total_reads"] == 2 * sum(expected.values())
        assert 2 * len(ids) == data["filtering_result"]["too_short_reads"], sample
        for gene in counts:
            assert int(gene[sample]) == expected[gene["gene_id"]], (sample, gene["gene_id"])
        retained += sum(expected.values())
    print(f"[PASS] {retained}/{sum(totals.values())} retained pairs. All {len(counts)*len(totals)} gene counts match.")


def exercise(project, source=ROOT):
    totals = study(project)
    cfg = project / "config.yaml"

    def execute(name, script, *flags):
        log = project / f"{name}.log"
        with log.open("w") as stream:
            proc = subprocess.run(["bash", source / script, "--config", cfg, *flags], cwd=project,
                                  stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError(f"{log}\n" + log.read_text()[-4000:])

    execute("discovery", "metadata.sh", "--discover")
    draft = rows(project / "metadata/samples.draft.tsv")
    assert len(draft) == 24 and {row["sample_id"] for row in draft} == set(totals)
    with (project / "samples.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=[*draft[0], "genotype", "time", "biological_id"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in draft:
            sample = row["sample_id"]
            group, time, rep = sample.split("_")
            assert row["condition"] == f"{group}_{time}"
            assert all(f"{sample}.R{m}.raw" in row[f"read{m}"] for m in (1, 2))
            writer.writerow(dict(row, genotype=group, time=time, biological_id="id_" + sample))
    (project / "contrasts.tsv").write_text(
        "contrast_id\tfactor\tnumerator\tdenominator\tby\tbaseline\tat\n" +
        "".join(f"{g}_change\ttime\t48h\t0h\tgenotype\t\t{g}\n" for g in GROUPS) +
        f"{INTERACTION}\ttime\t48h\t0h\tgenotype\tG1\tG2\n")
    params = ["--local", "--cores", "3", "--memory-gb", "16"]
    execute("plan", "run.sh", *params, "--dry-run")
    execute("analysis", "run.sh", *params)
    verify(project, totals)
    execute("quality", "check_quality.sh", "--strict")
    execute("refresh", "run.sh", "--report-only")
    assert "本次质量核验 PASS" in (project / "final_results/report.html").read_text()


def verify(project, totals):
    out = project / "results"
    counts = rows(out / "quanti/genes.counts.tsv")
    assert {r["gene_id"] for r in counts} == set(GENES)
    check_counts(project, counts, totals)
    assert not (out / "annotations").exists()
    weights = rows(out / "de/contrast_weights.tsv")
    assert len(weights) == 12 and len(rows(out / "de/design_matrix.tsv")) == 24
    for row in weights:
        assert float(row[INTERACTION]) == float(row["G2_change"]) - float(row["G1_change"])
    results = {}
    final = project / "final_results"
    names = {gene: f"SimB{i:04d}" for i, gene in enumerate(GENES)}
    assert len(rows(final/"12_Statistics/gene_names.tsv")) == len(names)
    index = check_panels(final/"04_DEG/_panels/all", CHANGES + [INTERACTION])
    assert int(index[-1]["page"]) == 2
    for name in CHANGES + [INTERACTION]:
        folder = final / "04_DEG" / name
        table = rows(folder / "tested_genes.tsv")
        results[name] = {r["gene_id"]: float(r["log2FoldChange"]) for r in table}
        assert len(table) >= 1100
        tags = check_single(folder, table, "gene", .05, names=names)
        assert len(tags)==8 and all(r["name_source"]=="reference" for r in tags)
        heatmap = rows(folder / "heatmap.zscore.tsv")
        samples = {s for s in totals if s.startswith(("G1_", "G2_") if name == INTERACTION else name[:3])}
        assert len(heatmap) == 20 and set(heatmap[0]) == samples | {"gene_id"}
        for direction in ("up", "down"):
            assert len(rows(folder / f"{direction}.tsv")) >= 50
    for gene, observed in results[INTERACTION].items():
        expected = results["G2_change"][gene] - results["G1_change"][gene]
        assert math.isclose(observed, expected, abs_tol=1e-8)
    assert len(rows(final / "12_Statistics/contrasts.tsv")) == 7
    assert not (final / "05_Annotation").exists()
    print(f"[PASS] 24 samples, {sum(totals.values())} pairs, {len(counts)} PlantB genes, 6 changes + 1 interaction")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, help="Keep a new synthetic project instead of using a temporary one")
    parser.add_argument("--test-report", action="store_true",
                        help="Also test the full gallery using synthetic mapper assignments in this new fixture")
    args = parser.parse_args()

    def validate(path):
        exercise(path)
        if args.test_report:
            from volcano_report import verify_report
            verify_report(path)

    if args.project:
        validate(args.project.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="rnaseq-factorial-") as temporary:
            validate(Path(temporary) / "plant B")
