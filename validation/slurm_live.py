"""Opt-in check on a real two-node Slurm allocation with the locked analysis tools.

Run this once in the batch shell, not via srun, on a shared filesystem.
The parent of the requested new directory must already exist. No job submission
or external data are required by this script. See validation/README.md.
"""
import argparse
from collections import Counter
from datetime import datetime
import json
import os
from pathlib import Path
import subprocess

from v28_core import ROOT, CONTRAST, check_quality, check_results, setup


def run(project, name, *args, success=True):
    command = ["bash", ROOT / "run.sh", "--config", project / "config.yaml", "--core-only", *args]
    log = project / f"{name}.log"
    print(f"Running {name} in {project}", flush=True)
    with log.open("w") as handle:
        result = subprocess.run(command, cwd=project, stdout=handle, stderr=subprocess.STDOUT)
    if (result.returncode == 0) != success:
        raise RuntimeError(f"{name} unexpected status {result.returncode}\n" + log.read_text()[-4000:])
    record = sorted((project / "results/provenance").glob("*/manifest.json"))[-1]
    manifest = json.loads(record.read_text())
    assert manifest["status"] == ("success" if success else "failed"), manifest["status"]
    return log.read_text(), manifest, record.parent


def steps(folder):
    return [json.loads(line) for line in (folder / "steps.jsonl").read_text().splitlines()]


def check_placement(manifest, records):
    plan = manifest["execution"]
    assert plan["executor"] == "slurm" and plan["nodes"] == 2
    assert plan["job_id"] == os.environ["SLURM_JOB_ID"]
    assert manifest["cores"] == 4 and manifest["memory_gb"] == 16
    distribution = Counter(row["worker"] for row in records)
    assert set(distribution) == set(plan["hosts"]), distribution
    assert len({row["step_id"] for row in records}) == len(records)
    assert all(row["node"] == row["worker"] and row["returncode"] == 0 for row in records)
    assert sum(row["rule"] == "align_reads" for row in records) == 6
    assert sum(row["rule"] == "feature_counts" for row in records) == 1
    # Both timestamps come from the controller. Check joint per-node usage
    # even when several single-thread tasks share one host.
    spans, peaks = [], {}
    for step in records:
        assert 1 <= step["threads"] <= 2 and 0 < step["memory_mb"] <= 8192
        start = datetime.fromisoformat(step["started"])
        end = datetime.fromisoformat(step["finished"])
        assert start < end
        spans.append((step["worker"], start, end))
    for host in plan["hosts"]:
        assigned = [row for row in records if row["worker"] == host]
        peaks[host] = {}
        for key, limit in (("threads", plan["cpus_per_node"]), ("memory_mb", plan["memory_mb_per_node"])):
            peak = max(sum(row[key] for row in assigned if row["started"] <= at < row["finished"])
                       for at in (row["started"] for row in assigned))
            assert peak <= limit, (host, key, peak, limit)
            peaks[host][key] = peak
    print(f"[PASS] peak concurrent requests per host: {peaks}")
    assert any(a != b and min(e1, e2) > max(t1, t2) for a, t1, e1 in spans for b, t2, e2 in spans)
    print(f"[PASS] overlapping steps on both hosts: {dict(distribution)}")


def compare(local, cluster):
    for name in ("quanti/genes.counts.tsv", "quanti/genes.tpm.tsv", "quanti/genes.cpm.tsv",
                 "de/normalized_counts.tsv", "de/de_results.tsv", "de/pca_scores.tsv",
                 "de/design_matrix.tsv", "de/contrast_weights.tsv", "de/gene_filter.tsv",
                 "de/sample_correlations.tsv", f"de/deg/{CONTRAST}/up.tsv",
                 f"de/deg/{CONTRAST}/down.tsv", f"de/deg/{CONTRAST}/heatmap.zscore.tsv",
                 f"de/contrasts/{CONTRAST}.tsv"):
        assert (local / "results" / name).read_bytes() == (cluster / "results" / name).read_bytes(), name
        print("[PASS] identical " + name)


def main(parent, policy="explicit"):
    if not os.environ.get("SLURM_JOB_ID") or os.environ.get("SLURM_JOB_NUM_NODES") != "2":
        raise SystemExit("Run inside a two-node sbatch or salloc allocation. See validation/README.md.")
    if not __debug__:
        raise SystemExit("Validation requires Python assertions enabled.")
    parent.mkdir()
    local, cluster = parent / "local", parent / "two nodes"
    local_totals = setup(local)
    totals = setup(cluster)
    assert totals == local_totals
    single = ("--local", "--cores", "2", "--memory-gb", "8")
    multi = ("--slurm", "--nodes", "2", "--cpus-per-node", "2", "--memory-gb-per-node", "8", "--memory-mode", policy)
    run(local, "baseline", *single)
    check_results(local, totals)
    check_quality(local)
    _, manifest, folder = run(cluster, "distributed", *multi)
    check_placement(manifest, steps(folder))
    assert manifest["execution"]["memory_mode"] == policy
    assert all(s["memory_mode"] == policy for s in steps(folder))
    check_quality(cluster)
    before = check_results(cluster, totals)
    compare(local, cluster)
    text, _, folder = run(cluster, "noop", *multi)
    assert "Nothing to be done" in text and not steps(folder)
    assert before == check_results(cluster, totals)
    text, _, _ = run(cluster, "switch-local", *single)
    assert "Nothing to be done" in text and before == check_results(cluster, totals)
    # A missing plot should cause only the final plotting task to run.
    target = cluster / "results/de/pca.png"
    target.rename(parent / "original-pca.png")
    _, _, folder = run(cluster, "repair-plot", *multi)
    assert [step["rule"] for step in steps(folder)] == ["plot_deseq2"]
    assert target.is_file()
    compare(local, cluster)
    check_quality(cluster)
    print("[PASS] live Slurm vs local, no-op, backend switch and partial recovery")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory", type=Path)
    p.add_argument("--memory-mode", choices=("explicit","internal"), default="explicit")
    args = p.parse_args()
    main(args.new_directory.resolve(), args.memory_mode)
