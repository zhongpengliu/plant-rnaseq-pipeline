"""Check a completed v28 project without invoking Snakemake."""
import argparse
import csv
import hashlib
import json
import re
import sys
import tempfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import yaml

from lib.provenance import resolve, input_changes
from lib.annotation_plan import configure
from lib.quality import QualityChecks, identities, require, table


def read_design(path, key, required):
    records = {}
    for row in table(path, key, *required):
        name = row[key]
        require(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name),
                f"{path}: invalid {key} {name!r}")
        require(name not in records, f"{path}: duplicate {key} {name!r}")
        require(all(row[k].strip() for k in required), f"{path}: empty field for {name}")
        records[name] = row
    require(records, f"{path}: no records")
    return records


def latest_log(project):
    logs = list((project / ".snakemake/log").glob("*.snakemake.log"))
    require(logs, "missing .snakemake/log/*.snakemake.log")
    path = max(logs, key=lambda p: (p.stat().st_mtime_ns, p.name))
    done = False
    with path.open(encoding="utf-8", errors="replace") as log:
        for line in log:
            if re.search(r"Error in rule|WorkflowError|Exiting because|^\w*(?:Error|Exception)\b|This was a dry-run", line):
                raise ValueError(f"{path.name}: {line.strip()}")
            match = re.search(r"(\d+) of (\d+) steps? \(100%\) done", line)
            if match:
                done = match[1] == match[2] and int(match[2]) > 0
            if "Nothing to be done" in line:
                done = True
    require(done, f"{path.name}: no final completion or up-to-date message")
    return path.name


def check_files(directory, suffix, expected):
    matches = [p for p in directory.glob("*" + suffix) if p.is_file()]
    identities([p.name.removesuffix(suffix) for p in matches], expected, str(directory))
    for path in matches:
        require(path.stat().st_size > 0, f"{path}: empty")
    return f"{len(matches)} files"


def check_core(report):
    out = report.results
    report.check("Snakemake", "", latest_log, out.parent)
    report.check("BAM", "", check_files, out / "aligned", ".bam", report.samples)
    fmt = report.config.get("bam_index_format", "csi")
    require(fmt in ("bai", "csi"), "bam_index_format must be bai or csi")
    report.check("BAM index", "", check_files, out / "aligned", ".bam." + fmt, report.samples)
    report.check("contrasts", "", check_files, out / "de/contrasts", ".tsv", report.contrasts)
    for rel in ("reference/genes.longest_cds.pep.fa", "qc/multiqc/multiqc_report.html",
                "quanti/genes.counts.tsv", "quanti/genes.tpm.tsv", "de/de_results.tsv", "de/pca.png"):
        path = out / rel
        if not path.is_file() or not path.stat().st_size:
            report.add("core", rel, "FAIL", "missing or empty")
        else:
            report.add("core", rel, "PASS", "present")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def provenance(report, hashes, core_only):
    manifests = (report.results / "provenance").glob("*/manifest.json")
    for path in sorted(manifests, key=lambda p: p.stat().st_mtime_ns, reverse=True):
        record = json.loads(path.read_text(encoding="utf-8"))
        if record["mode"] in ("core", "all") and record["status"] == "success":
            require(isinstance(record["sha256"], dict), f"invalid hashes in {path}")
            different = [key for key, value in hashes.items() if record["sha256"].get(key) != value]
            if not different:
                different = input_changes(report.results.parent, report.config, record)
            if not core_only and record["mode"] == "core":
                report.add("provenance", path.parent.name, "WARNING", "latest successful run covers core only")
            if different:
                report.add("provenance", path.parent.name, "WARNING", "changed: " + ", ".join(different))
            else:
                report.add("provenance", path.parent.name, "PASS", "input and lock hashes match")
            return
    report.add("provenance", "", "WARNING", "no successful full or core manifest")


def save_report(report, hashes, core_only):
    directory = report.results / "quality"
    require(not directory.is_symlink(), f"refusing symlink {directory}")
    directory.mkdir(exist_ok=True, parents=True)
    summary = {
        "checked_utc": datetime.now(timezone.utc).isoformat(),
        "status": report.status,
        "scope": "core" if core_only else "all",
        "counts": Counter(row["status"] for row in report.rows),
        "thresholds": report.thresholds,
        "sha256": hashes,
        "checks": report.rows,
    }
    # Stage each file separately to avoid following links or leaving partial tables.
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        stage = Path(tmp)
        for name, rows, fields in (
            ("quality.tsv", report.rows, ["check", "target", "status", "detail"]),
            ("eggnog_comparison.tsv", report.coverage,
             ["database", "coding_genes", "eggnog5_genes", "eggnog7_genes", "eggnog5_fraction",
              "eggnog7_fraction", "delta_7_minus_5"]),
        ):
            with (stage / name).open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        (stage / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
        for name in ("quality.tsv", "eggnog_comparison.tsv", "summary.json"):
            (stage / name).replace(directory / name)
    print(f"Reports: {directory}")


def main():
    quality = sys.argv[1] == "quality"
    parser = argparse.ArgumentParser(prog=f"check_{sys.argv[1]}.sh",
                                     description="检查已完成项目，不启动分析。" +
                                     (" 报告保存在 results/quality/。" if quality else " 只读检查核心结果。"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("project", nargs="?", type=Path, help="项目目录，默认为当前目录")
    mode.add_argument("--config", type=Path, help="配置文件路径")
    if quality:
        parser.add_argument("--strict", action="store_true", help="WARNING 也以非零状态退出")
        parser.add_argument("--core-only", action="store_true", help="仅检查核心流程，跳过蛋白功能注释、ORA、WGCNA")
    args = parser.parse_args(sys.argv[2:])
    path = (args.config or (args.project or Path.cwd()) / "config.yaml").expanduser().resolve()
    config = yaml.safe_load(path.read_text(encoding="utf-8-sig"))
    require(isinstance(config, dict), f"{path}: expected a mapping")
    for key in ("wgcna", "enrichment", "differential_expression"):
        require(isinstance(config.get(key, {}), dict), f"{key}: expected a mapping")
    paths = {"config": path, "pixi.lock": Path(__file__).resolve().parents[1] / "pixi.lock"}
    for key in ("samples", "contrasts"):
        paths[key] = resolve(path.parent, config.get(key, key + ".tsv"))
    samples = read_design(paths["samples"], "sample_id", ("read1", "read2", "condition"))
    contrasts = read_design(paths["contrasts"], "contrast_id", ("factor", "numerator", "denominator"))
    if quality and not args.core_only:
        configure(config, "all")
    report = QualityChecks(path.parent / "results", config, samples, contrasts)
    check_core(report)
    if quality:
        wgcna = config.get("wgcna", {})
        if not args.core_only and wgcna.get("enabled") and wgcna.get("traits"):
            traits = resolve(path.parent, wgcna["traits"])
            if traits.is_file():
                paths["traits"] = traits
            else:
                report.add("WGCNA", "traits", "FAIL", f"missing {traits}")
        hashes = {key: digest(value) for key, value in paths.items()}
        report.check("provenance", "", provenance, report, hashes, args.core_only)
        report.run(lambda value: resolve(path.parent, value), args.core_only)
        save_report(report, hashes, args.core_only)
    print(f"[{report.status}] {len(report.rows)} checks")
    return int(report.status == "FAIL" or (quality and args.strict and report.status == "WARNING"))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, TypeError, csv.Error, yaml.YAMLError) as exc:
        sys.exit(f"[FAIL] {exc}")
