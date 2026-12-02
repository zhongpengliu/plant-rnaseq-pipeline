#!/usr/bin/env python3
"""真实 run.sh/Snakemake/R 局部验收；仅 micromamba 环境启动使用 exec shim。

先执行 enrichment_verify.R 生成 SQLite/DE/KEGG 数据，再运行：
python validation/enrichment_local_verify.py --fixture '/private/tmp/enrichment scientific with spaces'
Python 环境必须已有 Snakemake/PyYAML，Rscript 必须已有真实分析和绘图依赖。
本验收明确使用 PNG 72 dpi 以减少重绘时间；不替代独立 600 dpi 绘图验收。
"""
import argparse
from collections import Counter
import csv
import hashlib
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile

import yaml


ROOT = Path(__file__).resolve().parents[1]
SOURCES = ("eggnog5", "eggnog7")
CONTRAST = "A_vs_B"


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def hashes(paths):
    return {str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", type=Path, required=True)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--rscript", default="/usr/local/bin/Rscript")
    args = parser.parse_args()
    fixture = args.fixture.resolve()
    require((fixture / "DE contrast.tsv").is_file(), "先运行 enrichment_verify.R 生成 --fixture。")
    sqlite = list((fixture / "R Library").rglob("*.sqlite"))
    require(len(sqlite) == 1, "fixture/R Library 必须恰有一个 SQLite。")
    base = args.work.resolve() if args.work else Path(tempfile.mkdtemp(prefix="enrichment real local "))
    base.mkdir(parents=True, exist_ok=True)
    template, project, launcher_bin = (base / name for name in ("template with spaces", "project with spaces", "shim bin"))
    require(not template.exists() and not project.exists(), "--work 请选择新的目录；保留旧目录作为验收证据。")
    shutil.copytree(ROOT, template, ignore=shutil.ignore_patterns(
        "validation", ".envs", ".snakemake", "__pycache__", ".DS_Store"))
    project.mkdir()
    launcher_bin.mkdir()
    calls = base / "actual_commands.tsv"
    launcher = launcher_bin / "micromamba"
    launcher.write_text("#!" + sys.executable + "\n" + '''import os, sys
from pathlib import Path
args = sys.argv[1:]
assert args[:2] == ["run", "-p"], args
command = args[3:]
kind = command[0]
name = Path(command[1]).name if kind == "Rscript" else kind
with open(os.environ["ENRICHMENT_REAL_CALL_LOG"], "a") as handle:
    handle.write(kind + "\\t" + name + "\\n")
if kind == "python": command[0] = sys.executable
elif kind == "Rscript": command[0] = os.environ["ENRICHMENT_REAL_RSCRIPT"]
else: raise SystemExit("Unexpected raw analysis command: " + repr(command))
os.execv(command[0], command)
''', encoding="utf-8")
    launcher.chmod(0o755)
    snakemake = Path(sys.executable).parent / "snakemake"
    require(snakemake.is_file(), "请使用安装 Snakemake/PyYAML 的 Python。")
    (launcher_bin / "snakemake").symlink_to(snakemake)
    env = dict(os.environ, PATH=str(launcher_bin) + os.pathsep + str(snakemake.parent) + os.pathsep + os.environ["PATH"],
               ENRICHMENT_REAL_CALL_LOG=str(calls), ENRICHMENT_REAL_RSCRIPT=str(Path(args.rscript).resolve()),
               XDG_CACHE_HOME=os.environ.get("XDG_CACHE_HOME", str(base / "cache")),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    versions = subprocess.run([args.rscript, "--vanilla", "-e",
        'cat(R.version.string,"\\nclusterProfiler ",as.character(packageVersion("clusterProfiler")),"\\n",sep="")'],
        check=True, text=True, capture_output=True, env=env).stdout.strip()
    version_sm = subprocess.run([str(snakemake), "--version"], check=True, text=True, capture_output=True, env=env).stdout.strip()
    print(f"Real enrichment local integration\n{versions}\nSnakemake {version_sm}\nPNG dpi: 72 (integration only)\nWork: {base}", flush=True)
    (project / "samples.tsv").write_text("sample_id\tread1\tread2\tcondition\nA1\tnonexistent/A_1.fq.gz\tnonexistent/A_2.fq.gz\tA\nB1\tnonexistent/B_1.fq.gz\tnonexistent/B_2.fq.gz\tB\n")
    (project / "contrasts.tsv").write_text("contrast_id\tfactor\tnumerator\tdenominator\nA_vs_B\tcondition\tA\tB\n")
    de = project / "results/de/contrasts" / f"{CONTRAST}.tsv"
    de.parent.mkdir(parents=True)
    shutil.copyfile(fixture / "DE contrast.tsv", de)
    annotations = []
    for source in SOURCES:
        directory = project / "results/annotations" / source / "orgdb"
        (directory / "R_Library").mkdir(parents=True)
        db_copy = directory / "R_Library" / "fixture.sqlite"
        shutil.copyfile(sqlite[0], db_copy)
        mapping = directory / "kegg_pathways.tsv"
        rows = read_tsv(fixture / "kegg pathways.tsv")
        if source == "eggnog7":
            rows = [row for row in rows if row["Pathway"] != "99999"]
        with mapping.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["GID", "Pathway", "Mapping_Status"], delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        annotations.extend((db_copy, mapping))
    config = yaml.safe_load((template / "config/config.example.yaml").read_text())
    config.update(samples="samples.tsv", contrasts="contrasts.tsv", library_type="unstranded")
    config["reference"].update(genome="nonexistent/genome.fa", annotation="nonexistent/genes.gff3", protein=None, protein_map=None)
    config["resources"].update(cores=2, total_memory_gb=16, r_memory_mb=1024)
    config["wgcna"]["enabled"] = False
    config["venn"]["enabled"] = False
    config["enrichment"].update(enabled=False, comparisons=[CONTRAST], annotation_sources=list(SOURCES),
        gene_padj_cutoff=.05, min_abs_log2fc=1, p_adjust_cutoff=.05, min_gs_size=3, max_gs_size=70, plot_top_n=5)
    config["plotting"].update(font_family="sans", dpi=72)
    cfg = project / "config.yaml"

    def run(label, success=True):
        cfg.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
        before = calls.read_text().splitlines() if calls.exists() else []
        cmd = ["bash", str(template / "run.sh"), "--config", str(cfg), "--env-root",
               str(base / "environment prefixes"), "--enrichment-only"]
        log = base / f"{label}.log"
        with log.open("w") as handle:
            result = subprocess.run(cmd, cwd=project, env=env, stdout=handle, stderr=subprocess.STDOUT)
        require((result.returncode == 0) == success, f"{label}: unexpected exit {result.returncode}; see {log}\n{log.read_text()[-5000:]}")
        new_calls = calls.read_text().splitlines()[len(before):]
        names = [row.split("\t")[1] for row in new_calls if row.startswith("Rscript\t")]
        require(all(row.split("\t")[0] in ("python", "Rscript") for row in new_calls), "局部入口启动了原始分析命令。")
        return Counter(names), log.read_text()

    input_hashes = hashes([de, *annotations])
    first, _ = run("01 initial real compute and plots")
    require(first == {"run_enrichment.R": 2, "plot_enrichment.R": 2}, f"初次真实 R 调用不符：{first}")
    root = project / "results/enrichment"
    tables = sorted(root.rglob("*.tsv"))
    require(len(tables) == 90, f"预期 90 张统计/基因表，实际 {len(tables)}")
    table_hashes = hashes(tables)
    require(hashes([de, *annotations]) == input_hashes, "统计或绘图改写了 DE/注释输入。")
    for source in SOURCES:
        summary = read_tsv(root / source / CONTRAST / "summary.tsv")
        require(len(summary) == 12 and all(row["status"] == "ok" for row in summary), "summary 应包含 12 项成功分析。")
    terms = {source: {row["ID"] for row in read_tsv(root / source / CONTRAST / "all/KEGG/all.tsv")} for source in SOURCES}
    require("ko99999" in terms["eggnog5"] and "ko99999" not in terms["eggnog7"], "两个注释版本没有独立读取各自 KEGG。")

    def check_plots():
        plots = [path for path in root.rglob("*") if path.suffix in (".pdf", ".svg", ".png")]
        require(len(plots) == 144, f"预期 144 个真实图形文件，实际 {len(plots)}")
        for path in plots:
            data = path.read_bytes()
            require(len(data) > 100, f"空图形文件：{path}")
            if path.suffix == ".pdf":
                require(data.startswith(b"%PDF-"), f"不是 PDF：{path}")
            elif path.suffix == ".svg":
                require(b"<svg" in data[:1000], f"不是 SVG：{path}")
            else:
                require(data.startswith(b"\x89PNG\r\n\x1a\n"), f"不是 PNG：{path}")
                width, height = struct.unpack(">II", data[16:24])
                require(100 <= width <= 1200 and 100 <= height <= 2000, f"72 dpi PNG 尺寸异常：{path}: {width}x{height}")

    check_plots()
    print("PASS 01: enabled=false local entry, 2 real ORA jobs + 2 real plot jobs, 90 tables/144 images, independent annotation sources; nonexistent raw inputs untouched.", flush=True)
    config["plotting"]["font_family"] = "Nonexistent enrichment integration font 20261025"
    failed, native = run("02 real missing font failure", success=False)
    require(failed and set(failed) == {"plot_enrichment.R"}, f"字体错误触发了计算：{failed}")
    require("未安装绘图字体" in native and "plot_enrichment" in native, "原生 Snakemake 输出未显示真实绘图失败日志。")
    for source in SOURCES:
        log = project / "logs" / f"{source}.{CONTRAST}.enrichment.plot.log"
        require("未安装绘图字体" in log.read_text(), f"缺少原生字体失败日志：{log}")
    require(hashes(tables) == table_hashes and hashes([de, *annotations]) == input_hashes, "绘图失败破坏了已有统计/DE/注释。")
    print(f"PASS 02: actual missing-font failures ({sum(failed.values())} plot jobs), native failure logs, all statistics/DE/SQLite hashes preserved.", flush=True)
    config["plotting"]["font_family"] = "sans"
    recovered, _ = run("03 resume real plots only")
    require(recovered == {"plot_enrichment.R": 2}, f"恢复未严格只重画：{recovered}")
    require(hashes(tables) == table_hashes and hashes([de, *annotations]) == input_hashes, "重绘改动了统计或输入。")
    check_plots()
    config["enrichment"]["plot_top_n"] = 3
    top_n, _ = run("04 top n real plots only")
    require(top_n == {"plot_enrichment.R": 2}, f"top_n 变更触发了统计计算：{top_n}")
    require(hashes(tables) == table_hashes and hashes([de, *annotations]) == input_hashes, "top_n 重绘改动了统计或输入。")
    check_plots()
    noop, _ = run("05 unchanged no jobs")
    require(not noop, f"未变更配置重复启动 R：{noop}")
    print("PASS 03: restore font resumes only 2 plot jobs; top_n also runs only 2 plot jobs; unchanged rerun starts no R/raw jobs.", flush=True)
    print(f"ALL REAL ENRICHMENT LOCAL CHECKS PASSED\nEvidence retained: {base}", flush=True)


if __name__ == "__main__":
    main()
