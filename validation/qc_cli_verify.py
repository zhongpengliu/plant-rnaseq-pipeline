#!/usr/bin/env python3
"""开发验收：真实 fastp/FastQC/MultiQC；禁止用替身作为本测试工具。

python qc_cli_verify.py --fastp /path/fastp --fastqc /path/fastqc
    --multiqc /path/multiqc --workdir /tmp/bookstyle-qc
仅使用合成的小型 FASTQ，不访问真实测序数据或下载数据库。
"""
import argparse
import gzip
import json
from pathlib import Path
import random
import shutil
import subprocess

parser = argparse.ArgumentParser()
for tool in ("fastp", "fastqc", "multiqc", "featureCounts"):
    parser.add_argument("--" + tool, default=shutil.which(tool), required=not shutil.which(tool))
parser.add_argument("--workdir", type=Path, required=True)
opt = parser.parse_args()
work = opt.workdir.resolve()
work.mkdir(parents=True, exist_ok=True)
raw = work / "raw"
clean = work / "clean"
for folder in (raw, clean):
    folder.mkdir(exist_ok=True)
versions = {}
for tool in ("fastp", "fastqc", "multiqc"):
    versions[tool] = subprocess.check_output([getattr(opt, tool), "--version"], text=True, stderr=subprocess.STDOUT).strip()
assert "fastp 1.3.7" in versions["fastp"], versions
assert "v0.12.1" in versions["fastqc"] and "1.35" in versions["multiqc"], versions
print("[REAL VERSIONS]", versions)

random.seed(20261012)
insert = "".join(random.choice("ACGT") for _ in range(60))
adapters = ("AGATCGGAAGAGC", "CTGTCTCTTATA")
reverse = insert.translate(str.maketrans("ACGT", "TGCA"))[::-1]
kept = ["adapter", "good", "quality15", "poor40", "fiveN", "length15"]
for mate, sequence in enumerate((insert, reverse), 1):
    # Q15、40% 不合格、5 个 N 和 15 bp 恰好边界均保留；一端失败整对过滤。
    cases = {
        "adapter": (sequence + adapters[mate - 1], "I" * (60 + len(adapters[mate - 1]))),
        "good": (sequence, "I" * 60),
        "quality15": (sequence, "0" * 60),
        "quality14": (sequence, "/" * 60),
        "poor40": (sequence, "I" * 36 + "!" * 24),
        "poor_over40": (sequence, "I" * 35 + "!" * 25),
        "fiveN": ("N" * 5 + sequence[5:], "I" * 60),
        "sixN": ("N" * 6 + sequence[6:], "I" * 60),
        "length15": (sequence[:15], "I" * 15),
        "length14": (sequence[:14], "I" * 14),
        "one_short": (sequence[:(60 if mate == 1 else 14)], "I" * (60 if mate == 1 else 14)),
        "one_poor": (sequence, "I" * 60 if mate == 1 else "!" * 60),
    }
    source = work / f"arbitrary original mate {mate}.fastq.gz"
    source.write_bytes(gzip.compress("".join(f"@{name}/{mate}\n{seq}\n+\n{qual}\n"
                                            for name, (seq, qual) in cases.items()).encode()))
    link = work / f"sample_{mate}.raw.fq.gz"
    if link.exists(): link.unlink()
    link.symlink_to(source)


def run(command, log):
    with log.open("w") as handle:
        subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, cwd=work)


raw_reads = [work / f"sample_{mate}.raw.fq.gz" for mate in (1, 2)]
clean_reads = [work / f"sample_{mate}.fastp.fq.gz" for mate in (1, 2)]
run([opt.fastqc, "--threads", "2", "--outdir", str(raw), *map(str, raw_reads)], work / "fastqc.raw.log")
fastp_reports = work / "fastp"
fastp_reports.mkdir(exist_ok=True)
report_json, report_html = [fastp_reports / ("sample.fastp." + extension) for extension in ("json", "html")]
common = [opt.fastp, "--thread", "2", "--detect_adapter_for_pe", "--qualified_quality_phred", "15",
          "--unqualified_percent_limit", "40", "--n_base_limit", "5", "--length_required", "15"]
run([*common, "--in1", str(raw_reads[0]), "--in2", str(raw_reads[1]),
     "--adapter_sequence", "auto", "--adapter_sequence_r2", "auto",
     "--out1", str(clean_reads[0]), "--out2", str(clean_reads[1]),
     "--html", str(report_html), "--json", str(report_json), "--report_title", "sample"], work / "sample.fastp.log")
for mate, path in enumerate(clean_reads, 1):
    lines = gzip.decompress(path.read_bytes()).decode().splitlines()
    assert [line[1:].split("/")[0] for line in lines[::4]] == kept, lines
    assert [len(seq) for seq in lines[1::4]] == [60, 60, 60, 60, 60, 15], lines
    assert lines[1] == (insert if mate == 1 else reverse), lines
    assert lines[15] == "I" * 36 + "!" * 24, "default filtering must not enable quality-tail trimming"
    link = work / f"sample_{mate}.clean.fq.gz"
    if link.exists(): link.unlink()
    link.symlink_to(path)
report = json.loads(report_json.read_text())
assert report["summary"]["before_filtering"]["total_reads"] == 24, report["summary"]
assert report["summary"]["after_filtering"]["total_reads"] == 12, report["summary"]
assert report_html.stat().st_size > 1000
print("[PASS] Real fastp: overlap-based adapter removal; Q15, 40% unqualified, 5 N and 15 bp boundaries; one-failing-mate synchronization. 12 pairs become 6 paired records.")
print("[PASS] Default quality handling filters reads without cut_front/cut_tail/cut_right; HTML and JSON retained.")

# 显式接头：两端互不匹配，确认不重叠时也可按给定接头去除。
manual = []
for mate, adapter in enumerate(adapters, 1):
    sequence = "".join(random.choice("ACGT") for _ in range(80))
    source = work / f"manual_{mate}.fq.gz"
    source.write_bytes(gzip.compress(f"@manual/{mate}\n{sequence + adapter}\n+\n{'I' * (80 + len(adapter))}\n".encode()))
    manual.append((source, work / f"manual_{mate}.clean.fq.gz", sequence))
run([*common, "--in1", str(manual[0][0]), "--in2", str(manual[1][0]),
     "--out1", str(manual[0][1]), "--out2", str(manual[1][1]),
     "--adapter_sequence", adapters[0], "--adapter_sequence_r2", adapters[1],
     "--html", str(work / "manual.fastp.html"), "--json", str(work / "manual.fastp.json")], work / "manual.fastp.log")
for source, output, sequence in manual:
    assert gzip.decompress(output.read_bytes()).decode().splitlines()[1] == sequence
print("[PASS] Real fastp: explicitly supplied R1/R2 adapters trim when inserts do not overlap.")
run([opt.fastqc, "--threads", "2", "--outdir", str(clean),
     str(work / "sample_1.clean.fq.gz"), str(work / "sample_2.clean.fq.gz")], work / "fastqc.clean.log")
reports = [folder / f"sample_{mate}.{phase}_fastqc.zip" for folder, phase in ((raw, "raw"), (clean, "clean")) for mate in (1, 2)]
for report in reports:
    assert report.is_file() and report.with_suffix(".html").is_file(), report
print("[PASS] Real FastQC: arbitrary source filenames, raw/clean soft-link naming, 4 HTML + 4 ZIP reports.")

# 标准 HISAT2 文本用于验证 MultiQC 官方解析；此段文本不是一次真实比对。
hisat = work / "sample.hisat2.log"
hisat.write_text("4 reads; of these:\n  4 (100.00%) were paired; of these:\n    0 (0.00%) aligned concordantly 0 times\n    4 (100.00%) aligned concordantly exactly 1 time\n    0 (0.00%) aligned concordantly >1 times\n100.00% overall alignment rate\n")
# Generate the featureCounts report using a synthetic, uniquely mapped SAM record.
sam = work / "sample.sam"
sam.write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n"
               "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n")
gtf = work / "genes.gtf"
gtf.write_text('chr1\ttest\texon\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "tx1";\n')
run([opt.featureCounts, "-a", str(gtf), "-o", str(work / "featureCounts.txt"), str(sam)],
    work / "featureCounts.log")
fc = work / "featureCounts.txt.summary"
assert "Assigned\t1" in fc.read_text().splitlines()
output = work / "multiqc"
run([opt.multiqc, "--force", "--no-ansi", "--outdir", str(output), 
     *map(str, reports), str(report_json), str(hisat), str(fc)], work / "multiqc.log")
assert (output / "multiqc_report.html").stat().st_size > 1000
exports = [path.name.lower() for path in (output / "multiqc_data").iterdir()]
for module in ("fastqc", "fastp", "bowtie2", "featurecounts"):
    assert any(module in name for name in exports), (module, exports, (work / "multiqc.log").read_text())
print("[PASS] Real MultiQC 1.35: HTML and data exports contain all four modules (FastQC, fastp JSON, HISAT2 standard summary via official Bowtie2 parser, real featureCounts summary).")
