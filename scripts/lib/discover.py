"""Conservative FASTQ pairing. A discovery never edits active sample or contrast tables."""
import csv
import os
from pathlib import Path
import re
from sample_reads import validate_sample_reads

FASTQ = r"\.(?:fq|fastq)(?:\.gz)?"
COMMON = (r"(?P<sample>.+?)(?:_L\d{3})?[._-]R(?P<mate>[12])(?:[._-](?:raw|clean|001))?" + FASTQ,
          r"(?P<sample>.+?)[._-](?P<mate>[12])(?:[._-](?:raw|clean))?" + FASTQ)
SKIP = {"results", "final_results", "logs", "pipeline", "metadata"}
SAFE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")


def discover(raw, project, pattern=None):
    if not raw.is_dir():
        raise ValueError(f"找不到测序数据目录 {raw}")
    if pattern is not None and (not isinstance(pattern, str) or not pattern):
        raise ValueError("metadata.filename_pattern 须为正则表达式或 null。")
    try:
        expressions = [re.compile(pattern)] if pattern else [re.compile(p, re.I) for p in COMMON]
    except re.error as error:
        raise ValueError(f"文件名正则表达式无效 {error}") from error
    if pattern and not {"sample", "mate"} <= expressions[0].groupindex.keys():
        raise ValueError("正则需要命名分组 (?P<sample>...) 和 (?P<mate>[12])。")
    found, errors = {}, []
    def failed(error):
        raise error
    for folder, directories, filenames in os.walk(raw, onerror=failed):
        base = Path(folder)
        directories[:] = sorted(d for d in directories if not d.startswith(".") and
                                 not (base.resolve() == project and d in SKIP))
        for name in sorted(filenames):
            if not re.search(FASTQ + "$", name, re.I) or name.startswith("."):
                continue
            f = base / name
            if not f.is_file() or f.stat().st_size == 0 or any(c in str(f) for c in "\t\r\n"):
                errors.append(f"文件不可用、为空或路径含制表符或换行 {f}")
                continue
            m = next((match for exp in expressions if (match := exp.fullmatch(name))), None)
            if not m:
                errors.append(f"未识别 FASTQ {f}，请检查目录和 --pattern")
                continue
            sample, mate = m["sample"], m["mate"]
            group = m.groupdict().get("condition") or ""
            if (not sample or not SAFE.fullmatch(sample) or sample in ("genes", "gene_id")
                or sample.upper() in ("NA", "NULL", "NAN") or mate not in ("1","2")
                or (group and (not SAFE.fullmatch(group) or group.upper() in ("NA","NAN","NULL")))):
                errors.append(f"样本编号、分组或双端标记不合法 {f}")
                continue
            # Dropping a sequencing ID in the user pattern must never pair different libraries.
            pair_key = (base, name[:m.start("mate")], name[m.end("mate"):])
            row = found.setdefault(sample, {"sample_id": sample, "condition": group, "_key": pair_key})
            if "read" + mate in row or row["_key"] != pair_key or row["condition"] != group:
                errors.append(f"{sample} 有多个候选、文库标记不一致或跨目录。请先核实技术重复和配对 {f}")
            else:
                row["read" + mate] = os.path.relpath(f, project)
    for sample, row in found.items():
        del row["_key"]
        for mate in ("1", "2"):
            if "read" + mate not in row:
                errors.append(f"{sample} 缺失 R{mate}")
    if errors:
        raise ValueError("\n".join(errors))
    if not found:
        raise ValueError("没有发现双端 FASTQ。")
    rows = [found[s] for s in sorted(found)]
    validate_sample_reads(rows, lambda p: (project / p).resolve())
    for row in rows:
        for key in ("read1", "read2"):
            row[key] = os.path.relpath(row[key], project)
    return rows


def draft(raw, project, pattern, dry_run):
    rows = discover(raw, project, pattern)
    folder = project / "metadata"
    if folder.is_symlink():
        raise ValueError(f"草稿目录不能是符号链接 {folder}")
    out = folder / "samples.draft.tsv"
    print(f"发现 {len(rows)} 对 FASTQ。请核对文库、分组、重复及比较方向。")
    for row in rows:
        print(f"{row['sample_id']}\t{row['read1']}\t{row['read2']}\t{row['condition']}")
    if not dry_run:
        folder.mkdir(exist_ok=True)
        with out.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["sample_id","read1","read2","condition"],
                                    delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"草稿已写入 {out}。原样本表和比较表保持不变。")
