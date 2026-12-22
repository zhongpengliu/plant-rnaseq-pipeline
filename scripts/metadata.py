import argparse
import csv
from itertools import permutations
import os
from pathlib import Path
import re
import sys
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from sample_reads import validate_sample_reads

parser = argparse.ArgumentParser(description="按信息表生成双端样本表及比较；配置见 metadata 段。")
parser.add_argument("--config", default="config.yaml")
parser.add_argument("--env-root", help=argparse.SUPPRESS)  # 旧参数：pixi 版不再使用
parser.add_argument("--raw-dir")
parser.add_argument("--discover", action="store_true", help="递归配对，写入新的 metadata/samples.draft.tsv 供人工确认")
parser.add_argument("--pattern", help="完整文件名正则，含命名组 sample、mate，可选 condition")
parser.add_argument("--r1-suffix", help="覆盖 metadata.r1_suffix；默认 _1.fq.gz")
parser.add_argument("--r2-suffix", help="覆盖 metadata.r2_suffix；默认 _2.fq.gz")
parser.add_argument("--dry-run", action="store_true")
args = parser.parse_args()
if args.env_root is not None:
    parser.error("pixi 版不再使用 --env-root：环境固定在模板目录的 .pixi/ 下，请去掉此参数。")
config_file = Path(os.path.expandvars(args.config)).expanduser().resolve()
project = config_file.parent

def path(value):
    expanded = Path(os.path.expandvars(str(value))).expanduser()
    return (expanded if expanded.is_absolute() else project / expanded).resolve()

def natural(value):
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", str(value))]

def main():
    with config_file.open(encoding="utf-8-sig") as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError("config.yaml 必须是配置映射。")
    metadata = config.get("metadata") or {}
    if not isinstance(metadata, dict):
        raise ValueError("metadata 必须是配置段。")
    if args.discover:
        from discover import draft
        value = args.raw_dir or config.get("raw_dir") or "raw"
        draft(path(value), project, args.pattern or metadata.get("filename_pattern"), args.dry_run)
        return
    if args.pattern:
        raise ValueError("--pattern 必须和 --discover 一起使用。")
    suffixes = (args.r1_suffix if args.r1_suffix is not None else metadata.get("r1_suffix", "_1.fq.gz"),
                args.r2_suffix if args.r2_suffix is not None else metadata.get("r2_suffix", "_2.fq.gz"))
    if any(not isinstance(s, str) or not s or "/" in s or "\\" in s for s in suffixes) or suffixes[0] == suffixes[1]:
        raise ValueError("R1/R2 后缀须为两个不同的非空文件名后缀。")
    within = metadata.get("compare_within", [])
    if not isinstance(within, list) or any(not isinstance(c, str) or not c for c in within) or len(set(within)) != len(within):
        raise ValueError("compare_within 填写列名列表，例如 [] 或 [tissue, time]。")

    # 01 信息表明确指定 condition；原始文件名及其他实验信息都保留。
    info = path(metadata["sample_info"]) if metadata.get("sample_info") else None
    infer = metadata.get("allow_inferred_groups", False)
    if not isinstance(infer, bool):
        raise ValueError("metadata.allow_inferred_groups 必须是布尔值 true 或 false。")
    if not info and not infer:
        raise ValueError("请填写 metadata.sample_info 明确分组；确定末尾数字是重复号时才可设置 metadata.allow_inferred_groups: true。")
    records, extras, duplicates = {}, [], 0
    if info:
        with info.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns = reader.fieldnames or []
            if not {"sample_id", "condition"}.issubset(columns):
                raise ValueError("样本信息表须用真正 TAB 分隔，包含 sample_id、condition。")
            if len(set(columns)) != len(columns) or any(not c for c in columns):
                raise ValueError("样本信息表列名不能为空或重复。")
            if ("read1" in columns) != ("read2" in columns):
                raise ValueError("read1、read2 两列必须同时提供。")
            if any(c not in columns for c in within):
                raise ValueError("样本信息表缺少 compare_within 列：" + ", ".join(c for c in within if c not in columns))
            extras = [c for c in columns if c not in ("sample_id", "read1", "read2", "condition")]
            for line, row in enumerate(reader, 2):
                if None in row or any(v is None for v in row.values()):
                    raise ValueError(f"样本信息表第 {line} 行的列数与表头不同。")
                row = {k: v.strip() for k, v in row.items()}
                if not any(row.values()):
                    continue
                for key in ("sample_id", "condition"):
                    if row[key].upper() in ("NA", "NULL", "NAN"):
                        raise ValueError(f"第 {line} 行 {key} 不能是缺失值。")
                    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", row[key]):
                        raise ValueError(f"第 {line} 行 {key} 需使用字母/数字/下划线/点/短横线，且以字母或数字开头。")
                sample = row["sample_id"]
                if sample in records:
                    if records[sample] != row:
                        raise ValueError(f"样本 {sample} 的重复记录信息矛盾。")
                    duplicates += 1
                else:
                    records[sample] = row
        if not records:
            raise ValueError("样本信息表没有样本。")
    elif within:
        raise ValueError("compare_within 需要信息表中的实验列，请填写 metadata.sample_info。")

    # 02 只有未明确填写 read1/read2 的样本才按后缀寻找文件。
    # 递归发现同名文件时不任意选择；仅有 R2 的样本也会被检查。
    discover = not info or any(not r.get("read1") and not r.get("read2") for r in records.values())
    files = {}
    raw = None
    if discover:
        value = args.raw_dir if args.raw_dir is not None else config.get("raw_dir")
        if not value:
            raise ValueError("自动寻找 FASTQ 需要 raw_dir 或 --raw-dir。")
        raw = path(value)
        if not raw.is_dir():
            raise ValueError(f"原始数据目录不存在：{raw}")
        for file in raw.rglob("*"):
            if file.name.endswith(suffixes) and file.is_file():
                files.setdefault(file.name, set()).add(file.resolve())
        if not info:
            ids = {name[:-len(s)] for name in files for s in suffixes if name.endswith(s)}
            # 仅在显式授权后解析“组名-重复号”或“组名_重复号”，不猜测连续末尾数字的含义。
            prefixes, replicate_ids = {}, set()
            for sample in sorted(ids):
                match = re.fullmatch(r"([A-Za-z0-9][A-Za-z0-9_.-]*?)[-_]([0-9]+)", sample)
                if not match or match[1].endswith(("-", "_")) or match[1].upper() in ("NA", "NULL", "NAN"):
                    raise ValueError(f"{sample} 无法安全解析组名和重复号，请填写 metadata.sample_info。")
                group = match[1].replace("-", "_")
                if prefixes.setdefault(group, match[1]) != match[1]:
                    raise ValueError(f"{prefixes[group]} 与 {match[1]} 推断为相同分组，请填写 metadata.sample_info。")
                key = group, int(match[2])
                if key in replicate_ids:
                    raise ValueError(f"{sample} 的组名和重复号与其他样本相同，请填写 metadata.sample_info。")
                replicate_ids.add(key)
                records[sample] = {"sample_id": sample, "condition": group}
            print("警告：已按文件名推断分组，请确认末尾数字表示生物学重复，不能是时间、剂量或技术重复。", file=sys.stderr)
            if not records:
                raise ValueError(f"目录中未找到指定后缀的双端 FASTQ：{raw}")
    errors, samples = [], []
    for sample, row in records.items():
        explicit = (row.get("read1", ""), row.get("read2", ""))
        if bool(explicit[0]) != bool(explicit[1]):
            errors.append(f"{sample}：read1、read2 必须同时填写，或同时留空按后缀寻找。")
            continue
        reads = []
        for mate, (value, suffix) in enumerate(zip(explicit, suffixes), 1):
            candidates = [path(value)] if value else sorted(files.get(sample + suffix, []))
            if not candidates or not candidates[0].is_file():
                expected = path(value) if value else raw / (sample + suffix)
                errors.append(f"{sample}：缺失 R{mate} 文件：{expected}")
            elif len(candidates) > 1:
                errors.append(f"{sample}：R{mate} 存在多个同名候选文件，请在表中明确 read1/read2："
                              + ", ".join(map(str, candidates)))
            else:
                reads.append(str(candidates[0]))
        if len(reads) == 2:
            samples.append(dict(row, read1=reads[0], read2=reads[1]))
    if errors:
        raise ValueError("\n".join(errors))
    if set(records) & {"genes", "gene_id"}:
        raise ValueError("sample_id 不能使用保留名称 genes、gene_id。")
    validate_sample_reads(samples, path)

    # 03 condition 是实际分组；指定 compare_within 时，每组须有唯一的匹配条件。
    samples.sort(key=lambda r: (natural(r["condition"]), r["condition"], natural(r["sample_id"]), r["sample_id"]))
    groups = sorted({r["condition"] for r in samples}, key=lambda g: (natural(g), g))
    strata = {}
    for row in samples:
        if any(not row[c] for c in within):
            raise ValueError(f"{row['sample_id']} 的 compare_within 列不能为空。")
        key = tuple(row[c] for c in within)
        group = row["condition"]
        if group in strata and strata[group] != key:
            raise ValueError(f"condition {group} 对应多个 compare_within 组合；请拆成不同分组。")
        strata[group] = key
    if not info and len(groups) < 2:
        raise ValueError("文件名规则仅得到一个分组，无法判断实验比较；请填写 metadata.sample_info 和 condition。")
    # 明确指定的主比较只保留所列方向。其他项目可沿用双向自动比较。
    primary = metadata.get("primary_pairs", [])
    additional = metadata.get("extra_comparisons", [])
    for key, requested in (("primary_pairs", primary), ("extra_comparisons", additional)):
        if not isinstance(requested, list):
            raise ValueError(f"{key} 应为两组名称的列表，例如 [[Shoot_Salt_6d, Shoot_CK_0h]]。")
        for pair in requested:
            if (not isinstance(pair, list) or len(pair) != 2 or pair[0] == pair[1]
                    or any(not isinstance(g, str) or g not in strata for g in pair)):
                raise ValueError(f"{key} 必须明确指定两个不同的已有 condition：{pair}")
    if primary and additional:
        raise ValueError("primary_pairs 与 extra_comparisons 不能同时使用。")
    if primary and len({frozenset(pair) for pair in primary}) != len(primary):
        raise ValueError("primary_pairs 不能重复或同时指定正反方向。")
    if any(strata[a] != strata[b] for a, b in primary):
        raise ValueError("primary_pairs 不能违反 compare_within 指定的匹配条件。")
    pairs = (list(map(tuple, primary)) if primary else
             [(a, b) for a, b in permutations(groups, 2) if strata[a] == strata[b]])
    automatic_count = len(pairs)
    # 额外比较绕过 compare_within，但必须明确两个已有 condition；仍保留双向结果。
    for pair in additional:
        pairs.extend((tuple(pair), tuple(reversed(pair))))
    pairs = list(dict.fromkeys(pairs))
    contrasts = [{"contrast_id": f"{a}_vs_{b}", "factor": "condition", "numerator": a, "denominator": b} for a, b in pairs]
    labels = {}
    for row in contrasts:
        label = row["contrast_id"]
        if label in labels:
            raise ValueError(f"比较名 {label} 对应不同分组对：{labels[label]} 与 "
                             f"{(row['numerator'], row['denominator'])}；请修改 condition 名称。")
        labels[label] = (row["numerator"], row["denominator"])
    members = {g: [r["sample_id"] for r in samples if r["condition"] == g] for g in groups}
    group_rows = [{"condition": g, "sample_count": len(members[g]), "sample_ids": ",".join(members[g])} for g in groups]
    outputs = [(path(config.get("samples", "samples.tsv")), ("sample_id", "read1", "read2", "condition", *extras), samples),
               (path(config.get("contrasts", "contrasts.tsv")), ("contrast_id", "factor", "numerator", "denominator"), contrasts),
               ((project / "metadata/groups.tsv").resolve(), ("condition", "sample_count", "sample_ids"), group_rows)]
    destinations = [item[0] for item in outputs]
    protected = {config_file, info} | {Path(r[k]) for r in samples for k in ("read1", "read2")}
    def identity(file):
        if file.exists():
            stat = file.stat()
            return stat.st_dev, stat.st_ino
        return file
    protected_ids = {identity(file) for file in protected if file is not None}
    output_ids = {identity(file) for file in destinations}
    if len(output_ids) != len(destinations) or output_ids & protected_ids:
        raise ValueError("输出路径不能相互重复，也不能覆盖 config.yaml、原样本信息表或 FASTQ（含硬链接）。")

    # 04 先完成配对和比较检查；dry-run 只展示，不创建目录或写表。
    print(f"样本数：{len(samples)}；分组数：{len(groups)}；比较数：{len(contrasts)}")
    print(f"分组来源：{info if info else '文件名末尾重复号规则'}；合并完全重复记录：{duplicates} 条")
    print(f"基础比较：{automatic_count}；额外新增方向：{len(pairs) - automatic_count}；匹配列：{within}")
    if primary:
        print("如需跨主比较 BH 校正，请将这些比较 ID 填入 differential_expression.primary_comparisons。")
    if any(len(ids) < 2 for ids in members.values()):
        print("警告：存在单样本分组，正式差异分析前须补充独立生物学重复。", file=sys.stderr)
    print("比较方向：numerator / denominator，正 log2FC 表示 numerator 更高。")
    for group in groups:
        print(f"  {group}\t{len(members[group])} 个样本\t{', '.join(members[group])}")
    for row in contrasts[:20]:
        print(f"  比较：{row['contrast_id']}")
    if len(contrasts) > 20:
        print(f"  另有 {len(contrasts) - 20} 条比较，生成后见 contrasts.tsv。")
    for destination, fields, rows in outputs:
        print(f"{'计划输出' if args.dry_run else '输出'}：{destination}")
        if not args.dry_run:
            destination.parent.mkdir(parents=True, exist_ok=True)
            with destination.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)

try:
    main()
except (OSError, ValueError, yaml.YAMLError) as error:
    print(f"[ERROR] {error}", file=sys.stderr)
    raise SystemExit(1)
