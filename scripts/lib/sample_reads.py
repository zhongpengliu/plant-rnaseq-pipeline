"""规范化样本表的双端 FASTQ 路径，检查重复样本名和重复使用的文件。"""
from pathlib import Path


def validate_sample_reads(samples, resolve_path):
    sample_ids = set()
    owners = {}
    for row in samples:
        sample = row.get("sample_id")
        if not sample or sample in sample_ids:
            raise ValueError(f"样本表中的 sample_id 为空或重复：{sample!r}")
        sample_ids.add(sample)
        for mate in ("read1", "read2"):
            if not row.get(mate):
                raise ValueError(f"{sample} 的 {mate} 路径为空。")
            path = Path(resolve_path(row[mate]))
            row[mate] = str(path)
            keys = [path]
            # 除软链接和相对路径外，也识别指向同一文件的硬链接。
            # 已有结果的下游分析允许原始数据离线，此时仍检查解析后的路径。
            try:
                info = path.stat()
            except OSError:
                pass
            else:
                if info.st_ino:
                    keys.append((info.st_dev, info.st_ino))
            label = f"{sample}.{mate}"
            for key in keys:
                if key in owners:
                    raise ValueError(f"FASTQ 重复使用：{owners[key]} 和 {label} 指向同一个文件（{path}）。")
                owners[key] = label
