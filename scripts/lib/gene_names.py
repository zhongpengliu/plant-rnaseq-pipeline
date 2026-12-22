"""Resolve display names against actual count IDs, without changing any scientific identifier."""
import argparse
import csv
import gzip
from pathlib import Path
import re
from urllib.parse import unquote

MISSING = {"", ".", "-", "NA", "N/A", "NULL", "NAN"}
GTF = re.compile(r'(?:^|;)\s*(gene_id|gene_name|gene_symbol)\s+(?:"([^"]*)"|([^;\s]+))\s*(?=;|$)')


def clean(text):
    value = " ".join(text.split())
    return "" if value.upper() in MISSING else value


def read_map(path):
    result = {}
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        fields = reader.fieldnames or []
        if (not {"gene_id", "gene_name"}.issubset(fields) or len(fields) != len(set(fields))
                or not all(fields)):
            raise ValueError(f"{path} 需要 gene_id 和 gene_name 列，表头不能为空或重复。")
        for row in reader:
            key = row["gene_id"]
            if (None in row or None in row.values() or not key or key != key.strip()
                    or key in result or not clean(row["gene_name"])):
                raise ValueError(f"{path} 第 {reader.line_num} 行有空名称、格式错误或重复的 gene_id。")
            result[key] = clean(row["gene_name"])
    if not result:
        raise ValueError(f"{path} 未提供 gene_id 和 gene_name 数据。")
    return result


def reference_names(path, wanted):
    """Accept gene-level attributes. A transcript Name never defines its parent's name."""
    with Path(path).open("rb") as stream:
        compressed = stream.read(2) == b"\x1f\x8b"
    resolved = {}
    with (gzip.open if compressed else open)(path, "rt", encoding="utf-8-sig") as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                continue
            attr = fields[8]
            if re.match(r"^\s*[^=;\s]+\s*=", attr):
                if fields[2].lower() not in {"gene", "pseudogene"}:
                    continue
                props = {k.strip(): unquote(v.strip()) for part in attr.split(";")
                         if "=" in part for k, v in [part.split("=", 1)]}
                keys = {props.get(k, "") for k in ("ID", "gene_id")}
                matched = keys & wanted
                if not matched:
                    matched = {k.removeprefix("gene:") for k in keys} & wanted
                candidates = ("gene_name", "gene_symbol", "gene", "Name")
            else:
                if "gene_name" not in attr and "gene_symbol" not in attr:
                    continue
                props = {k: a or b for k, a, b in GTF.findall(attr)}
                matched = {props.get("gene_id", "")} & wanted
                candidates = ("gene_name", "gene_symbol")
            for key in matched:
                if len(matched) > 1:
                    resolved[key] = None
                    continue
                for field in candidates:
                    name = clean(props.get(field, ""))
                    if name and name != key:
                        if resolved.setdefault(key, name) != name:
                            resolved[key] = None
                        break
    return resolved


def write_names(counts, annotation, mapping, out):
    with Path(counts).open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        if (next(rows, []) or [""])[0] != "gene_id":
            raise ValueError("计数矩阵的第一列需要是 gene_id。")
        ids = [row[0] for row in rows if row]
    if not ids or "" in ids or len(ids) != len(set(ids)):
        raise ValueError("计数矩阵的 gene_id 不能为空或重复。")
    overrides = read_map(mapping) if mapping else {}
    if overrides and not set(ids).intersection(overrides):
        raise ValueError("volcano.gene_names 与计数矩阵没有共同的 gene_id，请检查物种及 ID 版本。")
    auto = reference_names(annotation, set(ids))
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with Path(out).open("w", encoding="utf-8", newline="") as stream:
        stream.write("gene_id\tgene_name\tsource\n")
        for key in ids:
            if key in overrides:
                name, source = overrides[key], "mapping"
            elif auto.get(key):
                name, source = auto[key], "reference"
            else:
                name = key
                source = "ambiguous_id" if key in auto else "gene_id"
            stream.write(f"{key}\t{name}\t{source}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for key in ("counts", "annotation", "out"):
        parser.add_argument("--" + key, required=True)
    parser.add_argument("--mapping")
    write_names(**vars(parser.parse_args()))
