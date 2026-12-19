#!/usr/bin/env python3
"""每转录本累加全部 CDS 长度；每基因选择总长度最大者，筛出其完整 GFF3。"""
import argparse
import re


def is_transcript(feature):
    return feature.lower().endswith(("rna", "transcript"))


def gtf_genes(path, features=("exon",)):
    """从实际参与计数的 GTF 记录建立 transcript_id → gene_id 映射。"""
    genes = {}
    attribute = re.compile(r'(?:^|;)\s*(gene_id|transcript_id)\s+(?:"([^"]*)"|([^;\s]+))\s*(?=;|$)')
    with open(path) as source:
        for line_number, line in enumerate(source, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{line_number} GTF 应有 9 列")
            if fields[2] not in features:
                continue
            ids = {}
            for key, quoted, bare in attribute.findall(fields[8]):
                value = quoted or bare
                if key in ids or not value:
                    raise ValueError(f"{path}:{line_number} {key} 重复或为空")
                ids[key] = value
            if len(ids) != 2:
                raise ValueError(f"{path}:{line_number} 缺少 gene_id 或 transcript_id")
            tid, gene = ids["transcript_id"], ids["gene_id"]
            previous = genes.setdefault(tid, gene)
            if previous != gene:
                raise ValueError(f"{path}:{line_number} 转录本 {tid} 对应多个 gene_id：{previous}、{gene}")
    return genes


def count_gene_ids(transcript_gene, coding, count_gtf):
    # 不按前缀猜测。既要避免拆散一个基因的异构体，也不能把多个基因误并。
    counts = gtf_genes(count_gtf)
    source_to_count, count_to_source = {}, {}
    for tid, source in transcript_gene.items():
        if tid not in counts:
            if tid in coding:
                raise ValueError(f"编码转录本 {tid} 未匹配到计数 GTF 的 exon")
            continue
        if not source:
            continue
        gene = counts[tid]
        if re.search(r"\s", gene):
            raise ValueError(f"gene_id {gene!r} 含空白，不能作为 FASTA ID")
        previous = source_to_count.setdefault(source, gene)
        if previous != gene:
            raise ValueError(f"源基因 {source} 对应多个计数 gene_id：{previous}、{gene}")
        previous = count_to_source.setdefault(gene, source)
        if previous != source:
            raise ValueError(f"计数 gene_id {gene} 重名，源基因为 {previous}、{source}")
    return source_to_count


def select_and_filter(input_path, table_path, output_path, count_gtf=None, source_gtf=None):
    # 第一遍保留原记录，建立 transcript_id → gene_id 关系；遇到内嵌 FASTA 就停止。
    records, transcript_gene = [], {}
    with open(input_path) as source:
        for line_number, line in enumerate(source, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{input_path}:{line_number} GFF3 应有 9 列")
            attrs = dict(part.strip().split("=", 1) for part in fields[8].split(";") if "=" in part)
            parents = attrs.get("Parent", "").split(",") if attrs.get("Parent") else []
            if is_transcript(fields[2]):
                tid = attrs.get("ID")
                if not tid or tid in transcript_gene or len(parents) > 1:
                    raise ValueError(f"{input_path}:{line_number} 转录本 {tid!r} 缺少 ID、重名或有多个 Parent")
                transcript_gene[tid] = parents[0] if parents else attrs.get("geneID")
            records.append((fields, attrs, parents))
    # GFF3 坐标含两端，所以每段长度为 end-start+1；不能只取最长的一个 CDS 片段。
    cds_length = {}
    for fields, attrs, parents in records:
        if fields[2] == "CDS":
            if not parents:
                raise ValueError(f"CDS {fields[0]}:{fields[3]}-{fields[4]} 缺少 Parent")
            for transcript in parents:
                if not transcript_gene.get(transcript):
                    raise ValueError(f"CDS 无法通过转录本 {transcript} 唯一匹配到基因")
                cds_length[transcript] = cds_length.get(transcript, 0) + int(fields[4]) - int(fields[3]) + 1
    if source_gtf:
        # gffread 转换时可能归并同名转录本，核对原文以免歧义被掩盖。
        original = gtf_genes(source_gtf, ("exon", "CDS"))
        for tid, gene in original.items():
            if transcript_gene.get(tid) != gene:
                raise ValueError(f"原始 GTF 的转录本 {tid} 转换后缺失或 gene_id 已改变：{gene}")
    gene_ids = count_gene_ids(transcript_gene, cds_length, count_gtf) if count_gtf else {}
    selected = {}
    # 同一基因比较各转录本 CDS 总长；长度并列时选择 ID 排序最前者，使结果稳定。
    for transcript in sorted(cds_length):
        gene = transcript_gene[transcript]
        previous = selected.get(gene)
        if previous is None or cds_length[transcript] > cds_length[previous]:
            selected[gene] = transcript
    keep_transcript = set(selected.values())
    with open(table_path, "w") as table:
        table.write("gene_id\ttranscript_id\tcds_length\n")
        # GFF3 结构仍按原始 ID/Parent 筛选。选择表、FASTA 和功能注释都用计数 ID。
        for gene, transcript in sorted((gene_ids.get(g, g), t) for g, t in selected.items()):
            table.write(f"{gene}\t{transcript}\t{cds_length[transcript]}\n")
    # 保留被选基因、转录本及其 exon/CDS 等子记录；共享子记录只保留被选 Parent。
    with open(output_path, "w") as output:
        output.write("##gff-version 3\n")
        for fields, attrs, parents in records:
            if fields[2] in {"gene", "pseudogene"}:
                if attrs["ID"] not in selected:
                    continue
            elif is_transcript(fields[2]):
                if attrs["ID"] not in keep_transcript:
                    continue
            else:
                kept = [parent for parent in parents if parent in keep_transcript]
                if not kept:
                    continue
                fields[8] = ";".join("Parent=" + ",".join(kept) if part.strip().startswith("Parent=") else part
                                     for part in fields[8].split(";"))
            output.write("\t".join(fields) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_gff3")
    parser.add_argument("selected_transcripts_tsv")
    parser.add_argument("output_longest_gff3")
    parser.add_argument("--count-gtf", help="以完整计数 GTF 中的 exon gene_id 命名所选基因")
    parser.add_argument("--source-gtf", help="GTF 输入时核对转换前的转录本与基因对应关系")
    args = parser.parse_args()
    try:
        select_and_filter(args.input_gff3, args.selected_transcripts_tsv, args.output_longest_gff3,
                          args.count_gtf, args.source_gtf)
    except ValueError as error:
        parser.error(str(error))
