#!/usr/bin/env python3
"""每转录本累加全部 CDS 长度；每基因选择总长度最大者，筛出其完整 GFF3。"""
import argparse


def is_transcript(feature):
    return feature.lower().endswith(("rna", "transcript"))


def select_and_filter(input_path, table_path, output_path):
    # 第一遍保留原记录，建立 transcript_id → gene_id 关系；遇到内嵌 FASTA 就停止。
    records, transcript_gene = [], {}
    with open(input_path) as source:
        for line in source:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            attrs = dict(part.strip().split("=", 1) for part in fields[8].split(";") if "=" in part)
            parents = attrs.get("Parent", "").split(",") if attrs.get("Parent") else []
            if is_transcript(fields[2]):
                transcript_gene[attrs["ID"]] = parents[0] if parents else attrs["geneID"]
            records.append((fields, attrs, parents))
    # GFF3 坐标含两端，所以每段长度为 end-start+1；不能只取最长的一个 CDS 片段。
    cds_length = {}
    for fields, attrs, parents in records:
        if fields[2] == "CDS":
            for transcript in parents:
                cds_length[transcript] = cds_length.get(transcript, 0) + int(fields[4]) - int(fields[3]) + 1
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
        for gene, transcript in sorted(selected.items()):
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
    args = parser.parse_args()
    select_and_filter(args.input_gff3, args.selected_transcripts_tsv, args.output_longest_gff3)
