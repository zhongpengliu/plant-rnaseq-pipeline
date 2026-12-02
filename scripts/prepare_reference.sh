#!/usr/bin/env bash
# 项目补充：先选最长 CDS 转录本并筛 GFF，再由 gffread 拼接 CDS/翻译蛋白，最后统一为 gene_id。
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
genome= annotation= annotation_format=auto protein= protein_map= protein_id_type=transcript outdir=
while (($#)); do
    case "$1" in
        # 等号写法允许明确传入空值；例如未提供蛋白时 --protein=。
        --protein=*|--protein-map=*)
            key=${1%%=*}; key=${key#--}; key=${key//-/_}
            printf -v "$key" '%s' "${1#*=}"; shift ;;
        --genome|--annotation|--annotation-format|--protein|--protein-map|--protein-id-type|\
        --outdir)
            key=${1#--}; key=${key//-/_}; printf -v "$key" '%s' "$2"; shift 2 ;;
        -h|--help)
            echo 'Usage: prepare_reference.sh --genome FASTA --annotation GFF3/GTF --outdir DIR [--annotation-format auto|gtf|gff3] [--protein FILE --protein-map FILE --protein-id-type transcript|gene|protein]'
            exit 0 ;;
        *) echo "Unknown option: $1" >&2; exit 2 ;;
    esac
done
# 七个输出使用固定名称，调用时只需指定一个目录。
# 这些名称与 Snakefile 的 output 声明对应，完整 GTF 和代表蛋白仍分别供计数/注释使用。
mkdir -p -- "$outdir"
out_gtf="$outdir/genes.gtf"
out_selected_gff="$outdir/genes.longest_cds.gff3"
out_selected_gtf="$outdir/genes.longest_cds.gtf"
out_cds="$outdir/genes.longest_cds.fa"
out_protein="$outdir/genes.longest_cds.pep.fa"
out_transcript_map="$outdir/selected_transcripts.tsv"
out_map="$outdir/protein_selection.tsv"
work=$(mktemp -d "$outdir/.prepare_reference.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
copy_input() {
    if [[ $(od -An -tx1 -N2 "$1" | tr -d ' \n') == 1f8b ]]; then gzip -cd -- "$1" > "$2"
    else cp -- "$1" "$2"; fi
}
# 临时基因组副本让 gffread 的 .fai 写在临时目录，原参考文件保持原样。
copy_input "$genome" "$work/genome.fa"
copy_input "$annotation" "$work/input.annotation"
if [[ $annotation_format == auto ]]; then
    annotation_format=$(awk -F '\t' '!/^#/ && NF==9 {print ($9 ~ /gene_id "/ ? "gtf" : "gff3"); exit}' "$work/input.annotation")
fi
# GTF 输入先转换成 GFF3，统一用 ID/Parent 关系选择转录本。
selection_input="$work/input.annotation"
if [[ $annotation_format == gtf ]]; then
    gffread "$selection_input" -F --keep-exon-attrs -o "$work/input.gff3"
    selection_input="$work/input.gff3"
fi
python "$script_dir/gff_filter_longest.py" "$selection_input" "$out_transcript_map" "$out_selected_gff"
# gffread 从所选转录本拼接全部 CDS；未提供蛋白时同时整体翻译。
extract=(gffread "$out_selected_gff" -g "$work/genome.fa" -x "$work/cds.raw.fa")
if [[ -z $protein ]]; then extract+=(-y "$work/protein.raw.fa" -S); fi
"${extract[@]}"
# 原案例映射器按选择表将转录本序列 ID 改成同一 gene_id。
mapper=(perl "$script_dir/map_fasta_ids" --selected "$out_transcript_map")
"${mapper[@]}" --input "$work/cds.raw.fa" --output "$out_cds" --exact
protein_args=(--input "$work/protein.raw.fa" --exact)
if [[ -n $protein ]]; then
    copy_input "$protein" "$work/provided.fa"
    protein_args=(--input "$work/provided.fa" --id-type "$protein_id_type")
    if [[ -n $protein_map ]]; then
        copy_input "$protein_map" "$work/provided.tsv"
        protein_args+=(--protein-map "$work/provided.tsv")
    fi
fi
"${mapper[@]}" "${protein_args[@]}" --output "$out_protein" --protein-selection "$out_map"
# 计数使用完整注释；筛最长 CDS 只确定注释用的代表蛋白，不能删掉其他计数基因。
gffread "$work/input.annotation" -T -F --keep-exon-attrs -o "$out_gtf"
gffread "$out_selected_gff" -T -F --keep-exon-attrs -o "$out_selected_gtf"
