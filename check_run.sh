#!/usr/bin/env bash
# 运行完成后的简单自检：用法 bash check_run.sh [项目目录]，默认当前目录。
P=${1:-.}
cd "$P" || exit 1
ok=1

# 1. 最近一次 Snakemake 运行是否 100% 完成
last=$(ls -t .snakemake/log/*.snakemake.log 2>/dev/null | head -1)
if [[ -z $last ]]; then
    echo "[失败] 没找到 .snakemake/log，可能还没运行"; exit 1
fi
echo "最近一次运行日志：$last"
if grep -q "(100%) done" "$last"; then
    echo "[通过] $(grep "steps (100%) done" "$last" | tail -1)"
elif grep -q "Nothing to be done" "$last"; then
    echo "[通过] 没有需要运行的任务（结果已是最新）"
else
    echo "[失败] 最近一次运行没有完成"; ok=0
fi

# 2. 最近一次运行里有没有报错
if grep -qE "Error in rule|WorkflowError|Exiting because" "$last"; then
    echo "[失败] 日志里有报错："
    grep -E "Error in rule" "$last" | sort -u
    ok=0
else
    echo "[通过] 最近一次运行没有报错"
fi

# 3. 关键结果文件是否存在且非空
n_samples=$(($(grep -cv '^[[:space:]]*$' samples.tsv) - 1))
files=(
    results/reference/genes.longest_cds.pep.fa
    results/qc/multiqc/multiqc_report.html
    results/quanti/genes.counts.tsv
    results/quanti/genes.tpm.tsv
    results/de/de_results.tsv
    results/de/pca.png
)
missing=0
for f in "${files[@]}"; do
    [[ -s $f ]] || { echo "[失败] 缺少或为空：$f"; missing=1; }
done
n_bam=$(ls results/aligned/*.bam 2>/dev/null | wc -l)
n_con=$(ls results/de/contrasts/*.tsv 2>/dev/null | wc -l)
n_want=$(($(grep -cv '^[[:space:]]*$' contrasts.tsv) - 1))
[[ $n_bam -eq $n_samples ]] || { echo "[失败] BAM 数 $n_bam，样本数 $n_samples"; missing=1; }
[[ $n_con -eq $n_want ]] || { echo "[失败] 比较结果数 $n_con，应为 $n_want"; missing=1; }
if [[ $missing -eq 0 ]]; then
    echo "[通过] 关键结果齐全：$n_bam 个 BAM，$n_con 个比较结果"
else
    ok=0
fi

echo
if [[ $ok -eq 1 ]]; then echo "结论：运行成功"; else echo "结论：有问题，看上面的 [失败] 项"; exit 1; fi
