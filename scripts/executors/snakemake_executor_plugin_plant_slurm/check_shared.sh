#!/bin/bash
# One inexpensive check per node before job.prepare() can remove old products.
set -euo pipefail
probe=$1
root=$2
config=$3
pixi=$4
python=$5
tmp_dir=$6
if (( ${7:-0} > 0 )); then
    "$python" "$root/scripts/lib/slurm_memory.py" "$7" probe
fi
mkdir -p -- "$tmp_dir"
for file in "$root/Snakefile" "$root/pixi.lock" "$config"; do
    if [[ ! -r "$file" ]]; then
        echo "$SLURMD_NODENAME 无法读取 $file，请检查共享文件系统。" >&2
        exit 1
    fi
done
# srun sets the project as the working directory for all relative inputs.
while IFS= read -r -d '' file; do
    if [[ ! -r "$file" ]]; then
        echo "$SLURMD_NODENAME 无法读取流程输入 $file，请检查共享挂载和权限。" >&2
        exit 1
    fi
done < "$probe/inputs"
if [[ ! -x "$pixi" || ! -x "$python" || ! -w "$probe" || ! -w "$tmp_dir" ]]; then
    echo "$SLURMD_NODENAME 无法使用共享 Pixi、Python、项目目录或临时盘。" >&2
    exit 1
fi
printf '%s\n' "$SLURM_JOB_ID" > "$probe/ready/$SLURMD_NODENAME"
