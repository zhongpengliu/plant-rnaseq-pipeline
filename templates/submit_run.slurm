#!/bin/bash
# Single-node batch example. For multiple nodes see submit_multinode.slurm.
#SBATCH --job-name=rnaseq-local
#SBATCH --partition=your_partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=256G
#SBATCH --time=24:00:00
#SBATCH --chdir=/path/to/project
#SBATCH --output=slurm-rnaseq-%j.log

set -euo pipefail
umask 077
TPL=/path/to/plant-rnaseq-pipeline
: "${SLURM_CPUS_PER_TASK:?submit via sbatch}" "${SLURM_MEM_PER_NODE:?set --mem}"
if (( SLURM_MEM_PER_NODE < 1024 || SLURM_MEM_PER_NODE % 1024 != 0 )); then
    echo 'Use --mem=<integer>G in this template.' >&2
    exit 2
fi
# Example full run. Add --core-only to omit annotation and optional modules.
exec bash "$TPL/run.sh" --config "$PWD/config.yaml" --local \
    --cores "$SLURM_CPUS_PER_TASK" --memory-gb "$((SLURM_MEM_PER_NODE / 1024))"
