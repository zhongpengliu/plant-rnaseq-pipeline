#!/bin/bash
# Alternative to direct submission via run.sh --slurm. Edit the directives
# and both paths first. Submit ONCE with sbatch, never with srun.
#SBATCH --job-name=rnaseq-multi
#SBATCH --partition=your_partition
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=256G
#SBATCH --time=24:00:00
#SBATCH --chdir=/path/to/project
#SBATCH --output=slurm-rnaseq-%j.log

set -euo pipefail
umask 077
TPL=/path/to/plant-rnaseq-pipeline
# Load site modules here if needed. The same Pixi binary, source, environments
# and project paths must be visible on all compute nodes.
: "${SLURM_JOB_NUM_NODES:?submit via sbatch}" "${SLURM_CPUS_PER_TASK:?set --cpus-per-task}"
: "${SLURM_MEM_PER_NODE:?set --mem to a positive whole number of GiB}"
if (( SLURM_MEM_PER_NODE < 1024 || SLURM_MEM_PER_NODE % 1024 != 0 )); then
    echo 'Use --mem=<integer>G in this template.' >&2
    exit 2
fi
# Remove --core-only for the full annotation workflow.
exec bash "$TPL/run.sh" --config "$PWD/config.yaml" --core-only --slurm \
    --nodes "$SLURM_JOB_NUM_NODES" --cpus-per-node "$SLURM_CPUS_PER_TASK" \
    --memory-gb-per-node "$((SLURM_MEM_PER_NODE / 1024))"
