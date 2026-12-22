#!/usr/bin/env bash
# Publication pathway figures (v26 --pathway-pub-only).
# Prepare .venv_pathway_pub with scripts/pathway_pub/install_pathway_pub_env.sh.
# Set the partition and paths, then create <project>/logs before sbatch opens its files.
# Reads the paired tables under results/pathways/ and saves figures in results/pathways_pub/.
# Does not start Pathview, Snakemake, or a KEGG network call.
#SBATCH --job-name=pathway_pub
#SBATCH --partition=your_partition
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/path/to/project/logs/slurm_pathway_pub_%j.out
#SBATCH --error=/path/to/project/logs/slurm_pathway_pub_%j.err

set -euo pipefail
# Optional site profile. Comment out if your cluster does not use /etc/profile.
set +u
source /etc/profile
set -u

# Fill these with the workflow template directory and your analysis project directory.
TPL=/path/to/plant-rnaseq-pipeline
PROJ=/path/to/project
export MPLBACKEND=Agg
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mplconfig_${SLURM_JOB_ID:-$$}"
mkdir -p "$MPLCONFIGDIR" "$PROJ/logs"

STATUS=$PROJ/logs/run_status_pathway_pub.txt
START=$(date '+%F %T %z')
{
  echo "JOB_ID=${SLURM_JOB_ID:-NA}"
  echo "HOST=$(hostname)"
  echo "NODELIST=${SLURM_NODELIST:-NA}"
  echo "START=${START}"
  echo "STATUS=RUNNING"
  echo "MODE=pathway-pub-only"
} > "$STATUS"

set +e
bash "$TPL/run.sh" --config "$PROJ/config.yaml" --pathway-pub-only \
  --input-dir "$PROJ/results/pathways" \
  --output-dir "$PROJ/results/pathways_pub"
EXIT=$?
set -e
END=$(date '+%F %T %z')
{
  echo "JOB_ID=${SLURM_JOB_ID:-NA}"
  echo "HOST=$(hostname)"
  echo "NODELIST=${SLURM_NODELIST:-NA}"
  echo "START=${START}"
  echo "END=${END}"
  echo "STATUS=$([[ $EXIT -eq 0 ]] && echo COMPLETED || echo FAILED)"
  echo "EXIT=${EXIT}"
  echo "MODE=pathway-pub-only"
} > "$STATUS"
exit $EXIT
