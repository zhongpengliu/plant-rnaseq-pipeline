#!/usr/bin/env bash
# Generic Slurm template for the main RNA-seq workflow (Snakemake via run.sh).
# Copy this file, fill the placeholders, and submit from a login node.
# Pathview (--pathway-only or a full run that includes pathway figures) needs
# outbound access to KEGG on first use unless a local kegg_cache already exists.
# Prefer a login node or a partition with internet for Pathview; use
# templates/submit_pathway_pub.slurm on offline compute nodes afterwards.
#SBATCH --job-name=rnaseq
#SBATCH --partition=your_partition
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=/path/to/project/logs/slurm_rnaseq_%j.out
#SBATCH --error=/path/to/project/logs/slurm_rnaseq_%j.err

set -euo pipefail
set +u
source /etc/profile
set -u

TPL=/path/to/plant-rnaseq-pipeline
PROJ=/path/to/project
mkdir -p "$PROJ/logs"

# Example: full run. Replace with a --*-only mode if you are resuming a module.
bash "$TPL/run.sh" --config "$PROJ/config.yaml" --cores "${SLURM_CPUS_PER_TASK:-16}" --memory-gb 64
