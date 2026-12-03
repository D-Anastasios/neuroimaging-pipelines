#!/bin/bash
# =============================================================================
# step2_mriqc_group.sh
# MRIQC 24.0.2 group level: gathers every participant's quality metrics into
# group_T1w.{tsv,html} and group_bold.{tsv,html}.
# Run after all participant jobs have finished.
#
# Usage:
#   sbatch step2_mriqc_group.sh
#
# Date:   16/11/2026
# Project: Tiger
# =============================================================================

#SBATCH --job-name=mqc_group
#SBATCH --output=logs/mriqc_group_%j.out
#SBATCH --error=logs/mriqc_group_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --exclude=node10,node22

STUDY="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
DATA_DIRECTORY="${STUDY}/data"
MRIQC_SINGULARITY_IMG="${SIF_DIR}/mriqc_24.0.2.sif"
OUT_DERIV_DIR="mriqc_24.0.2"

echo "Job STARTED @ $(date)"

srun singularity run \
  --cleanenv \
  --bind "${DATA_DIRECTORY}:/data" \
  "${MRIQC_SINGULARITY_IMG}" \
  /data/bids "/data/bids/derivatives/${OUT_DERIV_DIR}" group \
  --modalities T1w bold \
  --no-sub \
  --notrack
exitcode=$?

echo "Job STOPPED @ $(date)"
echo "Exit code: ${exitcode}"
exit $exitcode
