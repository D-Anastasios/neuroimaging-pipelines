#!/bin/bash
#################################################
### run_warp_task.sh — SLURM array job: warp one tedana run to MNI
###
### Reads its row from PLAN_TSV using SLURM_ARRAY_TASK_ID.
### Runs antsApplyTransforms via Singularity (fMRIPrep container).
###
### Called by submit_warp_array.sh — not meant to be run directly.
###
### Author: Anastasios Dadiotis
### Date:   April 2026
#################################################

#SBATCH --job-name=warp_mni
#SBATCH --output=logs/warp_%A_%a.out
#SBATCH --error=logs/warp_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00

set -euo pipefail

# ============================================================================
# Config
# ============================================================================
SIMG="${SIF_DIR}/fmriprep_23.2.1.sif"
SPACE="MNI152NLin2009cAsym"

# ============================================================================
# Read row from plan TSV
# ============================================================================
if [ -z "${PLAN_TSV:-}" ]; then
  echo "ERROR: PLAN_TSV not set. This script should be called via submit_warp_array.sh."
  exit 1
fi

if [ -z "${SLURM_ARRAY_TASK_ID:-}" ]; then
  echo "ERROR: SLURM_ARRAY_TASK_ID not set. Submit as array job."
  exit 1
fi

LINE=$(awk -F'\t' -v id="${SLURM_ARRAY_TASK_ID}" 'NR>1 && $1==id' "${PLAN_TSV}" | tr -d '\r')

if [ -z "${LINE}" ]; then
  echo "ERROR: No row found for task_id=${SLURM_ARRAY_TASK_ID} in ${PLAN_TSV}"
  exit 1
fi

# Columns: task_id sub ses task run resolution tedana_dir ref_image xfm_bold_t1w xfm_t1w_mni output_file
SUB=$(echo "${LINE}" | cut -f2)
SES=$(echo "${LINE}" | cut -f3)
TASK=$(echo "${LINE}" | cut -f4)
RUN=$(echo "${LINE}" | cut -f5)
RESOLUTION=$(echo "${LINE}" | cut -f6)
TEDANA_DIR=$(echo "${LINE}" | cut -f7)
REFERENCE=$(echo "${LINE}" | cut -f8)
BOLD2T1W=$(echo "${LINE}" | cut -f9)
T1W2MNI=$(echo "${LINE}" | cut -f10)

# Output path depends on resolution
if [ "${RESOLUTION}" = "boldref" ]; then
  OUTPUT="${TEDANA_DIR}/desc-denoised_space-${SPACE}_bold.nii.gz"
elif [ "${RESOLUTION}" = "2mm" ]; then
  OUTPUT="${TEDANA_DIR}/desc-denoised_space-${SPACE}_res-2_bold.nii.gz"
else
  echo "ERROR: Unknown resolution '${RESOLUTION}'"
  exit 1
fi

INPUT="${TEDANA_DIR}/desc-denoised_bold.nii.gz"

# ============================================================================
# Info
# ============================================================================
echo "############################################################"
echo "# Warp tedana to MNI"
echo "# SLURM Job ID:     ${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
echo "# Subject:          ${SUB}"
echo "# Session:          ${SES}"
echo "# Task:             ${TASK}"
echo "# Run:              ${RUN:-none}"
echo "# Resolution:       ${RESOLUTION}"
echo "# Input:            ${INPUT}"
echo "# Reference:        ${REFERENCE}"
echo "# BOLD->T1w:        ${BOLD2T1W}"
echo "# T1w->MNI:         ${T1W2MNI}"
echo "# Output:           ${OUTPUT}"
echo "# Singularity:      ${SIMG}"
echo "############################################################"
echo

# ============================================================================
# Skip-if-done
# ============================================================================
if [ -f "${OUTPUT}" ]; then
  echo "Output already exists, skipping: ${OUTPUT}"
  exit 0
fi

# ============================================================================
# Validate inputs
# ============================================================================
for f in "${INPUT}" "${REFERENCE}" "${BOLD2T1W}" "${T1W2MNI}" "${SIMG}"; do
  if [ ! -f "${f}" ]; then
    echo "ERROR: Missing file: ${f}"
    exit 1
  fi
done

# ============================================================================
# Clean incomplete output (from previous crash)
# ============================================================================
rm -f "${OUTPUT}"

# ============================================================================
# Run antsApplyTransforms
# ============================================================================
echo "Running antsApplyTransforms..."
echo

singularity exec \
    -B /mnt/data:/mnt/data \
    -B /home:/home \
    "${SIMG}" \
    antsApplyTransforms \
        -e 3 \
        -d 3 \
        -i "${INPUT}" \
        -r "${REFERENCE}" \
        -o "${OUTPUT}" \
        -n LanczosWindowedSinc \
        -t "${T1W2MNI}" \
        -t "${BOLD2T1W}"

exitcode=$?

if [ ${exitcode} -eq 0 ] && [ -f "${OUTPUT}" ]; then
  echo
  echo "Done: ${SUB} ${TASK} run-${RUN:-none} [${RESOLUTION}]"
else
  rm -f "${OUTPUT}"
  echo
  echo "ERROR: antsApplyTransforms failed (exit code: ${exitcode})"
  exit 1
fi