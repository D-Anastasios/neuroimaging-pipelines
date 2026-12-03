#!/bin/bash
#################################################
### run_tedana_task.sh — SLURM array job for robust-tedana
###
### Called by submit_tedana_array.sh, not directly.
### Each array task processes one row from tedana_run_plan.tsv.
###
### Author: Anastasios Dadiotis
### Date:   April 2026
#################################################
#
#SBATCH --job-name=tedana_me
#SBATCH --output=logs/tedana_%A_%a.out
#SBATCH --error=logs/tedana_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=240:00:00

set -euo pipefail

# ============================================================================
# Paths & fixed parameters
# ============================================================================
PROJECT_ROOT="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
TEDANA_ROOT="${PROJECT_ROOT}/data/bids_mppca_denoised/derivatives/tedana"
DECISION_TREE="${PROJECT_ROOT}/code/03_preprocessing/robust_tedana/robust_tedana_2025.json"
TEDANA_BIN="${CONDA_ROOT:-$HOME/miniconda3}/envs/crnlenv/bin/tedana"

TES="13.4 34.42 55.44"
TEDPCA="0.875"            # variance threshold
ICA_METHOD="robustica"
N_ROBUST_RUNS=30

# Plan TSV (passed via --export from submit script)
PLAN_TSV="${PLAN_TSV:?ERROR: PLAN_TSV not set. Run via submit_tedana_array.sh}"

# ============================================================================
# Activate environment
# ============================================================================
source ${CONDA_ROOT:-$HOME/miniconda3}/etc/profile.d/conda.sh
conda activate crnlenv

# ============================================================================
# Read this task's row from the plan
# ============================================================================
# TSV columns: task_id  subject  session  task  run  prefix  func_dir
LINE=$(awk -F'\t' -v id="${SLURM_ARRAY_TASK_ID}" 'NR>1 && $1==id' "${PLAN_TSV}" | tr -d '\r')

if [ -z "${LINE}" ]; then
  echo "ERROR: No row for task_id=${SLURM_ARRAY_TASK_ID} in ${PLAN_TSV}"
  exit 1
fi

SUBJECT=$(echo "${LINE}" | cut -f2)
SESSION=$(echo "${LINE}" | cut -f3)
TASK=$(echo "${LINE}" | cut -f4)
RUN=$(echo "${LINE}" | cut -f5)
PREFIX=$(echo "${LINE}" | cut -f6)
FUNC_DIR=$(echo "${LINE}" | cut -f7)

# Output directory
OUT_DIR="${TEDANA_ROOT}/${SUBJECT}/${SESSION}/${PREFIX}"

# ============================================================================
# Header
# ============================================================================
echo "#########################################################################"
echo "# ROBUST TEDANA — ARRAY TASK ${SLURM_ARRAY_TASK_ID}"
echo "#########################################################################"
echo "# Job ID:    ${SLURM_JOB_ID} / array ${SLURM_ARRAY_TASK_ID}"
echo "# Subject:   ${SUBJECT}"
echo "# Task:      ${TASK}"
echo "# Run:       ${RUN:-single}"
echo "# Prefix:    ${PREFIX}"
echo "# TEs:       ${TES}"
echo "# tedpca:    ${TEDPCA} (variance)"
echo "# ICA:       ${ICA_METHOD}, ${N_ROBUST_RUNS} runs"
echo "# Tree:      ${DECISION_TREE}"
echo "# Output:    ${OUT_DIR}"
echo "# Started:   $(date)"
echo "#########################################################################"

# ============================================================================
# Skip if already done
# ============================================================================
if [ -f "${OUT_DIR}/desc-denoised_bold.nii.gz" ]; then
  echo "SKIP: desc-denoised_bold.nii.gz already exists. Exiting."
  exit 0
fi

# Clean incomplete previous attempt
if [ -d "${OUT_DIR}" ]; then
  echo "Removing incomplete output directory: ${OUT_DIR}"
  rm -rf "${OUT_DIR}"
fi

# ============================================================================
# Validate inputs
# ============================================================================
cd "${FUNC_DIR}"

ECHO1="${PREFIX}_echo-1_desc-preproc_bold.nii.gz"
ECHO2="${PREFIX}_echo-2_desc-preproc_bold.nii.gz"
ECHO3="${PREFIX}_echo-3_desc-preproc_bold.nii.gz"
MASK="${PREFIX}_desc-brain_mask.nii.gz"

for f in "${ECHO1}" "${ECHO2}" "${ECHO3}" "${MASK}"; do
  if [ ! -f "${f}" ]; then
    echo "ERROR: Missing file: ${FUNC_DIR}/${f}"
    exit 1
  fi
done

if [ ! -f "${DECISION_TREE}" ]; then
  echo "ERROR: Decision tree not found: ${DECISION_TREE}"
  exit 1
fi

# ============================================================================
# Run tedana
# ============================================================================
mkdir -p "${OUT_DIR}"

"${TEDANA_BIN}" \
  -d "${ECHO1}" "${ECHO2}" "${ECHO3}" \
  -e ${TES} \
  --mask "${MASK}" \
  --out-dir "${OUT_DIR}" \
  --tedpca "${TEDPCA}" \
  --ica-method "${ICA_METHOD}" \
  --n-robust-runs "${N_ROBUST_RUNS}" \
  --tree "${DECISION_TREE}" \
  --n-threads "${SLURM_CPUS_PER_TASK}"

exitcode=$?

# ============================================================================
# Summary
# ============================================================================
echo "#########################################################################"
if [ ${exitcode} -eq 0 ]; then
  echo "# SUCCESS — tedana completed for ${PREFIX}"
else
  echo "# FAILED  — exit code ${exitcode} for ${PREFIX}"
fi
echo "# Finished: $(date)"
echo "#########################################################################"

exit ${exitcode}
