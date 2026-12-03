#!/bin/bash
# =============================================================================
# step3_submit_fmriprep_all.sh
# Submit fMRIPrep jobs for all subjects in bids_mppca_denoised/.
# Skips subjects that already have fmriprep_me output.
#
# Usage:
#   bash step3_submit_fmriprep_all.sh                # all subjects
#   bash step3_submit_fmriprep_all.sh sub-C01        # single subject
#
# Author: Anastasios Dadiotis
# Date:   30/03/2026
# Project: Tiger
# =============================================================================

set -euo pipefail

# --- Paths -------------------------------------------------------------------
WD="$(dirname "${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}")"
MY_STUDY="Tiger"
SESSION="S01"

BIDS_DIR="${WD}/${MY_STUDY}/data/bids_mppca_denoised"
DERIV_DIR="${BIDS_DIR}/derivatives"
FMRIPREP_ME_DIR="${DERIV_DIR}/fmriprep_me"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FMRIPREP_SCRIPT="${SCRIPT_DIR}/step3_fmriprep_tedana.sh"

# --- Sanity checks ------------------------------------------------------------
if [ ! -f "${FMRIPREP_SCRIPT}" ]; then
    echo "ERROR: Cannot find ${FMRIPREP_SCRIPT}"
    exit 1
fi

if [ ! -d "${BIDS_DIR}" ]; then
    echo "ERROR: BIDS directory not found: ${BIDS_DIR}"
    exit 1
fi

# Create log directory
mkdir -p "${SCRIPT_DIR}/_slurm_logs"

# --- Determine subject list ---------------------------------------------------
if [ "$#" -ge 1 ]; then
    SUBJECTS=("$@")
else
    cd "${BIDS_DIR}"
    SUBJECTS=(sub-*)
fi

echo "BIDS dir:  ${BIDS_DIR}"
echo "Subjects:  ${#SUBJECTS[@]}"
echo ""

# --- Housekeeping (once) ------------------------------------------------------
echo "Removing macOS hidden files (._*) ..."
find "${BIDS_DIR}" -name '._*' -delete 2>/dev/null || true

echo "Fixing permissions on derivatives ..."
chmod -R 770 "${DERIV_DIR}" 2>/dev/null || true
echo ""

# --- Submit per subject -------------------------------------------------------
submitted=0
skipped=0

for subject in "${SUBJECTS[@]}"; do
    # Skip if already processed
    if [ -d "${FMRIPREP_ME_DIR}/${subject}" ]; then
        echo "SKIP  ${subject} — already in fmriprep_me/"
        skipped=$((skipped + 1))
        continue
    fi

    # Fix fmap permissions
    fmap_dir="${BIDS_DIR}/${subject}/ses-${SESSION}/fmap"
    if [ -d "${fmap_dir}" ]; then
        chmod -R 770 "${fmap_dir}" 2>/dev/null || true
    fi

    echo "SUBMIT ${subject}"
    sbatch "${FMRIPREP_SCRIPT}" "${subject}" "${SESSION}" "${WD}" "${MY_STUDY}"
    submitted=$((submitted + 1))
done

echo ""
echo "=== Summary ==="
echo "Submitted: ${submitted}"
echo "Skipped:   ${skipped}"
echo "Total:     ${#SUBJECTS[@]}"
