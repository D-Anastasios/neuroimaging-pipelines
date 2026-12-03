#!/bin/bash
# =============================================================================
# step1_submit_fmriprep_vanilla.sh
# Submit vanilla fMRIPrep (raw BIDS, no multi-echo outputs, no tedana) as one
# throttled SLURM array.
#
# Usage:
#   bash step1_submit_fmriprep_vanilla.sh                    # all subjects in data/bids
#   bash step1_submit_fmriprep_vanilla.sh sub-C01 sub-C02    # selected subjects
#   bash step1_submit_fmriprep_vanilla.sh --max-parallel 6   # throttle (default 16)
#   bash step1_submit_fmriprep_vanilla.sh --dry-run          # list only, no submission
#
# Skips: subjects already finished, subjects with an incomplete output folder
# (move it aside first), and the subjects in HOLD.
#
# Date:   14/11/2026
# Project: Tiger
# =============================================================================

set -euo pipefail

# --- Paths -------------------------------------------------------------------
STUDY="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
BIDS_DIR="${STUDY}/data/bids"
OUT_DIR="${BIDS_DIR}/derivatives/fmriprep_vanilla"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FMRIPREP_SCRIPT="${SCRIPT_DIR}/step1_fmriprep_vanilla.sh"
LIST_DIR="${SCRIPT_DIR}/_lists"

# Held out until the raw data are tidied at the source and resynced:
#   sub-G02: stale fmap acq-gamblingTasks_* also claims the gambling runs
#   sub-G14: stale ses-S02/ (tasks merged into ses-S01) + unlabelled fmap files
HOLD=()

# --- Parse arguments ----------------------------------------------------------
MAX_PARALLEL=16
DRY_RUN=0
SUBJECTS=()

while [ "$#" -gt 0 ]; do
    case "$1" in
        --max-parallel) MAX_PARALLEL="$2"; shift 2 ;;
        --dry-run)      DRY_RUN=1; shift ;;
        sub-*)          SUBJECTS+=("$1"); shift ;;
        *) echo "ERROR: unknown argument '$1'"; exit 1 ;;
    esac
done

# --- Sanity checks ------------------------------------------------------------
if [ ! -f "${FMRIPREP_SCRIPT}" ]; then
    echo "ERROR: Cannot find ${FMRIPREP_SCRIPT}"
    exit 1
fi

if [ ! -d "${BIDS_DIR}" ]; then
    echo "ERROR: BIDS directory not found: ${BIDS_DIR}"
    exit 1
fi

mkdir -p "${SCRIPT_DIR}/_slurm_logs" "${LIST_DIR}"

# --- Determine subject list ---------------------------------------------------
if [ "${#SUBJECTS[@]}" -eq 0 ]; then
    cd "${BIDS_DIR}"
    SUBJECTS=(sub-[CG][0-9][0-9])     # excludes sub-C01test
fi

echo "BIDS dir:   ${BIDS_DIR}"
echo "Output dir: ${OUT_DIR}"
echo "Subjects:   ${#SUBJECTS[@]}"
echo ""

# --- Select subjects ----------------------------------------------------------
to_run=()
done_n=0
skipped=0

for subject in "${SUBJECTS[@]}"; do
    if [[ ! "${subject}" =~ ^sub-[CG][0-9]{2}$ ]]; then
        echo "SKIP  ${subject} — not a study subject id"
        skipped=$((skipped + 1))
        continue
    fi

    if [ ! -d "${BIDS_DIR}/${subject}" ]; then
        echo "SKIP  ${subject} — not in ${BIDS_DIR}"
        skipped=$((skipped + 1))
        continue
    fi

    if [[ " ${HOLD[*]} " == *" ${subject} "* ]]; then
        echo "HOLD  ${subject} — raw data need tidying first (see HOLD in this script)"
        skipped=$((skipped + 1))
        continue
    fi

    if [ -d "${OUT_DIR}/${subject}" ]; then
        if [ -f "${OUT_DIR}/${subject}.html" ] && \
           ! compgen -G "${OUT_DIR}/${subject}/log/*/crash*" > /dev/null; then
            echo "DONE  ${subject}"
            done_n=$((done_n + 1))
        else
            echo "SKIP  ${subject} — incomplete output in fmriprep_vanilla/ (running, or move it aside to rerun)"
            skipped=$((skipped + 1))
        fi
        continue
    fi

    to_run+=("${subject}")
done

echo ""
echo "=== Summary ==="
echo "To submit: ${#to_run[@]}"
echo "Done:      ${done_n}"
echo "Skipped:   ${skipped}"

if [ "${#to_run[@]}" -eq 0 ]; then
    echo "Nothing to submit."
    exit 0
fi

if [ "${DRY_RUN}" -eq 1 ]; then
    echo ""
    echo "Dry run — would submit: ${to_run[*]}"
    exit 0
fi

# --- Submit one throttled array -----------------------------------------------
LIST_FILE="${LIST_DIR}/subjects_$(date +%Y%m%d_%H%M%S).txt"
printf '%s\n' "${to_run[@]}" > "${LIST_FILE}"

echo ""
echo "Subject list: ${LIST_FILE}"
sbatch --array=1-${#to_run[@]}%${MAX_PARALLEL} "${FMRIPREP_SCRIPT}" "${LIST_FILE}"

echo ""
echo "Monitor with:"
echo "  squeue -u \$USER -n fmriPrepVan"
echo "  cat ${SCRIPT_DIR}/fmriprep_results.tsv"
