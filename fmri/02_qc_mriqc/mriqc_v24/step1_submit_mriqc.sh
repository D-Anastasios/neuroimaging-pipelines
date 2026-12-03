#!/bin/bash
# =============================================================================
# step1_submit_mriqc.sh
# Submit MRIQC 24.0.2 (participant level, T1w + BOLD) on the raw BIDS data as
# one throttled SLURM array.
#
# Usage:
#   bash step1_submit_mriqc.sh                      # all subjects in data/bids
#   bash step1_submit_mriqc.sh sub-C01 sub-C02      # selected subjects
#   bash step1_submit_mriqc.sh --max-parallel 8     # throttle (default 12)
#   bash step1_submit_mriqc.sh --dry-run            # list only, no submission
#
# Skips subjects already finished (T1w report present, no crash files).
#
# Date:   16/11/2026
# Project: Tiger
# =============================================================================

set -euo pipefail

# --- Paths -------------------------------------------------------------------
STUDY="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
BIDS_DIR="${STUDY}/data/bids"
OUT_DIR="${BIDS_DIR}/derivatives/mriqc_24.0.2"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MRIQC_SCRIPT="${SCRIPT_DIR}/step1_mriqc_participant.sh"
LIST_DIR="${SCRIPT_DIR}/_lists"

# --- Parse arguments ----------------------------------------------------------
MAX_PARALLEL=12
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
if [ ! -f "${MRIQC_SCRIPT}" ]; then
    echo "ERROR: Cannot find ${MRIQC_SCRIPT}"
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

    if compgen -G "${OUT_DIR}/${subject}_*T1w.html" > /dev/null && \
       ! compgen -G "${OUT_DIR}/${subject}/log/*/crash*" > /dev/null; then
        echo "DONE  ${subject}"
        done_n=$((done_n + 1))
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
sbatch --array=1-${#to_run[@]}%${MAX_PARALLEL} "${MRIQC_SCRIPT}" "${LIST_FILE}"

echo ""
echo "Monitor with:"
echo "  squeue -u \$USER -o \"%.14i %.16j %.8T %.10M %R\"     # names show as mqc_<sub>"
echo "  cat ${SCRIPT_DIR}/mriqc_results.tsv"
