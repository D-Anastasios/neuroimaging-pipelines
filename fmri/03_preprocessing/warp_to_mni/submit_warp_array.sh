#!/bin/bash
#################################################
### submit_warp_array.sh — Plan + submit warp-to-MNI array job
###
### Usage:
###   bash submit_warp_array.sh                                            # all
###   bash submit_warp_array.sh --subject sub-C01                          # one subject
###   bash submit_warp_array.sh --subject sub-C01 --task SkewedGambling    # one task
###   bash submit_warp_array.sh --subject sub-C01 --task SkewedGambling --run 01
###   bash submit_warp_array.sh --resolution 2mm                           # only 2mm
###   bash submit_warp_array.sh --status                                   # check completion
###
### Author: Anastasios Dadiotis
### Date:   April 2026
#################################################

set -euo pipefail

# ============================================================================
# Paths
# ============================================================================
SCRIPT_DIR="${TIGER_ROOT}/code/03_preprocessing/warp_to_mni"
PLANNER="${SCRIPT_DIR}/plan_warp_to_mni.py"
RUNNER="${SCRIPT_DIR}/run_warp_task.sh"
PLAN_TSV="${SCRIPT_DIR}/warp_run_plan.tsv"
LOG_DIR="${SCRIPT_DIR}/logs_outs_errors/warp"

PYTHON_BIN="${CONDA_ROOT:-$HOME/miniconda3}/envs/crnlenv/bin/python"

# ============================================================================
# Parse arguments (pass through to planner)
# ============================================================================
PLANNER_ARGS=()
STATUS_ONLY=false

while [[ $# -gt 0 ]]; do
  case "$1" in
    --status)
      STATUS_ONLY=true
      PLANNER_ARGS+=("--status")
      shift ;;
    --subject|--task|--run|--resolution)
      PLANNER_ARGS+=("$1" "$2")
      shift 2 ;;
    *)
      echo "Unknown argument: $1"
      exit 1 ;;
  esac
done

# ============================================================================
# Run planner
# ============================================================================
echo "========================================================================="
echo "Generating warp-to-MNI run plan..."
echo "========================================================================="

"${PYTHON_BIN}" "${PLANNER}" "${PLANNER_ARGS[@]}" --output "${PLAN_TSV}"

if $STATUS_ONLY; then
  exit 0
fi

# ============================================================================
# Count rows and submit
# ============================================================================
N_ROWS=$(tail -n +2 "${PLAN_TSV}" | wc -l)

if [ "${N_ROWS}" -eq 0 ]; then
  echo "Nothing to submit — all runs complete or no valid inputs."
  exit 0
fi

MAX_ID=$((N_ROWS - 1))

echo
echo "Submitting SLURM array: 0-${MAX_ID} (${N_ROWS} jobs, throttle %40)"
echo "Logs: ${LOG_DIR}/"

mkdir -p "${LOG_DIR}"

sbatch \
  --array="0-${MAX_ID}%40" \
  --export="PLAN_TSV=${PLAN_TSV}" \
  "${RUNNER}"

echo "========================================================================="
echo "Submission complete. Use --status to check progress."     