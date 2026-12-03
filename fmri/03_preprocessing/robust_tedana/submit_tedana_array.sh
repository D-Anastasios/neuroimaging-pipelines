#!/bin/bash
#################################################
### submit_tedana_array.sh — Plan + submit robust-tedana array job
###
### Usage:
###   bash submit_tedana_array.sh                                            # all
###   bash submit_tedana_array.sh --subject sub-C01                          # one subject
###   bash submit_tedana_array.sh --subject sub-C01 sub-C02 sub-G07          # several, ONE array
###   bash submit_tedana_array.sh --subject sub-C01 --task SkewedGambling    # one task
###   bash submit_tedana_array.sh --subject sub-C01 --task SkewedGambling --run 01  # one run
###   bash submit_tedana_array.sh --status                                   # check completion
###
### Author: Anastasios Dadiotis
### Date:   April 2026
#################################################

set -euo pipefail

# ============================================================================
# Paths
# ============================================================================
SCRIPT_DIR="${TIGER_ROOT}/code/03_preprocessing/robust_tedana"
PLANNER="${SCRIPT_DIR}/plan_tedana_runs.py"
RUNNER="${SCRIPT_DIR}/run_tedana_task.sh"
# One plan file per submission. The array tasks read the plan when they START,
# so a shared file would be overwritten by the next submission while earlier
# tasks are still pending, and they would run the wrong subject's runs.
PLAN_DIR="${SCRIPT_DIR}/plans"
PLAN_TSV="${PLAN_DIR}/tedana_plan_$(date +%Y%m%d_%H%M%S)_$$.tsv"
LOG_DIR="${SCRIPT_DIR}/logs_outs_errors/tedana"
# Called directly instead of `conda activate`: activating from a shell where
# another env (e.g. base) is active runs its deactivate hooks, and a failing
# hook (mrtrix3's `unalias mrview`) aborts this script under set -e.
PYTHON="${CONDA_ROOT:-$HOME/miniconda3}/envs/crnlenv/bin/python"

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
    --subject)
      # one or more subjects, up to the next --flag
      shift
      SUBS=()
      while [[ $# -gt 0 && "$1" != --* ]]; do SUBS+=("$1"); shift; done
      [ "${#SUBS[@]}" -gt 0 ] || { echo "ERROR: --subject needs at least one subject"; exit 1; }
      PLANNER_ARGS+=("--subject" "${SUBS[@]}") ;;
    --task|--run)
      PLANNER_ARGS+=("$1" "$2")
      shift 2 ;;
    *)
      echo "Unknown argument: $1"; exit 1 ;;
  esac
done

# ============================================================================
# Status check only
# ============================================================================
if [ "${STATUS_ONLY}" = true ]; then
  "${PYTHON}" "${PLANNER}" "${PLANNER_ARGS[@]}"
  exit 0
fi

mkdir -p "${PLAN_DIR}"

# ============================================================================
# Generate plan
# ============================================================================
echo "========================================================================="
echo "Generating tedana run plan..."
echo "========================================================================="

"${PYTHON}" "${PLANNER}" "${PLANNER_ARGS[@]}" --output "${PLAN_TSV}"

# Count runs (exclude header)
TOTAL=$(tail -n +2 "${PLAN_TSV}" | wc -l)

if [ "${TOTAL}" -eq 0 ]; then
  echo "ERROR: No runs in plan. Nothing to submit."
  exit 1
fi

echo ""
echo "========================================================================="
echo "Submitting array job: ${TOTAL} tasks (array=0-$((TOTAL - 1)))"
echo "========================================================================="

# Ensure log directory exists
mkdir -p "${LOG_DIR}"

# Submit
sbatch \
  --array=0-$((TOTAL - 1))%20 \
  --export=PLAN_TSV="${PLAN_TSV}" \
  "${RUNNER}"

echo ""
echo "Monitor with:"
echo "  squeue -u \$USER -n tedana_me"
echo "  python ${PLANNER} --status"
echo ""
