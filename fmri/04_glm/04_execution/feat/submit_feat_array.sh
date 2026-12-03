#!/usr/bin/env bash
#SBATCH --job-name=feat
#SBATCH --time=24:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=8
#SBATCH --export=ALL
#SBATCH --output=slurm_%x_%A_%a.out
#SBATCH --error=slurm_%x_%A_%a.err

# -------------------------------------------------------------------------
# Script Name: submit_feat_array.sh
# Author:      Anastasios Dadiotis
# Created:     12/12/2025
# Last Modified: 12/12/2025
#
# Description:
#   Slurm job-array runner for FSL FEAT first-level analyses.
#
#   This script consumes a run-plan TSV created by:
#       plan_feat_runs.py
#
#   Each Slurm array task processes exactly one row of the plan:
#       feat <design.fsf>
#
#   The plan lives under a design bundle folder:
#       GLMs/gambling_task/feats/<design_id>/
#
#   Logs are stored neatly under:
#       GLMs/gambling_task/feats/<design_id>/_slurm_logs/feat/
#
#   Success / failure markers are written inside the FEAT output directory:
#       <outputdir>.feat/feat_done.ok
#       <outputdir>.feat/feat_failed.txt
#
# Requirements:
#   - A valid feat_run_plan.tsv (Milestone 1 must pass: RUN items only).
#   - FSL available. We force FSLDIR=/usr/local/fsl inside this job.
#
# Usage examples:
#
#   1) Test a single run (array task 1 only):
#       export DESIGN_ROOT=${TIGER_ROOT}/GLMs/gambling_task/feats/sanity_check_simple_tedana_set
#       sbatch --array=1-1 ${TIGER_ROOT}/code/04_glm/04_execution/feat/submit_feat_array.sh
#
#   2) Run all rows in the plan:
#       export DESIGN_ROOT=${TIGER_ROOT}/GLMs/gambling_task/feats/sanity_check_simple_tedana_set
#       N=$(($(wc -l < ${DESIGN_ROOT}/feat_run_plan.tsv) - 1))
#       sbatch --array=1-${N} ${TIGER_ROOT}/code/04_glm/04_execution/feat/submit_feat_array.sh
#
#   3) Override resources (Slurm CLI flags override SBATCH defaults):
#       export DESIGN_ROOT=...
#       N=$(($(wc -l < ${DESIGN_ROOT}/feat_run_plan.tsv) - 1))
#       sbatch --time=04:00:00 --mem=32G --cpus-per-task=12 --array=1-${N} submit_feat_array.sh
#
# Optional environment variables:
#   - DESIGN_ROOT (required):
#       Path to GLMs/gambling_task/feats/<design_id>
#   - PLAN_TSV (optional):
#       Path to plan TSV. Default: $DESIGN_ROOT/feat_run_plan.tsv
#
# Notes:
#   - The array range (1-N) must be specified at submission time.
#   - This script is intentionally generic and trusts design.fsf paths.
# -------------------------------------------------------------------------

#set -euo pipefail # strict mode
set -eEo pipefail # strict mode, but allow unset in certain contexts to get error messages

# ---- Slurm sanity checks ----
if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  echo "ERROR: SLURM_ARRAY_TASK_ID is not set (did you submit with --array?)" >&2
  exit 10
fi


# -----------------------------
# Required inputs
# -----------------------------
: "${DESIGN_ROOT:?ERROR: DESIGN_ROOT is not set. Example: export DESIGN_ROOT=/.../feats/<design_id>}"

PLAN_TSV="${PLAN_TSV:-${DESIGN_ROOT}/feat_run_plan.tsv}"

if [[ ! -d "$DESIGN_ROOT" ]]; then
  echo "ERROR: DESIGN_ROOT does not exist: $DESIGN_ROOT" >&2
  exit 2
fi

if [[ ! -f "$PLAN_TSV" ]]; then
  echo "ERROR: Plan TSV not found: $PLAN_TSV" >&2
  exit 2
fi

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  echo "ERROR: SLURM_ARRAY_TASK_ID is not set. This script must run as a Slurm array job." >&2
  exit 2
fi

# -----------------------------
# Clean logs under design root
# -----------------------------
LOG_DIR="${DESIGN_ROOT}/_slurm_logs/feat"
mkdir -p "$LOG_DIR"

LOG_OUT="${LOG_DIR}/feat_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.out"
LOG_ERR="${LOG_DIR}/feat_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.err"

# Tee all stdout/stderr into our clean log files (while still showing in Slurm logs)
exec > >(tee -a "$LOG_OUT") 2> >(tee -a "$LOG_ERR" >&2)

echo "=============================="
echo "FEAT Slurm array runner"
echo "Job ID:        ${SLURM_JOB_ID:-NA}"
echo "Array task:    ${SLURM_ARRAY_TASK_ID:-NA}"
echo "DESIGN_ROOT:   ${DESIGN_ROOT}"
echo "PLAN_TSV:      ${PLAN_TSV}"
echo "Logs:          ${LOG_OUT}"
echo "               ${LOG_ERR}"
echo "Host:          $(hostname)"
echo "Start time:    $(date)"
echo "=============================="

# -----------------------------
# Force FSL environment
# -----------------------------
export FSLDIR=/usr/local/fsl
# shellcheck source=/dev/null
source "${FSLDIR}/etc/fslconf/fsl.sh"
hash -r

if ! command -v feat >/dev/null; then
  echo "ERROR: feat not found on $(hostname) (FSLDIR=${FSLDIR}) -- this node has no usable FSL." >&2
  echo "       Nothing was run; resubmit excluding this node." >&2
  exit 3
fi
echo "FSLDIR:        ${FSLDIR}"
echo "feat:          $(command -v feat || echo NA)"
echo "imglob:        $(command -v imglob || echo NA)"
echo ""

# -----------------------------
# Read plan row for this task
# Plan header is line 1; data start at line 2.
# We map array index 1 -> line 2 (first data row).
# -----------------------------
LINE_NUM=$((SLURM_ARRAY_TASK_ID + 1))

row="$(awk -v ln="$LINE_NUM" 'NR==ln {print; exit}' "$PLAN_TSV" || true)"
if [[ -z "$row" ]]; then
  echo "ERROR: No plan row found for array task ${SLURM_ARRAY_TASK_ID} (line ${LINE_NUM})." >&2
  exit 2
fi

idx="$(echo "$row" | awk -F'\t' '{print $1}')"
status="$(echo "$row" | awk -F'\t' '{print $2}')"
reason="$(echo "$row" | awk -F'\t' '{print $3}')"
fsf_path="$(echo "$row" | awk -F'\t' '{print $4}')"
outputdir="$(echo "$row" | awk -F'\t' '{print $5}')"
feat_dir="$(echo "$row" | awk -F'\t' '{print $6}')"

echo "---- Plan row ----"
echo "idx:      $idx"
echo "status:   $status"
echo "reason:   $reason"
echo "fsf:      $fsf_path"
echo "outputdir:$outputdir"
echo "feat_dir: $feat_dir"
echo "------------------"
echo ""

# Safety: skip if plan says not to run (should not happen if Milestone 1 is clean)
if [[ "$status" == "SKIP_DONE" ]]; then
  echo "SKIP_DONE: success marker exists (per plan). Exiting."
  exit 0
fi
if [[ "$status" == "FAIL_CHECK" ]]; then
  echo "FAIL_CHECK (per plan): $reason" >&2
  exit 0
fi
if [[ "$status" != RUN* ]]; then
  echo "Unknown status '$status' — skipping to be safe." >&2
  exit 0
fi

# Basic file existence
if [[ ! -f "$fsf_path" ]]; then
  echo "ERROR: FSF does not exist: $fsf_path" >&2
  exit 1
fi

# Overwrite-style modes: remove existing .feat (if present)
if [[ "$status" == "RUN_OVERWRITE" || "$status" == "RUN_RERUN_FAILED" ]]; then
  echo "Removing existing FEAT directory (overwrite-style): $feat_dir"
  rm -rf "$feat_dir"
fi

mkdir -p "$(dirname "$feat_dir")"

# -----------------------------
# Run FEAT
# -----------------------------
echo "Running: feat $fsf_path"
set +e
feat "$fsf_path"
rc=$?
set -e

DONE_MARKER="${feat_dir}/feat_done.ok"
FAIL_MARKER="${feat_dir}/feat_failed.txt"

# "Success" criteria:
# - feat command exits 0
# - AND FEAT output directory exists
# (We intentionally do NOT require zstat1 to exist because depending on FEAT settings
#  and error stage, some outputs may be present while stats are incomplete.)
if [[ $rc -eq 0 ]] && [[ -d "$feat_dir" ]]; then
  echo "FEAT SUCCESS"
  rm -f "$FAIL_MARKER" || true
  date > "$DONE_MARKER"
  echo "Wrote: $DONE_MARKER"

  # Rank-deficiency warnings (Tiger preregistration sec. 8: record and REPORT
  # them, never exclude on them). FSL 6.0.7 prints "at least one EV is (close
  # to) a linear combination of the others" / "Design matrix is rank deficient".
  RANK_MARKER="${feat_dir}/rank_warning.txt"
  rm -f "$RANK_MARKER"
  rank_hits="$(grep -rIh -E "rank deficient|linear combination of the others" \
                 "${feat_dir}/logs" "${feat_dir}"/report*.html 2>/dev/null | sort -u | head -5 || true)"
  if [[ -n "$rank_hits" ]]; then
    printf '%s\n' "$rank_hits" > "$RANK_MARKER"
    echo "Rank-deficiency warning recorded (reported, not excluded): $RANK_MARKER"
  fi
  echo "End time: $(date)"
  exit 0
else
  echo "FEAT FAILED (rc=$rc)" >&2
  mkdir -p "$feat_dir" || true
  {
    echo "FEAT failed"
    echo "date: $(date)"
    echo "rc: $rc"
    echo "fsf: $fsf_path"
    echo "outputdir: $outputdir"
    echo "feat_dir: $feat_dir"
    echo ""
    echo "Tip: inspect FEAT logs:"
    echo "  ${feat_dir}/logs/"
  } > "$FAIL_MARKER"
  echo "Wrote: $FAIL_MARKER" >&2
  echo "End time: $(date)" >&2
  exit 1
fi
