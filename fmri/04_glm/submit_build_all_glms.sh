#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Script Name: submit_build_all_glms.sh
# Author:      Anastasios Dadiotis
#
# Description:
#   Cluster launcher for the GLM build pipeline -- the parallel counterpart of
#   build_all_glms.sh, which does the same work serially on the interactive
#   node (~100 min for 8 models).
#
#   It submits two Slurm stages and returns immediately:
#
#     1. one confounds job        (model-independent, built once)
#     2. a job ARRAY, one task per model, with
#        --dependency=afterok:<confounds job>
#
#   Every task runs run_glm_build_task.sh, which executes exactly the commands
#   build_all_glms.sh does: regressors -> designs (.fsf only) -> design QC.
#   FEAT is NOT run. Because each model writes to its own feats/<design_id>/
#   and QC/design_qc/<design_id>__<pipeline>/ tree, the models are safe to run
#   concurrently.
#
#   Wall time drops from ~100 min to roughly confounds + one model (~20 min),
#   and nothing runs on the interactive node.
#
# Usage:
#   bash submit_build_all_glms.sh                        # confounds + all 8 models
#   bash submit_build_all_glms.sh --skip-confounds       # confounds already built
#   bash submit_build_all_glms.sh --models glm01_moments_cue,glm03_moments_by_skew_sign
#   bash submit_build_all_glms.sh --subjects C01,C05     # regressors for a subset only
#   bash submit_build_all_glms.sh --pipeline mppca_optcom --confset motion12_acompcor5_tedorth  # Option 1
#   bash submit_build_all_glms.sh --pipeline vanilla      --confset motion12_acompcor5          # Option 2
#   bash submit_build_all_glms.sh --stage qc             # re-run one stage only
#   bash submit_build_all_glms.sh --dry-run              # print sbatch lines, submit nothing
#   bash submit_build_all_glms.sh --summary              # post-hoc results table
#   bash submit_build_all_glms.sh --keep-going           # build designs/QC even if
#                                                        # the regressor stage errors
#
#   Resource overrides:
#   bash submit_build_all_glms.sh --time 08:00:00 --mem 16G --cpus 4 --partition CPU
#
# Monitoring:
#   squeue -u $USER
#   sacct -j <jobid> --format=JobID,JobName%20,State,Elapsed,MaxRSS
# ---------------------------------------------------------------------------
set -uo pipefail

BASE="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
CODE=$BASE/code/04_glm
RSCRIPT=${CONDA_ROOT:-$HOME/miniconda3}/envs/r-env/bin/Rscript
PYTHON=${CONDA_ROOT:-$HOME/miniconda3}/envs/crnlenv/bin/python
WORKER=$CODE/run_glm_build_task.sh

CONFSET=simple_tedana_acompcor5
PIPELINE=robust_tedana
TASK=SkewedGambling
SESSION=S01
RUNS="run-01,run-02,run-03"

MODELS=(
  glm01_moments_cue
  glm02_moments_by_choice
  glm03_moments_by_skew_sign
  glm04_outcome_by_valence
  glm01_moments_cue_mumford_sug
  glm02_moments_by_choice_mumford_sug
  glm03_moments_by_skew_sign_mumford_sug
  glm04_outcome_by_valence_mumford_sug
)

# Slurm resources. Observed: confounds ~9 min, a model ~12 min, both
# single-threaded R/Python; these are generous ceilings, not estimates.
PARTITION=CPU
MODEL_TIME=04:00:00
CONF_TIME=02:00:00
MEM=8G
CPUS=2

SKIP_CONFOUNDS=0
SUBJECTS=""
STAGE=all
DRY_RUN=0
NO_DEPENDENCY=0
SUMMARY_ONLY=0
KEEP_GOING=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --skip-confounds) SKIP_CONFOUNDS=1; shift ;;
    --models)    IFS=',' read -r -a MODELS <<< "$2"; shift 2 ;;
    --subjects)  SUBJECTS="$2"; shift 2 ;;
    --pipeline)  PIPELINE="$2"; shift 2 ;;
    --confset)   CONFSET="$2"; shift 2 ;;
    --stage)     STAGE="$2"; shift 2 ;;   # all | confounds | regressors | designs | qc
    --partition) PARTITION="$2"; shift 2 ;;
    --time)      MODEL_TIME="$2"; shift 2 ;;
    --mem)       MEM="$2"; shift 2 ;;
    --cpus)      CPUS="$2"; shift 2 ;;
    --dry-run)   DRY_RUN=1; shift ;;
    --no-dependency) NO_DEPENDENCY=1; shift ;;
    --summary)   SUMMARY_ONLY=1; shift ;;
    --keep-going) KEEP_GOING=1; shift ;;
    -h|--help)   sed -n '2,45p' "$0"; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done

case "$STAGE" in
  all|confounds|regressors|designs|qc) ;;
  *) echo "ERROR: --stage must be all|confounds|regressors|designs|qc (got '$STAGE')" >&2; exit 2 ;;
esac

# ---------------------------------------------------------------------------
# --summary: post-hoc results table
#
# build_all_glms.sh prints this at the end of its serial loop. Here the jobs
# are still queued when the launcher returns, so it is a separate flag you run
# once the array has finished.
# ---------------------------------------------------------------------------
if [[ $SUMMARY_ONLY -eq 1 ]]; then
  echo "############################################################"
  echo "# SUMMARY"
  echo "############################################################"
  printf "%-42s %7s %7s %7s\n" "model" "runs" "FAIL" "WARN"
  for MODEL in "${MODELS[@]}"; do
    D="$BASE/QC/design_qc/${MODEL}_${CONFSET}__${PIPELINE}"
    TSV=$(ls -1d "$D"/*/design_qc.tsv 2>/dev/null | tail -1)
    if [[ -n "${TSV:-}" && -f "$TSV" ]]; then
      $PYTHON - "$TSV" "$MODEL" <<'PY'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t")
f = d["fails"].notna().sum() if "fails" in d else 0
w = d["warns"].notna().sum() if "warns" in d else 0
print(f"{sys.argv[2]:<42} {len(d):>7} {f:>7} {w:>7}")
PY
    else
      printf "%-42s %7s %7s %7s\n" "$MODEL" "-" "-" "-"
    fi
  done

  # Failure markers written by the worker, newest build only.
  LAST_LOG=$(ls -1d "$BASE"/GLMs/gambling_task/_build_logs/*/ 2>/dev/null | tail -1)
  if [[ -n "${LAST_LOG:-}" ]]; then
    echo
    echo "latest build: $LAST_LOG"
    FAILS=$(ls -1 "$LAST_LOG"/*.failed 2>/dev/null)
    if [[ -n "$FAILS" ]]; then
      echo "FAILED TASKS:"
      for F in $FAILS; do
        echo "  --- $(basename "$F") ---"
        sed 's/^/    /' "$F"
      done
    else
      echo "no .failed markers"
    fi
  fi
  echo
  echo "QC reports: $BASE/QC/design_qc/<design>__${PIPELINE}/latest.html"
  exit 0
fi

# ---------------------------------------------------------------------------
# Preflight
# ---------------------------------------------------------------------------
command -v sbatch >/dev/null || { echo "ERROR: sbatch not on PATH -- not a Slurm node?" >&2; exit 2; }
[[ -f "$WORKER" ]] || { echo "ERROR: worker script not found: $WORKER" >&2; exit 2; }
[[ -x "$RSCRIPT" ]] || { echo "ERROR: Rscript not executable: $RSCRIPT" >&2; exit 2; }
[[ -x "$PYTHON"  ]] || { echo "ERROR: python not executable: $PYTHON"  >&2; exit 2; }

# ---------------------------------------------------------------------------
# Log dir -- same layout as build_all_glms.sh, plus _slurm/ for the raw
# scheduler files. Slurm will NOT create the --output directory, so it has to
# exist before we submit.
# ---------------------------------------------------------------------------
# Minute granularity matches build_all_glms.sh, but two submissions inside the
# same minute would share a directory and mix their .ok/.failed markers, which
# --summary then reports as one run. Fall back to seconds if that happens.
LOG=$BASE/GLMs/gambling_task/_build_logs/$(date +%Y%m%d-%H%M)
[[ -e "$LOG" ]] && LOG=$BASE/GLMs/gambling_task/_build_logs/$(date +%Y%m%d-%H%M%S)
SLURM_LOG=$LOG/_slurm
MODELS_FILE=$LOG/models.txt
JOBS_TSV=$LOG/submitted_jobs.tsv

if [[ $DRY_RUN -eq 0 ]]; then
  mkdir -p "$SLURM_LOG"
  printf '%s\n' "${MODELS[@]}" > "$MODELS_FILE"
fi
N=${#MODELS[@]}

echo "logs      -> $LOG"
echo "models    -> $N: ${MODELS[*]}"
echo "confset   -> $CONFSET"
echo "pipeline  -> $PIPELINE"
echo "stage     -> $STAGE"
[[ $KEEP_GOING -eq 1 ]] && echo "keep-going-> on (later stages run on partial input)"
[[ -n "$SUBJECTS" ]] && echo "subjects  -> $SUBJECTS"
echo

# ---------------------------------------------------------------------------
# Environment handed to every task.
#
# These are exported here and carried over by --export=ALL rather than listed
# as --export=ALL,VAR=... : that list is comma-separated, so a value that
# itself contains commas (GLM_RUNS="run-01,run-02,run-03", or --subjects
# C01,C05) is silently truncated at the first comma and the rest is read as
# further variable NAMES. Slurm offers no escaping for this. Exporting into
# our own environment sidesteps it entirely.
# ---------------------------------------------------------------------------
export GLM_LOG_DIR="$LOG"
export GLM_BASE="$BASE"
export GLM_CODE="$CODE"
export GLM_RSCRIPT="$RSCRIPT"
export GLM_PYTHON="$PYTHON"
export GLM_CONFSET="$CONFSET"
export GLM_PIPELINE="$PIPELINE"
export GLM_TASK="$TASK"
export GLM_SESSION="$SESSION"
export GLM_RUNS="$RUNS"
export GLM_SUBJECTS="$SUBJECTS"
export GLM_KEEP_GOING="$KEEP_GOING"
export GLM_MODELS_FILE="$MODELS_FILE"

submit() {   # submit <label> <sbatch args...>; echoes the job id
  local label="$1"; shift
  if [[ $DRY_RUN -eq 1 ]]; then
    echo "[dry-run] $label:" >&2
    printf '  sbatch' >&2; printf ' %q' "$@" >&2; echo >&2
    echo "  exported to the job (via --export=ALL):" >&2
    env | grep '^GLM_' | sort | sed 's/^/    /' >&2
    echo "DRYRUN"
    return 0
  fi
  sbatch --parsable "$@"
}

# ---------------------------------------------------------------------------
# 1. CONFOUNDS -- one job, model-independent
# ---------------------------------------------------------------------------
CONF_ID=""
if [[ $SKIP_CONFOUNDS -eq 0 && ( $STAGE == all || $STAGE == confounds ) ]]; then
  export GLM_TASK_MODE=confounds
  export GLM_STAGES=confounds
  CONF_ID=$(submit "confounds" \
    --job-name=glm_conf \
    --partition="$PARTITION" \
    --time="$CONF_TIME" \
    --mem="$MEM" \
    --cpus-per-task="$CPUS" \
    --output="$SLURM_LOG/glm_conf_%j.out" \
    --error="$SLURM_LOG/glm_conf_%j.err" \
    --export=ALL \
    "$WORKER")
  rc=$?
  if [[ $rc -ne 0 || -z "$CONF_ID" ]]; then
    echo "ERROR: failed to submit the confounds job (rc=$rc)" >&2
    exit 1
  fi
  echo "confounds job : $CONF_ID"
else
  echo "confounds job : skipped"
fi

# ---------------------------------------------------------------------------
# 2. MODELS -- one array task each, gated on the confounds job
#
# afterok (not afterany): if confounds fails, the model tasks stay in
# DependencyNeverSatisfied rather than building designs against stale or
# half-written confound files.
# ---------------------------------------------------------------------------
if [[ $STAGE == confounds ]]; then
  echo "stage=confounds: no model array submitted"
  ARRAY_ID=""
else
  DEP_ARG=()
  if [[ -n "$CONF_ID" && "$CONF_ID" != "DRYRUN" && $NO_DEPENDENCY -eq 0 ]]; then
    DEP_ARG=(--dependency="afterok:$CONF_ID")
  elif [[ "$CONF_ID" == "DRYRUN" && $NO_DEPENDENCY -eq 0 ]]; then
    DEP_ARG=(--dependency="afterok:<confounds job id>")
  fi

  export GLM_TASK_MODE=model
  export GLM_STAGES="$STAGE"
  ARRAY_ID=$(submit "models" \
    --job-name=glm_build \
    --partition="$PARTITION" \
    --time="$MODEL_TIME" \
    --mem="$MEM" \
    --cpus-per-task="$CPUS" \
    --array="1-$N" \
    --output="$SLURM_LOG/glm_build_%A_%a.out" \
    --error="$SLURM_LOG/glm_build_%A_%a.err" \
    --export=ALL \
    "${DEP_ARG[@]}" \
    "$WORKER")
  rc=$?
  if [[ $rc -ne 0 || -z "$ARRAY_ID" ]]; then
    echo "ERROR: failed to submit the model array (rc=$rc)" >&2
    [[ -n "$CONF_ID" && "$CONF_ID" != "DRYRUN" ]] && \
      echo "       the confounds job $CONF_ID is still queued; scancel it if you do not want it." >&2
    exit 1
  fi
  echo "glm array job : ${ARRAY_ID}_[1-$N]${DEP_ARG:+  (${DEP_ARG[0]#--dependency=})}"
fi

if [[ $DRY_RUN -eq 1 ]]; then
  echo
  echo "[dry-run] nothing was submitted and no log dir was created."
  exit 0
fi

# ---------------------------------------------------------------------------
# Record what went out
# ---------------------------------------------------------------------------
{
  printf "job_id\tarray_index\tmode\tmodel\n"
  [[ -n "$CONF_ID" ]] && printf "%s\t-\tconfounds\t-\n" "$CONF_ID"
  if [[ -n "$ARRAY_ID" ]]; then
    for i in "${!MODELS[@]}"; do
      printf "%s\t%d\tmodel\t%s\n" "$ARRAY_ID" $((i + 1)) "${MODELS[$i]}"
    done
  fi
} > "$JOBS_TSV"

echo
echo "############################################################"
echo "submitted. nothing is running on this node."
echo "############################################################"
echo "build logs  : $LOG"
echo "slurm logs  : $SLURM_LOG"
echo "job record  : $JOBS_TSV"
echo
echo "watch   : squeue -u $USER"
echo "detail  : sacct -j ${ARRAY_ID:-$CONF_ID} --format=JobID,JobName%20,State,Elapsed,MaxRSS"
echo "results : bash $CODE/submit_build_all_glms.sh --summary"
echo
echo "QC reports land in: $BASE/QC/design_qc/<design>__${PIPELINE}/latest.html"
