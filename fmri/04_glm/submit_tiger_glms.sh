#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Script Name: submit_tiger_glms.sh
# Author:      Anastasios Dadiotis
#
# Description:
#   One launcher for the preregistered Tiger first-level GLMs
#   (tiger_glm1 ... tiger_glm6, tiger_glm_trialwise_cue; tiger_glm_spec.md),
#   for pipeline Option 1, Option 2 or both, on a named sample (controls).
#   Everything it needs comes from 00_configs/tiger_basic_glms_craving.yml.
#
#   One stage per call. Each stage checks what the previous one left behind and
#   prints the next command, so design QC can be inspected before FEAT hours
#   are spent.
#
#   --stage build    Slurm jobs, returns immediately:
#                      * regressors      one array task per model (built ONCE;
#                                        both options read the same EV files)
#                      * confounds       one job per option
#                      * designs + estimability gate + design QC
#                                        one array per option; task N waits for
#                                        its option's confounds job AND for
#                                        regressor task N (aftercorr)
#   --stage level1   per option x model: plan_feat_runs.py (runs marked
#                    NOT_ESTIMATED are left out), refuse on FAIL_CHECK rows
#                    unless --force, then a FEAT array (submit_feat_array.sh)
#   --stage status   per option x model: run status + FEAT markers
#                    (feat_status.py; also writes trialwise_index.tsv for the
#                    trial-wise model)
#
#   FEAT itself is first level only. Fixed effects across runs and the group
#   step are not part of this pipeline yet.
#
# Usage:
#   bash submit_tiger_glms.sh --stage build                 # both options, controls, all models
#   bash submit_tiger_glms.sh --stage build --option 2 --models tiger_glm1,tiger_glm5
#   bash submit_tiger_glms.sh --stage build --subjects sub-C28,sub-C05   # pilot subset
#   bash submit_tiger_glms.sh --stage level1 --option 2 [--max-concurrent 40]
#   bash submit_tiger_glms.sh --stage status
#   add --dry-run to any stage to print what would be submitted
#
# Options:
#   --stage build|level1|status   (required)
#   --option 1|2|both             (default both)
#   --sample <name>               (default: default_sample in the config)
#   --subjects a,b,c              override the sample (sub- prefix optional)
#   --models m1,m2                (default: models in the config)
#   --config <yml>                (default 00_configs/tiger_basic_glms_craving.yml)
#   --skip-confounds              build: confounds already built
#   --skip-qc                     build: no design QC (designs + estimability only)
#   --keep-going                  build: run later stages after a failed one
#   --feat-mode skip|resume|rerun_failed|overwrite   (level1, default skip)
#   --force                       level1: submit even with FAIL_CHECK rows
#   --max-concurrent N            level1: at most N FEAT tasks at once
#   --exclude-nodes n1,n2         keep jobs off these nodes (default node22:
#                                 no FSL installed there; "" to allow all)
#   --partition P --build-time T --build-mem M --build-cpus C
#   --feat-time T --feat-mem M --feat-cpus C
#   --dry-run
# ---------------------------------------------------------------------------
set -uo pipefail

BASE="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
CODE=$BASE/code/04_glm
RSCRIPT=${CONDA_ROOT:-$HOME/miniconda3}/envs/r-env/bin/Rscript
PYTHON=${CONDA_ROOT:-$HOME/miniconda3}/envs/crnlenv/bin/python
WORKER=$CODE/run_glm_build_task.sh
FEAT_RUNNER=$CODE/04_execution/feat/submit_feat_array.sh
CONFIG=$CODE/00_configs/tiger_basic_glms_craving.yml

STAGE=""
OPTION=both
SAMPLE=""
SUBJECTS_OVERRIDE=""
MODELS_ARG=""
SKIP_CONFOUNDS=0
SKIP_QC=0
KEEP_GOING=0
FEAT_MODE=skip
FORCE=0
MAX_CONC=""
DRY_RUN=0
PARTITION=CPU
# node22 has no /usr/local/fsl (checked 21/11/2026): feat_model / feat fail there
EXCLUDE_NODES=node22
BUILD_TIME=04:00:00
CONF_TIME=02:00:00
BUILD_MEM=8G
BUILD_CPUS=4
FEAT_TIME=24:00:00
FEAT_MEM=16G
FEAT_CPUS=2

while [[ $# -gt 0 ]]; do
  case "$1" in
    --stage)          STAGE="$2"; shift 2 ;;
    --option)         OPTION="$2"; shift 2 ;;
    --sample)         SAMPLE="$2"; shift 2 ;;
    --subjects)       SUBJECTS_OVERRIDE="$2"; shift 2 ;;
    --models)         MODELS_ARG="$2"; shift 2 ;;
    --config)         CONFIG="$2"; shift 2 ;;
    --skip-confounds) SKIP_CONFOUNDS=1; shift ;;
    --skip-qc)        SKIP_QC=1; shift ;;
    --keep-going)     KEEP_GOING=1; shift ;;
    --feat-mode)      FEAT_MODE="$2"; shift 2 ;;
    --force)          FORCE=1; shift ;;
    --max-concurrent) MAX_CONC="$2"; shift 2 ;;
    --partition)      PARTITION="$2"; shift 2 ;;
    --exclude-nodes)  EXCLUDE_NODES="$2"; shift 2 ;;
    --build-time)     BUILD_TIME="$2"; shift 2 ;;
    --build-mem)      BUILD_MEM="$2"; shift 2 ;;
    --build-cpus)     BUILD_CPUS="$2"; shift 2 ;;
    --feat-time)      FEAT_TIME="$2"; shift 2 ;;
    --feat-mem)       FEAT_MEM="$2"; shift 2 ;;
    --feat-cpus)      FEAT_CPUS="$2"; shift 2 ;;
    --dry-run)        DRY_RUN=1; shift ;;
    -h|--help)        sed -n '2,62p' "$0"; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done

case "$STAGE" in build|level1|status) ;; *)
  echo "ERROR: --stage must be build|level1|status" >&2; exit 2 ;; esac
case "$OPTION" in 1) OPTIONS=(1) ;; 2) OPTIONS=(2) ;; both) OPTIONS=(1 2) ;; *)
  echo "ERROR: --option must be 1|2|both" >&2; exit 2 ;; esac
case "$FEAT_MODE" in skip|resume|rerun_failed|overwrite) ;; *)
  echo "ERROR: --feat-mode must be skip|resume|rerun_failed|overwrite" >&2; exit 2 ;; esac

[[ -x "$PYTHON" ]] || { echo "ERROR: python not executable: $PYTHON" >&2; exit 2; }
[[ -f "$CONFIG" ]] || { echo "ERROR: config not found: $CONFIG" >&2; exit 2; }

cfg() { "$PYTHON" "$CODE/utils/tiger_config.py" "$CONFIG" "$@"; }

TASK=$(cfg get task) || exit 2
SESSION=$(cfg get session) || exit 2
RUNS=$(cfg get runs) || exit 2
[[ -z "$MODELS_ARG" ]] && MODELS_ARG=$(cfg get models)
IFS=',' read -r -a MODELS <<< "$MODELS_ARG"
[[ -z "$SAMPLE" ]] && SAMPLE=$(cfg get default_sample)
if [[ -n "$SUBJECTS_OVERRIDE" ]]; then
  SUBJECTS=$(echo "$SUBJECTS_OVERRIDE" | tr ',' '\n' | sed '/^$/d; s/^sub-//; s/^/sub-/' | paste -sd, -)
  SAMPLE_LABEL="subset ($SUBJECTS)"
else
  SUBJECTS=$(cfg subjects --sample "$SAMPLE") || exit 2
  SAMPLE_LABEL="$SAMPLE ($(echo "$SUBJECTS" | tr ',' '\n' | wc -l) participants)"
fi
LATENT=$(cfg path latent_mood_file)
RUN_EXCL=$(cfg path run_exclusions)
BEHAV_MAP=$(cfg path behav_run_map)
ZERO_VAR=$(cfg get zero_variance_rating_pm)

pipeline_of() { cfg option "$1" pipeline; }
confset_of()  { cfg option "$1" confset; }

echo "config    : $CONFIG"
echo "stage     : $STAGE"
echo "options   : ${OPTIONS[*]}"
for o in "${OPTIONS[@]}"; do echo "  option $o: pipeline $(pipeline_of "$o"), confset $(confset_of "$o")"; done
echo "sample    : $SAMPLE_LABEL"
echo "models    : ${MODELS[*]}"
echo "exclude   : ${EXCLUDE_NODES:-<none>}"
echo

submit() {   # submit <label> <sbatch args...>; echoes the job id
  local label="$1"; shift
  if [[ $DRY_RUN -eq 1 ]]; then
    {
      echo "[dry-run] $label:"
      printf '  sbatch'; printf ' %q' "$@"; echo
    } >&2
    echo "DRYRUN_${label// /_}"
    return 0
  fi
  sbatch --parsable "$@"
}
# every job gets the same node exclusion
EXCL_ARG=()
[[ -n "$EXCLUDE_NODES" ]] && EXCL_ARG=(--exclude="$EXCLUDE_NODES")

# ===========================================================================
# BUILD
# ===========================================================================
if [[ "$STAGE" == build ]]; then
  command -v sbatch >/dev/null || [[ $DRY_RUN -eq 1 ]] || { echo "ERROR: sbatch not on PATH" >&2; exit 2; }
  [[ -x "$RSCRIPT" ]] || { echo "ERROR: Rscript not executable: $RSCRIPT" >&2; exit 2; }

  # tiger_glm4 cannot be built without the latent mood file: leave it out
  # loudly instead of letting its tasks fail.
  KEEP=()
  for m in "${MODELS[@]}"; do
    if [[ "$m" == tiger_glm4 && ! -f "$LATENT" ]]; then
      echo "NOTE: leaving out tiger_glm4 -- latent mood file not found: $LATENT"
      continue
    fi
    KEEP+=("$m")
  done
  MODELS=("${KEEP[@]}")
  N=${#MODELS[@]}
  [[ $N -gt 0 ]] || { echo "ERROR: no models left to build" >&2; exit 2; }

  LOG=$BASE/GLMs/gambling_task/_build_logs/tiger_$(date +%Y%m%d-%H%M%S)
  MODELS_FILE=$LOG/models.txt
  if [[ $DRY_RUN -eq 0 ]]; then
    mkdir -p "$LOG/_slurm" "$LOG/regressors"
    printf '%s\n' "${MODELS[@]}" > "$MODELS_FILE"
    for o in "${OPTIONS[@]}"; do mkdir -p "$LOG/option$o"; done
  fi
  echo "logs      : $LOG"

  # environment for every task (carried by --export=ALL; see
  # submit_build_all_glms.sh for why values with commas are exported, not listed)
  export GLM_BASE="$BASE" GLM_CODE="$CODE" GLM_RSCRIPT="$RSCRIPT" GLM_PYTHON="$PYTHON"
  export GLM_TASK="$TASK" GLM_SESSION="$SESSION" GLM_RUNS="$RUNS"
  export GLM_SUBJECTS="$SUBJECTS" GLM_SUBJECTS_ALL_STAGES=1
  export GLM_RUN_EXCLUSIONS="$RUN_EXCL" GLM_BEHAV_RUN_MAP="$BEHAV_MAP" GLM_ZERO_VAR="$ZERO_VAR"
  export GLM_LATENT_MOOD="$([[ -f "$LATENT" ]] && echo "$LATENT")"
  export GLM_ESTIMABILITY=1 GLM_KEEP_GOING="$KEEP_GOING" GLM_MODELS_FILE="$MODELS_FILE"

  # ---- regressors: once, one task per model ------------------------------
  export GLM_TASK_MODE=model GLM_STAGES=regressors GLM_LOG_DIR="$LOG/regressors"
  export GLM_PIPELINE="$(pipeline_of "${OPTIONS[0]}")" GLM_CONFSET="$(confset_of "${OPTIONS[0]}")"
  REG_ID=$(submit "regressors" \
    --job-name=tiger_reg --partition="$PARTITION" "${EXCL_ARG[@]}" --time="$BUILD_TIME" \
    --mem="$BUILD_MEM" --cpus-per-task=1 --array="1-$N" \
    --output="$LOG/_slurm/tiger_reg_%A_%a.out" --error="$LOG/_slurm/tiger_reg_%A_%a.err" \
    --export=ALL "$WORKER") || { echo "ERROR: regressor array not submitted" >&2; exit 1; }
  echo "regressors      : ${REG_ID}_[1-$N]"
  JOBS=("$REG_ID	regressors	-")

  for o in "${OPTIONS[@]}"; do
    export GLM_PIPELINE="$(pipeline_of "$o")" GLM_CONFSET="$(confset_of "$o")"
    export GLM_LOG_DIR="$LOG/option$o"

    CONF_ID=""
    if [[ $SKIP_CONFOUNDS -eq 0 ]]; then
      export GLM_TASK_MODE=confounds GLM_STAGES=confounds
      CONF_ID=$(submit "confounds option $o" \
        --job-name=tiger_conf_o$o --partition="$PARTITION" "${EXCL_ARG[@]}" --time="$CONF_TIME" \
        --mem="$BUILD_MEM" --cpus-per-task=1 \
        --output="$LOG/_slurm/tiger_conf_o${o}_%j.out" --error="$LOG/_slurm/tiger_conf_o${o}_%j.err" \
        --export=ALL "$WORKER") || { echo "ERROR: confounds job (option $o) not submitted" >&2; exit 1; }
      echo "confounds opt $o : $CONF_ID"
      JOBS+=("$CONF_ID	confounds	$o")
    fi

    DEP="aftercorr:$REG_ID"
    [[ -n "$CONF_ID" ]] && DEP="afterok:$CONF_ID,$DEP"
    DES_STAGES=designs,estimability,qc
    [[ $SKIP_QC -eq 1 ]] && DES_STAGES=designs,estimability
    export GLM_TASK_MODE=model GLM_STAGES=$DES_STAGES
    DES_ID=$(submit "designs option $o" \
      --job-name=tiger_des_o$o --partition="$PARTITION" "${EXCL_ARG[@]}" --time="$BUILD_TIME" \
      --mem="$BUILD_MEM" --cpus-per-task="$BUILD_CPUS" --array="1-$N" \
      --dependency="$DEP" --kill-on-invalid-dep=yes \
      --output="$LOG/_slurm/tiger_des_o${o}_%A_%a.out" --error="$LOG/_slurm/tiger_des_o${o}_%A_%a.err" \
      --export=ALL "$WORKER") || { echo "ERROR: design array (option $o) not submitted" >&2; exit 1; }
    echo "designs opt $o   : ${DES_ID}_[1-$N]  (after $DEP)"
    JOBS+=("$DES_ID	designs+estimability+qc	$o")
  done

  if [[ $DRY_RUN -eq 0 ]]; then
    { printf "job_id\tstage\toption\n"; printf '%s\n' "${JOBS[@]}"; } > "$LOG/submitted_jobs.tsv"
    printf 'array index -> model:\n' > "$LOG/README.txt"
    for i in "${!MODELS[@]}"; do printf '  %d  %s\n' $((i + 1)) "${MODELS[$i]}" >> "$LOG/README.txt"; done
  fi
  echo
  echo "Markers: $LOG/{regressors,option*}/<model>.ok|.failed   Slurm logs: $LOG/_slurm/"
  echo "Design QC: $BASE/QC/design_qc/<model>_<confset>__<pipeline>/latest.html"
  echo "Next, once these jobs are done:"
  echo "  bash $0 --stage status --option $OPTION"
  echo "  bash $0 --stage level1 --option $OPTION"
  exit 0
fi

# ===========================================================================
# LEVEL 1 (FEAT)
# ===========================================================================
if [[ "$STAGE" == level1 ]]; then
  command -v sbatch >/dev/null || [[ $DRY_RUN -eq 1 ]] || { echo "ERROR: sbatch not on PATH" >&2; exit 2; }
  export FSLDIR=/usr/local/fsl
  # shellcheck source=/dev/null
  source "$FSLDIR/etc/fslconf/fsl.sh"   # plan_feat_runs.py checks dim4 with fslval
  OUT_NAME=feat_run_plan.tsv
  [[ $DRY_RUN -eq 1 ]] && OUT_NAME=feat_run_plan.dryrun.tsv

  for o in "${OPTIONS[@]}"; do
    PIPE=$(pipeline_of "$o"); CS=$(confset_of "$o")
    for m in "${MODELS[@]}"; do
      DESIGN_ROOT=$BASE/GLMs/gambling_task/feats/${m}_${CS}
      label="option $o  $m"
      if [[ ! -f "$DESIGN_ROOT/$PIPE/run_status.tsv" ]]; then
        echo "[$label] not built (no $DESIGN_ROOT/$PIPE/run_status.tsv) -- skipped"
        continue
      fi
      "$PYTHON" "$CODE/04_execution/feat/plan_feat_runs.py" \
          --design-root "$DESIGN_ROOT" --subjects "$SUBJECTS" \
          --mode "$FEAT_MODE" --out-name "$OUT_NAME" > "$DESIGN_ROOT/_plan_stdout.txt" 2>&1 \
        || { echo "[$label] planner failed:"; sed 's/^/    /' "$DESIGN_ROOT/_plan_stdout.txt"; continue; }
      PLAN=$DESIGN_ROOT/$OUT_NAME
      N=$(( $(wc -l < "$PLAN") - 1 ))
      n_run=$(awk -F'\t' 'NR>1 && $2 ~ /^RUN/' "$PLAN" | wc -l)
      n_done=$(awk -F'\t' 'NR>1 && $2=="SKIP_DONE"' "$PLAN" | wc -l)
      n_fail=$(awk -F'\t' 'NR>1 && $2=="FAIL_CHECK"' "$PLAN" | wc -l)
      n_ne=$(grep -o 'NOT_ESTIMATED (left out of the plan): [0-9]*' "$DESIGN_ROOT/_plan_stdout.txt" | grep -o '[0-9]*$')
      echo "[$label] plan: run=$n_run done=$n_done fail_check=$n_fail not_estimated=${n_ne:-0}  ($PLAN)"
      if [[ $n_fail -gt 0 ]]; then
        awk -F'\t' 'NR>1 && $2=="FAIL_CHECK" {print "    FAIL_CHECK " $7 " " $8 ": " $3}' "$PLAN" | head -10
        if [[ $FORCE -eq 0 ]]; then
          echo "    not submitted (fix the rows above, or pass --force to run the rest)"
          continue
        fi
      fi
      if [[ $n_run -eq 0 ]]; then
        echo "    nothing to run"
        continue
      fi
      ARR="1-$N"; [[ -n "$MAX_CONC" ]] && ARR="$ARR%$MAX_CONC"
      SLOG=$DESIGN_ROOT/_slurm_logs/feat
      [[ $DRY_RUN -eq 0 ]] && mkdir -p "$SLOG"
      export DESIGN_ROOT PLAN_TSV="$PLAN"
      JID=$(submit "feat $m option $o" \
        --job-name="feat_${m#tiger_}_o$o" --partition="$PARTITION" "${EXCL_ARG[@]}" --time="$FEAT_TIME" \
        --mem="$FEAT_MEM" --cpus-per-task="$FEAT_CPUS" --array="$ARR" \
        --output="$SLOG/slurm_%A_%a.out" --error="$SLOG/slurm_%A_%a.err" \
        --export=ALL "$FEAT_RUNNER") || { echo "    ERROR: submission failed"; continue; }
      echo "    submitted: ${JID}_[$ARR]"
    done
  done
  echo
  echo "Next: bash $0 --stage status --option $OPTION"
  exit 0
fi

# ===========================================================================
# STATUS
# ===========================================================================
if [[ "$STAGE" == status ]]; then
  for o in "${OPTIONS[@]}"; do
    PIPE=$(pipeline_of "$o"); CS=$(confset_of "$o")
    echo "---- option $o ($PIPE / $CS) ----"
    for m in "${MODELS[@]}"; do
      D=$BASE/GLMs/gambling_task/feats/${m}_${CS}/$PIPE
      if [[ $DRY_RUN -eq 1 ]]; then
        "$PYTHON" "$CODE/04_execution/feat/feat_status.py" --design-dir "$D" --task "$TASK" --summary-only
      else
        "$PYTHON" "$CODE/04_execution/feat/feat_status.py" --design-dir "$D" --task "$TASK" | grep -v '^written:'
      fi
    done
  done
  echo
  echo "Per-run detail: GLMs/gambling_task/feats/<model>_<confset>/<pipeline>/feat_status.tsv"
  echo "Not-estimated causes: .../run_status.tsv (reason) and NOT_ESTIMATED.txt in the run folder"
  exit 0
fi
