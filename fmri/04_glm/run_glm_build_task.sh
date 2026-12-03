#!/usr/bin/env bash
#SBATCH --job-name=glm_build
#SBATCH --partition=CPU
#SBATCH --time=04:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --export=ALL
#SBATCH --output=slurm_%x_%A_%a.out
#SBATCH --error=slurm_%x_%A_%a.err
# ---------------------------------------------------------------------------
# Script Name: run_glm_build_task.sh
# Author:      Anastasios Dadiotis
#
# Description:
#   Slurm worker for the GLM build pipeline. It is the cluster counterpart of
#   build_all_glms.sh and runs exactly the same commands, but one *unit* of work
#   per job:
#
#     GLM_TASK_MODE=confounds   -> build the confound set once (plain job)
#     GLM_TASK_MODE=model       -> regressors + designs + design QC for ONE
#                                  model (array job; the model is picked by
#                                  SLURM_ARRAY_TASK_ID from GLM_MODELS_FILE)
#
#   FEAT is NOT run here; this only produces design.fsf + QC, same as the
#   serial script.
#
#   You normally do not call this directly -- submit_build_all_glms.sh sets all
#   of the environment below and submits both stages with the right dependency.
#
# Required environment:
#   GLM_TASK_MODE    confounds | model
#   GLM_LOG_DIR      timestamped log dir (created by the launcher)
#   GLM_BASE         project root            (e.g. ${TIGER_ROOT})
#   GLM_CODE         code/04_glm
#   GLM_RSCRIPT      Rscript binary
#   GLM_PYTHON       python binary
#   GLM_CONFSET / GLM_PIPELINE / GLM_TASK / GLM_SESSION / GLM_RUNS
#
# Required for GLM_TASK_MODE=model:
#   GLM_MODELS_FILE  one model name per line; line N = array task N
#
# Optional:
#   GLM_SUBJECTS     comma list passed to the regressor builder (default: all)
#   GLM_STAGES       all, or a comma list of: regressors, designs, estimability,
#                    qc  (default: all). "all" = regressors,designs,qc, plus
#                    estimability when GLM_ESTIMABILITY=1.
#
# Optional, Tiger preregistered models (submit_tiger_glms.sh sets these; unset
# = legacy behaviour):
#   GLM_SUBJECTS_ALL_STAGES  1 = GLM_SUBJECTS also restricts confounds, designs,
#                            estimability and design QC (not only regressors)
#   GLM_RUN_EXCLUSIONS       run_exclusions.tsv -> designs --run_exclusions
#   GLM_LATENT_MOOD          latent mood TSV    -> regressors --latent_mood_file
#   GLM_ZERO_VAR             drop | keep_zero   -> regressors --zero_variance_rating_pm
#   GLM_BEHAV_RUN_MAP        behav_run_map.tsv  -> regressors --behav_run_map
#   GLM_ESTIMABILITY         1 = run 05_design_qc/check_estimability.py after designs
#   GLM_KEEP_GOING   1 = run the later stages even if an earlier one failed.
#                    The task still exits non-zero and still writes .failed --
#                    it just does not stop. This reproduces what
#                    build_all_glms.sh does in practice (it ignores stage exit
#                    status), but without hiding the failure.
#
# Manual use (single model, no launcher):
#   export GLM_TASK_MODE=model GLM_LOG_DIR=/tmp/glmlog ...
#   printf 'glm01_moments_cue\n' > /tmp/models.txt
#   export GLM_MODELS_FILE=/tmp/models.txt
#   sbatch --array=1-1 run_glm_build_task.sh
# ---------------------------------------------------------------------------

set -uo pipefail

# ---------------------------------------------------------------------------
# Required inputs
# ---------------------------------------------------------------------------
: "${GLM_TASK_MODE:?ERROR: GLM_TASK_MODE is not set (confounds|model)}"
: "${GLM_LOG_DIR:?ERROR: GLM_LOG_DIR is not set}"
: "${GLM_BASE:?ERROR: GLM_BASE is not set}"
: "${GLM_CODE:?ERROR: GLM_CODE is not set}"
: "${GLM_RSCRIPT:?ERROR: GLM_RSCRIPT is not set}"
: "${GLM_PYTHON:?ERROR: GLM_PYTHON is not set}"
: "${GLM_CONFSET:?ERROR: GLM_CONFSET is not set}"
: "${GLM_PIPELINE:?ERROR: GLM_PIPELINE is not set}"
: "${GLM_TASK:?ERROR: GLM_TASK is not set}"
: "${GLM_SESSION:?ERROR: GLM_SESSION is not set}"
: "${GLM_RUNS:?ERROR: GLM_RUNS is not set}"

GLM_SUBJECTS="${GLM_SUBJECTS:-}"
GLM_STAGES="${GLM_STAGES:-all}"
GLM_KEEP_GOING="${GLM_KEEP_GOING:-0}"
GLM_SUBJECTS_ALL_STAGES="${GLM_SUBJECTS_ALL_STAGES:-0}"
GLM_RUN_EXCLUSIONS="${GLM_RUN_EXCLUSIONS:-}"
GLM_LATENT_MOOD="${GLM_LATENT_MOOD:-}"
GLM_ZERO_VAR="${GLM_ZERO_VAR:-}"
GLM_BEHAV_RUN_MAP="${GLM_BEHAV_RUN_MAP:-}"
GLM_ESTIMABILITY="${GLM_ESTIMABILITY:-0}"

# stage_on <name>: is this stage requested? GLM_STAGES is "all" or a comma list.
stage_on() {
  local st="$1"
  if [[ ",$GLM_STAGES," == *",all,"* ]]; then
    [[ "$st" != estimability || "$GLM_ESTIMABILITY" == 1 ]]
    return
  fi
  [[ ",$GLM_STAGES," == *",$st,"* ]]
}

# subjects with the sub- prefix, comma- and space-separated (design QC wants spaces)
SUBJ_PREFIXED=""
if [[ -n "$GLM_SUBJECTS" ]]; then
  SUBJ_PREFIXED="$(echo "$GLM_SUBJECTS" | tr ',' '\n' | sed '/^$/d; s/^sub-//; s/^/sub-/' | paste -sd, -)"
fi

mkdir -p "$GLM_LOG_DIR"

[[ -x "$GLM_RSCRIPT" ]] || { echo "ERROR: Rscript not executable: $GLM_RSCRIPT" >&2; exit 2; }
[[ -x "$GLM_PYTHON"  ]] || { echo "ERROR: python not executable: $GLM_PYTHON"  >&2; exit 2; }

# ---------------------------------------------------------------------------
# FSL environment
# design_qc.py shells out to feat_model and fslval, so the job cannot rely on
# an FSL setup inherited from an interactive shell.
# ---------------------------------------------------------------------------
export FSLDIR=/usr/local/fsl
# shellcheck source=/dev/null
source "${FSLDIR}/etc/fslconf/fsl.sh"
hash -r

# ---------------------------------------------------------------------------
# Pick the unit of work
# ---------------------------------------------------------------------------
MODEL=""
if [[ "$GLM_TASK_MODE" == "model" ]]; then
  : "${GLM_MODELS_FILE:?ERROR: GLM_MODELS_FILE is not set}"
  if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    echo "ERROR: SLURM_ARRAY_TASK_ID is not set (submit with --array=1-N)" >&2
    exit 10
  fi
  [[ -f "$GLM_MODELS_FILE" ]] || { echo "ERROR: models file not found: $GLM_MODELS_FILE" >&2; exit 2; }

  MODEL="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GLM_MODELS_FILE")"
  if [[ -z "$MODEL" ]]; then
    echo "ERROR: no model on line ${SLURM_ARRAY_TASK_ID} of $GLM_MODELS_FILE" >&2
    exit 2
  fi
elif [[ "$GLM_TASK_MODE" != "confounds" ]]; then
  echo "ERROR: unknown GLM_TASK_MODE '$GLM_TASK_MODE' (expected confounds|model)" >&2
  exit 2
fi

# The design, estimability and QC stages call feat_model. Some nodes have no
# FSL at all (node22, 21/11/2026); fail here, clearly, instead of producing a
# status table full of "feat_model not on PATH".
if [[ "$GLM_TASK_MODE" == model ]] && { stage_on designs || stage_on estimability || stage_on qc; } \
   && ! command -v feat_model >/dev/null; then
  echo "ERROR: feat_model not found on $(hostname) (FSLDIR=$FSLDIR) -- this node has no usable FSL." >&2
  echo "       Resubmit excluding it (submit_tiger_glms.sh --exclude-nodes $(hostname))." >&2
  exit 3
fi

echo "=============================="
echo "GLM build task"
echo "mode:        $GLM_TASK_MODE"
echo "model:       ${MODEL:-n/a}"
echo "job id:      ${SLURM_JOB_ID:-NA}"
echo "array task:  ${SLURM_ARRAY_TASK_ID:-NA}"
echo "confset:     $GLM_CONFSET"
echo "pipeline:    $GLM_PIPELINE"
echo "stages:      $GLM_STAGES"
echo "keep-going:  $GLM_KEEP_GOING"
echo "subjects:    ${GLM_SUBJECTS:-<all>}"
echo "log dir:     $GLM_LOG_DIR"
echo "host:        $(hostname)"
echo "start:       $(date)"
echo "FSLDIR:      $FSLDIR"
echo "feat_model:  $(command -v feat_model || echo NA)"
echo "=============================="

# ---------------------------------------------------------------------------
# run_stage <label> <logfile> <filter-regex> -- <command...>
#
# Mirrors the serial script's "tee to a full log, show only the interesting
# lines" behaviour, but takes the exit status from the COMMAND rather than from
# the tail of the pipe. build_all_glms.sh pipes into `grep | head`, so $? is
# head's status and a clean run that matches no grep pattern returns 1 -- fine
# when a human is watching stdout, useless for deciding whether a batch job
# failed. PIPESTATUS[0] is the real Rscript/python status.
# ---------------------------------------------------------------------------
FAILED_STAGE=""
FAILED_RC=0

# Show only the interesting lines of a stage, the way the serial script does.
# Always returns 0: "grep found nothing" is a clean run, not a failure.
filter_output() {
  local filter="$1"
  if [[ -n "$filter" ]]; then
    grep -E "$filter" | head -20
  else
    tail -6
  fi
  return 0
}

run_stage() {
  local label="$1" logfile="$2" filter="$3"
  shift 3
  [[ "$1" == "--" ]] && shift

  echo
  echo "--- ${label} ---"

  set -o pipefail
  "$@" 2>&1 | tee "$logfile" | filter_output "$filter"
  local rc=${PIPESTATUS[0]}
  set +o pipefail

  if [[ $rc -ne 0 ]]; then
    echo "ERROR: ${label} failed (rc=${rc}); full log: ${logfile}" >&2
    FAILED_STAGE="$label"
    FAILED_RC=$rc
    return $rc
  fi
  echo "--- ${label}: ok ---"
  return 0
}

# ---------------------------------------------------------------------------
# MODE: confounds -- model-independent, built once
# ---------------------------------------------------------------------------
if [[ "$GLM_TASK_MODE" == "confounds" ]]; then
  CONF_ARG=()
  [[ "$GLM_SUBJECTS_ALL_STAGES" == 1 && -n "$SUBJ_PREFIXED" ]] && CONF_ARG=(--subject_list "$SUBJ_PREFIXED")
  run_stage "confounds" "$GLM_LOG_DIR/00_confounds.log" "" -- \
    "$GLM_RSCRIPT" "$GLM_CODE/02_confounds/make_confounds_from_yaml.R" \
      --pipeline "$GLM_PIPELINE" \
      --task     "$GLM_TASK" \
      --session  "$GLM_SESSION" \
      --runs     "$GLM_RUNS" \
      --yaml     "$GLM_CODE/00_configs/confound_sets.yml" \
      --confset  "$GLM_CONFSET" \
      "${CONF_ARG[@]}"
  rc=$?

  # Confound sets with `tedana_rejected:` get tedana's rejected components
  # (orthogonalised against the accepted ones) appended to the files just
  # written. The script itself is a no-op for sets without that key, but
  # checking here keeps the log clean for them.
  if [[ $rc -eq 0 ]] && "$GLM_PYTHON" -c "import yaml,sys; c=yaml.safe_load(open(sys.argv[1]))['confound_sets'][sys.argv[2]]; sys.exit(0 if c.get('tedana_rejected') else 1)" \
       "$GLM_CODE/00_configs/confound_sets.yml" "$GLM_CONFSET"; then
    TED_SUBJ=()
    [[ -n "$GLM_SUBJECTS" ]] && TED_SUBJ=(--subjects "$GLM_SUBJECTS")
    run_stage "tedana components" "$GLM_LOG_DIR/00_confounds_tedana.log" \
      "added|FAILED|ERROR|summary" -- \
      "$GLM_PYTHON" "$GLM_CODE/02_confounds/add_tedana_rejected.py" \
        --base-dir "$GLM_BASE" \
        --pipeline "$GLM_PIPELINE" \
        --confset  "$GLM_CONFSET" \
        --task     "$GLM_TASK" \
        "${TED_SUBJ[@]}"
    rc=$?
  fi

  if [[ $rc -eq 0 ]]; then
    date > "$GLM_LOG_DIR/00_confounds.ok"
    rm -f "$GLM_LOG_DIR/00_confounds.failed"
    echo "end: $(date)"
    exit 0
  fi

  {
    echo "confounds build failed"
    echo "date: $(date)"
    echo "rc:   $rc"
    echo "log:  $GLM_LOG_DIR/00_confounds.log"
  } > "$GLM_LOG_DIR/00_confounds.failed"
  echo "end: $(date)" >&2
  exit $rc
fi

# ---------------------------------------------------------------------------
# MODE: model -- regressors, designs, design QC for one model
# ---------------------------------------------------------------------------
DESIGN_ID="${MODEL}_${GLM_CONFSET}"
rm -f "$GLM_LOG_DIR/${MODEL}.ok" "$GLM_LOG_DIR/${MODEL}.failed"

# ---- 1. regressors --------------------------------------------------------
if stage_on regressors; then
  SUBJ_ARG=()
  [[ -n "$GLM_SUBJECTS" ]] && SUBJ_ARG=(--subjects "$GLM_SUBJECTS")
  [[ -n "$GLM_LATENT_MOOD"   ]] && SUBJ_ARG+=(--latent_mood_file "$GLM_LATENT_MOOD")
  [[ -n "$GLM_ZERO_VAR"      ]] && SUBJ_ARG+=(--zero_variance_rating_pm "$GLM_ZERO_VAR")
  [[ -n "$GLM_BEHAV_RUN_MAP" ]] && SUBJ_ARG+=(--behav_run_map "$GLM_BEHAV_RUN_MAP")

  run_stage "regressors" "$GLM_LOG_DIR/${MODEL}_1_regressors.log" \
    "zero variance|n=0|ERROR|Error" -- \
    "$GLM_RSCRIPT" "$GLM_CODE/01_regressors/make_regressors_from_yaml.R" \
      --behav_root "$GLM_BASE/data/behavioural" \
      --model      "$MODEL" \
      --yaml       "$GLM_CODE/00_configs/glm_models.yml" \
      --glms_root  "$GLM_BASE/GLMs" \
      "${SUBJ_ARG[@]}"
fi

# ---- 2. designs (.fsf only, FEAT is NOT run) ------------------------------
if [[ ( -z "$FAILED_STAGE" || "$GLM_KEEP_GOING" == 1 ) ]] && stage_on designs; then
  DES_ARG=()
  [[ "$GLM_SUBJECTS_ALL_STAGES" == 1 && -n "$SUBJ_PREFIXED" ]] && DES_ARG+=(--subjects "$SUBJ_PREFIXED")
  [[ -n "$GLM_RUN_EXCLUSIONS" ]] && DES_ARG+=(--run_exclusions "$GLM_RUN_EXCLUSIONS")
  run_stage "designs" "$GLM_LOG_DIR/${MODEL}_2_designs.log" \
    "ERROR|Designs written|Run status" -- \
    "$GLM_RSCRIPT" "$GLM_CODE/03_designs/run_designs_for_model.R" \
      --model    "$MODEL" \
      --confset  "$GLM_CONFSET" \
      --pipeline "$GLM_PIPELINE" \
      --base_dir "$GLM_BASE" \
      "${DES_ARG[@]}"
fi

# ---- 2b. estimability gate (Tiger models) -----------------------------------
# Builds every design with feat_model and marks runs whose contrasts of
# interest are not estimable (NOT_ESTIMATED.txt; plan_feat_runs.py skips them).
if [[ ( -z "$FAILED_STAGE" || "$GLM_KEEP_GOING" == 1 ) ]] && stage_on estimability; then
  EST_ARG=()
  [[ "$GLM_SUBJECTS_ALL_STAGES" == 1 && -n "$SUBJ_PREFIXED" ]] && EST_ARG+=(--subjects "$SUBJ_PREFIXED")
  run_stage "estimability" "$GLM_LOG_DIR/${MODEL}_2b_estimability.log" \
    "run status|rank-deficient|NOT ESTIMATED|Error" -- \
    "$GLM_PYTHON" "$GLM_CODE/05_design_qc/check_estimability.py" \
      --design-root "$GLM_BASE/GLMs/gambling_task/feats/$DESIGN_ID/$GLM_PIPELINE/$GLM_TASK" \
      --jobs "${SLURM_CPUS_PER_TASK:-1}" \
      "${EST_ARG[@]}"
fi

# ---- 3. design QC ---------------------------------------------------------
# --from-fsf because FEAT has not run, so there is no .feat/design.mat yet.
if [[ ( -z "$FAILED_STAGE" || "$GLM_KEEP_GOING" == 1 ) ]] && stage_on qc; then
  QC_ARG=()
  if [[ "$GLM_SUBJECTS_ALL_STAGES" == 1 && -n "$SUBJ_PREFIXED" ]]; then
    IFS=',' read -r -a QC_SUBJ <<< "$SUBJ_PREFIXED"
    QC_ARG=(--subjects "${QC_SUBJ[@]}")
  fi
  run_stage "design QC" "$GLM_LOG_DIR/${MODEL}_3_qc.log" "" -- \
    "$GLM_PYTHON" "$GLM_CODE/05_design_qc/design_qc.py" \
      --design-root "$GLM_BASE/GLMs/gambling_task/feats/$DESIGN_ID/$GLM_PIPELINE/$GLM_TASK" \
      --configs     "$GLM_CODE/00_configs" \
      --out         "$GLM_BASE/QC/design_qc" \
      --from-fsf \
      "${QC_ARG[@]}"
fi

# ---------------------------------------------------------------------------
# Markers
# ---------------------------------------------------------------------------
echo
if [[ -z "$FAILED_STAGE" ]]; then
  echo "MODEL SUCCESS: $MODEL"
  date > "$GLM_LOG_DIR/${MODEL}.ok"
  echo "end: $(date)"
  exit 0
fi

echo "MODEL FAILED: $MODEL (stage=${FAILED_STAGE}, rc=${FAILED_RC})" >&2
{
  echo "model build failed"
  echo "date:   $(date)"
  echo "model:  $MODEL"
  echo "stage:  $FAILED_STAGE"
  echo "rc:     $FAILED_RC"
  echo "keep_going: $GLM_KEEP_GOING (1 = later stages ran anyway, on partial input)"
  echo "job:    ${SLURM_JOB_ID:-NA} task ${SLURM_ARRAY_TASK_ID:-NA}"
  echo ""
  echo "Logs:"
  echo "  $GLM_LOG_DIR/${MODEL}_1_regressors.log"
  echo "  $GLM_LOG_DIR/${MODEL}_2_designs.log"
  echo "  $GLM_LOG_DIR/${MODEL}_2b_estimability.log"
  echo "  $GLM_LOG_DIR/${MODEL}_3_qc.log"
} > "$GLM_LOG_DIR/${MODEL}.failed"
echo "end: $(date)" >&2
exit "$FAILED_RC"
