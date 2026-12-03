#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Build the 8 moment/valence GLMs end to end, WITHOUT running FEAT.
#
#   1. confounds   (once -- they do not depend on the model)
#   2. regressors  (per model)
#   3. designs     (per model)  -> design.fsf only
#   4. design QC   (per model)  -> HTML + design_qc.tsv
#
# Intended for an interactive node. FSL must be on PATH (design QC rebuilds each
# design with feat_model), and the r-env conda environment must exist.
#
# Usage:
#   bash build_all_glms.sh                       # everything
#   bash build_all_glms.sh --skip-confounds      # confounds already built
#   bash build_all_glms.sh --models glm01_moments_cue,glm03_moments_by_skew_sign
#   bash build_all_glms.sh --subjects C01,C05    # regressors for a subset only
#   bash build_all_glms.sh --stage qc            # re-run one stage only
#   bash build_all_glms.sh --pipeline mppca_optcom --confset motion12_acompcor5_tedorth  # Option 1
#   bash build_all_glms.sh --pipeline vanilla      --confset motion12_acompcor5          # Option 2
# ---------------------------------------------------------------------------
set -uo pipefail

BASE="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
CODE=$BASE/code/04_glm
RSCRIPT=${CONDA_ROOT:-$HOME/miniconda3}/envs/r-env/bin/Rscript
PYTHON=${CONDA_ROOT:-$HOME/miniconda3}/envs/crnlenv/bin/python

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

SKIP_CONFOUNDS=0
SUBJECTS=""
STAGE=all
while [[ $# -gt 0 ]]; do
  case "$1" in
    --skip-confounds) SKIP_CONFOUNDS=1; shift ;;
    --models)   IFS=',' read -r -a MODELS <<< "$2"; shift 2 ;;
    --subjects) SUBJECTS="$2"; shift 2 ;;
    --pipeline) PIPELINE="$2"; shift 2 ;;
    --confset)  CONFSET="$2"; shift 2 ;;
    --stage)    STAGE="$2"; shift 2 ;;   # all | confounds | regressors | designs | qc
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done

LOG=$BASE/GLMs/gambling_task/_build_logs/$(date +%Y%m%d-%H%M)
mkdir -p "$LOG"
echo "logs -> $LOG"

command -v feat_model >/dev/null || {
  echo "WARNING: feat_model not on PATH; the QC stage will fail." >&2
  echo "         source \$FSLDIR/etc/fslconf/fsl.sh first." >&2
}

# --------------------------------------------------------------------------
# 1. CONFOUNDS -- model-independent, so built once
# --------------------------------------------------------------------------
if [[ $SKIP_CONFOUNDS -eq 0 && ( $STAGE == all || $STAGE == confounds ) ]]; then
  echo
  echo "############ CONFOUNDS: $CONFSET ############"
  $RSCRIPT "$CODE/02_confounds/make_confounds_from_yaml.R" \
      --pipeline "$PIPELINE" \
      --task     "$TASK" \
      --session  "$SESSION" \
      --runs     "$RUNS" \
      --yaml     "$CODE/00_configs/confound_sets.yml" \
      --confset  "$CONFSET" \
      2>&1 | tee "$LOG/00_confounds.log" | tail -5
  # tedana rejected components (orthogonalised) for sets that ask for them;
  # a no-op for the others
  $PYTHON "$CODE/02_confounds/add_tedana_rejected.py" \
      --base-dir "$BASE" \
      --pipeline "$PIPELINE" \
      --confset  "$CONFSET" \
      --task     "$TASK" \
      2>&1 | tee "$LOG/00_confounds_tedana.log" | tail -3
fi

# --------------------------------------------------------------------------
# 2-4. PER MODEL
# --------------------------------------------------------------------------
for MODEL in "${MODELS[@]}"; do
  DESIGN_ID="${MODEL}_${CONFSET}"
  echo
  echo "############################################################"
  echo "# $MODEL"
  echo "############################################################"

  # ---- 2. regressors -----------------------------------------------------
  if [[ $STAGE == all || $STAGE == regressors ]]; then
    echo "--- regressors ---"
    SUBJ_ARG=()
    [[ -n "$SUBJECTS" ]] && SUBJ_ARG=(--subjects "$SUBJECTS")
    $RSCRIPT "$CODE/01_regressors/make_regressors_from_yaml.R" \
        --behav_root "$BASE/data/behavioural" \
        --model      "$MODEL" \
        --yaml       "$CODE/00_configs/glm_models.yml" \
        --glms_root  "$BASE/GLMs" \
        "${SUBJ_ARG[@]}" \
        2>&1 | tee "$LOG/${MODEL}_1_regressors.log" \
             | grep -E "zero variance|n=0|ERROR|Error" | head -20
  fi

  # ---- 3. designs (.fsf only, FEAT is NOT run) ---------------------------
  if [[ $STAGE == all || $STAGE == designs ]]; then
    echo "--- designs ---"
    $RSCRIPT "$CODE/03_designs/run_designs_for_model.R" \
        --model    "$MODEL" \
        --confset  "$CONFSET" \
        --pipeline "$PIPELINE" \
        --base_dir "$BASE" \
        2>&1 | tee "$LOG/${MODEL}_2_designs.log" \
             | grep -E "ERROR|Designs written" | head -20
  fi

  # ---- 4. design QC ------------------------------------------------------
  # --from-fsf because FEAT has not run, so there is no .feat/design.mat yet.
  if [[ $STAGE == all || $STAGE == qc ]]; then
    echo "--- design QC ---"
    $PYTHON "$CODE/05_design_qc/design_qc.py" \
        --design-root "$BASE/GLMs/gambling_task/feats/$DESIGN_ID/$PIPELINE/$TASK" \
        --configs     "$CODE/00_configs" \
        --out         "$BASE/QC/design_qc" \
        --from-fsf \
        2>&1 | tee "$LOG/${MODEL}_3_qc.log" | tail -6
  fi
done

# --------------------------------------------------------------------------
# Summary across models
# --------------------------------------------------------------------------
echo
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
echo
echo "QC reports: $BASE/QC/design_qc/<design>__${PIPELINE}/latest.html"
echo "logs:       $LOG"
