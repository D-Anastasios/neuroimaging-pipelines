#!/usr/bin/env bash
set -euo pipefail

ROOT="${TIGER_ROOT}/GLMs/gambling_task/feats/sanity_check_simple_tedana_set/tedana/SkewedGambling"

PAIRS=(
  "sub-C01 run-01"
  "sub-C06 run-02"
  "sub-C11 run-02"
  "sub-C21 run-02"
)

LOGDIR="${ROOT}/_slurm_feat_failed_only/logs"
mkdir -p "${LOGDIR}"

for pair in "${PAIRS[@]}"; do
  sub="${pair%% *}"
  run="${pair##* }"

  run_dir="${ROOT}/${sub}/${run}"
  fsf="${run_dir}/design.fsf"

  echo "Submitting: ${sub} ${run}"

  if [[ ! -d "${run_dir}" ]]; then
    echo "  [SKIP] Missing run directory: ${run_dir}"
    continue
  fi

  if [[ ! -f "${fsf}" ]]; then
    echo "  [SKIP] Missing design.fsf: ${fsf}"
    continue
  fi

  sbatch \
    --job-name="feat_${sub}_${run}" \
    --cpus-per-task=4 \
    --mem=12G \
    --time=06:00:00 \
    -o "${LOGDIR}/feat_${sub}_${run}_%j.out" \
    -e "${LOGDIR}/feat_${sub}_${run}_%j.err" \
    --wrap="bash -lc 'set -euo pipefail; cd \"${run_dir}\"; feat design.fsf'"
done

echo "Done submitting (check logs in ${LOGDIR})."
