#!/bin/bash
# Step 1 of the DESIGNER vs QSIPrep comparison: TMI + NODDI fits on the QSIPrep output.
#
#   bash submit_qsiprep_fits.sh             # the 8 pilot subjects
#   bash submit_qsiprep_fits.sh C09 G22     # only these
#
# Then, when all jobs are done (about 15 min each):  see compare_pipelines.py

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOGDIR=${TIGER_ROOT}/code_dwi/logs/comparison
QSIPREP=${TIGER_ROOT}/data/derivatives/dwi/qsiprep_pilot
mkdir -p "$LOGDIR"

if [[ $# -gt 0 ]]; then SUBJECTS=("$@"); else SUBJECTS=(C09 C22 G03 G22 C02 C06 G02 G25); fi

for s in "${SUBJECTS[@]}"; do
  if ! ls ${QSIPREP}/sub-${s}/ses-S01/dwi/*_desc-preproc_dwi.nii.gz >/dev/null 2>&1; then
    echo "SKIP sub-${s}: no QSIPrep output"
    continue
  fi
  jid=$(sbatch --parsable --job-name="qsifit_${s}" \
        --output="${LOGDIR}/qsifit_${s}_%j.out" --error="${LOGDIR}/qsifit_${s}_%j.err" \
        "${SCRIPT_DIR}/run_qsiprep_fits.sh" "$s")
  echo "sub-${s} -> job ${jid}"
done
