#!/bin/bash
# Submit the QSIPrep pilot (DESIGNER vs QSIPrep comparison), one SLURM job per subject.
#
#   bash submit_qsiprep_pilot.sh              # the 8 pilot subjects
#   bash submit_qsiprep_pilot.sh C09 G22      # only these subjects
#
# Pilot subjects (DESIGNER already finished):
#   complex (mag + phase): C09 C22 G03 G22
#   magnitude-only:        C02 C06 G02 G25  (DESIGNER rerun with v2.0.17, Rician applied)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOGDIR=${TIGER_ROOT}/code_dwi/logs/qsiprep_pilot
mkdir -p "$LOGDIR"

if [[ $# -gt 0 ]]; then
  SUBJECTS=("$@")
else
  SUBJECTS=(C09 C22 G03 G22 C02 C06 G02 G25)
fi

# (Re)build the QSIPrep BIDS view (symlinks) for these subjects
python3 "${SCRIPT_DIR}/make_qsiprep_bids.py" "${SUBJECTS[@]}" || true
echo

for s in "${SUBJECTS[@]}"; do
  if [[ ! -d ${TIGER_ROOT}/data/bids_qsiprep/sub-${s}/ses-S01/fmap ]]; then
    echo "SKIP sub-${s}: not in bids_qsiprep (see make_qsiprep_bids.py output above)"
    continue
  fi
  jid=$(sbatch --parsable \
        --job-name="qsiprep_${s}" \
        --output="${LOGDIR}/qsiprep_${s}_%j.out" \
        --error="${LOGDIR}/qsiprep_${s}_%j.err" \
        "${SCRIPT_DIR}/run_qsiprep_pilot.sh" "$s")
  echo "sub-${s} -> job ${jid}"
done
