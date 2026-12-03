#!/bin/bash
#SBATCH --partition=CPU
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --exclude=node8,node22
#
# QSIPrep pilot for the DESIGNER vs QSIPrep comparison (one subject per job).
# Submit with submit_qsiprep_pilot.sh, which sets --job-name and --output.
#   Usage: sbatch run_qsiprep_pilot.sh <SUBJECT_ID>   (e.g. C09, without "sub-")
#
# Settings chosen to be comparable with DESIGNER:
#   - native 1.8 mm output (no upsampling)
#   - RPG Gibbs correction (partial Fourier 6/8, like DESIGNER -degibbs)
#   - MP-PCA denoising (dwidenoise, default)
#   - input: bids_qsiprep view (make_qsiprep_bids.py): reverse-PE b0 as fmap/_epi with
#     IntendedFor, so QSIPrep runs TOPUP (b0 pair) + eddy on the b2700 series only,
#     like DESIGNER -rpe_pair. The raw BIDS has the PA b0 in dwi/, which QSIPrep
#     wrongly concatenated as an rpe_series (eddy crash, job 106971).
#   - BIDS filter: b2700 magnitude dwi from ses-S01; T1w from any session (G22: ses-S02)
#   - work dir on /mnt/data, not node /tmp (may be RAM-backed)

set -euo pipefail

SUBJ="${1:?Usage: sbatch run_qsiprep_pilot.sh <SUBJECT_ID>}"

BIDS=${TIGER_ROOT}/data/bids_qsiprep   # symlink view built by make_qsiprep_bids.py
OUT=${TIGER_ROOT}/data/derivatives/dwi/qsiprep_pilot
WORK_ROOT=${TIGER_ROOT}/data/derivatives/dwi/qsiprep_pilot_work
IMG=${SIF_DIR}/qsiprep_0.23.0.sif
FILTER=${TIGER_ROOT}/code_dwi/qsiprep/qsiprep_bids_filter.json

NTHREADS=${SLURM_CPUS_PER_TASK:-12}
MEM_MB=30000                     # a bit below --mem so QSIPrep stays inside the SLURM limit (C09 peaked at 21.8 GB)
WORKDIR="${WORK_ROOT}/sub-${SUBJ}_${SLURM_JOB_ID:-manual}"

if [[ ! -d "${BIDS}/sub-${SUBJ}/ses-S01/fmap" ]]; then
  echo "ERROR: sub-${SUBJ} not in ${BIDS}. Run: python3 make_qsiprep_bids.py ${SUBJ}"
  exit 1
fi

mkdir -p "$OUT" "$WORKDIR"

# Prevent thread oversubscription
export OMP_NUM_THREADS=$NTHREADS
export MKL_NUM_THREADS=$NTHREADS
export OPENBLAS_NUM_THREADS=$NTHREADS

echo "========================================"
echo "  QSIPrep pilot — sub-${SUBJ}"
echo "  Started: $(date)"
echo "  Node:    $(hostname)"
echo "  Job ID:  ${SLURM_JOB_ID:-none}"
echo "  Image:   ${IMG}"
echo "  Workdir: ${WORKDIR}"
echo "========================================"

START=$(date +%s)
set +e
singularity run --cleanenv \
  -B /mnt/data:/mnt/data \
  "$IMG" \
  "$BIDS" \
  "$OUT" \
  participant \
  --participant-label "$SUBJ" \
  --bids-filter-file "$FILTER" \
  --work-dir "$WORKDIR" \
  --nthreads "$NTHREADS" \
  --omp-nthreads 6 \
  --mem-mb "$MEM_MB" \
  --output-resolution 1.8 \
  --denoise-method dwidenoise \
  --unringing-method rpg \
  --hmc-model eddy \
  --skip-bids-validation \
  --notrack
EXIT=$?
set -e

DUR_MIN=$(( ($(date +%s) - START) / 60 ))
if [[ $EXIT -ne 0 ]]; then
  echo "FAILED: sub-${SUBJ} (exit $EXIT) after ${DUR_MIN} min. Work dir kept: ${WORKDIR}"
  exit $EXIT
fi

echo "SUCCESS: sub-${SUBJ} in ${DUR_MIN} min"
# Work dir is large and not needed after success
rm -rf "$WORKDIR"
echo "Completed: $(date)"
