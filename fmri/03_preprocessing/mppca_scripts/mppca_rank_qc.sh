#!/bin/bash
#SBATCH --job-name=mppca_rank_qc
# logs go to an existing directory: SLURM cannot create it, and a missing
# log dir makes the job fail at launch with nothing written anywhere.
#SBATCH --output=logs/mppca_rank_%j.out
#SBATCH --error=logs/mppca_rank_%j.err
#SBATCH --time=24:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=12
# ---------------------------------------------------------------------------
# code/03_preprocessing/mppca_scripts/mppca_rank_qc.sh
#
# Submit:   sbatch mppca_rank_qc.sh
# Or run interactively:  ./mppca_rank_qc.sh
#
# QC: how much rank did MPPCA actually remove?
#
# Re-runs dwidenoise with -rank on a couple of runs, using EXACTLY the
# parameters of the original pipeline (no -extent, no -estimator, so MRtrix
# defaults: 5x5x5 patch = 125 voxels), and adds only the -rank output.
# The rank map is only comparable to what was actually removed if the
# parameters match, so do not add options here.
#
# Writes to QC/mppca_rank/ - the real denoised data is never touched.
#
# Run inside an interactive allocation or via sbatch; each file takes
# minutes, not seconds, and this should not sit on the login node.
# ---------------------------------------------------------------------------
# Conda activation MUST come before `set -u`: conda's shell hooks reference
# unset variables and abort under it. This is why submit_denoise_array.sh
# has no `set -e` line.
source ${CONDA_ROOT:-$HOME/miniconda3}/etc/profile.d/conda.sh
conda activate crnlenv

set -euo pipefail

command -v dwidenoise >/dev/null || {
  echo "ERROR: dwidenoise not on PATH after activating crnlenv"; exit 1; }

if ! dwidenoise -help 2>&1 | grep -q -- "-rank"; then
  echo "ERROR: this MRtrix build has no -rank option."
  echo "       dwidenoise -help | head -40   to check the version."
  exit 1
fi

ROOT="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
BIDS="$ROOT/data/bids"
OUT="$ROOT/QC/mppca_rank"
mkdir -p "$OUT" "$OUT/logs"

SUBJECTS=(sub-C01 sub-C02)
TASK=SkewedGambling
RUN=run-01
ECHOES=(2)            # add 1 and 3 once you have seen how long one takes:
                      # rank differs by echo, later echoes have lower SNR

echo "output: $OUT"
echo

for S in "${SUBJECTS[@]}"; do
  for E in "${ECHOES[@]}"; do
    TAG="${S}_${RUN}_echo-${E}"
    IN="$BIDS/$S/ses-S01/func/${S}_ses-S01_task-${TASK}_${RUN}_echo-${E}_bold.nii.gz"

    if [[ ! -f "$IN" ]]; then
      echo "MISSING  $IN"
      continue
    fi

    echo "=== $TAG"
    if [[ -f "$OUT/${TAG}_rank.nii.gz" ]]; then
      echo "    rank map exists, skipping"
      continue
    fi

    dwidenoise "$IN" \
        "$OUT/${TAG}_denoised.nii.gz" \
        -noise "$OUT/${TAG}_noise.nii.gz" \
        -rank  "$OUT/${TAG}_rank.nii.gz" \
        -force
  done
done

# ---------------------------------------------------------------------------
# Summary: rank inside the brain
#
# With the default 5x5x5 extent the patch matrix is 125 voxels x 535 volumes,
# so the estimated signal rank is bounded above by 125. "Rank" is the number
# of components RETAINED; 125 - rank were discarded from that patch.
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
printf "%-28s %7s %7s %7s %7s\n" "file" "mean" "p5" "p50" "p95"
echo "=============================================================="

for R in "$OUT"/*_rank.nii.gz; do
  [[ -e "$R" ]] || { echo "no rank maps produced"; break; }
  TAG=$(basename "$R" _rank.nii.gz)

  # rough brain mask from the raw run, once per tag
  MASK="$OUT/${TAG}_brainmask.nii.gz"
  if [[ ! -f "$MASK" ]]; then
    fslmaths "$OUT/${TAG}_denoised.nii.gz" -Tmean "$OUT/${TAG}_tmean.nii.gz"
    bet "$OUT/${TAG}_tmean.nii.gz" "$OUT/${TAG}_bet" -m -n -f 0.3
    mv "$OUT/${TAG}_bet_mask.nii.gz" "$MASK"
  fi

  read -r MEAN P5 P50 P95 < <(fslstats "$R" -k "$MASK" -M -P 5 -P 50 -P 95)
  printf "%-28s %7.1f %7.1f %7.1f %7.1f\n" "$TAG" "$MEAN" "$P5" "$P50" "$P95"
done

echo "=============================================================="
echo
echo "Read it like this:"
echo "  rank ~= 125   MPPCA kept almost everything; it did very little."
echo "  rank ~=  60   about half the local subspace discarded."
echo "  rank <   30   very aggressive."
echo
echo "Then LOOK at one map - the spatial pattern is the real payoff:"
echo "  fsleyes $OUT/${SUBJECTS[0]}_${RUN}_echo-${ECHOES[0]}_tmean.nii.gz \\"
echo "          $OUT/${SUBJECTS[0]}_${RUN}_echo-${ECHOES[0]}_rank.nii.gz -cm hot"
echo
echo "  follows tissue/anatomy      -> behaving as intended"
echo "  follows coil geometry, i.e. lowest near the skull and rising toward"
echo "  the centre, or a clear left/right or front/back gradient"
echo "                              -> the g-factor precondition is failing:"
echo "                                 MPPCA assumes i.i.d. noise, and"
echo "                                 parallel imaging makes noise variance"
echo "                                 spatially non-uniform. NORDIC solves"
echo "                                 this with g-factor normalisation;"
echo "                                 dwidenoise on magnitude data does not."
echo
# ---------------------------------------------------------------------------
# The number that actually matters: temporal DoF cost of the output
# ---------------------------------------------------------------------------
echo
echo "=============================================================="
echo "Effective degrees of freedom (numerical rank, raw vs MPPCA)"
echo "=============================================================="
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
for S in "${SUBJECTS[@]}"; do
  for E in "${ECHOES[@]}"; do
    if [[ -f "$OUT/${S}_${RUN}_echo-${E}_denoised.nii.gz" ]]; then
      echo
      python "$HERE/mppca_dof_qc.py" "$S" "$RUN" "$E" || \
        echo "  (mppca_dof_qc.py failed for $S run $RUN echo $E)"
    fi
  done
done

echo
echo "NOTE: the rank map is per-patch. dwidenoise slides overlapping patches"
echo "and averages, so the temporal DoF of the OUTPUT is higher than any"
echo "single patch rank. Treat these numbers as an upper bound on rank loss,"
echo "not as K for the t-inflation formula. Use mppca_dof_qc.py for that."
