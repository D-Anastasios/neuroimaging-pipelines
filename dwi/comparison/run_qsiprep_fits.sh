#!/bin/bash
#SBATCH --partition=CPU
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --exclude=node8,node22
#
# Fit TMI (DTI/DKI/WDKI) and NODDI (AMICO) on the QSIPrep pilot output, with the
# same settings as the DESIGNER-based fits, so the pipeline comparison only
# differs in the preprocessing.
#   Usage: sbatch run_qsiprep_fits.sh <SUBJECT_ID>     (submit_qsiprep_fits.sh does this)
#
# Same as the DESIGNER fits (tmi/tmi_utils.py, noddi/noddi_utils.py):
#   TMI v2.0.17: -DTI -DKI -WDKI -akc_outliers -fit_constraints 0,0,0 -bshape 1 -echo_time 80
#   AMICO NODDI: fsl2scheme bStep=100, b0_thr=50, default NODDI model
# Not done for QSIPrep: SMI (needs a noise map; QSIPrep does not output one).
# Gradients: FSL bval/bvec exported by MRtrix from QSIPrep's MRtrix table (.b),
# so they match the T1w-space image exactly.

set -euo pipefail

SUBJ="${1:?Usage: sbatch run_qsiprep_fits.sh <SUBJECT_ID>}"
SES=ses-S01
SIF=${SIF_DIR}/designer2_v2.0.17.sif
QSI=${TIGER_ROOT}/data/derivatives/dwi/qsiprep_pilot/sub-${SUBJ}/${SES}/dwi
OUT=${TIGER_ROOT}/data/derivatives/dwi/comparison/qsiprep_fits/sub-${SUBJ}
NCORES=${SLURM_CPUS_PER_TASK:-16}

DWI=$(ls ${QSI}/sub-${SUBJ}_${SES}_*_space-T1w_desc-preproc_dwi.nii.gz)
PFX=${DWI%_desc-preproc_dwi.nii.gz}
MASK=${PFX}_desc-brain_mask.nii.gz
GRAD=${PFX}_desc-preproc_dwi.b

mkdir -p "${OUT}/tmi" "${OUT}/noddi/maps"
echo "=== QSIPrep fits: sub-${SUBJ} on $(hostname), $(date) ==="
echo "DWI:  ${DWI}"
echo "Mask: ${MASK}"
START=$SECONDS

# 1. Gradients in FSL format for this exact image
singularity exec --bind /mnt/data:/mnt/data "$SIF" \
  mrinfo -quiet "$DWI" -grad "$GRAD" -export_grad_fsl "${OUT}/dwi.bvec" "${OUT}/dwi.bval"

# 2. TMI: DTI, DKI, WDKI (same flags as the DESIGNER fits, without SMI/sigma)
singularity run --bind /mnt/data:/mnt/data "$SIF" tmi \
  -DTI -DKI -WDKI \
  -akc_outliers -fit_constraints 0,0,0 \
  -bshape 1 -echo_time 80 \
  -mask "$MASK" \
  -fslbval "${OUT}/dwi.bval" -fslbvec "${OUT}/dwi.bvec" \
  -n_cores "$NCORES" \
  -scratch "${OUT}/tmi/scratch" -nocleanup -force \
  "$DWI" "${OUT}/tmi/maps"

# 3. NODDI with AMICO (same settings as noddi_utils.fit_noddi_subject)
set +eu
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate crnlenv
set -eu
python - <<EOF
import amico
amico.core.setup()
amico.util.fsl2scheme("${OUT}/dwi.bval", "${OUT}/dwi.bvec",
                      schemeFilename="${OUT}/noddi/dwi.scheme", bStep=100)
ae = amico.Evaluation("${OUT}/noddi", output_path="${OUT}/noddi/maps")
ae.load_data(dwi_filename="${DWI}", scheme_filename="${OUT}/noddi/dwi.scheme",
             mask_filename="${MASK}", b0_thr=50)
ae.set_model("NODDI")
ae.generate_kernels(regenerate=True)
ae.load_kernels()
ae.fit()
ae.save_results()
EOF

echo "completed: $(date -Iseconds)  duration_s: $(( SECONDS - START ))" > "${OUT}/status.done"
echo "SUCCESS: sub-${SUBJ} in $(( (SECONDS - START) / 60 )) min"
