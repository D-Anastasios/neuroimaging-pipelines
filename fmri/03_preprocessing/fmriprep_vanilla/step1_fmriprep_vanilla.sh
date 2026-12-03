#!/bin/bash
# =============================================================================
# step1_fmriprep_vanilla.sh
# SLURM array job script for "vanilla" fMRIPrep on the raw BIDS dataset:
# no MPPCA, no --me-output-echos, no tedana. fMRIPrep still optimally combines
# the three echoes. Comparison pipeline for the MPPCA + tedana one.
#
# Called by: step1_submit_fmriprep_vanilla.sh
#   sbatch --array=1-N%8 step1_fmriprep_vanilla.sh <subject_list.txt>
# Each array task processes line ${SLURM_ARRAY_TASK_ID} of the list.
#
# FreeSurfer outputs are shared with the MPPCA pipeline (same T1w), so both
# pipelines use identical anatomy and recon-all is not repeated.
#
# Adapted from fmriprep_mppca/step3_fmriprep_tedana.sh, 14/11/2026.
# Project: Tiger
# =============================================================================

#SBATCH --job-name=fmriPrepVan
#SBATCH --output=logs/fmriprep_vanilla_%A_%a.out
#SBATCH --error=logs/fmriprep_vanilla_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=88G
#SBATCH --exclude=node10,node22

# --- Parse arguments ----------------------------------------------------------
SUBJECT_LIST=$1

if [ -z "${SUBJECT_LIST}" ] || [ ! -f "${SUBJECT_LIST}" ]; then
    echo "ERROR: subject list not found: '${SUBJECT_LIST}'"
    exit 1
fi

subject=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${SUBJECT_LIST}")

if [ -z "${subject}" ]; then
    echo "ERROR: no subject on line ${SLURM_ARRAY_TASK_ID} of ${SUBJECT_LIST}"
    exit 1
fi

# Show the subject in squeue (array tasks otherwise share one name)
scontrol update JobId="${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}" JobName="van_${subject}" 2>/dev/null || true

STUDY="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
DATA_DIRECTORY="${STUDY}/data"
BIDS_DIR="${DATA_DIRECTORY}/bids"
SCRIPT_DIR="${STUDY}/code/03_preprocessing/fmriprep_vanilla"

FMRIPREP_SINGULARITY_IMG="${SIF_DIR}/fmriprep_23.2.1.sif"

# --- FreeSurfer (shared with the MPPCA pipeline) ------------------------------
LOCAL_FREESURFER_DIR="${DATA_DIRECTORY}/bids_mppca_denoised/derivatives/freesurfer-7.1.1"
mkdir -p "${LOCAL_FREESURFER_DIR}/subjects"

# --- Cache directories --------------------------------------------------------
TEMPLATEFLOW_HOME="${HOME}/.cache/templateflow"
SINGULARITYENV_TEMPLATEFLOW_HOME="${TEMPLATEFLOW_HOME}"
FMRIPREP_CACHE="${HOME}/.cache/fmriprep"
SINGULARITYENV_FMRIPREP_CACHE="${FMRIPREP_CACHE}"
mkdir -p "${TEMPLATEFLOW_HOME}" "${FMRIPREP_CACHE}"

# --- Output and work directories ----------------------------------------------
FMRIPREP_DERIV_DIR="fmriprep_vanilla"
WORK_DIR="${DATA_DIRECTORY}/codes/vanilla/${subject}"
mkdir -p "${BIDS_DIR}/derivatives/${FMRIPREP_DERIV_DIR}"
mkdir -p "${WORK_DIR}"

# --- Log header ---------------------------------------------------------------
echo "#########################################################################"
echo "USER:              $USER"
echo "NODE:              $SLURM_NODELIST"
echo "JOB ID:            ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
echo "Subject:           ${subject}"
echo "BIDS dir:          ${BIDS_DIR}"
echo "Output dir:        ${BIDS_DIR}/derivatives/${FMRIPREP_DERIV_DIR}"
echo "FreeSurfer dir:    ${LOCAL_FREESURFER_DIR}/subjects"
echo "fMRIPrep image:    ${FMRIPREP_SINGULARITY_IMG}"
echo "Job STARTED @      $(date)"
echo "#########################################################################"

# --- fMRIPrep command ---------------------------------------------------------
cmd=(
  srun singularity run
  --cleanenv
  --bind "${DATA_DIRECTORY}:/data"
  --bind "${LOCAL_FREESURFER_DIR}:/fsdir"
  "${FMRIPREP_SINGULARITY_IMG}"
  /data/bids "/data/bids/derivatives/${FMRIPREP_DERIV_DIR}" participant
  --participant-label "${subject#sub-}"
  --work-dir "/data/codes/vanilla/${subject}"
  --output-spaces MNI152NLin2009cAsym:res-native
  --mem 80000
  --nprocs 16
  --omp-nthreads 8
  --low-mem
  --skip-bids-validation
  --stop-on-first-crash
  --write-graph
  --fs-license-file /fsdir/license.txt
  --fs-subjects-dir /fsdir/subjects
)

echo ""
echo "Command:"
echo "${cmd[*]}"
echo ""

"${cmd[@]}"
exitcode=$?

echo ""
echo "Job STOPPED @ $(date)"
echo "Exit code: ${exitcode}"
echo "#########################################################################"

# --- Log result to TSV --------------------------------------------------------
echo -e "${subject}\t${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}\t${exitcode}" >> "${SCRIPT_DIR}/fmriprep_results.tsv"

# clean intermediate files
if [ $exitcode -eq 0 ]; then
    rm -rf "${WORK_DIR}"
fi

exit $exitcode
