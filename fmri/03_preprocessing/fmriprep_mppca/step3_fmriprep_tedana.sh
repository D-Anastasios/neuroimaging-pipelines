#!/bin/bash
# =============================================================================
# step3_fmriprep_tedana.sh
# SLURM job script for fMRIPrep with multi-echo support on bids_mppca_denoised.
#
# Called by: sbatch step3_fmriprep_tedana.sh <subject> <session> <WD> <study>
# Example:   sbatch step3_fmriprep_tedana.sh sub-C01 S01 $(dirname "${TIGER_ROOT}") Tiger
#
# Based on original script by Arnaud Fournel, Gaelle Leroux, Isabelle Faillenot.
# Adapted for MPPCA-denoised pipeline by Anastasios Dadiotis, 30/03/2026.
# =============================================================================

#SBATCH --job-name=fmriPrep
#SBATCH --output=_slurm_logs/fmriprep_%j.out
#SBATCH --error=_slurm_logs/fmriprep_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=88G
#SBATCH --exclude=node10,node22

# --- Parse arguments ----------------------------------------------------------
subject=$1
session_name=$2
WD=$3
my_study=$4

# Show the subject in squeue
scontrol update JobId="${SLURM_JOB_ID}" JobName="me_${subject}" 2>/dev/null || true

STUDY="${WD}/${my_study}"
DATA_DIRECTORY="${STUDY}/data"
BIDS_DIR="${DATA_DIRECTORY}/bids_mppca_denoised"

FMRIPREP_SINGULARITY_IMG="${SIF_DIR}/fmriprep_23.2.1.sif"

# --- FreeSurfer ---------------------------------------------------------------
LOCAL_FREESURFER_DIR="${BIDS_DIR}/derivatives/freesurfer-7.1.1"
FREESURFER_HOME="${LOCAL_FREESURFER_DIR}"
SINGULARITYENV_FREESURFER_HOME="${LOCAL_FREESURFER_DIR}"
SUBJECTS_DIR="${LOCAL_FREESURFER_DIR}/subjects"
SINGULARITYENV_SUBJECTS_DIR="${SUBJECTS_DIR}"
FS_LICENSE="${LOCAL_FREESURFER_DIR}/license.txt"
SINGULARITYENV_FS_LICENSE="${LOCAL_FREESURFER_DIR}/license.txt"

mkdir -p "${SUBJECTS_DIR}"

# --- Cache directories --------------------------------------------------------
TEMPLATEFLOW_HOME="${HOME}/.cache/templateflow"
SINGULARITYENV_TEMPLATEFLOW_HOME="${TEMPLATEFLOW_HOME}"
FMRIPREP_CACHE="${HOME}/.cache/fmriprep"
SINGULARITYENV_FMRIPREP_CACHE="${FMRIPREP_CACHE}"
mkdir -p "${TEMPLATEFLOW_HOME}" "${FMRIPREP_CACHE}"

# --- Output directory ---------------------------------------------------------
FMRIPREP_DERIV_DIR="fmriprep_me"
mkdir -p "${BIDS_DIR}/derivatives/${FMRIPREP_DERIV_DIR}"
mkdir -p "${DATA_DIRECTORY}/codes"
mkdir -p ${DATA_DIRECTORY}/codes/${subject}

# --- Log header ---------------------------------------------------------------
echo "#########################################################################"
echo "USER:              $USER"
echo "NODE:              $SLURM_NODELIST"
echo "JOB ID:            $SLURM_JOBID"
echo "Subject:           ${subject}"
echo "Session:           ${session_name}"
echo "BIDS dir:          ${BIDS_DIR}"
echo "fMRIPrep image:    ${FMRIPREP_SINGULARITY_IMG}"
echo "Job STARTED @      $(date)"
echo "#########################################################################"

# --- fMRIPrep command ---------------------------------------------------------
cmd="srun singularity run \
  --cleanenv \
  --bind ${DATA_DIRECTORY}:/data \
  --bind ${LOCAL_FREESURFER_DIR}:/fsdir \
  ${FMRIPREP_SINGULARITY_IMG} \
  /data/bids_mppca_denoised /data/bids_mppca_denoised/derivatives/${FMRIPREP_DERIV_DIR} participant \
  --participant-label ${subject#sub-} \
  --work-dir /data/codes/${subject} \
  --me-output-echos \
  --mem 80000 \
  --nprocs 16 \
  --omp-nthreads 8 \
  --low-mem \
  --skip-bids-validation \
  --stop-on-first-crash \
  --write-graph \
  --fs-license-file /fsdir/license.txt \
  --fs-subjects-dir /fsdir/subjects"

echo ""
echo "Command:"
echo "$cmd"
echo ""

eval $cmd
exitcode=$?

# fMRIPrep 23.2.1 can exit 1 after "fMRIPrep finished successfully!" when a
# step after the workflow fails (cli/run.py: errno stays 1 if copying
# desc-aseg_dseg.tsv or writing the citation raises; seen when several subjects
# finish into the same output folder). Outputs are complete in that case, so
# count it as success when the log says so and there are no crash files.
SLURM_LOG="${SLURM_SUBMIT_DIR}/_slurm_logs/fmriprep_${SLURM_JOB_ID}.out"
if [ $exitcode -ne 0 ] && grep -q "fMRIPrep finished successfully" "${SLURM_LOG}" 2>/dev/null \
   && ! compgen -G "${BIDS_DIR}/derivatives/${FMRIPREP_DERIV_DIR}/${subject}/log/*/crash*" > /dev/null; then
    echo "NOTE: exit code ${exitcode} after 'fMRIPrep finished successfully' and no crash files -> treated as success"
    exitcode=0
fi

echo ""
echo "Job STOPPED @ $(date)"
echo "Exit code: ${exitcode}"
echo "#########################################################################"

# --- Log result to TSV --------------------------------------------------------
SCRIPT_DIR="${TIGER_ROOT}/code/03_preprocessing/fmriprep_mppca"
echo -e "${subject}\t${SLURM_JOBID}\t${exitcode}" >> "${SCRIPT_DIR}/fmriprep_results.tsv"

# clean intermediate files
if [ $exitcode -eq 0 ] && [ -n "${subject}" ]; then
    rm -rf "${DATA_DIRECTORY}/codes/${subject}"
fi

exit $exitcode

