#!/bin/bash
# =============================================================================
# step1_mriqc_participant.sh
# SLURM array job script: MRIQC 24.0.2 participant level on the raw BIDS data
# (T1w + BOLD). Each echo of each BOLD run gets its own report.
#
# Called by: step1_submit_mriqc.sh
#   sbatch --array=1-N%12 step1_mriqc_participant.sh <subject_list.txt>
# Each array task processes line ${SLURM_ARRAY_TASK_ID} of the list.
#
# Quality metrics are NOT uploaded to MRIQC's public database (--no-sub)
# and usage tracking is off (--notrack).
#
# Replaces ../mriqc/step4_mriqc*.sh (MRIQC 23.1.0), 16/11/2026.
# Project: Tiger
# =============================================================================

#SBATCH --job-name=mriqc
#SBATCH --output=logs/mriqc_%A_%a.out
#SBATCH --error=logs/mriqc_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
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
scontrol update JobId="${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}" JobName="mqc_${subject}" 2>/dev/null || true

STUDY="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
DATA_DIRECTORY="${STUDY}/data"
SCRIPT_DIR="${STUDY}/code/02_qc_mriqc/mriqc_v24"

MRIQC_SINGULARITY_IMG="${SIF_DIR}/mriqc_24.0.2.sif"

# --- Cache directories --------------------------------------------------------
TEMPLATEFLOW_HOME="${HOME}/.cache/templateflow"
SINGULARITYENV_TEMPLATEFLOW_HOME="${TEMPLATEFLOW_HOME}"
mkdir -p "${TEMPLATEFLOW_HOME}"
export SINGULARITYENV_TEMPLATEFLOW_HOME

# --- Output and work directories ----------------------------------------------
OUT_DERIV_DIR="mriqc_24.0.2"
WORK_DIR="${DATA_DIRECTORY}/codes/mriqc/${subject}"
mkdir -p "${DATA_DIRECTORY}/bids/derivatives/${OUT_DERIV_DIR}"
mkdir -p "${WORK_DIR}"

# --- Log header ---------------------------------------------------------------
echo "#########################################################################"
echo "USER:              $USER"
echo "NODE:              $SLURM_NODELIST"
echo "JOB ID:            ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
echo "Subject:           ${subject}"
echo "BIDS dir:          ${DATA_DIRECTORY}/bids"
echo "Output dir:        ${DATA_DIRECTORY}/bids/derivatives/${OUT_DERIV_DIR}"
echo "MRIQC image:       ${MRIQC_SINGULARITY_IMG}"
echo "Job STARTED @      $(date)"
echo "#########################################################################"

# --- MRIQC command ------------------------------------------------------------
cmd=(
  srun singularity run
  --cleanenv
  --bind "${DATA_DIRECTORY}:/data"
  --bind "${TEMPLATEFLOW_HOME}:${TEMPLATEFLOW_HOME}"
  "${MRIQC_SINGULARITY_IMG}"
  /data/bids "/data/bids/derivatives/${OUT_DERIV_DIR}" participant
  --participant-label "${subject#sub-}"
  --modalities T1w bold
  --work-dir "/data/codes/mriqc/${subject}"
  --nprocs 8
  --omp-nthreads 4
  --mem 28
  --verbose-reports
  --no-sub
  --notrack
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
echo -e "${subject}\t${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}\t${exitcode}" >> "${SCRIPT_DIR}/mriqc_results.tsv"

# clean intermediate files
if [ $exitcode -eq 0 ]; then
    rm -rf "${WORK_DIR}"
fi

exit $exitcode
