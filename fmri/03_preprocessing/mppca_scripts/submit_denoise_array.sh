#!/bin/bash
#
# Submit MPPCA denoising array job with dynamic array size from manifest
# Author: Anastasios Dadiotis
# Date: February 4, 2026
# Project: Tiger
#
# Usage:
#   1. python denoise_functional.py --create-manifest
#   2. bash submit_denoise_array.sh
#

set -e  # Exit on error

# Paths
MANIFEST="${TIGER_ROOT}/code/denoise_manifest.tsv"
SCRIPT_DIR="${TIGER_ROOT}/code/03_preprocessing/mppca_scripts"

# Check manifest exists
if [ ! -f "${MANIFEST}" ]; then
    echo "ERROR: Manifest not found: ${MANIFEST}"
    echo "Run: python denoise_functional.py --create-manifest"
    exit 1
fi

# Count tasks (excluding header line)
TOTAL_TASKS=$(tail -n +2 "${MANIFEST}" | wc -l)

if [ ${TOTAL_TASKS} -eq 0 ]; then
    echo "ERROR: Manifest is empty"
    exit 1
fi

echo "==============================================="
echo "MPPCA Denoising - SLURM Array Job Submission"
echo "==============================================="
echo "Manifest: ${MANIFEST}"
echo "Total tasks: ${TOTAL_TASKS}"
echo "Parallel tasks: 40" 
echo "==============================================="

# Submit job with dynamic array size
sbatch --array=1-${TOTAL_TASKS}%40 << 'EOF'
#!/bin/bash
#SBATCH --job-name=mppca_denoise
#SBATCH --output=logs/slurm_%A_%a.out
#SBATCH --error=logs/slurm_%A_%a.err
#SBATCH --time=24:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4

# Activate conda environment
source ${CONDA_ROOT:-$HOME/miniconda3}/etc/profile.d/conda.sh
conda activate crnlenv

# Set script path
SCRIPT="${TIGER_ROOT}/code/03_preprocessing/mppca_scripts/denoise_functional.py"

# Get task ID from SLURM
TASK_ID=${SLURM_ARRAY_TASK_ID}

echo "==============================================="
echo "SLURM Job ID: ${SLURM_ARRAY_JOB_ID}"
echo "SLURM Array Task ID: ${TASK_ID}"
echo "Running on: $(hostname)"
echo "Start time: $(date)"
echo "==============================================="

# Run denoising for this task
python ${SCRIPT} --run-task ${TASK_ID}

EXIT_CODE=$?

echo "==============================================="
echo "End time: $(date)"
echo "Exit code: ${EXIT_CODE}"
echo "==============================================="

exit ${EXIT_CODE}
EOF

echo "Job submitted successfully!"
echo "Monitor with: squeue -u \$USER"
echo "Check progress: python denoise_functional.py --check-completion"