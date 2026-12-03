#!/bin/bash
#SBATCH --job-name=compare_pipelines
#SBATCH --partition=CPU
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --exclude=node8,node22
#SBATCH --output=logs/compare_%j.out
#SBATCH --error=logs/compare_%j.err
#
# Step 2 of the DESIGNER vs QSIPrep comparison (after submit_qsiprep_fits.sh finished).
#   sbatch run_compare.sh                 # 8 pilot subjects
#   sbatch run_compare.sh --subjects C09  # extra arguments go to compare_pipelines.py

set -euo pipefail
set +eu
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate crnlenv
set -eu
cd ${TIGER_ROOT}/code_dwi/comparison
python -u compare_pipelines.py "$@"   # -u: unbuffered, so progress shows in the .out log
