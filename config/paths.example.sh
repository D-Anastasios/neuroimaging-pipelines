# Copy to config/paths.sh (git-ignored), edit, then `source config/paths.sh`
# before running any pipeline script.

export TIGER_ROOT=/path/to/Tiger            # project root (holds data/, GLMs/, QC/)
export SIF_DIR=/path/to/containers          # folder with the .sif images (environment/containers.md)
export CONDA_ROOT=$HOME/miniconda3          # conda install with the analysis envs
export FSLDIR=/usr/local/fsl
export FREESURFER_HOME=/usr/local/freesurfer
# export ANTS_APPLY=/path/to/antsApplyTransforms   # optional override (05_rois)

# The scripts expect the code at $TIGER_ROOT/code (fMRI) and $TIGER_ROOT/code_dwi (DWI).
# With the repo cloned into the project root:
#   ln -s "$TIGER_ROOT/neuroimaging-pipelines/fmri" "$TIGER_ROOT/code"
#   ln -s "$TIGER_ROOT/neuroimaging-pipelines/dwi"  "$TIGER_ROOT/code_dwi"
