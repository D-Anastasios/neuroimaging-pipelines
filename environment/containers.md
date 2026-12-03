# Containers and external software

All heavy tools run from Apptainer/Singularity images on a SLURM cluster.
Point `SIF_DIR` (see `config/paths.example.sh`) at the folder holding these images.

| Image | Version | Used by |
|---|---|---|
| `heudiconv_1.1.0.sif` | HeuDiConv 1.1.0 | `fmri/01_bids_heudiconv` |
| `mriqc_24.0.2.sif` | MRIQC 24.0.2 | `fmri/02_qc_mriqc` |
| `fmriprep_23.2.1.sif` | fMRIPrep 23.2.1 (also provides `antsApplyTransforms`) | `fmri/03_preprocessing/fmriprep_*`, `warp_to_mni` |
| `designer2_v2.0.13.sif`, `designer2_v2.0.17.sif` | DESIGNER v2 (+ TMI) | `dwi/preprocessing`, `dwi/tmi`, `dwi/comparison` |
| `qsiprep_0.23.0.sif` | QSIPrep 0.23.0 | `dwi/qsiprep` |

Software installed outside the containers:

- **FSL 6.0.7** (FEAT, FLAME, PNM): `fmri/04_glm`, `fmri/physio_scripts`
- **MRtrix3** (`dwidenoise`, MP-PCA): `fmri/03_preprocessing/mppca_scripts`
- **FreeSurfer 7.1.1** + a license file: fMRIPrep, `fmri/05_rois`
- **tedana** with RobustICA (conda): `fmri/03_preprocessing/robust_tedana`
- **R ≥ 4.2**: see `R_packages.txt`
