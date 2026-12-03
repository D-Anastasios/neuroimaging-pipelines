# Neuroimaging pipelines: multi-echo fMRI and multi-shell diffusion MRI

End-to-end analysis pipelines I built during my PhD for a 3T MRI study. They take the data from raw DICOMs to group-level statistics. Everything runs on an HPC cluster as SLURM array jobs with containerized tools. Every stage has a **plan → submit → check** design, so a run can be inspected before submission and resumed after a failure.

- **fMRI:** multi-echo BOLD (3 echoes, TR 1.5 s), one gambling task with 3 runs, plus naturalistic movie and emotion tasks
- **DWI:** multi-shell diffusion (up to b = 2700) with a reverse-phase-encoded b0

> **No data are included.** The study is ongoing and unpublished. This repository contains code and documentation only, with no imaging, behavioural or participant-level files.

## Pipeline overview

```mermaid
flowchart LR
    subgraph fMRI
        A[DICOM] -->|HeuDiConv| B[BIDS]
        B --> Q[MRIQC]
        B -->|MRtrix dwidenoise| C[MP-PCA denoised<br/>multi-echo BOLD]
        C -->|fMRIPrep ME| D[Preprocessed echoes]
        B -->|fMRIPrep| D2[Vanilla fMRIPrep]
        D -->|tedana + RobustICA<br/>custom decision tree| E[ICA classification<br/>rejected ICs → confounds]
        E -->|ANTs, Lanczos| F[MNI space]
        F --> G[YAML-driven FSL FEAT<br/>L1 → L2 fixed effects → L3 FLAME 1]
        D2 --> G
        G --> R[ROI analyses]
        P[Physiological recordings] -->|FSL PNM| G
    end
    subgraph DWI
        H[BIDS DWI] -->|DESIGNER v2<br/>MP-PCA, Gibbs, topup/eddy| I[Preprocessed DWI]
        I --> J[DTI / DKI / WDKI<br/>TMI]
        I --> K[NODDI<br/>AMICO]
        I --> L[WMTI<br/>DIPY]
        H -->|QSIPrep| M[QSIPrep pilot]
        M --> N[DESIGNER vs QSIPrep<br/>quality comparison]
        I --> N
    end
```

## What I built (highlights)

- **A config-driven GLM engine (R + Python + FSL).** First-level models are declared in YAML: events, parametric modulators, confound sets and FEAT settings. The code then generates the EV files, confound matrices and `.fsf` designs for every participant, run and pipeline. A single launcher, `submit_tiger_glms.sh`, drives the build, the FEAT array jobs, fixed effects and FLAME 1 group statistics. → [`fmri/04_glm`](fmri/04_glm)
- **Design QC before any model is fitted.** Every design passes a scale-invariant estimability check, a rank and condition-number report, and an *independent* re-derivation of the design from the raw behavioural logs that shares no code with the main pipeline. → [`fmri/04_glm/05_design_qc`](fmri/04_glm/05_design_qc)
- **Multi-echo denoising:**
  - MP-PCA (`dwidenoise`) applied to multi-echo BOLD before fMRIPrep, with tSNR, degrees-of-freedom and rank QC
  - tedana with RobustICA (30 runs) and a custom decision tree
  - a side-by-side comparison of preprocessing pipelines (tSNR, positive-control contrasts)
  
  → [`fmri/03_preprocessing`](fmri/03_preprocessing)
- **Diffusion microstructure:**
  - DESIGNER v2 preprocessing, magnitude or complex data, on CPU or GPU
  - DTI, DKI and WDKI with a B1-corrected noise map
  - NODDI (AMICO) and WMTI (DIPY)
  - a quantitative comparison of DESIGNER and QSIPrep: b0 tSNR, noise floor, spherical-harmonic residuals, eddy CNR, noise smoothness, implausible-voxel fractions
  
  → [`dwi`](dwi)
- **HPC engineering:**
  - SLURM array orchestration with resumable run plans and per-run status tables
  - Singularity/Apptainer containers
  - cluster-specific failure handling (node exclusions, RAM-backed `/tmp`, rank-deficiency capture)

## Tech stack

| | |
|---|---|
| Languages | Python, R, Bash |
| Neuroimaging | fMRIPrep, MRIQC, HeuDiConv, tedana/RobustICA, FSL (FEAT, FLAME, PNM), MRtrix3, ANTs, FreeSurfer, DESIGNER v2/TMI, QSIPrep, AMICO, DIPY, nilearn, nibabel |
| Infrastructure | SLURM, Apptainer/Singularity, conda |
| Standards | BIDS, BIDS derivatives |

## Repository layout

```
├── fmri/                    fMRI pipeline (deployed as <project>/code)
│   ├── 01_bids_heudiconv/   DICOM → BIDS
│   ├── 02_qc_mriqc/         MRIQC + behavioural log / scanner-trigger checks
│   ├── 03_preprocessing/    MP-PCA, fMRIPrep (multi-echo & vanilla), tedana, MNI warp
│   ├── 04_glm/              YAML-driven FSL GLMs, design QC, higher levels
│   ├── 05_rois/             ROI construction (FreeSurfer Destrieux, literature ROIs)
│   ├── physio_scripts/      cardiac/respiratory regressors (FSL PNM)
│   ├── QC/                  completeness and BOLD-dimension checks
│   └── notebooks/           exploratory QC notebooks (outputs stripped)
├── dwi/                     diffusion pipeline (deployed as <project>/code_dwi)
│   ├── preprocessing/       DESIGNER v2
│   ├── tmi/  noddi/  wmti/  microstructure models
│   ├── qsiprep/             QSIPrep pilot
│   └── comparison/          DESIGNER vs QSIPrep comparison
├── config/                  path template (paths.example.sh)
└── environment/             Python/R requirements, container versions
```

Each pipeline folder has its own README, and the main stages have detailed documentation (usage, outputs, troubleshooting).

## Running it

The scripts assume a BIDS project on a SLURM cluster:

```bash
cp config/paths.example.sh config/paths.sh   # set TIGER_ROOT, SIF_DIR, CONDA_ROOT, FSLDIR
source config/paths.sh
ln -s "$PWD/fmri" "$TIGER_ROOT/code"         # scripts expect <project>/code and <project>/code_dwi
ln -s "$PWD/dwi"  "$TIGER_ROOT/code_dwi"
```

The expected project layout is `$TIGER_ROOT/data/bids` (raw BIDS), with derivatives under `data/bids/derivatives` and `data/bids_mppca_denoised/derivatives`. GLM outputs go to `$TIGER_ROOT/GLMs`. See [`environment/`](environment) for software versions.

Participant IDs in the usage examples (e.g. `sub-C01`) are pseudonymous codes.

## Acknowledgements

The HeuDiConv and fMRIPrep job scripts started from a template written at CRNL (Lyon) by Arnaud Fournel, Gaëlle Leroux and Isabelle Faillenot. Their credit is kept in the script headers.

## License

[MIT](LICENSE). Code only: no data are distributed.
