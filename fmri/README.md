# fMRI pipeline

Multi-echo task and naturalistic fMRI, from DICOM to group-level FEAT. It runs on a SLURM cluster, and the scripts expect this folder at `$TIGER_ROOT/code` (see the [top-level README](../README.md#running-it)).

**Data:** 3 echoes, TR = 1.5 s, one session. Four tasks:
- `SkewedGambling`: 3 runs × 51 trials
- `BigBuckBunny` and `PartlyCloudy`: movie watching
- `Hariri`: an emotional face-matching task

## Stages

| # | Folder | What it does | Entry point |
|---|---|---|---|
| 1 | [`01_bids_heudiconv`](01_bids_heudiconv) | DICOM → BIDS with HeuDiConv; study heuristic for multi-echo BOLD, field maps and physio | `step1_heudiconv.sh` (discover) → `step3_heudiconv.sh` (convert) |
| 2 | [`02_qc_mriqc`](02_qc_mriqc) | MRIQC 24 per participant (T1w, every echo) + group report; R check of PsychoPy logs against scanner triggers | `mriqc_v24/step1_submit_mriqc.sh`, `step2_mriqc_group.sh` |
| 3a | [`03_preprocessing/mppca_scripts`](03_preprocessing/mppca_scripts) | MP-PCA thermal denoising (MRtrix `dwidenoise`) of each echo before preprocessing; tSNR, DoF and rank QC | `denoise_functional.py --create-manifest` → `submit_denoise_array.sh` |
| 3b | [`03_preprocessing/fmriprep_mppca`](03_preprocessing/fmriprep_mppca) | fMRIPrep 23.2.1 in multi-echo mode on the denoised data (IntendedFor fix, echo trimming) | `step3_submit_fmriprep_all.sh` |
| 3c | [`03_preprocessing/fmriprep_vanilla`](03_preprocessing/fmriprep_vanilla) | Standard fMRIPrep on the raw BIDS data, the comparison pipeline | `step1_submit_fmriprep_vanilla.sh` |
| 3d | [`03_preprocessing/robust_tedana`](03_preprocessing/robust_tedana) | tedana ME-ICA with RobustICA (30 runs) and a custom decision tree (`robust_tedana_2025.json`) | `plan_tedana_runs.py` → `submit_tedana_array.sh` |
| 3e | [`03_preprocessing/warp_to_mni`](03_preprocessing/warp_to_mni) | Native → MNI152NLin2009cAsym with fMRIPrep transforms (ANTs, Lanczos), 6 QC checks | `plan_warp_to_mni.py` → `submit_warp_array.sh` → `qc_warp_to_mni.py` |
| 4 | [`04_glm`](04_glm) | YAML-defined GLMs → EVs, confounds, `.fsf` → design QC → FEAT L1 → fixed effects (L2) → FLAME 1 (L3) | `submit_tiger_glms.sh --stage build \| level1 \| status` |
| 5 | [`05_rois`](05_rois) | Subject-space FreeSurfer (Destrieux) insula ROIs brought to the first-level grid | `make_freesurfer_insula_rois.py` |
| — | [`physio_scripts`](physio_scripts) | Siemens PhysioLog → cardiac/respiratory traces → FSL PNM regressors | `step07_physio_regressors.sh` |
| — | [`QC`](QC) | tedana completeness, final BOLD dimensions per pipeline, rerun-script generator | `check_tedana_completeness.py` |
| — | [`notebooks`](notebooks) | tSNR pipeline comparison, tedana PCA components, positive-control contrasts (outputs stripped) | — |

## Two preprocessing options compared

The GLMs run on both options, so the effect of the denoising choices can be measured. `04_glm/06_higher_level/pipeline_diff.py` computes the difference.

| | Option 1 | Option 2 |
|---|---|---|
| Denoising | MP-PCA on each echo → fMRIPrep multi-echo → tedana | none |
| BOLD used | fMRIPrep-ME optimally combined echoes (`mppca_optcom`) | fMRIPrep output (`vanilla`) |
| Confounds | 12 motion + 5 aCompCor + tedana-rejected components, orthogonalised against accepted ones | 12 motion + 5 aCompCor |

## GLM design (04_glm)

Models are declared in YAML (`00_configs/glm_models.yml`), and the analysis config (`00_configs/tiger_basic_glms_craving.yml`) selects the models, sample and pipeline options. A model consists of:
- events with actual-duration boxcars
- parametric modulators: expected value, variance, skew, loss probability, latent mood, outcome, ratings
- split regressors
- per-model FEAT settings

The build stage turns this into, for every participant × run × option:
- EV files (`01_regressors`)
- confound matrices (`02_confounds`)
- FEAT designs (`03_designs`)

**Design QC (`05_design_qc`)** checks every design before FEAT runs:
- `check_estimability.py`: a scale-invariant estimability gate. Non-estimable designs are marked `NOT_ESTIMATED` and skipped.
- `design_qc.py`: a report with condition numbers, cell counts and omitted EVs.
- `independent_design_check.py`: rebuilds the designs from the raw behavioural logs without the pipeline's code, then compares.

Further documentation:
- [`README_tiger_glms.md`](04_glm/README_tiger_glms.md): how to run the GLMs, and the decision register
- [`tiger_glm_spec.md`](04_glm/tiger_glm_spec.md): the model specification
- [`README_yaml_models.md`](04_glm/README_yaml_models.md): the YAML schema
- [`README_per_trial_evs.md`](04_glm/README_per_trial_evs.md): trial-wise models for MVPA and signatures
- [`TROUBLESHOOTING.md`](04_glm/TROUBLESHOOTING.md)

## Common patterns

- **Plan → submit → check.** A planner writes a TSV with one row per unit of work, an array job processes the rows, and a checker writes a status table. Completed rows are skipped, so any stage can be re-run safely.
- **Paths** come from `TIGER_ROOT`, `SIF_DIR` and `CONDA_ROOT` (see `config/paths.example.sh`).
- **SLURM logs** go to `logs/` relative to the submission directory. Create it before submitting.
