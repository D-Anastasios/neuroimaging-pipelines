# Robust Tedana ME-ICA Pipeline Documentation

**Author:** Anastasios Dadiotis  
**Date:** 01/04/2026  
**Project:** Tiger  

---

## Table of Contents

1. [Overview](#overview)
2. [Pipeline Structure](#pipeline-structure)
3. [Data Organization](#data-organization)
4. [Step 1: Plan Runs](#step-1-plan-runs)
5. [Step 2: Submit Array Job](#step-2-submit-array-job)
6. [Step 3: Monitor & Resume](#step-3-monitor--resume)
7. [Troubleshooting](#troubleshooting)
8. [File Inventory](#file-inventory)

---

## Overview

This pipeline runs **robust-tedana** (multi-echo ICA denoising) on fMRIPrep-preprocessed multi-echo BOLD data. It uses RobustICA with 30 runs and a custom decision tree for component classification. Operates on MPPCA-denoised → fMRIPrep outputs.

### Position in Processing Chain

```
Raw BIDS → MPPCA denoising → fMRIPrep (multi-echo) → **Tedana** → Warp to MNI
```

### Key Features
- Processes all 4 tasks (BigBuckBunny, Hariri, PartlyCloudy, SkewedGambling)
- Plan/execute separation: inspect run plan before submitting
- Parallel processing via SLURM array jobs (max 20 concurrent)
- Fully resumable: completed runs are skipped, incomplete runs are cleaned and rerun
- Flexible targeting: all subjects, one subject, one task, or one run

### Fixed Parameters

| Parameter | Value |
|-----------|-------|
| Echo times | 13.4, 34.42, 55.44 ms |
| tedpca | 0.875 (variance threshold) |
| ICA method | robustica |
| Robust ICA runs | 30 |
| Decision tree | `robust_tedana_2025.json` |
| Threads per job | 8 |

### Dataset Characteristics
- **Subjects:** 48 (sub-G22 excluded — no T1w)
- **Tasks:** BigBuckBunny (1 run), Hariri (1 run), PartlyCloudy (1 run), SkewedGambling (runs 01–03)
- **Echoes:** 3 per acquisition
- **Session:** ses-S01

---

## Pipeline Structure

### Scripts
```
$TIGER_ROOT/code/03_preprocessing/
├── plan_tedana_runs.py         # Scan fmriprep_me, write run plan TSV
├── submit_tedana_array.sh      # Generate plan + sbatch array job
├── run_tedana_task.sh           # SLURM job: one array task = one tedana run
├── robust_tedana_2025.json      # Custom decision tree for component classification
├── tedana_run_plan.tsv          # Auto-generated run plan (do not edit manually)
└── logs_outs_errors/
    └── tedana/
        ├── tedana_{jobid}_{taskid}.out
        └── tedana_{jobid}_{taskid}.err
```

### Dependencies
- **Python 3.9+** (for plan_tedana_runs.py — uses only stdlib)
- **tedana** (installed in crnlenv)
- **FSL** (fslinfo used by legacy scripts; not required by current pipeline)
- **SLURM** workload manager
- **Conda environment:** crnlenv

---

## Data Organization

### Input (fMRIPrep multi-echo outputs)
```
$TIGER_ROOT/data/bids_mppca_denoised/derivatives/fmriprep_me/
├── sub-C01/
│   └── ses-S01/
│       └── func/
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-1_desc-preproc_bold.nii.gz
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-2_desc-preproc_bold.nii.gz
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-3_desc-preproc_bold.nii.gz
│           ├── sub-C01_ses-S01_task-BigBuckBunny_desc-brain_mask.nii.gz
│           ├── ... (Hariri, PartlyCloudy: same pattern, no run label)
│           ├── sub-C01_ses-S01_task-SkewedGambling_run-01_echo-1_desc-preproc_bold.nii.gz
│           ├── sub-C01_ses-S01_task-SkewedGambling_run-01_echo-2_desc-preproc_bold.nii.gz
│           ├── sub-C01_ses-S01_task-SkewedGambling_run-01_echo-3_desc-preproc_bold.nii.gz
│           ├── sub-C01_ses-S01_task-SkewedGambling_run-01_desc-brain_mask.nii.gz
│           └── ... (run-02, run-03)
└── ...
```

### Output (Tedana derivatives)
```
$TIGER_ROOT/data/bids_mppca_denoised/derivatives/tedana/
├── sub-C01/
│   └── ses-S01/
│       ├── sub-C01_ses-S01_task-BigBuckBunny/
│       │   ├── desc-denoised_bold.nii.gz            ← ME-ICA denoised (primary output)
│       │   ├── desc-optcomDenoised_bold.nii.gz       ← optimally combined (no ICA)
│       │   ├── desc-optcom_bold.nii.gz               ← optimally combined (before denoising)
│       │   ├── desc-tedana_metrics.tsv               ← component metrics table
│       │   ├── desc-tedana_registry.json             ← output registry
│       │   ├── tedana_report.html                    ← interactive QC report
│       │   ├── desc-ICA_mixing.tsv                   ← ICA mixing matrix
│       │   ├── desc-ICA_stat-z_components.nii.gz     ← component z-maps
│       │   └── figures/                              ← component diagnostic plots
│       │
│       ├── sub-C01_ses-S01_task-Hariri/
│       │   └── ... (same structure)
│       ├── sub-C01_ses-S01_task-PartlyCloudy/
│       │   └── ... (same structure)
│       ├── sub-C01_ses-S01_task-SkewedGambling_run-01/
│       │   └── ... (same structure)
│       ├── sub-C01_ses-S01_task-SkewedGambling_run-02/
│       │   └── ... (same structure)
│       └── sub-C01_ses-S01_task-SkewedGambling_run-03/
│           └── ... (same structure)
└── ...
```

### Completion Flag
A run is considered **done** when `desc-denoised_bold.nii.gz` exists in its output directory. Incomplete output directories (e.g., from a timed-out job) are automatically deleted and rerun.

---

## Step 1: Plan Runs

### 1.1 Activate Environment

```bash
conda activate crnlenv
cd $TIGER_ROOT/code/03_preprocessing
```

### 1.2 Generate Run Plan

```bash
# All subjects, all tasks
python plan_tedana_runs.py

# Filtered
python plan_tedana_runs.py --subject sub-C01
python plan_tedana_runs.py --subject sub-C01 --task SkewedGambling
python plan_tedana_runs.py --subject sub-C01 --task SkewedGambling --run 01
```

**What it does:**
- Scans `fmriprep_me/` for all echo-1 preprocessed BOLDs
- Applies optional subject/task/run filters
- Writes `tedana_run_plan.tsv` with columns:
  - `task_id`: Array index (0-based)
  - `subject`: e.g., sub-C01
  - `session`: ses-S01
  - `task`: e.g., SkewedGambling
  - `run`: e.g., 01 (empty for single-run tasks)
  - `prefix`: Full BIDS prefix (used to locate echo files and name output dir)
  - `func_dir`: Path to fMRIPrep func directory

### 1.3 Check Completion Status

```bash
python plan_tedana_runs.py --status
```

**Output example:**
```
Tedana run status (288 total):
  Completed: 120/288
  Pending:   168/288

  BigBuckBunny: 40/48
  Hariri: 30/48
  PartlyCloudy: 25/48
  SkewedGambling: 25/144
```

---

## Step 2: Submit Array Job

### 2.1 Launch

```bash
# All subjects, all tasks
bash submit_tedana_array.sh

# Single subject
bash submit_tedana_array.sh --subject sub-C01

# Single subject + task
bash submit_tedana_array.sh --subject sub-C01 --task SkewedGambling

# Single run
bash submit_tedana_array.sh --subject sub-C01 --task SkewedGambling --run 01

# Check status without submitting
bash submit_tedana_array.sh --status
```

**What it does:**
1. Calls `plan_tedana_runs.py` with any filters → writes `tedana_run_plan.tsv`
2. Counts rows, submits `sbatch --array=0-N%20 run_tedana_task.sh`
3. Passes `PLAN_TSV` path via `--export`

### 2.2 What Each Array Task Does

1. Reads its row from `tedana_run_plan.tsv` using `SLURM_ARRAY_TASK_ID`
2. Checks if `desc-denoised_bold.nii.gz` already exists → **skip if done**
3. If output dir exists but is incomplete → **delete and rerun**
4. Validates all 3 echo files + brain mask exist
5. Runs tedana:
   ```
   tedana \
     -d echo1.nii.gz echo2.nii.gz echo3.nii.gz \
     -e 13.4 34.42 55.44 \
     --mask brain_mask.nii.gz \
     --out-dir <output_dir> \
     --tedpca 0.875 \
     --ica-method robustica \
     --n-robust-runs 30 \
     --tree robust_tedana_2025.json \
     --n-threads 8
   ```

### 2.3 SLURM Resources

| Resource | Value |
|----------|-------|
| CPUs | 8 per task |
| Memory | 48 GB per task |
| Time limit | 60 hours |
| Max concurrent | 20 (via `%20`) |

---

## Step 3: Monitor & Resume

### 3.1 Monitor Running Jobs

```bash
# Job queue
squeue -u $USER -n tedana_me

# Live watch
watch -n 30 'squeue -u $USER -n tedana_me'

# Completion count
python plan_tedana_runs.py --status
```

### 3.2 Check Logs

```bash
# Stdout for a specific array task
cat logs_outs_errors/tedana/tedana_<JOBID>_<TASKID>.out

# Errors
cat logs_outs_errors/tedana/tedana_<JOBID>_<TASKID>.err

# Find failed tasks
grep -l "FAILED" logs_outs_errors/tedana/tedana_*.out
```

### 3.3 Resume After Failures

Simply resubmit — completed runs are skipped automatically:

```bash
bash submit_tedana_array.sh
```

The plan is regenerated each time. Only runs without `desc-denoised_bold.nii.gz` will actually execute tedana; the rest exit immediately.

### 3.4 Rerun a Specific Subject/Run

To force a rerun, delete the output directory first:

```bash
# Delete one run's output
rm -rf $TIGER_ROOT/data/bids_mppca_denoised/derivatives/tedana/sub-C01/ses-S01/sub-C01_ses-S01_task-SkewedGambling_run-01

# Resubmit just that run
bash submit_tedana_array.sh --subject sub-C01 --task SkewedGambling --run 01
```

---

## Troubleshooting

### Issue: Job Times Out (60h limit)

**Symptom:** Job killed, no `desc-denoised_bold.nii.gz` produced.

**Solution:** Resubmit — incomplete directories are automatically cleaned. If a specific run consistently times out, check its volume count and consider increasing `--time` in `run_tedana_task.sh`.

### Issue: Missing Echo Files

**Symptom:** `ERROR: Missing file` in `.out` log.

**Cause:** fMRIPrep did not produce all 3 echo outputs for that run. Check fMRIPrep logs/HTML report for that subject.

### Issue: Missing Brain Mask

**Symptom:** `ERROR: Missing file: *_desc-brain_mask.nii.gz`

**Cause:** fMRIPrep did not produce a brain mask for that run. This typically indicates an fMRIPrep failure — check the fMRIPrep HTML report.

### Issue: Tedana Convergence Failure

**Symptom:** Non-zero exit code, error in `.err` log mentioning ICA convergence.

**Solution:** Check the `.err` log. RobustICA with 30 runs is generally stable. If persistent, check data quality (high motion, low tSNR). May need to exclude that run.

### Issue: Conda Environment Not Found

**Symptom:** `CondaError` in `.err` log.

**Solution:** Verify the conda init path in `run_tedana_task.sh`:
```bash
source $CONDA_ROOT/etc/profile.d/conda.sh
```

### Issue: PLAN_TSV Not Set

**Symptom:** `ERROR: PLAN_TSV not set`

**Cause:** `run_tedana_task.sh` was launched directly instead of via `submit_tedana_array.sh`.

**Solution:** Always use `bash submit_tedana_array.sh` — it passes `PLAN_TSV` via `--export`.

---

## File Inventory

### Scripts

| File | Purpose |
|------|---------|
| `plan_tedana_runs.py` | Scan fmriprep_me, generate run plan TSV |
| `submit_tedana_array.sh` | Entry point: plan + sbatch |
| `run_tedana_task.sh` | SLURM job: one tedana run per array task |
| `robust_tedana_2025.json` | Custom component decision tree |

### Generated Files

| File | Location | Description |
|------|----------|-------------|
| `tedana_run_plan.tsv` | `code/03_preprocessing/` | Run plan (auto-generated, do not edit) |
| `tedana_*.out` | `logs_outs_errors/tedana/` | SLURM stdout per array task |
| `tedana_*.err` | `logs_outs_errors/tedana/` | SLURM stderr per array task |

### Output Files (per run)

| File | Description |
|------|-------------|
| `desc-denoised_bold.nii.gz` | ME-ICA denoised BOLD (primary output, completion flag) |
| `desc-optcomDenoised_bold.nii.gz` | Optimally combined + denoised |
| `desc-optcom_bold.nii.gz` | Optimally combined (no ICA denoising) |
| `desc-tedana_metrics.tsv` | Component classification metrics |
| `tedana_report.html` | Interactive QC report |
| `desc-ICA_mixing.tsv` | ICA mixing matrix |
| `desc-ICA_stat-z_components.nii.gz` | Component spatial maps |

---

## Complete Workflow Summary

```bash
# ============================================================================
# STEP 1: PLAN
# ============================================================================
conda activate crnlenv
cd $TIGER_ROOT/code/03_preprocessing

# Inspect what will be processed
python plan_tedana_runs.py --status

# ============================================================================
# STEP 2: SUBMIT
# ============================================================================

# All subjects, all tasks
bash submit_tedana_array.sh

# Or targeted
bash submit_tedana_array.sh --subject sub-C01 --task SkewedGambling

# ============================================================================
# STEP 3: MONITOR
# ============================================================================

squeue -u $USER -n tedana_me
python plan_tedana_runs.py --status

# ============================================================================
# STEP 4: RESUME (if needed)
# ============================================================================

# Same command — done runs are skipped
bash submit_tedana_array.sh

# ============================================================================
# STEP 5: VERIFY
# ============================================================================

python plan_tedana_runs.py --status
# Expected: all runs completed
```

---

## Expected Timeline

| Phase | Duration | Notes |
|-------|----------|-------|
| Plan | < 1 min | Scanning fmriprep_me directory |
| Tedana (per run) | 2–10 hours | Depends on volume count; robustICA is the bottleneck |
| Total (20 concurrent) | ~1–3 days | ~288 runs across 48 subjects × 6 runs |

---

## References

- **tedana:** DuPre E, et al. (2021). TE-dependent analysis of multi-echo fMRI with tedana. *Journal of Open Source Software*, 6(66), 3669.
- **RobustICA:** Anglada-Tort M, et al. (2025). Robust-tedana: An automated denoising pipeline for multi-echo fMRI data.
- **Decision tree:** Custom `robust_tedana_2025.json` based on the robust-tedana framework.

---

*Last updated: 01/04/2026*
