# MPPCA Denoising Pipeline Documentation

**Author:** Anastasios Dadiotis  
**Date:** 30/03/2026 
**Project:** Tiger  

---

## Table of Contents

1. [Overview](#overview)
2. [Pipeline Structure](#pipeline-structure)
3. [Data Organization](#data-organization)
4. [Step 1: Denoising Preparation](#step-1-denoising-preparation)
5. [Step 2: MPPCA Denoising Execution](#step-2-mppca-denoising-execution)
6. [Step 3: Quality Control](#step-3-quality-control)
7. [Troubleshooting](#troubleshooting)
8. [File Inventory](#file-inventory)

---

## Overview

This pipeline applies **MPPCA (Marchenko-Pastur PCA) denoising** from MRtrix3's `dwidenoise` tool to multi-echo functional MRI data. Although originally designed for diffusion imaging, MPPCA has been shown to effectively reduce thermal noise in multi-echo fMRI. Comes from the robust Tedana pipeline

### Key Features
- Processes all 3 echoes separately for all tasks
- Preserves original data (creates separate denoised directory)
- Parallel processing via SLURM array jobs
- Comprehensive quality control with tSNR metrics
- Excel-based tracking system
- Resumable at every step

### Dataset Characteristics
- **Subjects:** 49 (sub-C01 through sub-G31)
- **Tasks:** BigBuckBunny, Hariri, PartlyCloudy, SkewedGambling (runs 01-03)
- **Echoes:** 3 per acquisition
- **Total files:** 873 functional volumes

---

## Pipeline Structure

```
01_preparation/        # Initial setup and validation
02_denoising/          # MPPCA denoising execution
03_quality_control/    # tSNR-based QC
```

### Dependencies
- **Python 3.9+** with packages:
  - nibabel
  - numpy
  - pandas
  - matplotlib
  - tqdm
  - openpyxl
- **MRtrix3** (dwidenoise command)
- **SLURM** workload manager
- **Conda environment:** crnlenv

---

## Data Organization

### Input (Original Data)
```
$TIGER_ROOT/data/bids/
├── sub-C01/
│   └── ses-S01/
│       └── func/
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-1_bold.nii.gz
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-2_bold.nii.gz
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-3_bold.nii.gz
│           ├── sub-C01_ses-S01_task-SkewedGambling_run-01_echo-1_bold.nii.gz
│           └── ... (all tasks and echoes)
├── sub-C02/
└── ... (all subjects)
```

### Output (Denoised Data)
```
$TIGER_ROOT/data/bids_mppca_denoised/
├── sub-C01/
│   └── ses-S01/
│       └── func/
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-1_bold.nii.gz  # denoised
│           └── ... (same structure as input)
├── derivatives/
│   └── mppca_noise/
│       └── sub-C01/
│           └── ses-S01/
│               └── func/
│                   ├── sub-C01_ses-S01_task-BigBuckBunny_echo-1_bold_noise.nii.gz
│                   └── ... (noise maps for all files)
└── ... (all subjects)
```

### Quality Control
```
$TIGER_ROOT/QC/
├── preprocessing_tracker.xlsx          # Master Excel tracker
└── mppca_tsnr/
    ├── sub-C01/
    │   ├── task-BigBuckBunny_echo-1/
    │   │   ├── tsnr_hist.png
    │   │   ├── delta_hist.png
    │   │   ├── pre_slice.png
    │   │   ├── post_slice.png
    │   │   ├── delta_slice.png
    │   │   ├── delta_mosaic.png
    │   │   └── .qc_done.ok
    │   └── ... (all tasks/echoes)
    └── group_summary/
        ├── all_subjects_tsnr_hist.png
        ├── all_subjects_delta_hist.png
        ├── by_echo_tsnr.png
        └── summary_stats.txt
```

---

## Step 1: Denoising Preparation

### 1.1 Activate Environment

```bash
conda activate crnlenv
```

### 1.2 Navigate to Scripts Directory

```bash
cd $TIGER_ROOT/code/03_preprocessing/mppca_scripts
```

### 1.3 Create Denoising Manifest

The manifest is a TSV file that lists all files to be denoised with their input/output paths.

```bash
python denoise_functional.py --create-manifest
```

**What it does:**
- Scans `$TIGER_ROOT/data/bids/` for all functional files
- Identifies 873 files across all subjects/tasks/echoes
- Creates `denoise_manifest.tsv` with columns:
  - `task_id`: Unique identifier (1-873)
  - `subject`: Subject name (e.g., sub-C01)
  - `input_file`: Path to original file in bids/
  - `output_file`: Path to denoised file in bids_mppca_denoised/
  - `noise_file`: Path to noise map in derivatives/
  - `flag_file`: Path to completion flag (.denoised.ok)

**Output:**
```
Manifest created: $TIGER_ROOT/code/denoise_manifest.tsv
Total tasks: 873

Breakdown:
subject
sub-C01    18
sub-C02    18
...
```

---

## Step 2: MPPCA Denoising Execution

### 2.1 Submit SLURM Array Job

The denoising runs as a SLURM array job for parallel processing.

```bash
bash submit_denoise_array.sh
```

**What it does:**
1. Reads `denoise_manifest.tsv` to count total tasks
2. Dynamically sets array size: `--array=1-873%40`
3. Launches 40 parallel tasks at a time
4. Each task processes one file using `dwidenoise`

**SLURM Configuration:**
```bash
--job-name=mppca_denoise
--time=06:00:00              # 6 hours max per task
--mem=16G                    # 16GB RAM per task
--cpus-per-task=4            # 4 CPUs per task
--array=1-873%40             # 873 tasks, max 40 parallel
```

**Command executed per task:**
```bash
dwidenoise \
  /path/to/input.nii.gz \
  /path/to/output.nii.gz \
  -noise /path/to/noise.nii.gz \
  -force
```

### 2.2 Monitor Progress

**Check job queue:**
```bash
squeue -u $USER
```

**Check completion status:**
```bash
python denoise_functional.py --check-completion
```

**Output example:**
```
Completion Status:
  Completed: 450/873 (51.5%)
  Pending:   423/873
  Failed:    0/873
```

**View logs:**
```bash
# Individual task logs
ls $TIGER_ROOT/code/_denoise_logs/
tail $TIGER_ROOT/code/_denoise_logs/task_0001.log

# SLURM logs
tail $TIGER_ROOT/code/_denoise_logs/slurm_*_1.out
tail $TIGER_ROOT/code/_denoise_logs/slurm_*_1.err
```

### 2.3 Resume if Interrupted

The pipeline is fully resumable. If jobs time out or fail:

```bash
# Check what's still pending
python denoise_functional.py --check-completion

# Resubmit (only pending files will process)
bash submit_denoise_array.sh
```

**How resumability works:**
- Each completed file creates a `.denoised.ok` flag file
- Script checks for flag before processing
- Already-completed files are automatically skipped

### 2.4 Expected Runtime

**Per file:** ~3-5 minutes  
**Total with 40 parallel:** ~2-3 hours  
**Total sequential:** ~44-73 hours

---

## Step 3: Quality Control

Quality control assesses denoising effectiveness using temporal Signal-to-Noise Ratio (tSNR).

### 3.1 Run QC Analysis

**For all subjects:**
```bash
cd $TIGER_ROOT/code/03_preprocessing/mppca_scripts

# Run in background
nohup python mppca_tsnr_qc.py > mppca_qc.log 2>&1 &

# Monitor progress
tail -f mppca_qc.log
```

**For specific subjects only:**
```bash
python mppca_tsnr_qc.py --subjects sub-C01 sub-C02
```

**Check status without running:**
```bash
python mppca_tsnr_qc.py --status
```

**Force regenerate QC:**
```bash
python mppca_tsnr_qc.py --force
```

### 3.2 QC Metrics

#### Temporal SNR (tSNR)
```
tSNR = mean(signal) / std(signal) over time
```

Computed voxel-wise within a brain mask (intensity threshold at 20th percentile).

#### Delta tSNR
```
ΔtSNR% = 100 × (tSNR_post - tSNR_pre) / tSNR_pre
```

Expected: **ΔtSNR% ≥ 10%** indicates successful denoising.

#### Flagging Criteria

| Flag | Condition | Interpretation |
|------|-----------|----------------|
| `ok` | ΔtSNR% ≥ 10% | Denoising successful |
| `check` | ΔtSNR% < 10% | Needs manual review |
| `not_done` | Missing files or QC not run | Incomplete processing |

### 3.3 QC Outputs

#### Excel Tracker
**File:** `$TIGER_ROOT/QC/preprocessing_tracker.xlsx`

**Sheet 1: mppca_per_echo** (all 873 files)

| subject | task | run | echo | pre_exists | post_exists | qc_done | median_tsnr_pre | median_tsnr_post | delta_pct | flag |
|---------|------|-----|------|------------|-------------|---------|-----------------|------------------|-----------|------|
| sub-C01 | BigBuckBunny | | 1 | Yes | Yes | Yes | 45.2 | 52.1 | 15.3 | ok |
| sub-C01 | BigBuckBunny | | 2 | Yes | Yes | Yes | 38.5 | 41.0 | 6.5 | check |

**Sheet 2: flagged_files** (filtered to flag='check')

Contains only problematic files for quick review.

#### Per-File Plots

For each subject/task/run/echo:

1. **tsnr_hist.png** - Pre vs Post tSNR distributions
2. **delta_hist.png** - ΔtSNR distribution
3. **pre_slice.png** - Pre-denoising tSNR (mid-axial slice)
4. **post_slice.png** - Post-denoising tSNR
5. **delta_slice.png** - ΔtSNR (mid-axial slice)
6. **delta_mosaic.png** - ΔtSNR across all axial slices

#### Group-Level Summaries

**Location:** `$TIGER_ROOT/QC/mppca_tsnr/group_summary/`

1. **all_subjects_tsnr_hist.png**
   - Pooled tSNR distributions across all files
   - Pre vs Post comparison

2. **all_subjects_delta_hist.png**
   - Pooled ΔtSNR distribution
   - Shows overall improvement

3. **by_echo_tsnr.png**
   - Separate distributions for Echo 1, 2, and 3
   - Reveals echo-specific effects

4. **summary_stats.txt**
   - Percentiles, means, medians
   - Group-level improvement metrics

### 3.4 Interpreting Results

#### Good Denoising
- Median ΔtSNR% ≥ 10%
- tSNR histogram shifts right (higher values)
- ΔtSNR mosaic shows uniform positive change

#### Problematic Denoising
- ΔtSNR% < 10% or negative
- Spatial artifacts in ΔtSNR mosaic
- Check original data quality or processing logs

#### Next Steps for Flagged Files
1. Review plots in QC directory
2. Check denoising logs for errors
3. Inspect original data quality
4. Consider excluding from analysis if severe

---

## Troubleshooting

### Issue: Job Times Out

**Symptom:** Jobs exceed 6-hour time limit

**Solution:**
```bash
# Check current progress
python denoise_functional.py --check-completion

# Resubmit (only pending files process)
bash submit_denoise_array.sh
```

Completed files are never reprocessed due to flag system.

### Issue: Conda Environment Not Found

**Symptom:** `CondaError: Run 'conda init' before 'conda activate'`

**Solution:**
```bash
# In SLURM script, use full path
source $CONDA_ROOT/etc/profile.d/conda.sh
conda activate crnlenv
```

### Issue: Module Not Found (openpyxl, pandas, etc.)

**Symptom:** `ModuleNotFoundError: No module named 'openpyxl'`

**Solution:**
```bash
conda activate crnlenv
pip install openpyxl --break-system-packages
```

### Issue: "Vrai/Faux" Instead of "Yes/No" in Excel

**Symptom:** Boolean values show French locale

**Solution:** Already fixed in latest script version (converts to "Yes"/"No")

### Issue: Disk Space

**Symptom:** Out of space error

**Check usage:**
```bash
du -sh $TIGER_ROOT/data/bids_mppca_denoised/
```

**Estimate:**
- Original: ~100GB
- Denoised: ~100GB (same size)
- Noise maps: ~100GB (same size)
- **Total new data: ~200GB**

### Issue: Missing Files in Manifest

**Symptom:** Expected file count doesn't match

**Solution:**
```bash
# Regenerate manifest
python denoise_functional.py --create-manifest

# Check file discovery
ls $TIGER_ROOT/data/bids/sub-*/ses-S01/func/*_echo-*_bold.nii.gz | wc -l
```

---

## File Inventory

### Scripts

| File | Location | Purpose |
|------|----------|---------|
| `denoise_functional.py` | `code/03_preprocessing/mppca_scripts/` | Main denoising orchestration |
| `submit_denoise_array.sh` | `code/03_preprocessing/mppca_scripts/` | SLURM job submission |
| `mppca_tsnr_qc.py` | `code/03_preprocessing/mppca_scripts/` | Quality control analysis |
| `denoise_manifest.tsv` | `code/` | File list (auto-generated) |

### Data Files

| Type | Location | Size | Description |
|------|----------|------|-------------|
| Original | `data/bids/` | ~100GB | Untouched raw data |
| Denoised | `data/bids_mppca_denoised/` | ~100GB | Denoised functional images |
| Noise maps | `data/bids_mppca_denoised/derivatives/mppca_noise/` | ~100GB | Extracted noise |
| QC plots | `QC/mppca_tsnr/` | ~2GB | Per-file and group visualizations |
| Excel tracker | `QC/preprocessing_tracker.xlsx` | <1MB | Processing status |

### Log Files

| Type | Location | Purpose |
|------|----------|---------|
| Task logs | `code/_denoise_logs/task_XXXX.log` | Per-file dwidenoise output |
| SLURM stdout | `code/_denoise_logs/slurm_JOBID_TASKID.out` | Job execution logs |
| SLURM stderr | `code/_denoise_logs/slurm_JOBID_TASKID.err` | Job error logs |
| QC log | `code/03_preprocessing/mppca_scripts/mppca_qc.log` | QC execution log |

---

## Complete Workflow Summary

```bash
# ============================================================================
# STEP 1: PREPARATION
# ============================================================================
conda activate crnlenv
cd $TIGER_ROOT/code/03_preprocessing/mppca_scripts

# Create manifest (lists all 873 files)
python denoise_functional.py --create-manifest

# ============================================================================
# STEP 2: DENOISING
# ============================================================================

# Submit array job (40 parallel tasks)
bash submit_denoise_array.sh

# Monitor progress
squeue -u $USER
python denoise_functional.py --check-completion

# If jobs time out, just resubmit (only pending files process)
bash submit_denoise_array.sh

# ============================================================================
# STEP 3: QUALITY CONTROL
# ============================================================================

# Run QC analysis (generates plots and Excel tracker)
nohup python mppca_tsnr_qc.py > mppca_qc.log 2>&1 &

# Monitor QC progress
tail -f mppca_qc.log

# Check results
ls QC/mppca_tsnr/
open QC/preprocessing_tracker.xlsx

# ============================================================================
# STEP 4: REVIEW
# ============================================================================

# Identify flagged files
# Review plots for problematic scans
# Proceed with downstream analysis using bids_mppca_denoised/
```

---

## Expected Timeline

| Phase | Duration | Notes |
|-------|----------|-------|
| Preparation | 5 min | Manifest creation |
| Denoising | 2-3 hours | With 40 parallel tasks |
| Quality Control | 2-3 hours | Sequential processing |
| Review | 1-2 hours | Manual inspection of flagged files |
| **Total** | **5-8 hours** | Mostly automated |

---

## References

- **MRtrix3 dwidenoise:** Veraart J, et al. (2016). Diffusion MRI noise mapping using random matrix theory. *Magnetic Resonance in Medicine*, 76(5), 1582-1593.
- **MPPCA for fMRI:** Ades-Aron B, et al. (2018). Evaluation of the accuracy and precision of the diffusion parameter EStImation with Gibbs and NoisE removal pipeline. *NeuroImage*, 183, 532-543.

---

## Contact

**Questions or Issues:**
- Author: Anastasios Dadiotis
- Project: Tiger
- Date: 30/03/2026

---

*Last updated: 30/03/2026*

