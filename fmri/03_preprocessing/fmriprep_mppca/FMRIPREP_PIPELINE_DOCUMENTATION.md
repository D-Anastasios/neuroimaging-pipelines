# fMRIPrep Pipeline on MPPCA-Denoised Data

**Author:** Anastasios Dadiotis  
**Date:** 30/03/2026  
**Project:** Tiger  

---

## Prerequisites

- MPPCA denoising completed (`bids_mppca_denoised/` contains denoised BOLD `.nii.gz`)
- Conda environment `crnlenv` with: nibabel, numpy, pandas
- MRtrix3, Singularity, SLURM
- fMRIPrep image: `$SIF_DIR/fmriprep_23.2.1.sif`
- FreeSurfer license at `bids/derivatives/freesurfer-7.1.1/license.txt`

---

## Quick Start

```bash
conda activate crnlenv
cd $TIGER_ROOT/code/03_preprocessing/fmriprep_mppca

# Step 0: Copy anat, fmap, JSONs, top-level BIDS files
bash step0_copy_bids_nonbold.sh

# Step 1: Patch fieldmap IntendedFor fields
python step1_add_IntendedFor.py

# Step 2: Trim echoes to match shortest TR count
python step2_trim_echoes.py            # or --dry-run first

# Step 3: Submit fMRIPrep jobs
bash step3_submit_fmriprep_all.sh
```

---

## Step Details

### Step 0: Copy Non-BOLD Files

Copies from `bids/` → `bids_mppca_denoised/`:
- `sub-*/ses-S01/anat/` (T1w + JSON)
- `sub-*/ses-S01/fmap/` (fieldmaps + JSON)
- `sub-*/ses-S01/func/*_bold.json` (sidecars only)
- Top-level: `dataset_description.json`, `participants.tsv`, etc.
- `derivatives/freesurfer-7.1.1/license.txt`

Skips files that already exist (safe to re-run).

```bash
bash step0_copy_bids_nonbold.sh              # all subjects
bash step0_copy_bids_nonbold.sh sub-C01      # single subject
```

### Step 1: Add IntendedFor to Fieldmaps

Patches fieldmap JSON sidecars so fMRIPrep applies fieldmap-based SDC.

```bash
python step1_add_IntendedFor.py                        # all subjects
python step1_add_IntendedFor.py --subject sub-C01      # single subject
```

Handles both single-fieldmap (3 JSONs) and dual-fieldmap (>3 JSONs) cases.

### Step 2: Trim Echoes

Trims all 3 echoes to the shortest TR count per acquisition. Run `--dry-run` first to inspect.

```bash
python step2_trim_echoes.py --dry-run     # inspect only
python step2_trim_echoes.py               # apply trimming
```

### Step 3: Submit fMRIPrep

Submits one SLURM job per subject. Skips subjects already in `fmriprep_me/`.

```bash
bash step3_submit_fmriprep_all.sh              # all subjects
bash step3_submit_fmriprep_all.sh sub-C01      # single subject
```

**SLURM resources:** 16 CPUs, 100 GB RAM, `--low-mem` flag.  
**Expected runtime:** ~8-12 hours per subject (includes FreeSurfer).

---

## Monitoring

```bash
# Job queue
squeue -u $USER

# Logs
tail -f _slurm_logs/fmriprep_*.out

# Results tracker
cat fmriprep_results.tsv
```

---

## File Inventory

| Script | Purpose |
|--------|---------|
| `step0_copy_bids_nonbold.sh` | Copy anat, fmap, JSONs to denoised BIDS dir |
| `step1_add_IntendedFor.py` | Patch fieldmap IntendedFor for SDC |
| `step2_trim_echoes.py` | Trim echoes to shortest TR count |
| `step3_submit_fmriprep_all.sh` | Loop + sbatch all subjects |
| `step3_fmriprep_tedana.sh` | SLURM fMRIPrep job script |
| `PIPELINE_DOCUMENTATION.md` | This file |

---

## Troubleshooting

| Issue | Solution |
|-------|----------|
| Exit code 137 | Increase `--mem` in step3_fmriprep_tedana.sh |
| Permission denied on fmap | step1 handles this automatically |
| Missing BOLD JSON sidecars | Re-run step0 |
| Echo TR mismatch error | Check step2 output, inspect manually |
| Subject already processed | Delete from `fmriprep_me/` to re-run |

### Input: BIDS Directory (after step 0–2)
```
$TIGER_ROOT/data/bids_mppca_denoised/
├── dataset_description.json                      ← copied from bids/
├── participants.tsv                              ← copied from bids/
├── participants.json                             ← copied from bids/
├── README                                        ← copied from bids/
├── .bidsignore                                   ← copied from bids/
│
├── sub-C01/
│   └── ses-S01/
│       ├── anat/                                 ← copied from bids/
│       │   ├── sub-C01_ses-S01_T1w.nii.gz
│       │   └── sub-C01_ses-S01_T1w.json
│       │
│       ├── fmap/                                 ← copied from bids/, JSONs patched by step1
│       │   │
│       │   │  # Pattern A: 6 files (two fieldmaps, most subjects)
│       │   │  #   acq-allOtherTasks → BigBuckBunny, Hariri, PartlyCloudy
│       │   │  #   acq-gamblingTask  → SkewedGambling runs
│       │   ├── sub-C04_ses-S01_acq-allOtherTasks_magnitude1.{json,nii.gz}
│       │   ├── sub-C04_ses-S01_acq-allOtherTasks_magnitude2.{json,nii.gz}
│       │   ├── sub-C04_ses-S01_acq-allOtherTasks_phasediff.{json,nii.gz}
│       │   ├── sub-C04_ses-S01_acq-gamblingTask_magnitude1.{json,nii.gz}
│       │   ├── sub-C04_ses-S01_acq-gamblingTask_magnitude2.{json,nii.gz}
│       │   └── sub-C04_ses-S01_acq-gamblingTask_phasediff.{json,nii.gz}
│       │   │
│       │   │  # Pattern B: 6 files (C01, C02 — different naming)
│       │   │  #   acq-allTasks → non-gambling
│       │   │  #   plain (no acq-) → gambling
│       │   ├── sub-C01_ses-S01_acq-allTasks_{magnitude1,magnitude2,phasediff}.{json,nii.gz}
│       │   └── sub-C01_ses-S01_{magnitude1,magnitude2,phasediff}.{json,nii.gz}
│       │   │
│       │   │  # Pattern C: 3 files (single fieldmap, e.g. sub-G14)
│       │   │  #   no acq- label → all tasks
│       │   └── sub-G14_ses-S01_{magnitude1,magnitude2,phasediff}.{json,nii.gz}
│       │
│       └── func/
│           │  # Denoised BOLD from MPPCA pipeline
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-1_bold.nii.gz
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-1_bold.json     ← copied from bids/
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-2_bold.nii.gz
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-2_bold.json
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-3_bold.nii.gz
│           ├── sub-C01_ses-S01_task-BigBuckBunny_echo-3_bold.json
│           ├── ... (Hariri, PartlyCloudy: same pattern)
│           ├── sub-C01_ses-S01_task-SkewedGambling_run-01_echo-1_bold.nii.gz
│           ├── sub-C01_ses-S01_task-SkewedGambling_run-01_echo-1_bold.json
│           └── ... (run-01 to run-03, echo-1 to echo-3)
│
├── sub-C02/
│   └── ... (same structure)
├── ... (48 subjects total, sub-G22 excluded)
│
└── derivatives/
    ├── freesurfer-7.1.1/
    │   ├── license.txt                           ← copied from bids/derivatives/
    │   └── subjects/                             ← populated by fMRIPrep
    │       ├── fsaverage/
    │       ├── sub-C01/
    │       └── ...
    │
    └── fmriprep_me/                              ← fMRIPrep outputs
        ├── dataset_description.json              ← auto-generated by fMRIPrep
        ├── sub-C01.html                          ← visual QC report
        ├── sub-C01/
        │   ├── anat/
        │   │   ├── sub-C01_desc-preproc_T1w.nii.gz
        │   │   ├── sub-C01_desc-brain_mask.nii.gz
        │   │   ├── sub-C01_space-MNI152NLin2009cAsym_desc-preproc_T1w.nii.gz
        │   │   ├── sub-C01_space-MNI152NLin2009cAsym_desc-brain_mask.nii.gz
        │   │   └── ...
        │   ├── ses-S01/
        │   │   └── func/
        │   │       ├── sub-C01_ses-S01_task-BigBuckBunny_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz
        │   │       ├── sub-C01_ses-S01_task-BigBuckBunny_desc-confounds_timeseries.tsv
        │   │       ├── sub-C01_ses-S01_task-BigBuckBunny_space-MNI152NLin2009cAsym_desc-brain_mask.nii.gz
        │   │       ├── ... (per task/run)
        │   │       └── sub-C01_ses-S01_task-SkewedGambling_run-01_desc-confounds_timeseries.tsv
        │   └── figures/
        │       └── ... (SVG/PNG figures for HTML report)
        └── ...
```