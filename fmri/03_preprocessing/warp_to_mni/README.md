# Warp Tedana Outputs to MNI Space

Warps tedana denoised BOLD data (`desc-denoised_bold.nii.gz`) into MNI152NLin2009cAsym space using the transforms produced by fMRIPrep. Each run is warped at two resolutions. The pipeline is split into three steps: **plan → submit → QC**.

---

## Pipeline overview

```
plan_warp_to_mni.py        →   warp_run_plan.tsv
        ↓
submit_warp_array.sh       →   SLURM array (one job per row)
        ↓
run_warp_task.sh           →   antsApplyTransforms (via fMRIPrep Singularity)
        ↓
qc_warp_to_mni.py          →   warp_to_mni_qc.tsv + preprocessing_tracker.xlsx
```

---

## Output resolutions

| Resolution | Reference image | Output filename |
|---|---|---|
| `boldref` | fMRIPrep MNI boldref (~2.5 mm, per run) | `desc-denoised_space-MNI152NLin2009cAsym_bold.nii.gz` |
| `2mm` | `tpl-MNI152NLin2009cAsym_res-02_desc-brain_T1w.nii.gz` | `desc-denoised_space-MNI152NLin2009cAsym_res-2_bold.nii.gz` |

Both outputs land **inside the tedana run directory** alongside the source `desc-denoised_bold.nii.gz`.

---

## Algorithm & Transformations

### Tool: ANTs `antsApplyTransforms`

Warping is performed with ANTs `antsApplyTransforms` (version bundled in `fmriprep_23.2.1.sif`). The full call issued per task is:

```bash
antsApplyTransforms \
    -e 3 \
    -d 3 \
    -i  desc-denoised_bold.nii.gz \
    -r  <reference> \
    -o  <output> \
    -n  LanczosWindowedSinc \
    -t  <T1w_to_MNI.h5> \
    -t  <BOLD_to_T1w.txt>
```

| Flag | Value | Meaning |
|---|---|---|
| `-e 3` | time series | treat input as 4D — each volume is resampled independently using a single spatial transform |
| `-d 3` | 3 | output image dimensionality (3D per volume) |
| `-n LanczosWindowedSinc` | — | interpolation kernel; high-quality, minimises ringing artefacts compared to linear or nearest-neighbour |
| `-t <T1w→MNI>` | composite `.h5` | first transform in the ANTs list (applied second — see ordering note below) |
| `-t <BOLD→T1w>` | affine `.txt` | second transform in the ANTs list (applied first — see ordering note below) |

> **Transform ordering in ANTs.** `antsApplyTransforms` lists transforms from output (reference) space back to input space, i.e. in the reverse direction of the spatial mapping. The last `-t` listed is applied first to the input coordinates. The effective chain is therefore:
>
> ```
> BOLD native space  →  [BOLD→T1w affine]  →  T1w space  →  [T1w→MNI nonlinear]  →  MNI space
> ```

### Transform 1 — BOLD → T1w (affine coregistration)

- **File:** `{sub}_{ses}_task-{task}[_run-{run}]_from-boldref_to-T1w_mode-image_desc-coreg_xfm.txt`
- **Type:** ANTs affine matrix (12 DOF)
- **Estimated by:** fMRIPrep, using the BOLD reference volume (median or first volume of the run) coregistered to the subject's T1w anatomical image
- **Per run:** yes — each run has its own coregistration transform

### Transform 2 — T1w → MNI (nonlinear SyN warp)

- **File:** `{sub}_{ses}_from-T1w_to-MNI152NLin2009cAsym_mode-image_xfm.h5`
- **Type:** ANTs composite transform (affine + SyN displacement field), stored as a single `.h5`
- **Target space:** MNI152NLin2009cAsym (ICBM 2009c nonlinear asymmetric)
- **Estimated by:** fMRIPrep's anatomical workflow using ANTs SyN registration of the subject's T1w to the MNI template
- **Per subject:** yes — one transform per subject/session, shared across all tasks and runs

### Interpolation: Lanczos Windowed Sinc

The Lanczos kernel is a windowed approximation of the ideal sinc interpolator. It produces sharper results than trilinear interpolation with fewer ringing artefacts than unwindowed sinc, making it the recommended choice for functional data that will be used in group-level analyses.

---

## Scripts

### `plan_warp_to_mni.py`

Scans `derivatives/tedana/` for completed runs (presence of `desc-denoised_bold.nii.gz`), resolves all required input paths, and writes `warp_run_plan.tsv`. Rows where transforms or reference images are missing are skipped with a warning. Already-completed outputs are excluded from the plan.

```bash
python plan_warp_to_mni.py                                           # all subjects & resolutions
python plan_warp_to_mni.py --subject sub-C01                         # one subject
python plan_warp_to_mni.py --subject sub-C01 --task SkewedGambling   # one subject + task
python plan_warp_to_mni.py --subject sub-C01 --task SkewedGambling --run 01
python plan_warp_to_mni.py --resolution boldref                      # only boldref rows
python plan_warp_to_mni.py --resolution 2mm                          # only 2mm rows
python plan_warp_to_mni.py --status                                  # check completion (no write)
```

Output: `warp_run_plan.tsv` (columns: `task_id`, `sub`, `ses`, `task`, `run`, `resolution`, `tedana_dir`, `reference`, `bold2t1w`, `t1w2mni`).

---

### `submit_warp_array.sh`

Calls `plan_warp_to_mni.py` then submits a SLURM array job. Accepts the same filter arguments and passes them through to the planner.

```bash
bash submit_warp_array.sh                                             # all
bash submit_warp_array.sh --subject sub-C01 --task SkewedGambling
bash submit_warp_array.sh --resolution 2mm
bash submit_warp_array.sh --status                                    # plan + status only, no submit
```

SLURM settings (set in `run_warp_task.sh`): 8 CPUs, 16 GB RAM, 4 h walltime. Array throttle: 40 concurrent jobs.

---

### `run_warp_task.sh`

SLURM array worker. Reads its row from `warp_run_plan.tsv` via `SLURM_ARRAY_TASK_ID`, validates all input files, then runs `antsApplyTransforms -e 3` (4D mode) with Lanczos windowed sinc interpolation inside the fMRIPrep Singularity image.

- Skips if output already exists.
- Cleans up an incomplete output from a previous crash before starting.
- Not intended to be run directly; always call via `submit_warp_array.sh`.

Singularity image: `$SIF_DIR/fmriprep_23.2.1.sif`

---

### `qc_warp_to_mni.py`

Runs six QC checks on every warped output and writes results to `$PROJECT_ROOT/QC/warp_to_mni/warp_to_mni_qc.tsv` and to sheets `warp_to_mni_qc` / `warp_to_mni_flagged` in `preprocessing_tracker.xlsx`.

| Check | Threshold |
|---|---|
| Voxel size matches expected resolution | ±0.01 mm |
| Volume count preserved (dim4 input == output) | exact |
| Non-zero voxel coverage within brain mask | ≥ 50 % |
| Dice overlap with brain mask | ≥ 0.70 |
| Mean signal intensity z-score | ≤ 3.0 |
| Output file size | ≥ 50 MB |

Flag values: `ok`, `not_done`, `check:<reason>[,<reason>...]` where reasons include `small_file`, `wrong_pixdim`, `vol_mismatch`, `low_coverage`, `low_dice`, `intensity_outlier`.

```bash
python qc_warp_to_mni.py                       # all subjects
python qc_warp_to_mni.py --subject sub-C01
python qc_warp_to_mni.py --resolution boldref
python qc_warp_to_mni.py --status              # summary from existing QC TSV
```

---

## Typical workflow

```bash
# 1. Check what still needs to be done
bash submit_warp_array.sh --status

# 2. Submit all pending jobs
bash submit_warp_array.sh

# 3. After jobs complete, run QC
python qc_warp_to_mni.py

# 4. Review flagged runs
python qc_warp_to_mni.py --status
```

---

## Key paths

| Resource | Path |
|---|---|
| Tedana derivatives | `$PROJECT_ROOT/data/bids_mppca_denoised/derivatives/tedana/` |
| fMRIPrep derivatives | `$PROJECT_ROOT/data/bids_mppca_denoised/derivatives/fmriprep_me/` |
| 2mm MNI template | `$PROJECT_ROOT/data/templates/MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_res-02_desc-brain_T1w.nii.gz` |
| Run plan TSV | `warp_run_plan.tsv` (this directory) |
| SLURM logs | `logs_outs_errors/warp/warp_<jobid>_<taskid>.{out,err}` |
| QC output | `$PROJECT_ROOT/QC/warp_to_mni/warp_to_mni_qc.tsv` |
| QC tracker | `$PROJECT_ROOT/QC/preprocessing_tracker.xlsx` |
| Singularity image | `$SIF_DIR/fmriprep_23.2.1.sif` |
| Python env | `$CONDA_ROOT/envs/crnlenv/bin/python` |
