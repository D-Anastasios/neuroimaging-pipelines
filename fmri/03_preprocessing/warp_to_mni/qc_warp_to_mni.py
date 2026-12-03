#!/usr/bin/env python3
"""
qc_warp_to_mni.py — Quality control for warped tedana outputs in MNI space.

Checks:
  1. Voxel dimensions match reference grid (2.5mm for boldref, 2mm for 2mm)
  2. Volume count preserved (dim4 input == dim4 output)
  3. Non-zero voxel coverage within MNI brain mask (flags empty/failed warps)
  4. Spatial overlap with MNI brain mask (Dice coefficient)
  5. Signal intensity sanity (mean/std within brain mask, flag outliers)
  6. File size check (flag suspiciously small files)

Outputs:
  - TSV with one row per output file (warp_to_mni_qc.tsv)
  - Excel sheet added to preprocessing_tracker.xlsx
  - Flagged files sheet for quick review

Usage:
    python qc_warp_to_mni.py                          # all subjects
    python qc_warp_to_mni.py --subject sub-C01        # one subject
    python qc_warp_to_mni.py --resolution boldref     # one resolution
    python qc_warp_to_mni.py --status                 # show summary only

Author: Anastasios Dadiotis
Date:   April 2026
"""

import argparse
import os
import re
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

# ============================================================================
# Project paths
# ============================================================================
PROJECT_ROOT = f"{TIGER_ROOT}"
DERIV_BASE = os.path.join(
    PROJECT_ROOT, "data", "bids_mppca_denoised", "derivatives"
)
TEDANA_ROOT = os.path.join(DERIV_BASE, "tedana")
FMRIPREP_ROOT = os.path.join(DERIV_BASE, "fmriprep_me")

TEMPLATE_2MM = os.path.join(
    PROJECT_ROOT, "data", "templates", "MNI152NLin2009cAsym",
    "tpl-MNI152NLin2009cAsym_res-02_desc-brain_T1w.nii.gz",
)

QC_DIR = os.path.join(PROJECT_ROOT, "QC", "warp_to_mni")
QC_TSV = os.path.join(QC_DIR, "warp_to_mni_qc.tsv")
TRACKER_XLSX = os.path.join(PROJECT_ROOT, "QC", "preprocessing_tracker.xlsx")

SESSION = "ses-S01"
SPACE = "MNI152NLin2009cAsym"

OUTPUT_NAMES = {
    "boldref": f"desc-denoised_space-{SPACE}_bold.nii.gz",
    "2mm": f"desc-denoised_space-{SPACE}_res-2_bold.nii.gz",
}

# Expected voxel sizes (with tolerance)
EXPECTED_PIXDIM = {
    "boldref": 2.5,
    "2mm": 2.0,
}
PIXDIM_TOL = 0.01  # mm

# Thresholds for flagging
MIN_COVERAGE_PCT = 50.0    # % of brain mask voxels that should be non-zero
MIN_DICE = 0.70            # minimum Dice overlap with brain mask
MIN_FILESIZE_MB = 50       # minimum output file size in MB
MEAN_ZSCORE_THRESH = 3.0   # flag if mean intensity z-score exceeds this


def parse_tedana_dirname(dirname):
    """Parse tedana dir name into (task, run)."""
    m = re.match(r"sub-\w+_ses-\w+_task-(\w+?)(?:_run-(\d+))?$", dirname)
    if not m:
        return None, None
    return m.group(1), m.group(2)


def get_brain_mask_path(sub, ses, task, run, resolution):
    """
    Get the appropriate brain mask for QC.
    For boldref: use fMRIPrep's MNI-space brain mask per run.
    For 2mm: use the 2mm template (threshold > 0 to make binary mask).
    """
    if resolution == "2mm":
        return TEMPLATE_2MM, True  # (path, is_template)

    func_dir = os.path.join(FMRIPREP_ROOT, sub, ses, "func")
    if run:
        candidates = [
            os.path.join(
                func_dir,
                f"{sub}_{ses}_task-{task}_run-{run}_space-{SPACE}_desc-brain_mask.nii.gz",
            ),
        ]
    else:
        candidates = [
            os.path.join(
                func_dir,
                f"{sub}_{ses}_task-{task}_space-{SPACE}_desc-brain_mask.nii.gz",
            ),
        ]
    for c in candidates:
        if os.path.isfile(c):
            return c, False
    return None, False


def compute_dice(mask_a, mask_b):
    """Compute Dice coefficient between two binary masks."""
    intersection = np.sum(mask_a & mask_b)
    total = np.sum(mask_a) + np.sum(mask_b)
    if total == 0:
        return 0.0
    return 2.0 * intersection / total


def qc_one_file(sub, ses, task, run, resolution, tedana_dir):
    """Run QC checks on one warped output. Returns a dict of metrics."""
    output_name = OUTPUT_NAMES[resolution]
    output_path = os.path.join(tedana_dir, output_name)
    input_path = os.path.join(tedana_dir, "desc-denoised_bold.nii.gz")

    row = {
        "subject": sub,
        "session": ses,
        "task": task,
        "run": run or "none",
        "resolution": resolution,
        "output_exists": "No",
        "input_exists": "No",
        "filesize_mb": np.nan,
        "dim1": np.nan, "dim2": np.nan, "dim3": np.nan, "dim4_output": np.nan,
        "dim4_input": np.nan, "dim4_match": "No",
        "pixdim_xyz": np.nan,
        "pixdim_expected": EXPECTED_PIXDIM[resolution],
        "pixdim_ok": "No",
        "coverage_pct": np.nan,
        "dice_brain_mask": np.nan,
        "mean_in_mask": np.nan,
        "std_in_mask": np.nan,
        "flag": "not_done",
    }

    # Check existence
    if not os.path.isfile(output_path):
        return row
    row["output_exists"] = "Yes"

    if os.path.isfile(input_path):
        row["input_exists"] = "Yes"

    # File size
    filesize_bytes = os.path.getsize(output_path)
    row["filesize_mb"] = round(filesize_bytes / (1024 * 1024), 1)

    # Load output
    try:
        out_img = nib.load(output_path)
    except Exception as e:
        row["flag"] = "error_loading"
        return row

    out_shape = out_img.shape
    out_header = out_img.header
    pixdims = out_header.get_zooms()

    row["dim1"] = out_shape[0]
    row["dim2"] = out_shape[1]
    row["dim3"] = out_shape[2]
    row["dim4_output"] = out_shape[3] if len(out_shape) > 3 else 1

    # Pixdim check
    row["pixdim_xyz"] = round(pixdims[0], 3)
    expected = EXPECTED_PIXDIM[resolution]
    if all(abs(pixdims[i] - expected) < PIXDIM_TOL for i in range(3)):
        row["pixdim_ok"] = "Yes"

    # Volume count check
    if row["input_exists"] == "Yes":
        try:
            in_img = nib.load(input_path)
            in_shape = in_img.shape
            row["dim4_input"] = in_shape[3] if len(in_shape) > 3 else 1
            if row["dim4_output"] == row["dim4_input"]:
                row["dim4_match"] = "Yes"
        except Exception:
            pass

    # Brain mask & coverage
    mask_path, is_template = get_brain_mask_path(sub, ses, task, run, resolution)

    if mask_path and os.path.isfile(mask_path):
        try:
            mask_img = nib.load(mask_path)
            mask_data = mask_img.get_fdata()

            # For template, binarize (intensity > 0)
            if is_template:
                brain_mask = mask_data > 0
            else:
                brain_mask = mask_data > 0.5

            # Load output data — use mean across time for 4D
            out_data = out_img.get_fdata()
            if len(out_data.shape) == 4:
                mean_vol = np.mean(out_data, axis=3)
            else:
                mean_vol = out_data

            # Resample check: mask and output must have same shape
            if brain_mask.shape == mean_vol.shape[:3]:
                # Coverage: % of brain mask voxels where output > 0
                out_in_mask = mean_vol[brain_mask] 
                nonzero_in_mask = np.sum(np.abs(out_in_mask) > 0)
                total_mask_voxels = np.sum(brain_mask)

                if total_mask_voxels > 0:
                    row["coverage_pct"] = round(
                        100.0 * nonzero_in_mask / total_mask_voxels, 1
                    )

                # Dice: binarize output (mean > 0) vs brain mask
                out_binary = mean_vol > 0
                row["dice_brain_mask"] = round(
                    compute_dice(out_binary, brain_mask), 4
                )

                # Signal stats within mask
                if nonzero_in_mask > 0:
                    vals = out_in_mask[np.abs(out_in_mask) > 0]
                    row["mean_in_mask"] = round(float(np.mean(vals)), 2)
                    row["std_in_mask"] = round(float(np.std(vals)), 2)
            else:
                # Shape mismatch — can't compute mask-based metrics
                # This is expected for 2mm resolution with boldref mask
                pass

        except Exception as e:
            print(f"  WARNING: mask QC failed for {sub} {task} {resolution}: {e}")

    # Determine flag
    row["flag"] = determine_flag(row)

    return row


def determine_flag(row):
    """Assign a flag based on QC metrics."""
    if row["output_exists"] != "Yes":
        return "not_done"

    problems = []

    # File size
    if row["filesize_mb"] < MIN_FILESIZE_MB:
        problems.append("small_file")

    # Pixdim
    if row["pixdim_ok"] != "Yes":
        problems.append("wrong_pixdim")

    # Volume count
    if row["dim4_match"] != "Yes" and row["input_exists"] == "Yes":
        problems.append("vol_mismatch")

    # Coverage
    if not np.isnan(row["coverage_pct"]) and row["coverage_pct"] < MIN_COVERAGE_PCT:
        problems.append("low_coverage")

    # Dice
    if not np.isnan(row["dice_brain_mask"]) and row["dice_brain_mask"] < MIN_DICE:
        problems.append("low_dice")

    if problems:
        return "check:" + ",".join(problems)

    return "ok"


def discover_warped_outputs(subject=None, resolution=None):
    """Find all tedana dirs and check for warped outputs."""
    entries = []

    if subject:
        sub_dirs = [os.path.join(TEDANA_ROOT, subject)]
    else:
        sub_dirs = sorted(
            str(p) for p in Path(TEDANA_ROOT).iterdir()
            if p.is_dir() and p.name.startswith("sub-")
        )

    resolutions = [resolution] if resolution else ["boldref", "2mm"]

    for sub_dir in sub_dirs:
        sub = os.path.basename(sub_dir)
        ses_dir = os.path.join(sub_dir, SESSION)
        if not os.path.isdir(ses_dir):
            continue

        for entry in sorted(os.listdir(ses_dir)):
            entry_path = os.path.join(ses_dir, entry)
            if not os.path.isdir(entry_path):
                continue

            task, run = parse_tedana_dirname(entry)
            if task is None:
                continue

            # Only process dirs where tedana completed
            if not os.path.isfile(os.path.join(entry_path, "desc-denoised_bold.nii.gz")):
                continue

            for res in resolutions:
                entries.append({
                    "sub": sub, "ses": SESSION, "task": task,
                    "run": run, "resolution": res,
                    "tedana_dir": entry_path,
                })

    return entries


def run_qc(subject=None, resolution=None):
    """Run QC on all warped outputs."""
    entries = discover_warped_outputs(subject, resolution)

    if not entries:
        print("No entries found.", file=sys.stderr)
        sys.exit(1)

    print(f"Running QC on {len(entries)} outputs...")
    rows = []

    for i, e in enumerate(entries):
        label = f"{e['sub']} {e['task']} run-{e['run'] or 'none'} [{e['resolution']}]"
        print(f"  [{i+1}/{len(entries)}] {label}", end="")

        row = qc_one_file(
            e["sub"], e["ses"], e["task"], e["run"],
            e["resolution"], e["tedana_dir"],
        )
        rows.append(row)
        print(f"  → {row['flag']}")

    df = pd.DataFrame(rows)

    # Save TSV
    os.makedirs(QC_DIR, exist_ok=True)
    df.to_csv(QC_TSV, sep="\t", index=False)
    print(f"\nQC TSV saved: {QC_TSV}")

    # Compute z-scores for mean intensity (flag outliers)
    for res in df["resolution"].unique():
        mask = (df["resolution"] == res) & (df["mean_in_mask"].notna())
        if mask.sum() > 2:
            vals = df.loc[mask, "mean_in_mask"]
            z = (vals - vals.mean()) / vals.std()
            outliers = z.abs() > MEAN_ZSCORE_THRESH
            if outliers.any():
                idxs = df.loc[mask][outliers].index
                for idx in idxs:
                    current = df.at[idx, "flag"]
                    if current == "ok":
                        df.at[idx, "flag"] = "check:intensity_outlier"
                    elif not current.startswith("not_done"):
                        df.at[idx, "flag"] += ",intensity_outlier"

    # Update TSV with z-score flags
    df.to_csv(QC_TSV, sep="\t", index=False)

    # Save to Excel tracker
    save_to_excel(df)

    # Print summary
    print_summary(df)

    return df


def save_to_excel(df):
    """Add/update sheets in preprocessing_tracker.xlsx."""
    try:
        from openpyxl import load_workbook

        if os.path.isfile(TRACKER_XLSX):
            book = load_workbook(TRACKER_XLSX)
        else:
            book = None

        with pd.ExcelWriter(
            TRACKER_XLSX,
            engine="openpyxl",
            mode="a" if book else "w",
            if_sheet_exists="replace",
        ) as writer:

            # Full QC sheet
            df.to_excel(writer, sheet_name="warp_to_mni_qc", index=False)

            # Flagged only
            flagged = df[~df["flag"].isin(["ok", "not_done"])].copy()
            if not flagged.empty:
                flagged.to_excel(
                    writer, sheet_name="warp_to_mni_flagged", index=False
                )
            else:
                # Write empty sheet with header
                pd.DataFrame(columns=df.columns).to_excel(
                    writer, sheet_name="warp_to_mni_flagged", index=False
                )

        print(f"Excel tracker updated: {TRACKER_XLSX}")
        print(f"  Sheets: warp_to_mni_qc, warp_to_mni_flagged")

    except Exception as e:
        print(f"WARNING: Could not update Excel tracker: {e}")
        print(f"  QC data is still available in: {QC_TSV}")


def print_summary(df):
    """Print QC summary."""
    total = len(df)
    ok = (df["flag"] == "ok").sum()
    not_done = (df["flag"] == "not_done").sum()
    flagged = total - ok - not_done

    print(f"\n{'='*60}")
    print(f"QC Summary: {total} outputs")
    print(f"  OK:       {ok}/{total}")
    print(f"  Flagged:  {flagged}/{total}")
    print(f"  Not done: {not_done}/{total}")

    if flagged > 0:
        print(f"\nFlagged entries:")
        flag_df = df[~df["flag"].isin(["ok", "not_done"])]
        for _, r in flag_df.iterrows():
            print(
                f"  {r['subject']} {r['task']} run-{r['run']} "
                f"[{r['resolution']}]: {r['flag']}"
            )

    # Per-resolution summary
    print(f"\nPer resolution:")
    for res in ["boldref", "2mm"]:
        sub = df[df["resolution"] == res]
        if sub.empty:
            continue
        n_ok = (sub["flag"] == "ok").sum()
        n_tot = len(sub)
        coverage_med = sub["coverage_pct"].median()
        dice_med = sub["dice_brain_mask"].median()
        print(
            f"  {res}: {n_ok}/{n_tot} ok | "
            f"median coverage={coverage_med:.1f}% | "
            f"median Dice={dice_med:.4f}"
        )

    print(f"{'='*60}")


def show_status(subject=None, resolution=None):
    """Quick status check from existing QC TSV."""
    if os.path.isfile(QC_TSV):
        df = pd.read_csv(QC_TSV, sep="\t")
        if subject:
            df = df[df["subject"] == subject]
        if resolution:
            df = df[df["resolution"] == resolution]
        print_summary(df)
    else:
        print(f"No QC data found. Run: python qc_warp_to_mni.py")


def main():
    parser = argparse.ArgumentParser(
        description="QC for warped tedana outputs in MNI space."
    )
    parser.add_argument("--subject", help="Filter by subject (e.g., sub-C01)")
    parser.add_argument(
        "--resolution", choices=["boldref", "2mm"],
        help="Filter by resolution",
    )
    parser.add_argument(
        "--status", action="store_true",
        help="Show summary from existing QC data",
    )
    args = parser.parse_args()

    if args.status:
        show_status(args.subject, args.resolution)
        return

    run_qc(args.subject, args.resolution)


if __name__ == "__main__":
    main()