#!/usr/bin/env python3
"""
@Author: Anastasios Dadiotis
 @Date created: 24/11/2025
 @Last modified: 15/02/2026

Pipelines:
  - original_fmriprep : fmriprep derivatives
  - tedana            : tedana combined BOLD
  - robust_tedana     : robust tedana (MPPCA + tedana)
  - mppca_optcom      : fMRIPrep-ME optimally combined MNI image of the
                        MPPCA-denoised data (GLM Option 1)      [19/11/2026]
  - vanilla           : vanilla fMRIPrep MNI image of the raw data
                        (GLM Option 2)                          [19/11/2026]

Output structure:
  $TIGER_ROOT/QC/final_bold_info/<pipeline>/<task>/
    final_bold_dimensions_<pipeline>_<task>.csv

This script extracts dimensionality information from 4D BOLD files
(e.g., preprocessed BOLD from fMRIPrep, denoised BOLD from
TEDANA) for QC purposes. It handles tasks with and without run labels.
It generates CSV files summarizing the dimensions and number of TRs
for each subject/session/task/run/pipeline combination.

Usage:
    python extract_bold_info.py                                  # all pipelines
    python extract_bold_info.py --pipelines mppca_optcom,vanilla # only these CSVs
"""

import argparse
import os
import nibabel as nib
import pandas as pd

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

DERIV_BASE = f"{TIGER_ROOT}/data/bids/derivatives"
DERIV_BASE_MPPCA = f"{TIGER_ROOT}/data/bids_mppca_denoised/derivatives"
QC_ROOT = f"{TIGER_ROOT}/QC/final_bold_info"

os.makedirs(QC_ROOT, exist_ok=True)

ap = argparse.ArgumentParser()
ap.add_argument("--pipelines", default=None,
                help="comma list of output pipeline folders to (re)write, e.g. "
                     "mppca_optcom,vanilla (default: all)")
_args = ap.parse_args()
ONLY = set(_args.pipelines.split(",")) if _args.pipelines else None

# fMRIPrep MNI outputs read as-is: (internal code, derivatives folder)
FMRIPREP_PIPELINES = [
    ("mppca_optcom", os.path.join(DERIV_BASE_MPPCA, "fmriprep_me")),
    ("vanilla", os.path.join(DERIV_BASE, "fmriprep_vanilla")),
]


def read_bold_info(path, subject, session, task, run, pipeline):
    """Load a 4D BOLD file and return QC info as a dict."""
    img = nib.load(path)
    shape = img.shape  # (X, Y, Z, T)

    if len(shape) != 4:
        print(f"WARNING: {path} is not 4D, skipping.")
        return None

    x, y, z, t = shape
    total_voxels = x * y * z

    return {
        "subject": subject,
        "session": session,
        "task": task,
        "run": run,  # "" if no explicit run
        "pipeline": pipeline,
        "dim_x": x,
        "dim_y": y,
        "dim_z": z,
        "total_voxels": total_voxels,
        "n_trs": t,
        "file_path": path,
    }


all_entries = []

# Get subjects from both vanilla and MPPCA locations
fmriprep_root = os.path.join(DERIV_BASE, "fmriprep_me")
subjects_vanilla = set(s for s in os.listdir(fmriprep_root) if s.startswith("sub"))

# Also check robust_tedana location
robust_root = os.path.join(DERIV_BASE_MPPCA, "tedana")
if os.path.exists(robust_root):
    subjects_robust = set(s for s in os.listdir(robust_root) if s.startswith("sub"))
else:
    subjects_robust = set()

# Subjects of the two fMRIPrep-MNI pipelines
subjects_fprep = set()
for _, root in FMRIPREP_PIPELINES:
    if os.path.exists(root):
        subjects_fprep |= set(s for s in os.listdir(root)
                              if s.startswith("sub") and os.path.isdir(os.path.join(root, s)))

# Combine all subjects
subjects = sorted(subjects_vanilla | subjects_robust | subjects_fprep)

# Task configuration: SkewedGambling has runs, others don't
tasks_config = {
    "SkewedGambling": ["run-01", "run-02", "run-03"],
    "Hariri": None,
    "PartlyCloudy": None,
    "BigBuckBunny": None,
}

session = "ses-S01"

for subject in subjects:
    for task, runs in tasks_config.items():

        # ---------- fMRIPrep MNI images used directly (mppca_optcom, vanilla) ----------
        for pipe, root in FMRIPREP_PIPELINES:
            if ONLY is not None and pipe not in ONLY:
                continue
            for run in (runs if runs is not None else [""]):
                run_part = f"_{run}" if run else ""
                f = os.path.join(
                    root, subject, session, "func",
                    f"{subject}_{session}_task-{task}{run_part}_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz",
                )
                if os.path.exists(f):
                    info = read_bold_info(f, subject, session, task, run, pipe)
                    if info is not None:
                        all_entries.append(info)

        # ---------- Tasks WITH runs (SkewedGambling) ----------
        if runs is not None:
            for run in runs:

                # fMRIPrep (original) path
                fprep_file = os.path.join(
                    DERIV_BASE,
                    "fmriprep_me",
                    subject,
                    session,
                    "func",
                    f"{subject}_{session}_task-{task}_{run}_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz",
                )

                if os.path.exists(fprep_file):
                    info = read_bold_info(
                        fprep_file, subject, session, task, run, "fmriprep_me"
                    )
                    if info is not None:
                        all_entries.append(info)

                # TEDANA path (vanilla)
                tedana_file = os.path.join(
                    DERIV_BASE,
                    "tedana",
                    subject,
                    session,
                    f"{subject}_{session}_task-{task}_{run}",
                    "desc-denoised_space-MNI152NLin2009cAsym_bold.nii.gz",
                )

                if os.path.exists(tedana_file):
                    info = read_bold_info(
                        tedana_file, subject, session, task, run, "tedana"
                    )
                    if info is not None:
                        all_entries.append(info)

                # ROBUST TEDANA path
                robust_tedana_file = os.path.join(
                    DERIV_BASE_MPPCA,
                    "tedana",
                    subject,
                    session,
                    f"{subject}_{session}_task-{task}_{run}",
                    "desc-denoised_space-MNI152NLin2009cAsym_bold.nii.gz",
                )

                if os.path.exists(robust_tedana_file):
                    info = read_bold_info(
                        robust_tedana_file, subject, session, task, run, "robust_tedana"
                    )
                    if info is not None:
                        all_entries.append(info)

        # ---------- Tasks WITHOUT runs (Hariri, PartlyCloudy, BigBuckBunny) ----------
        else:
            run = ""  # no run label in filename

            # fMRIPrep path without run
            fprep_file = os.path.join(
                DERIV_BASE,
                "fmriprep_me",
                subject,
                session,
                "func",
                f"{subject}_{session}_task-{task}_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz",
            )

            if os.path.exists(fprep_file):
                info = read_bold_info(
                    fprep_file, subject, session, task, run, "fmriprep_me"
                )
                if info is not None:
                    all_entries.append(info)

            # TEDANA path without run (vanilla)
            tedana_file = os.path.join(
                DERIV_BASE,
                "tedana",
                subject,
                session,
                f"{subject}_{session}_task-{task}",
                "desc-denoised_space-MNI152NLin2009cAsym_bold.nii.gz",
            )

            if os.path.exists(tedana_file):
                info = read_bold_info(
                    tedana_file, subject, session, task, run, "tedana"
                )
                if info is not None:
                    all_entries.append(info)

            # ROBUST TEDANA path without run
            robust_tedana_file = os.path.join(
                DERIV_BASE_MPPCA,
                "tedana",
                subject,
                session,
                f"{subject}_{session}_task-{task}",
                "desc-denoised_space-MNI152NLin2009cAsym_bold.nii.gz",
            )

            if os.path.exists(robust_tedana_file):
                info = read_bold_info(
                    robust_tedana_file, subject, session, task, run, "robust_tedana"
                )
                if info is not None:
                    all_entries.append(info)

# ---------------- Write one CSV per pipeline × task ----------------

df = pd.DataFrame(all_entries)

if df.empty:
    print("No BOLD files found, nothing written.")
else:
    # map internal pipeline codes to folder names
    pipe_map = {
        "fmriprep_me": "original_fmriprep",
        "tedana": "tedana",
        "robust_tedana": "robust_tedana",  # UPDATED
    }

    for (pipeline, task), subdf in df.groupby(["pipeline", "task"]):
        pipe_folder = pipe_map.get(pipeline, pipeline)
        if ONLY is not None and pipe_folder not in ONLY:
            continue
        out_dir = os.path.join(QC_ROOT, pipe_folder, task)
        os.makedirs(out_dir, exist_ok=True)

        out_path = os.path.join(
            out_dir,
            f"final_bold_dimensions_{pipe_folder}_{task}.csv",
        )

        # Overwrite each time to keep things clean
        subdf.to_csv(out_path, index=False)
        print(f"Wrote: {out_path}")