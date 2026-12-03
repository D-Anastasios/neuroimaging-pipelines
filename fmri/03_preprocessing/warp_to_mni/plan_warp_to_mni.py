#!/usr/bin/env python3
"""
plan_warp_to_mni.py — Build a run plan for warping tedana outputs to MNI space.

Scans tedana derivatives for completed desc-denoised_bold.nii.gz files,
writes a TSV that submit_warp_array.sh / run_warp_task.sh consume.

Each tedana run generates TWO rows in the plan (one per resolution):
  - boldref  → uses fMRIPrep's MNI boldref as reference (native ~2.5mm)
  - 2mm      → uses 2mm MNI152NLin2009cAsym template

Usage:
    python plan_warp_to_mni.py                                          # all
    python plan_warp_to_mni.py --subject sub-C01                        # one subject
    python plan_warp_to_mni.py --subject sub-C01 --task SkewedGambling  # one subject, one task
    python plan_warp_to_mni.py --subject sub-C01 --task SkewedGambling --run 01
    python plan_warp_to_mni.py --status                                 # check completion
    python plan_warp_to_mni.py --resolution boldref                     # only boldref rows
    python plan_warp_to_mni.py --resolution 2mm                         # only 2mm rows

Author: Anastasios Dadiotis
Date:   April 2026
"""

import argparse
import csv
import os
import re
import sys
from pathlib import Path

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
SCRIPT_DIR = os.path.join(
    PROJECT_ROOT, "code", "03_preprocessing", "warp_to_mni"
)
DEFAULT_PLAN = os.path.join(SCRIPT_DIR, "warp_run_plan.tsv")

SPACE = "MNI152NLin2009cAsym"
TEMPLATE_2MM = os.path.join(
    PROJECT_ROOT, "data", "templates", "MNI152NLin2009cAsym",
    "tpl-MNI152NLin2009cAsym_res-02_desc-brain_T1w.nii.gz",
)
SESSION = "ses-S01"

# Output filenames per resolution
OUTPUT_NAMES = {
    "boldref": f"desc-denoised_space-{SPACE}_bold.nii.gz",
    "2mm": f"desc-denoised_space-{SPACE}_res-2_bold.nii.gz",
}


def find_completed_tedana_runs(subject=None, task=None, run=None):
    """Find all tedana run dirs that have desc-denoised_bold.nii.gz."""
    runs = []

    if subject:
        sub_dirs = [os.path.join(TEDANA_ROOT, subject)]
    else:
        sub_dirs = sorted(
            str(p) for p in Path(TEDANA_ROOT).iterdir()
            if p.is_dir() and p.name.startswith("sub-")
        )

    for sub_dir in sub_dirs:
        sub = os.path.basename(sub_dir)
        ses_dir = os.path.join(sub_dir, SESSION)
        if not os.path.isdir(ses_dir):
            continue

        for entry in sorted(os.listdir(ses_dir)):
            entry_path = os.path.join(ses_dir, entry)
            if not os.path.isdir(entry_path):
                continue
            if not entry.startswith(f"{sub}_{SESSION}_task-"):
                continue

            # Check if tedana completed
            denoised = os.path.join(entry_path, "desc-denoised_bold.nii.gz")
            if not os.path.isfile(denoised):
                continue

            # Parse task and run
            m_run = re.search(r"task-([^_]+)_run-(\d+)$", entry)
            m_norun = re.search(r"task-([^_]+)$", entry)

            if m_run:
                t, r = m_run.group(1), m_run.group(2)
            elif m_norun:
                t, r = m_norun.group(1), None
            else:
                continue

            if task and t != task:
                continue
            if run and r != run:
                continue

            runs.append({
                "sub": sub, "ses": SESSION, "task": t,
                "run": r, "tedana_dir": entry_path,
            })

    return runs


def get_reference_path(run_info, resolution):
    """Get the -r reference image path for a given resolution."""
    if resolution == "2mm":
        return TEMPLATE_2MM

    sub, ses = run_info["sub"], run_info["ses"]
    task, run = run_info["task"], run_info["run"]
    func_dir = os.path.join(FMRIPREP_ROOT, sub, ses, "func")

    candidates = []
    if run:
        candidates.append(os.path.join(
            func_dir,
            f"{sub}_{ses}_task-{task}_run-{run}_space-{SPACE}_boldref.nii.gz",
        ))
    candidates.append(os.path.join(
        func_dir,
        f"{sub}_{ses}_task-{task}_space-{SPACE}_boldref.nii.gz",
    ))

    for c in candidates:
        if os.path.isfile(c):
            return c
    return None


def get_transforms(run_info):
    """Return (bold2t1w, t1w2mni) paths, or None for missing."""
    sub, ses = run_info["sub"], run_info["ses"]
    task, run = run_info["task"], run_info["run"]
    func_dir = os.path.join(FMRIPREP_ROOT, sub, ses, "func")
    anat_dir = os.path.join(FMRIPREP_ROOT, sub, ses, "anat")

    # BOLD → T1w
    candidates = []
    if run:
        candidates.append(os.path.join(
            func_dir,
            f"{sub}_{ses}_task-{task}_run-{run}_from-boldref_to-T1w_mode-image_desc-coreg_xfm.txt",
        ))
    candidates.append(os.path.join(
        func_dir,
        f"{sub}_{ses}_task-{task}_from-boldref_to-T1w_mode-image_desc-coreg_xfm.txt",
    ))
    bold2t1w = next((c for c in candidates if os.path.isfile(c)), None)

    # T1w → MNI
    t1w2mni = os.path.join(
        anat_dir, f"{sub}_{ses}_from-T1w_to-{SPACE}_mode-image_xfm.h5",
    )
    if not os.path.isfile(t1w2mni):
        t1w2mni = None

    return bold2t1w, t1w2mni


def check_done(run_info, resolution):
    """Check if the warped output already exists."""
    return os.path.isfile(
        os.path.join(run_info["tedana_dir"], OUTPUT_NAMES[resolution])
    )


def write_plan(runs, resolutions, output_path):
    """Write TSV plan with one row per run × resolution."""
    fieldnames = [
        "task_id", "sub", "ses", "task", "run", "resolution",
        "tedana_dir", "reference", "bold2t1w", "t1w2mni",
    ]
    rows = []
    task_id = 0
    warnings = []

    for run_info in runs:
        bold2t1w, t1w2mni = get_transforms(run_info)
        if bold2t1w is None or t1w2mni is None:
            warnings.append(
                f"  {run_info['sub']} task-{run_info['task']} "
                f"run-{run_info['run'] or 'none'}: "
                f"bold2t1w={'OK' if bold2t1w else 'MISSING'}, "
                f"t1w2mni={'OK' if t1w2mni else 'MISSING'}"
            )
            continue

        for res in resolutions:
            if check_done(run_info, res):
                continue

            ref = get_reference_path(run_info, res)
            if ref is None:
                warnings.append(
                    f"  {run_info['sub']} task-{run_info['task']} "
                    f"run-{run_info['run'] or 'none'} res={res}: "
                    f"reference MISSING"
                )
                continue

            rows.append({
                "task_id": task_id,
                "sub": run_info["sub"],
                "ses": run_info["ses"],
                "task": run_info["task"],
                "run": run_info["run"] or "none",
                "resolution": res,
                "tedana_dir": run_info["tedana_dir"],
                "reference": ref,
                "bold2t1w": bold2t1w,
                "t1w2mni": t1w2mni,
            })
            task_id += 1

    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    if warnings:
        print("\nWARNING — skipped due to missing inputs:")
        for msg in warnings:
            print(msg)

    return len(rows)


def print_status(runs, resolutions):
    """Show completion status."""
    total, done = 0, 0
    pending = []

    for run_info in runs:
        for res in resolutions:
            total += 1
            if check_done(run_info, res):
                done += 1
            else:
                pending.append(
                    f"  {run_info['sub']} task-{run_info['task']} "
                    f"run-{run_info['run'] or 'none'} res={res}"
                )

    print(f"Completion: {done}/{total}")
    if pending and len(pending) <= 40:
        print("\nPending:")
        for msg in pending:
            print(msg)
    elif pending:
        print(f"\n{len(pending)} runs still pending (too many to list)")


def main():
    parser = argparse.ArgumentParser(
        description="Plan warp-to-MNI runs for tedana outputs."
    )
    parser.add_argument("--subject", help="Filter by subject (e.g. sub-C01)")
    parser.add_argument("--task", help="Filter by task (e.g. SkewedGambling)")
    parser.add_argument("--run", help="Filter by run (e.g. 01)")
    parser.add_argument(
        "--resolution", choices=["boldref", "2mm"],
        help="Filter by resolution (default: both)",
    )
    parser.add_argument(
        "--output", default=DEFAULT_PLAN, help="Output plan TSV path",
    )
    parser.add_argument(
        "--status", action="store_true", help="Show completion status and exit",
    )
    args = parser.parse_args()

    resolutions = [args.resolution] if args.resolution else ["boldref", "2mm"]

    runs = find_completed_tedana_runs(args.subject, args.task, args.run)
    if not runs:
        print("No completed tedana runs found.", file=sys.stderr)
        sys.exit(1)

    if args.status:
        print_status(runs, resolutions)
        sys.exit(0)

    n = write_plan(runs, resolutions, args.output)
    print(f"Plan written: {args.output}")
    print(f"Total planned rows: {n}")

    for res in resolutions:
        count = sum(1 for r in runs if not check_done(r, res))
        print(f"  {res}: {count} to warp")

    done_total = sum(
        1 for r in runs for res in resolutions if check_done(r, res)
    )
    if done_total:
        print(f"\nAlready completed: {done_total} (skipped in plan)")


if __name__ == "__main__":
    main()
