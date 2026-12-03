#!/usr/bin/env python3
"""
plan_tedana_runs.py — Build a run plan for robust-tedana array jobs.

Scans fmriprep_me derivatives for all multi-echo preprocessed BOLDs,
writes a TSV that submit_tedana_array.sh / run_tedana_task.sh consume.

Usage:
    python plan_tedana_runs.py                                          # all subjects, all tasks
    python plan_tedana_runs.py --subject sub-C01                        # one subject
    python plan_tedana_runs.py --subject sub-C01 sub-C02                # several subjects
    python plan_tedana_runs.py --subject sub-C01 --task SkewedGambling  # one subject, one task
    python plan_tedana_runs.py --subject sub-C01 --task SkewedGambling --run 01  # one run
    python plan_tedana_runs.py --status                                 # check completion

Author: Anastasios Dadiotis
Date:   April 2026
"""

import argparse
import csv
import os
import re
import sys
from glob import glob
from pathlib import Path

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

# ============================================================================
# Project paths
# ============================================================================
PROJECT_ROOT = f"{TIGER_ROOT}"
FMRIPREP_ROOT = os.path.join(
    PROJECT_ROOT, "data", "bids_mppca_denoised", "derivatives", "fmriprep_me"
)
TEDANA_ROOT = os.path.join(
    PROJECT_ROOT, "data", "bids_mppca_denoised", "derivatives", "tedana"
)
SCRIPT_DIR = os.path.join(PROJECT_ROOT, "code", "03_preprocessing", "robust_tedana")
DEFAULT_PLAN = os.path.join(SCRIPT_DIR, "tedana_run_plan.tsv")

SESSION = "S01"


def find_runs(fmriprep_root, subject=None, task=None, run=None):
    """Discover all echo-1 preprocessed BOLDs under fmriprep_me."""

    if subject:
        # one subject (str) or several (list)
        subjects = [subject] if isinstance(subject, str) else list(subject)
        subj_dirs = [os.path.join(fmriprep_root, s) for s in subjects]
    else:
        subj_dirs = sorted(glob(os.path.join(fmriprep_root, "sub-*")))

    runs = []
    for sdir in subj_dirs:
        subj = os.path.basename(sdir)  # sub-C01
        func_dir = os.path.join(sdir, f"ses-{SESSION}", "func")
        if not os.path.isdir(func_dir):
            continue

        # Match echo-1 preprocessed BOLDs
        pattern = f"{subj}_ses-{SESSION}_task-*_*echo-1_desc-preproc_bold.nii.gz"
        for fpath in sorted(glob(os.path.join(func_dir, pattern))):
            fname = os.path.basename(fpath)
            prefix = fname.replace("_echo-1_desc-preproc_bold.nii.gz", "")

            # Extract task
            m_task = re.search(r"task-([^_]+)", prefix)
            if not m_task:
                continue
            file_task = m_task.group(1)

            # Extract run (may be absent for single-run tasks)
            m_run = re.search(r"run-(\d+)", prefix)
            file_run = m_run.group(1) if m_run else ""

            # Apply filters
            if task and file_task != task:
                continue
            if run and file_run != run:
                continue

            runs.append(
                {
                    "subject": subj,
                    "session": f"ses-{SESSION}",
                    "task": file_task,
                    "run": file_run,
                    "prefix": prefix,
                    "func_dir": func_dir,
                }
            )

    return runs


def check_done(row):
    """Return True if tedana output already exists for this run."""
    out_dir = os.path.join(
        TEDANA_ROOT, row["subject"], row["session"], row["prefix"]
    )
    return os.path.isfile(os.path.join(out_dir, "desc-denoised_bold.nii.gz"))


def write_plan(runs, plan_path):
    """Write the run plan TSV."""
    fieldnames = ["task_id", "subject", "session", "task", "run", "prefix", "func_dir"]
    with open(plan_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for i, r in enumerate(runs):
            row = {"task_id": i, **r}
            w.writerow(row)
    return len(runs)


def print_status(runs):
    """Print completion summary."""
    done = [r for r in runs if check_done(r)]
    pending = [r for r in runs if not check_done(r)]

    print(f"Tedana run status ({len(runs)} total):")
    print(f"  Completed: {len(done)}/{len(runs)}")
    print(f"  Pending:   {len(pending)}/{len(runs)}")
    print()

    # Breakdown by task
    tasks = sorted(set(r["task"] for r in runs))
    for t in tasks:
        t_all = [r for r in runs if r["task"] == t]
        t_done = [r for r in t_all if check_done(r)]
        print(f"  {t}: {len(t_done)}/{len(t_all)}")

    if pending:
        print(f"\nPending runs:")
        for r in pending[:20]:
            run_str = f"  run-{r['run']}" if r["run"] else ""
            print(f"  {r['subject']}  task-{r['task']}{run_str}")
        if len(pending) > 20:
            print(f"  ... and {len(pending) - 20} more")


def main():
    parser = argparse.ArgumentParser(description="Plan tedana runs")
    parser.add_argument("--subject", nargs="+",
                        help="Filter by subject(s) (e.g. sub-C01 sub-C02)")
    parser.add_argument("--task", help="Filter by task (e.g. SkewedGambling)")
    parser.add_argument("--run", help="Filter by run (e.g. 01)")
    parser.add_argument(
        "--output", default=DEFAULT_PLAN, help="Output plan TSV path"
    )
    parser.add_argument(
        "--status", action="store_true", help="Show completion status and exit"
    )
    args = parser.parse_args()

    if not os.path.isdir(FMRIPREP_ROOT):
        print(f"ERROR: fmriprep_me not found: {FMRIPREP_ROOT}", file=sys.stderr)
        sys.exit(1)

    runs = find_runs(FMRIPREP_ROOT, args.subject, args.task, args.run)

    if not runs:
        print("No matching runs found.", file=sys.stderr)
        sys.exit(1)

    if args.status:
        print_status(runs)
        sys.exit(0)

    n = write_plan(runs, args.output)
    print(f"Plan written: {args.output}")
    print(f"Total runs:   {n}")

    # Breakdown
    tasks = sorted(set(r["task"] for r in runs))
    for t in tasks:
        t_runs = [r for r in runs if r["task"] == t]
        print(f"  {t}: {len(t_runs)} runs")

    # Show how many already done
    done = sum(1 for r in runs if check_done(r))
    if done:
        print(f"\nAlready completed: {done}/{n} (will be skipped at runtime)")


if __name__ == "__main__":
    main()
