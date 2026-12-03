#!/usr/bin/env python3
"""
run_tmi_interactive.py
Run TMI fitting on the current node (interactive session).

Author:  Anastasios Dadiotis
Date:    April 2026
Project: Tiger

Usage:
    python run_tmi_interactive.py --subjects C01
    python run_tmi_interactive.py --subjects C01 G39
    python run_tmi_interactive.py --subjects C01 --force
    python run_tmi_interactive.py --subjects C01 --dry-run
    python run_tmi_interactive.py                          # all subjects
    python run_tmi_interactive.py --n_cores 16             # override core count

This script:
  1. Discovers DESIGNER output files for each subject
  2. Skips subjects with existing status.done (unless --force)
  3. Builds the TMI command via tmi_utils
  4. Runs via subprocess, streaming output to terminal + log file
  5. Times each run
  6. Writes status.done on success
"""

import argparse
import subprocess
import sys
import time
from datetime import datetime

from tmi_utils import (
    TMI_N_CORES,
    build_sigma_command,
    build_tmi_command,
    check_status,
    discover_subjects,
    find_designer_outputs,
    print_subject_summary,
    setup_output_dirs,
    write_command_log,
    write_status_done,
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run TMI fitting interactively (current node)."
    )
    parser.add_argument(
        "--subjects",
        nargs="+",
        default=None,
        help="Subject IDs to process (e.g., C01 G39). Default: all subjects.",
    )
    parser.add_argument(
        "--n_cores",
        type=int,
        default=TMI_N_CORES,
        help=f"Number of CPU cores for TMI. Default: {TMI_N_CORES}.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-run even if status.done exists.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print commands without executing.",
    )
    return parser.parse_args()


def run_subject(subject_id: str, n_cores: int, dry_run: bool, force: bool):
    """
    Run TMI fitting for a single subject.

    Returns
    -------
    str
        Status string: 'completed', 'skipped', 'failed', or 'dry-run'.
    """
    sub = f"sub-{subject_id}"

    # --- Check if already done ---
    if check_status(subject_id) and not force:
        print(f"\n  SKIP {sub} — status.done exists (use --force to override)")
        return "skipped"

    # --- Discover input files ---
    try:
        files = find_designer_outputs(subject_id)
    except FileNotFoundError as e:
        print(f"\n  ERROR {sub} — {e}")
        return "failed"

    print_subject_summary(subject_id, files)

    # --- Setup output dirs ---
    dirs = setup_output_dirs(subject_id)

    # --- Build commands ---
    sigma_cmd = build_sigma_command(files)
    cmd_string = build_tmi_command(subject_id, files, dirs, n_cores=n_cores)

    # --- Write command log ---
    write_command_log(subject_id, dirs, files, cmd_string)

    print(f"\n    Sigma command:\n    {sigma_cmd}")
    print(f"\n    Command:\n    {cmd_string}\n")

    if dry_run:
        print(f"    DRY RUN — command not executed")
        return "dry-run"

    # --- Execute ---
    log_path = dirs["subject_dir"] + f"/{sub}_tmi_runtime.log"
    print(f"    Runtime log: {log_path}")
    print(f"    Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"    {'─' * 60}")

    t0 = time.time()

    # B1-corrected noise map for TMI -sigma
    if subprocess.run(sigma_cmd, shell=True).returncode != 0:
        print(f"    ✗ FAILED — could not create {files['noisemap_b1']}")
        return "failed"

    # Run command, streaming stdout/stderr to terminal and log file
    cmd_flat = cmd_string.replace(" \\\n", " ")
    with open(log_path, "w") as logf:
        logf.write(f"# TMI fitting: {sub}\n")
        logf.write(f"# Started: {datetime.now().isoformat()}\n")
        logf.write(f"# Command: {cmd_flat}\n\n")
        logf.flush()

        proc = subprocess.Popen(
            cmd_flat,
            shell=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )

        for line in proc.stdout:
            sys.stdout.write(f"    | {line}")
            logf.write(line)
            logf.flush()

        proc.wait()

    elapsed = time.time() - t0

    print(f"    {'─' * 60}")
    print(f"    Finished: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"    Duration: {elapsed / 60:.1f} min")
    print(f"    Exit code: {proc.returncode}")

    if proc.returncode == 0:
        write_status_done(subject_id, elapsed)
        print(f"    ✓ status.done written")
        return "completed"
    else:
        print(f"    ✗ FAILED — check log: {log_path}")
        return "failed"


def main():
    args = parse_args()

    subjects = discover_subjects(args.subjects)

    print("=" * 65)
    print("  TMI Fitting — Interactive Runner")
    print("=" * 65)
    print(f"  Subjects:   {len(subjects)}")
    print(f"  Cores:      {args.n_cores}")
    print(f"  Dry run:    {args.dry_run}")
    print(f"  Force:      {args.force}")
    print(f"  Fitting:    DTI + DKI + WDKI + SMI (no WMTI: disabled in TMI)")
    print(f"  Model:      IAS,EAS (two-compartment)")
    print(f"  Outliers:   -akc_outliers -fit_constraints 0,0,0")
    print(f"  B-shape:    1 (LTE)")
    print(f"  Echo time:  80 ms")
    print("=" * 65)

    results = {"completed": [], "skipped": [], "failed": [], "dry-run": []}

    for subject_id in subjects:
        status = run_subject(subject_id, args.n_cores, args.dry_run, args.force)
        results[status].append(subject_id)

    # --- Print summary ---
    print("\n" + "=" * 65)
    print("  SUMMARY")
    print("=" * 65)
    for status, subs in results.items():
        if subs:
            print(f"  {status.upper():12s}: {len(subs):3d} — {', '.join(subs)}")
    print("=" * 65)


if __name__ == "__main__":
    main()