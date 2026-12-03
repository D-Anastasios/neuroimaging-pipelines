#!/usr/bin/env python3
"""
run_designer_interactive.py
Run DESIGNER v2 preprocessing interactively on the current node.

Author: Anastasios Dadiotis
Date:   April 2026

Usage:
    # Run specific subjects
    python run_designer_interactive.py --subjects C01 G39

    # Run all subjects found in BIDS
    python run_designer_interactive.py

    # Dry run — build commands and write logs, but don't execute
    python run_designer_interactive.py --subjects C01 G39 --dry-run

    # Force reprocessing (ignore status.done)
    python run_designer_interactive.py --subjects C01 --force

    # Skip confirmation prompts
    python run_designer_interactive.py --subjects C01 G39 --yes

    # Custom number of cores
    python run_designer_interactive.py --subjects C01 --n-cores 4
"""

import argparse
import os
import subprocess
import sys
import time

from designer_utils import (
    build_designer_command,
    build_subject_info,
    check_status,
    discover_subjects,
    locate_and_copy_noisemap,
    print_subject_summary,
    setup_output_dirs,
    write_command_log,
    write_status_done,
    SLURM_CPUS,
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run DESIGNER v2 preprocessing interactively on the current node.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--subjects",
        nargs="+",
        default=None,
        help="Subject IDs to process (e.g., C01 G39). If omitted, processes all subjects.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Build commands and write logs but do not execute DESIGNER.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Reprocess subjects even if status.done exists.",
    )
    parser.add_argument(
        "--yes", "-y",
        action="store_true",
        help="Skip confirmation prompts before running each subject.",
    )
    parser.add_argument(
        "--n-cores",
        type=int,
        default=SLURM_CPUS,
        help=f"Number of CPU cores for parallel tasks (default: {SLURM_CPUS}).",
    )
    return parser.parse_args()


def confirm(prompt: str) -> bool:
    """Ask user for yes/no confirmation."""
    while True:
        response = input(f"\n{prompt} [y/n]: ").strip().lower()
        if response in ("y", "yes"):
            return True
        if response in ("n", "no"):
            return False


def run_subject(subject_id: str, cmd_list: list, subject_info: dict, dirs: dict) -> bool:
    """
    Execute DESIGNER for a single subject.

    Returns True on success, False on failure.
    """
    sub = f"sub-{subject_id}"
    log_file = os.path.join(dirs["out_base"], f"{sub}_designer_runtime.log")

    print(f"\n  Running DESIGNER for {sub}...")
    print(f"  Logging to: {log_file}")
    print(f"  Started: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    print()

    t_start = time.time()

    try:
        with open(log_file, "w") as lf:
            process = subprocess.Popen(
                cmd_list,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )
            for line in process.stdout:
                sys.stdout.write(f"  | {line}")
                lf.write(line)

            process.wait()
            exit_code = process.returncode

    except KeyboardInterrupt:
        print(f"\n  INTERRUPTED by user for {sub}")
        process.kill()
        return False
    except Exception as e:
        print(f"\n  ERROR running DESIGNER for {sub}: {e}")
        return False

    t_end = time.time()
    duration = t_end - t_start

    if exit_code != 0:
        print(f"\n  FAILED: {sub} (exit code {exit_code})")
        print(f"  Duration: {duration / 60.0:.1f} minutes")
        # Update command log with failure
        _, cmd_string = build_designer_command(subject_info, use_gpu=False, n_cores=args.n_cores)
        write_command_log(subject_id, subject_info, cmd_string, status="FAILED", duration_seconds=duration)
        return False

    print(f"\n  SUCCESS: {sub}")
    print(f"  Duration: {duration / 60.0:.1f} minutes")

    # --- Post-processing ---

    # Locate and copy noise map
    noisemap_path = locate_and_copy_noisemap(subject_id)
    if noisemap_path:
        print(f"  Noise map: {noisemap_path}")
    else:
        print(f"  WARNING: Noise map not found in scratch directory.")
        print(f"           Check {dirs['scratch']} for intermediate files.")

    # Update command log with success
    _, cmd_string = build_designer_command(subject_info, use_gpu=False, n_cores=args.n_cores)
    write_command_log(subject_id, subject_info, cmd_string, status="SUCCESS", duration_seconds=duration)

    # Write completion marker
    write_status_done(subject_id, duration)

    return True


# =============================================================================
#  MAIN
# =============================================================================

args = None

def main():
    global args
    args = parse_args()

    print("\n" + "=" * 60)
    print("  DESIGNER v2 — Interactive Preprocessing")
    print("=" * 60)

    if args.dry_run:
        print("  MODE: DRY RUN (no execution)")
    else:
        print("  MODE: INTERACTIVE (running on current node)")

    # --- Discover subjects ---
    subjects = discover_subjects(args.subjects)
    if not subjects:
        print("\n  No subjects found. Exiting.")
        sys.exit(1)

    print(f"\n  Subjects to process: {', '.join(f'sub-{s}' for s in subjects)}")

    # --- Process each subject ---
    results = {"processed": [], "skipped": [], "failed": [], "dry_run": []}

    for sid in subjects:
        sub = f"sub-{sid}"

        # Check if already done
        if check_status(sid) and not args.force:
            print(f"\n  SKIP: {sub} (status.done exists, use --force to reprocess)")
            results["skipped"].append(sid)
            continue

        # Discover files and build info
        subject_info = build_subject_info(sid)
        print_subject_summary(subject_info)

        # Check for validation errors
        if subject_info["validation_errors"]:
            print(f"\n  CANNOT PROCESS {sub} — validation errors above.")
            results["failed"].append(sid)
            continue

        # Build command
        cmd_list, cmd_string = build_designer_command(
            subject_info, use_gpu=False, n_cores=args.n_cores
        )

        print(f"\n  Command:")
        print(f"  {'-' * 56}")
        for line in cmd_string.split("\n"):
            print(f"  {line}")
        print(f"  {'-' * 56}")

        # Setup output directories
        dirs = setup_output_dirs(sid)

        # Write command log (as PENDING before execution)
        log_path = write_command_log(sid, subject_info, cmd_string, status="PENDING")
        print(f"\n  Command log: {log_path}")

        # Dry run: stop here
        if args.dry_run:
            print(f"\n  DRY RUN: Would execute the above command for {sub}.")
            results["dry_run"].append(sid)
            continue

        # Confirm before running
        if not args.yes:
            if not confirm(f"  Run DESIGNER for {sub}?"):
                print(f"  Skipping {sub}.")
                results["skipped"].append(sid)
                continue

        # Execute
        success = run_subject(sid, cmd_list, subject_info, dirs)
        if success:
            results["processed"].append(sid)
        else:
            results["failed"].append(sid)

    # --- Print summary ---
    print(f"\n{'=' * 60}")
    print(f"  Summary")
    print(f"{'=' * 60}")

    if results["processed"]:
        print(f"  Processed : {', '.join(f'sub-{s}' for s in results['processed'])}")
    if results["skipped"]:
        print(f"  Skipped   : {', '.join(f'sub-{s}' for s in results['skipped'])}")
    if results["failed"]:
        print(f"  Failed    : {', '.join(f'sub-{s}' for s in results['failed'])}")
    if results["dry_run"]:
        print(f"  Dry run   : {', '.join(f'sub-{s}' for s in results['dry_run'])}")

    print()


if __name__ == "__main__":
    main()