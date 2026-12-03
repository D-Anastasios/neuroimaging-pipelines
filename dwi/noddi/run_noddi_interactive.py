#!/usr/bin/env python3
"""
run_noddi_interactive.py
Run NODDI fitting via AMICO on the current node (interactive session).

Author:  Anastasios Dadiotis
Date:    April 2026
Project: Tiger

Usage:
    python run_noddi_interactive.py --subjects C01
    python run_noddi_interactive.py --subjects C01 G39
    python run_noddi_interactive.py --subjects C01 --force
    python run_noddi_interactive.py --subjects C01 --dry-run
    python run_noddi_interactive.py                          # all subjects
    python run_noddi_interactive.py --workers 16             # parallel workers

This script:
  1. Discovers DESIGNER output files for each subject
  2. Skips subjects with existing status.done (unless --force)
  3. Runs NODDI fitting via AMICO in parallel across subjects
  4. Each subject uses a single core (AMICO is single-threaded)
  5. Multiple subjects run simultaneously via ProcessPoolExecutor
  6. Writes status.done on success
"""

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
from functools import partial

from noddi_utils import (
    check_status,
    discover_subjects,
    find_designer_outputs,
    fit_noddi_subject,
    print_subject_summary,
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run NODDI fitting interactively with parallel subjects."
    )
    parser.add_argument(
        "--subjects",
        nargs="+",
        default=None,
        help="Subject IDs to process (e.g., C01 G39). Default: all subjects.",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=16,
        help="Number of parallel workers (subjects). Default: 16.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-run even if status.done exists.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print subjects and files without executing.",
    )
    return parser.parse_args()


def main():
    args = parse_args()

    subjects = discover_subjects(args.subjects)

    print("=" * 65)
    print("  NODDI Fitting (AMICO) — Interactive Runner")
    print("=" * 65)
    print(f"  Subjects:   {len(subjects)}")
    print(f"  Workers:    {args.workers}")
    print(f"  Dry run:    {args.dry_run}")
    print(f"  Force:      {args.force}")
    print(f"  Model:      NODDI (Watson)")
    print(f"  Outputs:    ICVF (NDI), OD (ODI), ISOVF (Viso)")
    print("=" * 65)

    # --- Pre-check: discover files and filter subjects ---
    to_run = []
    results = {"completed": [], "skipped": [], "failed": [], "dry-run": []}

    for subject_id in subjects:
        sub = f"sub-{subject_id}"

        if check_status(subject_id) and not args.force:
            print(f"\n  SKIP {sub} — status.done exists")
            results["skipped"].append(subject_id)
            continue

        try:
            files = find_designer_outputs(subject_id)
            print_subject_summary(subject_id, files)
            to_run.append(subject_id)
        except FileNotFoundError as e:
            print(f"\n  ERROR {sub} — {e}")
            results["failed"].append(subject_id)

    if args.dry_run:
        results["dry-run"] = to_run
        to_run = []
        print(f"\n  DRY RUN — {len(results['dry-run'])} subjects would be processed")

    # --- Run in parallel ---
    if to_run:
        print(f"\n  Starting {len(to_run)} subjects with {args.workers} workers...")
        print(f"  Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        print(f"  {'─' * 60}")

        t0 = time.time()

        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = {
                pool.submit(fit_noddi_subject, sid, args.force): sid
                for sid in to_run
            }

            for future in as_completed(futures):
                sid = futures[future]
                try:
                    status = future.result()
                    results[status].append(sid)
                except Exception as e:
                    print(f"  EXCEPTION {sid} — {e}")
                    results["failed"].append(sid)

        total_time = time.time() - t0
        print(f"  {'─' * 60}")
        print(f"  Finished: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        print(f"  Total time: {total_time / 60:.1f} min")

    # --- Print summary ---
    print("\n" + "=" * 65)
    print("  SUMMARY")
    print("=" * 65)
    for status, subs in results.items():
        if subs:
            print(f"  {status.upper():12s}: {len(subs):3d} — {', '.join(sorted(subs))}")
    print("=" * 65)


if __name__ == "__main__":
    main()