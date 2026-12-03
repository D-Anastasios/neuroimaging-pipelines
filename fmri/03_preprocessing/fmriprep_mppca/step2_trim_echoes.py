"""
step2_trim_echoes.py
Trim multi-echo BOLD images to match the shortest TR count across echoes.

The scanner does not always stop all echoes simultaneously, so echo-3
may have fewer TRs than echo-1. This script trims all echoes to the
minimum TR count. If echo-2 or echo-3 is LONGER than echo-1, an error
is raised (unexpected — needs manual inspection).

Usage:
    python step2_trim_echoes.py                          # all subjects, default bids_mppca_denoised
    python step2_trim_echoes.py --subject sub-C01
    python step2_trim_echoes.py --bids-dir /path/to/bids
    python step2_trim_echoes.py --dry-run                # report only, no changes

Author: Anastasios Dadiotis
Date created: 05/03/2025
Last modified: 30/03/2026
Project: Tiger
"""

import nibabel as nib
import os
import sys
import argparse

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh


TASKS = [
    "task-SkewedGambling_run-01",
    "task-SkewedGambling_run-02",
    "task-SkewedGambling_run-03",
    "task-Hariri",
    "task-PartlyCloudy",
    "task-BigBuckBunny",
]


def parse_args():
    parser = argparse.ArgumentParser(description="Trim multi-echo BOLD to shortest echo")
    parser.add_argument("--bids-dir", default=f"{TIGER_ROOT}/data/bids_mppca_denoised",
                        help="Path to BIDS directory (default: bids_mppca_denoised)")
    parser.add_argument("--subject", default=None,
                        help="Single subject ID (e.g. sub-C01). Default: all sub-* dirs")
    parser.add_argument("--dry-run", action="store_true",
                        help="Report TR mismatches without modifying files")
    return parser.parse_args()


def get_subjects(bids_dir, subject_arg):
    if subject_arg:
        return [subject_arg]
    return sorted([d for d in os.listdir(bids_dir)
                   if d.startswith("sub-") and os.path.isdir(os.path.join(bids_dir, d))])


def trim_multi_echo_bold(bids_dir, subject, task, dry_run=False):
    """Trim 3 echoes to shortest TR count. Returns True if trimmed."""
    func_dir = os.path.join(bids_dir, subject, "ses-S01", "func")
    paths = [os.path.join(func_dir, f"{subject}_ses-S01_{task}_echo-{e}_bold.nii.gz") for e in range(1, 4)]

    if not all(os.path.exists(p) for p in paths):
            print(f"  SKIP {subject} {task}: missing echo file(s)")
            return False
    
    try:
        imgs = [nib.load(p) for p in paths]
        trs = [img.shape[3] for img in imgs]
    except Exception as e:
        print(f"  ERROR {subject} {task}: {e}")
        return False

    # Sanity check: echo-2/3 should not be longer than echo-1
    if trs[1] > trs[0] or trs[2] > trs[0]:
        print(f"  ERROR {subject} {task}: echo2={trs[1]} or echo3={trs[2]} > echo1={trs[0]}. Manual check required!")
        return False

    min_trs = min(trs)

    if trs[0] == trs[1] == trs[2]:
        print(f"  OK    {subject} {task}: all echoes = {trs[0]} TRs")
        return False

    print(f"  TRIM  {subject} {task}: echo TRs = {trs} -> trimming to {min_trs}")

    if dry_run:
        return False

    for i, p in enumerate(paths):
        trimmed = imgs[i].slicer[..., :min_trs]
        nib.save(trimmed, p)

    print(f"         Saved trimmed files (shape: {nib.load(paths[0]).shape})")
    return True


def main():
    args = parse_args()
    bids_dir = args.bids_dir
    subjects = get_subjects(bids_dir, args.subject)

    print(f"BIDS directory: {bids_dir}")
    print(f"Subjects: {len(subjects)}")
    if args.dry_run:
        print("*** DRY RUN — no files will be modified ***")
    print()

    trimmed_count = 0
    for sub in subjects:
        for task in TASKS:
            if trim_multi_echo_bold(bids_dir, sub, task, dry_run=args.dry_run):
                trimmed_count += 1

    print(f"\nDone. Trimmed {trimmed_count} acquisitions.")


if __name__ == "__main__":
    main()
