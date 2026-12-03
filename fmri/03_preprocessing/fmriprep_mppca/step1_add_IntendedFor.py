"""
step1_add_IntendedFor.py
Add IntendedFor field to fieldmap JSON sidecars for fMRIPrep SDC.

Logic:
- Single-fieldmap subjects:
    unlabeled fmap JSONs only
    -> IntendedFor = all tasks
- Two-fieldmap subjects:
    acq-allOtherTasks -> non-gambling tasks
    acq-gamblingTask  -> SkewedGambling runs
- Duplicate/sync artifact case:
    unlabeled + acq-allTasks only
    -> both treated as single-fieldmap copies and assigned to all tasks
    -> WARNING printed so the subject can be cleaned manually later

Author: Anastasios Dadiotis
Date created: 15/04/2024
Last modified: 30/03/2026
Project: Tiger
"""

import json
import os
import argparse
from pathlib import Path
import pandas as pd

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh


def parse_args():
    parser = argparse.ArgumentParser(description="Add IntendedFor to fieldmap JSONs")
    parser.add_argument(
        "--bids-dir",
        default=f"{TIGER_ROOT}/data/bids_mppca_denoised",
        help="Path to BIDS directory"
    )
    parser.add_argument(
        "--subject",
        default=None,
        help="Single subject ID (e.g. sub-C01). Default: all from participants.tsv"
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print what would be changed without writing files"
    )
    return parser.parse_args()


def get_subjects(bids_dir, subject_arg):
    """Return list of subject IDs to process."""
    if subject_arg:
        return [subject_arg]

    subs = sorted([
        d for d in os.listdir(bids_dir)
        if d.startswith("sub-") and os.path.isdir(os.path.join(bids_dir, d))
    ])

    print(f"Discovered {len(subs)} subjects from directories")
    return subs


def relative_to_subject(subject_dir, file_path):
    return str(file_path.relative_to(subject_dir)).replace("\\", "/")


def get_existing_bold_files(bids_dir, participant_id):
    """
    Return existing BOLD files split into:
      - other
      - gambling
      - all
    Paths are relative to subject dir, e.g. ses-S01/func/...
    """
    subject_dir = Path(bids_dir) / participant_id
    func_dir = subject_dir / "ses-S01" / "func"

    if not func_dir.exists():
        return {"other": [], "gambling": [], "all": []}

    bold_files = sorted(func_dir.glob(f"{participant_id}_ses-S01*_echo-*_bold.nii.gz"))

    other_tasks = {"BigBuckBunny", "Hariri", "PartlyCloudy"}
    other = []
    gambling = []

    for bf in bold_files:
        name = bf.name
        if "_task-SkewedGambling_" in name:
            gambling.append(relative_to_subject(subject_dir, bf))
        elif any(f"_task-{task}_" in name for task in other_tasks):
            other.append(relative_to_subject(subject_dir, bf))

    return {
        "other": other,
        "gambling": gambling,
        "all": other + gambling
    }


def classify_json_groups(json_files):
    """
    Group fmap JSONs by naming convention.
    """
    groups = {
        "unlabeled": [],
        "allTasks": [],
        "allOtherTasks": [],
        "gamblingTask": []
    }

    for jf in sorted(json_files):
        name = jf.name
        if "acq-allOtherTasks" in name:
            groups["allOtherTasks"].append(jf)
        elif "acq-gamblingTask" in name:
            groups["gamblingTask"].append(jf)
        elif "acq-allTasks" in name:
            groups["allTasks"].append(jf)
        else:
            groups["unlabeled"].append(jf)

    return groups


def determine_mapping(groups):
    """
    Determine how each group should be assigned.

    Returns:
        mapping: dict like {"unlabeled": "all", "gamblingTask": "gambling"}
        case_label: descriptive string
        warning: optional warning string
    """
    has_unlabeled = len(groups["unlabeled"]) > 0
    has_all_tasks = len(groups["allTasks"]) > 0
    has_all_other = len(groups["allOtherTasks"]) > 0
    has_gambling = len(groups["gamblingTask"]) > 0

    # Clean single-fieldmap case
    if has_unlabeled and not (has_all_tasks or has_all_other or has_gambling):
        return {"unlabeled": "all"}, "single_fmap_unlabeled", None

    # Clean two-fieldmap case
    if has_all_other and has_gambling and not (has_unlabeled or has_all_tasks):
        return {
            "allOtherTasks": "other",
            "gamblingTask": "gambling"
        }, "two_fmap_standard", None

    # Likely duplicated single-fieldmap case after sync/copy
    if has_unlabeled and has_all_tasks and not (has_all_other or has_gambling):
        warning = (
            "Detected both unlabeled and acq-allTasks fmap JSONs, but no gambling/allOtherTasks labels. "
            "This looks like a duplicated single-fieldmap subject after sync/copy. "
            "Both groups will be assigned to ALL tasks. Consider cleaning duplicates manually."
        )
        return {
            "unlabeled": "all",
            "allTasks": "all"
        }, "single_fmap_duplicated", warning

    # Rare case: only acq-allTasks present
    if has_all_tasks and not (has_unlabeled or has_all_other or has_gambling):
        warning = (
            "Only acq-allTasks files found. Treating as single-fieldmap -> ALL tasks."
        )
        return {"allTasks": "all"}, "single_fmap_allTasks_only", warning

    return None, "ambiguous", (
        "Ambiguous fmap naming pattern. No changes made."
    )


def update_json_file(json_path, intended_for, dry_run=False):
    with open(json_path, "r") as f:
        data = json.load(f)

    data["IntendedFor"] = intended_for

    if dry_run:
        return

    with open(json_path, "w") as f:
        json.dump(data, f, indent=4)


def process_subject(bids_dir, participant_id, dry_run=False):
    bids_dir = Path(bids_dir)
    fmap_dir = bids_dir / participant_id / "ses-S01" / "fmap"

    print(f"Processing {participant_id}")

    if not fmap_dir.exists():
        print(f"  WARNING: {fmap_dir} does not exist. Skipping.\n")
        return

    json_files = sorted([
        p for p in fmap_dir.glob("*.json")
        if not p.name.startswith("._")
    ])

    if not json_files:
        print(f"  WARNING: No JSON files found in {fmap_dir}. Skipping.\n")
        return

    print(f"  Found {len(json_files)} fmap JSON files")

    groups = classify_json_groups(json_files)
    mapping, case_label, warning = determine_mapping(groups)

    print(f"  Detected case: {case_label}")

    if warning:
        print(f"  WARNING: {warning}")

    if mapping is None:
        print("  Skipping due to ambiguous pattern.\n")
        return

    intended_lists = get_existing_bold_files(bids_dir, participant_id)

    print(f"  Existing BOLD files:")
    print(f"    other:    {len(intended_lists['other'])}")
    print(f"    gambling: {len(intended_lists['gambling'])}")
    print(f"    all:      {len(intended_lists['all'])}")

    if len(intended_lists["all"]) == 0:
        print("  WARNING: No BOLD files found. Skipping.\n")
        return

    for group_name, target_label in mapping.items():
        intended_for = intended_lists[target_label]

        if len(intended_for) == 0:
            print(f"  WARNING: IntendedFor list for '{target_label}' is empty. Skipping group {group_name}.")
            continue

        for jf in groups[group_name]:
            update_json_file(jf, intended_for, dry_run=dry_run)
            action = "Would update" if dry_run else "Updated"
            print(f"  {action}: {jf.name} -> {target_label} ({len(intended_for)} files)")

    print()


def main():
    args = parse_args()
    bids_dir = args.bids_dir
    subjects = get_subjects(bids_dir, args.subject)

    print(f"BIDS directory: {bids_dir}")
    print(f"Subjects to process: {len(subjects)}")
    print(f"Dry run: {args.dry_run}")
    print()

    for sub in subjects:
        process_subject(bids_dir, sub, dry_run=args.dry_run)

    print("Done.")


if __name__ == "__main__":
    main()