#!/usr/bin/env python3
"""
Apply dwidenoise (MRtrix MPPCA) to multi-echo functional images.

Author: Anastasios Dadiotis
Date: February 4, 2026
Project: Tiger

Usage:
    python denoise_functional.py --create-manifest
    sbatch submit_denoise_array.sh
    python denoise_functional.py --check-completion
"""

import argparse
import subprocess
import sys
from pathlib import Path
import pandas as pd
from datetime import datetime
import json
import os

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh


# Project paths
PROJECT_ROOT = Path(f"{TIGER_ROOT}")
SOURCE_BIDS = PROJECT_ROOT / "data" / "bids"
TARGET_BIDS = PROJECT_ROOT / "data" / "bids_mppca_denoised"
DERIVATIVES_ROOT = TARGET_BIDS / "derivatives" / "mppca_noise"
MANIFEST_FILE = PROJECT_ROOT / "code" / "denoise_manifest.tsv"
LOG_DIR = PROJECT_ROOT / "code" / "_denoise_logs"


def discover_functional_files():
    """Find all echo functional images to denoise."""
    files = []
    
    # Pattern: sub-*/ses-S01/func/*_echo-*_bold.nii.gz
    for subj_dir in sorted(SOURCE_BIDS.glob("sub-*")):
        func_dir = subj_dir / "ses-S01" / "func"
        if not func_dir.exists():
            continue
        
        # Get all echo bold files (both tasks)
        for bold_file in sorted(func_dir.glob("*_echo-*_bold.nii.gz")):
            # Skip sbref files
            if "_sbref" in bold_file.name:
                continue
            
            files.append(bold_file)
    
    return files


def create_manifest():
    """Create TSV manifest of all files to process."""
    print(f"Discovering functional files in {SOURCE_BIDS}...")
    files = discover_functional_files()
    
    if not files:
        print("ERROR: No functional files found!")
        sys.exit(1)
    
    print(f"Found {len(files)} files to process")
    
    # Create manifest dataframe
    manifest_data = []
    for idx, input_file in enumerate(files, 1):
        # Parse filename components
        subj = input_file.parts[-4]  # sub-XXX
        
        # Create output denoised path (in bids_mppca_denoised)
        rel_path = input_file.relative_to(SOURCE_BIDS)
        output_file = TARGET_BIDS / rel_path
        
        # Create output noise path
        noise_file = DERIVATIVES_ROOT / subj / "ses-S01" / "func" / input_file.name.replace("_bold.nii.gz", "_bold_noise.nii.gz")
        
        # Flag file to mark completion (in target directory)
        flag_file = output_file.parent / f".{output_file.stem}.denoised.ok"
        
        manifest_data.append({
            "task_id": idx,
            "subject": subj,
            "input_file": str(input_file),
            "output_file": str(output_file),
            "noise_file": str(noise_file),
            "flag_file": str(flag_file)
        })
    
    # Save manifest
    df = pd.DataFrame(manifest_data)
    MANIFEST_FILE.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(MANIFEST_FILE, sep="\t", index=False)
    
    print(f"\nManifest created: {MANIFEST_FILE}")
    print(f"Total tasks: {len(df)}")
    print(f"\nBreakdown:")
    print(df.groupby("subject").size())
    
    return df


def run_denoise_single(task_id):
    """Run dwidenoise for a single file from manifest."""
    # Load manifest
    df = pd.read_csv(MANIFEST_FILE, sep="\t")
    
    # Get row for this task (task_id is 1-indexed)
    row = df[df["task_id"] == task_id]
    if row.empty:
        print(f"ERROR: Task ID {task_id} not found in manifest")
        sys.exit(1)
    
    row = row.iloc[0]
    input_file = Path(row["input_file"])
    output_file = Path(row["output_file"])
    noise_file = Path(row["noise_file"])
    flag_file = Path(row["flag_file"])
    
    # Check if already processed
    if flag_file.exists():
        print(f"SKIP: Already processed (flag exists): {input_file.name}")
        return
    
    # Validate input exists
    if not input_file.exists():
        print(f"ERROR: Input file not found: {input_file}")
        sys.exit(1)
    
    # Create output directories
    output_file.parent.mkdir(parents=True, exist_ok=True)
    noise_file.parent.mkdir(parents=True, exist_ok=True)
    
    # Create log directory
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log_file = LOG_DIR / f"task_{task_id:04d}.log"
    
    print(f"Processing: {input_file.name}")
    print(f"Output: {output_file}")
    print(f"Noise map: {noise_file}")
    
    # Run dwidenoise
    cmd = [
        "dwidenoise",
        str(input_file),
        str(output_file),  # write to separate output directory
        "-noise", str(noise_file),
        "-force"
    ]
    
    start_time = datetime.now()
    
    try:
        with open(log_file, "w") as log:
            log.write(f"Command: {' '.join(cmd)}\n")
            log.write(f"Start: {start_time}\n\n")
            
            result = subprocess.run(
                cmd,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True
            )
        
        end_time = datetime.now()
        duration = (end_time - start_time).total_seconds()
        
        # Verify outputs exist
        if not output_file.exists() or not noise_file.exists():
            raise RuntimeError("Output files not created")
        
        # Create flag file
        with open(flag_file, "w") as f:
            f.write(f"Completed: {end_time}\n")
            f.write(f"Duration: {duration:.1f}s\n")
        
        print(f"SUCCESS: Completed in {duration:.1f}s")
        
    except subprocess.CalledProcessError as e:
        print(f"ERROR: dwidenoise failed with code {e.returncode}")
        print(f"See log: {log_file}")
        sys.exit(1)
    except Exception as e:
        print(f"ERROR: {e}")
        sys.exit(1)


def check_completion():
    """Check how many files have been processed."""
    df = pd.read_csv(MANIFEST_FILE, sep="\t")
    
    completed = []
    failed = []
    pending = []
    
    for _, row in df.iterrows():
        flag_file = Path(row["flag_file"])
        output_file = Path(row["output_file"])
        noise_file = Path(row["noise_file"])
        
        if flag_file.exists():
            # Verify outputs actually exist
            if output_file.exists() and noise_file.exists():
                completed.append(row["task_id"])
            else:
                failed.append(row["task_id"])
        else:
            pending.append(row["task_id"])
    
    total = len(df)
    print(f"\nCompletion Status:")
    print(f"  Completed: {len(completed)}/{total} ({100*len(completed)/total:.1f}%)")
    print(f"  Pending:   {len(pending)}/{total}")
    print(f"  Failed:    {len(failed)}/{total}")
    
    if failed:
        print(f"\nFailed task IDs: {failed}")
    
    if pending:
        print(f"\nPending task IDs (first 10): {pending[:10]}")
    
    return len(completed) == total


def main():
    parser = argparse.ArgumentParser(description="MPPCA denoising for functional images")
    parser.add_argument("--create-manifest", action="store_true",
                        help="Create manifest of files to process")
    parser.add_argument("--run-task", type=int, metavar="TASK_ID",
                        help="Run denoising for specific task ID (used by array job)")
    parser.add_argument("--check-completion", action="store_true",
                        help="Check processing status")
    
    args = parser.parse_args()
    
    if args.create_manifest:
        create_manifest()
    elif args.run_task:
        run_denoise_single(args.run_task)
    elif args.check_completion:
        all_done = check_completion()
        sys.exit(0 if all_done else 1)
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
