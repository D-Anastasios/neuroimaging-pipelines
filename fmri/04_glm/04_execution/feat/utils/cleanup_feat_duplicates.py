#!/usr/bin/env python3
"""
Script Name: cleanup_feat_duplicates.py
Author:      Anastasios Dadiotis
Created:     2025-01-24
Last Modified: 2025-01-24

Description:
Clean up duplicate FEAT directories (run-XX.feat and run-XX+.feat).
If +.feat has stats folder, use it (delete .feat if exists, rename +.feat to .feat).

Usage:
    python cleanup_feat_duplicates.py --design-path decoding_craving_model01_simple_tedana_set/tedana/SkewedGambling
    
    # Or use full path
    python cleanup_feat_duplicates.py --design-path $TIGER_ROOT/GLMs/gambling_task/feats/decoding_craving_model01_simple_tedana_set/tedana/SkewedGambling
    
    # Dry run (preview without changes)
    python cleanup_feat_duplicates.py --design-path decoding_craving_model01_simple_tedana_set/tedana/SkewedGambling --dry-run

Examples:
    # For cue decoding model
    python cleanup_feat_duplicates.py --design-path decoding_craving_model01_simple_tedana_set/tedana/SkewedGambling
    
    # For outcome decoding model
    python cleanup_feat_duplicates.py --design-path decoding_outcome_model02_simple_tedana_set/tedana/SkewedGambling
"""

import os
import shutil
import argparse
from pathlib import Path

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

# ============================================================================
# CONFIGURATION
# ============================================================================
PROJECT_ROOT = f"{TIGER_ROOT}"
FEATS_ROOT = os.path.join(PROJECT_ROOT, "GLMs/gambling_task/feats")

runs = ["run-01", "run-02", "run-03"]

# ============================================================================
# MAIN LOGIC
# ============================================================================

def has_stats_folder(feat_dir):
    """Check if FEAT directory has a stats folder."""
    stats_path = os.path.join(feat_dir, "stats")
    return os.path.isdir(stats_path)

def cleanup_feat_duplicates(subject_dir, dry_run=False):
    """Clean up duplicate FEAT directories for one subject."""
    subject_name = os.path.basename(subject_dir)
    
    for run in runs:
        run_dir = os.path.join(subject_dir, run)
        
        if not os.path.isdir(run_dir):
            continue
        
        feat_normal = os.path.join(run_dir, f"{run}.feat")
        feat_plus = os.path.join(run_dir, f"{run}+.feat")
        
        # Case 1: Both exist
        if os.path.isdir(feat_normal) and os.path.isdir(feat_plus):
            print(f"{subject_name}/{run}: Both .feat and +.feat exist")
            
            # Check if +.feat has stats
            plus_has_stats = has_stats_folder(feat_plus)
            
            if plus_has_stats:
                # Priority: if +.feat has stats, use it regardless of .feat status
                print(f"  → +.feat has stats - using it")
                if dry_run:
                    print(f"  → [DRY RUN] Would delete {run}.feat")
                    print(f"  → [DRY RUN] Would rename {run}+.feat to {run}.feat")
                else:
                    print(f"  → Deleting {run}.feat")
                    shutil.rmtree(feat_normal)
                    print(f"  → Renaming {run}+.feat to {run}.feat")
                    os.rename(feat_plus, feat_normal)
                print(f"  ✓ Fixed")
            else:
                # If +.feat has no stats, check .feat
                normal_has_stats = has_stats_folder(feat_normal)
                
                if normal_has_stats:
                    print(f"  → .feat has stats, +.feat doesn't")
                    if dry_run:
                        print(f"  → [DRY RUN] Would delete {run}+.feat")
                    else:
                        print(f"  → Deleting {run}+.feat")
                        shutil.rmtree(feat_plus)
                    print(f"  ✓ Fixed")
                else:
                    print(f"  ⚠ WARNING: Neither has stats folder - manual check needed")
        
        # Case 2: Only normal exists
        elif os.path.isdir(feat_normal) and not os.path.isdir(feat_plus):
            has_stats = has_stats_folder(feat_normal)
            status = "✓ OK (has stats)" if has_stats else "⚠ No stats"
            print(f"{subject_name}/{run}: Only .feat exists - {status}")
        
        # Case 3: Only plus exists
        elif not os.path.isdir(feat_normal) and os.path.isdir(feat_plus):
            print(f"{subject_name}/{run}: Only +.feat exists")
            has_stats = has_stats_folder(feat_plus)
            if has_stats:
                if dry_run:
                    print(f"  → [DRY RUN] Would rename to {run}.feat")
                else:
                    print(f"  → Renaming to {run}.feat")
                    os.rename(feat_plus, feat_normal)
                print(f"  ✓ Fixed")
            else:
                print(f"  ⚠ WARNING: +.feat has no stats - manual check needed")
        
        # Case 4: Neither exists
        else:
            print(f"{subject_name}/{run}: No FEAT directories found")

# ============================================================================
# RUN FOR ALL SUBJECTS
# ============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Clean up duplicate FEAT directories",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python cleanup_feat_duplicates.py --design-path decoding_craving_model01_simple_tedana_set/tedana/SkewedGambling
  python cleanup_feat_duplicates.py --design-path decoding_outcome_model02_simple_tedana_set/tedana/SkewedGambling --dry-run
        """
    )
    
    parser.add_argument(
        "--design-path",
        required=True,
        help="Relative path from feats/ (e.g., decoding_craving_model01_simple_tedana_set/tedana/SkewedGambling) or absolute path"
    )
    
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Preview changes without actually modifying files"
    )
    
    args = parser.parse_args()
    
    # Determine if path is relative or absolute
    if os.path.isabs(args.design_path):
        feat_base = args.design_path
    else:
        feat_base = os.path.join(FEATS_ROOT, args.design_path)
    
    if not os.path.isdir(feat_base):
        print(f"ERROR: Directory does not exist: {feat_base}")
        return 1
    
    print("=" * 70)
    print("FEAT Cleanup Script")
    print("=" * 70)
    print(f"Base directory: {feat_base}")
    print(f"Mode: {'DRY RUN (no changes will be made)' if args.dry_run else 'LIVE (will modify files)'}")
    print("=" * 70)
    print()
    
    # Get all subject directories
    subjects = sorted([d for d in os.listdir(feat_base) 
                      if d.startswith("sub-") and os.path.isdir(os.path.join(feat_base, d))])
    
    if not subjects:
        print("No subject directories found!")
        return 1
    
    print(f"Found {len(subjects)} subjects: {', '.join(subjects)}\n")
    
    for subject in subjects:
        subject_dir = os.path.join(feat_base, subject)
        cleanup_feat_duplicates(subject_dir, dry_run=args.dry_run)
        print()
    
    print("=" * 70)
    if args.dry_run:
        print("DRY RUN complete. No changes were made.")
        print("Run without --dry-run to apply changes.")
    else:
        print("Cleanup complete!")
    print("=" * 70)
    
    return 0

if __name__ == "__main__":
    exit(main())