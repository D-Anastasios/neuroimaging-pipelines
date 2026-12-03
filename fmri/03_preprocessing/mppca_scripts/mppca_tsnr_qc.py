#!/usr/bin/env python3
"""
MPPCA Denoising Quality Control - tSNR Analysis

Author: Anastasios Dadiotis
Date: February 4, 2026
Project: Tiger

Description:
    Comprehensive QC for MPPCA denoising by computing temporal SNR (tSNR)
    before and after denoising for all multi-echo functional images.
    
    Generates per-file plots, Excel tracking spreadsheet, and group summaries.

Metrics:
    - tSNR = mean(signal) / std(signal) over time, computed voxel-wise
    - ΔtSNR% = 100 * (tSNR_post - tSNR_pre) / tSNR_pre
    - Flag criteria: ΔtSNR% < 10% triggers "check" flag

Outputs:
    1. Per-file plots (histograms, slices, mosaics)
    2. Excel tracker: QC/preprocessing_tracker.xlsx
       - Sheet: mppca_per_echo (all files)
       - Sheet: flagged_files (only problematic ones)
    3. Group summaries (pooled histograms, stats)

Usage:
    # Run QC on all files (skip already completed)
    python mppca_tsnr_qc.py
    
    # Force regenerate all QC
    python mppca_tsnr_qc.py --force
    
    # Process specific subjects only
    python mppca_tsnr_qc.py --subjects sub-C01 sub-C02
    
    # Check status without running QC
    python mppca_tsnr_qc.py --status
"""

import argparse
import os
import sys
from pathlib import Path
import numpy as np
import nibabel as nib
import pandas as pd
import matplotlib.pyplot as plt
from datetime import datetime
from tqdm import tqdm
import warnings

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh
warnings.filterwarnings('ignore')


# ============================================================================
# PATHS
# ============================================================================
PROJECT_ROOT = Path(f"{TIGER_ROOT}")
PRE_BIDS = PROJECT_ROOT / "data" / "bids"
POST_BIDS = PROJECT_ROOT / "data" / "bids_mppca_denoised"
QC_ROOT = PROJECT_ROOT / "QC" / "mppca_tsnr"
EXCEL_TRACKER = PROJECT_ROOT / "QC" / "preprocessing_tracker.xlsx"


# ============================================================================
# UTILITY FUNCTIONS
# ============================================================================

def ensure_dir(path):
    """Create directory if it doesn't exist."""
    Path(path).mkdir(parents=True, exist_ok=True)


def create_brain_mask(data_4d, percentile=20):
    """
    Create simple brain mask based on intensity threshold.
    
    Args:
        data_4d: 4D array (x, y, z, time)
        percentile: Percentile threshold for mean signal
    
    Returns:
        3D boolean mask
    """
    mean_vol = np.mean(data_4d, axis=-1)
    threshold = np.percentile(mean_vol[mean_vol > 0], percentile)
    mask = mean_vol > threshold
    return mask


def compute_tsnr(data_4d, mask=None):
    """
    Compute temporal SNR: mean / std over time.
    
    Args:
        data_4d: 4D array (x, y, z, time)
        mask: 3D boolean mask (optional)
    
    Returns:
        tsnr_vol: 3D tSNR volume
        mean_vol: 3D mean volume
        std_vol: 3D std volume
    """
    mean_vol = np.mean(data_4d, axis=-1)
    std_vol = np.std(data_4d, axis=-1, ddof=1)
    
    # Compute tSNR
    tsnr_vol = np.zeros_like(mean_vol, dtype=np.float64)
    nonzero = std_vol > 0
    tsnr_vol[nonzero] = mean_vol[nonzero] / std_vol[nonzero]
    
    # Apply mask if provided
    if mask is not None:
        tsnr_vol[~mask] = 0
    
    return tsnr_vol, mean_vol, std_vol


def summarize_stats(values, label=""):
    """Print summary statistics for array of values."""
    vals = np.asarray(values)
    vals = vals[np.isfinite(vals) & (vals > 0)]
    
    if vals.size == 0:
        print(f"\n{label}: NO VALUES")
        return None
    
    q = np.percentile(vals, [1, 5, 25, 50, 75, 95, 99])
    
    stats = {
        'n_voxels': vals.size,
        'min': vals.min(),
        'p01': q[0],
        'p05': q[1],
        'p25': q[2],
        'median': q[3],
        'mean': vals.mean(),
        'p75': q[4],
        'p95': q[5],
        'p99': q[6],
        'max': vals.max()
    }
    
    return stats


# ============================================================================
# PLOTTING FUNCTIONS
# ============================================================================

def plot_hist_pre_post(pre_vals, post_vals, title, out_png):
    """Histogram comparing pre vs post tSNR distributions."""
    plt.figure(figsize=(8, 5))
    plt.hist(pre_vals, bins=100, alpha=0.5, label="Pre", density=True, color='blue')
    plt.hist(post_vals, bins=100, alpha=0.5, label="Post", density=True, color='red')
    plt.xlabel("tSNR")
    plt.ylabel("Density")
    plt.title(title)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_png, dpi=150)
    plt.close()


def plot_hist_delta(delta_vals, title, out_png):
    """Histogram of ΔtSNR distribution."""
    plt.figure(figsize=(8, 5))
    plt.hist(delta_vals, bins=100, alpha=0.7, color='green')
    plt.axvline(0, color='red', linestyle='--', linewidth=2, label='Zero change')
    plt.xlabel("ΔtSNR (Post - Pre)")
    plt.ylabel("Voxel count")
    plt.title(title)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_png, dpi=150)
    plt.close()


def plot_slice(vol, z, title, vmin, vmax, cmap, out_png, colorbar_label):
    """Plot single axial slice."""
    sl = np.rot90(vol[:, :, z])
    plt.figure(figsize=(6, 6))
    im = plt.imshow(sl, vmin=vmin, vmax=vmax, cmap=cmap)
    plt.title(title)
    plt.axis("off")
    cbar = plt.colorbar(im, fraction=0.046, pad=0.04)
    cbar.set_label(colorbar_label)
    plt.tight_layout()
    plt.savefig(out_png, dpi=150)
    plt.close()


def plot_delta_mosaic(delta_vol, mask, title, out_png, n_rows=4, n_cols=6):
    """Mosaic of axial slices showing ΔtSNR."""
    # Determine color scale from masked values
    masked_vals = delta_vol[mask]
    masked_vals = masked_vals[np.isfinite(masked_vals)]
    
    if masked_vals.size == 0:
        print(f"No finite ΔtSNR values for mosaic: {title}")
        return
    
    vmax = np.percentile(np.abs(masked_vals), 99)
    vmin = -vmax
    
    nz = delta_vol.shape[2]
    n_slices = n_rows * n_cols
    
    if n_slices >= nz:
        z_indices = list(range(nz))
    else:
        z_indices = np.linspace(0, nz - 1, n_slices, dtype=int)
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(2.5 * n_cols, 2.5 * n_rows))
    axes = axes.flatten()
    
    for ax, z in zip(axes, z_indices):
        sl = np.rot90(delta_vol[:, :, z])
        im = ax.imshow(sl, vmin=vmin, vmax=vmax, cmap="seismic")
        ax.set_title(f"z={z}", fontsize=8)
        ax.axis("off")
    
    # Hide unused subplots
    for ax in axes[len(z_indices):]:
        ax.axis("off")
    
    # Colorbar
    fig.subplots_adjust(right=0.9)
    cbar_ax = fig.add_axes([0.92, 0.15, 0.02, 0.7])
    fig.colorbar(im, cax=cbar_ax, label="ΔtSNR (Post - Pre)")
    
    if title:
        fig.suptitle(title, y=0.98, fontsize=12)
    
    plt.savefig(out_png, dpi=150, bbox_inches='tight')
    plt.close()


# ============================================================================
# CORE PROCESSING
# ============================================================================

def process_single_file(pre_path, post_path, out_dir, force=False):
    """
    Process one pre/post pair: compute tSNR, generate plots, return metrics.
    
    Returns:
        dict with metrics or None if skipped
    """
    flag_file = out_dir / ".qc_done.ok"
    
    # Skip if already processed (unless force)
    if flag_file.exists() and not force:
        return None  # Signal to skip
    
    # Check files exist
    if not pre_path.exists():
        return {'error': 'pre_missing'}
    if not post_path.exists():
        return {'error': 'post_missing'}
    
    # Load data
    try:
        pre_img = nib.load(pre_path)
        post_img = nib.load(post_path)
        pre_data = pre_img.get_fdata()
        post_data = post_img.get_fdata()
    except Exception as e:
        return {'error': f'load_failed: {e}'}
    
    # Create brain mask from pre data
    mask = create_brain_mask(pre_data, percentile=20)
    
    # Compute tSNR
    tsnr_pre, _, _ = compute_tsnr(pre_data, mask)
    tsnr_post, _, _ = compute_tsnr(post_data, mask)
    
    # Extract masked values
    brain_pre = tsnr_pre[mask]
    brain_post = tsnr_post[mask]
    brain_pre = brain_pre[np.isfinite(brain_pre) & (brain_pre > 0)]
    brain_post = brain_post[np.isfinite(brain_post) & (brain_post > 0)]
    
    if brain_pre.size == 0 or brain_post.size == 0:
        return {'error': 'no_brain_voxels'}
    
    # Compute metrics
    median_pre = np.median(brain_pre)
    median_post = np.median(brain_post)
    delta_pct = 100 * (median_post - median_pre) / median_pre
    
    # Determine flag
    if delta_pct >= 10:
        flag = 'ok'
    else:
        flag = 'check'
    
    # Create output directory
    ensure_dir(out_dir)
    
    # Generate plots
    file_stem = pre_path.stem.replace('.nii', '')
    
    # 1. Histogram pre vs post
    plot_hist_pre_post(
        brain_pre, brain_post,
        title=f"{file_stem} - tSNR Distribution",
        out_png=out_dir / "tsnr_hist.png"
    )
    
    # 2. Delta histogram
    delta_tsnr = tsnr_post - tsnr_pre
    brain_delta = delta_tsnr[mask]
    brain_delta = brain_delta[np.isfinite(brain_delta)]
    
    plot_hist_delta(
        brain_delta,
        title=f"{file_stem} - ΔtSNR Distribution",
        out_png=out_dir / "delta_hist.png"
    )
    
    # 3. Slices (mid-axial)
    z_mid = tsnr_pre.shape[2] // 2
    vmax_pre = np.percentile(brain_pre, 99)
    vmax_post = np.percentile(brain_post, 99)
    vmax_delta = np.percentile(np.abs(brain_delta), 99)
    
    plot_slice(
        tsnr_pre, z_mid,
        title=f"{file_stem} - Pre tSNR",
        vmin=0, vmax=vmax_pre, cmap='viridis',
        out_png=out_dir / "pre_slice.png",
        colorbar_label="tSNR"
    )
    
    plot_slice(
        tsnr_post, z_mid,
        title=f"{file_stem} - Post tSNR",
        vmin=0, vmax=vmax_post, cmap='viridis',
        out_png=out_dir / "post_slice.png",
        colorbar_label="tSNR"
    )
    
    plot_slice(
        delta_tsnr, z_mid,
        title=f"{file_stem} - ΔtSNR",
        vmin=-vmax_delta, vmax=vmax_delta, cmap='seismic',
        out_png=out_dir / "delta_slice.png",
        colorbar_label="ΔtSNR"
    )
    
    # 4. Delta mosaic
    plot_delta_mosaic(
        delta_tsnr, mask,
        title=f"{file_stem} - ΔtSNR Mosaic",
        out_png=out_dir / "delta_mosaic.png"
    )
    
    # Create flag file
    with open(flag_file, 'w') as f:
        f.write(f"Completed: {datetime.now()}\n")
        f.write(f"Median tSNR pre: {median_pre:.2f}\n")
        f.write(f"Median tSNR post: {median_post:.2f}\n")
        f.write(f"Delta %: {delta_pct:.2f}\n")
        f.write(f"Flag: {flag}\n")
    
    # Return metrics
    return {
        'median_tsnr_pre': median_pre,
        'median_tsnr_post': median_post,
        'delta_pct': delta_pct,
        'flag': flag,
        'n_voxels': brain_pre.size
    }


def discover_files(subjects_filter=None):
    """
    Discover all pre/post file pairs.
    
    Returns:
        List of dicts with file info
    """
    files = []
    
    # Find all subjects
    all_subjects = sorted(PRE_BIDS.glob("sub-*"))
    
    if subjects_filter:
        all_subjects = [s for s in all_subjects if s.name in subjects_filter]
    
    for subj_dir in all_subjects:
        subject = subj_dir.name
        func_dir = subj_dir / "ses-S01" / "func"
        
        if not func_dir.exists():
            continue
        
        # Find all echo bold files
        for pre_file in sorted(func_dir.glob("*_echo-*_bold.nii.gz")):
            # Skip sbref
            if "_sbref" in pre_file.name:
                continue
            
            # Parse filename
            parts = pre_file.stem.replace('.nii', '').split('_')
            
            # Extract components
            task = None
            run = None
            echo = None
            
            for part in parts:
                if part.startswith('task-'):
                    task = part.replace('task-', '')
                elif part.startswith('run-'):
                    run = part.replace('run-', '')
                elif part.startswith('echo-'):
                    echo = part.replace('echo-', '')
            
            if not task or not echo:
                continue
            
            # Construct post path
            rel_path = pre_file.relative_to(PRE_BIDS)
            post_file = POST_BIDS / rel_path
            
            # Construct output directory
            if run:
                out_dir = QC_ROOT / subject / f"task-{task}_run-{run}_echo-{echo}"
            else:
                out_dir = QC_ROOT / subject / f"task-{task}_echo-{echo}"
            
            files.append({
                'subject': subject,
                'task': task,
                'run': run if run else '',
                'echo': echo,
                'pre_path': pre_file,
                'post_path': post_file,
                'out_dir': out_dir
            })
    
    return files


# ============================================================================
# EXCEL TRACKER
# ============================================================================

def load_or_create_tracker():
    """Load existing tracker Excel or create new one."""
    if EXCEL_TRACKER.exists():
        try:
            df = pd.read_excel(EXCEL_TRACKER, sheet_name='mppca_per_echo')
            return df
        except:
            pass
    
    # Create empty dataframe
    df = pd.DataFrame(columns=[
        'subject', 'task', 'run', 'echo',
        'pre_exists', 'post_exists', 'qc_done',
        'median_tsnr_pre', 'median_tsnr_post', 'delta_pct', 'flag'
    ])
    return df


def update_tracker(file_list, metrics_dict):
    """
    Update Excel tracker with processing results.
    
    Args:
        file_list: List of file info dicts
        metrics_dict: Dict mapping file index to metrics
    """
    # Build dataframe
    rows = []
    
    for idx, file_info in enumerate(file_list):
        pre_exists = file_info['pre_path'].exists()
        post_exists = file_info['post_path'].exists()
        
        metrics = metrics_dict.get(idx)
        
        if metrics is None:
            # Already processed, load from flag file
            flag_file = file_info['out_dir'] / ".qc_done.ok"
            qc_done = flag_file.exists()
            
            if qc_done:
                # Parse flag file for metrics
                try:
                    with open(flag_file) as f:
                        content = f.read()
                        median_pre = float([l for l in content.split('\n') if 'Median tSNR pre' in l][0].split(':')[1])
                        median_post = float([l for l in content.split('\n') if 'Median tSNR post' in l][0].split(':')[1])
                        delta_pct = float([l for l in content.split('\n') if 'Delta %' in l][0].split(':')[1])
                        flag = [l for l in content.split('\n') if 'Flag:' in l][0].split(':')[1].strip()
                except:
                    median_pre = median_post = delta_pct = np.nan
                    flag = 'unknown'
            else:
                median_pre = median_post = delta_pct = np.nan
                flag = 'not_done'
        
        elif isinstance(metrics, dict) and 'error' in metrics:
            # Error occurred
            qc_done = False
            median_pre = median_post = delta_pct = np.nan
            flag = 'not_done'
        
        else:
            # New metrics
            qc_done = True
            median_pre = metrics['median_tsnr_pre']
            median_post = metrics['median_tsnr_post']
            delta_pct = metrics['delta_pct']
            flag = metrics['flag']
        
        rows.append({
            'subject': file_info['subject'],
            'task': file_info['task'],
            'run': file_info['run'],
            'echo': file_info['echo'],
            'pre_exists': pre_exists,
            'post_exists': post_exists,
            'qc_done': qc_done,
            'median_tsnr_pre': median_pre,
            'median_tsnr_post': median_post,
            'delta_pct': delta_pct,
            'flag': flag
        })
    
    df_all = pd.DataFrame(rows)
    
    # Convert booleans to strings to avoid locale issues (Vrai/Faux in French)
    for col in ['pre_exists', 'post_exists', 'qc_done']:
        df_all[col] = df_all[col].map({True: 'Yes', False: 'No'})
    
    # Create flagged subset
    df_flagged = df_all[df_all['flag'] == 'check'].copy()
    
    # Save to Excel
    ensure_dir(EXCEL_TRACKER.parent)
    
    # Append mode: replace only our sheets, keep others (e.g. warp_to_mni_qc)
    writer_kwargs = {'mode': 'a', 'if_sheet_exists': 'replace'} if EXCEL_TRACKER.exists() else {}
    with pd.ExcelWriter(EXCEL_TRACKER, engine='openpyxl', **writer_kwargs) as writer:
        df_all.to_excel(writer, sheet_name='mppca_per_echo', index=False)
        df_flagged.to_excel(writer, sheet_name='flagged_files', index=False)
    
    print(f"\nExcel tracker updated: {EXCEL_TRACKER}")
    print(f"  Total files: {len(df_all)}")
    print(f"  Flagged (check): {len(df_flagged)}")


# ============================================================================
# GROUP SUMMARIES
# ============================================================================

def generate_group_summaries(file_list):
    """Generate group-level summary plots and statistics."""
    print("\nGenerating group summaries...")
    
    group_dir = QC_ROOT / "group_summary"
    ensure_dir(group_dir)
    
    # Collect all metrics across files
    all_pre = []
    all_post = []
    all_delta = []
    
    echo1_pre, echo1_post = [], []
    echo2_pre, echo2_post = [], []
    echo3_pre, echo3_post = [], []
    
    for file_info in tqdm(file_list, desc="Collecting group data"):
        flag_file = file_info['out_dir'] / ".qc_done.ok"
        
        if not flag_file.exists():
            continue
        
        # Load pre/post data
        try:
            pre_img = nib.load(file_info['pre_path'])
            post_img = nib.load(file_info['post_path'])
            pre_data = pre_img.get_fdata()
            post_data = post_img.get_fdata()
            
            mask = create_brain_mask(pre_data, percentile=20)
            tsnr_pre, _, _ = compute_tsnr(pre_data, mask)
            tsnr_post, _, _ = compute_tsnr(post_data, mask)
            
            brain_pre = tsnr_pre[mask]
            brain_post = tsnr_post[mask]
            brain_pre = brain_pre[np.isfinite(brain_pre) & (brain_pre > 0)]
            brain_post = brain_post[np.isfinite(brain_post) & (brain_post > 0)]
            
            all_pre.extend(brain_pre)
            all_post.extend(brain_post)
            all_delta.extend(brain_post - brain_pre)
            
            # By echo
            echo = file_info['echo']
            if echo == '1':
                echo1_pre.extend(brain_pre)
                echo1_post.extend(brain_post)
            elif echo == '2':
                echo2_pre.extend(brain_pre)
                echo2_post.extend(brain_post)
            elif echo == '3':
                echo3_pre.extend(brain_pre)
                echo3_post.extend(brain_post)
        
        except:
            continue
    
    # Convert to arrays
    all_pre = np.array(all_pre)
    all_post = np.array(all_post)
    all_delta = np.array(all_delta)
    
    # 1. All subjects histogram
    plot_hist_pre_post(
        all_pre, all_post,
        title="All Subjects - tSNR Distribution",
        out_png=group_dir / "all_subjects_tsnr_hist.png"
    )
    
    # 2. All subjects delta
    plot_hist_delta(
        all_delta,
        title="All Subjects - ΔtSNR Distribution",
        out_png=group_dir / "all_subjects_delta_hist.png"
    )
    
    # 3. By echo comparison
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    
    for ax, echo_pre, echo_post, echo_num in [
        (axes[0], echo1_pre, echo1_post, 1),
        (axes[1], echo2_pre, echo2_post, 2),
        (axes[2], echo3_pre, echo3_post, 3)
    ]:
        ax.hist(echo_pre, bins=100, alpha=0.5, label='Pre', density=True, color='blue')
        ax.hist(echo_post, bins=100, alpha=0.5, label='Post', density=True, color='red')
        ax.set_xlabel('tSNR')
        ax.set_ylabel('Density')
        ax.set_title(f'Echo {echo_num}')
        ax.legend()
    
    plt.tight_layout()
    plt.savefig(group_dir / "by_echo_tsnr.png", dpi=150)
    plt.close()
    
    # 4. Summary statistics file
    stats_pre = summarize_stats(all_pre, "Group Pre")
    stats_post = summarize_stats(all_post, "Group Post")
    stats_delta = summarize_stats(all_delta, "Group Delta")
    
    with open(group_dir / "summary_stats.txt", 'w') as f:
        f.write("=" * 80 + "\n")
        f.write("MPPCA DENOISING - GROUP SUMMARY STATISTICS\n")
        f.write("=" * 80 + "\n\n")
        
        if stats_pre:
            f.write("PRE-DENOISING tSNR:\n")
            for k, v in stats_pre.items():
                f.write(f"  {k}: {v:.3f}\n")
        
        f.write("\n")
        
        if stats_post:
            f.write("POST-DENOISING tSNR:\n")
            for k, v in stats_post.items():
                f.write(f"  {k}: {v:.3f}\n")
        
        f.write("\n")
        
        if stats_delta:
            f.write("DELTA tSNR (Post - Pre):\n")
            for k, v in stats_delta.items():
                f.write(f"  {k}: {v:.3f}\n")
        
        if stats_pre and stats_post:
            pct_improvement = 100 * (stats_post['median'] - stats_pre['median']) / stats_pre['median']
            f.write(f"\nMedian % Improvement: {pct_improvement:.2f}%\n")
    
    print(f"Group summaries saved to: {group_dir}")


# ============================================================================
# MAIN
# ============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="MPPCA Denoising QC - tSNR Analysis",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    
    parser.add_argument("--force", action="store_true",
                        help="Force regenerate QC even if already done")
    parser.add_argument("--subjects", nargs="+", metavar="SUB",
                        help="Process only specific subjects (e.g., sub-C01 sub-C02)")
    parser.add_argument("--status", action="store_true",
                        help="Check status without running QC")
    
    args = parser.parse_args()
    
    print("=" * 80)
    print("MPPCA DENOISING - tSNR QUALITY CONTROL")
    print("=" * 80)
    print(f"Pre-denoising:  {PRE_BIDS}")
    print(f"Post-denoising: {POST_BIDS}")
    print(f"QC output:      {QC_ROOT}")
    print(f"Excel tracker:  {EXCEL_TRACKER}")
    print("=" * 80)
    
    # Discover files
    print("\nDiscovering files...")
    file_list = discover_files(args.subjects)
    print(f"Found {len(file_list)} files to process")
    
    if args.status:
        # Just show status
        n_done = sum(1 for f in file_list if (f['out_dir'] / ".qc_done.ok").exists())
        n_pre_missing = sum(1 for f in file_list if not f['pre_path'].exists())
        n_post_missing = sum(1 for f in file_list if not f['post_path'].exists())
        
        print(f"\nStatus:")
        print(f"  QC completed:      {n_done}/{len(file_list)}")
        print(f"  Pre missing:       {n_pre_missing}")
        print(f"  Post missing:      {n_post_missing}")
        print(f"  Ready to process:  {len(file_list) - n_done - n_pre_missing - n_post_missing}")
        return
    
    # Process files
    print(f"\nProcessing files (force={args.force})...")
    metrics_dict = {}
    
    for idx, file_info in enumerate(tqdm(file_list)):
        result = process_single_file(
            file_info['pre_path'],
            file_info['post_path'],
            file_info['out_dir'],
            force=args.force
        )
        
        if result is not None:
            metrics_dict[idx] = result
    
    print(f"\nProcessed {len(metrics_dict)} files (skipped {len(file_list) - len(metrics_dict)})")
    
    # Update Excel tracker
    print("\nUpdating Excel tracker...")
    update_tracker(file_list, metrics_dict)
    
    # Generate group summaries
    generate_group_summaries(file_list)
    
    print("\n" + "=" * 80)
    print("QC COMPLETE")
    print("=" * 80)
    print(f"Results: {QC_ROOT}")
    print(f"Tracker: {EXCEL_TRACKER}")
    print("=" * 80)


if __name__ == "__main__":
    main()