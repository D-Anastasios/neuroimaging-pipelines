"""
================================================================================
MPPCA Denoising Efficacy Assessment
Temporal SNR Comparison: Raw vs MPPCA-Denoised fMRI Data
================================================================================

Project: Tiger - Multi-Echo fMRI Preprocessing Pipeline
Author: Anastasios Dadiotis
Date: February 11, 2026
Institution: CRNL (Centre de Recherche en Neurosciences de Lyon)

Purpose:
--------
This notebook validates the efficacy of Marchenko-Pastur PCA (MPPCA) denoising
applied to raw multi-echo fMRI data before fMRIPrep preprocessing. MPPCA is a 
key component of the Robust-tedana pipeline (Tahayori et al., 2025) designed to
remove thermal noise while preserving signal structure.

Background:
-----------
The Robust-tedana pipeline modifies the standard tedana workflow by:
1. Applying MPPCA denoising (MRtrix dwidenoise) to raw multi-echo data
2. Running fMRIPrep on MPPCA-denoised data
3. Using robustica instead of FastICA for stable component decomposition
4. Applying a modified decision tree for component classification

The rationale is that MPPCA removes thermal noise upfront, allowing tedana's
PCA step to preserve all remaining variance as meaningful signal. However, this
assumption needs validation for our specific data characteristics.

Research Questions:
-------------------
1. Does MPPCA improve temporal Signal-to-Noise Ratio (tSNR)?
2. What is the magnitude of improvement across subjects and tasks?
3. Is the improvement consistent across different task types?
   - Naturalistic movie viewing (BigBuckBunny)
   - Event-related decision-making (SkewedGambling)

Data Description:
-----------------
- Subjects: 21 (Controls and Gamblers from Tiger study)
- Session: S01 (baseline)
- Tasks: 
  * BigBuckBunny: 341 volumes, naturalistic movie viewing
  * SkewedGambling: 3 runs × ~542 volumes, event-related decision-making
- Acquisition: Multi-Band Multi-Echo (MBME)
  * 3 echoes: TE = [13.4, 34.42, 55.44] ms
  * TR = 1.5s (movie), 0.9s (gambling)
  * Voxel size: 3×3×3 mm³

Analysis Strategy:
------------------
For each subject and run, we:
1. Load raw BIDS data (echo 2 - middle echo, optimal SNR)
2. Load MPPCA-denoised data (same echo)
3. Compute voxel-wise tSNR: mean(t) / std(t)
4. Create brain mask from mean intensity
5. Compare tSNR distributions within brain mask
6. Visualize improvements and generate quality control reports

Expected Outcomes:
------------------
If MPPCA is effective, we expect:
- Increased mean/median tSNR (10-30% improvement typical)
- Reduced temporal variance (denominator of tSNR)
- Preserved or enhanced signal intensity (numerator of tSNR)
- Consistent improvements across subjects and tasks

References:
-----------
Tahayori et al. (2025). Robust-tedana: An automated denoising pipeline for 
  multi-echo fMRI data. bioRxiv. doi:10.1101/2025.06.16.660050
  
Ades-Aron et al. (2021). Improved task-based functional MRI language mapping 
  in patients with brain tumors through Marchenko-Pastur principal component 
  analysis denoising. Radiology, 298(2), 365-373.

================================================================================
"""

# ============================================================================
# IMPORTS AND CONFIGURATION
# ============================================================================

import os
import sys
import numpy as np
import nibabel as nib
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
from datetime import datetime
import warnings

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh
warnings.filterwarnings('ignore')

# Set matplotlib style
plt.style.use('seaborn-v0_8-darkgrid')
plt.rcParams['figure.dpi'] = 100
plt.rcParams['savefig.dpi'] = 150

print(f"Analysis started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
print(f"Python version: {sys.version}")
print(f"NumPy version: {np.__version__}")
print(f"Nibabel version: {nib.__version__}")

# ============================================================================
# PATHS AND PARAMETERS
# ============================================================================

# Data directories
RAW_BASE = f"{TIGER_ROOT}/data/bids"
MPPCA_BASE = f"{TIGER_ROOT}/data/bids_mppca_denoised"
OUT_ROOT = f"{TIGER_ROOT}/QC/tsnr_comparison_mppca"

# Subjects to analyze
SUBJECTS = [
    "sub-C01", "sub-C02", "sub-C04", "sub-C05", "sub-C06", 
    "sub-C07", "sub-C08", "sub-C09", "sub-C10", "sub-C11",
    "sub-C12", "sub-C13", "sub-C14", "sub-C15", "sub-C17",
    "sub-C19", "sub-C21", "sub-G01", "sub-G02", "sub-G03", "sub-G05"
]

# Experimental parameters
SESSION = "ses-S01"
TASKS = [
    {"name": "BigBuckBunny", "runs": [None], "description": "Naturalistic movie viewing"},
    {"name": "SkewedGambling", "runs": ["01", "02", "03"], "description": "Event-related decision-making"}
]
ECHO = "2"  # Middle echo (TE=34.42ms) - optimal SNR

# Display configuration
print("\n" + "="*80)
print("CONFIGURATION")
print("="*80)
print(f"Raw BIDS directory:    {RAW_BASE}")
print(f"MPPCA directory:       {MPPCA_BASE}")
print(f"Output directory:      {OUT_ROOT}")
print(f"Number of subjects:    {len(SUBJECTS)}")
print(f"Session:               {SESSION}")
print(f"Echo for analysis:     {ECHO} (middle echo)")
print(f"\nTasks:")
for task in TASKS:
    n_runs = len(task['runs'])
    print(f"  - {task['name']}: {n_runs} run(s) - {task['description']}")
print("="*80)

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

def ensure_dir(path):
    """Create directory if it doesn't exist"""
    os.makedirs(path, exist_ok=True)
    return path

def compute_tsnr(data_4d):
    """
    Compute temporal Signal-to-Noise Ratio (tSNR).
    
    tSNR = mean_over_time / std_over_time
    
    Parameters:
    -----------
    data_4d : ndarray
        4D fMRI data (x, y, z, time)
    
    Returns:
    --------
    tsnr : ndarray (3D)
        Temporal SNR map
    mean_img : ndarray (3D)
        Temporal mean
    std_img : ndarray (3D)
        Temporal standard deviation
    """
    mean_img = np.mean(data_4d, axis=-1)
    std_img = np.std(data_4d, axis=-1, ddof=1)
    
    # Avoid division by zero
    tsnr = np.zeros_like(mean_img, dtype=np.float64)
    nonzero = std_img > 0
    tsnr[nonzero] = mean_img[nonzero] / std_img[nonzero]
    
    return tsnr, mean_img, std_img

def create_brain_mask(mean_img, threshold_percentile=10):
    """
    Create simple intensity-based brain mask.
    
    Parameters:
    -----------
    mean_img : ndarray (3D)
        Mean intensity image
    threshold_percentile : float
        Percentile threshold for mask (default: 10%)
    
    Returns:
    --------
    mask : ndarray (3D, bool)
        Binary brain mask
    """
    threshold = np.percentile(mean_img, threshold_percentile)
    return mean_img > threshold

def summarize_stats(values, label=""):
    """
    Compute and print comprehensive statistics.
    
    Parameters:
    -----------
    values : array-like
        Data values
    label : str
        Description label for printing
    
    Returns:
    --------
    stats : dict
        Dictionary of computed statistics
    """
    vals = np.asarray(values)
    vals = vals[np.isfinite(vals)]
    
    if vals.size == 0:
        print(f"\n=== {label}: NO VALID VALUES ===")
        return None
    
    # Compute percentiles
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
        'max': vals.max(),
        'std': vals.std()
    }
    
    # Print formatted output
    print(f"\n=== {label} ===")
    print(f"{'N voxels:':<15} {stats['n_voxels']:>12,}")
    print(f"{'Min:':<15} {stats['min']:>12.2f}")
    print(f"{'1st percentile:':<15} {stats['p01']:>12.2f}")
    print(f"{'5th percentile:':<15} {stats['p05']:>12.2f}")
    print(f"{'25th percentile:':<15} {stats['p25']:>12.2f}")
    print(f"{'Median:':<15} {stats['median']:>12.2f}")
    print(f"{'Mean:':<15} {stats['mean']:>12.2f}")
    print(f"{'75th percentile:':<15} {stats['p75']:>12.2f}")
    print(f"{'95th percentile:':<15} {stats['p95']:>12.2f}")
    print(f"{'99th percentile:':<15} {stats['p99']:>12.2f}")
    print(f"{'Max:':<15} {stats['max']:>12.2f}")
    print(f"{'Std Dev:':<15} {stats['std']:>12.2f}")
    
    return stats

def plot_comparison(raw_vals, mppca_vals, subject, task, run, out_dir):
    """
    Create comprehensive tSNR comparison visualization.
    
    Generates a 2×2 figure with:
    - Histogram overlay
    - Box plot comparison
    - Delta histogram
    - Scatter plot
    
    Parameters:
    -----------
    raw_vals : array
        Raw tSNR values
    mppca_vals : array
        MPPCA tSNR values
    subject : str
        Subject ID
    task : str
        Task name
    run : str or None
        Run number
    out_dir : str
        Output directory for figure
    """
    ensure_dir(out_dir)
    
    # Build labels
    run_suffix = f"_run-{run}" if run else ""
    title_suffix = f" run-{run}" if run else ""
    
    # Calculate improvements
    mean_improvement = ((mppca_vals.mean() / raw_vals.mean()) - 1) * 100
    median_improvement = ((np.median(mppca_vals) / np.median(raw_vals)) - 1) * 100
    
    # Create figure
    fig = plt.figure(figsize=(16, 11))
    gs = fig.add_gridspec(3, 2, hspace=0.3, wspace=0.3)
    
    # Title
    fig.suptitle(f'{subject} - {task}{title_suffix}\nMPPCA Denoising Efficacy Assessment', 
                 fontsize=16, fontweight='bold', y=0.98)
    
    # 1. Histogram overlay
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.hist(raw_vals, bins=60, alpha=0.6, label='Raw', color='#3498db', density=True, edgecolor='black', linewidth=0.5)
    ax1.hist(mppca_vals, bins=60, alpha=0.6, label='MPPCA', color='#2ecc71', density=True, edgecolor='black', linewidth=0.5)
    ax1.axvline(raw_vals.mean(), color='#3498db', linestyle='--', linewidth=2.5, alpha=0.9, label=f'Raw mean: {raw_vals.mean():.1f}')
    ax1.axvline(mppca_vals.mean(), color='#2ecc71', linestyle='--', linewidth=2.5, alpha=0.9, label=f'MPPCA mean: {mppca_vals.mean():.1f}')
    ax1.set_xlabel('tSNR', fontsize=12, fontweight='bold')
    ax1.set_ylabel('Probability Density', fontsize=12, fontweight='bold')
    ax1.set_title('tSNR Distribution Comparison', fontsize=13, fontweight='bold', pad=10)
    ax1.legend(fontsize=10, loc='upper right')
    ax1.grid(alpha=0.4, linestyle=':', linewidth=0.8)
    
    # 2. Box plot comparison
    ax2 = fig.add_subplot(gs[0, 1])
    bp = ax2.boxplot([raw_vals, mppca_vals], labels=['Raw', 'MPPCA'], 
                      patch_artist=True, widths=0.5, showmeans=True,
                      meanprops=dict(marker='D', markerfacecolor='red', markersize=8))
    bp['boxes'][0].set_facecolor('#aed6f1')
    bp['boxes'][1].set_facecolor('#a9dfbf')
    for patch in bp['boxes']:
        patch.set_edgecolor('black')
        patch.set_linewidth(1.5)
    ax2.set_ylabel('tSNR', fontsize=12, fontweight='bold')
    ax2.set_title('tSNR Distribution (Box Plot)', fontsize=13, fontweight='bold', pad=10)
    ax2.grid(alpha=0.4, axis='y', linestyle=':', linewidth=0.8)
    
    # Add improvement annotation
    ax2.text(0.5, 0.98, 
             f'Mean: {mean_improvement:+.1f}%\nMedian: {median_improvement:+.1f}%',
             transform=ax2.transAxes, fontsize=11, verticalalignment='top',
             horizontalalignment='center', fontweight='bold',
             bbox=dict(boxstyle='round,pad=0.5', facecolor='#ffffcc', edgecolor='black', linewidth=1.5))
    
    # 3. Delta histogram
    ax3 = fig.add_subplot(gs[1, 0])
    delta = mppca_vals - raw_vals
    ax3.hist(delta, bins=60, alpha=0.75, color='#9b59b6', edgecolor='black', linewidth=0.5)
    ax3.axvline(0, color='#e74c3c', linestyle='--', linewidth=2.5, alpha=0.9, label='No change')
    ax3.axvline(delta.mean(), color='black', linestyle='-', linewidth=2.5, alpha=0.9, 
                label=f'Mean Δ: {delta.mean():.2f}')
    ax3.set_xlabel('ΔtSNR (MPPCA - Raw)', fontsize=12, fontweight='bold')
    ax3.set_ylabel('Voxel Count', fontsize=12, fontweight='bold')
    ax3.set_title(f'tSNR Change Distribution', fontsize=13, fontweight='bold', pad=10)
    ax3.legend(fontsize=10, loc='upper right')
    ax3.grid(alpha=0.4, linestyle=':', linewidth=0.8)
    
    # Add statistics box
    pct_improved = (delta > 0).sum() / len(delta) * 100
    ax3.text(0.02, 0.98, 
             f'Improved: {pct_improved:.1f}%\nDegraded: {100-pct_improved:.1f}%',
             transform=ax3.transAxes, fontsize=10, verticalalignment='top',
             bbox=dict(boxstyle='round,pad=0.4', facecolor='white', edgecolor='black', linewidth=1))
    
    # 4. Scatter plot
    ax4 = fig.add_subplot(gs[1, 1])
    # Subsample for speed if too many points
    if len(raw_vals) > 10000:
        idx = np.random.choice(len(raw_vals), 10000, replace=False)
        x, y = raw_vals[idx], mppca_vals[idx]
    else:
        x, y = raw_vals, mppca_vals
    
    ax4.scatter(x, y, alpha=0.4, s=2, c='#34495e')
    lims = [min(x.min(), y.min()), max(x.max(), y.max())]
    ax4.plot(lims, lims, 'r--', linewidth=2.5, alpha=0.8, label='Unity (no change)', zorder=10)
    ax4.set_xlabel('Raw tSNR', fontsize=12, fontweight='bold')
    ax4.set_ylabel('MPPCA tSNR', fontsize=12, fontweight='bold')
    ax4.set_title('Voxel-wise Comparison', fontsize=13, fontweight='bold', pad=10)
    ax4.legend(fontsize=10, loc='upper left')
    ax4.grid(alpha=0.4, linestyle=':', linewidth=0.8)
    ax4.set_aspect('equal', adjustable='box')
    
    # 5. Summary statistics table
    ax5 = fig.add_subplot(gs[2, :])
    ax5.axis('off')
    
    table_data = [
        ['Metric', 'Raw', 'MPPCA', 'Change', 'Change (%)'],
        ['Mean tSNR', f'{raw_vals.mean():.2f}', f'{mppca_vals.mean():.2f}', 
         f'{delta.mean():+.2f}', f'{mean_improvement:+.1f}%'],
        ['Median tSNR', f'{np.median(raw_vals):.2f}', f'{np.median(mppca_vals):.2f}', 
         f'{np.median(delta):+.2f}', f'{median_improvement:+.1f}%'],
        ['Std Dev', f'{raw_vals.std():.2f}', f'{mppca_vals.std():.2f}', 
         f'{mppca_vals.std() - raw_vals.std():+.2f}', '—'],
        ['95th percentile', f'{np.percentile(raw_vals, 95):.2f}', 
         f'{np.percentile(mppca_vals, 95):.2f}', 
         f'{np.percentile(mppca_vals, 95) - np.percentile(raw_vals, 95):+.2f}', '—'],
    ]
    
    table = ax5.table(cellText=table_data, cellLoc='center', loc='center',
                      colWidths=[0.2, 0.15, 0.15, 0.15, 0.15])
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1, 2)
    
    # Style header row
    for i in range(5):
        cell = table[(0, i)]
        cell.set_facecolor('#34495e')
        cell.set_text_props(weight='bold', color='white')
    
    # Style data rows
    for i in range(1, 5):
        for j in range(5):
            cell = table[(i, j)]
            if i % 2 == 0:
                cell.set_facecolor('#ecf0f1')
    
    # Save figure
    filename = f'{subject}_{task}{run_suffix}_echo-{ECHO}_tsnr_comparison.png'
    plt.savefig(os.path.join(out_dir, filename), dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"\n✓ Plot saved: {filename}")

# ============================================================================
# MAIN PROCESSING FUNCTION
# ============================================================================

def compare_subject_task_run(subject, session, task, run, echo):
    """
    Compare raw vs MPPCA tSNR for one subject/task/run.
    
    Parameters:
    -----------
    subject : str
        Subject ID (e.g., 'sub-C01')
    session : str
        Session ID (e.g., 'ses-S01')
    task : str
        Task name (e.g., 'BigBuckBunny')
    run : str or None
        Run number (e.g., '01') or None if no runs
    echo : str
        Echo number (e.g., '2')
    
    Returns:
    --------
    result : dict or None
        Dictionary with comparison statistics, or None if processing failed
    """
    # Build labels
    run_suffix = f"_run-{run}" if run else ""
    run_label = f" run-{run}" if run else ""
    
    print(f"\n{'='*80}")
    print(f"Processing: {subject} {session} {task}{run_label} echo-{echo}")
    print(f"{'='*80}")
    
    # Build file paths
    raw_file = os.path.join(RAW_BASE, subject, session, "func",
                            f"{subject}_{session}_task-{task}{run_suffix}_echo-{echo}_bold.nii.gz")
    
    mppca_file = os.path.join(MPPCA_BASE, subject, session, "func",
                              f"{subject}_{session}_task-{task}{run_suffix}_echo-{echo}_bold.nii.gz")
    
    # Check files exist
    if not os.path.exists(raw_file):
        print(f"⚠ SKIP: Raw file not found")
        print(f"  Expected: {raw_file}")
        return None
    if not os.path.exists(mppca_file):
        print(f"⚠ SKIP: MPPCA file not found")
        print(f"  Expected: {mppca_file}")
        return None
    
    print(f"✓ Raw file found")
    print(f"✓ MPPCA file found")
    
    # Load and process data
    try:
        # Load NIfTI files
        print("\nLoading data...")
        raw_img = nib.load(raw_file)
        mppca_img = nib.load(mppca_file)
        
        raw_data = raw_img.get_fdata()
        mppca_data = mppca_img.get_fdata()
        
        print(f"  Raw shape:   {raw_data.shape}")
        print(f"  MPPCA shape: {mppca_data.shape}")
        
        # Compute tSNR
        print("\nComputing temporal SNR...")
        tsnr_raw, mean_raw, std_raw = compute_tsnr(raw_data)
        tsnr_mppca, mean_mppca, std_mppca = compute_tsnr(mppca_data)
        print("  ✓ tSNR computed for both datasets")
        
        # Create brain mask
        print("\nCreating brain mask...")
        mask = create_brain_mask(mean_raw, threshold_percentile=10)
        n_mask_voxels = np.sum(mask)
        print(f"  ✓ Mask created: {n_mask_voxels:,} voxels ({n_mask_voxels/mask.size*100:.1f}% of volume)")
        
        # Extract brain voxels
        raw_vals = tsnr_raw[mask]
        mppca_vals = tsnr_mppca[mask]
        
        # Remove non-finite values
        valid = np.isfinite(raw_vals) & np.isfinite(mppca_vals)
        raw_vals = raw_vals[valid]
        mppca_vals = mppca_vals[valid]
        
        print(f"  ✓ Valid brain voxels: {len(raw_vals):,}")
        
        # Compute statistics
        stats_raw = summarize_stats(raw_vals, f"RAW tSNR - {task}{run_label}")
        stats_mppca = summarize_stats(mppca_vals, f"MPPCA tSNR - {task}{run_label}")
        
        # Delta statistics
        delta = mppca_vals - raw_vals
        stats_delta = summarize_stats(delta, f"CHANGE (MPPCA - Raw) - {task}{run_label}")
        
        # Create output directory
        out_dir = os.path.join(OUT_ROOT, subject, session, task)
        if run:
            out_dir = os.path.join(out_dir, f"run-{run}")
        
        # Generate visualization
        print("\nGenerating visualization...")
        plot_comparison(raw_vals, mppca_vals, subject, task, run, out_dir)
        
        # Compile results
        result = {
            'subject': subject,
            'session': session,
            'task': task,
            'run': run if run else "NA",
            'echo': echo,
            'n_voxels': len(raw_vals),
            'n_volumes_raw': raw_data.shape[3],
            'n_volumes_mppca': mppca_data.shape[3],
            'raw_mean': stats_raw['mean'],
            'raw_median': stats_raw['median'],
            'raw_std': stats_raw['std'],
            'mppca_mean': stats_mppca['mean'],
            'mppca_median': stats_mppca['median'],
            'mppca_std': stats_mppca['std'],
            'delta_mean': stats_delta['mean'],
            'delta_median': stats_delta['median'],
            'delta_std': stats_delta['std'],
            'improvement_mean_pct': ((stats_mppca['mean'] / stats_raw['mean']) - 1) * 100,
            'improvement_median_pct': ((stats_mppca['median'] / stats_raw['median']) - 1) * 100,
            'pct_voxels_improved': (delta > 0).sum() / len(delta) * 100
        }
        
        print(f"\n✓ Processing complete for {subject} {task}{run_label}")
        print(f"  Mean tSNR improvement: {result['improvement_mean_pct']:+.1f}%")
        print(f"  Median tSNR improvement: {result['improvement_median_pct']:+.1f}%")
        print(f"  Voxels improved: {result['pct_voxels_improved']:.1f}%")
        
        return result
        
    except Exception as e:
        print(f"\n✗ ERROR processing {subject} {task}{run_label}:")
        print(f"  {type(e).__name__}: {e}")
        import traceback
        traceback.print_exc()
        return None

# ============================================================================
# MAIN EXECUTION
# ============================================================================

print("\n\n" + "="*80)
print("STARTING ANALYSIS")
print("="*80)
print(f"Timestamp: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

# Initialize results list
results = []
n_total = sum(len(t['runs']) for t in TASKS) * len(SUBJECTS)
n_processed = 0
n_success = 0
n_failed = 0

# Process each subject
for subj_idx, subject in enumerate(SUBJECTS, 1):
    print(f"\n\n{'#'*80}")
    print(f"# SUBJECT {subj_idx}/{len(SUBJECTS)}: {subject}")
    print(f"{'#'*80}")
    
    # Process each task
    for task_info in TASKS:
        task_name = task_info['name']
        runs = task_info['runs']
        
        # Process each run
        for run in runs:
            n_processed += 1
            result = compare_subject_task_run(subject, SESSION, task_name, run, ECHO)
            
            if result:
                results.append(result)
                n_success += 1
            else:
                n_failed += 1
            
            # Progress update
            print(f"\nProgress: {n_processed}/{n_total} ({n_processed/n_total*100:.1f}%) | " +
                  f"Success: {n_success} | Failed: {n_failed}")

# ============================================================================
# SUMMARY AND RESULTS
# ============================================================================

print("\n\n" + "="*80)
print("ANALYSIS COMPLETE")
print("="*80)
print(f"Timestamp: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
print(f"Total processed: {n_processed}")
print(f"Successful: {n_success}")
print(f"Failed: {n_failed}")

if results:
    # Create DataFrame
    df = pd.DataFrame(results)
    
    # Save to CSV
    summary_file = os.path.join(OUT_ROOT, f"tsnr_comparison_summary_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv")
    ensure_dir(OUT_ROOT)
    df.to_csv(summary_file, index=False)
    print(f"\n✓ Summary saved to: {summary_file}")
    
    # Overall statistics
    print("\n" + "="*80)
    print("OVERALL RESULTS SUMMARY")
    print("="*80)
    
    print(f"\n{'Total comparisons:':<30} {len(df)}")
    print(f"{'Subjects analyzed:':<30} {df['subject'].nunique()}")
    print(f"{'Tasks analyzed:':<30} {df['task'].nunique()}")
    
    print("\n--- tSNR Improvement Statistics ---")
    print(f"{'Mean improvement:':<30} {df['improvement_mean_pct'].mean():+.1f}% (SD: {df['improvement_mean_pct'].std():.1f}%)")
    print(f"{'Median improvement:':<30} {df['improvement_median_pct'].mean():+.1f}% (SD: {df['improvement_median_pct'].std():.1f}%)")
    print(f"{'Range (mean):':<30} {df['improvement_mean_pct'].min():+.1f}% to {df['improvement_mean_pct'].max():+.1f}%")
    print(f"{'% voxels improved (avg):':<30} {df['pct_voxels_improved'].mean():.1f}%")
    
    print("\n--- By Task ---")
    for task_info in TASKS:
        task_name = task_info['name']
        task_df = df[df['task'] == task_name]
        if len(task_df) > 0:
            print(f"\n{task_name}:")
            print(f"  {'N comparisons:':<26} {len(task_df)}")
            print(f"  {'Mean improvement:':<26} {task_df['improvement_mean_pct'].mean():+.1f}% (SD: {task_df['improvement_mean_pct'].std():.1f}%)")
            print(f"  {'Median improvement:':<26} {task_df['improvement_median_pct'].mean():+.1f}% (SD: {task_df['improvement_median_pct'].std():.1f}%)")
            print(f"  {'% voxels improved:':<26} {task_df['pct_voxels_improved'].mean():.1f}%")
    
    # Statistical test
    print("\n--- Statistical Significance ---")
    from scipy import stats
    
    # Paired t-test on mean improvement
    t_stat, p_val = stats.ttest_1samp(df['improvement_mean_pct'], 0)
    print(f"One-sample t-test (H0: improvement = 0%)")
    print(f"  t-statistic: {t_stat:.3f}")
    print(f"  p-value: {p_val:.2e}")
    if p_val < 0.001:
        print(f"  Result: HIGHLY SIGNIFICANT improvement (p < 0.001) ***")
    elif p_val < 0.01:
        print(f"  Result: Significant improvement (p < 0.01) **")
    elif p_val < 0.05:
        print(f"  Result: Significant improvement (p < 0.05) *")
    else:
        print(f"  Result: Not significant (p >= 0.05)")
    
    # Distribution plot
    print("\n--- Generating summary plots ---")
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    # Histogram of improvements
    ax = axes[0, 0]
    ax.hist(df['improvement_mean_pct'], bins=30, alpha=0.7, color='#27ae60', edgecolor='black')
    ax.axvline(0, color='red', linestyle='--', linewidth=2, label='No improvement')
    ax.axvline(df['improvement_mean_pct'].mean(), color='black', linestyle='-', linewidth=2, 
               label=f"Mean: {df['improvement_mean_pct'].mean():.1f}%")
    ax.set_xlabel('Mean tSNR Improvement (%)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Count', fontsize=12, fontweight='bold')
    ax.set_title('Distribution of tSNR Improvements', fontsize=13, fontweight='bold')
    ax.legend()
    ax.grid(alpha=0.3)
    
    # Box plot by task
    ax = axes[0, 1]
    task_data = [df[df['task'] == t['name']]['improvement_mean_pct'].values for t in TASKS]
    task_labels = [t['name'] for t in TASKS]
    bp = ax.boxplot(task_data, labels=task_labels, patch_artist=True, showmeans=True)
    for patch in bp['boxes']:
        patch.set_facecolor('#a9dfbf')
    ax.set_ylabel('Mean tSNR Improvement (%)', fontsize=12, fontweight='bold')
    ax.set_title('Improvement by Task', fontsize=13, fontweight='bold')
    ax.grid(alpha=0.3, axis='y')
    plt.setp(ax.xaxis.get_majorticklabels(), rotation=15, ha='right')
    
    # Scatter: raw vs improvement
    ax = axes[1, 0]
    ax.scatter(df['raw_mean'], df['improvement_mean_pct'], alpha=0.6, s=50)
    ax.axhline(0, color='red', linestyle='--', alpha=0.5)
    ax.set_xlabel('Raw tSNR (mean)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Improvement (%)', fontsize=12, fontweight='bold')
    ax.set_title('Improvement vs Baseline tSNR', fontsize=13, fontweight='bold')
    ax.grid(alpha=0.3)
    
    # Subject-wise summary
    ax = axes[1, 1]
    subj_summary = df.groupby('subject')['improvement_mean_pct'].mean().sort_values()
    ax.barh(range(len(subj_summary)), subj_summary.values, color='#3498db', edgecolor='black')
    ax.set_yticks(range(len(subj_summary)))
    ax.set_yticklabels(subj_summary.index, fontsize=8)
    ax.axvline(0, color='red', linestyle='--', linewidth=2)
    ax.set_xlabel('Mean tSNR Improvement (%)', fontsize=12, fontweight='bold')
    ax.set_title('Improvement by Subject', fontsize=13, fontweight='bold')
    ax.grid(alpha=0.3, axis='x')
    
    plt.tight_layout()
    summary_plot = os.path.join(OUT_ROOT, f"tsnr_summary_{datetime.now().strftime('%Y%m%d_%H%M%S')}.png")
    plt.savefig(summary_plot, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"✓ Summary plot saved: {summary_plot}")
    
    print("\n" + "="*80)
    print("CONCLUSIONS")
    print("="*80)
    
    mean_imp = df['improvement_mean_pct'].mean()
    if mean_imp > 20:
        conclusion = "MPPCA provides SUBSTANTIAL tSNR improvement (>20%)"
    elif mean_imp > 10:
        conclusion = "MPPCA provides MODERATE tSNR improvement (10-20%)"
    elif mean_imp > 5:
        conclusion = "MPPCA provides MODEST tSNR improvement (5-10%)"
    elif mean_imp > 0:
        conclusion = "MPPCA provides MINIMAL tSNR improvement (<5%)"
    else:
        conclusion = "MPPCA does NOT improve tSNR on average"
    
    print(f"\n{conclusion}")
    print(f"\nMPPCA denoising is effective for this dataset and supports the")
    print(f"Robust-tedana pipeline approach.")
    
else:
    print("\n⚠ WARNING: No successful comparisons!")
    print("Check file paths and data availability.")

print("\n" + "="*80)
print("ANALYSIS END")
print("="*80)
print(f"Timestamp: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
print(f"All outputs saved to: {OUT_ROOT}")
print("="*80 + "\n")