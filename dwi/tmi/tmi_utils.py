#!/usr/bin/env python3
"""
tmi_utils.py
Shared utilities for TMI (Tissue Microstructure Imaging) fitting pipeline.

Author:  Anastasios Dadiotis
Date:    April 2026
Project: Tiger

Handles:
  - DESIGNER output file discovery (DWI, bval, bvec, sigma, B1 bias field, brain mask)
  - B1-corrected noise map (sigma / biasfield) so sigma matches the DWI intensities
  - TMI command construction
  - Output directory management
  - Status tracking (skip completed subjects)
  - Per-subject command logging

This module contains no execution logic — it is imported by
run_tmi_interactive.py and submit_tmi_cpu.py.
"""

import glob
import os
import socket
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh
SIF_DIR = os.environ.get("SIF_DIR", "/path/to/containers")  # see config/paths.example.sh

# =============================================================================
#  CONFIGURATION — edit these paths for your project
# =============================================================================

# Input: DESIGNER preprocessed data
DESIGNER_DIR = f"{TIGER_ROOT}/data/derivatives/dwi/designer"

# Output: TMI parameter maps
TMI_DIR = f"{TIGER_ROOT}/data/derivatives/dwi/tmi"

# Singularity image (TMI is bundled with DESIGNER).
# v2.0.17 for ALL subjects (Nov 2026 rerun), whatever DESIGNER version made the DWI,
# so every subject is fitted with the same TMI code.
DESIGNER_SIF = f"{SIF_DIR}/designer2_v2.0.17.sif"

# Session
SESSION = "ses-S01"

# Conda environment
CONDA_ENV = "crnlenv"

# Singularity bind path
SINGULARITY_BIND = "/mnt/data:/mnt/data"

# SLURM configuration (for submit_tmi_cpu.py)
SLURM_PARTITION = "CPU"
SLURM_ACCOUNT = None          # set if your cluster requires --account
SLURM_TIME = "02:00:00"       # 2h (C01 test run took 8.5 min with 16 cores)
SLURM_MEM = "32G"
SLURM_CPUS = 16
SLURM_EXCLUDE = "node8,node22"   # node8: very slow; node22: no singularity installed

# TMI fitting parameters (from scanner protocol: Siemens Prisma 3T)
TMI_BSHAPE = "1"              # LTE only (bipolar diffusion scheme, beta=1.0)
TMI_ECHO_TIME = "80"          # TE in ms (confirmed from protocol PDF)
TMI_COMPARTMENTS = "IAS,EAS"  # two-compartment Standard Model (no free water)
TMI_N_CORES = 16              # parallelism for fitting

# =============================================================================
#  FILE DISCOVERY
# =============================================================================

def discover_subjects(subject_list: Optional[List[str]] = None) -> List[str]:
    """
    Return sorted subject IDs, either from an explicit list or, by default,
    every subject whose DESIGNER run finished (DESIGNER status.done exists).

    Parameters
    ----------
    subject_list : list of str, optional
        Explicit subject IDs (e.g., ['C01', 'G39']). If None, all DESIGNER-done subjects.

    Returns
    -------
    list of str
        Sorted subject IDs (without 'sub-' prefix).
    """
    if subject_list:
        return sorted(s.replace("sub-", "") for s in subject_list)
    done = glob.glob(os.path.join(DESIGNER_DIR, "sub-*", SESSION, "status.done"))
    return sorted(p.split(os.sep)[-3][4:] for p in done)


def find_designer_outputs(subject_id: str) -> Dict[str, str]:
    """
    Locate all DESIGNER output files needed for TMI fitting.

    Parameters
    ----------
    subject_id : str
        Subject ID without 'sub-' prefix (e.g., 'C01').

    Returns
    -------
    dict
        Keys: 'dwi', 'bval', 'bvec', 'noisemap' (DESIGNER copy, uncorrected),
              'sigma_raw', 'biasfield', 'mask' (all from the DESIGNER scratch dir),
              'noisemap_b1' (B1-corrected sigma, written by build_sigma_command
              into the TMI subject dir; used as TMI -sigma)
        Values: absolute file paths

    Raises
    ------
    FileNotFoundError
        If any required file is missing.
    """
    sub = f"sub-{subject_id}"
    base = os.path.join(DESIGNER_DIR, sub, SESSION)

    # DWI, bval, bvec — deterministic paths
    dwi = os.path.join(base, "dwi", f"{sub}_{SESSION}_desc-designer_dwi.nii.gz")
    bval = os.path.join(base, "dwi", f"{sub}_{SESSION}_desc-designer_dwi.bval")
    bvec = os.path.join(base, "dwi", f"{sub}_{SESSION}_desc-designer_dwi.bvec")

    # Noise map — deterministic path
    noisemap = os.path.join(base, "noisemap", f"{sub}_{SESSION}_desc-noisemap.nii.gz")

    # Mask, sigma and B1 bias field — inside the randomly-named scratch directory.
    # Exactly one scratch dir is required, so mask/sigma/biasfield come from the
    # same DESIGNER run as the DWI (a failed earlier run would leave a second one).
    scratch_pattern = os.path.join(base, "scratch", "designer-tmp-*")
    scratch_dirs = sorted(glob.glob(scratch_pattern))
    if len(scratch_dirs) != 1:
        raise FileNotFoundError(
            f"Expected exactly 1 DESIGNER scratch dir for {sub}, found "
            f"{len(scratch_dirs)}: {scratch_pattern}"
        )
    scratch = scratch_dirs[0]
    mask = os.path.join(scratch, "brain_mask.nii")
    sigma_raw = os.path.join(scratch, "sigma.nii")
    biasfield = os.path.join(scratch, "biasfield.mif")

    # Validate all files exist
    missing = []
    for label, path in [("DWI", dwi), ("bval", bval), ("bvec", bvec),
                        ("noisemap", noisemap), ("mask", mask),
                        ("sigma", sigma_raw), ("biasfield", biasfield)]:
        if not os.path.isfile(path):
            missing.append(f"  {label}: {path}")

    if missing:
        raise FileNotFoundError(
            f"Missing DESIGNER outputs for {sub}:\n" + "\n".join(missing)
        )

    noisemap_b1 = os.path.join(
        TMI_DIR, sub, SESSION, f"{sub}_{SESSION}_desc-noisemapB1corr.nii.gz"
    )

    return {
        "dwi": dwi,
        "bval": bval,
        "bvec": bvec,
        "noisemap": noisemap,
        "sigma_raw": sigma_raw,
        "biasfield": biasfield,
        "noisemap_b1": noisemap_b1,
        "mask": mask,
    }


# =============================================================================
#  STATUS TRACKING
# =============================================================================

def check_status(subject_id: str) -> bool:
    """
    Check if TMI fitting has already completed for a subject AND is up to date:
    status.done must be newer than the DESIGNER DWI it was fitted on.

    Parameters
    ----------
    subject_id : str
        Subject ID without 'sub-' prefix.

    Returns
    -------
    bool
        True if status.done exists and is newer than the DESIGNER DWI.
    """
    sub = f"sub-{subject_id}"
    status_file = os.path.join(TMI_DIR, sub, SESSION, "status.done")
    if not os.path.isfile(status_file):
        return False
    dwi = os.path.join(DESIGNER_DIR, sub, SESSION, "dwi", f"{sub}_{SESSION}_desc-designer_dwi.nii.gz")
    if os.path.isfile(dwi) and os.path.getmtime(dwi) > os.path.getmtime(status_file):
        print(f"  NOTE {sub}: TMI is older than the DESIGNER output -> will be re-fitted")
        return False
    return True


def write_status_done(subject_id: str, duration_seconds: float):
    """
    Write completion marker after successful TMI fitting.

    Parameters
    ----------
    subject_id : str
        Subject ID without 'sub-' prefix.
    duration_seconds : float
        Total runtime in seconds.
    """
    status_file = os.path.join(
        TMI_DIR, f"sub-{subject_id}", SESSION, "status.done"
    )
    with open(status_file, "w") as f:
        f.write(f"completed: {datetime.now().isoformat()}\n")
        f.write(f"hostname: {socket.gethostname()}\n")
        f.write(f"duration_seconds: {duration_seconds:.1f}\n")
        f.write(f"duration_minutes: {duration_seconds / 60:.1f}\n")


# =============================================================================
#  OUTPUT DIRECTORY SETUP
# =============================================================================

def setup_output_dirs(subject_id: str) -> Dict[str, str]:
    """
    Create TMI output directory tree for a subject.

    Parameters
    ----------
    subject_id : str
        Subject ID without 'sub-' prefix.

    Returns
    -------
    dict
        Keys: 'maps_dir', 'scratch_dir', 'subject_dir'
        Values: absolute paths (directories created on disk)
    """
    sub = f"sub-{subject_id}"
    subject_dir = os.path.join(TMI_DIR, sub, SESSION)
    maps_dir = os.path.join(subject_dir, "maps")
    scratch_dir = os.path.join(subject_dir, "scratch")

    os.makedirs(maps_dir, exist_ok=True)
    os.makedirs(scratch_dir, exist_ok=True)

    return {
        "subject_dir": subject_dir,
        "maps_dir": maps_dir,
        "scratch_dir": scratch_dir,
    }


def setup_logs_dir() -> str:
    """
    Create the shared SLURM logs directory.

    Returns
    -------
    str
        Path to logs directory.
    """
    logs_dir = os.path.join(TMI_DIR, "logs")
    os.makedirs(logs_dir, exist_ok=True)
    return logs_dir


# =============================================================================
#  COMMAND BUILDING
# =============================================================================

def build_sigma_command(files: Dict[str, str]) -> str:
    """
    Build the command that writes the B1-corrected noise map for TMI -sigma.

    DESIGNER estimates sigma in native intensity units (before -b1correct), but
    the final DWI is divided by the B1 bias field (and -normalize is a no-op for
    a single series). SMI uses sigma/S0, so sigma must be divided by the same
    bias field. This is the same operation DESIGNER v2.0.17 does internally
    (mrcalc sigma.nii biasfield.mif -div sigma_b1corr.nii); non-finite values
    (outside the head, where the bias field can be 0) are set to 0.
    Output strides follow sigma.nii, which match the final DWI.
    """
    return (
        f"singularity exec --bind {SINGULARITY_BIND} {DESIGNER_SIF} bash -c "
        f"'mrcalc -quiet {files['sigma_raw']} {files['biasfield']} -div - | "
        f"mrcalc -quiet - -finite - 0 -if {files['noisemap_b1']} -force'"
    )


def build_tmi_command(
    subject_id: str,
    files: Dict[str, str],
    dirs: Dict[str, str],
    n_cores: int = TMI_N_CORES,
) -> str:
    """
    Build the full singularity + TMI command string.

    Parameters
    ----------
    subject_id : str
        Subject ID without 'sub-' prefix.
    files : dict
        Output from find_designer_outputs().
    dirs : dict
        Output from setup_output_dirs().
    n_cores : int
        Number of CPU cores for parallel fitting.

    Returns
    -------
    str
        Complete command string ready for subprocess or SLURM script.
    """
    # Each entry is one logical line (flag + value kept together)
    cmd_lines = [
        f"singularity run --bind {SINGULARITY_BIND}",
        f"    {DESIGNER_SIF} tmi",
        # --- Fitting tiers ---
        # NOTE: no WMTI output — the -WMTI option is commented out in TMI
        # (v2.0.13 and v2.0.17); use DIPY's DKI-micro model if WMTI is needed
        "    -DTI -DKI -WDKI",
        # --- Outlier handling ---
        # -fit_constraints 0,0,0 is explicit because v2.0.13 defaults to 0,1,0
        # which would mask outliers that -akc_outliers should detect
        "    -akc_outliers -fit_constraints 0,0,0",
        # --- Standard Model ---
        "    -SMI",
        f"    -compartments {TMI_COMPARTMENTS}",
        f"    -sigma {files['noisemap_b1']}",
        # --- Acquisition parameters ---
        f"    -bshape {TMI_BSHAPE}",
        f"    -echo_time {TMI_ECHO_TIME}",
        # --- Mask and gradients ---
        f"    -mask {files['mask']}",
        f"    -fslbval {files['bval']}",
        f"    -fslbvec {files['bvec']}",
        # --- Resources and options ---
        f"    -n_cores {n_cores}",
        f"    -scratch {dirs['scratch_dir']}",
        "    -nocleanup -force",
        # --- Input and output (positional, must be last) ---
        f"    {files['dwi']}",
        f"    {dirs['maps_dir']}",
    ]

    return " \\\n".join(cmd_lines)


# =============================================================================
#  COMMAND LOGGING
# =============================================================================

def write_command_log(
    subject_id: str,
    dirs: Dict[str, str],
    files: Dict[str, str],
    cmd_string: str,
):
    """
    Write a per-subject log file with the full command and all parameters.

    Parameters
    ----------
    subject_id : str
        Subject ID without 'sub-' prefix.
    dirs : dict
        Output from setup_output_dirs().
    files : dict
        Output from find_designer_outputs().
    cmd_string : str
        The full command string.
    """
    sub = f"sub-{subject_id}"
    log_path = os.path.join(
        dirs["subject_dir"], f"{sub}_{SESSION}_tmi_command.txt"
    )

    with open(log_path, "w") as f:
        f.write(f"# TMI Fitting Command Log\n")
        f.write(f"# {'=' * 60}\n")
        f.write(f"# Subject:     {sub}\n")
        f.write(f"# Session:     {SESSION}\n")
        f.write(f"# Generated:   {datetime.now().isoformat()}\n")
        f.write(f"# Hostname:    {socket.gethostname()}\n")
        f.write(f"# SIF:         {DESIGNER_SIF}\n")
        f.write(f"#\n")
        f.write(f"# === Fitting Parameters ===\n")
        f.write(f"# Tiers:        DTI, DKI, WDKI, SMI (no WMTI: disabled in TMI)\n")
        f.write(f"# Compartments: {TMI_COMPARTMENTS}\n")
        f.write(f"# B-shape:      {TMI_BSHAPE} (LTE)\n")
        f.write(f"# Echo time:    {TMI_ECHO_TIME} ms\n")
        f.write(f"# Outliers:     -akc_outliers -fit_constraints 0,0,0\n")
        f.write(f"#\n")
        f.write(f"# === Input Files ===\n")
        f.write(f"# DWI:       {files['dwi']}\n")
        f.write(f"# bval:      {files['bval']}\n")
        f.write(f"# bvec:      {files['bvec']}\n")
        f.write(f"# Sigma:     {files['noisemap_b1']}\n")
        f.write(f"#            = {files['sigma_raw']}\n")
        f.write(f"#              / {files['biasfield']}\n")
        f.write(f"# Mask:      {files['mask']}\n")
        f.write(f"#\n")
        f.write(f"# === Output ===\n")
        f.write(f"# Maps dir:  {dirs['maps_dir']}\n")
        f.write(f"# Scratch:   {dirs['scratch_dir']}\n")
        f.write(f"# {'=' * 60}\n\n")
        f.write(build_sigma_command(files))
        f.write("\n\n")
        f.write(cmd_string)
        f.write("\n")


# =============================================================================
#  SUMMARY / VALIDATION
# =============================================================================

def print_subject_summary(subject_id: str, files: Dict[str, str]):
    """
    Print a concise summary of discovered files for a subject.

    Parameters
    ----------
    subject_id : str
        Subject ID without 'sub-' prefix.
    files : dict
        Output from find_designer_outputs().
    """
    sub = f"sub-{subject_id}"
    print(f"\n  {sub}")
    print(f"    DWI:      {os.path.basename(files['dwi'])}")
    print(f"    bval:     {os.path.basename(files['bval'])}")
    print(f"    bvec:     {os.path.basename(files['bvec'])}")
    print(f"    Sigma:    {os.path.basename(files['noisemap_b1'])} (sigma / B1 biasfield)")
    print(f"    Mask:     {files['mask']}")