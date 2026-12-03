#!/usr/bin/env python3
"""
noddi_utils.py
Shared utilities for NODDI fitting via AMICO.

Author:  Anastasios Dadiotis
Date:    April 2026
Project: Tiger

Handles:
  - DESIGNER output file discovery (DWI, bval, bvec, brain mask)
  - AMICO scheme file generation from FSL bval/bvec
  - NODDI model fitting via AMICO
  - Output directory management
  - Status tracking (skip completed subjects)
  - Per-subject command logging

This module contains no execution logic — it is imported by
run_noddi_interactive.py and submit_noddi_cpu.py.
"""

import glob
import os
import shutil
import socket
import time
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

# =============================================================================
#  CONFIGURATION — edit these paths for your project
# =============================================================================

# Input: DESIGNER preprocessed data
DESIGNER_DIR = f"{TIGER_ROOT}/data/derivatives/dwi/designer"

# Output: NODDI parameter maps
NODDI_DIR = f"{TIGER_ROOT}/data/derivatives/dwi/noddi"

# Session
SESSION = "ses-S01"

# Conda environment
CONDA_ENV = "crnlenv"

# SLURM configuration (for submit_noddi_cpu.py)
SLURM_PARTITION = "CPU"
SLURM_ACCOUNT = None
SLURM_TIME = "02:00:00"
SLURM_MEM = "16G"
SLURM_CPUS = 1               # AMICO is single-threaded
SLURM_EXCLUDE = "node8,node22"   # node8: very slow; node22: no singularity installed

# =============================================================================
#  FILE DISCOVERY
# =============================================================================

def discover_subjects(subject_list: Optional[List[str]] = None) -> List[str]:
    """
    Return sorted subject IDs, either from an explicit list or, by default,
    every subject whose DESIGNER run finished (DESIGNER status.done exists).
    """
    if subject_list:
        return sorted(s.replace("sub-", "") for s in subject_list)
    done = glob.glob(os.path.join(DESIGNER_DIR, "sub-*", SESSION, "status.done"))
    return sorted(p.split(os.sep)[-3][4:] for p in done)


def find_designer_outputs(subject_id: str) -> Dict[str, str]:
    """
    Locate all DESIGNER output files needed for NODDI fitting.

    Parameters
    ----------
    subject_id : str
        Subject ID without 'sub-' prefix (e.g., 'C01').

    Returns
    -------
    dict
        Keys: 'dwi', 'bval', 'bvec', 'mask'
        Values: absolute file paths

    Raises
    ------
    FileNotFoundError
        If any required file is missing.
    """
    sub = f"sub-{subject_id}"
    base = os.path.join(DESIGNER_DIR, sub, SESSION)

    dwi = os.path.join(base, "dwi", f"{sub}_{SESSION}_desc-designer_dwi.nii.gz")
    bval = os.path.join(base, "dwi", f"{sub}_{SESSION}_desc-designer_dwi.bval")
    bvec = os.path.join(base, "dwi", f"{sub}_{SESSION}_desc-designer_dwi.bvec")

    # Brain mask — inside the randomly-named scratch directory. Exactly one
    # scratch dir is required, so the mask comes from the same run as the DWI.
    scratch_pattern = os.path.join(base, "scratch", "designer-tmp-*")
    scratch_dirs = sorted(glob.glob(scratch_pattern))
    if len(scratch_dirs) != 1:
        raise FileNotFoundError(
            f"Expected exactly 1 DESIGNER scratch dir for {sub}, found "
            f"{len(scratch_dirs)}: {scratch_pattern}"
        )
    mask = os.path.join(scratch_dirs[0], "brain_mask.nii")

    missing = []
    for label, path in [("DWI", dwi), ("bval", bval), ("bvec", bvec), ("mask", mask)]:
        if not os.path.isfile(path):
            missing.append(f"  {label}: {path}")

    if missing:
        raise FileNotFoundError(
            f"Missing DESIGNER outputs for {sub}:\n" + "\n".join(missing)
        )

    return {
        "dwi": dwi,
        "bval": bval,
        "bvec": bvec,
        "mask": mask,
    }


# =============================================================================
#  SCHEME FILE GENERATION
# =============================================================================

def generate_scheme_file(bval_path: str, bvec_path: str, scheme_path: str):
    """
    Convert FSL-format bval/bvec files to AMICO scheme file.

    AMICO scheme format: each row is one volume with columns:
        gx  gy  gz  b-value (in s/mm^2, scaled to ms/um^2 by dividing by 1000)

    The scheme file uses the STEJSKALTANNER format expected by AMICO.

    Parameters
    ----------
    bval_path : str
        Path to FSL bval file.
    bvec_path : str
        Path to FSL bvec file.
    scheme_path : str
        Output path for the scheme file.
    """
    import amico

    amico.util.fsl2scheme(
        bval_path,
        bvec_path,
        schemeFilename=scheme_path,
        bStep=100,  # round b-values to nearest 100 for shell grouping
    )


# =============================================================================
#  STATUS TRACKING
# =============================================================================

def check_status(subject_id: str) -> bool:
    """
    Check if NODDI fitting has already completed for a subject AND is up to date:
    status.done must be newer than the DESIGNER DWI it was fitted on. A subject
    whose DESIGNER output was regenerated (e.g. the v2.0.17 reruns) counts as not done.
    """
    sub = f"sub-{subject_id}"
    status_file = os.path.join(NODDI_DIR, sub, SESSION, "status.done")
    if not os.path.isfile(status_file):
        return False
    dwi = os.path.join(DESIGNER_DIR, sub, SESSION, "dwi", f"{sub}_{SESSION}_desc-designer_dwi.nii.gz")
    if os.path.isfile(dwi) and os.path.getmtime(dwi) > os.path.getmtime(status_file):
        print(f"  NOTE {sub}: NODDI is older than the DESIGNER output -> will be re-fitted")
        return False
    return True


def write_status_done(subject_id: str, duration_seconds: float):
    """Write completion marker after successful NODDI fitting."""
    status_file = os.path.join(
        NODDI_DIR, f"sub-{subject_id}", SESSION, "status.done"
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
    Create NODDI output directory tree for a subject.

    Returns
    -------
    dict
        Keys: 'subject_dir', 'maps_dir'
        Values: absolute paths (directories created on disk)
    """
    sub = f"sub-{subject_id}"
    subject_dir = os.path.join(NODDI_DIR, sub, SESSION)
    maps_dir = os.path.join(subject_dir, "maps")

    os.makedirs(maps_dir, exist_ok=True)

    return {
        "subject_dir": subject_dir,
        "maps_dir": maps_dir,
    }


def setup_logs_dir() -> str:
    """Create the shared SLURM logs directory."""
    logs_dir = os.path.join(NODDI_DIR, "logs")
    os.makedirs(logs_dir, exist_ok=True)
    return logs_dir


# =============================================================================
#  NODDI FITTING (core logic)
# =============================================================================

def fit_noddi_subject(subject_id: str, force: bool = False) -> str:
    """
    Run NODDI fitting via AMICO for a single subject.

    This function is designed to be called from a process pool
    for parallel execution across subjects.

    Parameters
    ----------
    subject_id : str
        Subject ID without 'sub-' prefix.
    force : bool
        Re-run even if status.done exists.

    Returns
    -------
    str
        Status string: 'completed', 'skipped', or 'failed'.
    """
    import amico

    sub = f"sub-{subject_id}"

    # --- Check if already done ---
    if check_status(subject_id) and not force:
        print(f"  SKIP {sub} — status.done exists")
        return "skipped"

    # --- Discover input files ---
    try:
        files = find_designer_outputs(subject_id)
    except FileNotFoundError as e:
        print(f"  ERROR {sub} — {e}")
        return "failed"

    # --- Setup output dirs ---
    dirs = setup_output_dirs(subject_id)

    # --- Generate scheme file ---
    scheme_path = os.path.join(dirs["subject_dir"], "dwi.scheme")
    try:
        generate_scheme_file(files["bval"], files["bvec"], scheme_path)
    except Exception as e:
        print(f"  ERROR {sub} — scheme file generation failed: {e}")
        return "failed"

    # --- Write command log ---
    write_command_log(subject_id, dirs, files, scheme_path)

    # --- Run AMICO ---
    print(f"  RUN {sub} — starting NODDI fitting...")
    t0 = time.time()

    try:
        amico.core.setup()

        ae = amico.Evaluation(
            dirs["subject_dir"],
            output_path=dirs["maps_dir"],
        )

        ae.load_data(
            dwi_filename=files["dwi"],
            scheme_filename=scheme_path,
            mask_filename=files["mask"],
            b0_thr=50,
        )

        ae.set_model("NODDI")
        ae.generate_kernels(regenerate=True)
        ae.load_kernels()
        ae.fit()
        ae.save_results()

        elapsed = time.time() - t0
        write_status_done(subject_id, elapsed)
        print(f"  DONE {sub} — {elapsed / 60:.1f} min")
        return "completed"

    except Exception as e:
        elapsed = time.time() - t0
        print(f"  FAILED {sub} — {e} ({elapsed / 60:.1f} min)")
        return "failed"


# =============================================================================
#  COMMAND LOGGING
# =============================================================================

def write_command_log(
    subject_id: str,
    dirs: Dict[str, str],
    files: Dict[str, str],
    scheme_path: str,
):
    """Write a per-subject log file with all parameters."""
    sub = f"sub-{subject_id}"
    log_path = os.path.join(
        dirs["subject_dir"], f"{sub}_{SESSION}_noddi_command.txt"
    )

    with open(log_path, "w") as f:
        f.write(f"# NODDI Fitting Command Log (AMICO)\n")
        f.write(f"# {'=' * 60}\n")
        f.write(f"# Subject:     {sub}\n")
        f.write(f"# Session:     {SESSION}\n")
        f.write(f"# Generated:   {datetime.now().isoformat()}\n")
        f.write(f"# Hostname:    {socket.gethostname()}\n")
        f.write(f"#\n")
        f.write(f"# === Fitting Parameters ===\n")
        f.write(f"# Model:       NODDI (Watson distribution)\n")
        f.write(f"# Da (fixed):  1.7 um^2/ms\n")
        f.write(f"# Diso (fixed): 3.0 um^2/ms\n")
        f.write(f"# Outputs:     ICVF (NDI), OD (ODI), ISOVF (Viso)\n")
        f.write(f"#\n")
        f.write(f"# === Input Files ===\n")
        f.write(f"# DWI:    {files['dwi']}\n")
        f.write(f"# bval:   {files['bval']}\n")
        f.write(f"# bvec:   {files['bvec']}\n")
        f.write(f"# Mask:   {files['mask']}\n")
        f.write(f"# Scheme: {scheme_path}\n")
        f.write(f"#\n")
        f.write(f"# === Output ===\n")
        f.write(f"# Maps dir: {dirs['maps_dir']}\n")
        f.write(f"# {'=' * 60}\n")


# =============================================================================
#  SUMMARY / VALIDATION
# =============================================================================

def print_subject_summary(subject_id: str, files: Dict[str, str]):
    """Print a concise summary of discovered files for a subject."""
    sub = f"sub-{subject_id}"
    print(f"    {sub}")
    print(f"      DWI:  {os.path.basename(files['dwi'])}")
    print(f"      bval: {os.path.basename(files['bval'])}")
    print(f"      bvec: {os.path.basename(files['bvec'])}")
    print(f"      Mask: {files['mask']}")