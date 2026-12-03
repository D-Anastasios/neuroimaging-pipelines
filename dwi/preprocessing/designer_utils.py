#!/usr/bin/env python3
"""
designer_utils.py
Shared utilities for DESIGNER v2 DWI preprocessing pipeline.

Author: Anastasios Dadiotis
Date:   April 2026

Handles:
  - BIDS file discovery (magnitude vs complex data)
  - JSON sidecar parsing (PE direction, partial Fourier, echo time)
  - DESIGNER command construction (magnitude vs complex path)
  - Output directory management
  - Status tracking (skip completed subjects)
  - Per-subject command logging
"""

import json
import glob
import os
import re
import socket
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh
SIF_DIR = os.environ.get("SIF_DIR", "/path/to/containers")  # see config/paths.example.sh

# =============================================================================
#  CONFIGURATION — edit these paths for your project
# =============================================================================
BIDS_DIR = f"{TIGER_ROOT}/data/bids"
DERIV_DIR = f"{TIGER_ROOT}/data/derivatives/dwi/designer"
DESIGNER_SIF = f"{SIF_DIR}/designer2_v2.0.13.sif"
SESSION = "ses-S01"
CONDA_ENV = "crnlenv"

# SLURM configuration
SLURM_PARTITION_GPU = "GPU"
SLURM_PARTITION_CPU = "CPU"
SLURM_ACCOUNT = None          # set if your cluster requires --account
SLURM_GPU_REQUEST = "gpu:a100:1"
SLURM_TIME = "06:00:00"
SLURM_MEM = "40G"
SLURM_CPUS = 8

# Singularity bind path — covers both bids and derivatives
SINGULARITY_BIND = "/mnt/data:/mnt/data"


# =============================================================================
#  SUBJECT DISCOVERY
# =============================================================================

def discover_subjects(subject_list: Optional[List[str]] = None) -> List[str]:
    """
    Find subject IDs either from a provided list or by scanning BIDS directory.

    Parameters
    ----------
    subject_list : list of str, optional
        Explicit subject IDs (e.g., ['C01', 'G39']). If None, scans BIDS_DIR.

    Returns
    -------
    list of str
        Sorted list of subject IDs (without 'sub-' prefix).
    """
    if subject_list:
        # Validate that each subject directory exists
        valid = []
        for sid in subject_list:
            sub_dir = os.path.join(BIDS_DIR, f"sub-{sid}", SESSION, "dwi")
            if os.path.isdir(sub_dir):
                valid.append(sid)
            else:
                print(f"  WARNING: No DWI directory found for sub-{sid} at {sub_dir}")
        return sorted(valid)

    # Scan BIDS directory
    pattern = os.path.join(BIDS_DIR, "sub-*", SESSION, "dwi")
    dwi_dirs = sorted(glob.glob(pattern))
    subjects = []
    for d in dwi_dirs:
        match = re.search(r"sub-([^/]+)", d)
        if match:
            subjects.append(match.group(1))
    return subjects


# =============================================================================
#  FILE DISCOVERY AND JSON PARSING
# =============================================================================

def _find_file(dwi_dir: str, pattern: str) -> Optional[str]:
    """Find a single file matching a glob pattern. Returns None if not found."""
    matches = sorted(glob.glob(os.path.join(dwi_dir, pattern)))
    return matches[0] if matches else None


def _find_file_strict(dwi_dir: str, pattern: str) -> Optional[str]:
    """
    Find a file matching pattern but exclude files containing 'part-'.
    Used to find the standard (non-complex) magnitude files.
    """
    matches = sorted(glob.glob(os.path.join(dwi_dir, pattern)))
    filtered = [m for m in matches if "part-" not in os.path.basename(m)]
    return filtered[0] if filtered else None


def _nifti_shape(path: str) -> Tuple[int, ...]:
    """Read image dimensions from a NIfTI-1 header (.nii or .nii.gz) without nibabel."""
    import gzip
    import struct
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as f:
        hdr = f.read(348)
    endian = "<" if struct.unpack("<i", hdr[:4])[0] == 348 else ">"
    dim = struct.unpack(endian + "8h", hdr[40:56])
    return tuple(dim[1:dim[0] + 1])


def _read_json_sidecar(nifti_path: str) -> dict:
    """Read the JSON sidecar corresponding to a NIfTI file."""
    json_path = nifti_path.replace(".nii.gz", ".json").replace(".nii", ".json")
    if not os.path.isfile(json_path):
        raise FileNotFoundError(f"JSON sidecar not found: {json_path}")
    with open(json_path, "r") as f:
        return json.load(f)


def _get_opposite_pe(pe_dir_label: str) -> str:
    """Given a PE direction label (PA or AP), return the opposite."""
    mapping = {"PA": "AP", "AP": "PA"}
    if pe_dir_label not in mapping:
        raise ValueError(f"Unexpected PE direction label: {pe_dir_label}")
    return mapping[pe_dir_label]


def _extract_pe_dir_from_filename(filename: str) -> str:
    """Extract the dir-XX PE direction label from a BIDS filename."""
    match = re.search(r"dir-([A-Z]+)", filename)
    if not match:
        raise ValueError(f"Cannot extract PE direction from filename: {filename}")
    return match.group(1)


def _validate_sidecars_exist(nifti_path: str) -> List[str]:
    """
    Check that .bval, .bvec, .json sidecars exist for a NIfTI file.
    Returns a list of missing files (empty if all present).
    """
    base = nifti_path.replace(".nii.gz", "").replace(".nii", "")
    missing = []
    for ext in [".bval", ".bvec", ".json"]:
        if not os.path.isfile(base + ext):
            missing.append(base + ext)
    return missing


def build_subject_info(subject_id: str) -> Dict:
    """
    Discover all input files and acquisition parameters for a subject.

    Returns a dict with keys:
        subject_id, dwi_dir, has_complex,
        main_dwi, main_pe_dir, rpe_b0,
        phase_dwi (if complex), phase_rpe_b0 (if complex),
        json_params (PhaseEncodingDirection, PartialFourier, EchoTime),
        validation_errors (list of issues),
        denoising_path ('complex' or 'magnitude')
    """
    info = {
        "subject_id": subject_id,
        "session": SESSION,
        "has_complex": False,
        "denoising_path": "magnitude",
        "main_dwi": None,
        "main_pe_dir": None,
        "rpe_b0": None,
        "phase_dwi": None,
        "json_params": {},
        "validation_errors": [],
    }

    sub = f"sub-{subject_id}"
    dwi_dir = os.path.join(BIDS_DIR, sub, SESSION, "dwi")
    info["dwi_dir"] = dwi_dir

    if not os.path.isdir(dwi_dir):
        info["validation_errors"].append(f"DWI directory not found: {dwi_dir}")
        return info

    # -------------------------------------------------------------------------
    #  Step 1: Check for complex data (part-mag + part-phase for b2700)
    # -------------------------------------------------------------------------
    b2700_part_mag = _find_file(dwi_dir, f"{sub}_{SESSION}_acq-b2700_dir-*_part-mag_dwi.nii.gz")
    b2700_part_phase = _find_file(dwi_dir, f"{sub}_{SESSION}_acq-b2700_dir-*_part-phase_dwi.nii.gz")

    if b2700_part_mag and b2700_part_phase:
        # Phase must be 4D and match the magnitude exactly (C05/C23/C24 had the
        # 3D SBRef phase saved under the _dwi name, which crashes DESIGNER).
        mag_shape = _nifti_shape(b2700_part_mag)
        phase_shape = _nifti_shape(b2700_part_phase)
        if mag_shape != phase_shape:
            info["main_dwi"] = b2700_part_mag
            info["validation_errors"].append(
                f"Phase/magnitude shape mismatch: mag {mag_shape} vs phase {phase_shape} "
                f"({os.path.basename(b2700_part_phase)}). The phase file is probably the "
                f"SBRef; re-convert the phase DWI series before processing."
            )
            return info
        info["has_complex"] = True
        info["denoising_path"] = "complex"
        info["main_dwi"] = b2700_part_mag
        info["phase_dwi"] = b2700_part_phase
    else:
        # Fallback to standard magnitude DWI (no part- in filename)
        b2700_standard = _find_file_strict(
            dwi_dir, f"{sub}_{SESSION}_acq-b2700_dir-*_dwi.nii.gz"
        )
        if b2700_standard:
            info["main_dwi"] = b2700_standard
        else:
            info["validation_errors"].append(
                f"No b2700 DWI found (checked part-mag and standard) in {dwi_dir}"
            )
            return info

    # -------------------------------------------------------------------------
    #  Step 2: Determine PE direction from main DWI filename
    # -------------------------------------------------------------------------
    try:
        info["main_pe_dir"] = _extract_pe_dir_from_filename(
            os.path.basename(info["main_dwi"])
        )
    except ValueError as e:
        info["validation_errors"].append(str(e))
        return info

    opposite_pe = _get_opposite_pe(info["main_pe_dir"])

    # -------------------------------------------------------------------------
    #  Step 3: Find reverse-PE b0
    # -------------------------------------------------------------------------
    if info["has_complex"]:
        # Prefer part-mag of the reverse PE b0
        rpe_b0 = _find_file(
            dwi_dir, f"{sub}_{SESSION}_acq-b0_dir-{opposite_pe}_part-mag_dwi.nii.gz"
        )
        if not rpe_b0:
            # Fallback to standard (non-part) reverse PE b0
            rpe_b0 = _find_file_strict(
                dwi_dir, f"{sub}_{SESSION}_acq-b0_dir-{opposite_pe}_dwi.nii.gz"
            )
    else:
        rpe_b0 = _find_file_strict(
            dwi_dir, f"{sub}_{SESSION}_acq-b0_dir-{opposite_pe}_dwi.nii.gz"
        )

    if rpe_b0:
        info["rpe_b0"] = rpe_b0
    else:
        info["validation_errors"].append(
            f"No reverse-PE b0 (dir-{opposite_pe}) found in {dwi_dir}"
        )

    # -------------------------------------------------------------------------
    #  Step 4: Read JSON sidecar of main DWI
    # -------------------------------------------------------------------------
    try:
        json_data = _read_json_sidecar(info["main_dwi"])
        info["json_params"] = {
            "PhaseEncodingDirection": json_data.get("PhaseEncodingDirection", "MISSING"),
            "PartialFourier": json_data.get("PartialFourier", "MISSING"),
            "EchoTime": json_data.get("EchoTime", "MISSING"),
            "TotalReadoutTime": json_data.get("TotalReadoutTime", "MISSING"),
        }
    except FileNotFoundError as e:
        info["validation_errors"].append(str(e))

    # -------------------------------------------------------------------------
    #  Step 5: Validate all sidecars exist
    # -------------------------------------------------------------------------
    for label, path in [("main_dwi", info["main_dwi"]), ("rpe_b0", info["rpe_b0"])]:
        if path:
            missing = _validate_sidecars_exist(path)
            for m in missing:
                info["validation_errors"].append(f"Missing sidecar for {label}: {m}")

    if info["phase_dwi"]:
        # Phase image needs at least a JSON (bval/bvec should match mag)
        phase_json = info["phase_dwi"].replace(".nii.gz", ".json").replace(".nii", ".json")
        if not os.path.isfile(phase_json):
            info["validation_errors"].append(f"Missing JSON for phase DWI: {phase_json}")

    return info


# =============================================================================
#  COMMAND BUILDING
# =============================================================================

def build_designer_command(
    subject_info: Dict,
    use_gpu: bool = False,
    n_cores: int = SLURM_CPUS,
    sif: Optional[str] = None,
) -> Tuple[List[str], str]:
    """
    Build the full DESIGNER command for a subject.

    Parameters
    ----------
    subject_info : dict
        Output of build_subject_info().
    use_gpu : bool
        If True, add --nv to singularity call.
    n_cores : int
        Number of cores for parallel tasks.
    sif : str, optional
        DESIGNER Singularity image to use. Defaults to DESIGNER_SIF.

    Returns
    -------
    cmd_list : list of str
        Command as a list for subprocess.
    cmd_string : str
        Command as a formatted string for logging.
    """
    sid = subject_info["subject_id"]
    sub = f"sub-{sid}"
    ses = subject_info["session"]

    # Output paths
    out_base = os.path.join(DERIV_DIR, sub, ses)
    out_dwi_dir = os.path.join(out_base, "dwi")
    scratch_dir = os.path.join(out_base, "scratch")
    out_file = os.path.join(out_dwi_dir, f"{sub}_{ses}_desc-designer_dwi.nii.gz")

    # Singularity prefix
    sing_cmd = ["/usr/bin/singularity", "exec"]
    if use_gpu:
        sing_cmd.append("--nv")
    sing_cmd.extend(["--bind", SINGULARITY_BIND, sif or DESIGNER_SIF])

    # DESIGNER command
    designer_cmd = ["designer"]

    # Input file
    designer_cmd.append(subject_info["main_dwi"])

    # Output file
    designer_cmd.append(out_file)

    # --- Denoising ---
    designer_cmd.append("-denoise")
    designer_cmd.extend(["-shrinkage", "frob"])
    designer_cmd.append("-adaptive_patch")

    if subject_info["has_complex"]:
        # Complex denoising: jespersen algorithm + phase image
        designer_cmd.extend(["-algorithm", "jespersen"])
        designer_cmd.extend(["-phase", subject_info["phase_dwi"]])
    else:
        # Magnitude-only: include Rician bias correction
        designer_cmd.append("-rician")

    # --- Gibbs ringing ---
    designer_cmd.append("-degibbs")
    # -pf and -pe_dir for degibbs are auto-read from JSON by DESIGNER

    # --- Eddy + distortion correction ---
    designer_cmd.append("-eddy")
    designer_cmd.extend(["-rpe_pair", subject_info["rpe_b0"]])

    # --- Bias and normalization ---
    designer_cmd.append("-b1correct")
    designer_cmd.append("-normalize")

    # --- Masking ---
    designer_cmd.append("-mask")

    # --- Scratch and cleanup ---
    designer_cmd.extend(["-scratch", scratch_dir])
    designer_cmd.append("-nocleanup")

    # --- Cores ---
    designer_cmd.extend(["-n_cores", str(n_cores)])

    # Combine
    full_cmd = sing_cmd + designer_cmd

    # Build formatted string for logging
    cmd_string = _format_command_string(full_cmd)

    return full_cmd, cmd_string


def _format_command_string(cmd: List[str]) -> str:
    """Format a command list into a readable multi-line string."""
    # Find the 'designer' token to split singularity prefix from designer args
    try:
        designer_idx = cmd.index("designer")
    except ValueError:
        return " ".join(cmd)

    # Singularity prefix
    sing_part = " ".join(cmd[:designer_idx + 1])

    # Designer arguments — group logically
    args = cmd[designer_idx + 1:]
    lines = [sing_part + " \\"]

    i = 0
    while i < len(args):
        arg = args[i]
        # Check if next token is a value (doesn't start with -)
        if i + 1 < len(args) and not args[i + 1].startswith("-"):
            lines.append(f"    {arg} {args[i + 1]} \\")
            i += 2
        else:
            lines.append(f"    {arg} \\")
            i += 1

    # Remove trailing backslash from last line
    lines[-1] = lines[-1].rstrip(" \\")

    return "\n".join(lines)


# =============================================================================
#  OUTPUT DIRECTORY MANAGEMENT
# =============================================================================

def setup_output_dirs(subject_id: str) -> Dict[str, str]:
    """
    Create the derivatives directory tree for a subject.

    Returns a dict with paths: out_base, dwi, noisemap, scratch, logs.
    """
    sub = f"sub-{subject_id}"
    out_base = os.path.join(DERIV_DIR, sub, SESSION)

    dirs = {
        "out_base": out_base,
        "dwi": os.path.join(out_base, "dwi"),
        "noisemap": os.path.join(out_base, "noisemap"),
        "scratch": os.path.join(out_base, "scratch"),
    }

    for d in dirs.values():
        os.makedirs(d, exist_ok=True)

    return dirs


def get_slurm_logs_dir() -> str:
    """Get (and create) the SLURM logs directory."""
    logs_dir = os.path.join(DERIV_DIR, "logs")
    os.makedirs(logs_dir, exist_ok=True)
    return logs_dir


# =============================================================================
#  STATUS TRACKING
# =============================================================================

def check_status(subject_id: str) -> bool:
    """Check if a subject has a status.done marker."""
    sub = f"sub-{subject_id}"
    marker = os.path.join(DERIV_DIR, sub, SESSION, "status.done")
    return os.path.isfile(marker)


def write_status_done(subject_id: str, duration_seconds: float, success: bool = True):
    """Write the completion marker with metadata."""
    sub = f"sub-{subject_id}"
    marker = os.path.join(DERIV_DIR, sub, SESSION, "status.done")

    minutes = duration_seconds / 60.0
    content = (
        f"subject: {sub}\n"
        f"session: {SESSION}\n"
        f"status: {'SUCCESS' if success else 'FAILED'}\n"
        f"completed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n"
        f"hostname: {socket.gethostname()}\n"
        f"duration_minutes: {minutes:.1f}\n"
    )

    with open(marker, "w") as f:
        f.write(content)


# =============================================================================
#  COMMAND LOGGING
# =============================================================================

def write_command_log(
    subject_id: str,
    subject_info: Dict,
    cmd_string: str,
    status: str = "PENDING",
    duration_seconds: Optional[float] = None,
    sif: Optional[str] = None,
):
    """
    Write a per-subject command log file with all parameters and inputs.

    Parameters
    ----------
    subject_id : str
    subject_info : dict
        Output of build_subject_info().
    cmd_string : str
        Formatted command string.
    status : str
        'PENDING', 'SUCCESS', or 'FAILED'.
    duration_seconds : float, optional
        Runtime in seconds (filled after execution).
    """
    sub = f"sub-{subject_id}"
    ses = SESSION
    out_base = os.path.join(DERIV_DIR, sub, ses)
    os.makedirs(out_base, exist_ok=True)
    log_path = os.path.join(out_base, f"{sub}_{ses}_designer_command.txt")

    lines = []
    lines.append("=" * 72)
    lines.append(f"  DESIGNER v2 — Command Log")
    lines.append("=" * 72)
    lines.append("")
    lines.append(f"Subject:   {sub}")
    lines.append(f"Session:   {ses}")
    lines.append(f"Date:      {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    lines.append(f"Hostname:  {socket.gethostname()}")
    lines.append(f"Container: {sif or DESIGNER_SIF}")
    lines.append(f"Status:    {status}")
    if duration_seconds is not None:
        lines.append(f"Duration:  {duration_seconds / 60.0:.1f} minutes")
    lines.append("")

    # --- Inputs detected ---
    lines.append("-" * 72)
    lines.append("  Inputs Detected")
    lines.append("-" * 72)
    lines.append("")
    lines.append(f"Denoising path:  {subject_info['denoising_path']}")
    lines.append(f"Complex data:    {'YES' if subject_info['has_complex'] else 'NO'}")
    lines.append("")
    lines.append(f"Main DWI:")
    lines.append(f"  {subject_info['main_dwi']}")
    lines.append(f"  PE direction (from filename): dir-{subject_info['main_pe_dir']}")
    lines.append("")

    if subject_info["has_complex"]:
        lines.append(f"Phase DWI:")
        lines.append(f"  {subject_info['phase_dwi']}")
        lines.append("")

    lines.append(f"Reverse-PE b0:")
    lines.append(f"  {subject_info['rpe_b0']}")
    lines.append("")

    # --- JSON parameters ---
    lines.append("-" * 72)
    lines.append("  JSON Sidecar Parameters")
    lines.append("-" * 72)
    lines.append("")
    for key, val in subject_info["json_params"].items():
        lines.append(f"  {key}: {val}")
    lines.append("")

    # --- DESIGNER command ---
    lines.append("-" * 72)
    lines.append("  DESIGNER Command")
    lines.append("-" * 72)
    lines.append("")
    lines.append(cmd_string)
    lines.append("")

    # --- Validation ---
    if subject_info["validation_errors"]:
        lines.append("-" * 72)
        lines.append("  VALIDATION ERRORS")
        lines.append("-" * 72)
        lines.append("")
        for err in subject_info["validation_errors"]:
            lines.append(f"  ERROR: {err}")
        lines.append("")

    with open(log_path, "w") as f:
        f.write("\n".join(lines))

    return log_path


# =============================================================================
#  NOISEMAP HANDLING
# =============================================================================

def locate_and_copy_noisemap(subject_id: str) -> Optional[str]:
    """
    Find the noise map in DESIGNER's scratch directory and copy it to
    the noisemap/ output folder with a consistent name.

    Returns the destination path, or None if not found.
    """
    import shutil

    sub = f"sub-{subject_id}"
    out_base = os.path.join(DERIV_DIR, sub, SESSION)
    scratch_dir = os.path.join(out_base, "scratch")
    noisemap_dir = os.path.join(out_base, "noisemap")
    dest = os.path.join(noisemap_dir, f"{sub}_{SESSION}_desc-noisemap.nii.gz")

    if not os.path.isdir(scratch_dir):
        return None

    # Search for noise map files — DESIGNER may use various naming conventions
    candidates = []
    for root, dirs, files in os.walk(scratch_dir):
        for f in files:
            if f.endswith(".nii.gz") or f.endswith(".nii") or f.endswith(".mif"):
                fname_lower = f.lower()
                if any(term in fname_lower for term in ["noisemap", "noise_map", "sigma"]):
                    candidates.append(os.path.join(root, f))

    if not candidates:
        return None

    # Use the first match
    source = candidates[0]
    os.makedirs(noisemap_dir, exist_ok=True)

    # If it's a .mif file, we note it — may need mrtrix conversion
    if source.endswith(".mif"):
        # Copy as-is; user may need to convert with mrconvert
        dest = dest.replace(".nii.gz", ".mif")

    shutil.copy2(source, dest)
    return dest


# =============================================================================
#  SUMMARY PRINTING
# =============================================================================

def print_subject_summary(subject_info: Dict):
    """Print a concise summary of what was discovered for a subject."""
    sid = subject_info["subject_id"]
    sub = f"sub-{sid}"

    print(f"\n{'=' * 60}")
    print(f"  {sub}")
    print(f"{'=' * 60}")
    print(f"  Denoising path : {subject_info['denoising_path']}")
    print(f"  Main DWI       : {os.path.basename(subject_info['main_dwi'] or 'NOT FOUND')}")
    print(f"  PE direction   : dir-{subject_info['main_pe_dir']}")
    print(f"  Reverse-PE b0  : {os.path.basename(subject_info['rpe_b0'] or 'NOT FOUND')}")

    if subject_info["has_complex"]:
        print(f"  Phase DWI      : {os.path.basename(subject_info['phase_dwi'])}")

    jp = subject_info["json_params"]
    if jp:
        print(f"  JSON PE dir    : {jp.get('PhaseEncodingDirection', '?')}")
        print(f"  JSON PF        : {jp.get('PartialFourier', '?')}")
        print(f"  JSON TE        : {jp.get('EchoTime', '?')}")

    if subject_info["validation_errors"]:
        print(f"\n  ERRORS:")
        for err in subject_info["validation_errors"]:
            print(f"    - {err}")
    else:
        print(f"  Validation     : OK")