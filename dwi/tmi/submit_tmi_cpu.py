#!/usr/bin/env python3
"""
submit_tmi_cpu.py
Submit TMI fitting jobs to SLURM CPU partition.

Author:  Anastasios Dadiotis
Date:    April 2026
Project: Tiger

Usage:
    python submit_tmi_cpu.py --subjects C01 G39
    python submit_tmi_cpu.py                          # all subjects with DESIGNER done
    python submit_tmi_cpu.py --dry-run                # generate .sh but don't sbatch
    python submit_tmi_cpu.py --force                  # re-run completed subjects

This script:
  1. Discovers DESIGNER output files for each subject
  2. Skips subjects with existing status.done (unless --force)
  3. Generates a self-contained .sh script per subject in TMI logs/
  4. Submits each .sh via sbatch
  5. Prints summary of submitted / skipped / failed jobs
"""

import argparse
import os
import subprocess
from datetime import datetime

from tmi_utils import (
    CONDA_ENV,
    DESIGNER_SIF,
    SINGULARITY_BIND,
    SLURM_ACCOUNT,
    SLURM_CPUS,
    SLURM_EXCLUDE,
    SLURM_MEM,
    SLURM_PARTITION,
    SLURM_TIME,
    TMI_BSHAPE,
    TMI_COMPARTMENTS,
    TMI_DIR,
    TMI_ECHO_TIME,
    TMI_N_CORES,
    build_sigma_command,
    build_tmi_command,
    check_status,
    discover_subjects,
    find_designer_outputs,
    print_subject_summary,
    setup_logs_dir,
    setup_output_dirs,
    write_command_log,
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Submit TMI fitting jobs to SLURM CPU partition."
    )
    parser.add_argument(
        "--subjects",
        nargs="+",
        default=None,
        help="Subject IDs to process (e.g., C01 G39). Default: all subjects.",
    )
    parser.add_argument(
        "--n_cores",
        type=int,
        default=TMI_N_CORES,
        help=f"Number of CPU cores per job. Default: {TMI_N_CORES}.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-run even if status.done exists.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Generate .sh scripts but do not submit via sbatch.",
    )
    return parser.parse_args()


def generate_slurm_script(
    subject_id: str,
    files: dict,
    dirs: dict,
    logs_dir: str,
    n_cores: int,
) -> str:
    """
    Generate a self-contained SLURM .sh script for one subject.

    The generated script includes:
      - SBATCH headers
      - conda activation
      - TMI command
      - status.done writing on success

    Returns
    -------
    str
        Path to the generated .sh file.
    """
    sub = f"sub-{subject_id}"

    # Build the TMI command (flat, no line continuations for shell script)
    cmd_string = build_tmi_command(subject_id, files, dirs, n_cores=n_cores)
    cmd_flat = cmd_string.replace(" \\\n", " ")
    sigma_cmd = build_sigma_command(files)

    # SLURM script path
    script_path = os.path.join(logs_dir, f"tmi_{sub}.sh")

    # Build SBATCH header
    sbatch_lines = [
        "#!/bin/bash",
        f"#SBATCH --job-name=tmi_{sub}",
        f"#SBATCH --partition={SLURM_PARTITION}",
        f"#SBATCH --cpus-per-task={n_cores}",
        f"#SBATCH --mem={SLURM_MEM}",
        f"#SBATCH --time={SLURM_TIME}",
        f"#SBATCH --output={logs_dir}/tmi_{sub}_%j.out",
        f"#SBATCH --error={logs_dir}/tmi_{sub}_%j.err",
    ]
    if SLURM_EXCLUDE:
        sbatch_lines.append(f"#SBATCH --exclude={SLURM_EXCLUDE}")
    if SLURM_ACCOUNT:
        sbatch_lines.append(f"#SBATCH --account={SLURM_ACCOUNT}")

    # Build the full script
    script_content = "\n".join(sbatch_lines) + "\n"
    script_content += f"""
# =============================================================================
# TMI Fitting: {sub}
# Generated: {datetime.now().isoformat()}
# =============================================================================

set -euo pipefail

echo "=== TMI Fitting: {sub} ==="
echo "Hostname: $(hostname)"
echo "Started:  $(date)"
echo ""

# Activate conda environment. errexit/nounset off: conda's (de)activate hooks
# (e.g. mrtrix3_deactivate.sh 'unalias mrview') can fail harmlessly and would
# otherwise kill the job (jobs 109066/109067).
set +eu
source $(conda info --base)/etc/profile.d/conda.sh
conda activate {CONDA_ENV}
set -eu

# Record start time
START_TIME=$SECONDS

# B1-corrected noise map (sigma / biasfield) for TMI -sigma
{sigma_cmd}
echo "Sigma written: {files['noisemap_b1']}"

# Run TMI (errexit off so a failure is reported below)
set +e
{cmd_flat}
EXIT_CODE=$?
set -e
ELAPSED=$(( SECONDS - START_TIME ))

echo ""
echo "Exit code: $EXIT_CODE"
echo "Duration:  $(( ELAPSED / 60 )) min $(( ELAPSED % 60 )) sec"
echo "Finished:  $(date)"

# Write status.done on success
if [ $EXIT_CODE -eq 0 ]; then
    cat > {dirs['subject_dir']}/status.done << EOF
completed: $(date -Iseconds)
hostname: $(hostname)
duration_seconds: $ELAPSED
duration_minutes: $(echo "scale=1; $ELAPSED / 60" | bc)
slurm_job_id: $SLURM_JOB_ID
EOF
    echo "✓ status.done written"
else
    echo "✗ FAILED — check logs"
    exit $EXIT_CODE
fi
"""

    with open(script_path, "w") as f:
        f.write(script_content)

    os.chmod(script_path, 0o755)
    return script_path


def main():
    args = parse_args()

    subjects = discover_subjects(args.subjects)
    logs_dir = setup_logs_dir()

    print("=" * 65)
    print("  TMI Fitting — SLURM CPU Submission")
    print("=" * 65)
    print(f"  Subjects:   {len(subjects)}")
    print(f"  Partition:  {SLURM_PARTITION}")
    print(f"  Cores:      {args.n_cores}")
    print(f"  Memory:     {SLURM_MEM}")
    print(f"  Walltime:   {SLURM_TIME}")
    print(f"  Exclude:    {SLURM_EXCLUDE}")
    print(f"  Container:  {DESIGNER_SIF}")
    print(f"  Sigma:      DESIGNER sigma / B1 biasfield")
    print(f"  Dry run:    {args.dry_run}")
    print(f"  Force:      {args.force}")
    print(f"  Fitting:    DTI + DKI + WDKI + SMI (no WMTI: disabled in TMI)")
    print(f"  Model:      {TMI_COMPARTMENTS}")
    print(f"  B-shape:    {TMI_BSHAPE} (LTE)")
    print(f"  Echo time:  {TMI_ECHO_TIME} ms")
    print("=" * 65)

    results = {"submitted": [], "skipped": [], "failed": []}

    for subject_id in subjects:
        sub = f"sub-{subject_id}"

        # --- Check if already done ---
        if check_status(subject_id) and not args.force:
            print(f"\n  SKIP {sub} — status.done exists")
            results["skipped"].append(subject_id)
            continue

        # --- Discover input files ---
        try:
            files = find_designer_outputs(subject_id)
        except FileNotFoundError as e:
            print(f"\n  ERROR {sub} — {e}")
            results["failed"].append(subject_id)
            continue

        print_subject_summary(subject_id, files)

        # --- Setup output dirs ---
        dirs = setup_output_dirs(subject_id)

        # --- Write command log ---
        cmd_string = build_tmi_command(subject_id, files, dirs, n_cores=args.n_cores)
        write_command_log(subject_id, dirs, files, cmd_string)

        # --- Generate SLURM script ---
        script_path = generate_slurm_script(
            subject_id, files, dirs, logs_dir, n_cores=args.n_cores
        )

        if args.dry_run:
            print(f"    DRY RUN — script at: {script_path}")
            results["submitted"].append(subject_id)
            continue

        # --- Submit ---
        try:
            result = subprocess.run(
                ["sbatch", script_path],
                capture_output=True,
                text=True,
                check=True,
            )
            job_id = result.stdout.strip().split()[-1]
            print(f"    SUBMITTED — job {job_id} ({script_path})")
            results["submitted"].append(subject_id)
        except subprocess.CalledProcessError as e:
            print(f"    SBATCH FAILED — {e.stderr.strip()}")
            results["failed"].append(subject_id)

    # --- Print summary ---
    print("\n" + "=" * 65)
    print("  SUMMARY")
    print("=" * 65)
    for status, subs in results.items():
        if subs:
            print(f"  {status.upper():12s}: {len(subs):3d} — {', '.join(subs)}")
    print("=" * 65)


if __name__ == "__main__":
    main()