#!/usr/bin/env python3
"""
submit_noddi_cpu.py
Submit NODDI fitting jobs to SLURM CPU partition.

Author:  Anastasios Dadiotis
Date:    April 2026
Project: Tiger

Usage:
    python submit_noddi_cpu.py --subjects C01 G39
    python submit_noddi_cpu.py                          # all DESIGNER-done subjects
                                                        # (skips up-to-date fits)
    python submit_noddi_cpu.py --dry-run                # generate .sh but don't sbatch
    python submit_noddi_cpu.py --force                  # re-run completed subjects

This script:
  1. Discovers DESIGNER output files for each subject
  2. Skips subjects with existing status.done (unless --force)
  3. Generates a self-contained .sh script per subject
  4. Submits each .sh via sbatch
  5. Prints summary of submitted / skipped / failed jobs
"""

import argparse
import os
import subprocess
from datetime import datetime

from noddi_utils import (
    CONDA_ENV,
    NODDI_DIR,
    SLURM_ACCOUNT,
    SLURM_CPUS,
    SLURM_EXCLUDE,
    SLURM_MEM,
    SLURM_PARTITION,
    SLURM_TIME,
    check_status,
    discover_subjects,
    find_designer_outputs,
    print_subject_summary,
    setup_logs_dir,
    setup_output_dirs,
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Submit NODDI fitting jobs to SLURM CPU partition."
    )
    parser.add_argument(
        "--subjects",
        nargs="+",
        default=None,
        help="Subject IDs to process (e.g., C01 G39). Default: all subjects.",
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
    logs_dir: str,
) -> str:
    """
    Generate a self-contained SLURM .sh script for NODDI fitting.

    The generated script runs a small inline Python snippet that
    imports noddi_utils and calls fit_noddi_subject().

    Returns
    -------
    str
        Path to the generated .sh file.
    """
    sub = f"sub-{subject_id}"
    script_path = os.path.join(logs_dir, f"noddi_{sub}.sh")

    # SBATCH header
    sbatch_lines = [
        "#!/bin/bash",
        f"#SBATCH --job-name=noddi_{sub}",
        f"#SBATCH --partition={SLURM_PARTITION}",
        f"#SBATCH --cpus-per-task={SLURM_CPUS}",
        f"#SBATCH --mem={SLURM_MEM}",
        f"#SBATCH --time={SLURM_TIME}",
        f"#SBATCH --output={logs_dir}/noddi_{sub}_%j.out",
        f"#SBATCH --error={logs_dir}/noddi_{sub}_%j.err",
    ]
    if SLURM_EXCLUDE:
        sbatch_lines.append(f"#SBATCH --exclude={SLURM_EXCLUDE}")
    if SLURM_ACCOUNT:
        sbatch_lines.append(f"#SBATCH --account={SLURM_ACCOUNT}")

    # Get the code directory (where noddi_utils.py lives)
    code_dir = os.path.dirname(os.path.abspath(__file__))

    script_content = "\n".join(sbatch_lines) + "\n"
    script_content += f"""
# =============================================================================
# NODDI Fitting (AMICO): {sub}
# Generated: {datetime.now().isoformat()}
# =============================================================================

set -euo pipefail

echo "=== NODDI Fitting: {sub} ==="
echo "Hostname: $(hostname)"
echo "Started:  $(date)"
echo ""

# Activate conda environment. errexit/nounset off: conda's (de)activate hooks
# (e.g. mrtrix3_deactivate.sh 'unalias mrview') can fail harmlessly and would
# otherwise kill the job.
set +eu
source $(conda info --base)/etc/profile.d/conda.sh
conda activate {CONDA_ENV}
set -eu

# Run NODDI fitting via Python
cd {code_dir}
python -c "
from noddi_utils import fit_noddi_subject
status = fit_noddi_subject('{subject_id}', force=True)
print(f'Status: {{status}}')
if status != 'completed':
    exit(1)
"

echo ""
echo "Finished: $(date)"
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
    print("  NODDI Fitting (AMICO) — SLURM CPU Submission")
    print("=" * 65)
    print(f"  Subjects:   {len(subjects)}")
    print(f"  Partition:  {SLURM_PARTITION}")
    print(f"  Cores:      {SLURM_CPUS} (AMICO is single-threaded)")
    print(f"  Memory:     {SLURM_MEM}")
    print(f"  Walltime:   {SLURM_TIME}")
    print(f"  Dry run:    {args.dry_run}")
    print(f"  Force:      {args.force}")
    print(f"  Model:      NODDI (Watson)")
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
        setup_output_dirs(subject_id)

        # --- Generate SLURM script ---
        script_path = generate_slurm_script(subject_id, logs_dir)

        if args.dry_run:
            print(f"      DRY RUN — script at: {script_path}")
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
            print(f"      SUBMITTED — job {job_id}")
            results["submitted"].append(subject_id)
        except subprocess.CalledProcessError as e:
            print(f"      SBATCH FAILED — {e.stderr.strip()}")
            results["failed"].append(subject_id)

    # --- Print summary ---
    print("\n" + "=" * 65)
    print("  SUMMARY")
    print("=" * 65)
    for status, subs in results.items():
        if subs:
            print(f"  {status.upper():12s}: {len(subs):3d} — {', '.join(sorted(subs))}")
    print("=" * 65)


if __name__ == "__main__":
    main()