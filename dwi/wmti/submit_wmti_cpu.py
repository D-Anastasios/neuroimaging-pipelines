#!/usr/bin/env python3
"""
submit_wmti_cpu.py
Submit WMTI fits (fit_wmti.py, DIPY DKI-micro) to SLURM, one job per subject.

    python submit_wmti_cpu.py                          # all DESIGNER-done subjects (skips up-to-date)
    python submit_wmti_cpu.py --subjects C09 G22
    python submit_wmti_cpu.py --pipeline qsiprep       # the QSIPrep pilot subjects (comparison)
    python submit_wmti_cpu.py --force                  # refit even if up to date
    python submit_wmti_cpu.py --dry-run                # write the .sh scripts only

A subject counts as done only if its status.done is newer than the input DWI
(so a DESIGNER rerun triggers a refit automatically).
Runs from any environment (standard library only); the jobs activate crnlenv.
"""

import argparse
import glob
import os
import subprocess

from fit_wmti import DESIGNER_DIR, QSIPREP_FITS, SES, WMTI_DIR, inputs

CONDA_ENV = "crnlenv"
SLURM_PARTITION = "CPU"
SLURM_CPUS = 16
SLURM_MEM = "16G"
SLURM_TIME = "02:00:00"
SLURM_EXCLUDE = "node8,node22"   # node8: very slow; node22: no singularity installed
PILOT = ["C09", "C22", "G03", "G22", "C02", "C06", "G02", "G25"]
CODE_DIR = os.path.dirname(os.path.abspath(__file__))


def discover(pipeline, subjects):
    if subjects:
        return sorted(s.replace("sub-", "") for s in subjects)
    if pipeline == "qsiprep":
        return sorted(s for s in PILOT if os.path.isfile(f"{QSIPREP_FITS}/sub-{s}/status.done"))
    done = glob.glob(f"{DESIGNER_DIR}/sub-*/{SES}/status.done")
    return sorted(p.split(os.sep)[-3][4:] for p in done)


def up_to_date(paths):
    status = f"{paths['out']}/status.done"
    return os.path.isfile(status) and os.path.getmtime(status) > os.path.getmtime(paths["dwi"])


def write_script(sid, pipeline, logs):
    tag = f"wmti_{pipeline}_sub-{sid}"
    path = f"{logs}/{tag}.sh"
    with open(path, "w") as f:
        f.write(f"""#!/bin/bash
#SBATCH --job-name={tag}
#SBATCH --partition={SLURM_PARTITION}
#SBATCH --cpus-per-task={SLURM_CPUS}
#SBATCH --mem={SLURM_MEM}
#SBATCH --time={SLURM_TIME}
#SBATCH --exclude={SLURM_EXCLUDE}
#SBATCH --output={logs}/{tag}_%j.out
#SBATCH --error={logs}/{tag}_%j.err

set -euo pipefail
# conda (de)activate hooks can fail harmlessly; keep errexit/nounset off for them
set +eu
source $(conda info --base)/etc/profile.d/conda.sh
conda activate {CONDA_ENV}
set -eu
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1   # parallel over voxels instead

cd {CODE_DIR}
python fit_wmti.py --subject {sid} --pipeline {pipeline} --n-cores {SLURM_CPUS}
""")
    os.chmod(path, 0o755)
    return path


def main():
    ap = argparse.ArgumentParser(description="Submit WMTI fits to SLURM.")
    ap.add_argument("--subjects", nargs="+")
    ap.add_argument("--pipeline", choices=["designer", "qsiprep"], default="designer")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    logs = f"{WMTI_DIR}/logs"
    os.makedirs(logs, exist_ok=True)
    subjects = discover(a.pipeline, a.subjects)
    print(f"WMTI ({a.pipeline}): {len(subjects)} candidate subjects; {SLURM_CPUS} CPU, {SLURM_MEM}, {SLURM_TIME}")

    res = {"submitted": [], "skipped": [], "failed": []}
    for sid in subjects:
        try:
            p = inputs(sid, a.pipeline)
            if not os.path.isfile(p["dwi"]) or not os.path.isfile(p["bval"]):
                raise FileNotFoundError(f"missing DWI/bval for sub-{sid} ({p['dwi']})")
        except FileNotFoundError as e:
            print(f"  ERROR sub-{sid}: {e}")
            res["failed"].append(sid)
            continue
        if up_to_date(p) and not a.force:
            res["skipped"].append(sid)
            continue
        script = write_script(sid, a.pipeline, logs)
        if a.dry_run:
            print(f"  DRY RUN sub-{sid}: {script}")
            res["submitted"].append(sid)
            continue
        r = subprocess.run(["sbatch", script], capture_output=True, text=True)
        if r.returncode == 0:
            print(f"  sub-{sid} -> job {r.stdout.strip().split()[-1]}")
            res["submitted"].append(sid)
        else:
            print(f"  SBATCH FAILED sub-{sid}: {r.stderr.strip()}")
            res["failed"].append(sid)

    for k, v in res.items():
        if v:
            print(f"{k.upper():10s} {len(v):3d}: {' '.join(v)}")


if __name__ == "__main__":
    main()
