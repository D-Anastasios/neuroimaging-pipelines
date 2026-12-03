#!/usr/bin/env python

"""
check_tedana_completeness.py
----------------------------
Author: Anastasios Dadiotis
Date created: 28/11/2025
Date modified: 28/11/2025c

Scan fMRIPrep multi-echo outputs and TEDANA derivatives to check which runs:

- have complete inputs for TEDANA (echo1–3 + brain mask),
- have TEDANA outputs,
- have COMPLETE TEDANA outputs (denoised + report),
- are missing something (so you know what to rerun).

Results are written to:
    $TIGER_ROOT/QC/tedana/tedana_completeness_summary.tsv
by default (i.e., same QC root you use for Motion / final_bold_info).
"""

import os
import re
import argparse
from collections import defaultdict

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh


def find_me_runs(deriv_base, fmriprep_deriv):
    runs = []
    fp_root = os.path.join(deriv_base, fmriprep_deriv)

    for sub in sorted(d for d in os.listdir(fp_root) if d.startswith("sub-")):
        sub_dir = os.path.join(fp_root, sub)
        if not os.path.isdir(sub_dir):
            continue

        for ses in sorted(d for d in os.listdir(sub_dir) if d.startswith("ses-")):
            ses_dir = os.path.join(sub_dir, ses)
            func_dir = os.path.join(ses_dir, "func")
            if not os.path.isdir(func_dir):
                continue

            for fname in sorted(os.listdir(func_dir)):
                if not fname.endswith("_echo-1_desc-preproc_bold.nii.gz"):
                    continue

                base = fname[:-len("_echo-1_desc-preproc_bold.nii.gz")]
                runs.append(
                    dict(
                        sub=sub,
                        ses=ses,
                        prefix=base,
                        func_dir=func_dir,
                    )
                )

    return runs


def check_inputs(run_info):
    func_dir = run_info["func_dir"]
    prefix = run_info["prefix"]

    echo1 = os.path.join(func_dir, prefix + "_echo-1_desc-preproc_bold.nii.gz")
    echo2 = os.path.join(func_dir, prefix + "_echo-2_desc-preproc_bold.nii.gz")
    echo3 = os.path.join(func_dir, prefix + "_echo-3_desc-preproc_bold.nii.gz")
    mask  = os.path.join(func_dir, prefix + "_desc-brain_mask.nii.gz")

    missing = []
    for label, path in [
        ("echo1", echo1),
        ("echo2", echo2),
        ("echo3", echo3),
        ("brain_mask", mask),
    ]:
        if not os.path.isfile(path):
            missing.append(label)

    if missing:
        return "MISSING", missing
    else:
        return "OK", []


def check_tedana_outputs(deriv_base, tedana_deriv, run_info):
    sub = run_info["sub"]
    ses = run_info["ses"]
    prefix = run_info["prefix"]

    tedana_dir = os.path.join(
        deriv_base,
        tedana_deriv,
        sub,
        ses,
        prefix,
    )

    if not os.path.isdir(tedana_dir):
        return "NOT_RUN", ["tedana_dir"], tedana_dir

    key_files = {
        "denoised_bold": "desc-denoised_bold.nii.gz",
        "optcom_bold":   "desc-optcom_bold.nii.gz",
        "tedana_report": "tedana_report.html",
        "ICA_status":    "desc-ICA_status_table.tsv",
    }

    missing = []
    for label, relname in key_files.items():
        path = os.path.join(tedana_dir, relname)
        if not os.path.isfile(path):
            missing.append(label)

    if missing:
        return "INCOMPLETE", missing, tedana_dir
    else:
        return "COMPLETE", [], tedana_dir


def main():
    parser = argparse.ArgumentParser(
        description="Check completeness of TEDANA ME-ICA outputs vs fMRIPrep ME inputs."
    )
    parser.add_argument(
        "--deriv-base",
        default=f"{TIGER_ROOT}/data/bids/derivatives",
        help="Base derivatives directory. Default: %(default)s",
    )
    parser.add_argument(
        "--fmriprep-deriv",
        default="fmriprep_me",
        help="Name of fMRIPrep derivatives directory. Default: %(default)s",
    )
    parser.add_argument(
        "--tedana-deriv",
        default="tedana",
        help="Name of TEDANA derivatives directory. Default: %(default)s",
    )
    parser.add_argument(
        "--output-tsv",
        default="tedana_completeness_summary.tsv",
        help="Name of TSV file (will be placed under QC/tedana). Default: %(default)s",
    )
    args = parser.parse_args()

    deriv_base = args.deriv_base
    fmriprep_deriv = args.fmriprep_deriv
    tedana_deriv = args.tedana_deriv

    # --- QC root for TEDANA ---
    qc_root = f"{TIGER_ROOT}/QC"
    qc_tedana_dir = os.path.join(qc_root, "tedana")
    os.makedirs(qc_tedana_dir, exist_ok=True)

    print("=== Checking TEDANA completeness ===")
    print(f"Deriv base:      {deriv_base}")
    print(f"fMRIPrep deriv:  {fmriprep_deriv}")
    print(f"TEDANA deriv:    {tedana_deriv}")
    print(f"QC TEDANA dir:   {qc_tedana_dir}")
    print()

    runs = find_me_runs(deriv_base, fmriprep_deriv)
    print(f"Found {len(runs)} multi-echo runs in fMRIPrep.")
    print()

    from collections import defaultdict
    stats = defaultdict(int)
    out_lines = []
    header = [
        "subject",
        "session",
        "task_run",
        "inputs_status",
        "tedana_status",
        "missing_inputs",
        "missing_tedana",
        "tedana_dir",
    ]
    out_lines.append("\t".join(header))

    for run_info in runs:
        sub = run_info["sub"]
        ses = run_info["ses"]
        prefix = run_info["prefix"]

        m = re.search(r"task-(.+)", prefix)
        task_run = m.group(1) if m else prefix

        inputs_status, missing_inputs = check_inputs(run_info)
        tedana_status, missing_tedana, tedana_dir = check_tedana_outputs(
            deriv_base, tedana_deriv, run_info
        )

        stats[f"inputs_{inputs_status}"] += 1
        stats[f"tedana_{tedana_status}"] += 1

        line = [
            sub,
            ses,
            task_run,
            inputs_status,
            tedana_status,
            ",".join(missing_inputs) if missing_inputs else "",
            ",".join(missing_tedana) if missing_tedana else "",
            tedana_dir,
        ]
        out_lines.append("\t".join(line))

    # Write TSV into QC/tedana
    out_path = os.path.join(qc_tedana_dir, args.output_tsv)
    with open(out_path, "w") as f:
        f.write("\n".join(out_lines))

    print("=== Summary ===")
    print(f"Inputs OK:          {stats.get('inputs_OK', 0)}")
    print(f"Inputs MISSING:     {stats.get('inputs_MISSING', 0)}")
    print(f"TEDANA COMPLETE:    {stats.get('tedana_COMPLETE', 0)}")
    print(f"TEDANA INCOMPLETE:  {stats.get('tedana_INCOMPLETE', 0)}")
    print(f"TEDANA NOT_RUN:     {stats.get('tedana_NOT_RUN', 0)}")
    print()
    print(f"Detailed TSV written to: {out_path}")
    print()


if __name__ == "__main__":
    main()
