#!/usr/bin/env python3
"""
Script Name: plan_feat_runs.py
Author:      Anastasios Dadiotis
Created:     12/12/2025
Last Modified: 12/12/2025

Description
-----------
Build a FEAT run plan (TSV) from already-generated design.fsf files.

This script scans a design bundle folder:
  GLMs/gambling_task/feats/<design_id>/

and creates:
  feat_run_plan.tsv

Each row corresponds to one FEAT run (one design.fsf).

The run plan is then consumed by a Slurm job-array runner which runs:
  feat <design.fsf>

Key design choices
------------------
- Generic: does not care about task/pipeline/confounds explicitly; it trusts design.fsf paths.
- Fast-fail checks: catch missing files, formatting issues, and npts mismatches before submitting.
- Rerun logic controlled by --mode:
    skip          : run only items without success marker
    resume        : rerun items without success marker (even if .feat exists)
    rerun_failed  : rerun items with failure marker or missing success marker
    overwrite     : always rerun (job will delete outputdir first)

Dry-run behaviour (A):
  Writes the plan, but will NOT overwrite an existing plan unless --force is provided.

Usage
-----
Example (dry run):
  python plan_feat_runs.py \
    --design-root $TIGER_ROOT/GLMs/gambling_task/feats/sanity_check_simple_tedana_set \
    --mode skip --dry-run

Example (filter):
  python plan_feat_runs.py \
    --design-root .../feats/<design_id> \
    --subjects sub-C01,sub-C21 \
    --runs run-01,run-03 \
    --mode resume

Outputs
-------
- <design_root>/feat_run_plan.tsv
"""

from __future__ import annotations
import argparse
import csv
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple


FSF_RE_OUTPUTDIR = re.compile(r'^set\s+fmri\(outputdir\)\s+"([^"]+)"\s*$')
FSF_RE_NPTS      = re.compile(r'^set\s+fmri\(npts\)\s+(\d+)\s*$')
FSF_RE_BOLD      = re.compile(r'^set\s+feat_files\(1\)\s+"([^"]+)"\s*$')
FSF_RE_CONFOUND  = re.compile(r'^set\s+confoundev_files\(1\)\s+"([^"]+)"\s*$')
FSF_RE_CUSTOM    = re.compile(r'^set\s+fmri\(custom(\d+)\)\s+"([^"]+)"\s*$')


@dataclass
class PlanRow:
    idx: int
    status: str
    reason: str
    fsf_path: str
    outputdir: str
    feat_dir: str
    subject: str
    run: str
    task: str
    pipeline: str
    design_id: str
    npts: str
    bold_path: str
    bold_dim4: str
    confound_path: str
    ev_count: int
    ev_missing: int
    ev_badcols: int
    confound_rows: str
    confound_has_header: str
    confound_has_na: str
    notes: str


def parse_design_context(design_root: Path, fsf_path: Path) -> Tuple[str, str, str, str, str]:
    """
    Infer subject/run/task/pipeline/design_id from folder structure.

    Expected:
      <design_root>/<pipeline>/<task>/<subject>/<run>/design.fsf
    """
    design_id = design_root.name
    rel = fsf_path.relative_to(design_root)
    parts = rel.parts

    # Expect exactly: pipeline/task/sub/run/design.fsf  -> 5 parts
    if len(parts) == 5 and parts[-1] == "design.fsf":
        pipeline, task, subject, run = parts[0], parts[1], parts[2], parts[3]
        return subject, run, task, pipeline, design_id

    return "NA", "NA", "NA", "NA", design_id


def parse_fsf(fsf_path: Path) -> Dict[str, object]:
    """Extract outputdir, npts, bold, confounds, EV custom paths from an FSF."""
    outputdir = None
    npts = None
    bold = None
    conf = None
    evs: Dict[int, str] = {}

    with fsf_path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")

            m = FSF_RE_OUTPUTDIR.match(line)
            if m:
                outputdir = m.group(1)
                continue

            m = FSF_RE_NPTS.match(line)
            if m:
                npts = int(m.group(1))
                continue

            m = FSF_RE_BOLD.match(line)
            if m:
                bold = m.group(1)
                continue

            m = FSF_RE_CONFOUND.match(line)
            if m:
                conf = m.group(1)
                continue

            m = FSF_RE_CUSTOM.match(line)
            if m:
                ev_idx = int(m.group(1))
                ev_path = m.group(2)
                evs[ev_idx] = ev_path
                continue

    ev_list = [evs[k] for k in sorted(evs.keys())]
    return {"outputdir": outputdir, "npts": npts, "bold": bold, "confounds": conf, "evs": ev_list}


def confound_checks(path: Path) -> Tuple[Optional[int], bool, bool]:
    """
    Return (n_rows, has_header, has_na).

    Rules:
    - Confounds must be numeric-only (no header)
    - Scientific notation (e.g. 1e-05) is valid
    - NA/NaN (any case) is forbidden
    """
    if not path.exists():
        return None, False, False

    n_rows = 0
    has_header = False
    has_na = False
    first_data_line_checked = False

    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if line == "":
                continue

            fields = line.split("\t")
            n_rows += 1

            # Header detection: first non-empty line must be fully numeric
            if not first_data_line_checked:
                for x in fields:
                    try:
                        float(x)
                    except ValueError:
                        has_header = True
                        break
                first_data_line_checked = True

            # NA detection (case-insensitive)
            for x in fields:
                if x.lower() in ("na", "nan"):
                    has_na = True
                    break

            # Early exit if both detected
            if has_header and has_na:
                break

    return n_rows, has_header, has_na



def ev_check_3cols(path: Path) -> bool:
    """Check EV file has exactly 3 tab-separated columns on all non-empty lines."""
    if not path.exists():
        return False
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if line == "":
                continue
            if len(line.split("\t")) != 3:
                return False
    return True


def get_bold_dim4_fslval(bold_path: Path) -> Optional[int]:
    """
    If fslval exists, return dim4. Otherwise return None.
    """
    if not bold_path.exists():
        return None
    if shutil.which("fslval") is None:
        return None
    try:
        out = subprocess.check_output(["fslval", str(bold_path), "dim4"], text=True).strip()
        return int(out)
    except Exception:
        return None


def decide_status(mode: str, feat_dir: Path, success_marker: Path, failure_marker: Path) -> Tuple[str, str]:
    """
    Decide status based on mode and markers.
    Status values: RUN / SKIP_DONE / RUN_RESUME / RUN_OVERWRITE / RUN_RERUN_FAILED
    """
    done = success_marker.exists()
    failed = failure_marker.exists()
    feat_exists = feat_dir.exists()

    if mode == "skip":
        if done:
            return "SKIP_DONE", "success marker exists"
        return "RUN", "no success marker"

    if mode == "resume":
        if done:
            return "SKIP_DONE", "success marker exists"
        return "RUN_RESUME", "no success marker"

    if mode == "rerun_failed":
        if done:
            return "SKIP_DONE", "success marker exists"
        if failed or feat_exists:
            return "RUN_RERUN_FAILED", "no success marker (treat as failed/incomplete)"
        return "RUN", "no success marker"

    if mode == "overwrite":
        return "RUN_OVERWRITE", "overwrite mode"

    raise ValueError(f"Unknown mode: {mode}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--design-root", required=True, help="Path to GLMs/gambling_task/feats/<design_id>")
    ap.add_argument("--subjects", default=None, help="Comma-separated subjects, e.g. sub-C01,sub-C21")
    ap.add_argument("--runs", default=None, help="Comma-separated runs, e.g. run-01,run-02")
    ap.add_argument("--mode", choices=["skip", "resume", "rerun_failed", "overwrite"], default="skip")
    ap.add_argument("--dry-run", action="store_true", help="Write plan but do not overwrite an existing plan unless --force")
    ap.add_argument("--force", action="store_true", help="Allow overwriting existing plan file")
    ap.add_argument("--out-name", default="feat_run_plan.tsv", help="Output TSV name inside design-root")
    args = ap.parse_args()

    design_root = Path(args.design_root).resolve()
    if not design_root.exists():
        raise SystemExit(f"Design root does not exist: {design_root}")

    subjects = None
    if args.subjects:
        subjects = set(s.strip() for s in args.subjects.split(",") if s.strip())
    runs = None
    if args.runs:
        runs = set(s.strip() for s in args.runs.split(",") if s.strip())

    # Find design.fsf files, excluding any inside *.feat directories
    fsfs_all = sorted(design_root.rglob("design.fsf"))
    fsfs = [
        fsf for fsf in fsfs_all
        if not any(part.endswith(".feat") for part in fsf.parts)
    ]

    filtered: List[Path] = []
    not_estimated: List[Path] = []
    for fsf in fsfs:
        subj, run, task, pipeline, _ = parse_design_context(design_root, fsf)
        if subjects and subj != "NA" and subj not in subjects:
            continue
        if runs and run != "NA" and run not in runs:
            continue
        # check_estimability.py / the design stage mark runs whose contrasts of
        # interest cannot be estimated (preregistration, sec. 8). They are not
        # run for this model and do not appear in the plan.
        if (fsf.parent / "NOT_ESTIMATED.txt").exists():
            not_estimated.append(fsf)
            continue
        filtered.append(fsf)

    plan_rows: List[PlanRow] = []
    n_run = n_skip_done = n_fail = 0

    for i, fsf_path in enumerate(filtered, start=1):
        subj, run, task, pipeline, design_id = parse_design_context(design_root, fsf_path)

        status = "FAIL_CHECK"
        reason = ""
        notes = ""

        info = parse_fsf(fsf_path)
        outputdir_s = info.get("outputdir")
        npts = info.get("npts")
        bold_s = info.get("bold")
        conf_s = info.get("confounds")
        evs = info.get("evs") or []

        # Basic FSF parsing checks
        if not outputdir_s:
            reason = "FSF missing fmri(outputdir)"
        elif npts is None:
            reason = "FSF missing fmri(npts)"
        elif not bold_s:
            reason = "FSF missing feat_files(1)"
        elif not conf_s:
            reason = "FSF missing confoundev_files(1)"
        else:
            outputdir = Path(str(outputdir_s))
            feat_dir = Path(str(outputdir_s) + ".feat")
            success_marker = feat_dir / "feat_done.ok"
            failure_marker = feat_dir / "feat_failed.txt"

            status, reason = decide_status(args.mode, feat_dir, success_marker, failure_marker)

            bold_p = Path(str(bold_s))
            conf_p = Path(str(conf_s))

            missing = []
            if not bold_p.exists():
                missing.append("BOLD")
            if not conf_p.exists():
                missing.append("CONFOUNDS")

            ev_missing = 0
            ev_badcols = 0
            for ev in evs:
                ev_p = Path(ev)
                if not ev_p.exists():
                    ev_missing += 1
                else:
                    if not ev_check_3cols(ev_p):
                        ev_badcols += 1

            conf_rows, conf_has_header, conf_has_na = confound_checks(conf_p)
            conf_rows_s = "" if conf_rows is None else str(conf_rows)

            bold_dim4 = get_bold_dim4_fslval(bold_p)
            bold_dim4_s = "" if bold_dim4 is None else str(bold_dim4)

            hard_fail_reasons = []
            if missing:
                hard_fail_reasons.append("missing: " + ",".join(missing))
            if ev_missing > 0:
                hard_fail_reasons.append(f"missing EV files: {ev_missing}")
            if ev_badcols > 0:
                hard_fail_reasons.append(f"bad EV colcount (!=3): {ev_badcols}")
            if conf_has_header:
                hard_fail_reasons.append("confounds has header")
            if conf_has_na:
                hard_fail_reasons.append("confounds has NA/NaN")
            if conf_rows is not None and npts is not None and conf_rows != npts:
                hard_fail_reasons.append(f"confounds rows ({conf_rows}) != npts ({npts})")
            if bold_dim4 is not None and npts is not None and bold_dim4 != npts:
                hard_fail_reasons.append(f"bold dim4 ({bold_dim4}) != npts ({npts})")
            if bold_dim4 is None:
                notes = (notes + " " if notes else "") + "bold dim4 check skipped (fslval missing or failed)"

            if hard_fail_reasons:
                status = "FAIL_CHECK"
                reason = "; ".join(hard_fail_reasons)

            plan_rows.append(
                PlanRow(
                    idx=i,
                    status=status,
                    reason=reason,
                    fsf_path=str(fsf_path),
                    outputdir=str(outputdir_s),
                    feat_dir=str(feat_dir),
                    subject=subj,
                    run=run,
                    task=task,
                    pipeline=pipeline,
                    design_id=design_id,
                    npts=str(npts) if npts is not None else "",
                    bold_path=str(bold_s),
                    bold_dim4=bold_dim4_s,
                    confound_path=str(conf_s),
                    ev_count=len(evs),
                    ev_missing=ev_missing,
                    ev_badcols=ev_badcols,
                    confound_rows=conf_rows_s,
                    confound_has_header=str(conf_has_header),
                    confound_has_na=str(conf_has_na),
                    notes=notes,
                )
            )

            if status.startswith("RUN"):
                n_run += 1
            elif status == "SKIP_DONE":
                n_skip_done += 1
            elif status == "FAIL_CHECK":
                n_fail += 1
            continue

        # Early parse failure
        plan_rows.append(
            PlanRow(
                idx=i,
                status="FAIL_CHECK",
                reason=reason,
                fsf_path=str(fsf_path),
                outputdir=str(info.get("outputdir") or ""),
                feat_dir=str((str(info.get("outputdir") or "")) + ".feat" if info.get("outputdir") else ""),
                subject=subj,
                run=run,
                task=task,
                pipeline=pipeline,
                design_id=design_id,
                npts=str(info.get("npts") or ""),
                bold_path=str(info.get("bold") or ""),
                bold_dim4="",
                confound_path=str(info.get("confounds") or ""),
                ev_count=len(info.get("evs") or []),
                ev_missing=0,
                ev_badcols=0,
                confound_rows="",
                confound_has_header="",
                confound_has_na="",
                notes="",
            )
        )
        n_fail += 1

    out_path = design_root / args.out_name

    if out_path.exists() and args.dry_run and not args.force:
        raise SystemExit(
            f"Plan file already exists and dry-run(A) forbids overwrite without --force:\n  {out_path}"
        )

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "idx","status","reason",
            "fsf_path","outputdir","feat_dir",
            "subject","run","task","pipeline","design_id",
            "npts","bold_path","bold_dim4","confound_path",
            "ev_count","ev_missing","ev_badcols",
            "confound_rows","confound_has_header","confound_has_na",
            "notes"
        ])
        for r in plan_rows:
            w.writerow([
                r.idx, r.status, r.reason,
                r.fsf_path, r.outputdir, r.feat_dir,
                r.subject, r.run, r.task, r.pipeline, r.design_id,
                r.npts, r.bold_path, r.bold_dim4, r.confound_path,
                r.ev_count, r.ev_missing, r.ev_badcols,
                r.confound_rows, r.confound_has_header, r.confound_has_na,
                r.notes
            ])

    print("\nFEAT run plan written:")
    print(f"  {out_path}")
    print("\nPlan summary:")
    print(f"  total designs found (after filters): {len(filtered)}")
    print(f"  NOT_ESTIMATED (left out of the plan): {len(not_estimated)}")
    print(f"  RUN items:   {n_run}")
    print(f"  SKIP_DONE:   {n_skip_done}")
    print(f"  FAIL_CHECK:  {n_fail}")
    print("\nNext step:")
    print("  Submit with submit_feat_array.sh (Slurm array) using this TSV.")


if __name__ == "__main__":
    main()