#!/usr/bin/env python3
"""
check_estimability.py -- the estimability gate between design and FEAT.

Preregistration (tiger_glm_spec.md, section 8):
  * record FEAT's rank-deficiency warning for every run and REPORT it, do not
    exclude on it;
  * if a design is genuinely singular so that a contrast of interest is not
    estimable, that run is NOT ESTIMATED for that model (reported with its
    cause); other models for the same run are unaffected;
  * split models: a participant can pass the whole-task 10-trial rule and still
    have an empty or near-empty cell in one run -> same rule.

The design stage already refuses to write a design when a contrast needs an EV
with no events at all (NOT_ESTIMATED.txt, stage "design"). This script handles
the subtler case: every EV has events, but the design is singular in a way that
takes a contrast with it -- e.g. four reject-cell modulators spanned by three
rejected trials. For every design.fsf it

  1. builds design.mat/.con with feat_model (confound file included), exactly
     as FEAT will, via design_qc.build_design_from_fsf;
  2. tests every contrast for estimability (row space of X, SVD;
     design_qc.is_estimable);
  3. records rank, column count, scaled condition number, and the event counts
     of the EVs each contrast uses (from the run's ev_manifest.tsv), so
     near-empty cells are visible even when they are estimable;
  4. writes NOT_ESTIMATED.txt (stage "estimability") into the run folder when a
     contrast is not estimable -- plan_feat_runs.py skips those runs -- and
     removes a stale one when the run is estimable again.

Output: <feats>/<design_id>/<pipeline>/run_status.tsv, which is design_status.tsv
(from run_designs_for_model.R) plus the columns above and a final `status`:
  ready | not_estimated | no_regressors | excluded_qc | no_bold | error

Usage
-----
  python check_estimability.py \\
      --design-root $TIGER_ROOT/GLMs/gambling_task/feats/tiger_glm5_motion12_acompcor5/vanilla/SkewedGambling \\
      [--subjects sub-C01,sub-C05] [--jobs 4]

FSL (feat_model) must be on PATH.
"""
import argparse
import datetime as dt
import re
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from design_qc import (build_design_from_fsf, is_estimable, read_design_con,  # noqa: E402
                       read_design_mat, read_fsf, scaled_condition_number)

CUSTOM_RE = re.compile(r'^set fmri\(custom(\d+)\)\s+"([^"]+)"')
EVTITLE_RE = re.compile(r'^set fmri\(evtitle(\d+)\)\s+"([^"]+)"')
CONW_RE = re.compile(r'^set fmri\(con_orig(\d+)\.(\d+)\)\s+(\S+)')
CONNAME_RE = re.compile(r'^set fmri\(conname_orig\.(\d+)\)\s+"([^"]*)"')


def fsf_details(fsf: Path):
    """EV titles, the regressor folder, and which EV titles each contrast uses."""
    titles, customs, weights, names = {}, {}, {}, {}
    for line in fsf.read_text().splitlines():
        s = line.strip()
        for rx, store in ((EVTITLE_RE, titles), (CUSTOM_RE, customs)):
            m = rx.match(s)
            if m:
                store[int(m.group(1))] = m.group(2)
        m = CONW_RE.match(s)
        if m and float(m.group(3)) != 0:
            weights.setdefault(int(m.group(1)), []).append(int(m.group(2)))
        m = CONNAME_RE.match(s)
        if m:
            names[int(m.group(1))] = m.group(2)
    reg_dir = Path(customs[min(customs)]).parent if customs else None
    used = {names.get(c, f"con{c}"): [titles.get(e, f"EV{e}") for e in evs]
            for c, evs in weights.items()}
    return reg_dir, used


def check_run(args):
    subject, run, fsf = args
    out = dict(subject=subject, run=run, n_cols=np.nan, rank=np.nan,
               rank_deficient="", cond=np.nan, n_contrasts=np.nan,
               not_estimable="", contrast_ev_counts="", check_error="")
    try:
        info = read_fsf(fsf)
        with tempfile.TemporaryDirectory() as tmp:
            mat, con = build_design_from_fsf(fsf, Path(tmp), info.get("confound_file"))
            X = read_design_mat(mat)
            con_names, C = read_design_con(con)
        p = X.shape[1]
        norms = np.linalg.norm(X, axis=0)
        Xn = X[:, norms > 0] / norms[norms > 0]
        s = np.linalg.svd(Xn, compute_uv=False)
        # same relative cutoff as design_qc.is_estimable (text design.mat ~7 digits)
        rank = int((s > s[0] * 1e-6).sum()) if s.size else 0
        out.update(n_cols=p, rank=rank, rank_deficient="yes" if rank < p else "no",
                   cond=scaled_condition_number(X),
                   n_contrasts=0 if C is None else C.shape[0])
        bad = []
        if C is not None:
            for name, c in zip(con_names, C):
                if not is_estimable(X, c[:p]):
                    bad.append(name)
        out["not_estimable"] = ";".join(bad)

        reg_dir, used = fsf_details(fsf)
        man = reg_dir / "ev_manifest.tsv" if reg_dir else None
        if man and man.is_file():
            m = pd.read_csv(man, sep="\t")
            n_ev = dict(zip(m["name"], m["n_events"]))
            evs = sorted({e for lst in used.values() for e in lst if e in n_ev})
            out["contrast_ev_counts"] = ";".join(f"{e}={int(n_ev[e])}" for e in evs)
    except Exception as e:  # recorded, never fatal for the other runs
        out["check_error"] = f"{type(e).__name__}: {e}"
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--design-root", required=True,
                    help=".../feats/<design_id>/<pipeline>/<task> containing sub-*/run-*")
    ap.add_argument("--subjects", default=None, help="comma list (sub- prefix optional)")
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()

    root = Path(args.design_root).resolve()
    if not root.is_dir():
        sys.exit(f"design root not found: {root}")
    pipe_dir = root.parent
    keep = None
    if args.subjects:
        keep = {s if s.startswith("sub-") else f"sub-{s}"
                for s in args.subjects.split(",") if s.strip()}

    todo = []
    for fsf in sorted(root.glob("sub-*/run-*/design.fsf")):
        sub, run = fsf.parent.parent.name, fsf.parent.name
        if keep and sub not in keep:
            continue
        todo.append((sub, run, fsf))
    print(f"design root : {root}")
    print(f"designs     : {len(todo)}")

    if args.jobs > 1:
        with ProcessPoolExecutor(args.jobs) as ex:
            results = list(ex.map(check_run, todo))
    else:
        results = [check_run(t) for t in todo]

    now = dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    model_label = f"{pipe_dir.parent.name} {pipe_dir.name}"
    for (sub, run, fsf), r in zip(todo, results):
        marker = fsf.parent / "NOT_ESTIMATED.txt"
        if r["not_estimable"]:
            marker.write_text("\n".join([
                f"{model_label} {sub} {run}: NOT ESTIMATED for this model",
                "Stage:  estimability (feat_model design; contrast not in the row space of X)",
                f"Reason: contrast(s) not estimable: {r['not_estimable']}",
                f"Detail: rank {r['rank']}/{r['n_cols']}; EV event counts: {r['contrast_ev_counts']}",
                f"Date:   {now}", ""]))
        elif marker.exists():
            marker.unlink()

    est = pd.DataFrame(results)
    status_file = pipe_dir / "design_status.tsv"
    if status_file.is_file():
        ds = pd.read_csv(status_file, sep="\t", dtype=str).fillna("")
    else:
        ds = est[["subject", "run"]].assign(status="designed", reason="")
    ds = ds.rename(columns={"status": "design_status", "reason": "design_reason"})

    out_file = pipe_dir / "run_status.tsv"
    old = pd.read_csv(out_file, sep="\t", dtype=str).fillna("") if out_file.is_file() else None

    merged = ds.merge(est, on=["subject", "run"], how="left", suffixes=("", "_est"))
    if old is not None and keep:
        # keep earlier estimability results for subjects not checked this time
        prev = old.set_index(["subject", "run"])
        for i, row in merged.iterrows():
            k = (row["subject"], row["run"])
            if row["subject"] not in keep and k in prev.index:
                for col in est.columns:
                    if col in prev.columns and col not in ("subject", "run"):
                        merged.at[i, col] = prev.at[k, col]

    def final(row):
        d = row.get("design_status", "")
        if d != "designed":
            return d or "unknown"
        if str(row.get("check_error", "") or "") not in ("", "nan"):
            return "error"
        if str(row.get("not_estimable", "") or "") not in ("", "nan"):
            return "not_estimated"
        if str(row.get("n_cols", "") or "") in ("", "nan"):
            return "unchecked"
        return "ready"

    merged.insert(2, "status", merged.apply(final, axis=1))
    def reason(row):
        if row["status"] == "not_estimated" and row.get("design_status") == "designed":
            return f"not estimable: {row['not_estimable']}"
        if row["status"] == "error" and row.get("design_status") == "designed":
            return str(row.get("check_error", ""))
        return row.get("design_reason", "")
    merged.insert(3, "reason", merged.apply(reason, axis=1))
    merged.to_csv(out_file, sep="\t", index=False, float_format="%.6g")

    counts = merged["status"].value_counts().to_dict()
    n_rd = int((merged.get("rank_deficient", pd.Series(dtype=str)) == "yes").sum())
    print(f"run status  : " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))
    print(f"rank-deficient designs (reported, not excluded): {n_rd}")
    for _, r in merged[merged["status"] == "not_estimated"].iterrows():
        print(f"  NOT ESTIMATED {r['subject']} {r['run']}: {r['reason']}")
    print(f"written     : {out_file}")
    return 1 if (merged["status"] == "error").any() else 0


if __name__ == "__main__":
    sys.exit(main())
