#!/usr/bin/env python3
"""
feat_status.py -- one status table per model/pipeline after (or during) FEAT.

Reads <feats>/<design_id>/<pipeline>/run_status.tsv (written by
check_estimability.py) and, for every run that was ready for FEAT, looks at the
markers submit_feat_array.sh leaves in <run>/<run>.feat/:

  feat_done.ok       -> feat_done
  feat_failed.txt    -> feat_failed
  (neither)          -> pending
  rank_warning.txt   -> rank_warning = yes (reported, never excluded on)

Writes <feats>/<design_id>/<pipeline>/feat_status.tsv and prints one summary
line. With --summary-only it prints only that line (used by
submit_tiger_glms.sh --stage status for a table across models).

For a trial-wise model (a design whose model has a per_trial EV) it also writes
trialwise_index.tsv: subject, run, cope, trial, onset, cope/varcope paths -- the
map from each run's copes to the true trial numbers, taken from the
EV##_<name>_trialmap.tsv sidecars of the regressor stage. Cope k of a run is the
k-th trial regressor because the trial-wise design carries one contrast per
trial and nothing else.

Usage
-----
  python feat_status.py --design-dir $TIGER_ROOT/GLMs/gambling_task/feats/tiger_glm1_motion12_acompcor5/vanilla
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

CUSTOM_RE = re.compile(r'^set fmri\(custom(\d+)\)\s+"([^"]+)"')


def trialwise_index(task_dir: Path, done: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in done.iterrows():
        run_dir = task_dir / r["subject"] / r["run"]
        fsf = run_dir / "design.fsf"
        feat = run_dir / f"{r['run']}.feat"
        if not fsf.is_file():
            continue
        trial_files = []
        for line in fsf.read_text().splitlines():
            m = CUSTOM_RE.match(line.strip())
            if m and re.search(r"_trial\d+\.tsv$", m.group(2)):
                trial_files.append(Path(m.group(2)))
        if not trial_files:
            continue
        # one trialmap per per-trial EV; read them in EV order
        maps = sorted({re.sub(r"_trial\d+\.tsv$", "_trialmap.tsv", str(f)) for f in trial_files})
        k = 0
        for mp in maps:
            tm = pd.read_csv(mp, sep="\t")
            ev = Path(mp).name.replace("_trialmap.tsv", "")
            for _, t in tm.iterrows():
                k += 1
                rows.append(dict(subject=r["subject"], run=r["run"], ev=ev, cope=k,
                                 trial=int(t["trial"]), onset=float(t["onset"]),
                                 cope_path=str(feat / "stats" / f"cope{k}.nii.gz"),
                                 varcope_path=str(feat / "stats" / f"varcope{k}.nii.gz")))
        if k != len(trial_files):
            print(f"WARNING {r['subject']} {r['run']}: {k} trialmap rows vs "
                  f"{len(trial_files)} trial regressors in the design", file=sys.stderr)
    out = pd.DataFrame(rows)
    if len(out):
        out["exists"] = out["cope_path"].map(lambda p: Path(p).is_file())
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--design-dir", required=True, help=".../feats/<design_id>/<pipeline>")
    ap.add_argument("--task", default="SkewedGambling")
    ap.add_argument("--summary-only", action="store_true")
    args = ap.parse_args()

    d = Path(args.design_dir).resolve()
    label = f"{d.parent.name}/{d.name}"
    rs = d / "run_status.tsv"
    if not rs.is_file():
        print(f"{label:58s} no run_status.tsv (build/estimability not run yet)")
        return 1
    st = pd.read_csv(rs, sep="\t", dtype=str).fillna("")
    task_dir = d / args.task

    feat_state, rank = [], []
    for _, r in st.iterrows():
        feat = task_dir / r["subject"] / r["run"] / f"{r['run']}.feat"
        if r["status"] != "ready":
            feat_state.append(""); rank.append(""); continue
        if (feat / "feat_done.ok").is_file():
            feat_state.append("feat_done")
        elif (feat / "feat_failed.txt").is_file():
            feat_state.append("feat_failed")
        else:
            feat_state.append("pending")
        rank.append("yes" if (feat / "rank_warning.txt").is_file() else "")
    st["feat"] = feat_state
    st["rank_warning"] = rank

    n = lambda col, val: int((st[col] == val).sum())
    n_subj_done = st.loc[st["feat"] == "feat_done", "subject"].nunique()
    line = (f"{label:58s} runs={len(st):4d} ready={n('status','ready'):4d} "
            f"not_est={n('status','not_estimated'):3d} other={len(st) - n('status','ready') - n('status','not_estimated'):3d} | "
            f"done={n('feat','feat_done'):4d} failed={n('feat','feat_failed'):3d} "
            f"pending={n('feat','pending'):4d} rank_warn={n('rank_warning','yes'):3d} "
            f"subjects_done={n_subj_done}")
    print(line)
    if args.summary_only:
        return 0

    keep = [c for c in ["subject", "run", "status", "reason", "feat", "rank_warning",
                        "n_cols", "rank", "cond", "omitted_evs", "contrast_ev_counts"] if c in st]
    st[keep].to_csv(d / "feat_status.tsv", sep="\t", index=False)
    print(f"written: {d / 'feat_status.tsv'}")

    done = st[st["feat"] == "feat_done"]
    if len(done) and any(_has_trials(task_dir, r) for _, r in done.head(1).iterrows()):
        idx = trialwise_index(task_dir, done)
        if len(idx):
            idx.to_csv(d / "trialwise_index.tsv", sep="\t", index=False)
            print(f"trial-wise index: {d / 'trialwise_index.tsv'} "
                  f"({len(idx)} copes, {idx['subject'].nunique()} subjects, "
                  f"{int(idx['exists'].sum())} files present)")
    return 0


def _has_trials(task_dir, r):
    fsf = task_dir / r["subject"] / r["run"] / "design.fsf"
    return fsf.is_file() and "_trial0" in fsf.read_text()


if __name__ == "__main__":
    sys.exit(main())
