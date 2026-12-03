#!/usr/bin/env python3
"""
add_tedana_rejected.py -- append tedana's REJECTED components, orthogonalised
against its ACCEPTED components, to the confound files written by
make_confounds_from_yaml.R.

Why
---
Option 1 of the Tiger GLM comparison fits FEAT on fMRIPrep-ME's MNI optimally
combined image and removes tedana noise INSIDE the GLM, so FEAT counts the
degrees of freedom the noise regressors use. tedana's components come from a
spatial ICA, so the time courses of accepted (BOLD) and rejected (noise)
components can share variance. Regressing the rejected ones as they are would
remove that shared variance -- part of it signal. Orthogonalising them against
the accepted components first keeps every bit of variance the accepted
components can explain:

    R_orth = R - [1, A] @ lstsq([1, A], R)

This is the "orthogonalize the noise components w.r.t. the accepted
components" approach in https://tedana.readthedocs.io/en/stable/denoising.html
(also what tedana's --tedort does). Only the rejected components are
orthogonalised; the motion and aCompCor columns are left exactly as the R
script wrote them, so they match the vanilla pipeline.

What it does, per run
---------------------
  input   GLMs/gambling_task/confounds/<pipeline>/<confset>/<task>/<sub>/
              <sub>_ses-S01_task-<task>[_run-NN]_confounds_<confset>.tsv
          (headerless, written by make_confounds_from_yaml.R)
          data/bids_mppca_denoised/derivatives/tedana/<sub>/ses-S01/<prefix>/
              desc-ICA_mixing.tsv, desc-tedana_metrics.tsv
  output  the same .tsv with the orthogonalised rejected components appended
          (the R-written columns are kept byte for byte), plus a .json sidecar
          naming every column and recording QC numbers; and a summary table
          QC/confounds_tedorth/<pipeline>/<confset>/<task>/summary.tsv
          rebuilt from all sidecars.

Safe to re-run: a file that already has the components is recognised and left
alone. If a run cannot be processed, its confound file is renamed to
*.tsv.no_tedana so a design can never silently use motion + aCompCor only, and
the script exits 1.

Usage
-----
  python add_tedana_rejected.py --pipeline mppca_optcom \\
      --confset motion12_acompcor5_tedorth --task SkewedGambling
  python add_tedana_rejected.py ... --subjects sub-C01,sub-C05

Date:    19/11/2026
Project: Tiger
"""

import argparse
import datetime as dt
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

# pipeline id -> tedana derivatives that belong to that pipeline's BOLD data
TEDANA_ROOTS = {
    "mppca_optcom": "data/bids_mppca_denoised/derivatives/tedana",
}
SESSION = "ses-S01"
FMT = "%.10g"


# ---------------------------------------------------------------------------
# core
# ---------------------------------------------------------------------------
def orthogonalize(rejected, accepted):
    """Return the rejected time courses with everything the accepted ones (and
    a constant) can explain projected out. Both inputs are time x components."""
    R = rejected - rejected.mean(axis=0)
    if accepted.shape[1] == 0:
        return R
    A = np.column_stack([np.ones(len(R)), accepted - accepted.mean(axis=0)])
    beta = np.linalg.lstsq(A, R, rcond=None)[0]
    return R - A @ beta


def max_abs_corr(X, Y):
    """Largest |Pearson r| between any column of X and any column of Y."""
    if X.shape[1] == 0 or Y.shape[1] == 0:
        return 0.0
    def z(M):
        M = M - M.mean(axis=0)
        n = np.linalg.norm(M, axis=0)
        n[n == 0] = 1.0
        return M / n
    return float(np.abs(z(X).T @ z(Y)).max())


def load_components(ted_dir):
    mixing = pd.read_table(ted_dir / "desc-ICA_mixing.tsv")
    metrics = pd.read_table(ted_dir / "desc-tedana_metrics.tsv")
    labels = set(metrics["classification"])
    if not labels <= {"accepted", "rejected"}:
        raise ValueError(f"unexpected tedana classifications {sorted(labels)}; "
                         "only accepted/rejected are handled")
    acc = metrics.loc[metrics["classification"] == "accepted", "Component"].tolist()
    rej = metrics.loc[metrics["classification"] == "rejected", "Component"].tolist()
    missing = [c for c in acc + rej if c not in mixing.columns]
    if missing:
        raise ValueError(f"components in the metrics table but not in the mixing matrix: {missing[:5]}")
    return mixing, acc, rej


def process_file(conf_file, ted_dir, base_names):
    """Append the orthogonalised rejected components to one confound file.
    Returns (status, sidecar dict)."""
    lines = conf_file.read_text().splitlines()
    rows = [ln.split("\t") for ln in lines if ln.strip()]
    ncols = {len(r) for r in rows}
    if len(ncols) != 1:
        raise ValueError(f"ragged confound file ({sorted(ncols)} columns)")
    ncol = ncols.pop()
    n_base = len(base_names)

    mixing, acc, rej = load_components(ted_dir)
    if len(mixing) != len(rows):
        raise ValueError(f"{len(mixing)} volumes in the mixing matrix vs "
                         f"{len(rows)} rows in the confound file")

    A = mixing[acc].to_numpy(float)
    R = mixing[rej].to_numpy(float)
    R_orth = orthogonalize(R, A)
    new_names = [f"{c}_orth" for c in rej]

    if ncol == n_base:
        status = "added"
    elif ncol == n_base + len(rej):
        have = np.array([r[n_base:] for r in rows], dtype=float)
        if not np.allclose(have, R_orth, rtol=1e-6, atol=1e-8):
            raise ValueError("file already has the right number of extra columns "
                             "but they do not match the tedana components")
        status = "already added"
    else:
        raise ValueError(f"{ncol} columns; expected {n_base} (base) or "
                         f"{n_base + len(rej)} (base + {len(rej)} rejected)")

    base = np.array([r[:n_base] for r in rows], dtype=float)
    full = np.column_stack([base, R_orth])
    zf = full - full.mean(axis=0)
    sd = zf.std(axis=0)
    zf = zf[:, sd > 0] / sd[sd > 0]
    ss_r = float((R - R.mean(axis=0)).var(axis=0).sum())
    sidecar = {
        "columns": list(base_names) + new_names,
        "n_base": n_base,
        "n_accepted": len(acc),
        "n_rejected": len(rej),
        "n_volumes": len(rows),
        "rejected_variance_kept": float(R_orth.var(axis=0).sum() / ss_r) if ss_r > 0 else None,
        "max_abs_corr_rejected_orth_vs_accepted": max_abs_corr(R_orth, A),
        "n_columns": full.shape[1],
        "rank": int(np.linalg.matrix_rank(zf)),
        "n_constant_columns": int((sd == 0).sum()),
        "condition_number": float(np.linalg.cond(zf)),
        "method": "R_orth = R - [1, A] @ lstsq([1, A], R); A = accepted, R = rejected "
                  "(tedana mixing matrix). Only the rejected components are orthogonalised.",
        "reference": "https://tedana.readthedocs.io/en/stable/denoising.html",
        "tedana_dir": str(ted_dir),
        "created": dt.datetime.now().isoformat(timespec="seconds"),
        "script": os.path.abspath(__file__),
    }
    if not acc:
        sidecar["warning"] = "no accepted components; rejected components used as they are"
    if not rej:
        sidecar["warning"] = "no rejected components; base columns only"

    if status == "added":
        out = [ln + "".join("\t" + FMT % v for v in R_orth[i])
               for i, ln in enumerate(ln for ln in lines if ln.strip())]
        tmp = conf_file.with_suffix(".tsv.tmp")
        tmp.write_text("\n".join(out) + "\n")
        os.replace(tmp, conf_file)
    return status, sidecar


# ---------------------------------------------------------------------------
# summary table, rebuilt from every sidecar so partial runs never truncate it
# ---------------------------------------------------------------------------
def write_summary(conf_root, out_tsv):
    recs = []
    for js in sorted(conf_root.glob("sub-*/*.json")):
        d = json.loads(js.read_text())
        m = re.match(r"(sub-[^_]+)_ses-[^_]+_task-[^_]+(?:_(run-\d+))?_confounds_", js.name)
        recs.append({
            "subject": m.group(1) if m else "",
            "run": (m.group(2) or "") if m else "",
            "n_volumes": d.get("n_volumes"),
            "n_accepted": d.get("n_accepted"),
            "n_rejected": d.get("n_rejected"),
            "n_columns": d.get("n_columns"),
            "rank": d.get("rank"),
            "condition_number": d.get("condition_number"),
            "rejected_variance_kept": d.get("rejected_variance_kept"),
            "max_abs_corr_vs_accepted": d.get("max_abs_corr_rejected_orth_vs_accepted"),
            "warning": d.get("warning", ""),
        })
    if recs:
        out_tsv.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(recs).to_csv(out_tsv, sep="\t", index=False, float_format="%.6g")
    return len(recs)


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base-dir", default=f"{TIGER_ROOT}")
    ap.add_argument("--pipeline", required=True)
    ap.add_argument("--confset", required=True)
    ap.add_argument("--task", required=True)
    ap.add_argument("--subjects", default=None,
                    help="comma list, e.g. sub-C01,C05 (default: all with confound files)")
    ap.add_argument("--yaml", default=None,
                    help="confound_sets.yml (default: <base>/code/04_glm/00_configs/confound_sets.yml)")
    args = ap.parse_args()

    base = Path(args.base_dir)
    ypath = Path(args.yaml) if args.yaml else base / "code/04_glm/00_configs/confound_sets.yml"
    csets = (yaml.safe_load(ypath.read_text()) or {}).get("confound_sets", {})
    cset = csets.get(args.confset)
    if cset is None:
        sys.exit(f"ERROR: confound set '{args.confset}' not in {ypath}")
    mode = cset.get("tedana_rejected")
    if not mode:
        print(f"confound set '{args.confset}' has no tedana_rejected key: nothing to do")
        return 0
    if mode != "orthogonalized":
        sys.exit(f"ERROR: tedana_rejected: '{mode}' is not supported (only 'orthogonalized')")
    if args.pipeline not in TEDANA_ROOTS:
        sys.exit(f"ERROR: pipeline '{args.pipeline}' has no tedana components "
                 f"(supported: {', '.join(TEDANA_ROOTS)})")
    scrub = cset.get("scrubbing") or {}
    cols = cset.get("columns") or {}
    if scrub.get("use") or cols.get("include_motion_outliers"):
        sys.exit("ERROR: scrubbing columns are not supported here (their count varies)")
    base_names = list(cols.get("include") or [])
    if not base_names:
        sys.exit("ERROR: the confound set lists no columns")

    conf_root = base / "GLMs/gambling_task/confounds" / args.pipeline / args.confset / args.task
    ted_root = base / TEDANA_ROOTS[args.pipeline]
    files = sorted(conf_root.glob(f"sub-*/sub-*_confounds_{args.confset}.tsv"))
    if args.subjects:
        keep = {s if s.startswith("sub-") else f"sub-{s}" for s in args.subjects.split(",") if s.strip()}
        files = [f for f in files if f.parent.name in keep]
    if not files:
        sys.exit(f"ERROR: no confound files under {conf_root} -- run make_confounds_from_yaml.R first")

    print(f"confound set : {args.confset} (base columns: {len(base_names)})")
    print(f"pipeline     : {args.pipeline}")
    print(f"task         : {args.task}")
    print(f"files        : {len(files)}")
    print(f"tedana from  : {ted_root}")

    counts = {"added": 0, "already added": 0, "failed": 0}
    for f in files:
        prefix = f.name.split("_confounds_")[0]
        ted_dir = ted_root / f.parent.name / SESSION / prefix
        try:
            status, side = process_file(f, ted_dir, base_names)
            f.with_suffix(".json").write_text(json.dumps(side, indent=2) + "\n")
            counts[status] += 1
            print(f"  {status:13s} {prefix}: +{side['n_rejected']} rejected "
                  f"(accepted {side['n_accepted']}), variance kept "
                  f"{side['rejected_variance_kept'] if side['rejected_variance_kept'] is None else round(side['rejected_variance_kept'], 3)}, "
                  f"max|r| vs accepted {side['max_abs_corr_rejected_orth_vs_accepted']:.1e}, "
                  f"rank {side['rank']}/{side['n_columns']}"
                  + (f"  WARNING: {side['warning']}" if side.get("warning") else ""))
        except Exception as e:  # keep going, but never leave a base-only file behind
            counts["failed"] += 1
            aside = f.with_name(f.name + ".no_tedana")
            os.replace(f, aside)
            print(f"  FAILED        {prefix}: {type(e).__name__}: {e}\n"
                  f"                moved to {aside.name}", file=sys.stderr)

    summary = base / "QC/confounds_tedorth" / args.pipeline / args.confset / args.task / "summary.tsv"
    n = write_summary(conf_root, summary)
    print(f"\nadded {counts['added']}, already added {counts['already added']}, failed {counts['failed']}")
    print(f"summary ({n} runs): {summary}")
    return 1 if counts["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
