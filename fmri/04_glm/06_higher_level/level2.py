#!/usr/bin/env python3
"""
level2.py -- second level (fixed effects across a participant's runs) for the
Tiger first-level GLMs.

Subcommands (run them in this order; each one reads what the previous one left):

  reg     Mumford's FEAT registration workaround on every finished first-level
          run: reg/example_func2standard.mat = identity, reg/standard.nii.gz =
          the run's own mean_func. The data are already in MNI space
          (MNI152NLin2009cAsym, 2.5 mm), so higher-level FEAT then resamples
          nothing. Only adds a reg/ folder (+ marker); level-1 results untouched.
  plan    Per participant: pick the runs that go in, write one fixed-effects
          .fsf, and a plan table for the Slurm array (submit_level2_array.sh).
  submit  sbatch the plan as an array (one task per participant).
  check   After FEAT: outputs complete, dof = sum of the runs' dof, and the
          registration really was an identity (reg_standard copes == level-1
          copes).

Runs that go into a participant's fixed effects
  * first-level FEAT finished (feat_done.ok), and
  * run status 'ready' in run_status.tsv (so not NOT_ESTIMATED), and
  * not listed in the run-exclusion file of the analysis config.
  A participant with only 1 usable run gets no fixed-effects analysis (FEAT
  needs >= 2 inputs); that run's .feat goes to the group level directly
  (status SINGLE_RUN in the plan).
  A run that is 'ready' but whose FEAT has not finished blocks the participant
  (FAIL_CHECK): it is never silently dropped.

Layout
  GLMs/gambling_task/level2/<model>_<confset>/<pipeline>/
      sub-XX.gfeat/            FEAT output (copeK.feat = level-1 contrast K)
      fsf/sub-XX.fsf           the exact design used
      inputs.tsv               participant -> runs used / left out, with reasons
      contrasts.tsv            cope number -> contrast name (from level 1)
      level2_plan.tsv          one row per participant, read by the array job
      level2_status.tsv        written by `check`

Usage (from code/04_glm)
  python 06_higher_level/level2.py reg    --model tiger_glm1 --option both --dry-run
  python 06_higher_level/level2.py reg    --model tiger_glm1 --option both
  python 06_higher_level/level2.py plan   --model tiger_glm1 --option both
  python 06_higher_level/level2.py submit --model tiger_glm1 --option both [--dry-run]
  python 06_higher_level/level2.py check  --model tiger_glm1 --option both
Options: --subjects sub-C01,C05 (default: the config's sample), --mode
skip|rerun_failed|overwrite (plan; default skip), --config <yml>.
"""
import argparse
import csv
import datetime as dt
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CODE = HERE.parent
sys.path.insert(0, str(CODE / "utils"))
import tiger_config  # noqa: E402

PROJECT = tiger_config.PROJECT
GLM_ROOT = PROJECT / "GLMs/gambling_task"
FSLDIR = Path(os.environ.get("FSLDIR", "/usr/local/fsl"))
IDENT = FSLDIR / "etc/flirtsch/ident.mat"
MARKER = "IDENTITY_REG_WORKAROUND.txt"
DONE = "level2_done.ok"
FAILED = "level2_failed.txt"


# --------------------------------------------------------------------------- config
def options(cfg, which):
    opts = cfg.get("options") or {}
    keys = sorted(opts) if which == "both" else [which]
    out = []
    for k in keys:
        if k not in opts:
            sys.exit(f"ERROR: option {k} not in config (have {', '.join(sorted(opts))})")
        out.append((k, opts[k]["pipeline"], opts[k]["confset"]))
    return out


def subjects(cfg, arg):
    if arg:
        return sorted(s if s.startswith("sub-") else f"sub-{s}" for s in arg.split(",") if s.strip())
    return tiger_config.subjects(cfg)


def run_exclusions(cfg):
    rel = cfg.get("run_exclusions")
    out = {}
    if rel:
        p = PROJECT / rel
        if p.is_file():
            with p.open() as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    s = r["subject"].strip()
                    s = s if s.startswith("sub-") else f"sub-{s}"
                    out[(s, r["run"].strip())] = r.get("reason", "").strip() or "excluded in config"
    return out


def l1_root(model, pipeline, confset, task):
    return GLM_ROOT / "feats" / f"{model}_{confset}" / pipeline


LEVEL2_ROOT = GLM_ROOT / "level2"


def l2_root(model, pipeline, confset):
    return LEVEL2_ROOT / f"{model}_{confset}" / pipeline


def feat_dir(root, task, subj, run):
    return root / task / subj / run / f"{run}.feat"


def read_run_status(root):
    p = root / "run_status.tsv"
    if not p.is_file():
        sys.exit(f"ERROR: {p} not found -- build the designs first")
    with p.open() as f:
        return {(r["subject"], r["run"]): r for r in csv.DictReader(f, delimiter="\t")}


def contrast_names(feat):
    names = {}
    for line in (feat / "design.con").read_text().splitlines():
        m = re.match(r"/ContrastName(\d+)\s+(.*)", line)
        if m:
            names[int(m.group(1))] = m.group(2).strip()
    return [names[k] for k in sorted(names)]


# --------------------------------------------------------------------------- reg
def cmd_reg(cfg, args):
    task = cfg["task"]
    n_new = n_have = n_skip = n_bad = 0
    for k, pipe, conf in options(cfg, args.option):
        root = l1_root(args.model, pipe, conf, task)
        print(f"== option {k}: {root}")
        for subj in subjects(cfg, args.subjects):
            for run in cfg["runs"]:
                f = feat_dir(root, task, subj, run)
                if not f.is_dir():
                    continue
                if not (f / "feat_done.ok").is_file():
                    print(f"  skip (FEAT not finished)       {subj} {run}"); n_skip += 1; continue
                reg = f / "reg"
                if (reg / MARKER).is_file():
                    n_have += 1; continue
                if reg.exists():
                    # a reg/ we did not make = a real registration: never overwrite it
                    print(f"  REFUSED (reg/ exists, not ours) {f}"); n_bad += 1; continue
                if not (f / "mean_func.nii.gz").is_file():
                    print(f"  REFUSED (no mean_func)         {f}"); n_bad += 1; continue
                n_new += 1
                if args.dry_run:
                    continue
                reg.mkdir()
                shutil.copyfile(IDENT, reg / "example_func2standard.mat")
                shutil.copyfile(IDENT, reg / "standard2example_func.mat")
                shutil.copyfile(f / "mean_func.nii.gz", reg / "standard.nii.gz")
                shutil.rmtree(f / "reg_standard", ignore_errors=True)  # from any earlier higher-level attempt
                (reg / MARKER).write_text(
                    "Identity registration workaround (Mumford): the data are already in\n"
                    "MNI152NLin2009cAsym 2.5 mm, so example_func2standard.mat = identity and\n"
                    "standard.nii.gz = this run's mean_func. Higher-level FEAT resamples nothing.\n"
                    f"created: {dt.datetime.now().isoformat(timespec='seconds')}  by {Path(__file__).name}\n")
    verb = "would add" if args.dry_run else "added"
    print(f"\n{verb} {n_new}, already had {n_have}, FEAT not finished {n_skip}, refused {n_bad}")
    return 1 if n_bad else 0


# --------------------------------------------------------------------------- fsf
def fe_fsf(inputs, outdir, ncope):
    """Higher-level fixed-effects design: one group-mean EV, one contrast."""
    n = len(inputs)
    L = [
        "# Tiger level 2: fixed effects across a participant's runs (written by level2.py)",
        "set fmri(version) 6.00", "set fmri(inmelodic) 0",
        "set fmri(level) 2",
        "set fmri(analysis) 2",            # stats only (no post-stats at level 2)
        "set fmri(relative_yn) 0", "set fmri(help_yn) 1", "set fmri(featwatcher_yn) 0",
        "set fmri(sscleanup_yn) 0",
        f'set fmri(outputdir) "{outdir}"',
        "set fmri(tr) 1.5",
        f"set fmri(npts) {n}", "set fmri(ndelete) 0", "set fmri(tagfirst) 1",
        f"set fmri(multiple) {n}",
        "set fmri(inputtype) 1",           # lower-level FEAT directories
        "set fmri(filtering_yn) 0", "set fmri(brain_thresh) 10", "set fmri(critical_z) 5.3",
        "set fmri(noise) 0.66", "set fmri(noisear) 0.34",
        "set fmri(mc) 0", "set fmri(sh_yn) 0", "set fmri(regunwarp_yn) 0", "set fmri(st) 0",
        "set fmri(bet_yn) 0", "set fmri(smooth) 5", "set fmri(norm_yn) 0", "set fmri(perfsub_yn) 0",
        "set fmri(temphp_yn) 0", "set fmri(templp_yn) 0", "set fmri(melodic_yn) 0",
        "set fmri(stats_yn) 1", "set fmri(prewhiten_yn) 1",
        "set fmri(motionevs) 0", 'set fmri(motionevsbeta) ""', 'set fmri(scriptevsbeta) ""',
        "set fmri(robust_yn) 0",
        "set fmri(mixed_yn) 3",            # 3 = fixed effects
        "set fmri(randomisePermutations) 5000",
        "set fmri(evs_orig) 1", "set fmri(evs_real) 1", "set fmri(evs_vox) 0",
        "set fmri(ncon_orig) 1", "set fmri(ncon_real) 1",
        "set fmri(nftests_orig) 0", "set fmri(nftests_real) 0", "set fmri(constcol) 0",
        "set fmri(poststats_yn) 0", 'set fmri(threshmask) ""', "set fmri(thresh) 0",
        "set fmri(prob_thresh) 0.05", "set fmri(z_thresh) 3.1",
        "set fmri(zdisplay) 0", "set fmri(zmin) 2", "set fmri(zmax) 8",
        "set fmri(rendertype) 1", "set fmri(bgimage) 1", "set fmri(tsplot_yn) 0",
        "set fmri(reginitial_highres_yn) 0", "set fmri(reghighres_yn) 0", "set fmri(regstandard_yn) 0",
        "set fmri(alternateReference_yn) 0", 'set fmri(regstandard) ""',
        "set fmri(regstandard_search) 90", "set fmri(regstandard_dof) 12",
        "set fmri(regstandard_nonlinear_yn) 0", "set fmri(regstandard_nonlinear_warpres) 10",
        "set fmri(paradigm_hp) 100",
        f"set fmri(ncopeinputs) {ncope}",
    ]
    L += [f"set fmri(copeinput.{c}) 1" for c in range(1, ncope + 1)]
    L += [f'set feat_files({i}) "{p}"' for i, p in enumerate(inputs, 1)]
    L += [
        "set fmri(confoundevs) 0",
        'set fmri(evtitle1) "mean"', "set fmri(shape1) 2", "set fmri(convolve1) 0",
        "set fmri(convolve_phase1) 0", "set fmri(tempfilt_yn1) 0", "set fmri(deriv_yn1) 0",
        'set fmri(custom1) "dummy"', "set fmri(ortho1.0) 0", "set fmri(ortho1.1) 0",
    ]
    L += [f"set fmri(evg{i}.1) 1" for i in range(1, n + 1)]
    L += [f"set fmri(groupmem.{i}) 1" for i in range(1, n + 1)]
    L += [
        "set fmri(con_mode_old) real", "set fmri(con_mode) real",
        "set fmri(conpic_real.1) 1", 'set fmri(conname_real.1) "mean"', "set fmri(con_real1.1) 1",
        "set fmri(conpic_orig.1) 1", 'set fmri(conname_orig.1) "mean"', "set fmri(con_orig1.1) 1",
        "set fmri(conmask_zerothresh_yn) 0", "set fmri(conmask1_1) 0",
        'set fmri(alternative_mask) ""', 'set fmri(init_initial_highres) ""',
        'set fmri(init_highres) ""', 'set fmri(init_standard) ""',
        "set fmri(overwrite_yn) 0",
    ]
    return "\n".join(L) + "\n"


def cmd_plan(cfg, args):
    task = cfg["task"]
    excl = run_exclusions(cfg)
    any_fail = False
    for k, pipe, conf in options(cfg, args.option):
        root = l1_root(args.model, pipe, conf, task)
        status = read_run_status(root)
        out = l2_root(args.model, pipe, conf)
        (out / "fsf").mkdir(parents=True, exist_ok=True)
        plan, inputs_rows, names_ref = [], [], None
        for subj in subjects(cfg, args.subjects):
            use, problems = [], []
            for run in cfg["runs"]:
                st = status.get((subj, run))
                f = feat_dir(root, task, subj, run)
                if st is None:
                    reason, ok = "no run in run_status.tsv", False
                elif (subj, run) in excl:
                    reason, ok = f"run excluded: {excl[(subj, run)]}", False
                elif st["status"] != "ready":
                    reason, ok = f"level 1 {st['status']}: {st.get('reason', '')}".strip(), False
                elif not (f / "feat_done.ok").is_file():
                    reason, ok = "level-1 FEAT not finished", False
                    problems.append(f"{run}: FEAT not finished")
                elif not (args.no_reg_check or (f / "reg" / MARKER).is_file()):
                    reason, ok = "no identity reg/ (run `level2.py reg` first)", False
                    problems.append(f"{run}: no reg/")
                else:
                    reason, ok = "", True
                    names = contrast_names(f)
                    if names_ref is None:
                        names_ref = names
                    elif names != names_ref:
                        problems.append(f"{run}: contrasts {names} differ from {names_ref}")
                dof = (f / "stats/dof").read_text().strip() if (f / "stats/dof").is_file() else ""
                inputs_rows.append([subj, run, "yes" if ok else "no", reason, dof, str(f)])
                if ok:
                    use.append(str(f))

            gfeat = out / f"{subj}.gfeat"
            fsf = out / "fsf" / f"{subj}.fsf"
            if problems:
                row = ["FAIL_CHECK", "; ".join(problems)]
            elif len(use) == 0:
                row = ["NO_RUNS", "no usable run"]
            elif len(use) == 1:
                row = ["SINGLE_RUN", f"1 run only: group level uses {use[0]}"]
            elif (gfeat / DONE).is_file() and args.mode in ("skip", "rerun_failed"):
                row = ["SKIP_DONE", ""]
            elif gfeat.exists() and not (gfeat / DONE).is_file() and args.mode == "skip":
                row = ["FAIL_CHECK", "partial .gfeat exists (use --mode rerun_failed or overwrite)"]
            else:
                row = ["RUN_OVERWRITE" if gfeat.exists() else "RUN", ""]
            if row[0].startswith("RUN") or row[0] == "SKIP_DONE":
                fsf.write_text(fe_fsf(use, str(out / subj), len(names_ref)))
            any_fail |= row[0] == "FAIL_CHECK"
            plan.append(row + [subj, str(len(use)), str(fsf), str(gfeat)])

        with (out / "level2_plan.tsv").open("w") as f:
            f.write("idx\tstatus\treason\tsubject\tn_runs\tfsf\tgfeat\n")
            for i, r in enumerate(plan, 1):
                f.write("\t".join([str(i)] + r) + "\n")
        with (out / "inputs.tsv").open("w") as f:
            f.write("subject\trun\tused\treason\tdof\tfeat_dir\n")
            for r in inputs_rows:
                f.write("\t".join(r) + "\n")
        if names_ref:
            with (out / "contrasts.tsv").open("w") as f:
                f.write("cope\tname\n")
                for i, n in enumerate(names_ref, 1):
                    f.write(f"{i}\t{n}\n")
        counts = {}
        for r in plan:
            counts[r[0]] = counts.get(r[0], 0) + 1
        print(f"== option {k} ({pipe}/{conf}) -> {out}")
        print("   plan: " + ", ".join(f"{v} {c}" for c, v in sorted(counts.items())))
        print(f"   contrasts: {', '.join(names_ref or [])}")
        for r in plan:
            if r[0] in ("FAIL_CHECK", "SINGLE_RUN", "NO_RUNS"):
                print(f"   {r[0]:11s} {r[2]}: {r[1]}")
    return 1 if any_fail else 0


# --------------------------------------------------------------------------- submit
def cmd_submit(cfg, args):
    runner = HERE / "submit_level2_array.sh"
    rc = 0
    for k, pipe, conf in options(cfg, args.option):
        out = l2_root(args.model, pipe, conf)
        plan = out / "level2_plan.tsv"
        if not plan.is_file():
            sys.exit(f"ERROR: {plan} missing -- run `plan` first")
        rows = list(csv.DictReader(plan.open(), delimiter="\t"))
        n_run = sum(r["status"].startswith("RUN") for r in rows)
        if any(r["status"] == "FAIL_CHECK" for r in rows) and not args.force:
            print(f"option {k}: plan has FAIL_CHECK rows -- fix them or pass --force"); rc = 1; continue
        if n_run == 0:
            print(f"option {k}: nothing to run"); continue
        logs = out / "_slurm_logs"
        logs.mkdir(exist_ok=True)
        cmd = ["sbatch", f"--job-name=l2_{args.model.replace('tiger_', '')}_o{k}",
               f"--array=1-{len(rows)}" + (f"%{args.max_concurrent}" if args.max_concurrent else ""),
               f"--exclude={args.exclude_nodes}", "--time=04:00:00", "--mem=8G", "--cpus-per-task=1",
               f"--output={logs}/l2_%A_%a.out", f"--error={logs}/l2_%A_%a.err",
               "--export=ALL,PLAN_TSV=" + str(plan), str(runner)]
        print(f"option {k}: {n_run} participant(s) to run ({len(rows)} array tasks; non-RUN rows exit at once)")
        print("  " + " ".join(cmd))
        if not args.dry_run:
            r = subprocess.run(cmd, capture_output=True, text=True)
            print("  " + (r.stdout.strip() or r.stderr.strip()))
            rc |= r.returncode
    return rc


# --------------------------------------------------------------------------- check
def cmd_check(cfg, args):
    import nibabel as nib
    rc = 0
    for k, pipe, conf in options(cfg, args.option):
        out = l2_root(args.model, pipe, conf)
        rows = list(csv.DictReader((out / "level2_plan.tsv").open(), delimiter="\t"))
        inputs = [r for r in csv.DictReader((out / "inputs.tsv").open(), delimiter="\t") if r["used"] == "yes"]
        ncope = sum(1 for _ in (out / "contrasts.tsv").open()) - 1
        res = []
        for r in rows:
            if r["status"] in ("SINGLE_RUN", "NO_RUNS"):
                res.append([r["subject"], r["status"], "", "", "", ""]); continue
            g = Path(r["gfeat"])
            if not (g / DONE).is_file():
                res.append([r["subject"], "failed" if (g / FAILED).is_file() else "not_done", "", "", "", ""]); continue
            runs = [i for i in inputs if i["subject"] == r["subject"]]
            problems = []
            missing = [c for c in range(1, ncope + 1)
                       if not (g / f"cope{c}.feat/stats/cope1.nii.gz").is_file()]
            if missing:
                problems.append(f"missing cope{missing}")
            # dof: fixed effects -> sum of the runs' residual dof, which flameo
            # (--runmode=fe) caps at 999 (t on 999 dof = z to < 0.01)
            want = min(sum(float(i["dof"]) for i in runs), 999.0)
            tdof = g / "cope1.feat/stats/tdof_t1.nii.gz"
            got = ""
            if tdof.is_file():
                d = nib.load(str(tdof)).get_fdata()
                got = float(np.median(d[d > 0]))
                if abs(got - want) > 1:
                    problems.append(f"dof {got:.0f} != sum of run dof {want:.0f}")
            # identity registration: what FEAT resampled must equal the level-1 cope
            worst = 0.0
            for i in runs:
                f = Path(i["feat_dir"])
                a, b = f / "reg_standard/stats/cope1.nii.gz", f / "stats/cope1.nii.gz"
                if not a.is_file():
                    problems.append(f"{i['run']}: no reg_standard/stats/cope1"); continue
                A, B = nib.load(str(a)).get_fdata(), nib.load(str(b)).get_fdata()
                if A.shape != B.shape:
                    problems.append(f"{i['run']}: reg_standard grid {A.shape} != {B.shape}"); continue
                m = B != 0
                worst = max(worst, float(np.max(np.abs(A[m] - B[m])) / (np.max(np.abs(B[m])) + 1e-12)))
            if worst > 1e-3:
                problems.append(f"reg_standard differs from level 1 (max rel. diff {worst:.1e})")
            res.append([r["subject"], "ok" if not problems else "PROBLEM", f"{got:.0f}" if got != "" else "",
                        f"{want:.0f}", f"{worst:.1e}", "; ".join(problems)])
        with (out / "level2_status.tsv").open("w") as f:
            f.write("subject\tstatus\tdof_fe\tdof_sum_runs\tidentity_max_rel_diff\tproblems\n")
            for x in res:
                f.write("\t".join(map(str, x)) + "\n")
        counts = {}
        for x in res:
            counts[x[1]] = counts.get(x[1], 0) + 1
        print(f"== option {k}: " + ", ".join(f"{v} {c}" for c, v in sorted(counts.items())) + f"   -> {out / 'level2_status.tsv'}")
        for x in res:
            if x[1] == "PROBLEM":
                print(f"   {x[0]}: {x[5]}"); rc = 1
    return rc


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["reg", "plan", "submit", "check"])
    ap.add_argument("--model", required=True)
    ap.add_argument("--option", default="both", help="1, 2 or both")
    ap.add_argument("--config", default=str(CODE / "00_configs/tiger_basic_glms_craving.yml"))
    ap.add_argument("--subjects", default=None)
    ap.add_argument("--mode", default="skip", choices=["skip", "rerun_failed", "overwrite"])
    ap.add_argument("--no-reg-check", action="store_true", help="plan: do not require reg/ (testing only)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force", action="store_true", help="submit even with FAIL_CHECK rows")
    ap.add_argument("--max-concurrent", type=int, default=0)
    ap.add_argument("--exclude-nodes", default="node22")
    ap.add_argument("--out-root", default=None, help="level-2 root (default GLMs/gambling_task/level2); for testing")
    args = ap.parse_args()
    if args.out_root:
        global LEVEL2_ROOT
        LEVEL2_ROOT = Path(args.out_root)
    cfg = tiger_config.load(args.config)
    return {"reg": cmd_reg, "plan": cmd_plan, "submit": cmd_submit, "check": cmd_check}[args.cmd](cfg, args)


if __name__ == "__main__":
    sys.exit(main())
