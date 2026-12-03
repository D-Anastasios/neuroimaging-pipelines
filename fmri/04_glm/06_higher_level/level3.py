#!/usr/bin/env python3
"""
level3.py -- group level (FLAME 1 across participants) for the Tiger GLMs.

One FEAT analysis per first-level contrast and pipeline option. Inputs are the
participants' level-2 fixed-effects results (sub-XX.gfeat/copeK.feat, made by
level2.py). Each analysis has one regressor (group mean, all 1) and two
contrasts, so every contrast is tested two-tailed as the spec (section 7) asks:

    zstat1 = "pos"  (+1)   group mean > 0
    zstat2 = "neg"  (-1)   group mean < 0

Cluster thresholding: z > 3.1, cluster p < 0.025 per direction (0.05 split
over the two tails). Thresholding is restricted ("pre-threshold masking") to
voxels with valid statistics in every participant: level 1 leaves low-signal
edge voxels inside mask.nii.gz but with cope = varcope = 0 (FILM's intensity
threshold), and FEAT's higher levels do not remove them, so without this an
edge voxel could carry a zero-variance input into FLAME.

Subcommands
  plan    write one .fsf per contrast + the valid-voxel masks + a plan table
  submit  sbatch the plan as an array (one task per contrast)
  check   after FEAT: outputs complete, cluster tables summarised

Participants: everyone whose level-2 check is "ok" (level2_status.tsv), unless
--subjects is given. GLM 4/5/6 have participant inclusion rules (spec section 8)
that are not applied here yet: for those models this script refuses to plan
unless the participant list is passed explicitly with --subjects.

Layout
  GLMs/gambling_task/level3/<model>_<confset>/<pipeline>/
      <contrast>.gfeat/       FEAT output (cope1.feat/: zstat1 pos, zstat2 neg,
                              thresh_zstat*, cluster_zstat*)
      fsf/<contrast>.fsf      the exact design used
      valid_masks/<contrast>.nii.gz   pre-threshold mask
      inputs.tsv              participants used
      level3_plan.tsv, level3_status.tsv

Usage (from code/04_glm)
  python 06_higher_level/level3.py plan   --model tiger_glm1 --option both [--contrasts glm1_outcome]
  python 06_higher_level/level3.py submit --model tiger_glm1 --option both [--dry-run]
  python 06_higher_level/level3.py check  --model tiger_glm1 --option both
"""
import argparse
import csv
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import level2  # noqa: E402  (shared config helpers and paths)

DONE = "level3_done.ok"
FAILED = "level3_failed.txt"
Z_THRESH = 3.1
P_THRESH = 0.025
RULE_MODELS = {"tiger_glm4", "tiger_glm5", "tiger_glm6"}  # spec section 8 inclusion rules
LEVEL3_ROOT = level2.GLM_ROOT / "level3"


def l3_root(model, pipe, conf):
    return LEVEL3_ROOT / f"{model}_{conf}" / pipe


def flame_fsf(inputs, outdir, threshmask, n):
    L = [
        "# Tiger level 3: FLAME 1 across participants (written by level3.py)",
        "set fmri(version) 6.00", "set fmri(inmelodic) 0",
        "set fmri(level) 2",
        "set fmri(analysis) 6",            # stats + post-stats
        "set fmri(relative_yn) 0", "set fmri(help_yn) 1", "set fmri(featwatcher_yn) 0",
        "set fmri(sscleanup_yn) 0",
        f'set fmri(outputdir) "{outdir}"',
        "set fmri(tr) 1.5",
        f"set fmri(npts) {n}", "set fmri(ndelete) 0", "set fmri(tagfirst) 1",
        f"set fmri(multiple) {n}",
        "set fmri(inputtype) 1",           # lower-level FEAT directories (sub-XX.gfeat/copeK.feat)
        "set fmri(filtering_yn) 0", "set fmri(brain_thresh) 10", "set fmri(critical_z) 5.3",
        "set fmri(noise) 0.66", "set fmri(noisear) 0.34",
        "set fmri(mc) 0", "set fmri(sh_yn) 0", "set fmri(regunwarp_yn) 0", "set fmri(st) 0",
        "set fmri(bet_yn) 0", "set fmri(smooth) 5", "set fmri(norm_yn) 0", "set fmri(perfsub_yn) 0",
        "set fmri(temphp_yn) 0", "set fmri(templp_yn) 0", "set fmri(melodic_yn) 0",
        "set fmri(stats_yn) 1", "set fmri(prewhiten_yn) 1",
        "set fmri(motionevs) 0", 'set fmri(motionevsbeta) ""', 'set fmri(scriptevsbeta) ""',
        "set fmri(robust_yn) 0",           # no outlier de-weighting
        "set fmri(mixed_yn) 2",            # 2 = mixed effects: FLAME 1
        "set fmri(randomisePermutations) 5000",
        "set fmri(evs_orig) 1", "set fmri(evs_real) 1", "set fmri(evs_vox) 0",
        "set fmri(ncon_orig) 2", "set fmri(ncon_real) 2",
        "set fmri(nftests_orig) 0", "set fmri(nftests_real) 0", "set fmri(constcol) 0",
        "set fmri(poststats_yn) 1",
        f'set fmri(threshmask) "{threshmask}"',
        "set fmri(thresh) 3",              # 3 = cluster thresholding
        f"set fmri(prob_thresh) {P_THRESH}", f"set fmri(z_thresh) {Z_THRESH}",
        "set fmri(zdisplay) 0", "set fmri(zmin) 2", "set fmri(zmax) 8",
        "set fmri(rendertype) 1", "set fmri(bgimage) 1", "set fmri(tsplot_yn) 0",
        "set fmri(reginitial_highres_yn) 0", "set fmri(reghighres_yn) 0", "set fmri(regstandard_yn) 0",
        "set fmri(alternateReference_yn) 0", 'set fmri(regstandard) ""',
        "set fmri(regstandard_search) 90", "set fmri(regstandard_dof) 12",
        "set fmri(regstandard_nonlinear_yn) 0", "set fmri(regstandard_nonlinear_warpres) 10",
        "set fmri(paradigm_hp) 100",
        "set fmri(ncopeinputs) 1", "set fmri(copeinput.1) 1",
    ]
    L += [f'set feat_files({i}) "{p}"' for i, p in enumerate(inputs, 1)]
    L += [
        "set fmri(confoundevs) 0",
        'set fmri(evtitle1) "group mean"', "set fmri(shape1) 2", "set fmri(convolve1) 0",
        "set fmri(convolve_phase1) 0", "set fmri(tempfilt_yn1) 0", "set fmri(deriv_yn1) 0",
        'set fmri(custom1) "dummy"', "set fmri(ortho1.0) 0", "set fmri(ortho1.1) 0",
    ]
    L += [f"set fmri(evg{i}.1) 1" for i in range(1, n + 1)]
    L += [f"set fmri(groupmem.{i}) 1" for i in range(1, n + 1)]
    L += ["set fmri(con_mode_old) real", "set fmri(con_mode) real"]
    for c, (name, w) in enumerate([("pos", 1), ("neg", -1)], 1):
        for kind in ("real", "orig"):
            L += [f"set fmri(conpic_{kind}.{c}) 1", f'set fmri(conname_{kind}.{c}) "{name}"',
                  f"set fmri(con_{kind}{c}.1) {w}"]
    L += [
        "set fmri(conmask_zerothresh_yn) 0",
        "set fmri(conmask1_1) 0", "set fmri(conmask1_2) 0", "set fmri(conmask2_1) 0", "set fmri(conmask2_2) 0",
        'set fmri(alternative_mask) ""', 'set fmri(init_initial_highres) ""',
        'set fmri(init_highres) ""', 'set fmri(init_standard) ""',
        "set fmri(overwrite_yn) 0",
    ]
    return "\n".join(L) + "\n"


def cmd_plan(cfg, args):
    import nibabel as nib
    if args.model in RULE_MODELS and not args.subjects:
        sys.exit(f"ERROR: {args.model} has participant inclusion rules (spec section 8) that this "
                 "script does not apply yet. Apply them and pass the list with --subjects.")
    rc = 0
    for k, pipe, conf in level2.options(cfg, args.option):
        l2 = level2.l2_root(args.model, pipe, conf)
        st = l2 / "level2_status.tsv"
        if not st.is_file():
            sys.exit(f"ERROR: {st} missing -- run level2.py check first")
        status = {r["subject"]: r["status"] for r in csv.DictReader(st.open(), delimiter="\t")}
        names = [r["name"] for r in csv.DictReader((l2 / "contrasts.tsv").open(), delimiter="\t")]
        want = args.contrasts.split(",") if args.contrasts else names
        bad = [c for c in want if c not in names]
        if bad:
            sys.exit(f"ERROR: unknown contrast(s) {bad}; have {names}")

        subs = level2.subjects(cfg, args.subjects)
        single = [s for s in subs if status.get(s) == "SINGLE_RUN"]
        if single:
            sys.exit(f"ERROR: {single} have a single run (no level 2); mixing those in is not "
                     "supported yet -- leave them out with --subjects or extend level3.py")
        use = [s for s in subs if status.get(s) == "ok"]
        left = [s for s in subs if s not in use]

        out = l3_root(args.model, pipe, conf)
        for d in ("fsf", "valid_masks"):
            (out / d).mkdir(parents=True, exist_ok=True)
        with (out / "inputs.tsv").open("w") as f:
            f.write("subject\tused\tlevel2_status\n")
            for s in subs:
                f.write(f"{s}\t{'yes' if s in use else 'no'}\t{status.get(s, 'missing')}\n")

        plan = []
        for c in want:
            ci = names.index(c) + 1
            feats = [l2 / f"{s}.gfeat" / f"cope{ci}.feat" for s in use]
            # valid voxels: inside every participant's level-2 mask AND varcope > 0 everywhere
            valid, inter = None, None
            for fd in feats:
                m = nib.load(str(fd / "mask.nii.gz")).get_fdata() > 0
                v = nib.load(str(fd / "stats/varcope1.nii.gz"))
                ok = m & (v.get_fdata() > 0)
                inter = m if inter is None else inter & m
                valid = ok if valid is None else valid & ok
                aff = v.affine
            vm = out / "valid_masks" / f"{c}.nii.gz"
            img = nib.Nifti1Image(valid.astype(np.uint8), aff)
            img.set_sform(aff, 4); img.set_qform(aff, 4)
            nib.save(img, str(vm))

            gfeat = out / f"{c}.gfeat"
            fsf = out / "fsf" / f"{c}.fsf"
            if (gfeat / DONE).is_file() and args.mode in ("skip", "rerun_failed"):
                row = ["SKIP_DONE", ""]
            elif gfeat.exists() and not (gfeat / DONE).is_file() and args.mode == "skip":
                row = ["FAIL_CHECK", "partial .gfeat exists (use --mode rerun_failed or overwrite)"]; rc = 1
            elif len(use) < 3:
                row = ["FAIL_CHECK", f"only {len(use)} participants"]; rc = 1
            else:
                row = ["RUN_OVERWRITE" if gfeat.exists() else "RUN", ""]
                fsf.write_text(flame_fsf([str(p) for p in feats], str(out / c), str(vm), len(feats)))
            plan.append(row + [c, str(len(use)), str(fsf), str(gfeat)])
            print(f"   {c:18s} cope{ci}: {len(use)} participants, mask {inter.sum()} vox, "
                  f"valid in all {valid.sum()} ({100 * valid.sum() / inter.sum():.1f}%)  -> {row[0]}")

        with (out / "level3_plan.tsv").open("w") as f:
            f.write("idx\tstatus\treason\tcontrast\tn_inputs\tfsf\tgfeat\n")
            for i, r in enumerate(plan, 1):
                f.write("\t".join([str(i)] + r) + "\n")
        print(f"== option {k} ({pipe}/{conf}) -> {out}: {len(use)} participants"
              + (f"; left out {left}" if left else ""))
    return rc


def cmd_submit(cfg, args):
    runner = HERE / "submit_level2_array.sh"
    rc = 0
    for k, pipe, conf in level2.options(cfg, args.option):
        out = l3_root(args.model, pipe, conf)
        plan = out / "level3_plan.tsv"
        if not plan.is_file():
            sys.exit(f"ERROR: {plan} missing -- run `plan` first")
        rows = list(csv.DictReader(plan.open(), delimiter="\t"))
        n_run = sum(r["status"].startswith("RUN") for r in rows)
        if any(r["status"] == "FAIL_CHECK" for r in rows):
            print(f"option {k}: plan has FAIL_CHECK rows -- fix them first"); rc = 1; continue
        if n_run == 0:
            print(f"option {k}: nothing to run"); continue
        logs = out / "_slurm_logs"
        logs.mkdir(exist_ok=True)
        cmd = ["sbatch", f"--job-name=l3_{args.model.replace('tiger_', '')}_o{k}", f"--array=1-{len(rows)}",
               f"--exclude={args.exclude_nodes}", "--time=08:00:00", "--mem=16G", "--cpus-per-task=1",
               f"--output={logs}/l3_%A_%a.out", f"--error={logs}/l3_%A_%a.err",
               f"--export=ALL,LEVEL=3,PLAN_TSV={plan}", str(runner)]
        print(f"option {k}: {n_run} contrast(s) to run")
        print("  " + " ".join(cmd))
        if not args.dry_run:
            r = subprocess.run(cmd, capture_output=True, text=True)
            print("  " + (r.stdout.strip() or r.stderr.strip()))
            rc |= r.returncode
    return rc


def read_clusters(path):
    if not path.is_file():
        return None
    rows = list(csv.reader(path.open(), delimiter="\t"))
    if len(rows) < 2:
        return []
    h = rows[0]
    iz = h.index("MAX") if "MAX" in h else h.index("Z-MAX")
    iv = h.index("Voxels")
    ix = [i for i, x in enumerate(h) if re.match(r"MAX X|Z-MAX X", x)]
    out = []
    for r in rows[1:]:
        if r and r[0].strip():
            xyz = tuple(r[ix[0]:ix[0] + 3]) if ix else ()
            out.append((int(r[iv]), float(r[iz]), xyz))
    return out


def cmd_check(cfg, args):
    rc = 0
    for k, pipe, conf in level2.options(cfg, args.option):
        out = l3_root(args.model, pipe, conf)
        rows = list(csv.DictReader((out / "level3_plan.tsv").open(), delimiter="\t"))
        res = []
        print(f"== option {k} ({pipe}/{conf})")
        for r in rows:
            g = Path(r["gfeat"]); c = g / "cope1.feat"
            if not (g / DONE).is_file():
                state = "failed" if (g / FAILED).is_file() else "not_done"
                res.append([r["contrast"], state] + [""] * 5); print(f"   {r['contrast']:18s} {state}"); continue
            line = [r["contrast"], "ok", r["n_inputs"]]
            txt = []
            for zi, lab in ((1, "pos"), (2, "neg")):
                cl = read_clusters(c / f"cluster_zstat{zi}_std.txt")
                if cl is None:
                    cl = read_clusters(c / f"cluster_zstat{zi}.txt")
                if cl is None:
                    line += ["?", "?"]; txt.append(f"{lab}: no cluster table"); rc = 1; continue
                line += [str(len(cl)), f"{max((x[1] for x in cl), default=0):.2f}"]
                txt.append(f"{lab}: {len(cl)} cluster(s)" + (f", max z {max(x[1] for x in cl):.2f}" if cl else ""))
            res.append(line)
            print(f"   {r['contrast']:18s} n={r['n_inputs']}  " + " | ".join(txt))
        with (out / "level3_status.tsv").open("w") as f:
            f.write("contrast\tstatus\tn\tn_clusters_pos\tmax_z_pos\tn_clusters_neg\tmax_z_neg\n")
            for x in res:
                f.write("\t".join(x) + "\n")
    return rc


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["plan", "submit", "check"])
    ap.add_argument("--model", required=True)
    ap.add_argument("--option", default="both", help="1, 2 or both")
    ap.add_argument("--config", default=str(level2.CODE / "00_configs/tiger_basic_glms_craving.yml"))
    ap.add_argument("--subjects", default=None, help="participants to include (default: all with level 2 ok)")
    ap.add_argument("--contrasts", default=None, help="comma list of contrast names (default: all)")
    ap.add_argument("--mode", default="skip", choices=["skip", "rerun_failed", "overwrite"])
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--exclude-nodes", default="node22")
    ap.add_argument("--out-root", default=None, help="level-3 root (default GLMs/gambling_task/level3); for testing")
    args = ap.parse_args()
    if args.out_root:
        global LEVEL3_ROOT
        LEVEL3_ROOT = Path(args.out_root)
    cfg = level2.tiger_config.load(args.config)
    return {"plan": cmd_plan, "submit": cmd_submit, "check": cmd_check}[args.cmd](cfg, args)


if __name__ == "__main__":
    sys.exit(main())
