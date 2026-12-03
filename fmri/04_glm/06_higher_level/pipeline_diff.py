#!/usr/bin/env python3
"""
pipeline_diff.py -- voxelwise difference between the two pipelines
(Option 1 = mppca_optcom + tedana-orth, Option 2 = fMRIPrep optimal combination)
for one model's level-2 copes, at the individual and the group level.

Direction everywhere: Option 1 - Option 2  (contrast 1 = Option 1 > Option 2,
contrast 2 = Option 2 > Option 1).

Individual level (per participant, per cope), two routes:
  sub   plain subtraction: cope_opt1 - cope_opt2 (no variance)
  fe    fixed effects (flameo --runmode=fe): inputs = the two pipelines' level-2
        copes + varcopes, design = one EV per pipeline, contrast [1 -1].
        cope = cope_opt1 - cope_opt2 (identical to `sub`; checked),
        varcope = varcope_opt1 + varcope_opt2 (FE assumes the two are independent;
        they come from the same data, so this overstates the variance of the
        difference and makes FLAME on it conservative).

Group level (one-sample test of the difference across participants):
  flame1     FLAME 1 on the FE copes + varcopes            (the only method that uses varcopes)
  ols        OLS on the difference copes                   (same result for sub and fe: same copes)
  randomise  randomise, sign-flipping, TFCE, on the difference copes (same for sub and fe)
  flame1 / ols: cluster thresholding as in the level-3 analyses (z > 3.1, cluster
  p < .025 per direction, smoothest + cluster). randomise: TFCE FWE-corrected
  p < .025 per direction (tfce_corrp > 0.975).

Standardised difference (sensitivity rather than effect size):
  per participant and pipeline t = cope / sqrt(varcope) of the level-2 fixed effects
  (= the level-2 tstat; dof >= several hundred, so ~ z), then std = t_opt1 - t_opt2.
  The cope difference asks "where is the effect bigger?"; the standardised
  difference asks "where is the effect detected more reliably (signal relative to
  that participant's noise)?".
  ols_std        OLS on the standardised differences (cluster thresholding as above)
  randomise_std  randomise, sign-flipping, TFCE, on the standardised differences
  (no FLAME: a t-difference has no lower-level variance to feed it.)

Mask: voxels valid (level-2 mask and varcope > 0) in every participant in both pipelines.

Outputs: GLMs/gambling_task/pipeline_diff/<model>/<contrast>/
  subjects/sub-XX/{sub_cope.nii.gz, std_diff.nii.gz, fe/...}
  group/{sub_cope_4d, fe_cope_4d, fe_varcope_4d, std_diff_4d, mask, design.*}
  group/{flame1, ols, randomise, ols_std, randomise_std}/ ...      summary.tsv (per model)

Usage (from code/04_glm)
  python 06_higher_level/pipeline_diff.py prepare --model tiger_glm1            # individual level (local, ~1 min/contrast)
  python 06_higher_level/pipeline_diff.py submit  --model tiger_glm1 [--dry-run] # group level, Slurm array
  python 06_higher_level/pipeline_diff.py summary --model tiger_glm1
  python 06_higher_level/pipeline_diff.py group   --model tiger_glm1 --contrast glm1_outcome --method ols   # one by hand
  methods: flame1, ols, randomise (cope difference); ols_std, randomise_std (standardised difference)
Options: --contrasts a,b (default: all of the model's contrasts), --n-perm 5000.
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path

import nibabel as nib
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import level2  # noqa: E402  (config, options, l2_root)

GLM_ROOT = level2.GLM_ROOT
FSLDIR = Path(os.environ.get("FSLDIR", "/usr/local/fsl"))
METHODS = ["flame1", "ols", "randomise", "ols_std", "randomise_std"]
Z_THRESH, P_THRESH = 3.1, 0.025
SEED = 20261127


# --------------------------------------------------------------------------- helpers
def fsl(cmd, **kw):
    env = dict(os.environ, FSLDIR=str(FSLDIR), FSLOUTPUTTYPE="NIFTI_GZ",
               PATH=f"{FSLDIR}/bin:{FSLDIR}/share/fsl/bin:" + os.environ.get("PATH", ""))
    r = subprocess.run([str(c) for c in cmd], env=env, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        sys.exit(f"ERROR: {' '.join(map(str, cmd))}\n{r.stdout}\n{r.stderr}")
    return r.stdout


def option_roots(cfg, model):
    roots = {}
    for k, pipe, conf in level2.options(cfg, "both"):
        roots[str(k)] = level2.l2_root(model, pipe, conf)
    assert set(roots) == {"1", "2"}, roots
    return roots


def contrasts(root):
    with open(root / "contrasts.tsv") as f:
        return {r["name"]: int(r["cope"]) for r in csv.DictReader(f, delimiter="\t")}


def subjects(roots):
    sets = []
    for root in roots.values():
        with open(root / "level2_status.tsv") as f:
            sets.append(sorted(r["subject"] for r in csv.DictReader(f, delimiter="\t") if r["status"] == "ok"))
    if sets[0] != sets[1]:
        sys.exit(f"ERROR: level-2 participants differ between the pipelines: {set(sets[0]) ^ set(sets[1])}")
    return sets[0]


def out_dir(model, contrast):
    return GLM_ROOT / "pipeline_diff" / model / contrast


def write_txt(path, rows, header):
    path.write_text(header + "".join(" ".join(f"{v:g}" for v in r) + "\n" for r in rows))


def write_design(d, n_inputs, ev_cols, contrasts_rows, names):
    """FSL vest files: design.mat, design.con, design.grp."""
    write_txt(d / "design.mat", ev_cols, f"/NumWaves {len(ev_cols[0])}\n/NumPoints {n_inputs}\n/Matrix\n")
    con_hdr = "".join(f"/ContrastName{i + 1} {n}\n" for i, n in enumerate(names))
    write_txt(d / "design.con", contrasts_rows,
              con_hdr + f"/NumWaves {len(contrasts_rows[0])}\n/NumContrasts {len(contrasts_rows)}\n/Matrix\n")
    write_txt(d / "design.grp", [[1]] * n_inputs, f"/NumWaves 1\n/NumPoints {n_inputs}\n/Matrix\n")


def save(arr, ref, path, dtype=np.float32):
    img = nib.Nifti1Image(arr.astype(dtype), ref.affine, ref.header)
    img.set_data_dtype(dtype)
    nib.save(img, path)


# --------------------------------------------------------------------------- prepare
def cmd_prepare(cfg, args):
    roots = option_roots(cfg, args.model)
    cons = contrasts(roots["1"])
    assert cons == contrasts(roots["2"]), "contrast numbering differs between pipelines"
    todo = args.contrasts.split(",") if args.contrasts else list(cons)
    subs = subjects(roots)
    n = len(subs)
    print(f"{args.model}: {n} participants, contrasts: {', '.join(todo)}")

    for con in todo:
        c = cons[con]
        od = out_dir(args.model, con)
        if od.exists():
            if not args.overwrite:
                sys.exit(f"ERROR: {od} exists (pass --overwrite)")
            shutil.rmtree(od)
        (od / "group").mkdir(parents=True)
        fe_design = od / "subjects" / "_fe_design"
        fe_design.mkdir(parents=True)
        write_design(fe_design, 2, [[1, 0], [0, 1]], [[1, -1]], ["opt1_minus_opt2"])

        def l2(k, s, name):
            return roots[k] / f"{s}.gfeat" / f"cope{c}.feat" / name

        ref = nib.load(l2("1", subs[0], "stats/cope1.nii.gz"))
        group_mask = np.ones(ref.shape, bool)
        sub_copes, fe_copes, fe_vars, std_diffs, max_diff = [], [], [], [], 0.0
        for s in subs:
            sd = od / "subjects" / s
            (sd / "fe").mkdir(parents=True)
            cp = {k: np.asarray(nib.load(l2(k, s, "stats/cope1.nii.gz")).dataobj, np.float64) for k in "12"}
            vc = {k: np.asarray(nib.load(l2(k, s, "stats/varcope1.nii.gz")).dataobj, np.float64) for k in "12"}
            mk = {k: np.asarray(nib.load(l2(k, s, "mask.nii.gz")).dataobj) > 0 for k in "12"}
            m = mk["1"] & mk["2"] & (vc["1"] > 0) & (vc["2"] > 0)
            group_mask &= m
            diff = np.where(m, cp["1"] - cp["2"], 0)
            save(diff, ref, sd / "sub_cope.nii.gz")
            # standardised: level-2 t of each pipeline (cope / sqrt(varcope)), then the difference
            t = {k: np.where(m, cp[k] / np.sqrt(np.where(m, vc[k], 1)), 0) for k in "12"}
            std = t["1"] - t["2"]
            save(std, ref, sd / "std_diff.nii.gz")
            save(m, ref, sd / "mask.nii.gz", np.uint8)
            # fixed effects with flameo (2 inputs: Option 1, Option 2)
            dofs = [float((roots[k] / f"{s}.gfeat" / f"cope{c}.feat" / "stats/dof").read_text().split()[0])
                    if (roots[k] / f"{s}.gfeat" / f"cope{c}.feat" / "stats/dof").is_file() else 999.0 for k in "12"]
            save(np.stack([cp["1"], cp["2"]], -1), ref, sd / "fe" / "cope_4d.nii.gz")
            save(np.stack([vc["1"], vc["2"]], -1), ref, sd / "fe" / "varcope_4d.nii.gz")
            save(np.stack([np.full(ref.shape, d) for d in dofs], -1), ref, sd / "fe" / "dof_4d.nii.gz")
            fsl(["flameo", f"--cope={sd / 'fe/cope_4d.nii.gz'}", f"--vc={sd / 'fe/varcope_4d.nii.gz'}",
                 f"--dvc={sd / 'fe/dof_4d.nii.gz'}", f"--mask={sd / 'mask.nii.gz'}", f"--ld={sd / 'fe/stats'}",
                 f"--dm={fe_design / 'design.mat'}", f"--tc={fe_design / 'design.con'}",
                 f"--cs={fe_design / 'design.grp'}", "--runmode=fe"])
            fc = np.asarray(nib.load(sd / "fe/stats/cope1.nii.gz").dataobj, np.float64)
            fv = np.asarray(nib.load(sd / "fe/stats/varcope1.nii.gz").dataobj, np.float64)
            max_diff = max(max_diff, float(np.abs(fc[m] - diff[m]).max()))
            for f in ("cope_4d", "varcope_4d", "dof_4d"):          # inputs are recoverable; keep disk small
                (sd / "fe" / f"{f}.nii.gz").unlink()
            sub_copes.append(diff); fe_copes.append(fc); fe_vars.append(fv); std_diffs.append(std)

        g = od / "group"
        save(group_mask, ref, g / "mask.nii.gz", np.uint8)
        save(np.stack(sub_copes, -1) * group_mask[..., None], ref, g / "sub_cope_4d.nii.gz")
        save(np.stack(fe_copes, -1) * group_mask[..., None], ref, g / "fe_cope_4d.nii.gz")
        save(np.stack(fe_vars, -1) * group_mask[..., None], ref, g / "fe_varcope_4d.nii.gz")
        save(np.stack(std_diffs, -1) * group_mask[..., None], ref, g / "std_diff_4d.nii.gz")
        write_design(g, n, [[1]] * n, [[1], [-1]], ["opt1_gt_opt2", "opt2_gt_opt1"])
        (g / "subjects.txt").write_text("\n".join(subs) + "\n")
        print(f"  {con} (cope {c}): mask {int(group_mask.sum())} vox; "
              f"max |FE cope - subtraction| = {max_diff:.2e}")
        if max_diff > 1e-3:
            sys.exit("ERROR: FE cope differs from the subtraction -- check the FE design")
    return 0


# --------------------------------------------------------------------------- group
def cluster_threshold(d, mask, dof):
    """FEAT-style cluster thresholding of zstat1 / zstat2 in d (flameo output dir)."""
    sm = fsl(["smoothest", "-d", dof, "-m", mask, "-r", d / "res4d.nii.gz"])
    vals = dict(line.split()[:2] for line in sm.splitlines() if line.strip())
    rows = []
    for z in (1, 2):
        table = fsl(["fsl-cluster", "-i", d / f"zstat{z}.nii.gz", "-t", Z_THRESH, "-p", P_THRESH,
                     "-d", vals["DLH"], f"--volume={vals['VOLUME']}", "-c", d / f"cope{z}.nii.gz",
                     f"--othresh={d / f'thresh_zstat{z}'}", f"--oindex={d / f'cluster_mask_zstat{z}'}",
                     "--mm", f"--olmax={d / f'lmax_zstat{z}.txt'}"])
        (d / f"cluster_zstat{z}.txt").write_text(table)
        rows.append(table)
    return rows


def cmd_group(cfg, args):
    g = out_dir(args.model, args.contrast) / "group"
    if not (g / "mask.nii.gz").is_file():
        sys.exit(f"ERROR: run `prepare` first ({g})")
    n = len((g / "subjects.txt").read_text().split())
    d = g / args.method
    if d.exists():
        shutil.rmtree(d)
    data = {"flame1": "fe_cope_4d.nii.gz", "ols": "sub_cope_4d.nii.gz", "randomise": "sub_cope_4d.nii.gz",
            "ols_std": "std_diff_4d.nii.gz", "randomise_std": "std_diff_4d.nii.gz"}[args.method]
    if not (g / data).is_file():
        sys.exit(f"ERROR: {g / data} missing -- rerun `prepare --overwrite` for this contrast")
    if args.method in ("flame1", "ols", "ols_std"):
        # flameo needs a varcope input in every mode; OLS ignores it
        fsl(["flameo", f"--cope={g / data}", f"--vc={g / 'fe_varcope_4d.nii.gz'}", f"--mask={g / 'mask.nii.gz'}",
             f"--ld={d}", f"--dm={g / 'design.mat'}", f"--tc={g / 'design.con'}", f"--cs={g / 'design.grp'}",
             f"--runmode={'flame1' if args.method == 'flame1' else 'ols'}"])
        cluster_threshold(d, g / "mask.nii.gz", n - 1)
    else:
        d.mkdir()
        fsl(["randomise", "-i", g / data, "-o", d / "rand", "-d", g / "design.mat",
             "-t", g / "design.con", "-m", g / "mask.nii.gz", "-T", "-n", args.n_perm, f"--seed={SEED}"])
    (d / "DONE").write_text(f"{args.method} n={n}\n")
    print(f"{args.model} {args.contrast} {args.method}: done -> {d}")
    return 0


# --------------------------------------------------------------------------- submit
def tasks(cfg, model, only):
    cons = list(contrasts(option_roots(cfg, model)["1"]))
    cons = [c for c in cons if not only or c in only.split(",")]
    return [(c, m) for c in cons for m in METHODS]


def cmd_submit(cfg, args):
    tl = tasks(cfg, args.model, args.contrasts)
    for c, _ in tl:
        if not (out_dir(args.model, c) / "group/mask.nii.gz").is_file():
            sys.exit(f"ERROR: {c}: run `prepare` first")
    logs = GLM_ROOT / "pipeline_diff" / args.model / "_slurm_logs"
    logs.mkdir(parents=True, exist_ok=True)
    tf = logs.parent / "tasks.tsv"
    tf.write_text("".join(f"{i}\t{c}\t{m}\n" for i, (c, m) in enumerate(tl, 1)))
    py = sys.executable
    wrap = (f'line=$(awk -F"\\t" -v i=$SLURM_ARRAY_TASK_ID \'$1==i\' {tf}); '
            f'c=$(echo "$line" | cut -f2); m=$(echo "$line" | cut -f3); '
            f'{py} {Path(__file__).resolve()} group --model {args.model} --contrast "$c" --method "$m" '
            f'--n-perm {args.n_perm}')
    cmd = ["sbatch", f"--job-name=pdiff_{args.model.replace('tiger_', '')}", f"--array=1-{len(tl)}",
           f"--exclude={args.exclude_nodes}", "--time=08:00:00", "--mem=16G", "--cpus-per-task=1",
           f"--output={logs}/pdiff_%A_%a.out", f"--error={logs}/pdiff_%A_%a.err", "--wrap", wrap]
    print(f"{len(tl)} tasks ({len(tl) // len(METHODS)} contrasts x {', '.join(METHODS)}); list: {tf}")
    print("  " + " ".join(cmd[:-1]) + " --wrap '...'")
    if args.dry_run:
        return 0
    r = subprocess.run(cmd, capture_output=True, text=True)
    print("  " + (r.stdout.strip() or r.stderr.strip()))
    return r.returncode


# --------------------------------------------------------------------------- summary
def n_clusters(table_path):
    if not table_path.is_file():
        return None, None
    rows = [l.split("\t") for l in table_path.read_text().splitlines()[1:] if l.strip()]
    return len(rows), (max(float(r[4]) for r in rows) if rows else 0.0)


def cmd_summary(cfg, args):
    from scipy import ndimage
    out = []
    for c, m in tasks(cfg, args.model, args.contrasts):
        d = out_dir(args.model, c) / "group" / m
        if not (d / "DONE").is_file():
            out.append([c, m, "not run", "", "", "", ""]); continue
        if m in ("flame1", "ols", "ols_std"):
            p, pz = n_clusters(d / "cluster_zstat1.txt")
            q, qz = n_clusters(d / "cluster_zstat2.txt")
            nv = [int((np.asarray(nib.load(d / f"thresh_zstat{z}.nii.gz").dataobj) > 0).sum()) for z in (1, 2)]
            out.append([c, m, "ok", f"{p} cl / {nv[0]} vox", f"{pz:.2f}", f"{q} cl / {nv[1]} vox", f"{qz:.2f}"])
        else:
            res = []
            for t in (1, 2):
                cp = np.asarray(nib.load(d / f"rand_tfce_corrp_tstat{t}.nii.gz").dataobj)
                ts = np.asarray(nib.load(d / f"rand_tstat{t}.nii.gz").dataobj)
                sig = cp > 1 - P_THRESH
                ncl = ndimage.label(sig, structure=np.ones((3, 3, 3)))[1]
                res += [f"{ncl} cl / {int(sig.sum())} vox", f"{ts[sig].max():.2f}" if sig.any() else "0"]
            out.append([c, m, "ok"] + res)
    hdr = ["contrast", "method", "status", "opt1>opt2", "max z/t", "opt2>opt1", "max z/t"]
    path = GLM_ROOT / "pipeline_diff" / args.model / "summary.tsv"
    path.write_text("\t".join(hdr) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in out))
    w = [max(len(str(r[i])) for r in out + [hdr]) for i in range(len(hdr))]
    for r in [hdr] + out:
        print("  ".join(str(v).ljust(w[i]) for i, v in enumerate(r)))
    print(f"(flame1/ols: z > {Z_THRESH}, cluster p < {P_THRESH}; randomise: TFCE FWE p < {P_THRESH}; "
          f"max = peak z (flame1/ols) or t (randomise))\n-> {path}")
    return 0


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["prepare", "group", "submit", "summary"])
    ap.add_argument("--model", required=True)
    ap.add_argument("--contrasts", default="", help="comma list (default: all of the model's contrasts)")
    ap.add_argument("--contrast", help="group: one contrast")
    ap.add_argument("--method", choices=METHODS, help="group: one method")
    ap.add_argument("--n-perm", type=int, default=5000)
    ap.add_argument("--config", default=str(level2.CODE / "00_configs/tiger_basic_glms_craving.yml"))
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--exclude-nodes", default="node22")
    args = ap.parse_args()
    cfg = level2.tiger_config.load(args.config)
    if args.command == "group" and not (args.contrast and args.method):
        sys.exit("group needs --contrast and --method")
    return {"prepare": cmd_prepare, "group": cmd_group, "submit": cmd_submit, "summary": cmd_summary}[args.command](cfg, args)


if __name__ == "__main__":
    sys.exit(main())
