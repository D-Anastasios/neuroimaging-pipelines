#!/usr/bin/env python3
"""
compare_pipelines.py
DESIGNER vs QSIPrep: data-quality and model-fit comparison on the pilot subjects.

Run in the crnlenv conda env, after step 1 (submit_qsiprep_fits.sh) has finished:
    conda activate crnlenv
    python compare_pipelines.py                     # the 8 pilot subjects
    python compare_pipelines.py --subjects C09 C02  # a subset
    sbatch run_compare.sh                           # same, as a SLURM job

Principle: every metric is computed in each pipeline's OWN space (DESIGNER: native
DWI grid; QSIPrep: T1w/ACPC grid), so neither pipeline gets an extra interpolation.
Only the regions of interest (from QSIPrep's FreeSurfer-style aseg) are moved, with
a rigid DESIGNER-b0 -> QSIPrep-b0 registration. The voxelwise agreement maps are the
one exception: DESIGNER maps are resampled once onto the QSIPrep grid.

Metrics (per subject x pipeline):
  b0_tsnr                 mean/std over the 11 b=0 volumes (the only valid "tSNR" in dMRI)
  noise_floor_b2700       mean b=2700 signal / mean b0 in the lateral ventricles. True value
                          ~exp(-2.7*3.0) ~ 3e-4, so anything above that is noise floor
  b2700_over_b0           same ratio in white matter (shifts up if the floor is not removed)
  sh_nrmse_b<shell>       per-shell residual of a spherical-harmonic fit, / mean shell signal
                          (left-over noise + artefacts; lower = cleaner, but smoothing also lowers it)
  eddy_snr_b0, eddy_cnr_b<shell>   eddy's own SNR/CNR maps (--cnr_maps), both pipelines
  noise_fwhm_mm           smoothness of the b0-to-b0 residuals (spatial noise correlation
                          from denoising/interpolation; higher = smoother). Read together
                          with the SNR metrics: higher SNR bought with higher FWHM is smoothing
  <map>_implausible_frac  fraction of voxels with MK<0, MK>3 or non-finite (DKI fit failures)
  fa_dti, md_dti, ..., NDI, ODI, FWF   ROI medians of the model maps
  wmti_* (roi wm_valid)   WMTI medians over white-matter voxels with FA >= 0.4
                          (wmti_validmask from wmti/fit_wmti.py); wmti_valid_frac
Agreement (agreement.csv): Pearson r and mean difference (DESIGNER - QSIPrep) of the maps
in white matter, after resampling DESIGNER onto the QSIPrep grid.

Outputs: derivatives/dwi/comparison/results/
  metrics_long.csv, summary.csv, agreement.csv, metric_descriptions.csv, figures/*.png
"""

import argparse
import glob
import os
import subprocess
import sys

import nibabel as nib
import numpy as np
import pandas as pd
from scipy import ndimage

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh
SIF_DIR = os.environ.get("SIF_DIR", "/path/to/containers")  # see config/paths.example.sh

try:                                   # scipy >= 1.15
    from scipy.special import sph_harm_y as _sph_harm_y

    def _sph(m, l, theta, phi):
        return _sph_harm_y(l, m, theta, phi)
except ImportError:                    # scipy < 1.15
    from scipy.special import sph_harm as _sph_harm

    def _sph(m, l, theta, phi):
        return _sph_harm(m, l, phi, theta)

# =============================================================================
#  CONFIGURATION
# =============================================================================
DERIV = f"{TIGER_ROOT}/data/derivatives/dwi"
DESIGNER_DIR = f"{DERIV}/designer"
TMI_DIR = f"{DERIV}/tmi"
NODDI_DIR = f"{DERIV}/noddi"
QSIPREP_DIR = f"{DERIV}/qsiprep_pilot"
COMP_DIR = f"{DERIV}/comparison"
FITS_DIR = f"{COMP_DIR}/qsiprep_fits"
SIF = f"{SIF_DIR}/designer2_v2.0.17.sif"
SES = "ses-S01"
PILOT = ["C09", "C22", "G03", "G22", "C02", "C06", "G02", "G25"]
PIPELINES = ["DESIGNER", "QSIPrep"]

# FreeSurfer labels in QSIPrep's desc-aseg_dseg (T1w space, 1 mm)
ROI_LABELS = {
    "wm": [2, 41],                                   # cerebral white matter
    "deepgm": [10, 11, 12, 13, 49, 50, 51, 52],      # thalamus, caudate, putamen, pallidum
    "ventricles": [4, 43],                           # lateral ventricles
}
ROI_MIN_FRACTION = 0.9      # voxel kept if >= 90% of it is inside the ROI (limits partial volume)
B0_THR = 50
SHELL_LMAX = {300: 2, 700: 4, 1200: 6, 2700: 6}     # SH order per shell (10/20/45/65 directions)
TMI_MAPS = ["fa_dti", "md_dti", "ad_dti", "rd_dti", "mk_dki", "ak_dki", "rk_dki", "mk_wdki"]
NODDI_MAPS = ["NDI", "ODI", "FWF"]
WMTI_MAPS = ["wmti_awf", "wmti_da", "wmti_de_par", "wmti_de_perp", "wmti_tortuosity"]
AGREEMENT_MAPS = ["fa_dti", "md_dti", "mk_dki", "NDI", "ODI", "wmti_awf"]
WMTI_ROOT = f"{DERIV}/wmti"

DESCRIPTIONS = {
    "b0_tsnr": "mean/std across the 11 b0 volumes; higher = less noise (smoothing also raises it)",
    "noise_floor_b2700": "ventricles: mean b2700 / mean b0; true ~3e-4; higher = residual noise floor",
    "b2700_over_b0": "white matter: mean b2700 / mean b0; inflated if the noise floor is not removed",
    "sh_nrmse": "per-shell SH-fit residual / mean signal; lower = cleaner (smoothing also lowers it)",
    "eddy_snr_b0": "eddy --cnr_maps: SNR of the b0s",
    "eddy_cnr": "eddy --cnr_maps: CNR per shell (signal variation across directions / residual std)",
    "noise_fwhm_mm": "FWHM of the b0 residuals; higher = spatially smoother noise (denoising, interpolation)",
    "implausible_frac": "fraction of voxels with MK<0, MK>3 or non-finite; lower = more stable DKI fit",
    "roi_median": "median of the model map in the ROI",
    "wmti": "WMTI (DIPY DKI-micro) medians in WM voxels with FA >= 0.4 (roi 'wm_valid')",
}


# =============================================================================
#  HELPERS
# =============================================================================
def run_container(cmd):
    """Run a command inside the DESIGNER container (ANTs, MRtrix, FSL)."""
    full = ["singularity", "exec", "--bind", "/mnt/data:/mnt/data", SIF] + cmd
    res = subprocess.run(full, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\n{res.stderr[-2000:]}")


def one(pattern):
    hits = sorted(glob.glob(pattern))
    if len(hits) != 1:
        raise FileNotFoundError(f"expected 1 file for {pattern}, found {len(hits)}")
    return hits[0]


def load(path, dtype=np.float32):
    img = nib.load(path)
    return np.asarray(img.dataobj, dtype=dtype), img


def same_grid(a, b):
    return a.shape[:3] == b.shape[:3] and np.allclose(a.affine, b.affine, atol=1e-3)


def on_grid(path, ref_path, out_path, interp="Linear"):
    """Return the image data on the reference grid (identity resampling by world
    coordinates if the voxel grids differ, e.g. different strides)."""
    img, ref = nib.load(path), nib.load(ref_path)
    if same_grid(img, ref):
        return np.asarray(img.dataobj, dtype=np.float32)
    if not os.path.isfile(out_path):
        cmd = ["antsApplyTransforms", "-d", "3", "-i", path, "-r", ref_path,
               "-o", out_path, "-n", interp, "-t", "identity"]
        if img.ndim == 4:
            cmd[3:3] = ["-e", "3"]
        run_container(cmd)
    return np.asarray(nib.load(out_path).dataobj, dtype=np.float32)


def shells(bvals):
    return np.round(np.asarray(bvals, dtype=float) / 100.0) * 100


def sh_basis(bvecs, lmax):
    """Real, symmetric spherical-harmonic basis (even orders) for unit vectors (n x 3)."""
    v = bvecs / np.linalg.norm(bvecs, axis=1, keepdims=True)
    theta = np.arccos(np.clip(v[:, 2], -1, 1))
    phi = np.arctan2(v[:, 1], v[:, 0])
    cols = []
    for l in range(0, lmax + 1, 2):
        for m in range(-l, l + 1):
            y = _sph(abs(m), l, theta, phi)
            cols.append(np.sqrt(2) * y.imag if m < 0 else (y.real if m == 0 else np.sqrt(2) * y.real))
    return np.stack(cols, axis=1)


def noise_fwhm(res, mask, zooms):
    """FWHM (mm) of spatially correlated noise from residual volumes (X,Y,Z,V), using the
    lag-1 autocorrelation per axis: FWHM = dx * sqrt(-2 ln2 / ln r)  (Gaussian smoothing model)."""
    var = np.mean(res[mask] ** 2)
    out = []
    for ax in range(3):
        pair = mask & np.roll(mask, -1, axis=ax)
        idx = [slice(None)] * 3
        idx[ax] = -1
        pair[tuple(idx)] = False                      # no wrap-around pairs
        d = np.roll(res, -1, axis=ax) - res
        r = 1.0 - np.mean(d[pair] ** 2) / (2.0 * var)
        out.append(zooms[ax] * np.sqrt(-2 * np.log(2) / np.log(r)) if 0 < r < 1 else np.nan)
    return out


def map_path(q, m):
    """File of model map m for one pipeline (TMI, NODDI or WMTI)."""
    if m in TMI_MAPS:
        return f"{q['tmi']}/{m}.nii"
    if m in NODDI_MAPS:
        return f"{q['noddi']}/fit_{m}.nii.gz"
    return f"{q['wmti']}/{m}.nii.gz"


def designer_group(sid):
    log = one(f"{DESIGNER_DIR}/sub-{sid}/{SES}/sub-{sid}_{SES}_designer_command.txt")
    txt = open(log).read()
    version = "v2.0.17" if "v2.0.17" in txt else ("v2.0.13" if "v2.0.13" in txt else "unknown")
    return ("complex" if " -phase " in txt or "-phase\n" in txt or "-phase " in txt else "magnitude"), version


# =============================================================================
#  INPUTS
# =============================================================================
def subject_paths(sid):
    sub = f"sub-{sid}"
    des_base = f"{DESIGNER_DIR}/{sub}/{SES}"
    scratch = one(f"{des_base}/scratch/designer-tmp-*")
    qsi_dwi_dir = f"{QSIPREP_DIR}/{sub}/{SES}/dwi"
    qsi_dwi = one(f"{qsi_dwi_dir}/{sub}_{SES}_*_space-T1w_desc-preproc_dwi.nii.gz")
    qpfx = qsi_dwi[: -len("_desc-preproc_dwi.nii.gz")]
    fits_bvec = f"{FITS_DIR}/{sub}/dwi.bvec"
    return {
        "DESIGNER": {
            "dwi": f"{des_base}/dwi/{sub}_{SES}_desc-designer_dwi.nii.gz",
            "bval": f"{des_base}/dwi/{sub}_{SES}_desc-designer_dwi.bval",
            "bvec": f"{des_base}/dwi/{sub}_{SES}_desc-designer_dwi.bvec",
            "mask": f"{scratch}/brain_mask.nii",
            "cnr": f"{scratch}/eddy_processing/dwi_post_eddy.eddy_cnr_maps.nii.gz",
            "tmi": f"{TMI_DIR}/{sub}/{SES}/maps",
            "noddi": f"{NODDI_DIR}/{sub}/{SES}/maps",
            "wmti": f"{WMTI_ROOT}/{sub}/{SES}/maps",
        },
        "QSIPrep": {
            "dwi": qsi_dwi,
            "bval": f"{FITS_DIR}/{sub}/dwi.bval" if os.path.isfile(fits_bvec) else qpfx + "_desc-preproc_dwi.bval",
            "bvec": fits_bvec if os.path.isfile(fits_bvec) else qpfx + "_desc-preproc_dwi.bvec",
            "mask": qpfx + "_desc-brain_mask.nii.gz",
            "cnr": qpfx + "_desc-eddy_cnr.nii.gz",
            "dwiref": qpfx + "_dwiref.nii.gz",
            "tmi": f"{FITS_DIR}/{sub}/tmi/maps",
            "noddi": f"{FITS_DIR}/{sub}/noddi/maps",
            "wmti": f"{FITS_DIR}/{sub}/wmti/maps",
        },
        "aseg": one(f"{QSIPREP_DIR}/{sub}/anat/{sub}_desc-aseg_dseg.nii.gz"),
    }


# =============================================================================
#  REGISTRATION AND ROIS
# =============================================================================
def prepare_space(sid, p, work, redo=False):
    """Rigid DESIGNER mean-b0 -> QSIPrep dwiref registration, and the ROIs on both grids."""
    os.makedirs(work, exist_ok=True)
    des = p["DESIGNER"]

    # DESIGNER mean b0
    meanb0 = f"{work}/des_meanb0.nii.gz"
    if redo or not os.path.isfile(meanb0):
        data, img = load(des["dwi"])
        b0 = np.loadtxt(des["bval"]) < B0_THR
        nib.save(nib.Nifti1Image(data[..., b0].mean(axis=3), img.affine, img.header), meanb0)
        del data

    # Rigid registration (fixed = QSIPrep b0 reference, moving = DESIGNER mean b0)
    xfm = f"{work}/des2qsi_0GenericAffine.mat"
    if redo or not os.path.isfile(xfm):
        fixed, moving = p["QSIPrep"]["dwiref"], meanb0
        run_container([
            "antsRegistration", "-d", "3", "-o", f"{work}/des2qsi_",
            "-r", f"[{fixed},{moving},1]",
            "-m", f"MI[{fixed},{moving},1,32,Regular,0.25]",
            "-t", "Rigid[0.1]", "-c", "[1000x500x250x100,1e-6,10]",
            "-f", "8x4x2x1", "-s", "3x2x1x0vox", "-n", "Linear", "-u", "1", "-z", "1",
        ])
        run_container(["antsApplyTransforms", "-d", "3", "-i", meanb0, "-r", fixed,
                       "-o", f"{work}/des_meanb0_in_qsi.nii.gz", "-t", xfm, "-n", "Linear"])

    # ROI fraction maps (1 mm, T1w) -> each pipeline grid, then threshold
    aseg, aimg = load(p["aseg"], np.int32)
    rois = {}
    for name, labels in ROI_LABELS.items():
        src = f"{work}/roi_{name}_t1w.nii.gz"
        if redo or not os.path.isfile(src):
            nib.save(nib.Nifti1Image(np.isin(aseg, labels).astype(np.float32), aimg.affine), src)
        for pipe, ref, tfm in [("DESIGNER", meanb0, f"[{xfm},1]"),
                               ("QSIPrep", p["QSIPrep"]["dwiref"], "identity")]:
            out = f"{work}/roi_{name}_{pipe}.nii.gz"
            if redo or not os.path.isfile(out):
                run_container(["antsApplyTransforms", "-d", "3", "-i", src, "-r", ref,
                               "-o", out, "-n", "Linear", "-t", tfm])
            rois[(pipe, name)] = np.asarray(nib.load(out).dataobj) >= ROI_MIN_FRACTION
    return meanb0, xfm, rois


# =============================================================================
#  METRICS FOR ONE PIPELINE
# =============================================================================
def pipeline_metrics(pipe, q, rois, ref_path, work):
    rows = []

    def add(metric, roi, value):
        rows.append({"pipeline": pipe, "metric": metric, "roi": roi, "value": float(value)})

    data, img = load(q["dwi"])
    mask_img = on_grid(q["mask"], ref_path, f"{work}/{pipe}_mask.nii.gz", "NearestNeighbor") > 0
    roi = {name: rois[(pipe, name)] & mask_img for name in ROI_LABELS}
    for name in ROI_LABELS:
        add("n_voxels", name, roi[name].sum())

    bvals = shells(np.loadtxt(q["bval"]))
    bvecs = np.loadtxt(q["bvec"]).T
    b0 = bvals < B0_THR

    # --- b0 tSNR, noise floor
    b0data = data[..., b0]
    mean_b0 = b0data.mean(axis=3)
    with np.errstate(divide="ignore", invalid="ignore"):
        tsnr = mean_b0 / b0data.std(axis=3, ddof=1)
    for name in ("wm", "deepgm"):
        add("b0_tsnr", name, np.nanmedian(tsnr[roi[name]]))
    mean_2700 = data[..., bvals == 2700].mean(axis=3)
    add("noise_floor_b2700", "ventricles",
        np.median(mean_2700[roi["ventricles"]]) / np.median(mean_b0[roi["ventricles"]]))
    with np.errstate(divide="ignore", invalid="ignore"):
        add("b2700_over_b0", "wm", np.nanmedian((mean_2700 / mean_b0)[roi["wm"]]))

    # --- noise smoothness from b0 residuals
    res = b0data - mean_b0[..., None]
    fw = noise_fwhm(res, ndimage.binary_erosion(mask_img, iterations=2), img.header.get_zooms()[:3])
    for axname, v in zip("xyz", fw):
        add(f"noise_fwhm_{axname}_mm", "brain", v)
    add("noise_fwhm_mm", "brain", np.prod(fw) ** (1 / 3))
    del b0data, res

    # --- per-shell spherical-harmonic fit residual (white matter)
    wm_sig = data[roi["wm"]]                              # (n_vox, n_vol)
    for b, lmax in SHELL_LMAX.items():
        sel = bvals == b
        if sel.sum() <= (lmax + 1) * (lmax + 2) // 2:
            continue
        B = sh_basis(bvecs[sel], lmax)
        hat = B @ np.linalg.pinv(B)
        S = wm_sig[:, sel]
        R = S - S @ hat.T
        with np.errstate(divide="ignore", invalid="ignore"):
            nrmse = np.sqrt(np.mean(R ** 2, axis=1)) / np.mean(S, axis=1)
        add(f"sh_nrmse_b{b}", "wm", np.nanmedian(nrmse))
    del data, wm_sig

    # --- eddy SNR/CNR maps (vol 0: b0 SNR; then CNR per shell, ascending b)
    if os.path.isfile(q["cnr"]):
        cnr = on_grid(q["cnr"], ref_path, f"{work}/{pipe}_cnr.nii.gz")
        names = ["eddy_snr_b0"] + [f"eddy_cnr_b{b}" for b in sorted(SHELL_LMAX)]
        for i, n in enumerate(names[: cnr.shape[3]]):
            add(n, "wm", np.nanmedian(cnr[..., i][roi["wm"]]))
    else:
        print(f"    WARNING {pipe}: no eddy CNR map ({q['cnr']})")

    # --- model maps: ROI medians, DKI plausibility
    maps = {}
    for m in TMI_MAPS:
        f = f"{q['tmi']}/{m}.nii"
        if os.path.isfile(f):
            maps[m] = on_grid(f, ref_path, f"{work}/{pipe}_{m}.nii.gz")
    for m in NODDI_MAPS:
        f = f"{q['noddi']}/fit_{m}.nii.gz"
        if os.path.isfile(f):
            maps[m] = on_grid(f, ref_path, f"{work}/{pipe}_{m}.nii.gz")
    if not maps:
        print(f"    WARNING {pipe}: no TMI/NODDI maps found ({q['tmi']}, {q['noddi']})")
    for m, arr in maps.items():
        for name in ("wm", "deepgm"):
            add(m, name, np.nanmedian(np.where(np.isfinite(arr), arr, np.nan)[roi[name]]))
        if m.startswith("mk_"):
            bad = ~np.isfinite(arr) | (arr < 0) | (arr > 3)
            add(f"{m}_implausible_frac", "wm", bad[roi["wm"]].mean())
            add(f"{m}_implausible_frac", "brain", bad[mask_img].mean())

    # --- WMTI: only in coherent white matter (validity mask from fit_wmti.py)
    vpath = f"{q['wmti']}/wmti_validmask.nii.gz"
    if os.path.isfile(vpath):
        valid = on_grid(vpath, ref_path, f"{work}/{pipe}_wmti_validmask.nii.gz", "NearestNeighbor") > 0
        sel = roi["wm"] & valid
        add("wmti_valid_frac", "wm", sel.sum() / max(roi["wm"].sum(), 1))
        for m in WMTI_MAPS:
            arr = on_grid(map_path(q, m), ref_path, f"{work}/{pipe}_{m}.nii.gz")
            add(m, "wm_valid", np.median(arr[sel]) if sel.any() else np.nan)
    else:
        print(f"    WARNING {pipe}: no WMTI maps ({q['wmti']})")
    return rows


# =============================================================================
#  VOXELWISE AGREEMENT (DESIGNER resampled onto the QSIPrep grid)
# =============================================================================
def agreement(sid, p, xfm, rois, work):
    rows = []
    ref = p["QSIPrep"]["dwiref"]
    wm = rois[("QSIPrep", "wm")]
    for m in AGREEMENT_MAPS:
        dsrc, qsrc = map_path(p["DESIGNER"], m), map_path(p["QSIPrep"], m)
        if not (os.path.isfile(dsrc) and os.path.isfile(qsrc)):
            continue
        out_val, out_ok = f"{work}/agree_{m}_des_in_qsi.nii.gz", f"{work}/agree_{m}_desvalid_in_qsi.nii.gz"
        if not os.path.isfile(out_val):
            d, dimg = load(dsrc)
            ok = np.isfinite(d)
            nib.save(nib.Nifti1Image(np.where(ok, d, 0).astype(np.float32), dimg.affine), f"{work}/tmp_{m}.nii.gz")
            nib.save(nib.Nifti1Image(ok.astype(np.float32), dimg.affine), f"{work}/tmp_{m}_ok.nii.gz")
            for src, dst in [(f"{work}/tmp_{m}.nii.gz", out_val), (f"{work}/tmp_{m}_ok.nii.gz", out_ok)]:
                run_container(["antsApplyTransforms", "-d", "3", "-i", src, "-r", ref,
                               "-o", dst, "-n", "Linear", "-t", xfm])
        d = np.asarray(nib.load(out_val).dataobj, dtype=np.float32)
        dok = np.asarray(nib.load(out_ok).dataobj) > 0.999
        q = on_grid(qsrc, ref, f"{work}/QSIPrep_{m}.nii.gz")
        sel = wm & dok & np.isfinite(q)
        if m.startswith("wmti_"):
            qv = on_grid(f"{p['QSIPrep']['wmti']}/wmti_validmask.nii.gz", ref,
                         f"{work}/QSIPrep_wmti_validmask.nii.gz", "NearestNeighbor") > 0
            sel &= qv
        if m.startswith("mk_"):
            sel &= (q > 0) & (q < 3) & (d > 0) & (d < 3)
        x, y = d[sel], q[sel]
        rows.append({"subject": sid, "map": m, "n_voxels": int(sel.sum()),
                     "pearson_r": float(np.corrcoef(x, y)[0, 1]),
                     "mean_designer": float(x.mean()), "mean_qsiprep": float(y.mean()),
                     "mean_diff_des_minus_qsi": float((x - y).mean()),
                     "sd_diff": float((x - y).std(ddof=1)),
                     "rel_diff_pct": float(100 * (x - y).mean() / y.mean())})
    return rows


# =============================================================================
#  SUMMARY AND FIGURES
# =============================================================================
def summarize(df):
    wide = df.pivot_table(index=["subject", "group", "metric", "roi"], columns="pipeline",
                          values="value").reset_index()
    wide = wide.dropna(subset=PIPELINES)
    wide["diff"] = wide["DESIGNER"] - wide["QSIPrep"]
    out = []
    for (metric, roi), g in wide.groupby(["metric", "roi"]):
        for grp, gg in [("all", g)] + list(g.groupby("group")):
            row = {"metric": metric, "roi": roi, "group": grp, "n": len(gg)}
            for pipe in PIPELINES:
                row[f"{pipe}_mean"] = gg[pipe].mean()
                row[f"{pipe}_sd"] = gg[pipe].std(ddof=1)
                row[f"{pipe}_cov_pct"] = 100 * gg[pipe].std(ddof=1) / gg[pipe].mean()
            row["diff_mean"] = gg["diff"].mean()
            row["diff_sd"] = gg["diff"].std(ddof=1)
            row["n_designer_higher"] = int((gg["diff"] > 0).sum())
            out.append(row)
    return pd.DataFrame(out)


def paired_figure(df, panels, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ncol = 4
    nrow = int(np.ceil(len(panels) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 3.0 * nrow), squeeze=False)
    colors = {"complex": "#1f77b4", "magnitude": "#d62728"}
    for ax, (metric, roi) in zip(axes.flat, panels):
        sub = df[(df.metric == metric) & (df.roi == roi)]
        wide = sub.pivot_table(index=["subject", "group"], columns="pipeline", values="value").reset_index()
        for _, r in wide.iterrows():
            if all(pp in r and pd.notna(r[pp]) for pp in PIPELINES):
                ax.plot([0, 1], [r["DESIGNER"], r["QSIPrep"]], "-o", color=colors.get(r["group"], "k"),
                        alpha=0.8, ms=4, lw=1)
        ax.set_xticks([0, 1], PIPELINES)
        ax.set_xlim(-0.3, 1.3)
        ax.set_title(f"{metric}\n({roi})", fontsize=9)
        ax.tick_params(labelsize=8)
    for ax in axes.flat[len(panels):]:
        ax.axis("off")
    handles = [plt.Line2D([], [], color=c, marker="o", label=g) for g, c in colors.items()]
    fig.legend(handles=handles, loc="upper right", fontsize=8, title="DESIGNER path")
    fig.suptitle(title, fontsize=11)
    fig.tight_layout(rect=(0, 0, 0.93, 0.95))
    fig.savefig(path, dpi=150)
    plt.close(fig)


# =============================================================================
#  MAIN
# =============================================================================
def main():
    ap = argparse.ArgumentParser(description="DESIGNER vs QSIPrep comparison (pilot subjects).")
    ap.add_argument("--subjects", nargs="+", default=PILOT)
    ap.add_argument("--redo", action="store_true", help="recompute registration/ROIs (cached otherwise)")
    ap.add_argument("--no-figures", action="store_true")
    args = ap.parse_args()

    os.environ.setdefault("ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS", os.environ.get("SLURM_CPUS_PER_TASK", "4"))
    results = f"{COMP_DIR}/results"
    os.makedirs(f"{results}/figures", exist_ok=True)

    all_rows, agree_rows = [], []
    for sid in [s.replace("sub-", "") for s in args.subjects]:
        print(f"\n=== sub-{sid} ===")
        try:
            p = subject_paths(sid)
        except FileNotFoundError as e:
            print(f"  SKIP: {e}")
            continue
        group, version = designer_group(sid)
        if not os.path.isfile(f"{FITS_DIR}/sub-{sid}/status.done"):
            print("  WARNING: QSIPrep TMI/NODDI fits not finished; model-map metrics will be missing")
        work = f"{COMP_DIR}/work/sub-{sid}"
        print(f"  group={group}  DESIGNER {version}  -> registration + ROIs")
        meanb0, xfm, rois = prepare_space(sid, p, work, redo=args.redo)
        refs = {"DESIGNER": meanb0, "QSIPrep": p["QSIPrep"]["dwiref"]}
        for pipe in PIPELINES:
            print(f"  {pipe}: metrics")
            for r in pipeline_metrics(pipe, p[pipe], rois, refs[pipe], work):
                r.update({"subject": sid, "group": group, "designer_version": version})
                all_rows.append(r)
        agree_rows += [dict(r, group=group) for r in agreement(sid, p, xfm, rois, work)]

    if not all_rows:
        sys.exit("No subjects processed.")
    df = pd.DataFrame(all_rows)[["subject", "group", "designer_version", "pipeline", "metric", "roi", "value"]]
    df.to_csv(f"{results}/metrics_long.csv", index=False)
    summary = summarize(df)
    summary.to_csv(f"{results}/summary.csv", index=False)
    if agree_rows:
        pd.DataFrame(agree_rows).to_csv(f"{results}/agreement.csv", index=False)
    pd.DataFrame(sorted(DESCRIPTIONS.items()), columns=["metric", "meaning"]).to_csv(
        f"{results}/metric_descriptions.csv", index=False)

    if not args.no_figures:
        quality = [("b0_tsnr", "wm"), ("noise_floor_b2700", "ventricles"), ("b2700_over_b0", "wm"),
                   ("noise_fwhm_mm", "brain"), ("sh_nrmse_b1200", "wm"), ("sh_nrmse_b2700", "wm"),
                   ("eddy_snr_b0", "wm"), ("eddy_cnr_b2700", "wm"), ("mk_dki_implausible_frac", "wm")]
        maps = [("fa_dti", "wm"), ("md_dti", "wm"), ("mk_dki", "wm"), ("ak_dki", "wm"),
                ("rk_dki", "wm"), ("NDI", "wm"), ("ODI", "wm"), ("FWF", "wm"),
                ("wmti_awf", "wm_valid"), ("wmti_da", "wm_valid"), ("wmti_de_par", "wm_valid"),
                ("wmti_de_perp", "wm_valid")]
        paired_figure(df, quality, f"{results}/figures/quality_metrics.png",
                      "Data quality: DESIGNER vs QSIPrep (lines = subjects)")
        paired_figure(df, maps, f"{results}/figures/model_maps_wm.png",
                      "White-matter medians of model maps: DESIGNER vs QSIPrep")

    print(f"\nResults in {results}/")
    key = summary[(summary.group == "all")][["metric", "roi", "n", "DESIGNER_mean", "QSIPrep_mean",
                                             "diff_mean", "n_designer_higher"]]
    with pd.option_context("display.max_rows", 200, "display.width", 160, "display.precision", 4):
        print(key.to_string(index=False))


if __name__ == "__main__":
    main()
