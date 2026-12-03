#!/usr/bin/env python3
"""
fit_wmti.py
White Matter Tract Integrity (WMTI; Fieremans et al. 2011) for one subject,
with DIPY's DKI-microstructure model (dipy.reconst.dki_micro, R. Henriques) —
the same implementation DESIGNER's TMI had planned (its -WMTI option is
commented out in v2.0.13 and v2.0.17, so TMI writes no WMTI maps).

Run in the crnlenv conda env (DIPY 1.10). Normally called by submit_wmti_cpu.py:
    python fit_wmti.py --subject C09                      # DESIGNER output
    python fit_wmti.py --subject C09 --pipeline qsiprep   # QSIPrep pilot output
    python fit_wmti.py --subject C09 --n-cores 16

Model and settings
  - DKI fitted with weighted least squares on all shells (b = 0-2700), like TMI's DKI.
  - WMTI assumes a single bundle of aligned axons (sticks) plus an extra-axonal
    tensor, no exchange. It is only meaningful in coherent white matter:
    wmti_validmask = FA >= FA_MIN (default 0.4, a commonly used cut-off) & finite
    & 0 <= AWF <= 1. Maps are written for the whole brain mask; apply the valid
    mask (or your own WM mask) in analyses.
  - The b-vector convention (FSL vs world) does not matter: all outputs are
    rotation-invariant scalars.

Outputs (<out>/maps/, diffusivities in um^2/ms, like TMI):
  wmti_awf          axonal water fraction
  wmti_da           intra-axonal diffusivity (along the axons)
  wmti_de_par       extra-axonal (hindered) axial diffusivity
  wmti_de_perp      extra-axonal (hindered) radial diffusivity
  wmti_tortuosity   de_par / de_perp
  wmti_validmask    1 where WMTI is interpretable (see above)
  dipy_fa, dipy_mk  DIPY's DTI-FA and DKI-MK from the same fit (QC against TMI)
  <out>/status.done
"""

import argparse
import glob
import multiprocessing as mp
import os
import socket
import sys
import time
from datetime import datetime

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

# numpy/nibabel/dipy are imported inside the functions, so submit_wmti_cpu.py
# (which imports inputs() from here) also runs outside crnlenv.

DERIV = f"{TIGER_ROOT}/data/derivatives/dwi"
DESIGNER_DIR = f"{DERIV}/designer"
QSIPREP_DIR = f"{DERIV}/qsiprep_pilot"
QSIPREP_FITS = f"{DERIV}/comparison/qsiprep_fits"
WMTI_DIR = f"{DERIV}/wmti"
SES = "ses-S01"
B0_THR = 50
FA_MIN = 0.4
CHUNK = 2000            # voxels per worker task

_MODEL = None           # set before the pool forks (shared read-only by workers)


def one(pattern):
    hits = sorted(glob.glob(pattern))
    if len(hits) != 1:
        raise FileNotFoundError(f"expected 1 match for {pattern}, found {len(hits)}")
    return hits[0]


def inputs(sid, pipeline):
    """Paths of DWI, bval, bvec, mask and the output folder."""
    sub = f"sub-{sid}"
    if pipeline == "designer":
        base = f"{DESIGNER_DIR}/{sub}/{SES}"
        stem = f"{base}/dwi/{sub}_{SES}_desc-designer_dwi"
        scratch = one(f"{base}/scratch/designer-tmp-*")
        return {"dwi": stem + ".nii.gz", "bval": stem + ".bval", "bvec": stem + ".bvec",
                "mask": f"{scratch}/brain_mask.nii", "out": f"{WMTI_DIR}/{sub}/{SES}"}
    dwi = one(f"{QSIPREP_DIR}/{sub}/{SES}/dwi/{sub}_{SES}_*_space-T1w_desc-preproc_dwi.nii.gz")
    pfx = dwi[: -len("_desc-preproc_dwi.nii.gz")]
    fits = f"{QSIPREP_FITS}/{sub}"
    return {"dwi": dwi, "bval": f"{fits}/dwi.bval", "bvec": f"{fits}/dwi.bvec",
            "mask": pfx + "_desc-brain_mask.nii.gz", "out": f"{fits}/wmti"}


def _fit_chunk(block):
    """Fit WMTI on a (n_vox, n_vol) block; return (n_vox, 7) parameters."""
    import numpy as np
    fit = _MODEL.fit(block[:, None, None, :])
    cols = [fit.awf, fit.axonal_diffusivity, fit.hindered_ad, fit.hindered_rd,
            fit.tortuosity, fit.fa, fit.mk(min_kurtosis=-3.0 / 7, max_kurtosis=10)]
    return np.stack([np.asarray(c, dtype=np.float32).reshape(-1) for c in cols], axis=1)


def fit_subject(sid, pipeline="designer", n_cores=None):
    global _MODEL
    import nibabel as nib
    import numpy as np
    from dipy.core.gradients import gradient_table
    from dipy.reconst.dki_micro import KurtosisMicrostructureModel

    p = inputs(sid, pipeline)
    missing = [k for k in ("dwi", "bval", "bvec", "mask") if not os.path.isfile(p[k])]
    if missing:
        raise FileNotFoundError(f"sub-{sid} ({pipeline}): missing " +
                                ", ".join(f"{k}={p[k]}" for k in missing))
    maps_dir = f"{p['out']}/maps"
    os.makedirs(maps_dir, exist_ok=True)
    n_cores = n_cores or int(os.environ.get("SLURM_CPUS_PER_TASK", mp.cpu_count()))

    print(f"sub-{sid} ({pipeline}) on {socket.gethostname()}, {n_cores} cores")
    for k in ("dwi", "bval", "bvec", "mask"):
        print(f"  {k:5s} {p[k]}")
    t0 = time.time()

    img = nib.load(p["dwi"])
    data = np.asarray(img.dataobj, dtype=np.float32)
    mask_img = nib.load(p["mask"])
    if mask_img.shape[:3] != data.shape[:3] or not np.allclose(mask_img.affine, img.affine, atol=1e-3):
        raise ValueError("mask and DWI are not on the same voxel grid")
    mask = np.asarray(mask_img.dataobj) > 0
    bvals = np.loadtxt(p["bval"])
    bvecs = np.loadtxt(p["bvec"]).T
    gtab = gradient_table(bvals, bvecs=bvecs, b0_threshold=B0_THR)
    shells = sorted(set(np.round(bvals[bvals >= B0_THR], -2)))
    print(f"  shells {shells}, {int((bvals < B0_THR).sum())} b0, {int(mask.sum())} voxels in mask")

    _MODEL = KurtosisMicrostructureModel(gtab, fit_method="WLS")
    vox = data[mask]
    del data
    blocks = [vox[i:i + CHUNK] for i in range(0, len(vox), CHUNK)]
    ctx = mp.get_context("fork")
    with ctx.Pool(n_cores) as pool:
        res = np.concatenate(pool.map(_fit_chunk, blocks), axis=0)

    names = ["wmti_awf", "wmti_da", "wmti_de_par", "wmti_de_perp", "wmti_tortuosity", "dipy_fa", "dipy_mk"]
    scale = {"wmti_da": 1000.0, "wmti_de_par": 1000.0, "wmti_de_perp": 1000.0}   # mm^2/s -> um^2/ms
    out = {}
    for i, n in enumerate(names):
        vol = np.zeros(mask.shape, dtype=np.float32)
        vol[mask] = res[:, i] * scale.get(n, 1.0)
        out[n] = vol
    valid = mask & (out["dipy_fa"] >= FA_MIN) & np.isfinite(out["wmti_awf"]) \
        & (out["wmti_awf"] >= 0) & (out["wmti_awf"] <= 1)
    out["wmti_validmask"] = valid.astype(np.float32)

    for n, vol in out.items():
        vol = np.where(np.isfinite(vol), vol, 0).astype(np.float32)
        nib.save(nib.Nifti1Image(vol, img.affine), f"{maps_dir}/{n}.nii.gz")

    elapsed = time.time() - t0
    v = valid
    print(f"  valid WMTI voxels (FA>={FA_MIN}): {int(v.sum())}")
    if v.any():
        for n in ("wmti_awf", "wmti_da", "wmti_de_par", "wmti_de_perp", "wmti_tortuosity"):
            print(f"  median {n:16s} {np.median(out[n][v]):.4f}")
    with open(f"{p['out']}/status.done", "w") as f:
        f.write(f"completed: {datetime.now().isoformat()}\nhostname: {socket.gethostname()}\n"
                f"pipeline: {pipeline}\nduration_minutes: {elapsed / 60:.1f}\n"
                f"dwi: {p['dwi']}\nmask: {p['mask']}\nfa_min: {FA_MIN}\n")
    print(f"  done in {elapsed / 60:.1f} min -> {maps_dir}")


def main():
    ap = argparse.ArgumentParser(description="WMTI (DIPY DKI-micro) for one subject.")
    ap.add_argument("--subject", required=True)
    ap.add_argument("--pipeline", choices=["designer", "qsiprep"], default="designer")
    ap.add_argument("--n-cores", type=int, default=None)
    a = ap.parse_args()
    try:
        fit_subject(a.subject.replace("sub-", ""), a.pipeline, a.n_cores)
    except Exception as e:                      # noqa: BLE001 — report and fail the job
        print(f"FAILED: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
