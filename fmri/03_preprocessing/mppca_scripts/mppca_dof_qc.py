#!/usr/bin/env python
"""
code/03_preprocessing/mppca_scripts/mppca_dof_qc.py

How many temporal degrees of freedom did MPPCA actually cost?

The -rank map cannot answer this. dwidenoise slides overlapping 5x5x5 patches
and averages the results, so a voxel receives contributions from up to 125
different local decompositions and the output retains far more temporal rank
than any single patch. The rank map is an upper bound on local rank loss, not
K for the t-inflation formula.

What does answer it is Thirion's estimator (Neurostars 19100): the effective
degrees of freedom of a 4D dataset is the number of non-negligible singular
values of its voxels-by-time matrix. Measure that on the raw data and on the
MPPCA-denoised data and take the difference.

Computed via the T x T Gram matrix rather than a full SVD, so memory stays at
535 x 535 regardless of how many voxels are in the mask.

Usage
-----
    python mppca_dof_qc.py sub-C01 run-01 2

The measure is the NUMERICAL RANK: how many singular values remain above a
relative tolerance. Validated against synthetic hard rank cuts, where it
recovers the true loss to within a few dimensions (34 of 35, 134 of 135,
231 of 235).

Note on measures that do NOT work here, so they are not retried: "components
for 99% of variance" and entropy-based effective rank are both blind to this.
In fMRI most variance sits in a handful of structured components, while a rank
cut removes low-variance directions - so those measures barely move even when
235 dimensions are discarded. Only the tail of the spectrum carries the signal
we are after.
"""

import os
import sys
import numpy as np
import nibabel as nib

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

ROOT = f"{TIGER_ROOT}"
RAW = os.path.join(ROOT, "data/bids")
DEN = os.path.join(ROOT, "data/bids_mppca_denoised")   # production output
SESSION = "ses-S01"
TASK = "SkewedGambling"
CHUNK = 20000            # voxels per chunk
MASK_FRAC = 0.15         # brain mask: tmean > MASK_FRAC * p99(tmean)


def brain_mask(path, frac=MASK_FRAC):
    """Crude brain mask from the temporal mean. Adequate here: we only need to
    exclude air, and the rank estimate is not sensitive to the exact boundary."""
    m = nib.load(path).get_fdata(dtype=np.float32).mean(axis=-1)
    return m > frac * np.percentile(m, 99)


def gram(path, mask, chunk=CHUNK):
    """T x T Gram matrix of the voxel-demeaned timeseries inside mask."""
    img = nib.load(path)
    data = img.get_fdata(dtype=np.float32)
    T = data.shape[-1]
    Y = data.reshape(-1, T)[mask.ravel()]
    G = np.zeros((T, T), dtype=np.float64)
    for i in range(0, Y.shape[0], chunk):
        block = Y[i:i + chunk].astype(np.float64)
        block -= block.mean(axis=1, keepdims=True)      # demean each voxel
        G += block.T @ block
    return G, T, Y.shape[0]


TOLS = (1e-8, 1e-6, 1e-4, 1e-2)


def eig_desc(G):
    """Eigenvalues (descending, absolute) and eigenvectors of a Gram matrix."""
    w, V = np.linalg.eigh(G)
    order = np.argsort(w)[::-1]
    return np.clip(w[order], 0, None), V[:, order]


def numerical_rank(ev, tol):
    """Count of singular values above tol, relative to the largest."""
    sv = np.sqrt(ev)
    return int((sv / sv[0] > tol).sum()) if sv[0] > 0 else 0


def effective_dims_lost(G_raw, G_den):
    """K_eff = sum_i (1 - g_i), with g_i the fraction of variance retained
    along the i-th temporal direction of the RAW data.

    Projecting onto the raw basis avoids assuming the two decompositions share
    singular vectors. For a hard rank cut this returns the true number of
    discarded dimensions; for shrinkage it returns the fractional equivalent,
    which is what enters the variance bookkeeping:

        E[RSS_filtered] = sigma^2 * sum_i g_i
        t inflated by sqrt( (T - p) / sum_i g_i )
    """
    ev_raw, U = eig_desc(G_raw)
    den_var = np.einsum("ij,jk,ki->i", U.T, G_den, U)      # diag(U' G_den U)
    keep = ev_raw > ev_raw.max() * 1e-12
    g = np.zeros_like(ev_raw)
    g[keep] = np.clip(den_var[keep] / ev_raw[keep], 0.0, 1.0)
    return float((1.0 - g[keep]).sum()), g, keep


def main():
    if len(sys.argv) != 4:
        sys.exit(f"usage: {sys.argv[0]} <subject> <run> <echo>   "
                 f"e.g. {sys.argv[0]} sub-C01 run-01 2")
    subj, run, echo = sys.argv[1], sys.argv[2], sys.argv[3]
    tag = f"{subj}_{run}_echo-{echo}"
    stem = f"{subj}_{SESSION}_task-{TASK}_{run}_echo-{echo}_bold.nii.gz"

    raw = os.path.join(RAW, subj, SESSION, "func", stem)
    den = os.path.join(DEN, subj, SESSION, "func", stem)

    for p in (raw, den):
        if not os.path.exists(p):
            sys.exit(f"missing: {p}")

    mask = brain_mask(raw)
    print(f"{tag}   mask voxels: {mask.sum()}\n")

    G = {}
    for name, path in (("raw", raw), ("MPPCA", den)):
        G[name], T, nvox = gram(path, mask)
        print(f"  {name:6s}  T={T}  voxels={nvox}")
    print(f"  assumed FEAT residual dof for this run: {T - 22}")

    ev_raw, _ = eig_desc(G["raw"])
    ev_den, _ = eig_desc(G["MPPCA"])

    print("\n  numerical rank - detects a HARD cut only")
    print("  " + "-" * 58)
    print(f"  {'tolerance':>12s} {'raw':>8s} {'MPPCA':>8s} {'lost':>8s}")
    for tol in TOLS:
        r, d = numerical_rank(ev_raw, tol), numerical_rank(ev_den, tol)
        print(f"  {tol:12.0e} {r:8d} {d:8d} {r - d:8d}")
    print("  all zeros here means no direction was removed outright;")
    print("  read K_eff below instead.")

    K, g, keep = effective_dims_lost(G["raw"], G["MPPCA"])
    T_eff = int(keep.sum())

    print("\n  variance retained along the raw data's temporal directions")
    print("  " + "-" * 58)
    idx = [i for i in (0, 25, 50, 100, 200, 300, 400) if i < T_eff]
    print("  index " + "".join(f"{i:>9d}" for i in idx))
    print("  g_i   " + "".join(f"{g[i]:9.3f}" for i in idx))
    print(f"  mean g over {T_eff} directions: {g[keep].mean():.3f}")

    # FEAT residual dof for THIS run length. design.mat has 21 waves (+mean),
    # so dof ~= T - 22. compare_dof_accounting.ipynb reads FEAT's own stats/dof
    # if you want the exact figure.
    dof = float(T - 22)
    print("\n" + "=" * 62)
    print(f"  effective dimensions lost to MPPCA:  K_eff = {K:.1f}"
          f"  of {T_eff}")
    if 0 < K < dof:
        infl = np.sqrt(dof / (dof - K))
        print(f"  implied EXTRA t inflation:           x{infl:.3f}")
        print(f"  robust total inflation:              x{1.054 * infl:.3f}"
              "   (1.054 from tedana components)")
    else:
        print(f"  implied EXTRA t inflation:           n/a (K_eff={K:.1f})")
    print("=" * 62)
    print("""
Reading it:

  K_eff is ON TOP of the 49 tedana components, and it is the part that CANNOT
  be fixed by one-step regression: dwidenoise leaves no regressors to put in
  the design matrix.

  K_eff < ~20    uncorrectable cost negligible.
  K_eff > ~80    a real trade-off: genuine sensitivity against statistics that
                 cannot be made honest.

  g_i near 1 across the whole range means MPPCA barely touched the data.
  g_i falling steadily with index is the expected shape: MPPCA shrinks
  low-variance directions hardest. g_i near 0 in the tail with K_eff small
  would be contradictory - check the mask if you see that.

  CAVEAT: this treats MPPCA as if it were a fixed linear filter. It is
  voxel-local and data-dependent, so K_eff is an approximation, and it is
  measured on one echo of one run. Run it on both subjects and all three
  echoes before quoting a number.
""")


if __name__ == "__main__":
    main()
