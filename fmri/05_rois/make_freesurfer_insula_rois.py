#!/usr/bin/env python3
"""
make_freesurfer_insula_rois.py -- participant-specific insula ROIs from FreeSurfer
(Destrieux parcellation, aparc.a2009s+aseg), warped to the Tiger first-level grid
(MNI152NLin2009cAsym, 2.5 mm, 62 x 77 x 66).

ROIs per participant and hemisphere
  antinsula  anterior insula = G_insular_short + S_circular_insula_ant
  insula     whole insula    = the two above + G_Ins_lg_and_S_cent_ins
                               + S_circular_insula_inf + S_circular_insula_sup
  Volume codes are looked up by name (ctx_lh_<name> / ctx_rh_<name>) in FreeSurferColorLUT.txt
  (at the time of writing: short gyri 11118/12118, long gyrus 11117/12117,
  circular sulcus ant/inf/sup 11148-11150/12148-12150).

Each binary mask is made in the participant's FreeSurfer space, then warped with
that pipeline's own fMRIPrep transforms (fsnative -> T1w -> MNI152NLin2009cAsym),
linear interpolation, kept where >= 0.5 (same rule as the Bartra ROIs). The two
pipelines come from separate fMRIPrep runs whose T1w -> MNI transforms differ
slightly, so each pipeline gets its own set (same FreeSurfer labels).

Outputs (data/rois/MNI152NLin2009cAsym_res-2p5/freesurfer_destrieux/<set>/)
  sub-XX_<roi>_<L|R>.nii.gz        participant ROI (uint8)
  group_<roi>_<L|R>_overlap.nii.gz fraction of participants with the voxel in the ROI
  group_<roi>_<L|R>_min50.nii.gz   voxels in >= 50% of participants
  roi_summary.tsv                  voxels per participant and ROI
plus ../dice_between_sets.tsv (agreement of the two sets per participant).

Usage (crnlenv; antsApplyTransforms on PATH):
  python make_freesurfer_insula_rois.py [--workers 4] [--overwrite]
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

TIGER = Path(f"{TIGER_ROOT}")
FS_DIR = TIGER / "data/bids_mppca_denoised/derivatives/freesurfer-7.1.1/subjects"
SETS = {   # ROI set -> fMRIPrep derivatives whose transforms it uses
    "option1_mppca_optcom": TIGER / "data/bids_mppca_denoised/derivatives/fmriprep_me",
    "option2_vanilla": TIGER / "data/bids/derivatives/fmriprep_vanilla",
}
SESSION = "ses-S01"
ROI_ROOT = TIGER / "data/rois/MNI152NLin2009cAsym_res-2p5"
REF = ROI_ROOT / "bartra2013_fig3d_VS.nii.gz"          # the first-level grid
OUT_ROOT = ROI_ROOT / "freesurfer_destrieux"
SUBJECT_LIST = TIGER / "GLMs/gambling_task/level2/tiger_glm1_motion12_acompcor5/vanilla/level2_status.tsv"

LUT = Path(os.environ.get("FREESURFER_HOME", "/usr/local/freesurfer")) / "FreeSurferColorLUT.txt"
LABELS = {  # Destrieux label names
    "antinsula": ["G_insular_short", "S_circular_insula_ant"],
    "insula": ["G_insular_short", "S_circular_insula_ant", "G_Ins_lg_and_S_cent_ins",
               "S_circular_insula_inf", "S_circular_insula_sup"],
}
HEMI = {"L": "lh", "R": "rh"}


def lut_codes():
    codes = {}
    for line in LUT.read_text().splitlines():
        f = line.split()
        if len(f) >= 2 and f[0].isdigit():
            codes[f[1]] = int(f[0])
    return codes


CODES = lut_codes()
# path to antsApplyTransforms (a conda build may miss an ITK library); override with $ANTS_APPLY
ANTS = os.environ.get("ANTS_APPLY", "antsApplyTransforms")


def subjects():
    with open(SUBJECT_LIST) as f:
        return sorted(r["subject"] for r in csv.DictReader(f, delimiter="\t"))


def one_subject(sub, overwrite):
    seg_path = FS_DIR / sub / "mri/aparc.a2009s+aseg.mgz"
    seg_img = nib.load(seg_path)
    seg = np.asarray(seg_img.dataobj)
    ref = nib.load(REF)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for roi, idx in LABELS.items():
            for h, hemi in HEMI.items():
                codes = [CODES[f"ctx_{hemi}_{n}"] for n in idx]
                native = np.isin(seg, codes)
                assert native.any(), f"{sub}: no voxels for {roi}_{h} ({codes})"
                nat_path = Path(tmp) / f"{roi}_{h}_native.nii.gz"
                nib.save(nib.Nifti1Image(native.astype(np.float32), seg_img.affine), nat_path)
                for set_name, fmriprep in SETS.items():
                    out = OUT_ROOT / set_name / f"{sub}_{roi}_{h}.nii.gz"
                    if out.exists() and not overwrite:
                        raise FileExistsError(out)
                    anat = fmriprep / sub / SESSION / "anat"
                    xfm_mni = anat / f"{sub}_{SESSION}_from-T1w_to-MNI152NLin2009cAsym_mode-image_xfm.h5"
                    xfm_fs = anat / f"{sub}_{SESSION}_from-fsnative_to-T1w_mode-image_xfm.txt"
                    warped = Path(tmp) / f"{roi}_{h}_{set_name}.nii.gz"
                    # transforms are applied last-listed first: fsnative -> T1w, then T1w -> MNI
                    subprocess.run([ANTS, "-d", "3", "-i", str(nat_path), "-r", str(REF), "-o", str(warped),
                                    "-n", "Linear", "-t", str(xfm_mni), "-t", str(xfm_fs)],
                                   check=True, capture_output=True)
                    w = np.asarray(nib.load(warped).dataobj)
                    m = (w >= 0.5).astype(np.uint8)
                    img = nib.Nifti1Image(m, ref.affine, ref.header)
                    img.set_data_dtype(np.uint8)
                    nib.save(img, out)
                    rows.append(dict(subject=sub, set=set_name, roi=f"{roi}_{h}",
                                     n_native_1mm=int(native.sum()), n_vox=int(m.sum())))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()

    subs = subjects()
    for set_name, fmriprep in SETS.items():
        (OUT_ROOT / set_name).mkdir(parents=True, exist_ok=True)
        for s in subs:
            for f in [FS_DIR / s / "mri/aparc.a2009s+aseg.mgz",
                      fmriprep / s / SESSION / "anat" / f"{s}_{SESSION}_from-T1w_to-MNI152NLin2009cAsym_mode-image_xfm.h5",
                      fmriprep / s / SESSION / "anat" / f"{s}_{SESSION}_from-fsnative_to-T1w_mode-image_xfm.txt"]:
                if not f.exists():
                    sys.exit(f"missing: {f}")
    print(f"{len(subs)} participants, sets: {', '.join(SETS)}; antsApplyTransforms: {ANTS}")

    rows = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for i, r in enumerate(ex.map(one_subject, subs, [a.overwrite] * len(subs)), 1):
            rows += r
            print(f"  [{i}/{len(subs)}] {r[0]['subject']}", flush=True)

    ref = nib.load(REF)
    rois = [f"{roi}_{h}" for roi in LABELS for h in HEMI]
    for set_name in SETS:
        d = OUT_ROOT / set_name
        with open(d / "roi_summary.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["subject", "roi", "n_native_1mm", "n_vox"], delimiter="\t")
            w.writeheader()
            for r in rows:
                if r["set"] == set_name:
                    w.writerow({k: r[k] for k in w.fieldnames})
        for roi in rois:
            stack = np.stack([np.asarray(nib.load(d / f"{s}_{roi}.nii.gz").dataobj) for s in subs])
            ov = stack.mean(0).astype(np.float32)
            nib.save(nib.Nifti1Image(ov, ref.affine), d / f"group_{roi}_overlap.nii.gz")
            g = nib.Nifti1Image((ov >= 0.5).astype(np.uint8), ref.affine, ref.header)
            g.set_data_dtype(np.uint8)
            nib.save(g, d / f"group_{roi}_min50.nii.gz")
            print(f"{set_name} {roi}: group >=50% {int((ov >= 0.5).sum())} vox")

    s1, s2 = list(SETS)
    with open(OUT_ROOT / "dice_between_sets.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["subject"] + rois)
        for s in subs:
            out = [s]
            for roi in rois:
                a1 = np.asarray(nib.load(OUT_ROOT / s1 / f"{s}_{roi}.nii.gz").dataobj) > 0
                a2 = np.asarray(nib.load(OUT_ROOT / s2 / f"{s}_{roi}.nii.gz").dataobj) > 0
                out.append(f"{2 * (a1 & a2).sum() / (a1.sum() + a2.sum()):.3f}")
            w.writerow(out)
    print("done:", OUT_ROOT)


if __name__ == "__main__":
    main()
