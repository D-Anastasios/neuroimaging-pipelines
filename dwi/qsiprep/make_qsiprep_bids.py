#!/usr/bin/env python3
"""
make_qsiprep_bids.py
Build a QSIPrep-specific view of the Tiger BIDS dataset (symlinks, no data copied).

Why: in the raw BIDS dataset the reverse-PE b0 is stored as
    dwi/sub-XX_ses-S01_acq-b0_dir-PA_dwi.nii.gz
so QSIPrep treats it as a second DWI series ("rpe_series"), concatenates it with
the b2700 series and eddy crashes ("Global index not dwi").

In the QSIPrep view:
    anat/  T1w                                   (symlink)
    dwi/   acq-b2700_dir-AP_dwi .nii.gz/.bval/.bvec/.json  (symlinks, magnitude only)
    fmap/  acq-dwi_dir-PA_epi.nii.gz             (symlink to the PA b0)
           acq-dwi_dir-PA_epi.json               (real file, + IntendedFor -> AP dwi)
The b2700 direction is detected (sub-C01 was acquired PA, with an AP reverse b0).
If ses-S01 has no T1w, a T1w from another session is linked under its own
session folder (sub-G22: T1w only in ses-S02).
The GRE phasediff fieldmaps (fMRI) and the part-mag/part-phase files are left out.
QSIPrep then runs TOPUP on the AP/PA b0s and eddy on the AP series only,
the same design as DESIGNER -rpe_pair.

The raw BIDS dataset is never modified.

Usage:
    python make_qsiprep_bids.py              # all subjects with the needed files
    python make_qsiprep_bids.py C09 G22      # only these subjects
"""

import glob
import json
import os
import sys

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

BIDS_DIR = f"{TIGER_ROOT}/data/bids"
OUT_DIR = f"{TIGER_ROOT}/data/bids_qsiprep"
SES = "ses-S01"


def link(src, dst):
    """Create/refresh an absolute symlink dst -> src."""
    if os.path.lexists(dst):
        os.remove(dst)
    os.symlink(src, dst)


OPPOSITE = {"AP": "PA", "PA": "AP", "LR": "RL", "RL": "LR"}


def find_t1w(sub):
    """Return (session, path-without-extension) of the T1w; ses-S01 preferred."""
    pref = os.path.join(BIDS_DIR, sub, SES, "anat", f"{sub}_{SES}_T1w")
    if os.path.isfile(pref + ".nii.gz"):
        return SES, pref
    for nii in sorted(glob.glob(os.path.join(BIDS_DIR, sub, "ses-*", "anat", f"{sub}_ses-*_T1w.nii.gz"))):
        return nii.split(os.sep)[-3], nii[:-len(".nii.gz")]
    return None, None


def build_subject(sid):
    sub = f"sub-{sid}"
    src = os.path.join(BIDS_DIR, sub, SES)
    dst = os.path.join(OUT_DIR, sub, SES)

    # Main DWI: the (magnitude) b2700 series, whatever its PE direction
    mains = sorted(glob.glob(os.path.join(src, "dwi", f"{sub}_{SES}_acq-b2700_dir-*_dwi.nii.gz")))
    mains = [m for m in mains if "_part-" not in m]
    if len(mains) != 1:
        return f"SKIP {sub}: expected 1 acq-b2700 dwi, found {len(mains)}"
    main = os.path.basename(mains[0])[:-len(".nii.gz")]
    pe = main.split("_dir-")[1].split("_")[0]
    rpe = OPPOSITE.get(pe)
    if rpe is None:
        return f"SKIP {sub}: unknown PE label dir-{pe}"
    rev = f"{sub}_{SES}_acq-b0_dir-{rpe}_dwi"

    t1_ses, t1 = find_t1w(sub)

    needed = [os.path.join(src, "dwi", main + e) for e in (".nii.gz", ".bval", ".bvec", ".json")]
    needed += [os.path.join(src, "dwi", rev + e) for e in (".nii.gz", ".json")]
    missing = [os.path.basename(p) for p in needed if not os.path.isfile(p)]
    if t1 is None or not os.path.isfile(t1 + ".json"):
        missing.append("T1w (any session)")
    if missing:
        return f"SKIP {sub}: missing {', '.join(missing)}"

    t1_dst = os.path.join(OUT_DIR, sub, t1_ses, "anat")
    for d in (t1_dst, os.path.join(dst, "dwi"), os.path.join(dst, "fmap")):
        os.makedirs(d, exist_ok=True)

    for e in (".nii.gz", ".json"):
        link(t1 + e, os.path.join(t1_dst, os.path.basename(t1) + e))
    for e in (".nii.gz", ".bval", ".bvec", ".json"):
        link(os.path.join(src, "dwi", main + e), os.path.join(dst, "dwi", main + e))

    epi = f"{sub}_{SES}_acq-dwi_dir-{rpe}_epi"
    link(os.path.join(src, "dwi", rev + ".nii.gz"), os.path.join(dst, "fmap", epi + ".nii.gz"))

    with open(os.path.join(src, "dwi", rev + ".json")) as f:
        rev_meta = json.load(f)
    with open(os.path.join(src, "dwi", main + ".json")) as f:
        main_meta = json.load(f)

    rev_meta["IntendedFor"] = [f"{SES}/dwi/{main}.nii.gz"]
    epi_json = os.path.join(dst, "fmap", epi + ".json")
    if os.path.lexists(epi_json):
        os.remove(epi_json)
    with open(epi_json, "w") as f:
        json.dump(rev_meta, f, indent=2)

    # Sanity checks for TOPUP: opposite PE directions, same readout time
    notes = []
    if t1_ses != SES:
        notes.append(f"T1w from {t1_ses}")
    pe_m, pe_r = main_meta.get("PhaseEncodingDirection"), rev_meta.get("PhaseEncodingDirection")
    if not pe_m or not pe_r or pe_m.rstrip("-") != pe_r.rstrip("-") or pe_m == pe_r:
        notes.append(f"WARNING PE dirs main={pe_m} rev={pe_r}")
    trt_m, trt_r = main_meta.get("TotalReadoutTime"), rev_meta.get("TotalReadoutTime")
    if trt_m is None or trt_r is None or abs(trt_m - trt_r) > 1e-6:
        notes.append(f"WARNING TotalReadoutTime main={trt_m} rev={trt_r}")
    return f"OK   {sub}  dir-{pe}" + (f"  ({'; '.join(notes)})" if notes else "")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    desc = {
        "Name": "Tiger DWI - QSIPrep view (symlinks to ../bids)",
        "BIDSVersion": "1.8.0",
        "DatasetType": "raw",
        "GeneratedBy": [{"Name": "make_qsiprep_bids.py",
                         "Description": "PA b0 moved from dwi/ to fmap/ as _epi with IntendedFor"}],
    }
    with open(os.path.join(OUT_DIR, "dataset_description.json"), "w") as f:
        json.dump(desc, f, indent=2)
    with open(os.path.join(OUT_DIR, "README"), "w") as f:
        f.write("Generated by code_dwi/qsiprep/make_qsiprep_bids.py. Do not edit; "
                "re-run the script instead. Data are symlinks to ../bids.\n")

    if len(sys.argv) > 1:
        subjects = [s.replace("sub-", "") for s in sys.argv[1:]]
    else:
        subjects = sorted(d[4:] for d in os.listdir(BIDS_DIR)
                          if d.startswith("sub-") and os.path.isdir(os.path.join(BIDS_DIR, d, SES, "dwi")))

    results = [build_subject(s) for s in subjects]
    print("\n".join(results))
    n_ok = sum(r.startswith("OK") for r in results)
    print(f"\n{n_ok}/{len(results)} subjects written to {OUT_DIR}")
    return 0 if n_ok == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
