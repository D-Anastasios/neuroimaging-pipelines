#!/usr/bin/env python
"""
make_noTD_fsfs.py -- copy first-level design.fsf files with every temporal
derivative switched off, into a separate tree, for a design-QC comparison.

Author  : Anastasios Dadiotis
Project : Tiger
Created : 2026-11-16

Only the .fsf files are copied (a few kB each); the EV files, confound files and
BOLD paths inside them still point at the originals, which are read, never
written. The real analysis tree under GLMs/ is not touched.

For each fsf:
    set fmri(deriv_yn<k>) 1      ->  0
    set fmri(evs_real) 32        ->  evs_orig (16)
    set fmri(con_real<i>.<j>)    ->  rewritten from con_orig, one weight per EV
                                     (the old ones carried a slot per derivative)

Layout kept identical, so design_qc.py still reads the design name from the path:
    <dst>/feats/<design>/<preproc>/<task>/sub-XX/run-YY/design.fsf

Usage:
    python make_noTD_fsfs.py --src <...>/GLMs/gambling_task/feats \\
                             --dst <...>/QC/design_qc_noTD/_fsf/feats \\
                             --designs glm01_moments_cue_mumford_sug_simple_tedana_acompcor5 ...
"""

import argparse
import re
import sys
from pathlib import Path


def convert(text: str) -> str:
    lines = text.splitlines()

    def get(key):
        for ln in lines:
            m = re.match(rf"set fmri\({re.escape(key)}\)\s+(\S+)", ln.strip())
            if m:
                return m.group(1)
        return None

    evs_orig = int(float(get("evs_orig")))
    ncon_orig = int(float(get("ncon_orig") or 0))
    if int(float(get("nftests_orig") or 0)) or int(float(get("nftests_real") or 0)):
        raise ValueError("F-tests present; this converter does not rewrite them")
    if (get("con_mode") or "orig") != "orig":
        raise ValueError("con_mode is not 'orig'; contrasts were set on real EVs")

    con_orig = {}
    for ln in lines:
        m = re.match(r"set fmri\(con_orig(\d+)\.(\d+)\)\s+(\S+)", ln.strip())
        if m:
            con_orig[(int(m.group(1)), int(m.group(2)))] = m.group(3)

    out, wrote_real = [], False
    for ln in lines:
        s = ln.strip()
        if re.match(r"set fmri\(deriv_yn\d+\)", s):
            out.append(re.sub(r"(set fmri\(deriv_yn\d+\))\s+\S+", r"\1 0", s))
        elif re.match(r"set fmri\(evs_real\)", s):
            out.append(f"set fmri(evs_real) {evs_orig}")
        elif re.match(r"set fmri\(con_real\d+\.\d+\)", s):
            # drop the old block; write the new one where it started
            if not wrote_real:
                for i in range(1, ncon_orig + 1):
                    for j in range(1, evs_orig + 1):
                        out.append(f"set fmri(con_real{i}.{j}) {con_orig.get((i, j), '0')}")
                wrote_real = True
        else:
            out.append(ln)
    return "\n".join(out) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True, help=".../GLMs/gambling_task/feats")
    ap.add_argument("--dst", required=True, help="mirror feats root (separate folder)")
    ap.add_argument("--designs", nargs="+", required=True)
    a = ap.parse_args()

    src, dst = Path(a.src), Path(a.dst)
    if dst.resolve() == src.resolve() or src.resolve() in dst.resolve().parents:
        sys.exit("refusing: --dst must be outside the real feats tree")

    total = 0
    for d in a.designs:
        fsfs = sorted((src / d).glob("*/*/sub-*/run-*/design.fsf"))
        if not fsfs:
            print(f"WARN  no design.fsf under {src / d}")
            continue
        n_err = 0
        for f in fsfs:
            rel = f.relative_to(src)
            target = dst / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            try:
                target.write_text(convert(f.read_text()))
                total += 1
            except Exception as e:
                n_err += 1
                print(f"ERROR {rel}: {e}")
        print(f"{d}: {len(fsfs) - n_err}/{len(fsfs)} fsf converted")
    print(f"\n{total} files written under {dst}")


if __name__ == "__main__":
    main()
