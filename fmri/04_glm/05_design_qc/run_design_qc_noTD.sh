#!/bin/bash
# =============================================================================
# run_design_qc_noTD.sh
# Design QC with every temporal derivative switched off, written to a separate
# folder so it can be compared with the current QC (derivatives on).
#
#   1. copy each design.fsf with deriv_yn=0 into  QC/design_qc_noTD/_fsf/feats/
#   2. check one rebuilt design (feat_model): one column per EV + confounds,
#      contrasts unchanged
#   3. run design_qc.py --from-fsf on the copies -> QC/design_qc_noTD/
#   4. print median contrast VIF per contrast, derivatives on vs off
#
# Reads the real GLMs/ tree; writes only under QC/design_qc_noTD/.
# Meant for an interactive node (feat_model is run once per run, ~1 s each).
#
# Usage:
#   bash run_design_qc_noTD.sh                 # the 8 glm0X designs
#   bash run_design_qc_noTD.sh glm01_moments_cue_mumford_sug_simple_tedana_acompcor5
#
# Date:    16/11/2026
# Project: Tiger
# =============================================================================

set -euo pipefail

BASE="${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}"
CODE=${BASE}/code/04_glm
PY=${CONDA_ROOT:-$HOME/miniconda3}/envs/crnlenv/bin/python
SRC_FEATS=${BASE}/GLMs/gambling_task/feats
OUT=${BASE}/QC/design_qc_noTD
DST_FEATS=${OUT}/_fsf/feats
PIPELINE=robust_tedana
TASK=SkewedGambling

export FSLDIR=/usr/local/fsl
# shellcheck source=/dev/null
source "${FSLDIR}/etc/fslconf/fsl.sh"
export PATH="${FSLDIR}/share/fsl/bin:${PATH}"

if [ "$#" -gt 0 ]; then
    DESIGNS=("$@")
else
    DESIGNS=()
    for d in "${SRC_FEATS}"/glm0[1-4]_*_simple_tedana_acompcor5; do
        DESIGNS+=("$(basename "$d")")
    done
fi

echo "Designs: ${#DESIGNS[@]}"
printf '  %s\n' "${DESIGNS[@]}"
echo "Output:  ${OUT}"
echo ""

# --- 1. copies with derivatives off ------------------------------------------
"${PY}" "${CODE}/05_design_qc/make_noTD_fsfs.py" \
    --src "${SRC_FEATS}" --dst "${DST_FEATS}" --designs "${DESIGNS[@]}"

# --- 2. check one rebuilt design ---------------------------------------------
echo ""
echo "=== Check: one rebuilt design ==="
first_fsf=$(ls "${DST_FEATS}/${DESIGNS[0]}/${PIPELINE}/${TASK}"/sub-*/run-*/design.fsf | head -1)
tmp=$(mktemp -d)
cp "${first_fsf}" "${tmp}/design.fsf"
conf=$(grep -oP 'set confoundev_files\(1\) "\K[^"]+' "${first_fsf}" || true)
feat_model "${tmp}/design" ${conf:+"$conf"} > /dev/null
"${PY}" - "${tmp}" "${first_fsf}" "${conf}" <<'EOF'
import sys, re, numpy as np
tmp, fsf, conf = sys.argv[1:4]
txt = open(fsf).read()
ev = int(re.search(r"set fmri\(evs_orig\) (\d+)", txt).group(1))
nc = int(re.search(r"set fmri\(ncon_orig\) (\d+)", txt).group(1))
nconf = np.loadtxt(conf, ndmin=2).shape[1] if conf else 0
X = np.loadtxt(f"{tmp}/design.mat", skiprows=5, ndmin=2)
C = np.loadtxt(f"{tmp}/design.con", comments="/", ndmin=2)
orig = np.zeros((nc, ev))
for i, j, v in re.findall(r"set fmri\(con_orig(\d+)\.(\d+)\) (\S+)", txt):
    orig[int(i) - 1, int(j) - 1] = float(v)
ok_cols = X.shape[1] == ev + nconf
ok_con = C.shape == (nc, X.shape[1]) and np.allclose(C[:, :ev], orig) and not C[:, ev:].any()
print(f"  {fsf}")
print(f"  columns {X.shape[1]} (expected {ev} EVs + {nconf} confounds = {ev + nconf}) -> {'OK' if ok_cols else 'MISMATCH'}")
print(f"  contrasts {C.shape[0]} x {C.shape[1]}, weights match con_orig -> {'OK' if ok_con else 'MISMATCH'}")
sys.exit(0 if ok_cols and ok_con else 1)
EOF
rm -rf "${tmp}"

# --- 3. design QC on the copies ----------------------------------------------
for d in "${DESIGNS[@]}"; do
    echo ""
    echo "=== design QC: ${d} (no derivatives) ==="
    "${PY}" "${CODE}/05_design_qc/design_qc.py" \
        --design-root "${DST_FEATS}/${d}/${PIPELINE}/${TASK}" \
        --configs     "${CODE}/00_configs" \
        --out         "${OUT}" \
        --from-fsf \
        2>&1 | tail -4
done

# --- 4. compare with the current QC (derivatives on) --------------------------
echo ""
echo "=== Median contrast VIF: derivatives ON (QC/design_qc) vs OFF (QC/design_qc_noTD) ==="
"${PY}" - "${BASE}/QC/design_qc" "${OUT}" "${PIPELINE}" "${DESIGNS[@]}" <<'EOF'
import sys, glob, os, pandas as pd
on_root, off_root, pipe, designs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
def latest(root, d):
    f = sorted(glob.glob(os.path.join(root, f"{d}__{pipe}", "*", "design_qc.tsv")))
    return pd.read_csv(f[-1], sep="\t") if f else None
for d in designs:
    on, off = latest(on_root, d), latest(off_root, d)
    print(f"\n{d}")
    if on is None or off is None:
        print("  missing TSV (on: %s, off: %s)" % (on is not None, off is not None)); continue
    cols = [c for c in on.columns if c.startswith("cvif::") and c in off.columns]
    t = pd.DataFrame({"TD on": on[cols].median(), "TD off": off[cols].median(),
                      "max on": on[cols].max(), "max off": off[cols].max()})
    t.index = [c.replace("cvif::", "") for c in t.index]
    print(t.round(1).to_string())
    for name, df in (("on", on), ("off", off)):
        n_rd = df["fails"].fillna("").str.contains("rank_deficient").sum()
        print(f"  TD {name:3s}: runs {len(df)}, errors {(~df['ok'].astype(bool)).sum()}, "
              f"rank-deficient {n_rd}, any cVIF>=10: {(df[cols] >= 10).any(axis=1).sum()}")
EOF
