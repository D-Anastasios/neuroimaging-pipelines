#!/usr/bin/env bash
# -------------------------------------------------------------------------
# submit_level2_array.sh -- Slurm array runner for the Tiger higher-level FEAT
# analyses: level 2 (fixed effects per participant; level2.py) and level 3
# (FLAME 1 per contrast; level3.py). One array task = one row of the plan TSV
# (idx status reason name n_inputs fsf gfeat); submitted by `level2.py submit`
# or `level3.py submit`. LEVEL (2 or 3, default 2) only names the markers.
#
#   row status RUN            -> feat <fsf>
#   row status RUN_OVERWRITE  -> delete the existing .gfeat, then feat <fsf>
#   anything else             -> exit 0 at once (SKIP_DONE, SINGLE_RUN, ...)
#
# Markers inside the .gfeat: level<LEVEL>_done.ok on success (feat exit 0 and a
# stats/cope1 for every lower-level cope), level<LEVEL>_failed.txt otherwise.
# Needs: PLAN_TSV (exported by level2.py / level3.py submit), SLURM_ARRAY_TASK_ID.
# -------------------------------------------------------------------------
set -eEo pipefail

: "${PLAN_TSV:?PLAN_TSV not set}"
: "${SLURM_ARRAY_TASK_ID:?not an array job}"
LEVEL="${LEVEL:-2}"

export FSLDIR=/usr/local/fsl
# shellcheck source=/dev/null
source "${FSLDIR}/etc/fslconf/fsl.sh"
command -v feat >/dev/null || { echo "ERROR: no feat on $(hostname)" >&2; exit 3; }

row="$(awk -v ln=$((SLURM_ARRAY_TASK_ID + 1)) 'NR==ln {print; exit}' "$PLAN_TSV")"
[[ -n "$row" ]] || { echo "ERROR: no plan row ${SLURM_ARRAY_TASK_ID}" >&2; exit 2; }
# Fields by position with awk: `read` with IFS=$'\t' merges consecutive tabs
# (tab is IFS whitespace), so an empty reason column would shift every field.
col() { awk -F'\t' -v c="$1" '{print $c}' <<< "$row"; }
status="$(col 2)"; reason="$(col 3)"; subject="$(col 4)"; n_runs="$(col 5)"; fsf="$(col 6)"; gfeat="$(col 7)"

echo "level ${LEVEL} | task ${SLURM_ARRAY_TASK_ID} | ${subject} | ${status} | ${n_runs} runs | host $(hostname) | $(date)"
case "$status" in
  RUN) ;;
  RUN_OVERWRITE) echo "removing ${gfeat}"; rm -rf "$gfeat" ;;
  *) echo "nothing to do (${status} ${reason})"; exit 0 ;;
esac
[[ -f "$fsf" ]] || { echo "ERROR: fsf missing: $fsf" >&2; exit 1; }

set +e
feat "$fsf"
rc=$?
set -e

ncope=$(grep -c "^set fmri(copeinput\." "$fsf")
missing=0
for ((c = 1; c <= ncope; c++)); do
  [[ -f "${gfeat}/cope${c}.feat/stats/cope1.nii.gz" ]] || missing=$((missing + 1))
done

if [[ $rc -eq 0 && $missing -eq 0 ]]; then
  rm -f "${gfeat}/level${LEVEL}_failed.txt"
  date > "${gfeat}/level${LEVEL}_done.ok"
  echo "LEVEL ${LEVEL} DONE: ${gfeat}"
else
  mkdir -p "$gfeat"
  printf 'level %s failed\ndate: %s\nfeat rc: %s\ncopes missing: %s of %s\nfsf: %s\nlogs: %s/logs\n' \
    "$LEVEL" "$(date)" "$rc" "$missing" "$ncope" "$fsf" "$gfeat" > "${gfeat}/level${LEVEL}_failed.txt"
  echo "LEVEL ${LEVEL} FAILED (rc=$rc, missing copes $missing/$ncope): ${gfeat}" >&2
  exit 1
fi
