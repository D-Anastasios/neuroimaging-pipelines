#!/bin/bash
# =============================================================================
# step0_copy_bids_nonbold.sh
# Copy anat, fmap, BOLD JSONs, and top-level BIDS files from bids/ to
# bids_mppca_denoised/ so that fMRIPrep has a complete BIDS directory.
#
# The denoised .nii.gz BOLD files are already in bids_mppca_denoised/ from
# the MPPCA pipeline. This script adds everything else.
# anat/ comes from ses-S01, or from another session when ses-S01 has none
# (sub-G22, T1w in ses-S02; added 17/11/2026).
#
# Usage:
#   bash step0_copy_bids_nonbold.sh              # all subjects
#   bash step0_copy_bids_nonbold.sh sub-C01      # single subject
#
# Author: Anastasios Dadiotis
# Date:   30/03/2026
# Project: Tiger
# =============================================================================

set -euo pipefail

# --- Paths -------------------------------------------------------------------
WD="$(dirname "${TIGER_ROOT:?export TIGER_ROOT (see config/paths.example.sh)}")"
STUDY="${WD}/Tiger"
SRC="${STUDY}/data/bids"
DST="${STUDY}/data/bids_mppca_denoised"
SESSION="ses-S01"

# --- Determine subject list ---------------------------------------------------
if [ "$#" -ge 1 ]; then
    SUBJECTS=("$@")
    echo "Running for specified subject(s): ${SUBJECTS[*]}"
else
    SUBJECTS=()
    for d in "${SRC}"/sub-*; do
        [ -d "$d" ] && SUBJECTS+=("$(basename "$d")")
    done
    echo "Running for all ${#SUBJECTS[@]} subjects"
fi

# --- 1. Top-level BIDS files -------------------------------------------------
echo ""
echo "=== Copying top-level BIDS files ==="
for f in dataset_description.json participants.tsv participants.json README .bidsignore; do
    if [ -f "${SRC}/${f}" ]; then
        cp -n "${SRC}/${f}" "${DST}/${f}" 2>/dev/null && echo "  Copied ${f}" || echo "  ${f} already exists, skipping"
    else
        echo "  ${f} not found in source, skipping"
    fi
done

# --- 2. FreeSurfer license ----------------------------------------------------
echo ""
echo "=== Setting up FreeSurfer license ==="
FS_DIR="${DST}/derivatives/freesurfer-7.1.1"
mkdir -p "${FS_DIR}"
if [ -f "${SRC}/derivatives/freesurfer-7.1.1/license.txt" ]; then
    cp -n "${SRC}/derivatives/freesurfer-7.1.1/license.txt" "${FS_DIR}/license.txt" 2>/dev/null \
        && echo "  Copied license.txt" || echo "  license.txt already exists"
else
    echo "  WARNING: license.txt not found at ${SRC}/derivatives/freesurfer-7.1.1/license.txt"
fi

# --- 3. Per-subject copies ----------------------------------------------------
echo ""
echo "=== Copying per-subject data ==="
for sub in "${SUBJECTS[@]}"; do
    echo ""
    echo "--- ${sub} ---"
    SRC_SES="${SRC}/${sub}/${SESSION}"
    DST_SES="${DST}/${sub}/${SESSION}"

    # 3a. anat/
    # Normally in ses-S01. If ses-S01 has none, take the anat/ of another
    # session and keep it under that session's name, because the filenames
    # carry the session label (e.g. sub-G22: T1w acquired in ses-S02).
    # fMRIPrep collects T1w images across sessions, so func in ses-S01 and
    # anat in ses-S02 is a valid layout.
    if [ -d "${SRC_SES}/anat" ]; then
        if [ -d "${DST_SES}/anat" ]; then
            echo "  anat/ already exists, skipping"
        else
            mkdir -p "${DST_SES}"
            cp -r "${SRC_SES}/anat" "${DST_SES}/anat"
            echo "  Copied anat/"
        fi
    else
        other_anat=""
        for d in "${SRC}/${sub}"/ses-*/anat; do
            [ -d "$d" ] && [ "$d" != "${SRC_SES}/anat" ] && { other_anat="$d"; break; }
        done
        if [ -n "${other_anat}" ]; then
            other_ses=$(basename "$(dirname "${other_anat}")")
            if [ -d "${DST}/${sub}/${other_ses}/anat" ]; then
                echo "  ${other_ses}/anat/ already exists, skipping"
            else
                mkdir -p "${DST}/${sub}/${other_ses}"
                cp -r "${other_anat}" "${DST}/${sub}/${other_ses}/anat"
                echo "  No ${SESSION}/anat -- copied ${other_ses}/anat/ instead"
            fi
        else
            echo "  WARNING: no anat/ found in any session of ${sub}"
        fi
    fi

    # 3b. fmap/
    if [ -d "${SRC_SES}/fmap" ]; then
        if [ -d "${DST_SES}/fmap" ]; then
            echo "  fmap/ already exists, skipping"
        else
            mkdir -p "${DST_SES}"
            cp -r "${SRC_SES}/fmap" "${DST_SES}/fmap"
            echo "  Copied fmap/"
        fi
    else
        echo "  WARNING: ${SRC_SES}/fmap not found"
    fi

    # 3c. BOLD JSON sidecars (func/*_bold.json only, no .nii.gz)
    if [ -d "${SRC_SES}/func" ]; then
        mkdir -p "${DST_SES}/func"
        json_count=0
        for json in "${SRC_SES}/func/"*_bold.json; do
            [ -f "$json" ] || continue
            bn=$(basename "$json")
            if [ ! -f "${DST_SES}/func/${bn}" ]; then
                cp "$json" "${DST_SES}/func/${bn}"
                json_count=$((json_count + 1))
            fi
        done
        echo "  Copied ${json_count} new BOLD JSON sidecar(s)"
    else
        echo "  WARNING: ${SRC_SES}/func not found"
    fi
done

echo ""
echo "=== Done ==="
echo "Destination: ${DST}"
