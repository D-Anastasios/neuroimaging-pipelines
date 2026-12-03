#!/usr/bin/env python
"""
design_qc.py -- build, inspect and flag problems in FSL FEAT design matrices.

Author  : Anastasios Dadiotis
Project : Tiger -- multi-echo fMRI, SkewedGambling task
Created : 2026-09-16

WHAT IT IS FOR
--------------
Every first-level GLM in this project is defined by a design.fsf, which FSL turns
into a design matrix (design.mat) and a set of contrasts (design.con). Most ways a
GLM can be wrong are visible in those two files alone, before a single voxel is
read: a missing regressor, a condition with no events, an EV that duplicates
another, a confound set that never got attached, a contrast that cannot be
estimated, or a nuisance regressor that is quietly competing with the task.

This script reads those files for every subject and run, computes a fixed set of
diagnostics, and writes an HTML report per run plus one report for the whole
design. It touches no image data apart from reading the number of volumes, so it
runs over a whole study in seconds.

It REPORTS. It does not gate, delete or modify anything.

WHY RUN IT BEFORE FEAT
----------------------
design.mat normally appears only once FEAT has started, but `feat_model` will
build it from a design.fsf on its own in under a second. So this script can be
pointed at the .fsf files the moment they are generated and will tell you whether
the designs are sound before any job is submitted. Use --from-fsf for that.

WHAT IT CHECKS
--------------
Structure
    number of EVs against what the model and confound set should produce
    number of rows against the volume count of the input BOLD
    all-zero columns (a condition with no events for that participant)
    duplicate columns, non-finite values

Estimability
    rank deficiency: whether any column is an exact combination of the others,
        which leaves individual betas undefined. FSL does not error on this; it
        returns one of infinitely many solutions, silently.
    condition number: near-deficiency, where the inverse is numerically unstable
    per-contrast estimability: a contrast c is estimable only if it lies in the
        row space of X. Some contrasts survive rank deficiency, others do not.

Collinearity
    full correlation matrix, rendered as a heatmap
    VIF per EV
    R-squared of each regressor of interest on each nuisance block: the quantity
        that actually predicts whether a nuisance set is eating your effect
    efficiency per contrast, 1 / (c' (X'X)^-1 c)

Task-correlated motion
    correlation between each regressor of interest and each motion parameter.
    This is the failure mode that biases group differences, so it is reported
    per subject and summarised across the group.

Single-trial designs
    Designs whose model marks an EV `per_trial: true` get their own treatment,
    because generic VIF is uninformative when neighbouring trials necessarily
    overlap through the HRF. Reported instead:
        distribution of diag((X'X)^-1) across trials, the actual variance of each
            trial estimate, which is what limits decoding
        VIF alongside it, noting VIF_i = diag_i * SS_i exactly
        per-trial variance against the preceding ISI, which is what distinguishes
            "this design is fine" from "the tight trials are unusable"
        ISI distribution, read from the EV files
    See Mumford et al. (2011) NeuroImage on LS-A vs LS-S, and Abdulrahman &
    Henson (2016) NeuroImage on why the choice depends on the ratio of
    trial-to-trial variability to scan noise rather than on ISI alone.

ROLE ASSIGNMENT
---------------
No extra configuration file. A design directory is named <model>_<confound_set>,
so the script splits the name and reads:
    00_configs/glm_models.yml     -> the task EVs, and which are `per_trial`
    00_configs/confound_sets.yml  -> the confound column names
Default roles depend on the model. If it has any `per_trial` EVs, those are the
regressors of "interest" and the remaining task EVs are "task_nuisance". If it has
none -- an ordinary design -- then EVERY task EV is a regressor of interest.
Confound columns are grouped by prefix (motion / acompcor / tedana / other).
Override with --interest / --nuisance, which take regex patterns.

If the YAMLs cannot be matched (unnamed confound EVs, an unknown design), the
script falls back to structure: columns carrying non-zero weight in any contrast
are treated as task, the rest as nuisance.

USAGE
-----
    # one subject, from already-run FEAT directories
    python design_qc.py --design-root <...>/feats/<design>/<preproc>/<task> \\
                        --subjects sub-C01

    # everything it can find
    python design_qc.py --design-root <...>/feats/<design>/<preproc>/<task>

    # before submitting, straight from the .fsf files
    python design_qc.py --design-root <...> --from-fsf

    # loosen a threshold
    python design_qc.py --design-root <...> --vif-fail 15

OUTPUT
------
    <out>/<design>_<confound_set>/<YYYYMMDD-HHMM>/
        group_report.html      one page: every run, worst flags first
        design_qc.tsv          every metric, one row per subject/run/contrast
        sub-XX_run-YY.html     per-run page with the heatmap
    <out>/<design>_<confound_set>/latest.html -> symlink to the newest group page

Per-run pages embed their figures as base64 and carry the correlation matrix
itself, so each page is self-contained and needs no network to open; the group
page links to them relatively, so copy the whole timestamped folder when moving
reports off the cluster. The correlation heatmap is drawn in the browser: hover
a square to name the two regressors and their r, click it to pin that pair
under the plot. --static-heatmap brings back the old PNG alongside it.

Every EV's VIF is reported individually as vif::<name>, beside the per-contrast
eff::<contrast> and cvif::<contrast> entries, in both the per-run metrics table
and design_qc.tsv. Single-trial designs are the exception: their trial columns
are summarised as vif_trials_median / vif_trials_max instead, since a few
hundred extra TSV columns would make the group table unreadable.
"""

from __future__ import annotations

import argparse
import base64
import io
import json
import os
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import yaml
except ImportError:
    yaml = None


# ---------------------------------------------------------------------------
# thresholds. opinionated defaults, all overridable from the command line.
# ---------------------------------------------------------------------------
DEFAULTS = dict(
    vif_warn=5.0,
    vif_fail=10.0,
    cvif_warn=5.0,
    cvif_fail=10.0,
    corr_warn=0.60,
    corr_fail=0.80,
    r2_nuisance_warn=0.20,
    r2_nuisance_fail=0.40,
    task_motion_warn=0.30,
    task_motion_fail=0.50,
    adjacent_trial_warn=0.40,
    adjacent_trial_fail=0.60,
    cond_warn=100.0,
    cond_fail=1000.0,
    eff_z_warn=2.0,
    eff_z_fail=3.0,
)

SEVERITY_ORDER = {"OK": 0, "INFO": 1, "WARN": 2, "FAIL": 3}


@dataclass
class Finding:
    """One diagnostic result. `value` is kept numeric where possible so the TSV
    stays analysable rather than being a wall of prose."""
    severity: str          # OK | INFO | WARN | FAIL
    code: str              # short machine-readable tag
    message: str           # human sentence
    value: float | None = None


@dataclass
class RunQC:
    subject: str
    run: str
    design: str
    ok: bool = True
    error: str = ""
    X: np.ndarray | None = None
    con: np.ndarray | None = None
    con_names: list = field(default_factory=list)
    col_names: list = field(default_factory=list)
    roles: dict = field(default_factory=dict)     # role -> [column indices]
    findings: list = field(default_factory=list)
    metrics: dict = field(default_factory=dict)
    trial_table: pd.DataFrame | None = None
    figures: dict = field(default_factory=dict)   # name -> base64 png
    interactive: dict = field(default_factory=dict)  # name -> self-contained html

    @property
    def worst(self) -> str:
        # A run we could not even read is a failure, not a pass. Without this the
        # summary counts unreadable designs as clean, which is the worst possible
        # way to be wrong.
        if not self.ok:
            return "FAIL"
        if not self.findings:
            return "OK"
        return max((f.severity for f in self.findings), key=lambda s: SEVERITY_ORDER[s])


# ---------------------------------------------------------------------------
# FSL file readers
# ---------------------------------------------------------------------------
def read_design_mat(path: Path) -> np.ndarray:
    """FSL design.mat -> (T x P) float array."""
    lines = Path(path).read_text().splitlines()
    i = next(k for k, l in enumerate(lines) if l.strip() == "/Matrix")
    rows = [l.split() for l in lines[i + 1:] if l.strip()]
    return np.array(rows, dtype=float)


def read_design_con(path: Path):
    """FSL design.con -> (names, (Ncon x P) array). Missing file -> ([], None)."""
    p = Path(path)
    if not p.exists():
        return [], None
    lines = p.read_text().splitlines()
    names = {}
    for l in lines:
        m = re.match(r"/ContrastName(\d+)\s+(.*)", l.strip())
        if m:
            names[int(m.group(1))] = m.group(2).strip()
    try:
        i = next(k for k, l in enumerate(lines) if l.strip() == "/Matrix")
    except StopIteration:
        return [], None
    rows = [l.split() for l in lines[i + 1:] if l.strip()]
    con = np.array(rows, dtype=float)
    return [names.get(k + 1, f"con{k + 1}") for k in range(con.shape[0])], con


def read_fsf(path: Path) -> dict:
    """Pull the fields we care about out of a design.fsf."""
    out = {"evtitles": {}, "feat_files": [], "npts": None, "tr": None,
           "paradigm_hp": None, "confoundevs": None, "confound_file": None,
           "n_deriv": 0, "deriv": {}}
    p = Path(path)
    if not p.exists():
        return out
    for line in p.read_text().splitlines():
        s = line.strip()
        m = re.match(r'set fmri\(evtitle(\d+)\)\s+"(.*)"', s)
        if m:
            out["evtitles"][int(m.group(1))] = m.group(2)
            continue
        m = re.match(r"set fmri\(deriv_yn(\d+)\)\s+(\S+)", s)
        if m:
            # FEAT adds one extra column per EV whose temporal derivative is on.
            # Forgetting these makes every design look like it has too many EVs.
            # The flag is kept per EV as well as summed, because it is what says
            # WHICH column each evtitle belongs to (see process_run).
            try:
                v = int(float(m.group(2)))
            except ValueError:
                continue
            out["deriv"][int(m.group(1))] = v
            out["n_deriv"] += v
            continue
        m = re.match(r'set feat_files\((\d+)\)\s+"(.*)"', s)
        if m:
            out["feat_files"].append(m.group(2))
            continue
        # The confound matrix is a separate file that feat_model only appends if
        # it is handed over on the command line. Without it a --from-fsf rebuild
        # yields the task EVs alone, and every confound-related check goes blind.
        m = re.match(r'set confoundev_files\((\d+)\)\s+"(.*)"', s)
        if m:
            out["confound_file"] = m.group(2)
            continue
        for key, pat in (("npts", r"set fmri\(npts\)\s+(\S+)"),
                         ("tr", r"set fmri\(tr\)\s+(\S+)"),
                         ("paradigm_hp", r"set fmri\(paradigm_hp\)\s+(\S+)"),
                         ("confoundevs", r"set fmri\(confoundevs\)\s+(\S+)")):
            m = re.match(pat, s)
            if m:
                try:
                    out[key] = float(m.group(1))
                except ValueError:
                    out[key] = m.group(1)
    return out


def build_design_from_fsf(fsf: Path, workdir: Path,
                          confound_file: str | None = None) -> tuple[Path, Path]:
    """Run feat_model on a copy of the fsf so design.mat/con exist without FEAT.

    feat_model writes <root>.mat and <root>.con next to the fsf, so we copy into a
    scratch directory to avoid touching the real analysis tree.

    confound_file is feat_model's optional second argument. FEAT itself appends
    those columns when it runs, so passing it here is what makes a --from-fsf
    design match the one FEAT would build. Left out, the rebuild has only the
    task EVs and every confound check silently sees an empty nuisance block.
    """
    root = workdir / "design"
    root.with_suffix(".fsf").write_text(Path(fsf).read_text())
    cmd = ["feat_model", str(root)]
    if confound_file and Path(confound_file).exists():
        cmd.append(str(confound_file))
    try:
        subprocess.run(cmd, check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    except FileNotFoundError:
        raise RuntimeError("feat_model not on PATH -- source your FSL setup")
    except subprocess.CalledProcessError as e:
        raise RuntimeError(f"feat_model failed: {e.stderr.decode()[:300]}")
    return root.with_suffix(".mat"), root.with_suffix(".con")


def bold_volume_count(path: str) -> int | None:
    """dim4 of a NIfTI via fslval. Returns None if the file or fslval is absent."""
    if not path or not os.path.exists(path):
        return None
    try:
        out = subprocess.run(["fslval", path, "dim4"], capture_output=True,
                             text=True, timeout=60)
        return int(out.stdout.strip())
    except Exception:
        return None


# ---------------------------------------------------------------------------
# role assignment: model name + confound set name -> column groups
# ---------------------------------------------------------------------------
MOTION_PAT = re.compile(r"^(trans|rot)_", re.I)
ACOMPCOR_PAT = re.compile(r"a_comp_cor|acompcor", re.I)
TEDANA_PAT = re.compile(r"ica|tedana|rejected", re.I)


def split_design_name(design_dir_name: str, models: dict, confsets: dict):
    """A design directory is <model>_<confound_set>. Both names can contain
    underscores, so match against the known keys rather than splitting blindly."""
    for m in sorted(models, key=len, reverse=True):
        if design_dir_name.startswith(m + "_"):
            rest = design_dir_name[len(m) + 1:]
            if rest in confsets or not confsets:
                return m, rest
            for c in sorted(confsets, key=len, reverse=True):
                if rest == c:
                    return m, c
            return m, rest
    return design_dir_name, ""


def load_yaml(path: Path) -> dict:
    if yaml is None or not Path(path).exists():
        return {}
    try:
        return yaml.safe_load(Path(path).read_text()) or {}
    except Exception:
        return {}



def label_columns(col_names, model_spec, confound_cols, n_deriv, n_ev=None):
    """Give names to the columns FEAT leaves unnamed.

    FEAT's column order is deterministic: the task EVs and their temporal
    derivatives first (an EV immediately followed by its derivative when that
    derivative is switched on), then the "additional confound EVs" appended in
    the order they appear in the confound file, then the intercept. None of the
    derivative or confound columns get an evtitle, so without this everything
    downstream reports "col8 vs col16" instead of "trans_x vs rot_z".

    n_ev is how many EVs the design ACTUALLY has, counted from the fsf. It is not
    the same as the number of EVs in the model YAML: a per_trial EV is one entry
    there and fifty-one columns here. Taking the YAML count would put the end of
    the head block in the middle of the task regressors, so the confound names
    would be pinned onto task columns and the rest would come out as "col67".

    Returns (names, derivative_column_indices).
    """
    names = list(col_names)
    p = len(names)
    evs = (model_spec or {}).get("evs", []) or []
    n_task = int(n_ev) if n_ev else len(evs)
    if n_task == 0:
        return names, []

    n_head = n_task + int(n_deriv or 0)
    deriv_idx = []

    # Head block: walk it, naming each unnamed column after the last named one.
    last = None
    for j in range(min(n_head, p)):
        if names[j]:
            last = names[j]
        elif last:
            names[j] = f"{last}_TD"          # temporal derivative
            deriv_idx.append(j)

    # Confound block: positional match against the YAML include list.
    for k, cname in enumerate(confound_cols or []):
        j = n_head + k
        if j < p and not names[j]:
            names[j] = cname

    for j in range(p):
        if not names[j]:
            names[j] = "intercept" if j == p - 1 else f"col{j}"
    return names, deriv_idx


def assign_roles(X, con, col_names, model_spec, confound_cols,
                 interest_pat=None, nuisance_pat=None) -> dict:
    """Return {role: [column indices]}.

    Preference order:
      1. explicit --interest / --nuisance patterns
      2. EV titles from the fsf matched against the model + confound YAMLs
      3. structure: columns used by any contrast are task, the rest nuisance

    The third path exists because FEAT appends "additional confound EVs" to
    design.mat WITHOUT naming them, so a design can have 17 unnamed columns and
    no evtitle for any of them.
    """
    p = X.shape[1]
    roles = {k: [] for k in ("interest", "task_nuisance", "motion", "acompcor",
                             "tedana", "confound_other", "unknown")}

    per_trial_names, other_task_names = set(), set()
    evs = (model_spec or {}).get("evs", []) or []
    any_per_trial = any(ev.get("per_trial") for ev in evs)
    for ev in evs:
        name = ev.get("name", "")
        if ev.get("per_trial"):
            per_trial_names.add(name)
        elif any_per_trial:
            # single-trial design: the trial EVs are what we care about, the
            # rest of the task model is there to soak up variance
            other_task_names.add(name)
        else:
            # ordinary design: every task EV is a regressor of interest
            per_trial_names.add(name)

    named = [(j, col_names[j] if j < len(col_names) else "") for j in range(p)]

    for j, name in named:
        if interest_pat and re.search(interest_pat, name):
            roles["interest"].append(j); continue
        if nuisance_pat and re.search(nuisance_pat, name):
            roles["confound_other"].append(j); continue
        if not name:
            roles["unknown"].append(j); continue
        base = re.sub(r"_trial\d+$", "", name)
        if MOTION_PAT.search(name):
            roles["motion"].append(j)
        elif ACOMPCOR_PAT.search(name):
            roles["acompcor"].append(j)
        elif TEDANA_PAT.search(name):
            roles["tedana"].append(j)
        elif base in per_trial_names or name in per_trial_names:
            roles["interest"].append(j)
        elif base in other_task_names or name in other_task_names:
            roles["task_nuisance"].append(j)
        elif name in (confound_cols or []):
            roles["confound_other"].append(j)
        else:
            roles["unknown"].append(j)

    # Structural fallback for whatever stayed unknown: a column carrying weight
    # in some contrast is something you care about, so it goes to "interest".
    # Putting it in task_nuisance instead would leave "interest" empty and
    # silently disable every check that compares task against nuisance.
    if roles["unknown"] and con is not None and con.size:
        used = set(np.flatnonzero(np.any(np.abs(con[:, :p]) > 0, axis=0)).tolist())
        still = roles["unknown"]
        roles["unknown"] = []
        for j in still:
            (roles["interest"] if j in used else roles["confound_other"]).append(j)

    # A temporal derivative is never a regressor of interest: it models timing
    # slack for its parent EV, and its beta is not something anyone reports.
    for j in range(p):
        if j < len(col_names) and str(col_names[j]).endswith("_TD"):
            for r in roles:
                if j in roles[r] and r != "task_nuisance":
                    roles[r].remove(j)
            if j not in roles["task_nuisance"]:
                roles["task_nuisance"].append(j)
    roles["task_nuisance"].sort()

    # Trial regressors are recognisable from their names alone (..._trial001),
    # so single-trial designs are detected even with no YAML available.
    trial_like = [j for j in range(p)
                  if j < len(col_names) and re.search(r"_trial\d+$", col_names[j] or "")]
    if len(trial_like) > 20:
        for j in trial_like:
            for r in roles:
                if j in roles[r] and r != "interest":
                    roles[r].remove(j)
            if j not in roles["interest"]:
                roles["interest"].append(j)
        roles["interest"].sort()
    return roles


NUISANCE_ROLES = ("motion", "acompcor", "tedana", "confound_other")


# ---------------------------------------------------------------------------
# metrics
# ---------------------------------------------------------------------------
def centred(X):
    Z = X - X.mean(0)
    n = np.linalg.norm(Z, axis=0)
    const = n < 1e-12
    n[const] = 1.0
    return Z / n, const


def corr_matrix(X):
    Z, const = centred(X)
    R = Z.T @ Z
    R[const, :] = 0.0
    R[:, const] = 0.0
    np.fill_diagonal(R, 1.0)
    return R


def vif_all(X):
    """VIF per column. Uses the (X'X)^-1 identity rather than p separate
    regressions: VIF_i = [(X'X)^-1]_ii * SS_i, with SS_i the centred sum of
    squares. Constant columns get NaN."""
    Xc = X - X.mean(0)
    ss = (Xc ** 2).sum(0)
    XtX = X.T @ X
    try:
        inv = np.linalg.pinv(XtX)
    except np.linalg.LinAlgError:
        return np.full(X.shape[1], np.nan)
    d = np.diag(inv)
    out = d * ss
    out[ss < 1e-12] = np.nan
    return out


def r2_on_block(X, targets, block):
    """R^2 of each target column regressed on the block (plus an intercept)."""
    if not block:
        return {j: 0.0 for j in targets}
    Z = np.column_stack([X[:, j] for j in block] + [np.ones(X.shape[0])])
    P = Z @ np.linalg.pinv(Z)
    out = {}
    for j in targets:
        y = X[:, j] - X[:, j].mean()
        fit = P @ X[:, j]
        fit = fit - fit.mean()
        ss = float(y @ y)
        out[j] = float(fit @ fit) / ss if ss > 1e-12 else 0.0
    return out


def contrast_efficiency(X, c):
    """1 / (c' (X'X)^-1 c). Larger is better."""
    v = float(c @ np.linalg.pinv(X.T @ X) @ c)
    return (1.0 / v) if v > 0 else np.nan


def contrast_vifs(X, con, names):
    """VIF for each contrast, after Mumford.

    The ordinary VIF is a per-column quantity, so it says nothing about a
    contrast that spans several columns. This extends it to c'beta by comparing
    the variance of the contrast estimate under this design to its variance
    under an otherwise identical design whose regressors are uncorrelated:

        VIF(c) = c (X'X)^-1 c'  /  c (X'X o I)^-1 c'

    where o is the elementwise product, so the second term keeps each
    regressor's own scale but zeroes every between-regressor correlation. That
    is the "ideal" reference, reached without orthogonalising anything -- manual
    orthogonalisation would move variance between regressors and destroy the
    quantity being measured.

    For an identity contrast this reduces exactly to the textbook VIF, so it
    agrees with vif_all() on the one-EV contrasts this pipeline usually emits;
    the point of it is composite contrasts such as A - B, whose VIF is not a
    function of the VIFs of A and B.

    Columns are centred and scaled so that X'X is the correlation matrix, which
    also stabilises the inversion. Constant columns are dropped: they carry no
    contrast weight and would make the matrix singular.

    IMPORTANT: this is only valid where each regressor is a single condition, or
    a parametric modulator with more than two levels. A modulator coded as
    A - B must be split into separate A and B regressors first, or the VIF is
    wrong rather than merely imprecise.

    Adapted from https://github.com/jmumford/vif_contrasts (Jeanette Mumford).
    Upstream takes contrasts as strings and parses them with nilearn's
    expression_to_contrast_vector; we already hold numeric contrast vectors from
    design.con, so we use those directly and keep the file dependency-free.

    Returns {name: vif}, NaN where the contrast cannot be evaluated.
    """
    out = {}
    if con is None or not con.size or not names:
        return out

    p = X.shape[1]
    Xc = X - X.mean(0)
    sd = Xc.std(0, ddof=1)
    keep = sd > 1e-12
    if keep.sum() < 1:
        return {nm: np.nan for nm in names}

    n = X.shape[0]
    Z = Xc[:, keep] / (np.sqrt(n - 1) * sd[keep])
    ZtZ = Z.T @ Z
    inv_true = np.linalg.pinv(ZtZ)
    inv_ideal = np.linalg.pinv(ZtZ * np.eye(ZtZ.shape[0]))

    for k, nm in enumerate(names):
        if k >= con.shape[0]:
            break
        c_full = con[k, :p]
        # A weight on a dropped (constant) column cannot be represented in the
        # reduced system. Report nothing rather than a quietly wrong number.
        if np.any(np.abs(c_full[~keep]) > 1e-12):
            out[nm] = np.nan
            continue
        c = c_full[keep]
        if np.all(np.abs(c) < 1e-12):
            out[nm] = np.nan
            continue
        num = float(c @ inv_true @ c)
        den = float(c @ inv_ideal @ c)
        out[nm] = (num / den) if den > 0 else np.nan
    return out


def is_estimable(X, c, rtol=1e-6):
    """A contrast is estimable iff it lies in the row space of X.

    Done through the SVD rather than pinv(X'X)X'X: squaring the design doubles
    the condition number, so the pinv route mislabels contrasts as inestimable in
    merely ill-conditioned designs. The singular-value cutoff is relative, which
    also keeps this stable against the limited precision of a text design.mat.

    Columns are scaled to unit norm first (and the contrast rescaled to match:
    c is in row(X) iff D^-1 c is in row(X D^-1)). Estimability does not depend
    on column scale, but a relative cutoff on the raw design does: a modulator
    in squared units (variance ~ 1e3) next to unit-scale regressors pushes the
    small singular values under the cutoff and every contrast reads as
    inestimable in a full-rank design.
    """
    X = np.asarray(X, dtype=float)
    c = np.asarray(c, dtype=float)
    norms = np.linalg.norm(X, axis=0)
    zero = norms == 0
    if np.any(np.abs(c[zero]) > 0):
        return False                       # weight on an all-zero column
    X = X[:, ~zero] / norms[~zero]
    c = c[~zero] / norms[~zero]
    _, s, Vt = np.linalg.svd(X, full_matrices=False)
    if s.size == 0 or s[0] <= 0:
        return False
    Vr = Vt[s > s[0] * rtol]               # basis for the row space
    resid = c - Vr.T @ (Vr @ c)
    nc = float(np.linalg.norm(c))
    return float(np.linalg.norm(resid)) <= 1e-6 * max(nc, 1.0)


def scaled_condition_number(X):
    Z, const = centred(X)
    keep = ~const
    if keep.sum() < 2:
        return np.nan
    return float(np.linalg.cond(Z[:, keep]))


# ---------------------------------------------------------------------------
# single-trial diagnostics
# ---------------------------------------------------------------------------
def read_ev_onsets(ev_dir: Path, pattern: str = "EV*.tsv"):
    """Read FSL 3-column EV files (onset, duration, value) and return a frame of
    onsets, one row per file, sorted in time. Used for the ISI distribution."""
    rows = []
    for f in sorted(Path(ev_dir).glob(pattern)):
        try:
            arr = np.loadtxt(f, ndmin=2)
        except Exception:
            continue
        if arr.size == 0:
            continue
        for r in np.atleast_2d(arr):
            rows.append(dict(file=f.name, onset=float(r[0]),
                             duration=float(r[1]) if len(r) > 1 else np.nan,
                             value=float(r[2]) if len(r) > 2 else np.nan))
    if not rows:
        return pd.DataFrame(columns=["file", "onset", "duration", "value"])
    return pd.DataFrame(rows).sort_values("onset").reset_index(drop=True)


def trial_diagnostics(X, trial_cols, onsets=None):
    """Per-trial estimate variance and its relation to spacing.

    diag((X'X)^-1) is the multiplier on noise variance for each trial's beta and
    is the quantity that limits single-trial decoding. VIF is reported beside it
    because VIF_i = diag_i * SS_i exactly -- VIF divides out how much the
    regressor itself varies, which for equal-amplitude trial regressors is nearly
    constant, so the two mostly agree here and differ when a trial is clipped by
    the end of the run.
    """
    if not trial_cols:
        return None
    inv = np.linalg.pinv(X.T @ X)
    d = np.diag(inv)[trial_cols]
    Xc = X - X.mean(0)
    ss = (Xc ** 2).sum(0)[trial_cols]
    with np.errstate(invalid="ignore", divide="ignore"):
        vif = d * ss
    tab = pd.DataFrame(dict(col=trial_cols, var_beta=d, ss=ss, vif=vif))
    tab["var_ratio_to_median"] = tab.var_beta / np.nanmedian(tab.var_beta)

    if onsets is not None and len(onsets) == len(trial_cols):
        o = np.asarray(onsets, float)
        tab["onset"] = o
        prev = np.full(len(o), np.nan)
        prev[1:] = np.diff(o)
        nxt = np.full(len(o), np.nan)
        nxt[:-1] = np.diff(o)
        tab["isi_before"] = prev
        tab["isi_after"] = nxt
    return tab


def adjacent_trial_corr(X, trial_cols):
    """|r| between temporally neighbouring trial regressors. Assumes trial_cols
    is already in time order, which holds for EV01..EVnn naming."""
    if len(trial_cols) < 2:
        return np.array([])
    Z, _ = centred(X[:, trial_cols])
    return np.abs(np.einsum("ij,ij->j", Z[:, :-1], Z[:, 1:]))


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------
def fig_to_b64(fig, dpi=110):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def heatmap_figure(R, col_names, roles, title):
    """Correlation heatmap with role boundaries marked. Labels are dropped when
    there are too many columns to read, which is the normal case for single-trial
    designs -- the block structure is the readable part there."""
    p = R.shape[0]
    fig, ax = plt.subplots(figsize=(min(14, 3 + p * 0.16), min(12, 2.6 + p * 0.16)))
    im = ax.imshow(R, cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest")
    fig.colorbar(im, ax=ax, shrink=.8, label="r")

    order_roles = ["interest", "task_nuisance", "motion", "acompcor", "tedana",
                   "confound_other", "unknown"]
    edges, pos = [], 0
    for role in order_roles:
        n = len(roles.get(role, []))
        if n:
            pos += n
            edges.append((pos, role))
    for e, _ in edges[:-1]:
        ax.axhline(e - .5, color="k", lw=1.1)
        ax.axvline(e - .5, color="k", lw=1.1)

    if p <= 45:
        ax.set_xticks(range(p))
        ax.set_yticks(range(p))
        ax.set_xticklabels(col_names, rotation=90, fontsize=7)
        ax.set_yticklabels(col_names, fontsize=7)
    else:
        ax.set_xticks([]); ax.set_yticks([])
        prev = 0
        for e, role in edges:
            ax.text((prev + e) / 2 - .5, -1.5, role, ha="center", va="bottom",
                    fontsize=8, rotation=0)
            prev = e
    ax.set_title(title, fontsize=11)
    return fig


def heatmap_html(R, col_names, roles, title, elem_id="hm1"):
    """The same correlation heatmap, as a clickable canvas instead of a PNG.

    A picture of a correlation matrix tells you that a square is dark without
    telling you which two regressors made it dark, which is exactly the thing
    you want to know. Here the values travel with the page and the drawing is
    done in the browser: hovering a square names the pair, clicking one pins it
    under the plot.

    The matrix is carried as base64 int16 (r x 10000), two bytes per cell, so
    the 300 x 300 matrix of a single-trial design costs ~240 kB rather than the
    ~1 MB the same numbers would cost written out as JSON text. Nothing is
    fetched at view time, so the page still works offline and survives being
    copied off the cluster.
    """
    p = int(R.shape[0])
    order_roles = ["interest", "task_nuisance", "motion", "acompcor", "tedana",
                   "confound_other", "unknown"]
    bands, per_col, pos = [], [], 0
    for role in order_roles:
        n = len(roles.get(role, []))
        if n:
            bands.append([pos, pos + n, role])
            per_col += [role] * n
            pos += n
    per_col += ["?"] * max(0, p - len(per_col))

    A = np.clip(np.nan_to_num(np.asarray(R, float), nan=0.0,
                              posinf=1.0, neginf=-1.0), -1.0, 1.0)
    names = [str(c) for c in list(col_names)[:p]]
    names += [f"col{j}" for j in range(len(names), p)]
    payload = dict(
        n=p, names=names, roles=per_col[:p], bands=bands,
        r=base64.b64encode(np.round(A * 10000).astype("<i2").tobytes()).decode("ascii"))
    # "<" cannot appear inside a <script> block without ending it early.
    data = json.dumps(payload).replace("<", "\\u003c")
    return (f"<div class='hmwrap' id='{elem_id}'>"
            f"<div class='hmtitle'>{esc(title)}</div>"
            f"<div class='hmscroll'><canvas></canvas></div>"
            f"<div class='hmread'></div><div class='hmtip'></div>"
            f"<script type='application/json' id='{elem_id}-data'>{data}</script>"
            f"<script>hmInit('{elem_id}');</script></div>")


def trial_figure(tab, warn, fail):
    """Per-trial variance: distribution, and against the preceding ISI."""
    has_isi = "isi_before" in tab.columns and tab.isi_before.notna().any()
    fig, axes = plt.subplots(1, 3 if has_isi else 2,
                             figsize=(14 if has_isi else 9.5, 3.6))
    axes = np.atleast_1d(axes)

    ax = axes[0]
    ax.plot(tab.var_beta.values, "o-", ms=3, lw=.8, color="tab:blue")
    ax.axhline(np.nanmedian(tab.var_beta), color="k", ls="--", lw=1,
               label="median")
    ax.set_xlabel("trial (time order)")
    ax.set_ylabel("var(beta) = diag((X'X)$^{-1}$)")
    ax.set_title("Variance of each trial estimate")
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.hist(tab.var_ratio_to_median.dropna(), bins=25, color="tab:blue", alpha=.85)
    ax.axvline(1, color="k", lw=1)
    ax.axvline(warn, color="orange", ls="--", lw=1.2, label=f"{warn}x")
    ax.axvline(fail, color="crimson", ls="--", lw=1.2, label=f"{fail}x")
    ax.set_xlabel("variance / median")
    ax.set_ylabel("trials")
    ax.set_title("How uneven are the trials?")
    ax.legend(fontsize=8)

    if has_isi:
        ax = axes[2]
        ax.scatter(tab.isi_before, tab.var_beta, s=22, alpha=.75, color="tab:purple")
        ax.set_xlabel("ISI before this trial (s)")
        ax.set_ylabel("var(beta)")
        ax.set_title("Is it the tight trials that suffer?")
    plt.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# the checks
# ---------------------------------------------------------------------------
def run_checks(q: RunQC, thr: dict, expected_waves=None, bold_npts=None):
    add = q.findings.append
    X = q.X
    T, p = X.shape
    q.metrics.update(T=T, P=p)

    # --- structure ---------------------------------------------------------
    if bold_npts is not None:
        q.metrics["bold_npts"] = bold_npts
        if bold_npts != T:
            add(Finding("FAIL", "npts_mismatch",
                        f"design has {T} rows but the BOLD has {bold_npts} volumes",
                        float(T - bold_npts)))
    if expected_waves is not None:
        q.metrics["expected_P"] = expected_waves
        if p < expected_waves:
            add(Finding("FAIL", "missing_evs",
                        f"{p} EVs but this model + confound set should give at "
                        f"least {expected_waves}: columns are missing",
                        float(p - expected_waves)))
        elif p > expected_waves:
            add(Finding("INFO", "extra_evs",
                        f"{p} EVs, {p - expected_waves} more than the model and "
                        "confound set alone account for (intercept, basis "
                        "functions or outlier regressors)",
                        float(p - expected_waves)))

    if not np.all(np.isfinite(X)):
        add(Finding("FAIL", "nonfinite", "design matrix contains NaN or Inf"))

    Xc = X - X.mean(0)
    ss = (Xc ** 2).sum(0)
    flat = np.flatnonzero(ss < 1e-12)
    # A column with no variance is either an all-zero EV (a condition with no
    # events -- a real fault) or a constant non-zero column, which is the model
    # intercept and is expected. FEAT leaves the intercept unnamed, so we must
    # tell them apart by their values, not by their titles.
    truly_empty = [j for j in flat if np.all(np.abs(X[:, j]) < 1e-12)]
    constants = [j for j in flat if j not in truly_empty]
    if truly_empty:
        nms = [q.col_names[j] or f"col{j}" for j in truly_empty]
        add(Finding("FAIL", "empty_ev",
                    f"{len(nms)} all-zero column(s) -- no events for this "
                    f"participant?: {', '.join(nms[:6])}", float(len(nms))))
    if len(constants) > 1:
        add(Finding("WARN", "multiple_constants",
                    f"{len(constants)} constant columns; only one intercept is "
                    "expected", float(len(constants))))

    Z, const = centred(X)
    R = Z.T @ Z
    np.fill_diagonal(R, 0.0)
    R[const, :] = 0; R[:, const] = 0
    # Motion parameters are routinely collinear with one another, and so are
    # their derivatives; nobody interprets a motion beta, so that is expected
    # rather than a fault. Only correlations that TOUCH a regressor of interest
    # are graded; the rest are reported for information.
    interest_set = set(q.roles.get("interest", []))
    iu = np.triu_indices(p, 1)
    if iu[0].size:
        absR = np.abs(R[iu])
        max_r = float(np.nanmax(absR))
        q.metrics["max_abs_r"] = max_r
        i, j = iu[0][np.nanargmax(absR)], iu[1][np.nanargmax(absR)]
        add(Finding("INFO", "max_corr_any",
                    f"largest |r| anywhere in the design is {max_r:.2f} "
                    f"({q.col_names[i]} vs {q.col_names[j]})", max_r))
        if max_r > 0.9999:
            add(Finding("FAIL", "duplicate_ev",
                        f"two columns are identical: {q.col_names[i]} vs "
                        f"{q.col_names[j]}", max_r))

        touches = np.array([(a in interest_set) or (b in interest_set)
                            for a, b in zip(iu[0], iu[1])])
        if touches.any():
            sub = np.where(touches, absR, np.nan)
            mri = float(np.nanmax(sub))
            k = int(np.nanargmax(sub))
            nm = f"{q.col_names[iu[0][k]]} vs {q.col_names[iu[1][k]]}"
            q.metrics["max_abs_r_interest"] = mri
            if mri >= thr["corr_fail"]:
                add(Finding("FAIL", "high_corr_interest",
                            f"|r| = {mri:.2f} between {nm}", mri))
            elif mri >= thr["corr_warn"]:
                add(Finding("WARN", "high_corr_interest",
                            f"|r| = {mri:.2f} between {nm}", mri))

    # --- estimability ------------------------------------------------------
    sv = np.linalg.svd(X, compute_uv=False)
    smax = float(sv[0]) if sv.size else 0.0
    rank = int((sv > smax * 1e-10).sum()) if smax > 0 else 0
    q.metrics["rank"] = rank
    q.metrics["sv_ratio"] = float(sv[-1] / smax) if smax > 0 else np.nan
    if rank < p:
        add(Finding("FAIL", "rank_deficient",
                    f"rank {rank} < {p} columns: individual betas are not "
                    "uniquely defined. FSL will not error on this.",
                    float(p - rank)))

    cond = scaled_condition_number(X)
    q.metrics["condition_number"] = cond
    if np.isfinite(cond):
        # FSL writes design.mat as text with limited precision, so a column that
        # is EXACTLY a combination of others comes back very slightly off and the
        # matrix tests as full rank. It shows up here instead, as a huge
        # condition number. Treat that as the same fault.
        if cond >= 1e5:
            add(Finding("FAIL", "near_rank_deficient",
                        f"condition number {cond:.3g}: almost certainly an exact "
                        "linear dependency between columns, blurred by the limited "
                        "precision of the text design.mat", cond))
        elif cond >= thr["cond_fail"]:
            add(Finding("FAIL", "ill_conditioned",
                        f"condition number {cond:.0f}: the inverse is numerically "
                        "unstable", cond))
        elif cond >= thr["cond_warn"]:
            add(Finding("WARN", "ill_conditioned",
                        f"condition number {cond:.0f}", cond))

    if q.con is not None and q.con.size:
        for k, cname in enumerate(q.con_names):
            c = q.con[k, :p]
            if np.all(np.abs(c) < 1e-12):
                add(Finding("FAIL", "empty_contrast",
                            f"contrast '{cname}' has all-zero weights"))
                continue
            if not is_estimable(X, c):
                add(Finding("FAIL", "inestimable",
                            f"contrast '{cname}' is not estimable from this design"))
            q.metrics[f"eff::{cname}"] = contrast_efficiency(X, c)
        if q.con.shape[1] > p:
            add(Finding("FAIL", "contrast_width",
                        f"design.con has {q.con.shape[1]} weights but the design "
                        f"has {p} columns"))

        # Contrast VIF. Unlike the per-column VIF below, this is graded for
        # single-trial designs too: each trial contrast is a single stimulus vs
        # baseline, which is exactly the case the method is defined for.
        cvifs = contrast_vifs(X, q.con, q.con_names)
        for cname, v in cvifs.items():
            q.metrics[f"cvif::{cname}"] = v
        finite = np.array([v for v in cvifs.values() if np.isfinite(v)])
        if finite.size:
            q.metrics["cvif_median"] = float(np.median(finite))
            q.metrics["cvif_max"] = float(finite.max())
            bad = [(nm, v) for nm, v in cvifs.items()
                   if np.isfinite(v) and v >= thr["cvif_warn"]]
            for nm, v in sorted(bad, key=lambda t: -t[1])[:8]:
                sev = "FAIL" if v >= thr["cvif_fail"] else "WARN"
                add(Finding(sev, "cvif_contrast",
                            f"contrast VIF {v:.1f} for '{nm}': its variance is "
                            f"{v:.1f}x what an uncorrelated design would give",
                            float(v)))
            if len(bad) > 8:
                add(Finding("INFO", "cvif_truncated",
                            f"{len(bad)} contrasts above the VIF warning level; "
                            "the 8 worst are listed", float(len(bad))))

    # --- collinearity ------------------------------------------------------
    interest = q.roles.get("interest", [])
    nuis_all = [j for r in NUISANCE_ROLES for j in q.roles.get(r, [])]
    is_single_trial = len(interest) > 20

    vifs = vif_all(X)
    q.metrics["vif_median"] = float(np.nanmedian(vifs))
    q.metrics["vif_max"] = float(np.nanmax(vifs)) if np.isfinite(vifs).any() else np.nan

    # One entry per EV, keyed like the eff:: and cvif:: entries so the three sit
    # together in the metrics table and in the TSV, and a single EV's VIF can be
    # pulled across subjects. On a single-trial design the trial columns are left
    # out: their VIFs are already in the per-trial table, and a few hundred extra
    # TSV columns would make the group table unreadable.
    skip = set(interest) if is_single_trial else set()
    seen = set()
    for j in range(p):
        if j in skip:
            continue
        nm = q.col_names[j] or f"col{j}"
        if nm in seen:                 # FEAT allows two EVs to share a title
            nm = f"{nm}#{j}"
        seen.add(nm)
        q.metrics[f"vif::{nm}"] = float(vifs[j])

    if interest:
        vi = np.asarray(vifs)[interest]
        if np.isfinite(vi).any():
            # On a single-trial design "interest" IS the trial block, so name the
            # summary after what it actually describes.
            pre = "vif_trials" if is_single_trial else "vif_interest"
            q.metrics[f"{pre}_median"] = float(np.nanmedian(vi))
            q.metrics[f"{pre}_max"] = float(np.nanmax(vi))

    if not is_single_trial:
        # Graded only for regressors of interest, for the same reason as above.
        # A nuisance column with a high VIF is estimated imprecisely, which does
        # not matter; a task EV with a high VIF is your effect being squeezed.
        bad = [(q.col_names[j], vifs[j]) for j in sorted(interest_set)
               if np.isfinite(vifs[j]) and vifs[j] >= thr["vif_warn"]]
        for nm, v in sorted(bad, key=lambda t: -t[1])[:8]:
            sev = "FAIL" if v >= thr["vif_fail"] else "WARN"
            add(Finding(sev, "vif_interest", f"VIF {v:.1f} for {nm}", float(v)))
        nuis_bad = [(q.col_names[j], vifs[j]) for j in range(p)
                    if j not in interest_set and np.isfinite(vifs[j])
                    and vifs[j] >= thr["vif_fail"]]
        if nuis_bad:
            nm, v = max(nuis_bad, key=lambda t: t[1])
            add(Finding("INFO", "vif_nuisance",
                        f"{len(nuis_bad)} nuisance column(s) with VIF above "
                        f"{thr['vif_fail']:.0f} (worst {v:.1f}, {nm}) -- normal "
                        "for motion parameters and their derivatives",
                        float(v)))
    else:
        add(Finding("INFO", "vif_skipped",
                    f"{len(interest)} single-trial regressors: per-column VIF is "
                    "not graded here; see the contrast VIF (cvif_*) and the "
                    "per-trial section instead",
                    float(len(interest))))

    # R^2 of each interest regressor on each nuisance block
    for role in NUISANCE_ROLES:
        blk = q.roles.get(role, [])
        if not blk or not interest:
            continue
        r2 = r2_on_block(X, interest, blk)
        vals = np.array(list(r2.values()))
        q.metrics[f"r2_interest_on_{role}_max"] = float(np.nanmax(vals))
        q.metrics[f"r2_interest_on_{role}_median"] = float(np.nanmedian(vals))
        worst_j = max(r2, key=r2.get)
        worst = r2[worst_j]
        if worst >= thr["r2_nuisance_fail"]:
            add(Finding("FAIL", f"r2_on_{role}",
                        f"{q.col_names[worst_j] or worst_j} shares R2 = {worst:.2f} "
                        f"with the {role} block", worst))
        elif worst >= thr["r2_nuisance_warn"]:
            add(Finding("WARN", f"r2_on_{role}",
                        f"{q.col_names[worst_j] or worst_j} shares R2 = {worst:.2f} "
                        f"with the {role} block", worst))

    # --- task-correlated motion -------------------------------------------
    mot = q.roles.get("motion", [])
    if mot and interest:
        Zi, _ = centred(X[:, interest])
        Zm, _ = centred(X[:, mot])
        Rtm = np.abs(Zi.T @ Zm)
        mx = float(np.nanmax(Rtm)) if Rtm.size else np.nan
        q.metrics["max_task_motion_r"] = mx
        if np.isfinite(mx):
            if mx >= thr["task_motion_fail"]:
                add(Finding("FAIL", "task_motion",
                            f"|r| = {mx:.2f} between a task EV and a motion "
                            "parameter: task-correlated motion", mx))
            elif mx >= thr["task_motion_warn"]:
                add(Finding("WARN", "task_motion",
                            f"|r| = {mx:.2f} between a task EV and a motion "
                            "parameter", mx))

    # --- single-trial ------------------------------------------------------
    if is_single_trial:
        # With one regressor per trial, no individual trial correlates much with
        # motion even when motion tracks the task closely -- the task-on-off
        # signal is spread across all of them. Test the SUM as well, which is the
        # "was a trial happening" regressor an ordinary design would have had.
        if mot:
            tsum = X[:, interest].sum(1)
            zs = tsum - tsum.mean()
            n = np.linalg.norm(zs)
            if n > 1e-12:
                zs = zs / n
                Zm, _ = centred(X[:, mot])
                rsum = float(np.nanmax(np.abs(zs @ Zm)))
                q.metrics["task_sum_motion_r"] = rsum
                if rsum >= thr["task_motion_fail"]:
                    add(Finding("FAIL", "task_motion_sum",
                                f"|r| = {rsum:.2f} between the summed trial "
                                "regressors and a motion parameter: motion is "
                                "tracking the task", rsum))
                elif rsum >= thr["task_motion_warn"]:
                    add(Finding("WARN", "task_motion_sum",
                                f"|r| = {rsum:.2f} between the summed trial "
                                "regressors and a motion parameter", rsum))
        adj = adjacent_trial_corr(X, interest)
        if adj.size:
            madj = float(np.nanmedian(adj))
            q.metrics["adjacent_trial_r_median"] = madj
            q.metrics["adjacent_trial_r_max"] = float(np.nanmax(adj))
            if madj >= thr["adjacent_trial_fail"]:
                add(Finding("FAIL", "adjacent_trials",
                            f"median |r| = {madj:.2f} between neighbouring trial "
                            "regressors: single-trial estimates will be unstable "
                            "(consider LS-S, Mumford et al. 2011)", madj))
            elif madj >= thr["adjacent_trial_warn"]:
                add(Finding("WARN", "adjacent_trials",
                            f"median |r| = {madj:.2f} between neighbouring trial "
                            "regressors", madj))
    return q


# ---------------------------------------------------------------------------
# HTML
# ---------------------------------------------------------------------------
CSS = """
body{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;
 margin:0;background:#f6f7f9;color:#1b1f27;font-size:14px}
.wrap{max-width:1180px;margin:0 auto;padding:28px 22px 70px}
h1{font-size:22px;margin:0 0 4px}h2{font-size:16px;margin:30px 0 10px}
.sub{color:#5b6472;font-size:13px;margin-bottom:22px}
table{border-collapse:collapse;width:100%;background:#fff;font-size:13px;
 box-shadow:0 1px 2px rgba(0,0,0,.06)}
th,td{padding:7px 10px;text-align:left;border-bottom:1px solid #e6e9ee}
th{background:#eef1f5;font-weight:600;position:sticky;top:0;cursor:pointer;
 user-select:none}
tr:hover td{background:#fafbfc}
td.num{text-align:right;font-variant-numeric:tabular-nums}
.tag{display:inline-block;padding:1px 7px;border-radius:3px;font-size:11px;
 font-weight:700;letter-spacing:.03em}
.OK{background:#e7f3e9;color:#1e7a4c}.INFO{background:#eaeef5;color:#42566f}
.WARN{background:#fdf0dd;color:#9a6212}.FAIL{background:#fde3e3;color:#a32424}
img{max-width:100%;height:auto;background:#fff;border:1px solid #e6e9ee;
 border-radius:5px;margin:10px 0}
a{color:#1d4fd8}
code{background:#eef1f5;padding:1px 5px;border-radius:3px;font-size:12px}
.note{background:#fff;border-left:3px solid #c3cad5;padding:10px 14px;margin:14px 0;
 color:#414b59;font-size:13px}
.hmwrap{position:relative;background:#fff;border:1px solid #e6e9ee;border-radius:5px;
 padding:10px 12px;margin:10px 0}
.hmtitle{font-size:12px;color:#5b6472;margin-bottom:6px}
/* the canvas must never be scaled by CSS: offsetX/offsetY are what map the
   pointer onto a cell, and a scaled canvas would silently shift them. */
.hmscroll{overflow:auto;max-width:100%}
.hmscroll canvas{display:block;cursor:crosshair}
.hmtip{position:fixed;z-index:20;display:none;pointer-events:none;background:#1b1f27;
 color:#fff;padding:5px 8px;border-radius:4px;font-size:12px;white-space:nowrap}
.hmread{margin-top:8px;font-size:13px;color:#414b59;min-height:21px}
.hmread b{color:#1b1f27}
.hmread button{margin-left:10px;font-size:11px;padding:2px 8px;border:1px solid #c3cad5;
 background:#f6f7f9;border-radius:3px;cursor:pointer}
"""

SORT_JS = """
document.querySelectorAll('table.sortable th').forEach(function(th,i){
 th.addEventListener('click',function(){
  var tb=th.closest('table').tBodies[0];
  var rows=Array.from(tb.rows);
  var asc=th.dataset.asc!=='1';
  rows.sort(function(a,b){
   var x=a.cells[i].innerText.trim(),y=b.cells[i].innerText.trim();
   var nx=parseFloat(x),ny=parseFloat(y);
   if(!isNaN(nx)&&!isNaN(ny))return asc?nx-ny:ny-nx;
   return asc?x.localeCompare(y):y.localeCompare(x);});
  th.dataset.asc=asc?'1':'0';
  rows.forEach(function(r){tb.appendChild(r);});});});
"""


# Drawn in the browser rather than by matplotlib so that a square can be
# interrogated: hover names the pair, click pins it. Vanilla JS on purpose --
# a CDN library would make every report need the internet to open.
HEATMAP_JS = r"""
function hmInit(id){
 if(document.readyState==='loading'){
  document.addEventListener('DOMContentLoaded',function(){hmHeatmap(id);});
 }else{hmHeatmap(id);}
}
function hmHeatmap(id){
 var root=document.getElementById(id), node=document.getElementById(id+'-data');
 if(!root||!node) return;
 var cfg; try{cfg=JSON.parse(node.textContent||'null');}catch(e){return;}
 if(!cfg) return;
 var p=cfg.n|0; if(p<1) return;

 /* base64 -> int16 little-endian (explicitly: an Int16Array view would take
    whatever byte order the viewer's machine happens to use) -> r in [-1,1] */
 var bin=atob(cfg.r), buf=new ArrayBuffer(bin.length), u8=new Uint8Array(buf), i, j;
 for(i=0;i<bin.length;i++){u8[i]=bin.charCodeAt(i);}
 var dv=new DataView(buf);
 function rv(a,b){return dv.getInt16((a*p+b)*2,true)/10000;}

 var cell=Math.max(2,Math.min(18,Math.floor(900/p)));
 var labelled=p<=45;
 function shortn(s){return s.length>26?s.slice(0,25)+'...':s;}
 var probe=document.createElement('canvas').getContext('2d');
 probe.font='10px sans-serif';
 var wmax=0;
 if(labelled){for(i=0;i<p;i++){wmax=Math.max(wmax,probe.measureText(shortn(cfg.names[i])).width);}}
 var padL=labelled?Math.ceil(wmax)+12:98, padT=labelled?Math.ceil(wmax)+12:22;
 var padR=64, padB=8;
 var W=padL+p*cell+padR, H=padT+p*cell+padB;

 var cv=root.querySelector('canvas'), dpr=window.devicePixelRatio||1;
 cv.width=Math.round(W*dpr); cv.height=Math.round(H*dpr);
 cv.style.width=W+'px'; cv.style.height=H+'px';
 var ctx=cv.getContext('2d');
 ctx.setTransform(dpr,0,0,dpr,0,0);

 /* RdBu_r, the same reading as the matplotlib version: white at 0 */
 function col(r){
  var t=Math.max(-1,Math.min(1,r)), a=Math.abs(t), w=247;
  return [(w+((t>=0?178:33)-w)*a)|0,(w+((t>=0?24:102)-w)*a)|0,(w+((t>=0?43:172)-w)*a)|0];
 }

 /* one image pixel per cell, scaled up with smoothing off: a 300x300 design
    would otherwise cost 90000 fillRect calls on every redraw */
 var off=document.createElement('canvas'); off.width=p; off.height=p;
 var octx=off.getContext('2d'), img=octx.createImageData(p,p);
 for(i=0;i<p;i++){for(j=0;j<p;j++){var c=col(rv(i,j)), o=(i*p+j)*4;
  img.data[o]=c[0];img.data[o+1]=c[1];img.data[o+2]=c[2];img.data[o+3]=255;}}
 octx.putImageData(img,0,0);

 var tip=root.querySelector('.hmtip'), read=root.querySelector('.hmread');
 var pin=null, hov=null;

 function draw(){
  ctx.fillStyle='#fff'; ctx.fillRect(0,0,W,H);
  ctx.imageSmoothingEnabled=false;
  ctx.drawImage(off,0,0,p,p,padL,padT,p*cell,p*cell);
  ctx.imageSmoothingEnabled=true;
  ctx.lineWidth=1; ctx.strokeStyle='#000';
  for(i=0;i<cfg.bands.length-1;i++){
   var e=Math.round(padL+cfg.bands[i][1]*cell)+0.5;
   ctx.beginPath();ctx.moveTo(e,padT);ctx.lineTo(e,padT+p*cell);ctx.stroke();
   var f=Math.round(padT+cfg.bands[i][1]*cell)+0.5;
   ctx.beginPath();ctx.moveTo(padL,f);ctx.lineTo(padL+p*cell,f);ctx.stroke();
  }
  ctx.strokeStyle='#c3cad5'; ctx.strokeRect(padL+0.5,padT+0.5,p*cell,p*cell);

  ctx.fillStyle='#414b59'; ctx.font='10px sans-serif';
  if(labelled){
   ctx.textBaseline='middle'; ctx.textAlign='right';
   for(i=0;i<p;i++){ctx.fillText(shortn(cfg.names[i]),padL-6,padT+i*cell+cell/2);}
   ctx.textAlign='left';
   for(i=0;i<p;i++){ctx.save();
    ctx.translate(padL+i*cell+cell/2,padT-6);ctx.rotate(-Math.PI/2);
    ctx.fillText(shortn(cfg.names[i]),0,0);ctx.restore();}
  }else{
   ctx.textBaseline='middle';
   for(i=0;i<cfg.bands.length;i++){var b=cfg.bands[i];
    ctx.textAlign='center'; ctx.fillText(b[2],padL+(b[0]+b[1])/2*cell,padT-9);
    ctx.textAlign='right';  ctx.fillText(b[2],padL-6,padT+(b[0]+b[1])/2*cell);}
  }

  var kx=padL+p*cell+20, ky=padT, kh=Math.max(24,Math.min(180,p*cell));
  for(i=0;i<kh;i++){var c2=col(1-2*i/(kh-1));
   ctx.fillStyle='rgb('+c2[0]+','+c2[1]+','+c2[2]+')'; ctx.fillRect(kx,ky+i,12,1);}
  ctx.strokeStyle='#c3cad5'; ctx.strokeRect(kx+0.5,ky+0.5,12,kh);
  ctx.fillStyle='#414b59'; ctx.textAlign='left'; ctx.textBaseline='middle';
  ctx.fillText('+1',kx+16,ky+5); ctx.fillText('0',kx+16,ky+kh/2);
  ctx.fillText('-1',kx+16,ky+kh-5);

  var sel=pin||hov;
  if(sel){
   ctx.fillStyle='rgba(20,25,35,.10)';
   ctx.fillRect(padL,padT+sel[0]*cell,p*cell,cell);
   ctx.fillRect(padL+sel[1]*cell,padT,cell,p*cell);
   ctx.strokeStyle=pin?'#1b1f27':'#5b6472'; ctx.lineWidth=1.5;
   ctx.strokeRect(padL+sel[1]*cell-0.5,padT+sel[0]*cell-0.5,cell+1,cell+1);
  }
 }

 function at(ev){
  var i2=Math.floor((ev.offsetY-padT)/cell), j2=Math.floor((ev.offsetX-padL)/cell);
  return (i2<0||j2<0||i2>=p||j2>=p)?null:[i2,j2];
 }
 function esc2(s){return String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;');}
 function label(k){return cfg.names[k]+' ('+cfg.roles[k]+')';}

 function report(){
  if(!pin){read.innerHTML='<i>click a square to pin the pair here</i>'; return;}
  var r=rv(pin[0],pin[1]);
  read.innerHTML='<b>'+esc2(label(pin[0]))+'</b> &times; <b>'+esc2(label(pin[1]))+
   '</b> &nbsp; r = <b>'+r.toFixed(3)+'</b>'+
   (pin[0]===pin[1]?' &nbsp;<i>(a regressor with itself)</i>':'')+
   ' <button type="button">clear</button>';
  var b=read.querySelector('button');
  if(b){b.onclick=function(){pin=null;draw();report();};}
 }

 cv.addEventListener('mousemove',function(ev){
  var s=at(ev);
  if(!s){tip.style.display='none'; if(hov){hov=null;draw();} return;}
  if(!hov||hov[0]!==s[0]||hov[1]!==s[1]){hov=s;draw();}
  tip.style.display='block';
  tip.style.left=(ev.clientX+14)+'px'; tip.style.top=(ev.clientY+14)+'px';
  tip.textContent=cfg.names[s[0]]+'  x  '+cfg.names[s[1]]+'   r = '+rv(s[0],s[1]).toFixed(3);
 });
 cv.addEventListener('mouseleave',function(){
  tip.style.display='none'; if(hov){hov=null;draw();}});
 cv.addEventListener('click',function(ev){
  var s=at(ev); if(!s) return;
  pin=(pin&&pin[0]===s[0]&&pin[1]===s[1])?null:s;
  draw(); report();});

 draw(); report();
}
"""


def esc(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def findings_table(findings):
    if not findings:
        return "<p><span class='tag OK'>OK</span> no issues found.</p>"
    rows = []
    for f in sorted(findings, key=lambda f: -SEVERITY_ORDER[f.severity]):
        v = "" if f.value is None or not np.isfinite(f.value) else f"{f.value:.3f}"
        rows.append(f"<tr><td><span class='tag {f.severity}'>{f.severity}</span></td>"
                    f"<td><code>{esc(f.code)}</code></td><td>{esc(f.message)}</td>"
                    f"<td class='num'>{v}</td></tr>")
    return ("<table><thead><tr><th>level</th><th>check</th><th>detail</th>"
            "<th>value</th></tr></thead><tbody>" + "".join(rows) + "</tbody></table>")


def per_run_html(q: RunQC, design_label, stamp) -> str:
    mrows = []
    for k, v in sorted(q.metrics.items()):
        val = f"{v:.4g}" if isinstance(v, (int, float, np.floating)) else esc(v)
        mrows.append(f"<tr><td><code>{esc(k)}</code></td><td class='num'>{val}</td></tr>")
    roles_txt = ", ".join(f"{r}={len(v)}" for r, v in q.roles.items() if v)

    figs = ""
    for name, b64 in q.figures.items():
        figs += f"<h2>{esc(name)}</h2><img src='data:image/png;base64,{b64}'>"

    inter = ""
    for name, block in q.interactive.items():
        inter += f"<h2>{esc(name)}</h2>{block}"
    # The blocks call hmInit() as they are parsed, so the library has to be in
    # the page before them.
    scripts = f"<script>{HEATMAP_JS}</script>" if q.interactive else ""

    trial_html = ""
    if q.trial_table is not None:
        t = q.trial_table
        trial_html = (
            "<h2>Single-trial summary</h2>"
            "<div class='note'>var(beta) is the multiplier on noise variance for "
            "each trial estimate: the quantity that limits decoding. VIF is shown "
            "beside it because VIF = var(beta) x SS exactly, so it divides out how "
            "much each regressor varies.</div>"
            f"<table><thead><tr><th>quantity</th><th>median</th><th>IQR</th>"
            f"<th>max</th></tr></thead><tbody>"
            f"<tr><td>var(beta)</td><td class='num'>{np.nanmedian(t.var_beta):.4g}</td>"
            f"<td class='num'>{np.nanpercentile(t.var_beta,75)-np.nanpercentile(t.var_beta,25):.4g}</td>"
            f"<td class='num'>{np.nanmax(t.var_beta):.4g}</td></tr>"
            f"<tr><td>VIF</td><td class='num'>{np.nanmedian(t.vif):.3f}</td>"
            f"<td class='num'>{np.nanpercentile(t.vif,75)-np.nanpercentile(t.vif,25):.3f}</td>"
            f"<td class='num'>{np.nanmax(t.vif):.3f}</td></tr>")
        if "isi_before" in t.columns and t.isi_before.notna().any():
            trial_html += (
                f"<tr><td>ISI before trial (s)</td>"
                f"<td class='num'>{np.nanmedian(t.isi_before):.2f}</td>"
                f"<td class='num'>{np.nanpercentile(t.isi_before.dropna(),75)-np.nanpercentile(t.isi_before.dropna(),25):.2f}</td>"
                f"<td class='num'>{np.nanmax(t.isi_before):.2f}</td></tr>")
        trial_html += "</tbody></table>"

    return f"""<!doctype html><meta charset="utf-8">
<title>{esc(q.subject)} {esc(q.run)} -- design QC</title><style>{CSS}</style>
{scripts}
<div class="wrap">
<h1>{esc(q.subject)} &middot; {esc(q.run)}</h1>
<div class="sub">{esc(design_label)} &middot; generated {esc(stamp)} &middot;
worst level <span class="tag {q.worst}">{q.worst}</span></div>
<div class="note">Column roles: {esc(roles_txt)}</div>
<h2>Findings</h2>{findings_table(q.findings)}
{trial_html}
{inter}
{figs}
<h2>Metrics</h2>
<table><thead><tr><th>metric</th><th>value</th></tr></thead>
<tbody>{''.join(mrows)}</tbody></table>
</div>"""


def group_html(results, design_label, stamp, thr) -> str:
    counts = {s: 0 for s in SEVERITY_ORDER}
    for q in results:
        counts[q.worst] = counts.get(q.worst, 0) + 1

    rows = []
    for q in sorted(results, key=lambda q: (-SEVERITY_ORDER[q.worst], q.subject, q.run)):
        if not q.ok:
            rows.append(f"<tr><td>{esc(q.subject)}</td><td>{esc(q.run)}</td>"
                        f"<td><span class='tag FAIL'>FAIL</span></td>"
                        f"<td colspan='6'>{esc(q.error)}</td></tr>")
            continue
        m = q.metrics
        link = f"{q.subject}_{q.run}.html"
        nfail = sum(1 for f in q.findings if f.severity == "FAIL")
        nwarn = sum(1 for f in q.findings if f.severity == "WARN")

        def g(k, fmt="{:.3f}"):
            v = m.get(k)
            return fmt.format(v) if isinstance(v, (int, float, np.floating)) and np.isfinite(v) else ""

        rows.append(
            f"<tr><td><a href='{link}'>{esc(q.subject)}</a></td><td>{esc(q.run)}</td>"
            f"<td><span class='tag {q.worst}'>{q.worst}</span></td>"
            f"<td class='num'>{nfail}</td><td class='num'>{nwarn}</td>"
            f"<td class='num'>{m.get('T','')}</td><td class='num'>{m.get('P','')}</td>"
            f"<td class='num'>{g('max_abs_r')}</td>"
            f"<td class='num'>{g('max_task_motion_r')}</td>"
            f"<td class='num'>{g('condition_number','{:.0f}')}</td></tr>")

    thr_rows = "".join(
        f"<tr><td><code>{esc(k)}</code></td><td class='num'>{v}</td></tr>"
        for k, v in sorted(thr.items()))

    return f"""<!doctype html><meta charset="utf-8">
<title>Design QC -- {esc(design_label)}</title><style>{CSS}</style>
<div class="wrap">
<h1>Design matrix QC</h1>
<div class="sub">{esc(design_label)} &middot; {len(results)} run(s) &middot;
generated {esc(stamp)}</div>
<p>
<span class="tag FAIL">FAIL</span> {counts.get('FAIL',0)} &nbsp;
<span class="tag WARN">WARN</span> {counts.get('WARN',0)} &nbsp;
<span class="tag INFO">INFO</span> {counts.get('INFO',0)} &nbsp;
<span class="tag OK">OK</span> {counts.get('OK',0)}
</p>
<div class="note">Worst runs first. Click a column header to sort, or a subject
to open its per-run page. This report describes the design matrices only; it says
nothing about the image data.</div>
<table class="sortable"><thead><tr>
<th>subject</th><th>run</th><th>level</th><th>fails</th><th>warns</th>
<th>T</th><th>EVs</th><th>max |r|</th><th>task-motion |r|</th><th>cond</th>
</tr></thead><tbody>{''.join(rows)}</tbody></table>
<h2>Thresholds used</h2>
<table><thead><tr><th>setting</th><th>value</th></tr></thead>
<tbody>{thr_rows}</tbody></table>
<script>{SORT_JS}</script>
</div>"""


# ---------------------------------------------------------------------------
# discovery and driver
# ---------------------------------------------------------------------------
def discover_runs(design_root: Path, subjects=None, runs=None, from_fsf=False):
    """Yield (subject, run, design_mat_or_fsf_path, fsf_path)."""
    out = []
    for sub_dir in sorted(Path(design_root).glob("sub-*")):
        if subjects and sub_dir.name not in subjects:
            continue
        for run_dir in sorted(sub_dir.glob("run-*")):
            if runs and run_dir.name not in runs:
                continue
            fsf = run_dir / "design.fsf"
            feat_mat = run_dir / f"{run_dir.name}.feat" / "design.mat"
            if from_fsf:
                if fsf.exists():
                    out.append((sub_dir.name, run_dir.name, fsf, fsf))
            else:
                if feat_mat.exists():
                    out.append((sub_dir.name, run_dir.name, feat_mat, fsf))
                elif fsf.exists():
                    out.append((sub_dir.name, run_dir.name, fsf, fsf))
    return out


def omitted_ev_count(fsf_path) -> int:
    """Number of EVs the run's ev_manifest.tsv marks as not in the design.

    The regressor stage writes ev_manifest.tsv next to the EV files; with the
    model setting omit_empty_evs (the default for the Tiger models) EVs with no
    events, and rating modulators with zero variance, are left out of that run's
    design. They must not be counted as missing columns.
    """
    try:
        for line in Path(fsf_path).read_text().splitlines():
            m = re.match(r'set fmri\(custom\d+\)\s+"([^"]+)"', line.strip())
            if m:
                man = Path(m.group(1)).parent / "ev_manifest.tsv"
                if not man.is_file():
                    return 0
                d = pd.read_csv(man, sep="\t")
                if "written" in d:
                    w = d["written"].astype(str).str.upper().isin(["TRUE", "1"])
                    return int((~w).sum())
                return 0
    except Exception:
        return 0
    return 0


def expected_wave_count(model_spec, confound_cols, n_deriv=0):
    """Minimum number of columns this model + confound set should produce.

    Counted as: one column per task EV, plus one per EV with its temporal
    derivative switched on, plus one per confound column. Returns None when we
    cannot tell -- a wrong expectation is worse than no check at all.

    Treated as a FLOOR rather than an exact figure: FEAT can legitimately add
    columns we are not enumerating here (basis-function sets, motion-outlier
    regressors, the intercept), so having MORE than expected is reported as
    information while having FEWER is a real fault -- that is the "the confounds
    never got attached" failure.
    """
    if not model_spec:
        return None
    n_task = 0
    for ev in model_spec.get("evs", []) or []:
        if ev.get("per_trial"):
            return None            # depends on the participant's trial count
        n_task += 1
    if confound_cols is None:
        return None
    return n_task + int(n_deriv or 0) + len(confound_cols)


def process_run(subject, run, path, fsf_path, design_label, models, confsets,
                model_name, confset_name, thr, args, workdir):
    q = RunQC(subject=subject, run=run, design=design_label)
    try:
        fsfinfo = read_fsf(fsf_path)
        if path.suffix == ".fsf":
            mat, con = build_design_from_fsf(path, workdir,
                                             fsfinfo.get("confound_file"))
        else:
            mat, con = path, path.with_suffix(".con")
        q.X = read_design_mat(mat)
        q.con_names, q.con = read_design_con(con)
    except Exception as e:
        q.ok = False
        q.error = f"{type(e).__name__}: {e}"
        return q

    p = q.X.shape[1]
    # FEAT interleaves each EV with its temporal derivative -- EV1, EV1_TD, EV2,
    # EV2_TD, ... -- so evtitle_k does NOT sit on column k as soon as any
    # derivative is switched on, and reading them off positionally silently
    # attributes every metric in the head block to the wrong regressor. Walk the
    # EVs instead, skipping a slot wherever a derivative was requested, and leave
    # those slots blank for label_columns to name after their parent.
    titles = fsfinfo["evtitles"]
    derivs = fsfinfo.get("deriv", {}) or {}
    q.col_names = [""] * p
    j = 0
    for k in sorted(titles):
        if j >= p:
            break
        q.col_names[j] = titles[k]
        j += 2 if derivs.get(k) else 1

    # A confound file whose column count varies per run (tedana components added
    # by add_tedana_rejected.py) carries its column names in a .json sidecar;
    # prefer those over the YAML list, which only names the fixed columns.
    sidecar_cols = None
    cfile = fsfinfo.get("confound_file")
    if cfile:
        js = Path(cfile).with_suffix(".json")
        if js.is_file():
            try:
                sidecar_cols = json.loads(js.read_text()).get("columns") or None
            except (OSError, ValueError):
                sidecar_cols = None

    model_spec_early = (models.get("models") or {}).get(model_name, {})
    cols_early = ((((confsets.get("confound_sets") or confsets or {})
                    .get(confset_name, {}) or {}).get("columns") or {})
                  .get("include")) or []
    if sidecar_cols:
        cols_early = list(sidecar_cols)
    q.col_names, q.deriv_cols = label_columns(
        q.col_names, model_spec_early, cols_early, fsfinfo.get("n_deriv", 0),
        n_ev=len(titles) or None)

    model_spec = (models.get("models") or {}).get(model_name, {})
    cset = (confsets.get("confound_sets") or confsets or {}).get(confset_name, {})
    cols = (((cset or {}).get("columns") or {}).get("include")) or []
    if sidecar_cols:
        cols = list(sidecar_cols)
    q.roles = assign_roles(q.X, q.con, q.col_names, model_spec, cols,
                           args.interest, args.nuisance)

    bold_npts = None
    if args.check_volumes and fsfinfo["feat_files"]:
        bold_npts = bold_volume_count(fsfinfo["feat_files"][0])

    expected = expected_wave_count(model_spec, cols, fsfinfo.get('n_deriv', 0))
    n_omit = omitted_ev_count(fsf_path)
    if expected is not None and n_omit:
        # EVs the regressor stage left out of THIS run on purpose (empty, or a
        # zero-variance rating modulator); not missing columns
        q.metrics["omitted_evs"] = n_omit
        expected -= n_omit
    run_checks(q, thr, expected, bold_npts)

    # single-trial extras
    interest = q.roles.get("interest", [])
    if len(interest) > 20:
        onsets = None
        if args.regressor_root:
            n = re.sub(r"[^0-9]", "", run)
            ev_dir = Path(args.regressor_root) / model_name / subject / f"run{int(n)}"
            df = read_ev_onsets(ev_dir)
            if len(df):
                onsets = df.onset.values[:len(interest)]
        q.trial_table = trial_diagnostics(q.X, interest, onsets)
        if q.trial_table is not None:
            worst = float(np.nanmax(q.trial_table.var_ratio_to_median))
            q.metrics["trial_var_ratio_max"] = worst
            if worst >= 5:
                q.findings.append(Finding("WARN", "trial_variance",
                    f"worst trial has {worst:.1f}x the median estimate variance",
                    worst))
            q.figures["Per-trial estimate variance"] = fig_to_b64(
                trial_figure(q.trial_table, 2, 5))

    if not args.no_heatmap:
        order = [j for r in ("interest", "task_nuisance", "motion", "acompcor",
                             "tedana", "confound_other", "unknown")
                 for j in q.roles.get(r, [])]
        Xo = q.X[:, order]
        names = [q.col_names[j] or f"col{j}" for j in order]
        roles_ordered = {r: q.roles.get(r, []) for r in
                         ("interest", "task_nuisance", "motion", "acompcor",
                          "tedana", "confound_other", "unknown")}
        R = corr_matrix(Xo)
        q.interactive["Regressor correlation matrix"] = heatmap_html(
            R, names, roles_ordered,
            f"{subject} {run}: r between regressors -- hover to name a pair, "
            "click to pin it")
        if args.static_heatmap:
            q.figures["Regressor correlation matrix (static)"] = fig_to_b64(
                heatmap_figure(R, names, roles_ordered,
                               f"{subject} {run}: |r| between regressors"))
    return q


def main():
    ap = argparse.ArgumentParser(
        description="QC FSL FEAT design matrices and report problems.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--design-root", required=True,
                    help="…/feats/<design>/<preproc>/<task>, containing sub-*/run-*")
    ap.add_argument("--configs", default=None,
                    help="directory holding glm_models.yml and confound_sets.yml")
    ap.add_argument("--out", default=None, help="output root (default: <PROJECT>/QC/design_qc)")
    ap.add_argument("--subjects", nargs="*", default=None)
    ap.add_argument("--runs", nargs="*", default=None)
    ap.add_argument("--from-fsf", action="store_true",
                    help="build designs with feat_model instead of reading FEAT output")
    ap.add_argument("--regressor-root", default=None,
                    help="…/GLMs/<task>/regressors, for ISI in single-trial designs")
    ap.add_argument("--check-volumes", action="store_true",
                    help="compare design rows against the BOLD (needs fslval)")
    ap.add_argument("--no-heatmap", action="store_true")
    ap.add_argument("--static-heatmap", action="store_true",
                    help="also embed the old matplotlib PNG of the correlation "
                         "matrix, for figures where a canvas is no use")
    ap.add_argument("--interest", default=None, help="regex marking regressors of interest")
    ap.add_argument("--nuisance", default=None, help="regex marking nuisance regressors")
    for k, v in DEFAULTS.items():
        ap.add_argument(f"--{k.replace('_','-')}", type=float, default=v)
    args = ap.parse_args()

    thr = {k: getattr(args, k) for k in DEFAULTS}
    root = Path(args.design_root).resolve()
    if not root.is_dir():
        sys.exit(f"not a directory: {root}")

    # …/feats/<design>/<preproc>/<task>  ->  design name is three levels up
    try:
        design_dir_name = root.parents[1].name
        preproc = root.parents[0].name
        task = root.name
    except IndexError:
        design_dir_name, preproc, task = root.name, "", ""

    cfg = Path(args.configs) if args.configs else None
    models = load_yaml(cfg / "glm_models.yml") if cfg else {}
    confsets = load_yaml(cfg / "confound_sets.yml") if cfg else {}
    known_models = (models.get("models") or {})
    known_csets = (confsets.get("confound_sets") or confsets or {})
    model_name, confset_name = split_design_name(design_dir_name, known_models, known_csets)

    design_label = f"{design_dir_name} / {preproc} / {task}"
    stamp = datetime.now().strftime("%Y-%m-%d %H:%M")
    stampdir = datetime.now().strftime("%Y%m%d-%H%M")

    out_root = Path(args.out) if args.out else root.parents[3] / "QC" / "design_qc"
    out_dir = out_root / f"{design_dir_name}__{preproc}" / stampdir
    out_dir.mkdir(parents=True, exist_ok=True)

    found = discover_runs(root, args.subjects, args.runs, args.from_fsf)
    if not found:
        sys.exit(f"no designs found under {root} "
                 f"(looked for sub-*/run-*/{'design.fsf' if args.from_fsf else 'run-*.feat/design.mat'})")

    print(f"design      : {design_label}")
    print(f"model       : {model_name or '(unmatched)'}")
    print(f"confound set: {confset_name or '(unmatched)'}")
    print(f"runs found  : {len(found)}")
    print(f"output      : {out_dir}\n")

    results, rows = [], []
    with tempfile.TemporaryDirectory() as tmp:
        for subject, run, path, fsf in found:
            q = process_run(subject, run, path, fsf, design_label, models, confsets,
                            model_name, confset_name, thr, args, Path(tmp))
            results.append(q)
            (out_dir / f"{subject}_{run}.html").write_text(
                per_run_html(q, design_label, stamp))
            row = dict(subject=subject, run=run, design=design_dir_name,
                       preproc=preproc, worst=q.worst, ok=q.ok, error=q.error)
            row.update({k: v for k, v in q.metrics.items()})
            row["fails"] = "; ".join(f.code for f in q.findings if f.severity == "FAIL")
            row["warns"] = "; ".join(f.code for f in q.findings if f.severity == "WARN")
            rows.append(row)
            print(f"  {subject:10s} {run:8s} {q.worst:5s} "
                  f"{'' if q.ok else q.error}")

    # efficiency outliers, which only make sense once every run is in
    df = pd.DataFrame(rows)
    for col in [c for c in df.columns if c.startswith("eff::")]:
        v = pd.to_numeric(df[col], errors="coerce")
        if v.notna().sum() >= 5 and v.std(ddof=0) > 0:
            z = (v - v.mean()) / v.std(ddof=0)
            df[col + "::z"] = z
            for q, zz in zip(results, z):
                if np.isfinite(zz) and abs(zz) >= thr["eff_z_fail"]:
                    q.findings.append(Finding("FAIL", "efficiency_outlier",
                        f"{col[5:]} efficiency is {zz:+.1f} SD from the group", zz))
                elif np.isfinite(zz) and abs(zz) >= thr["eff_z_warn"]:
                    q.findings.append(Finding("WARN", "efficiency_outlier",
                        f"{col[5:]} efficiency is {zz:+.1f} SD from the group", zz))

    df.to_csv(out_dir / "design_qc.tsv", sep="\t", index=False)
    (out_dir / "group_report.html").write_text(
        group_html(results, design_label, stamp, thr))

    latest = out_root / f"{design_dir_name}__{preproc}" / "latest.html"
    try:
        if latest.is_symlink() or latest.exists():
            latest.unlink()
        latest.symlink_to(out_dir / "group_report.html")
    except OSError:
        pass

    n_fail = sum(1 for q in results if q.worst == "FAIL")
    n_warn = sum(1 for q in results if q.worst == "WARN")
    print(f"\n{len(results)} run(s): {n_fail} FAIL, {n_warn} WARN")
    print(f"report: {out_dir / 'group_report.html'}")
    print(f"table : {out_dir / 'design_qc.tsv'}")


if __name__ == "__main__":
    main()
