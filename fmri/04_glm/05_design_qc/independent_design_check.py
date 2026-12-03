#!/usr/bin/env python3
"""Independent check of the tiger first-level designs.

Re-derives every EV from the raw behavioural CSV using the spec (tiger_glm_spec.md)
as written -- no code shared with make_regressors_from_yaml.R -- and compares with:
  * the EV files the designs point at (onset, duration, amplitude),
  * the design.fsf settings,
  * the contrast rows feat_model builds from the fsf,
  * the confound file (vs fMRIPrep confounds, and tedana orthogonality for Option 1),
  * npts vs BOLD dim4 and confound rows.
"""
import glob, re, subprocess, sys, tempfile, os
from pathlib import Path
import numpy as np, pandas as pd

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

BASE = Path(f"{TIGER_ROOT}")
SUBJ = sys.argv[1].split(",") if len(sys.argv) > 1 else ["C01", "C05", "C12", "C28"]
_ALL = {"vanilla": "motion12_acompcor5", "mppca_optcom": "motion12_acompcor5_tedorth"}
OPTS = {k: v for k, v in _ALL.items() if len(sys.argv) < 3 or sys.argv[2] in ("both", k)}
_MODELS_ALL = ["tiger_glm1", "tiger_glm2", "tiger_glm3", "tiger_glm5", "tiger_glm6", "tiger_glm_trialwise_cue"]
# optional 3rd argument: comma list of models (default: all built tiger models)
MODELS = sys.argv[3].split(",") if len(sys.argv) > 3 else _MODELS_ALL
TOL = 1e-3
problems, notes = [], []
counts = dict(ev_files=0, ev_ok=0, designs=0, contrasts=0)

def bad(msg): problems.append(msg)

# ---------------------------------------------------------------- behaviour
# Restarted sessions: BIDS run -> (behavioural file, block within that file).
# Written here from the session timing (block trigger vs BOLD AcquisitionTime),
# NOT read from the pipeline's 00_configs/behav_run_map.tsv, so the check stays
# independent of it. Aborted blocks with no BOLD run are left out.
# Example entry (participant ID and file names are placeholders):
RESTARTS = {
    "CXX": {1: ("CXX_task_isi_fmri_<session-A>.csv", 0),
            2: ("CXX_task_isi_fmri_<session-B>.csv", 0),
            3: ("CXX_task_isi_fmri_<session-B>.csv", 1)},
}

def load_runs(s):
    if s in RESTARTS:
        runs = {}
        for run, (fname, b) in RESTARTS[s].items():
            d = pd.read_csv(BASE / f"data/behavioural/{s}/{fname}", low_memory=False)
            trig = d["background_ready_message.started"].dropna().values
            r = d[d["blocks.thisIndex"] == b].copy()
            r["_t0"] = trig[b]
            runs[run] = r
        return runs
    f = sorted(x for x in glob.glob(str(BASE / f"data/behavioural/{s}/{s}_task_isi_fmri_*.csv"))
               if not os.path.basename(x).startswith("._"))
    assert len(f) == 1, (s, f)
    d = pd.read_csv(f[0], low_memory=False)
    trig = d["background_ready_message.started"].dropna().values
    runs = {}
    for b in (0, 1, 2):
        r = d[d["blocks.thisIndex"] == b].copy()
        r["_t0"] = trig[b]
        runs[b + 1] = r
    return runs

def ev(r, onset_col, dur, val=None, mask=None, center=False, transform=None):
    on = r[onset_col]
    if isinstance(dur, (int, float)):
        du = pd.Series(float(dur), index=r.index)
    elif isinstance(dur, tuple):
        du = r[dur[0]] - r[dur[1]]
    else:
        du = r[dur]
    v = pd.Series(1.0, index=r.index) if val is None else r[val].astype(float)
    keep = on.notna() & du.notna() & v.notna()
    if mask is not None:
        keep &= mask
    on, du, v = on[keep] - r["_t0"].iloc[0], du[keep], v[keep]
    if transform == "sq": v = v ** 2
    if transform == "abs": v = v.abs()
    if center and len(v): v = v - v.mean()
    out = np.column_stack([on.values, du.values, v.values]) if len(v) else np.zeros((0, 3))
    return out[np.argsort(out[:, 0])] if len(out) else out

def loss_prob(r):
    P = r[["prob_high", "prob_medium", "prob_low"]].astype(float).values
    M = r[["reward_probhigh", "reward_probmedium", "reward_problow"]].astype(float).values
    return pd.Series((P * (M < 0)).sum(1), index=r.index)

CUE = "pie_chart_with_values.started"

def cue_block(r, prefix, mask=None, mods=("ev", "variance", "skew", "lossprob"), absskew=False):
    out = {f"{prefix}_constant": ev(r, CUE, 3, mask=mask)}
    for m in mods:
        if m == "ev":       out[f"{prefix}_ev"] = ev(r, CUE, 3, "EV", mask, True)
        if m == "variance": out[f"{prefix}_variance"] = ev(r, CUE, 3, "sd", mask, True, "sq")
        if m == "skew":     out[f"{prefix}_skew"] = ev(r, CUE, 3, "Skew", mask, True)
        if m == "absskew":  out[f"{prefix}_absskew"] = ev(r, CUE, 3, "Skew", mask, True, "abs")
        if m == "lossprob": out[f"{prefix}_lossprob"] = ev(r, CUE, 3, "_lp", mask, True)
    return out

def tail(r, outcome="signed"):
    o = {"choice": ev(r, "choise_gamble.started", "choise_gamble.rt"),
         # spin = button press (choice onset + RT) -> wheel stop (outcome routine)
         "spin": ev(r, "_press", ("backgroung_outcome_routine.started", "_press"))}
    OUT = "animation_outcome_routine.started"
    if outcome == "signed":
        o["outcome_constant"] = ev(r, OUT, 3)
        o["outcome_signed"] = ev(r, OUT, 3, "gainsThisRound", center=True)
    else:
        g = r["gainsThisRound"]
        o["outcome_win_constant"] = ev(r, OUT, 3, mask=g > 0)
        o["outcome_win_absoutcome"] = ev(r, OUT, 3, "gainsThisRound", g > 0, True, "abs")
        o["outcome_loss_constant"] = ev(r, OUT, 3, mask=g < 0)
        o["outcome_loss_absoutcome"] = ev(r, OUT, 3, "gainsThisRound", g < 0, True, "abs")
    o["total_earnings"] = ev(r, "feedback_total_outcome.started", 1.5)
    o["total_gains"] = ev(r, "feedback_total_outcome.started", 1.5, "gainsTotal", center=True)
    for name, col, rating in [("excitement", "background_excitement_routine.started", "Excitement_Rating"),
                              ("frustration", "background_frustration_routine.started", "frustration_Rating"),
                              ("control", "background_control_routine.started", "contrlo_Rating")]:
        o[f"{name}_constant"] = ev(r, col, 3.5)
        o[f"{name}_score"] = ev(r, col, 3.5, rating, center=True)
    return o

def expected(model, r):
    r = r.copy(); r["_lp"] = loss_prob(r)
    r["_press"] = r["choise_gamble.started"] + r["choise_gamble.rt"]
    if model == "tiger_glm1":
        e = cue_block(r, "cue"); e.update(tail(r))
        con = {"glm1_ev": {"cue_ev": 1}, "glm1_variance": {"cue_variance": 1}, "glm1_skew": {"cue_skew": 1},
               "glm1_lossprob": {"cue_lossprob": 1}, "glm1_outcome": {"outcome_signed": 1},
               "glm1_totalgains": {"total_gains": 1}}
    elif model == "tiger_glm2":
        e = cue_block(r, "cue", mods=("ev", "variance", "skew")); e.update(tail(r))
        con = {"glm2_skew": {"cue_skew": 1}}
    elif model == "tiger_glm3":
        sk = r["Skew"]
        e = cue_block(r, "cue_skewpos", sk >= 0, ("ev", "variance", "absskew", "lossprob"))
        e.update(cue_block(r, "cue_skewneg", sk < 0, ("ev", "variance", "absskew", "lossprob")))
        e.update(tail(r))
        con = {"glm3_absskew_pos": {"cue_skewpos_absskew": 1}, "glm3_absskew_neg": {"cue_skewneg_absskew": 1}}
    elif model == "tiger_glm5":
        g = r["gamble_or_not"]
        e = cue_block(r, "cue_accept", g == 1); e.update(cue_block(r, "cue_reject", g == 0)); e.update(tail(r))
        con = {f"glm5_{m}_acc_gt_rej": {f"cue_accept_{m}": 1, f"cue_reject_{m}": -1} for m in ("ev", "variance", "skew", "lossprob")}
        con["glm5_cue_acc_gt_rej"] = {"cue_accept_constant": 1, "cue_reject_constant": -1}
    elif model == "tiger_glm6":
        e = cue_block(r, "cue"); e.update(tail(r, outcome="valence"))
        con = {"glm6_win_gt_loss": {"outcome_win_constant": 1, "outcome_loss_constant": -1},
               "glm6_absoutcome_win": {"outcome_win_absoutcome": 1}, "glm6_absoutcome_loss": {"outcome_loss_absoutcome": 1},
               "glm6_ev": {"cue_ev": 1}, "glm6_variance": {"cue_variance": 1}, "glm6_skew": {"cue_skew": 1},
               "glm6_lossprob": {"cue_lossprob": 1}}
    elif model == "tiger_glm_trialwise_cue":
        c = ev(r, CUE, 3)
        e = {f"cue_trial_{k:03d}": c[k - 1:k] for k in range(1, len(c) + 1)}
        e.update(tail(r)); con = None
    return e, con

def degenerate(name, a):
    """Spec: rating modulators with zero variance are dropped; other EVs with no
    usable events/variance are left out (README decision 6)."""
    if len(a) == 0: return True
    is_pm = not np.allclose(a[:, 2], 1.0)
    return is_pm and np.allclose(a[:, 2], 0.0)

# ---------------------------------------------------------------- fsf / feat_model
def parse_fsf(p):
    t = Path(p).read_text()
    g = lambda k: (re.search(rf'^set fmri\({re.escape(k)}\) (.*)$', t, re.M) or [None, None])[1]
    titles = dict((int(a), b) for a, b in re.findall(r'^set fmri\(evtitle(\d+)\) "(.*)"', t, re.M))
    customs = dict((int(a), b) for a, b in re.findall(r'^set fmri\(custom(\d+)\) "(.*)"', t, re.M))
    derivs = re.findall(r'^set fmri\(deriv_yn\d+\) (\d)', t, re.M)
    convolve = set(re.findall(r'^set fmri\(convolve\d+\) (\d)', t, re.M))
    ortho = set(re.findall(r'^set fmri\(ortho\d+\.\d+\) (\d)', t, re.M))
    bold = re.search(r'^set feat_files\(1\) "(.*)"', t, re.M)[1]
    conf = re.search(r'^set confoundev_files\(1\) "(.*)"', t, re.M)[1]
    return dict(get=g, titles=titles, customs=customs, derivs=derivs, convolve=convolve,
                ortho=ortho, bold=bold, conf=conf)

def feat_model_con(fsf, conf):
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "design.fsf").write_text(Path(fsf).read_text())
        subprocess.run(["feat_model", f"{tmp}/design", conf], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        L = Path(tmp, "design.con").read_text().splitlines()
        names = dict((int(a), b.strip()) for a, b in (re.match(r"/ContrastName(\d+)\s+(.*)", l).groups()
                     for l in L if l.startswith("/ContrastName")))
        i = L.index("/Matrix"); C = np.loadtxt(L[i + 1:], ndmin=2)
        M = Path(tmp, "design.mat").read_text().splitlines(); j = M.index("/Matrix")
        X = np.loadtxt(M[j + 1:], ndmin=2)
    return [names[k + 1] for k in range(C.shape[0])], C, X

def fslval(p, k):
    return int(subprocess.check_output(["fslval", p, k], text=True).strip())

# ---------------------------------------------------------------- main loop
for s in SUBJ:
    runs = load_runs(s)
    for pipe, cs in OPTS.items():
        for model in MODELS:
            for rn, r in runs.items():
                run = f"run-0{rn}"
                rdir = BASE / f"GLMs/gambling_task/feats/{model}_{cs}/{pipe}/SkewedGambling/sub-{s}/{run}"
                exp, con = expected(model, r)
                keep = {k: v for k, v in exp.items() if not degenerate(k, v)}
                omitted = sorted(set(exp) - set(keep))
                # contrasts that need an omitted EV -> run must be NOT_ESTIMATED by the design stage
                needs_omitted = con and any(any(e in omitted for e in w) for w in con.values())
                fsf = rdir / "design.fsf"
                if needs_omitted:
                    if fsf.exists() or not (rdir / "NOT_ESTIMATED.txt").exists():
                        bad(f"{s} {pipe} {model} {run}: expected NOT_ESTIMATED (omitted {omitted}) but design present/marker missing")
                    else:
                        notes.append(f"{s} {pipe} {model} {run}: NOT_ESTIMATED as expected (empty: {[o for o in omitted if 'reject' in o or 'loss' in o]})")
                    continue
                if not fsf.exists():
                    bad(f"{s} {pipe} {model} {run}: no design.fsf"); continue
                counts["designs"] += 1
                F = parse_fsf(fsf)
                g = F["get"]
                # --- settings (spec section 5 + implementation notes)
                want = {"tr": "1.500000", "smooth": "5.000", "temphp_yn": "1", "paradigm_hp": "50", "templp_yn": "0",
                        "prewhiten_yn": "1", "mc": "0", "st": "0", "bet_yn": "0", "regstandard_yn": "0",
                        "confoundevs": "1", "motionevs": "0", "level": "1", "analysis": "7"}
                for k, v in want.items():
                    if g(k) != v: bad(f"{s} {pipe} {model} {run}: fsf {k}={g(k)} expected {v}")
                if set(F["derivs"]) != {"0"}: bad(f"{s} {pipe} {model} {run}: temporal derivative on")
                if F["convolve"] != {"3"}: bad(f"{s} {pipe} {model} {run}: HRF not double-gamma {F['convolve']}")
                if F["ortho"] != {"0"}: bad(f"{s} {pipe} {model} {run}: orthogonalisation on")
                # --- EV set and content
                titles = [F["titles"][k] for k in sorted(F["titles"])]
                names = [re.sub(r"^EV\d+_cue_trial_trial(\d+)$", r"cue_trial_\1", t) for t in titles]
                if model == "tiger_glm_trialwise_cue":
                    # trial files are named by TRUE trial number; expected keys by position -> compare as ordered list
                    exp_trials = [k for k in keep if k.startswith("cue_trial_")]
                    got_trials = [n for n in names if n.startswith("cue_trial_")]
                    if len(exp_trials) != len(got_trials): bad(f"{s} {pipe} {model} {run}: {len(got_trials)} trial EVs, expected {len(exp_trials)}")
                    names = [n if not n.startswith("cue_trial_") else exp_trials[got_trials.index(n)] for n in names]
                if sorted(names) != sorted(keep):
                    bad(f"{s} {pipe} {model} {run}: EV set differs. missing {sorted(set(keep)-set(names))} extra {sorted(set(names)-set(keep))}")
                for k, n in zip(sorted(F["titles"]), names):
                    path = F["customs"][k]
                    a = np.loadtxt(path, ndmin=2) if os.path.getsize(path) else np.zeros((0, 3))
                    a = a[np.argsort(a[:, 0])] if len(a) else a
                    e = keep.get(n)
                    counts["ev_files"] += 1
                    if e is None: continue
                    if a.shape != e.shape or not np.allclose(a, e, atol=TOL):
                        bad(f"{s} {pipe} {model} {run}: EV {n} differs from raw-data derivation ({path})")
                    else:
                        counts["ev_ok"] += 1
                # --- timing sanity
                npts = int(g("npts"))
                last = max(v[:, 0].max() + v[:, 1].max() for v in keep.values() if len(v))
                first = min(v[:, 0].min() for v in keep.values() if len(v))
                if first < 0 or last > npts * 1.5: bad(f"{s} {pipe} {model} {run}: events outside the scan (first {first:.1f}s, last end {last:.1f}s, scan {npts*1.5:.0f}s)")
                # --- BOLD / confounds
                if not Path(F["bold"]).exists(): bad(f"{s} {pipe} {model} {run}: BOLD missing")
                elif rn == 1 and model == "tiger_glm1":
                    if fslval(F["bold"], "dim4") != npts: bad(f"{s} {pipe} {run}: npts != BOLD dim4")
                    if "space-MNI152NLin2009cAsym" not in F["bold"]: bad(f"{s} {pipe}: BOLD not in MNI152NLin2009cAsym")
                    if pipe == "mppca_optcom" and "bids_mppca_denoised/derivatives/fmriprep_me" not in F["bold"]: bad(f"{s}: Option 1 BOLD path {F['bold']}")
                    if pipe == "vanilla" and "fmriprep_vanilla" not in F["bold"]: bad(f"{s}: Option 2 BOLD path {F['bold']}")
                if rn and model == "tiger_glm1":
                    C = np.loadtxt(F["conf"], ndmin=2)
                    if C.shape[0] != npts: bad(f"{s} {pipe} {run}: confound rows {C.shape[0]} != npts {npts}")
                    deriv = "data/bids_mppca_denoised/derivatives/fmriprep_me" if pipe == "mppca_optcom" else "data/bids/derivatives/fmriprep_vanilla"
                    fp = pd.read_csv(BASE / deriv / f"sub-{s}/ses-S01/func/sub-{s}_ses-S01_task-SkewedGambling_{run}_desc-confounds_timeseries.tsv", sep="\t")
                    cols = [f"{a}_{x}{d}" for a in ("trans", "rot") for d in ("", "_derivative1") for x in "xyz"]
                    cols = [c for c in ["trans_x","trans_y","trans_z","trans_x_derivative1","trans_y_derivative1","trans_z_derivative1",
                                        "rot_x","rot_y","rot_z","rot_x_derivative1","rot_y_derivative1","rot_z_derivative1"]] + [f"a_comp_cor_0{i}" for i in range(5)]
                    ref = fp[cols].fillna(0).values
                    if not np.allclose(C[:, :17], ref, atol=1e-5): bad(f"{s} {pipe} {run}: first 17 confound columns != fMRIPrep 12 motion + a_comp_cor_00-04")
                    if pipe == "vanilla" and C.shape[1] != 17: bad(f"{s} {pipe} {run}: {C.shape[1]} confound columns, expected 17")
                    if pipe == "mppca_optcom":
                        tdir = BASE / f"data/bids_mppca_denoised/derivatives/tedana/sub-{s}/ses-S01/sub-{s}_ses-S01_task-SkewedGambling_{run}"
                        mix = pd.read_csv(tdir / "desc-ICA_mixing.tsv", sep="\t"); met = pd.read_csv(tdir / "desc-tedana_metrics.tsv", sep="\t")
                        acc = met.Component[met.classification == "accepted"].tolist(); rej = met.Component[met.classification == "rejected"].tolist()
                        R = C[:, 17:]
                        if R.shape[1] != len(rej): bad(f"{s} {run}: {R.shape[1]} tedana columns, {len(rej)} rejected components")
                        A = mix[acc].values; A = A - A.mean(0); Rc = R - R.mean(0)
                        r_max = np.abs((A / np.linalg.norm(A, axis=0)).T @ (Rc / np.linalg.norm(Rc, axis=0))).max()
                        if r_max > 1e-6: bad(f"{s} {run}: tedana columns not orthogonal to accepted (max |r| {r_max:.2e})")
                        notes.append(f"{s} {run} Option 1: {len(rej)} rejected (orthogonalised, max |r| vs {len(acc)} accepted = {r_max:.1e})")
                # --- contrasts as FSL builds them
                if con is not None or model == "tiger_glm_trialwise_cue":
                    cn, Cm, X = feat_model_con(fsf, F["conf"])
                    if model == "tiger_glm_trialwise_cue":
                        ntr = sum(1 for n in names if n.startswith("cue_trial_"))
                        ok = len(cn) == ntr and all(np.flatnonzero(Cm[i]).tolist() == [i] and Cm[i, i] == 1 for i in range(ntr))
                        if not ok: bad(f"{s} {pipe} {model} {run}: trial contrasts are not one +1 per trial EV")
                        counts["contrasts"] += len(cn)
                    else:
                        if cn != list(con): bad(f"{s} {pipe} {model} {run}: contrast names/order {cn} != {list(con)}")
                        for i, c in enumerate(cn):
                            w = np.zeros(Cm.shape[1])
                            for evn, wt in con.get(c, {}).items(): w[names.index(evn)] = wt
                            if not np.allclose(Cm[i], w): bad(f"{s} {pipe} {model} {run}: contrast {c} weights wrong")
                            counts["contrasts"] += 1
                    if X.shape[1] != len(names) + np.loadtxt(F["conf"], ndmin=2).shape[1]:
                        bad(f"{s} {pipe} {model} {run}: design.mat has {X.shape[1]} columns")

print("checked:", counts)
print(f"\nPROBLEMS ({len(problems)}):")
for p in problems: print("  " + p)
print(f"\nnotes ({len(notes)}):")
for n in sorted(set(notes))[:40]: print("  " + n)
