# Tiger – Gambling task GLM specification

Source: the study preregistration, sections "fMRI general linear models" and "Neurobiological craving signature – Trial-wise model".
Scope: first-level and group-level GLMs only. Preprocessing pipelines are out of scope; the input is the preprocessed, optimally combined BOLD in MNI152NLin2009cAsym 2 mm space from whichever pipeline is selected.


---

## 1. Task structure (what the events come from)

- 3 runs per participant (themes: Football, Pirates, Egypt), 51 trials per run, 153 total. Theme order counterbalanced.
- Each trial: fixation (jittered 1–8 s) → cue (gamble wheel, 3 s) → choice (self-paced) → if accepted: spin (0–4 s, participant can stop it; auto-resolves at 4 s) → outcome (3 s) → total earnings (1.5 s). If rejected: straight to next trial.
- Excitement and frustration ratings every 3rd trial (17 per run each); control rating every 25th trial (2 per run).
- Pre-theme baseline ratings were collected outside the scanner, so they are not events in any run.
- Acquisition: TR = 1.5 s.

## 2. Gamble variables used as parametric modulators

| Variable | Definition |
|---|---|
| EV | Expected value of the 3-outcome gamble: Σ pᵢ mᵢ |
| Variance | Σ pᵢ (mᵢ − EV)² |
| Skew (signed) | Skewness of the gamble, standardised across the candidate pool (as used to build the task; range ≈ −1 to 1) |
| \|Skew\| | Absolute value of Skew (GLM 3 only) |
| Loss probability (PL) | Sum of the probabilities of the gamble's negative outcomes |
| Latent mood (Eₜ) | Trial-wise latent excitement from the latent-state model (computed upstream, not in the GLM code). Taken at the cue of trial t, i.e. after the outcome of trial t − 1 |
| Outcome (signed) | Amount won or lost on the trial (accepted trials only) |
| \|Outcome\| | Absolute amount won or lost (GLM 6 only) |
| Excitement / Frustration / Control score | Rating given on that screen (1–5, 0.5 steps) |

## 3. Table 1 – Event dictionary (identical in all models)

| Event | Onset defined by | Screen duration | Modelled as | Present on | N per run |
|---|---|---|---|---|---|
| Fixation | end of previous trial | 1–8 s (jittered) | not modelled, implicit baseline | all trials | 51 |
| Cue | gamble wheel appears | 3 s | 3 s boxcar | all trials | 51 |
| Choice | cue + 3 s | self-paced (RT) | boxcar = RT | all trials | 51 |
| Spin | button press | 0–4 s (participant-controlled) | boxcar = spin duration | accepted only | depends on participant |
| Outcome | wheel stops | 3 s | 3 s boxcar | accepted only | depends on participant |
| Total earnings | total earnings appear | 1.5 s | 1.5 s boxcar | accepted only | depends on participant |
| Excitement rating | scale appears | 3.5 s | 3.5 s boxcar | every 3rd trial | 17 |
| Frustration rating | scale appears | 3.5 s | 3.5 s boxcar | every 3rd trial | 17 |
| Control rating | scale appears | 3.5 s | 3.5 s boxcar | every 25th trial | 2 |
| Nuisance | — | — | see §6 | — | — |

Rules:
- Each event is modelled at its actual duration (Mumford et al., 2025).
- Every parametric modulator is accompanied by the constant regressor of the same event (same onsets, same durations).
- The three rating screens are separate events, each with its own constant and its own modulator carrying the score given on that screen.

## 4. Table 2 – Model × regressor matrix

● = constant regressor at that event · PM = parametric modulator · ×2 = event split into two onset regressors, each modulator estimated within each · — = not in this model

| Regressor | GLM 1 | GLM 2 | GLM 3 | GLM 4 | GLM 5 | GLM 6 |
|---|---|---|---|---|---|---|
| *Status* | **Confirmatory** | **Control** | **Confirmatory** | **Confirmatory** | **Exploratory** | **Exploratory** |
| Cue (constant) | ● | ● | ● ×2 (skew sign) | ● | ● ×2 (choice) | ● |
| · EV | PM | PM | PM ×2 | PM | PM ×2 | PM |
| · Variance | PM | PM | PM ×2 | PM | PM ×2 | PM |
| · Skew (signed) | PM | PM | — | PM | PM ×2 | PM |
| · \|Skew\| | — | — | PM ×2 | — | — | — |
| · Loss probability | PM | — | PM ×2 | PM | PM ×2 | PM |
| · Latent mood | — | — | — | PM | — | — |
| Choice (boxcar = RT) | ● | ● | ● | ● | ● | ● |
| Spin (constant) | ● | ● | ● | ● | ● | ● |
| Outcome (constant) | ● | ● | ● | ● | ● | ● ×2 (valence) |
| · Outcome (signed) | PM | PM | PM | PM | PM | — |
| · \|Outcome\| | — | — | — | — | — | PM ×2 |
| Total earnings feedback | ● | ● | ● | ● | ● | ● |
| Excitement screen | ● | ● | ● | ● | ● | ● |
| · Excitement score | PM | PM | PM | PM | PM | PM |
| Frustration screen | ● | ● | ● | ● | ● | ● |
| · Frustration score | PM | PM | PM | PM | PM | PM |
| Control screen | ● | ● | ● | ● | ● | ● |
| · Control score | PM | PM | PM | PM | PM | PM |
| Nuisance (§6) | ● | ● | ● | ● | ● | ● |

Splits:
- GLM 3: cue split by skew sign (positive / negative).
- GLM 5: cue split by choice (accepted / rejected).
- GLM 6: outcome split by valence (win / loss).

Regressors not listed among a model's contrasts are included to account for task-evoked variance and are not tested.

## 5. Modelling settings (all first-level models)

- Software: FSL FEAT.
- Spatial smoothing: Gaussian kernel, 5 mm FWHM, applied before model fitting.
- High-pass temporal filter: 50 s cutoff, applied to both data and design matrix.
- No low-pass filtering.
- Autocorrelation: FILM prewhitening, default local autocorrelation estimate.
- HRF: double-gamma for all task events.
- Temporal derivatives: none, in any model (GLM 1–6 and the trial-wise model).
- Parametric modulators: mean-centred within run. For split events, mean-centred within each half of the split, within run.

## 6. Nuisance regressors (entered in the same first-level model as task regressors)

Depends on the pipeline carried forward:
- **Option 1 (Robust-tedana):**
  - 12 motion regressors (6 rigid-body realignment parameters and their temporal derivatives)
  - time series of tedana components classified as non-BOLD, orthogonalised with respect to the time series of the components classified as BOLD
  - first 5 components of the combined WM + CSF aCompCor decomposition (fMRIPrep)
- **Option 2 (fMRIPrep optimal combination only):**
  - 12 motion regressors
  - first 5 combined WM + CSF aCompCor components

No volumes are censored. Nuisance regressors are not convolved. They are entered in one step together with the task regressors; they are not regressed out of the data beforehand.

## 7. Contrasts

All first-level contrasts below are taken to the group level and tested **two-tailed**: positive and negative contrasts are both run at the group level, corrected across the two directions.

### GLM 1 – Moment encoding at the cue (confirmatory)
Question: is each statistical moment encoded at the cue, independently of the other two and of loss probability, and does the outcome response scale with the signed outcome?

| Contrast | Weights |
|---|---|
| EV | +1 cue·EV |
| Variance | +1 cue·Variance |
| Skew | +1 cue·Skew |
| Loss probability | +1 cue·PL |
| Signed outcome | +1 outcome·Outcome(signed) |

### GLM 2 – Moment encoding without loss probability (control)
Same as GLM 1 with loss probability removed from the cue modulators. Its purpose is comparison with GLM 1.

| Contrast | Weights |
|---|---|
| Skew | +1 cue·Skew |

### GLM 3 – Moments split by skew sign, with loss probability (confirmatory)
Question: are positively and negatively skewed gambles encoded differently once loss probability is accounted for?

| Contrast | Weights |
|---|---|
| \|Skew\| slope, positive-skew gambles | +1 cue_pos·\|Skew\| |
| \|Skew\| slope, negative-skew gambles | +1 cue_neg·\|Skew\| |

Note: within negative-skew gambles, larger |Skew| means more negatively skewed.

### GLM 4 – Latent mood (confirmatory)
Question: what are the neural correlates of latent mood?

| Contrast | Weights |
|---|---|
| Latent mood | +1 cue·Latent mood |

### GLM 5 – Moments split by choice (exploratory)
Question: is gamble value encoded the same way on accepted and rejected trials?

| Contrast | Weights |
|---|---|
| EV × choice | +1 cue_acc·EV, −1 cue_rej·EV |
| Variance × choice | +1 cue_acc·Variance, −1 cue_rej·Variance |
| Skew × choice | +1 cue_acc·Skew, −1 cue_rej·Skew |
| Loss probability × choice | +1 cue_acc·PL, −1 cue_rej·PL |
| Accept vs reject (cue constant) | +1 cue_acc, −1 cue_rej |

### GLM 6 – Outcome split by valence (exploratory)
Question: does the outcome response differ between wins and losses, and does it scale with the amount won or lost within each?
The cue-phase regressors are as in GLM 1 and can be tested with the same contrasts.

| Contrast | Weights |
|---|---|
| Win vs loss | +1 outcome_win, −1 outcome_loss |
| \|Outcome\| within wins | +1 outcome_win·\|Outcome\| |
| \|Outcome\| within losses | +1 outcome_loss·\|Outcome\| |

## 8. Inclusion and estimability rules

- **GLM 5:** participant included only if they accepted ≥ 10 and rejected ≥ 10 gambles across the 153 trials. Otherwise they are excluded from the group-level analysis of GLM 5 only.
- **GLM 6:** participant included only if they won ≥ 10 and lost ≥ 10 gambles across the 153 trials. Otherwise they are excluded from GLM 6 only.
- **Ratings:** for each rating type, participants whose rating SD is below the 5th percentile of the group distribution are excluded from analyses involving that rating. For the GLMs this means GLM 4, since latent mood is derived from excitement ratings.
- **Zero-variance modulators:** if a rating modulator (excitement, frustration or control score) has zero variance within a run, that column is dropped from the design for that run. The run is kept.
- **Rank deficiency:** record FEAT's rank-deficiency warning for every run, and report it rather than exclude on it. If a design is genuinely singular, so that a contrast of interest is not estimable, that run is not estimated for that model and is reported with its cause. Other models for the same run are unaffected.
- **Split models, per run:** a participant can pass the whole-task 10-trial rule but still have an empty or near-empty cell in one run. If a contrast of interest is then not estimable in that run, the rank-deficiency rule above applies: the run is not estimated for that model, and the participant's remaining runs are combined.
- **Runs:** runs excluded at quality control are dropped from all models. The remaining runs are combined in the fixed-effects step.

## 9. Trial-wise model (input to the craving signature)

- Based on GLM 1, with one change: the cue constant and its four modulators (EV, Variance, Skew, PL) are replaced by **one regressor per trial** (51 per run), each a 3 s boxcar at cue onset.
- All other regressors (choice, spin, outcome + signed outcome, total earnings, the three rating screens + scores) and the nuisance block are as in GLM 1.
- Each event is modelled at its actual duration. No temporal derivatives.
- Each trial regressor gets its own contrast (+1 on that trial, 0 elsewhere), giving one parameter-estimate map per trial (153 per participant).
- Same smoothing, filtering and prewhitening as §5.



## 12. Existing code to plug into (context for implementation)

```
PROJECT_ROOT=$TIGER_ROOT
${PROJECT_ROOT}/code/04_glm/00_configs/glm_models.yml
${PROJECT_ROOT}/code/04_glm/00_configs/confound_sets.yml
${PROJECT_ROOT}/code/04_glm/00_configs/template_level1_gambling.fsf
${PROJECT_ROOT}/code/04_glm/01_regressors/make_regressors_from_yaml.R
${PROJECT_ROOT}/code/04_glm/03_designs/create_fsf_from_yaml.R
${PROJECT_ROOT}/code/04_glm/03_designs/run_all_subjects.R
${PROJECT_ROOT}/code/04_glm/04_execution/feat/plan_feat_runs.py
${PROJECT_ROOT}/code/04_glm/04_execution/feat/submit_feat_array.sh
Outputs: ${PROJECT_ROOT}/GLMs/gambling_task/{regressors,confounds,feats}/
```

Implementation notes (not part of the preregistration):
- The input data are already preprocessed and in MNI space. In FEAT pre-stats, turn off motion correction, slice-timing, BET and registration. Keep spatial smoothing (5 mm) and the high-pass filter (50 s).
- To give FEAT's higher-level analysis the registration it expects, use the standard workaround: an identity `example_func2standard.mat` and a reg/standard image matching the data.