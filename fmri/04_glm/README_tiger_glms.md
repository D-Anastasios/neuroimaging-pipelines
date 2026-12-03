# Tiger preregistered first-level GLMs

This README covers the first-level GLMs for the gambling task (`SkewedGambling`) as preregistered in `tiger_glm_spec.md`, how to run them, and the places where the implementation had to decide something the spec leaves open.

**Scope:** first level only, controls only, pipeline Options 1 and 2. Fixed effects across runs and the FLAME 1 group step are not built yet (see [Deferred](#deferred)).

---

## Models

| Model | Spec | Status | Contrasts (cope order) |
|---|---|---|---|
| `tiger_glm1` | GLM 1, moments at the cue | confirmatory | 1 `glm1_ev`, 2 `glm1_variance`, 3 `glm1_skew`, 4 `glm1_lossprob`, 5 `glm1_outcome`, 6 `glm1_totalgains` (not preregistered) |
| `tiger_glm2` | GLM 2, as GLM 1 without loss probability | control | 1 `glm2_skew` |
| `tiger_glm3` | GLM 3, cue split by skew sign | confirmatory | 1 `glm3_absskew_pos`, 2 `glm3_absskew_neg` |
| `tiger_glm4` | GLM 4, latent mood | confirmatory | 1 `glm4_latentmood` |
| `tiger_glm5` | GLM 5, cue split by choice | exploratory | 1 `glm5_ev_acc_gt_rej`, 2 `glm5_variance_acc_gt_rej`, 3 `glm5_skew_acc_gt_rej`, 4 `glm5_lossprob_acc_gt_rej`, 5 `glm5_cue_acc_gt_rej` |
| `tiger_glm6` | GLM 6, outcome split by valence | exploratory | 1 `glm6_win_gt_loss`, 2 `glm6_absoutcome_win`, 3 `glm6_absoutcome_loss`, then the GLM 1 cue contrasts: 4 `glm6_ev`, 5 `glm6_variance`, 6 `glm6_skew`, 7 `glm6_lossprob` |
| `tiger_glm_trialwise_cue` | §9 trial-wise model | input to the craving signature | one contrast per trial: cope *k* = *k*-th trial of the run (see `trialwise_index.tsv`) |

Every contrast is a single +1 (or +1/−1) on the regressor named in the spec. Only these named contrasts are emitted, so cope *N* means the same thing in every run, even when a rating modulator was dropped from one run.

### Events (identical in all models; spec §3)

| Event | Onset column | Duration | Present on |
|---|---|---|---|
| Cue | `pie_chart_with_values.started` | 3 s | all trials |
| Choice | `choise_gamble.started` | `choise_gamble.rt` | all trials |
| Spin | button press: `choice_press` = `choise_gamble.started + choise_gamble.rt` | `backgroung_outcome_routine.started − choice_press` (press → wheel stop; the wheel appears ~0.7 s after the press) | accepted |
| Outcome | `animation_outcome_routine.started` | 3 s | accepted |
| Total earnings | `feedback_total_outcome.started` | 1.5 s | accepted (constant + total-gains PM) |
| Excitement / frustration / control screen | `background_{excitement,frustration,control}_routine.started` | 3.5 s | every 3rd / 3rd / 25th trial |

### Parametric modulators

- **Centring.** Every modulator is mean-centred within run, on the events actually in the regressor. For split events (GLM 3, 5, 6) it is centred within each half.
- **Constants.** Each modulator has a constant at the same onset and duration.
- **Sources:**

| Modulator | Source |
|---|---|
| EV | `EV` column |
| Variance | `sd`² (`value: sd, transform: square`): the task's own `sd` column squared, as in the earlier models |
| Skew | `Skew` column (already standardised by the task) |
| \|Skew\| | `abs(Skew)` |
| Loss probability | derived: Σ `prob_*` over the outcomes whose `reward_prob*` < 0 |
| Latent mood | `latent_mood` from the latent-mood file (see [Inputs](#inputs-you-provide)) |
| Outcome (signed) | `gainsThisRound` |
| \|Outcome\| | `abs(gainsThisRound)` |
| Total gains | `gainsTotal` on the total-earnings screen (accepted trials); every model; **not preregistered** |
| Rating scores | `Excitement_Rating`, `frustration_Rating`, `contrlo_Rating` on the rating-screen rows |

### FEAT settings (spec §5; defaults in `utils/glm_settings.R`)

- 5 mm smoothing; 50 s high-pass on data and design. FEAT also filters the confound EVs; this was checked on a built `design.mat`.
- No low-pass. FILM prewhitening. Double-gamma HRF.
- No temporal derivatives.
- No motion correction, slice timing, BET or registration in FEAT. The data are already preprocessed in MNI152NLin2009cAsym.
- Nuisance regressors go in the same model, unconvolved, with no scrubbing.
- No first-level post-stats (thresholding), because they're not needed for the parameter estimates.

A model can override any of these with an `fsl:` block in `glm_models.yml`. The legacy models (`glm01_*`, `sanity_check`, `decoding_*`) carry `fsl: *legacy_fsl` and rebuild exactly as before.

### Nuisance sets (spec §6; `confound_sets.yml`)

| Option | Pipeline | Confound set | Columns |
|---|---|---|---|
| 1 | `mppca_optcom`: MPPCA + fMRIPrep-ME optimally combined | `motion12_acompcor5_tedorth` | 12 motion + 5 combined WM+CSF aCompCor + tedana rejected components orthogonalised against the accepted ones (`add_tedana_rejected.py`) |
| 2 | `vanilla` fMRIPrep | `motion12_acompcor5` | 12 motion + 5 combined WM+CSF aCompCor |

---

## Running it

Everything is driven by `00_configs/tiger_basic_glms_craving.yml`: models, sample, options, and the input files. One stage runs per call:

```bash
cd $TIGER_ROOT/code/04_glm

# 1. regressors (once), confounds (per option), designs + estimability gate + design QC
bash submit_tiger_glms.sh --stage build                 # both options, all controls
bash submit_tiger_glms.sh --stage status                # when the jobs are done

#    inspect design QC: QC/design_qc/<model>_<confset>__<pipeline>/latest.html

# 2. FEAT, one array per option x model
bash submit_tiger_glms.sh --stage level1 [--max-concurrent 40]
bash submit_tiger_glms.sh --stage status
```

| Flag | Effect |
|---|---|
| `--option 1\|2\|both` | which pipeline option(s) |
| `--models tiger_glm1,tiger_glm5` | a subset of models |
| `--subjects sub-C28,sub-C05` | a pilot subset instead of the whole sample |
| `--dry-run` | print the `sbatch` lines without submitting |
| `--skip-confounds` | build: confounds already built |
| `--feat-mode skip\|resume\|rerun_failed\|overwrite` | level1: which runs to (re)run |
| `--force` | level1: submit even with `FAIL_CHECK` rows |

The build stage leaves out `tiger_glm4`, with a note, until the latent-mood file exists.

### Inputs you provide

| File | What |
|---|---|
| `data/behavioural_derived/latent_mood/latent_mood.tsv` | Columns `subject` (C01 or sub-C01), `run` (1–3 or run-01), `trial` (1–51 within run), `latent_mood` (Eₜ at the cue of trial t). Needed only by `tiger_glm4`. |
| `00_configs/run_exclusions.tsv` | `subject, run, reason`: runs dropped at QC, from every model. **Empty for now.** |
| `00_configs/behav_run_map.tsv` | Behavioural block → BIDS run for participants whose task is split across files. Rows start as proposed (`confirmed = no`), e.g. run-01 = first file block 0; run-02/03 = restart file blocks 0/1. Aborted blocks with no BOLD run are left out. Set `confirmed` to `yes` to include the participant. |
| `data/bids/participants.tsv` | The `controls` sample is `group == control`, so new controls are picked up automatically. |

---

## Per-run handling (spec §8)

| Situation | What happens | Where it is recorded |
|---|---|---|
| Rating modulator with zero variance in a run (common: control score in ~74 runs study-wide) | Left out of that run's design; the run is kept. `zero_variance_rating_pm: keep_zero` writes it as zeros instead. | `ev_manifest.tsv` (regressor folder), `design_summary.txt`, `run_status.tsv` → `omitted_evs` |
| An EV with no events in a run that no contrast uses | Left out of that run's design | same |
| A contrast of interest needs an EV with no events (e.g. GLM 5 run with no rejections) | No design; run **not estimated** for that model only | `NOT_ESTIMATED.txt` in the run folder, `run_status.tsv` |
| Every EV has events, but a contrast of interest is not estimable (e.g. 4 reject modulators over 3 rejected trials) | `check_estimability.py` builds the design with `feat_model`, tests each contrast against the row space; run **not estimated** for that model | same |
| FEAT rank-deficiency warning | Recorded and reported, never excluded on | `rank_warning.txt` in the `.feat`, `feat_status.tsv` |
| Run excluded at QC | No design for any model | `run_exclusions.tsv` → `run_status.tsv` (`excluded_qc`) |

`run_status.tsv` also lists, for every run, the event count of each EV the contrasts use (`contrast_ev_counts`), so near-empty cells are visible even when they are estimable.

## Outputs

```
GLMs/gambling_task/
├── regressors/<model>/sub-XX/runN/EV##_<name>.tsv, ev_manifest.tsv, (trial-wise) EV01_cue_trial_trialmap.tsv
├── confounds/<pipeline>/<confset>/SkewedGambling/sub-XX/*.tsv (+ .json for Option 1)
└── feats/<model>_<confset>/
    ├── feat_run_plan.tsv, _slurm_logs/feat/
    └── <pipeline>/
        ├── design_status.tsv     design stage
        ├── run_status.tsv        + estimability gate (status: ready | not_estimated | ...)
        ├── feat_status.tsv       + FEAT markers (written by --stage status)
        ├── trialwise_index.tsv   trial-wise model only: run, cope, trial, cope path
        └── SkewedGambling/sub-XX/run-0N/
            ├── design.fsf, design_summary.txt, [NOT_ESTIMATED.txt]
            └── run-0N.feat/  (feat_done.ok | feat_failed.txt, [rank_warning.txt])
```

---

## Decisions and deviations from the spec

1. **Voxel grid.** The spec says 2 mm. Both pipelines' MNI152NLin2009cAsym images are on a 2.5 mm grid (62×77×66), and the GLMs use them as they are, with no extra resampling.
2. **Variance** is `sd`² from the task's `sd` column. The spec defines it as Σpᵢ(mᵢ−EV)². `sd` is stored rounded (up to ±0.5), so `sd`² can differ slightly from the exact value.
3. **GLM 3, Skew = 0.** Every participant has exactly one gamble with Skew = 0.00. It goes into the positive half (split Skew ≥ 0 vs < 0), where its |Skew| = 0.
4. **Total gains modulator (not preregistered).** The spec has the total-earnings screen as a constant only. A `gainsTotal` modulator on that screen was added on request to every model (including GLM 4 and the trial-wise model), and it is tested only in GLM 1 (cope 6, `glm1_totalgains`). `gainsTotal` is cumulative, so it drifts slowly within a run. The 50 s high-pass removes much of that slow component, so its effective variance, and the power of `glm1_totalgains`, are lower than the raw values suggest. Check its VIF and cVIF in design QC. In a run with fewer than 2 accepted trials the modulator has no variance: it is then left out (GLM 2–6, trial-wise), or the run is not estimated (GLM 1).
5. **GLM 6** carries the four GLM 1 cue contrasts as extra copes (4–7), per "can be tested with the same contrasts".
6. **Non-rating EVs empty in a run** are left out when no contrast uses them. Otherwise the run is not estimated. The spec covers only rating modulators and estimability.
7. **"Near-empty" cells** are judged by formal estimability only. Cell counts and condition numbers are reported, with no extra threshold.
8. **Option 1** is `mppca_optcom` (the spec calls it "Robust-tedana"; in this code base `robust_tedana` means the tedana-denoised image, which is not what the spec describes).
9. **Registration** is off in FEAT. Before any higher-level FEAT, each `.feat` needs an identity `reg/` (Mumford's FEAT registration workaround, done by `06_higher_level/level2.py reg`).
10. **Missing responses:** when a trial has no choice RT, its choice event is dropped and logged.
11. **Paths in spec §12:** the regressor script is in `01_regressors/`. The design template used is `03_designs/template_level1_gambling.fsf`.

## Higher level and open items

- Fixed effects across runs and FLAME 1 group step are implemented in `06_higher_level/` (cluster-forming Z > 3.1, cluster p < 0.025 per direction). `level3.py` refuses GLM 4/5/6 until the inclusion rules below are applied.
- Group inclusion rules (§8):
  - GLM 5: accept ≥ 10 and reject ≥ 10 over the 153 trials. Participants who fail are dropped for that model.
  - GLM 6: win ≥ 10 and loss ≥ 10.
  - GLM 4: excitement-rating SD at or above the 5th percentile.

## Code map

| File | Role |
|---|---|
| `00_configs/glm_models.yml` | model definitions (tiger models at the end, shared events as YAML anchors) |
| `00_configs/tiger_basic_glms_craving.yml` | analysis config: models, sample, options, input files |
| `utils/glm_settings.R` | per-model FEAT settings and their defaults |
| `utils/tiger_config.py` | reads the analysis config for the launcher |
| `01_regressors/make_regressors_from_yaml.R` | EV files, `transform`, `loss_prob`, latent-mood join, `ev_manifest.tsv`, behavioural run map |
| `02_confounds/make_confounds_from_yaml.R`, `add_tedana_rejected.py` | confounds (`--subject_list` for a sample) |
| `03_designs/run_designs_for_model.R`, `create_fsf_from_yaml.R` | `design.fsf`, `design_status.tsv`, design-stage `NOT_ESTIMATED.txt` |
| `05_design_qc/check_estimability.py` | estimability gate, `run_status.tsv` |
| `05_design_qc/design_qc.py` | design QC report (scale-invariant estimability test; omitted EVs counted) |
| `04_execution/feat/plan_feat_runs.py`, `submit_feat_array.sh` | FEAT plan (skips `NOT_ESTIMATED`), array runner (rank-warning capture) |
| `04_execution/feat/feat_status.py` | `feat_status.tsv`, `trialwise_index.tsv` |
| `run_glm_build_task.sh` | Slurm build worker (comma stage lists, sample-wide subjects, estimability stage) |
| `submit_tiger_glms.sh` | the launcher |
| `05_design_qc/independent_design_check.py` | re-derives designs from raw data without the pipeline's code |
| `06_higher_level/level2.py`, `submit_level2_array.sh` | Level 2 (fixed effects per participant): `reg` (identity-registration workaround), `plan` (one FE .fsf per participant + plan), `submit` (Slurm array), `check` (outputs, dof, identity check). Outputs in `GLMs/gambling_task/level2/<model>_<confset>/<pipeline>/`. |
| `06_higher_level/level3.py` | Level 3 (FLAME 1 per contrast, all participants): `plan` (one .fsf per contrast, + / − contrasts, cluster z > 3.1, p < .025, pre-threshold mask of voxels valid in every participant), `submit`, `check` (cluster summary). Refuses GLM 4/5/6 until their inclusion rules are applied (`--subjects`). Outputs in `GLMs/gambling_task/level3/<model>_<confset>/<pipeline>/`. |
