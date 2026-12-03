# Per-Trial EV Guide

## What Are Per-Trial EVs?

In standard GLM analyses, all trials of the same condition are modeled with a single regressor. For example, if you have 40 cue presentations in a run, they're all combined into one "cue" regressor.

**Per-trial EVs** create a separate regressor for each individual trial. This produces:
- One beta map per trial
- One contrast per trial
- Enables trial-wise decoding/MVPA analyses

---

## When to Use Per-Trial EVs

### ✅ Use per-trial EVs for:
- **Multivariate pattern analysis (MVPA)** - decode stimulus category from trial betas
- **Representational similarity analysis (RSA)** - correlate trial-wise patterns
- **Trial-level predictions** - relate single-trial betas to behavior
- **Decoding models** - train classifiers on individual trial patterns

### ❌ Don't use per-trial EVs for:
- Standard univariate contrasts (inefficient, no benefit)
- Group-level analyses (too many parameters)
- Exploratory whole-brain searches (use standard EVs first)

---

## How to Specify in YAML

Add `per_trial: true` to any EV definition:

```yaml
models:
  decoding_model:
    description: "Trial-wise decoding of cue responses"
    task: "SkewedGambling"
    
    evs:
      # Per-trial EV (one regressor per trial)
      - name: cue_per_trial
        onset: pie_chart_with_values.started
        duration: 3
        value: 1
        scale: false
        per_trial: true    # KEY: this flag enables per-trial
      
      # Standard EV (one regressor for all trials)
      - name: outcome_parametric
        onset: animation_outcome_routine.started
        duration: 0
        value: gainsThisRound
        scale: true
        per_trial: false   # or omit (default is false)
```

---

## Output Structure

### Standard EV (per_trial: false)
One file per run:
```
GLMs/gambling_task/regressors/<model_id>/sub-C01/run1/
└── EV01_cue_constant.tsv    # 40 rows (one per trial)
```

**Contents (3 columns: onset, duration, strength):**
```
5.2    3.0    1.0
12.8   3.0    1.0
19.4   3.0    1.0
...    ...    ...
```

### Per-Trial EV (per_trial: true)
Multiple files per run:
```
GLMs/gambling_task/regressors/<model_id>/sub-C01/run1/
├── EV01_cue_per_trial_trial001.tsv
├── EV01_cue_per_trial_trial002.tsv
├── EV01_cue_per_trial_trial003.tsv
...
└── EV01_cue_per_trial_trial040.tsv
```

**Each file contains one row:**
```
5.2    3.0    1.0    # trial001
```

---

## How It Works

### 1. Regressor Generation (make_regressors_from_yaml.R)

When `per_trial: true`:
```r
for (trial_idx in seq_len(nrow(ev_df))) {
  trial_file <- glue("EV{ev_idx}_{ev_name}_trial{sprintf('%03d', trial_idx)}.tsv")
  write_tsv(ev_df[trial_idx, , drop = FALSE], trial_file, col_names = FALSE)
}
```

Creates: `EV01_cue_per_trial_trial001.tsv`, `EV01_cue_per_trial_trial002.tsv`, ...

### 2. FSF Generation (create_fsf_from_yaml.R)

Updated `get_ev_paths_from_yaml()`:
```r
if (isTRUE(ev$per_trial)) {
  # Find all trial files for this EV
  pattern <- paste0("^", ev_num, "_", ev_name, "_trial[0-9]+\\.tsv$")
  trial_files <- list.files(reg_base_dir, pattern = pattern, full.names = TRUE)
  trial_files <- sort(trial_files)
  
  regs <- c(regs, trial_files)
  regs_name <- c(regs_name, basename(trial_files))
} else {
  # Standard single file
  reg_file <- file.path(reg_base_dir, paste0(ev_num, "_", ev_name, ".tsv"))
  regs <- c(regs, reg_file)
  regs_name <- c(regs_name, ev_name)
}
```

Returns all trial files as separate regressors.

### 3. FEAT Design (FSF)

Each per-trial file becomes:
- One EV in the FSF
- One contrast (weight = 1 for that EV, 0 for others)
- One beta/cope/zstat map

**Example FSF snippet:**
```
set fmri(evtitle1) "cue_per_trial_trial001"
set fmri(custom1) "/path/to/EV01_cue_per_trial_trial001.tsv"

set fmri(evtitle2) "cue_per_trial_trial002"
set fmri(custom2) "/path/to/EV01_cue_per_trial_trial002.tsv"

...

set fmri(conname_real.1) "cue_per_trial_trial001"
set fmri(con_real1.1) 1
set fmri(con_real1.2) 0
...
```

### 4. FEAT Output

```
<run>.feat/
├── stats/
│   ├── cope1.nii.gz    # trial 1 beta
│   ├── cope2.nii.gz    # trial 2 beta
│   ├── cope3.nii.gz    # trial 3 beta
│   ...
│   ├── zstat1.nii.gz   # trial 1 z-stat
│   ├── zstat2.nii.gz   # trial 2 z-stat
│   └── zstat3.nii.gz   # trial 3 z-stat
```

---

## Typical Workflow Example

### Goal: Decode high vs. low reward cues from trial patterns

**1. Define model:**
```yaml
decoding_reward:
  description: "Per-trial decoding of reward expectation"
  task: "SkewedGambling"
  
  evs:
    - name: cue_high_reward
      onset: pie_chart_with_values.started
      duration: 3
      value: 1
      scale: false
      per_trial: true
      filter:
        column: expected_value
        condition: ">"
        threshold: 50
    
    - name: cue_low_reward
      onset: pie_chart_with_values.started
      duration: 3
      value: 1
      scale: false
      per_trial: true
      filter:
        column: expected_value
        condition: "<"
        threshold: 50
    
    - name: outcome_nuisance
      onset: animation_outcome_routine.started
      duration: 0
      value: 1
      scale: false
      per_trial: false
```

**2. Generate regressors:**
```bash
Rscript make_regressors_from_yaml.R \
    --model decoding_reward \
    ...
```

**3. Run FEAT** (produces ~80 beta maps per run: 40 high + 40 low)

**4. Extract betas and decode:**
```python
# Pseudocode
high_betas = load_copes(1:40)  # first 40 copes
low_betas = load_copes(41:80)  # next 40 copes

X = np.vstack([high_betas, low_betas])
y = np.array([1]*40 + [0]*40)  # labels

clf = SVC()
scores = cross_val_score(clf, X, y, cv=5)
```

---

## Important Considerations

### 1. Number of Regressors
- **Standard model:** 4 EVs → 4 contrasts
- **Per-trial model:** 2 EVs × 40 trials + 2 standard EVs → 82 contrasts

### 2. Degrees of Freedom
- More regressors = fewer residual df
- Ensure you have enough timepoints: rule of thumb ≥ 2x number of regressors
- Example: 40 trials + 6 motion = 46 regressors → need ≥92 TRs

### 3. Collinearity
- Trials close in time may be correlated (especially with temporal derivatives)
- Consider longer ISI designs for per-trial analyses

### 4. Disk Space
- Each FEAT run produces ~N contrast maps (copes, tstats, zstats, varcopes)
- 40 trials × 4 maps/trial × 3 runs × 50 subjects × 4MB/map ≈ 100 GB

### 5. Temporal Derivatives
- Typically **not used** with per-trial EVs
- Already 80-120 regressors per run; derivatives would double this
- Set `use_temporal_deriv = FALSE` in FSF generation

---

## Troubleshooting

### "Too many EVs - design matrix may be singular"
- Reduce number of trials (filter trials)
- Increase ISI in task design
- Check for duplicate trial files

### "Not enough degrees of freedom"
- Fewer trials per run
- Simpler confound model
- Longer scan duration

### "EV files not found during FSF generation"
- Verify per-trial files exist: `ls GLMs/.../regressors/<model>/<subject>/run1/EV*_trial*.tsv`
- Check YAML syntax: `per_trial: true` (not `Per_Trial` or `per_trial: True`)
- Regenerate regressors with `make_regressors_from_yaml.R`

### "All contrasts look identical"
- Check trial file contents - each should have different onset
- Verify behavioral data has trial-level timing (not block-level)

---

## Mixed Models (Per-Trial + Standard EVs)

You can combine both types in one model:

```yaml
models:
  mixed_decoding:
    description: "Per-trial cues + standard outcome regressors"
    task: "SkewedGambling"
    
    evs:
      # Per-trial for decoding
      - name: cue_per_trial
        onset: cue.started
        duration: 3
        value: 1
        per_trial: true
      
      # Standard for nuisance modeling
      - name: outcome_constant
        onset: outcome.started
        duration: 3
        value: 1
        per_trial: false
      
      - name: button_press
        onset: "response.started + response.rt"
        duration: 0
        value: 1
        per_trial: false
```

**Result:**
- Cues: 40 separate regressors → trial-wise betas for decoding
- Outcome/button: 2 regressors → variance control (not analyzed)

---

## References

- Mumford et al. (2012). Deconvolving BOLD activation in event-related designs for multivoxel pattern classification analyses. *NeuroImage*, 59(3), 2636-2643.
- Rissman et al. (2004). Measuring functional connectivity during distinct stages of a cognitive task. *NeuroImage*, 23(2), 752-763.

---

## Summary

| Feature | Standard EV | Per-Trial EV |
|---------|-------------|--------------|
| YAML flag | `per_trial: false` (default) | `per_trial: true` |
| Files generated | 1 per run | N per run (N = trial count) |
| Contrasts | 1 | N |
| Use case | Univariate analysis | MVPA/decoding |
| Degrees of freedom | Efficient | Expensive |
| Recommended for | Main effects, group analysis | Single-subject decoding |

---
*Documentation maintained by Anastasios Dadiotis | Last updated: January 2026*