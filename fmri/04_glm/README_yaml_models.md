# YAML Model Specification Guide

## Overview

GLM models are defined in `glm_models.yml`. This file controls:
- Which behavioral events become regressors (EVs)
- Timing parameters (onset, duration)
- Regressor amplitudes (constant vs. parametric)
- Advanced options (filtering, scaling, per-trial)

---

## Basic Structure

```yaml
models:
  model_name:
    description: "Human-readable description"
    task: "TaskName"
    
    evs:
      - name: ev_name_1
        onset: column_or_expression
        duration: value_or_column_or_expression
        value: value_or_column
        scale: true/false
        per_trial: true/false  # optional
        filter:                 # optional
          column: column_name
          condition: ">|<|=="
          threshold: numeric_value
      
      - name: ev_name_2
        ...
```

---

## Required Fields

### `description` (string)
Brief description of the model's purpose.

**Example:**
```yaml
description: "Sanity check model with cue, button press, and outcome"
```

### `task` (string)
Task identifier. Must match task names in your behavioral data.

**Supported tasks:**
- `SkewedGambling`
- `Hariri`
- `BigBuckBunny`
- `PartlyCloudy`

**Example:**
```yaml
task: "SkewedGambling"
```

### `evs` (list)
List of event specifications. Each EV becomes one or more regressors.

---

## EV Fields (Required)

### `name` (string)
Regressor name. Used in output filenames and FSF contrast names.

**Rules:**
- No spaces (use underscores)
- Alphanumeric + underscore only
- Keep short but descriptive

**Example:**
```yaml
- name: cue_constant
```

### `onset` (string or expression)
When the event starts, in seconds from run onset.

**Options:**

1. **Single column:**
   ```yaml
   onset: pie_chart_with_values.started
   ```

2. **Addition expression (e.g., reaction time offset):**
   ```yaml
   onset: "choise_gamble.started + choise_gamble.rt"
   ```
   Spaces around `+` are optional.

**Behavioral file must contain these columns.**

### `duration` (numeric, string, or expression)
How long the event lasts, in seconds.

**Options:**

1. **Fixed duration:**
   ```yaml
   duration: 3
   ```

2. **Column name:**
   ```yaml
   duration: actual_duration_column
   ```

3. **Subtraction expression:**
   ```yaml
   duration: "outcome_end - outcome_start"
   ```
   Computes duration as difference between two columns.

**Special case - stick function (duration = 0):**
```yaml
duration: 0  # models instantaneous event
```

### `value` (numeric or string)
Regressor amplitude (height). Determines whether EV is constant or parametric.

**Options:**

1. **Constant (amplitude = 1):**
   ```yaml
   value: 1
   ```

2. **Parametric modulation:**
   ```yaml
   value: gainsThisRound  # column name
   ```
   Uses trial-by-trial values from behavioral file.

---

## EV Fields (Optional)

### `scale` (boolean, default: false)
Whether to z-score the `value` column across trials.

**When to use:**
- Parametric modulators (improves interpretability)
- When values span different scales
- For unit-free effect sizes

**Example:**
```yaml
- name: reward_parametric
  onset: outcome.started
  duration: 0
  value: reward_amount
  scale: true  # z-scores reward_amount across all trials in run
```

**Effect:**
- Before: `value = [10, 20, 30]`
- After: `value = [-1.22, 0, 1.22]`

**Note:** Z-scoring is per-run. NAs are replaced with 0.

### `per_trial` (boolean, default: false)
Generate one regressor per trial (for MVPA/decoding).

**When to use:**
- Trial-wise decoding analyses
- RSA (representational similarity analysis)
- Single-trial predictions

**Example:**
```yaml
- name: cue_per_trial
  onset: cue.started
  duration: 3
  value: 1
  scale: false
  per_trial: true  # creates EV01_cue_per_trial_trial001.tsv, trial002.tsv, ...
```

**Output:**
- Standard: `EV01_cue_constant.tsv` (40 rows)
- Per-trial: `EV01_cue_per_trial_trial001.tsv` ... `trial040.tsv` (40 files, 1 row each)

See `README_per_trial_evs.md` for details.

### `filter` (dict, optional)
Subset trials based on behavioral column values.

**Structure:**
```yaml
filter:
  column: column_name
  condition: ">|<|=="
  threshold: numeric_value
```

**Supported conditions:**
- `>` : greater than
- `<` : less than
- `==` : equal to

**Example 1 - High reward only:**
```yaml
- name: high_reward_trials
  onset: cue.started
  duration: 3
  value: 1
  scale: false
  filter:
    column: expected_value
    condition: ">"
    threshold: 50
```

**Example 2 - Fast responses only:**
```yaml
- name: fast_responses
  onset: response.started
  duration: 0
  value: 1
  filter:
    column: response_time
    condition: "<"
    threshold: 1.5
```

**Example 3 - Specific trial type:**
```yaml
- name: gambling_trials
  onset: trial_start
  duration: trial_duration
  value: 1
  filter:
    column: trial_type
    condition: "=="
    threshold: 1  # assumes 1 = gamble, 0 = safe
```

---

## Complete Examples

### Example 1: Sanity Check Model
Basic model with constant and parametric regressors:

```yaml
sanity_check:
  description: "Minimal GLM for pipeline testing"
  task: "SkewedGambling"
  
  evs:
    - name: cue_constant
      onset: pie_chart_with_values.started
      duration: 3
      value: 1
      scale: false
    
    - name: button_press
      onset: "choise_gamble.started + choise_gamble.rt"
      duration: 0
      value: 1
      scale: false
    
    - name: outcome_parametric
      onset: animation_outcome_routine.started
      duration: 0
      value: gainsThisRound
      scale: true
    
    - name: outcome_constant
      onset: animation_outcome_routine.started
      duration: 3
      value: 1
      scale: false
```

**Regressors produced:**
- Cue: constant amplitude, 3s boxcar
- Button: stick function at response time
- Outcome parametric: z-scored gain amounts
- Outcome constant: constant amplitude, 3s boxcar

### Example 2: Decoding Model
Per-trial cues with standard outcome nuisance regressor:

```yaml
decoding_craving_model01:
  description: "Trial-wise cue decoding with outcome control"
  task: "SkewedGambling"
  
  evs:
    - name: cue_constant
      onset: pie_chart_with_values.started
      duration: 3
      value: 1
      scale: false
      per_trial: true  # KEY: one regressor per trial
    
    - name: outcome_parametric
      onset: animation_outcome_routine.started
      duration: 0
      value: gainsThisRound
      scale: true
      per_trial: false  # standard EV for variance control
```

**Regressors produced (assuming 40 trials):**
- Cue: 40 separate regressors (trial001.tsv ... trial040.tsv)
- Outcome: 1 parametric regressor

**Use case:** Decode cue representations from trial betas; outcome is nuisance.

### Example 3: Separate High/Low Conditions
Two filtered EVs for categorical decoding:

```yaml
decoding_reward_category:
  description: "Decode high vs. low reward expectation"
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
      duration: 3
      value: 1
      scale: false
```

**Regressors produced (20 high, 20 low):**
- 20 high-reward trial regressors
- 20 low-reward trial regressors
- 1 outcome nuisance regressor

**Use case:** Train classifier to discriminate high vs. low reward cues.

### Example 4: Complex Timing
Variable duration and computed onset:

```yaml
naturalistic_viewing:
  description: "Movie scene boundaries with actual durations"
  task: "BigBuckBunny"
  
  evs:
    - name: scene_changes
      onset: scene_onset_time
      duration: "scene_offset_time - scene_onset_time"
      value: 1
      scale: false
    
    - name: character_speech
      onset: speech_start
      duration: speech_duration_column
      value: arousal_rating
      scale: true
      filter:
        column: has_speech
        condition: "=="
        threshold: 1
```

**Features:**
- Computed duration from offset - onset
- Duration from behavioral column
- Parametric modulation by arousal rating
- Filter to include only speech-present trials

---

## Common Patterns

### Pattern 1: Task vs. Baseline
```yaml
evs:
  - name: task_blocks
    onset: block_start
    duration: block_duration
    value: 1
    scale: false
  
  # Baseline is implicit (unmodeled time)
```

### Pattern 2: 2×2 Factorial Design
```yaml
evs:
  - name: condA_high
    onset: trial_start
    duration: 2
    value: 1
    filter: {column: condition, condition: "==", threshold: 1}
    filter: {column: difficulty, condition: "==", threshold: 1}
  
  - name: condA_low
    onset: trial_start
    duration: 2
    value: 1
    filter: {column: condition, condition: "==", threshold: 1}
    filter: {column: difficulty, condition: "==", threshold: 0}
  
  - name: condB_high
    ...
  - name: condB_low
    ...
```
**Note:** Current implementation supports one filter per EV. For multiple filters, pre-process behavioral data to create a combined condition column.

### Pattern 3: Parametric + Constant
Model both mean response and parametric modulation:

```yaml
evs:
  - name: event_constant
    onset: event_start
    duration: 2
    value: 1
    scale: false
  
  - name: event_parametric
    onset: event_start
    duration: 2
    value: behavioral_measure
    scale: true
```

**FSF contrast options:**
- `event_constant`: mean activation
- `event_parametric`: modulation by behavioral measure
- `event_parametric - event_constant`: pure parametric effect

---

## Contrasts

Every model automatically gets **one identity contrast per EV**, in EV order
(`cope1` = EV01, `cope2` = EV02, ...). Nothing needs to be declared for that.

Composite contrasts are declared with an optional `contrasts:` block:

```yaml
sanity_check:
  task: "SkewedGambling"
  evs:
    - name: cue_constant
      ...
    - name: outcome_parametric
      ...

  contrasts:
    - name: param_gt_const
      weights: { outcome_parametric: 1, outcome_constant: -1 }
    - name: cue_gt_button
      weights: { cue_constant: 1, button_press: -1 }
```

- Weights are given **by EV name**, so adding an EV to a model cannot silently
  rewire an existing contrast. EVs you do not name get weight 0.
- Fractional weights are allowed, e.g. `{ a: 0.5, b: 0.5, c: -1 }`.
- **Cope numbering is stable.** The identity contrasts are always emitted first,
  so adding a composite contrast never renumbers `cope1..copeN`. Existing
  higher-level `.fsf` files that reference copes by index stay valid.
- Composite contrasts **cannot reference a `per_trial` EV** — that name expands
  to one column per trial, so the weight would be ambiguous. The generator stops
  with an error rather than guessing.
- With temporal derivatives on (the default), weights are placed on the base EV
  columns; derivative columns always get 0.

The generator errors out on an unknown EV name, a duplicate contrast name, a
contrast name that collides with an EV name, a non-numeric weight, and an
all-zero weight vector.

### Checking a contrast reached FSL correctly

Do not trust the `.fsf` by eye — expand it with FSL's own tool:

```bash
feat_model design <confound_matrix.tsv>    # note: no .fsf extension
grep -E "^/ContrastName|^/NumContrasts" design.con
```

Each contrast appears as `/ContrastNameN <label>`, and its row in the `/Matrix`
block holds the weights over all design columns (confound columns are padded
with zeros by `feat_model`). To inspect it visually, open the design in FEAT:
`Feat design.fsf` → *Stats* → *Full model setup* → *Contrasts & F-tests*.
(`Feat` with a capital F opens the GUI; lowercase `feat` runs the analysis.)

`05_design_qc/design_qc.py` reports a **contrast VIF** (`cvif::<name>`) for every
contrast, which is the reason to care: a difference contrast can be far more
collinear than either of its EVs alone.

---

## Validation & Error Handling

### Automatic Checks (in R script)
- **Missing columns:** Script stops if onset/duration/value columns don't exist
- **Missing triggers:** Warning if fewer triggers than blocks
- **NA values:** Dropped from final regressor (with warning)
- **File conflicts:** Existing files are overwritten

### Pre-Execution Checks (in plan_feat_runs.py)
- **EV file format:** Must have exactly 3 tab-separated columns
- **EV file existence:** All custom EVs must exist before FEAT runs
- **Confound alignment:** Confound rows must match npts

### Common Errors

**Error:** `Onset column 'X' not found in data`
- **Cause:** Typo in column name or column missing from behavioral file
- **Fix:** Check behavioral CSV header; correct YAML

**Error:** `No triggers found in background_ready_message.started`
- **Cause:** Trigger column is all NA or misnamed
- **Fix:** Verify trigger column exists and contains numeric timestamps

**Error:** `Filter column 'X' not found; filter ignored`
- **Cause:** Filter references non-existent column
- **Fix:** Check behavioral CSV for column name (case-sensitive)

**Error:** `Duration must be 'colB - colA'. Got: X`
- **Cause:** Subtraction expression format is wrong
- **Fix:** Use exact format: `"colB - colA"` (quotes, spaces optional)

---

## Tips & Best Practices

### 1. Test with Subset First
```yaml
# Add temporary filter to test with fewer trials
filter:
  column: blocks.thisIndex
  condition: "=="
  threshold: 0  # first block only
```

### 2. Validate Behavioral Files
Before creating YAML, inspect CSV:
```bash
head -n 5 behavioral_file.csv | column -t -s,
```
Confirm column names match your YAML onset/duration/value fields.

### 3. Use Descriptive Names
```yaml
# Good
- name: high_stakes_gamble
- name: fast_response_correct

# Bad
- name: ev1
- name: condition_a
```

### 4. Comment Your Models
```yaml
# This model tests reward processing in striatum
# EV1: cue presentation (all trials)
# EV2: parametric outcome (z-scored gains)
```

### 5. Version Control
Commit `glm_models.yml` to git. Use descriptive commit messages:
```
git commit -m "Add decoding model with per-trial cues"
```

---

## Advanced: Multiple Filters (Workaround)

Current implementation: one filter per EV.

**Workaround for AND logic:**
Pre-process behavioral data to create combined columns:

```r
# In R preprocessing script
df <- df %>%
  mutate(
    high_reward_correct = as.integer(reward > 50 & accuracy == 1),
    low_reward_correct = as.integer(reward <= 50 & accuracy == 1)
  )
```

Then in YAML:
```yaml
evs:
  - name: high_reward_correct_trials
    onset: trial_start
    duration: 2
    value: 1
    filter:
      column: high_reward_correct
      condition: "=="
      threshold: 1
```

**Workaround for OR logic:**
Create separate EVs and combine in higher-level analysis.

---

## Model Naming Convention

Suggested naming scheme:
- `sanity_check` : minimal model for testing
- `standard_univariate` : basic condition contrasts
- `parametric_<measure>` : parametric modulation by X
- `decoding_<feature>` : per-trial for decoding feature X
- `rsa_<comparison>` : per-trial for RSA
- `<task>_main` : primary analysis model for task
- `<task>_exploratory` : exploratory/supplementary model

---

## Summary Table

| Field | Required | Type | Default | Purpose |
|-------|----------|------|---------|---------|
| `name` | ✓ | string | - | Regressor identifier |
| `onset` | ✓ | string/expr | - | Event start time |
| `duration` | ✓ | numeric/string/expr | - | Event duration |
| `value` | ✓ | numeric/string | - | Regressor amplitude |
| `scale` | ✗ | boolean | false | Z-score values |
| `per_trial` | ✗ | boolean | false | One regressor per trial |
| `filter` | ✗ | dict | none | Subset trials by condition |

---

## References

- FSL FEAT manual: https://fsl.fmrib.ox.ac.uk/fsl/fslwiki/FEAT/UserGuide
- YAML specification: https://yaml.org/
- BIDS specification (for column naming): https://bids-specification.readthedocs.io/

---
*Documentation maintained by Anastasios Dadiotis | Last updated: January 2026*