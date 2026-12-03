# GLM Pipeline Troubleshooting Guide

## Quick Diagnostic Commands

```bash
# Check regressor files exist
ls GLMs/gambling_task/regressors/<model_id>/<subject>/run1/

# Verify EV file format (should show 3 columns)
head -n 3 GLMs/gambling_task/regressors/<model_id>/<subject>/run1/EV01_*.tsv

# Check FSF was generated
ls GLMs/gambling_task/feats/<design_id>/<pipeline>/<task>/<subject>/*/design.fsf

# Inspect plan for errors
awk -F'\t' '$2 == "FAIL_CHECK" {print $0}' feat_run_plan.tsv | column -t -s$'\t'

# Check FEAT output exists
ls GLMs/gambling_task/feats/<design_id>/<pipeline>/<task>/<subject>/<run>/<run>.feat/

# Inspect FEAT logs
cat <run>.feat/logs/feat3*
tail -n 50 <run>.feat/report_log.html

# Check for success/failure markers
ls <run>.feat/feat_*.{ok,txt}
cat <run>.feat/feat_failed.txt
```

---

## Regressor Generation Issues

### Error: "Onset column 'X' not found in data"

**Cause:** YAML references a column that doesn't exist in behavioral CSV.

**Solutions:**
1. Inspect behavioral file header:
   ```bash
   head -n 1 /path/to/behavioral.csv | tr ',' '\n'
   ```
2. Check for typos in YAML (column names are case-sensitive)
3. Verify task name matches (SkewedGambling vs. skewed_gambling)

**Example fix:**
```yaml
# Wrong
onset: pieChart.started

# Correct
onset: pie_chart_with_values.started
```

---

### Error: "No triggers found in background_ready_message.started"

**Cause:** Trigger column is empty, misnamed, or all NA.

**Solutions:**
1. Check trigger column exists:
   ```r
   df <- read.csv("behavioral.csv")
   summary(df$background_ready_message.started)
   ```
2. Verify values are numeric timestamps (not NA)
3. Check for correct session (pre_pause vs. after_pause files)

**Temporary workaround:**
If triggers are missing but you know first trial onset:
```r
# Manually add triggers based on first trial
df$background_ready_message.started[1] <- df$pie_chart_with_values.started[1] - 5
```

---

### Error: "No matching CSV files for subject X and task Y"

**Cause:** Behavioral file naming doesn't match task patterns.

**Solutions:**
1. Check task pattern in `make_regressors_from_yaml.R`:
   ```r
   task_patterns <- list(
     SkewedGambling = c("_task_isi_fmri_"),
     ...
   )
   ```
2. Verify your file contains the expected string
3. Add custom pattern if needed:
   ```r
   task_patterns$YourTask <- c("your_pattern_here")
   ```

---

### Warning: "Fewer triggers (N) than blocks (M)"

**Cause:** Some blocks don't have corresponding trigger timestamps.

**Solutions:**
1. Check if this is expected (e.g., practice blocks without scanning)
2. Verify blocks.thisIndex matches actual scanning blocks
3. Filter behavioral data to scanning blocks only:
   ```r
   df <- df %>% filter(was_scanned == 1)
   ```

---

### Error: "Filter column 'X' not found; filter ignored"

**Cause:** YAML filter references non-existent column.

**Solutions:**
1. Verify column name in behavioral CSV (case-sensitive)
2. Remove filter or fix column name in YAML
3. Pre-compute filter column if needed:
   ```r
   df <- df %>% mutate(high_reward = as.integer(reward > 50))
   ```

---

### Per-Trial Issues

**Problem:** No per-trial files generated despite `per_trial: true`

**Check:**
1. YAML syntax: `per_trial: true` (not `True` or `per_trial:true`)
2. Run regressor generation script again
3. Verify output:
   ```bash
   ls GLMs/.../regressors/<model>/sub-C01/run1/EV*_trial*.tsv | wc -l
   # Should match trial count
   ```

**Problem:** Too many or too few per-trial files

**Cause:** Filtering or missing data affects trial count per run.

**Check:**
```r
# Count trials per run in behavioral data
df %>% group_by(blocks.thisIndex) %>% summarize(n = n())
```

---

## FSF Generation Issues

### Error: "Could not uniquely find dims for subject X run Y"

**Cause:** `bold_dimensions.csv` is missing entries or has duplicates.

**Solutions:**
1. Regenerate dimensions file:
   ```bash
   python scripts/extract_bold_dimensions.py
   ```
2. Check for duplicates:
   ```bash
   awk -F',' 'NR>1 {print $1,$2,$3,$4}' bold_dimensions.csv | sort | uniq -d
   ```
3. Verify CSV has columns: subject, task, pipeline, run, n_trs, dim_x, dim_y, dim_z

---

### Error: "Model 'X' not found in glm_models.yml"

**Cause:** Model name typo or not defined in YAML.

**Solutions:**
1. List available models:
   ```bash
   grep -A 1 "^  [a-z_]*:" code/04_glm/00_configs/glm_models.yml
   ```
2. Fix model_id in `run_all_subjects.R`
3. Ensure model is at correct indentation level in YAML (2 spaces under `models:`)

---

### Error: "feat_outdir must NOT end with '.feat'"

**Cause:** Double `.feat` suffix in path construction.

**Solution:** This is a safety check. Verify `feat_outdir` construction in `run_single_subject()`:
```r
feat_outdir <- file.path(feat_parent, run_id)  # Correct
feat_outdir <- file.path(feat_parent, paste0(run_id, ".feat"))  # Wrong
```

---

### Error: "No EV files found for subject X run Y"

**Cause:** Regressors not generated yet, or path mismatch.

**Check:**
1. Regressors exist:
   ```bash
   ls -R GLMs/gambling_task/regressors/<model_id>/
   ```
2. Path structure matches expectations:
   ```
   regressors/<model_id>/<subject_id>/run#/EV##_name.tsv
   ```
3. Regenerate regressors with correct `--model` flag

---

### Error: "Confound file not found"

**Cause:** Confounds not generated or path incorrect.

**Solutions:**
1. Verify confound path structure:
   ```
   GLMs/gambling_task/confounds/<pipeline>/<confset_id>/<task>/<subject>/
   ```
2. Regenerate confounds if missing
3. Check confset_id matches in `run_all_subjects.R`

---

## Execution Planning Issues (plan_feat_runs.py)

### Status: FAIL_CHECK - "FSF missing fmri(outputdir)"

**Cause:** FSF file is malformed or incomplete.

**Solutions:**
1. Regenerate FSF for that subject/run
2. Check template file is valid
3. Inspect FSF manually:
   ```bash
   grep "fmri(outputdir)" design.fsf
   ```

---

### Status: FAIL_CHECK - "missing: BOLD"

**Cause:** BOLD file doesn't exist at specified path.

**Solutions:**
1. Verify preprocessing completed:
   ```bash
   ls data/bids/derivatives/tedana/<subject>/ses-S01/*/desc-denoised*.nii.gz
   ```
2. Check path construction in `run_single_subject()`
3. Update `bold_file` path if directory structure changed

---

### Status: FAIL_CHECK - "confounds has header"

**Cause:** Confound TSV has text header row.

**Solution:** Regenerate confounds without header:
```python
df.to_csv(confound_file, sep='\t', index=False, header=False)
```

---

### Status: FAIL_CHECK - "confounds has NA/NaN"

**Cause:** Missing values in confound regressors.

**Solutions:**
1. Impute NAs before saving:
   ```python
   df = df.fillna(0)  # or forward-fill, interpolate, etc.
   ```
2. Check motion estimates for outlier volumes
3. Consider removing problematic volumes (scrubbing)

---

### Status: FAIL_CHECK - "confounds rows (N) != npts (M)"

**Cause:** Confound file has wrong number of rows.

**Solutions:**
1. Verify confound extraction used correct BOLD file
2. Check for off-by-one errors in confound generation
3. Ensure confounds match denoised BOLD (not original)

---

### Status: FAIL_CHECK - "bold dim4 (N) != npts (M)"

**Cause:** BOLD file doesn't match expected timepoints.

**Solutions:**
1. Update `bold_dimensions.csv` if preprocessing changed volumes
2. Check for volume trimming/scrubbing in preprocessing
3. Verify correct BOLD file is referenced (denoised vs. original)

---

### Status: FAIL_CHECK - "missing EV files: N"

**Cause:** Per-trial model expects N files but some are missing.

**Solutions:**
1. Regenerate regressors for that subject
2. Check for behavioral data issues (missing trials)
3. Verify filter conditions aren't excluding all trials

---

### Status: FAIL_CHECK - "bad EV colcount (!=3): N"

**Cause:** EV files don't have exactly 3 tab-separated columns.

**Solutions:**
1. Inspect problematic file:
   ```bash
   cat EV01_name.tsv
   awk -F'\t' '{print NF}' EV01_name.tsv | sort | uniq
   ```
2. Regenerate regressors
3. Check for Excel corruption (if edited manually)

---

## FEAT Execution Issues

### FEAT Error: "Error: cannot find image"

**Cause:** BOLD file path is incorrect or file doesn't exist.

**Solutions:**
1. Check feat_files(1) in FSF:
   ```bash
   grep "feat_files(1)" design.fsf
   ```
2. Verify file exists at that path
3. Check for typos or incorrect path separators

---

### FEAT Error: "Could not open <EV file>"

**Cause:** Custom EV file path is incorrect.

**Solutions:**
1. Check fmri(custom#) paths in FSF:
   ```bash
   grep "fmri(custom" design.fsf
   ```
2. Verify all EV files exist
3. Regenerate FSF if paths changed

---

### FEAT Error: "Not enough degrees of freedom"

**Cause:** Too many regressors for available timepoints.

**Solutions:**
1. Count total regressors:
   - EVs (including per-trial)
   - Temporal derivatives (if used)
   - Confounds
   - Implicit baseline
2. Reduce regressors:
   - Disable temporal derivatives: `use_temporal_deriv = FALSE`
   - Simpler confound model
   - Fewer per-trial EVs (filter trials)
3. Check for duplicate regressors

---

### FEAT Error: "Design matrix is singular"

**Cause:** Perfectly collinear regressors.

**Solutions:**
1. Check for duplicate EVs (identical timing)
2. Disable orthogonalization if unintended:
   ```
   set fmri(ortho#.#) 0
   ```
3. Increase trial spacing (ISI) in task design
4. Remove redundant confounds

---

### FEAT Hangs / No Progress

**Cause:** Various (often registration or smoothing issues).

**Solutions:**
1. Check FEAT log:
   ```bash
   tail -f <run>.feat/logs/feat3*
   ```
2. Look for last completed step in report_log.html
3. Check system resources (memory, disk)
4. Kill and rerun with `--mode rerun_failed`

---

### FEAT Completes but No Stats

**Cause:** Stats stage failed but FEAT didn't error out.

**Solutions:**
1. Check for stats directory:
   ```bash
   ls <run>.feat/stats/
   ```
2. Inspect report_log.html for errors
3. Look for "GLM" section in report
4. Verify design matrix is valid (not singular)

---

## Slurm Issues

### Error: "SLURM_ARRAY_TASK_ID is not set"

**Cause:** Script run without `--array` flag.

**Solution:**
```bash
sbatch --array=1-10 submit_feat_array.sh
```

---

### Error: "Plan TSV not found"

**Cause:** `DESIGN_ROOT` incorrect or plan not generated.

**Solutions:**
1. Check DESIGN_ROOT:
   ```bash
   echo $DESIGN_ROOT
   ls $DESIGN_ROOT/feat_run_plan.tsv
   ```
2. Generate plan first:
   ```bash
   python plan_feat_runs.py --design-root $DESIGN_ROOT ...
   ```

---

### All Jobs Fail Immediately

**Check:**
1. FSL available in compute nodes:
   ```bash
   srun --pty bash
   which feat
   ```
2. DESIGN_ROOT exported:
   ```bash
   sbatch --export=ALL ...
   ```
3. Paths are absolute (not relative)

---

### Jobs Skip with "SKIP_DONE"

**Cause:** Success marker already exists.

**Solutions:**
1. This is expected if rerunning completed analyses
2. Use `--mode overwrite` to force rerun:
   ```bash
   python plan_feat_runs.py --design-root ... --mode overwrite
   ```
3. Manually remove markers to rerun specific subjects:
   ```bash
   rm <run>.feat/feat_done.ok
   ```

---

## Data Quality Issues

### Suspiciously High Activation Everywhere

**Possible causes:**
1. Confounds not applied correctly
2. No high-pass filtering
3. Motion artifacts not removed
4. Wrong BOLD file (not denoised)

**Check:**
1. Verify confound file used:
   ```bash
   grep "confoundev_files" design.fsf
   ```
2. Check HPF settings:
   ```bash
   grep "paradigm_hp" design.fsf
   ```
3. Inspect design matrix in FEAT report

---

### No Significant Activation Anywhere

**Possible causes:**
1. Timing offsets incorrect (e.g., forgot to subtract trigger)
2. Wrong HRF model
3. Over-correction (too many confounds)
4. Task not engaging expected regions

**Check:**
1. Plot EV timing against BOLD timecourse
2. Check EV files have reasonable onsets:
   ```bash
   awk '{print $1}' EV01_cue.tsv | sort -n
   ```
3. Verify triggers were subtracted correctly
4. Compare to pilot/literature

---

### Extremely Noisy Beta Maps

**Possible causes:**
1. Not enough trials per condition
2. Poor task design (collinear EVs)
3. Excessive motion
4. Wrong smoothing

**Check:**
1. Trial counts per condition
2. Design efficiency (FSL's efficiency calculation)
3. Motion parameters (FD, DVARS)
4. Smoothing kernel (too large or too small)

---

## General Debugging Strategy

### 1. Isolate the Problem
Test with minimal case:
- One subject
- One run
- Simplest model (sanity_check)

### 2. Check Intermediate Outputs
```bash
# Behavioral data
head behavioral/sub-C01/file.csv

# Regressors
head GLMs/.../regressors/<model>/sub-C01/run1/EV01_*.tsv

# FSF
grep -E "fmri\((outputdir|npts|tr)\)" design.fsf

# Plan
awk -F'\t' '$7 == "sub-C01"' feat_run_plan.tsv | column -t -s$'\t'

# FEAT output
ls -lh <run>.feat/stats/*.nii.gz
```

### 3. Compare Working vs. Broken
If some subjects work and others don't, compare:
```bash
diff <working>/design.fsf <broken>/design.fsf
diff -r <working>.feat/stats/ <broken>.feat/stats/
```

### 4. Check Logs Systematically
```bash
# Slurm submission log
cat slurm_feat_12345_1.out

# Slurm error log
cat slurm_feat_12345_1.err

# Pipeline logs
cat _slurm_logs/feat/feat_12345_1.out

# FEAT logs
cat <run>.feat/logs/feat3*

# FEAT report
firefox <run>.feat/report.html
```

---

## Getting Help

### Information to Provide
When asking for help, include:
1. **Command used:**
   ```bash
   Rscript run_all_subjects.R
   # or
   python plan_feat_runs.py --design-root ... --mode skip
   ```
2. **Error message** (full text)
3. **Relevant file paths:**
   - FSF location
   - Plan TSV location
   - FEAT output directory
4. **Plan row for failed item:**
   ```bash
   awk -F'\t' 'NR==2' feat_run_plan.tsv | column -t -s$'\t'
   ```
5. **FEAT log excerpt:**
   ```bash
   tail -n 30 <run>.feat/logs/feat3*
   ```

### Useful Diagnostic Output
```bash
# Pipeline versions
Rscript --version
python --version
feat --version

# Directory structure
tree -L 3 GLMs/gambling_task/

# Plan summary
awk -F'\t' 'NR==1 || $2 == "FAIL_CHECK"' feat_run_plan.tsv | column -t -s$'\t'

# Subject status
for subj in sub-C*; do
  done=$(ls ${subj}/run*/*.feat/feat_done.ok 2>/dev/null | wc -l)
  failed=$(ls ${subj}/run*/*.feat/feat_failed.txt 2>/dev/null | wc -l)
  echo "$subj: done=$done failed=$failed"
done
```

---

## Prevention Tips

1. **Test incrementally:**
   - Generate regressors for one subject first
   - Generate FSF for one subject first
   - Run FEAT for one run first

2. **Validate early:**
   - Always run `plan_feat_runs.py` before submitting jobs
   - Check `FAIL_CHECK` rows before proceeding

3. **Keep backups:**
   ```bash
   cp glm_models.yml glm_models.yml.backup_$(date +%Y%m%d)
   ```

4. **Use version control:**
   ```bash
   git add code/04_glm/00_configs/glm_models.yml
   git commit -m "Add decoding model"
   ```

5. **Document changes:**
   Add comments to YAML when modifying models
   ```yaml
   # 2025-01-20: Changed duration from 2 to 3 seconds based on pilot data
   duration: 3
   ```
---
*Documentation maintained by Anastasios Dadiotis | Last updated: January 2026*