# MRIQC 24.0.2 on the raw BIDS data

Image quality reports for the raw data: one report per T1w and one per echo of every BOLD run
(each echo is checked separately).

| | |
|---|---|
| Image | `$SIF_DIR/mriqc_24.0.2.sif` |
| Input | `data/bids` (all sessions) |
| Output | `data/bids/derivatives/mriqc_24.0.2` |
| Modalities | T1w, BOLD |
| Work dir | `data/codes/mriqc/<sub>`, removed when the job succeeds |
| Resources | 8 CPUs, 40 GB per subject (the sub-C01 pilot peaked at 32 GB); ~50 min each; 12 at a time by default |
| In `squeue` | each task renames itself `mqc_<sub>` |
| Privacy | `--no-sub` (metrics are not uploaded to MRIQC's public database), `--notrack` |

## Usage

```bash
cd $TIGER_ROOT/code/02_qc_mriqc/mriqc_v24

bash step1_submit_mriqc.sh --dry-run          # see what would be submitted
bash step1_submit_mriqc.sh sub-C01            # one subject
bash step1_submit_mriqc.sh                    # everyone not yet done
bash step1_submit_mriqc.sh --max-parallel 8   # change the throttle (default 12)

# after all participant jobs have finished:
sbatch step2_mriqc_group.sh
```

## Outputs

- Per run: one HTML report per T1w and one per BOLD run (the 3 echoes are shown in the same report).
- Per echo: `sub-XX/ses-S01/func/*_echo-N_bold.json` (quality metrics) and `*_echo-N_timeseries.json`.
- Group (step 2): `group_bold.tsv`, `group_T1w.tsv` (one row per file) and matching HTML pages.

## Monitoring

```bash
squeue -u $USER -o "%.14i %.16j %.8T %.10M %R"
cat mriqc_results.tsv                 # subject, job id, exit code
```
