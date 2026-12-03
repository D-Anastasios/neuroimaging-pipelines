# Vanilla fMRIPrep (comparison pipeline)

Runs fMRIPrep 23.2.1 on the **raw** BIDS data (`data/bids`), without MPPCA, without
`--me-output-echos` and without tedana. fMRIPrep still optimally combines the three echoes.
This is "Option 2", compared against the MPPCA → multi-echo fMRIPrep → tedana pipeline.

| | |
|---|---|
| Input | `data/bids` |
| Output | `data/bids/derivatives/fmriprep_vanilla` |
| BOLD for the GLM | `*_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz` (same grid as the tedana pipeline's MNI output) |
| FreeSurfer | shared: `data/bids_mppca_denoised/derivatives/freesurfer-7.1.1/subjects` |
| Work dir | `data/codes/vanilla/<sub>`, removed when the job succeeds |
| Resources | 16 CPUs, 88 GB per subject (fMRIPrep told `--mem 80000`, so it fits on the 93 GB nodes), about 6 h |
| In `squeue` | each task renames itself `van_<sub>` |

## Usage

```bash
cd $TIGER_ROOT/code/03_preprocessing/fmriprep_vanilla

bash step1_submit_fmriprep_vanilla.sh --dry-run          # see what would be submitted
bash step1_submit_fmriprep_vanilla.sh sub-C01            # one subject
bash step1_submit_fmriprep_vanilla.sh                    # everyone not yet done
bash step1_submit_fmriprep_vanilla.sh --max-parallel 6   # change the throttle (default 16)
```

The submit script sends one SLURM array and skips subjects that are finished, have an
incomplete output folder, or are listed in `HOLD` inside the script.

## Monitoring

```bash
squeue -u $USER -o "%.14i %.16j %.8T %.10M %R"   # names show as van_<sub>
cat fmriprep_results.tsv                 # subject, job id, exit code
tail -f _slurm_logs/fmriprep_vanilla_*.out
```

## Notes

- **Shared FreeSurfer.** For a subject with no FreeSurfer output yet, do not run the vanilla and
  the multi-echo fMRIPrep jobs at the same time; whichever runs second reuses the first one's output.
- **Rerunning a subject.** Move `fmriprep_vanilla/<sub>` and `<sub>.html` aside, then resubmit.
- **Out of memory.** If a job ends `OUT_OF_MEMORY`, resubmit that subject with more memory:
  `sbatch --array=1-1 --mem=100G step1_fmriprep_vanilla.sh <list file containing that subject>`.
- **Held subjects.** `sub-G02` and `sub-G14` are held until leftover files from the old conversion
  are removed at the source (see the comment above `HOLD` in the submit script).
