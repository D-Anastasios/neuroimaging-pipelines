# Diffusion MRI pipeline

Preprocessing and microstructure modelling of multi-shell diffusion MRI (1.8 mm, up to b = 2700, with a reverse-phase-encoded b0 pair), plus a quantitative comparison of two preprocessing pipelines. It runs on a SLURM cluster, and the scripts expect this folder at `$TIGER_ROOT/code_dwi` (see the [top-level README](../README.md#running-it)).

```
BIDS dwi ──► DESIGNER v2 ──┬──► TMI: DTI / DKI / WDKI
                           ├──► NODDI (AMICO)
                           ├──► WMTI (DIPY dki_micro)
                           └──┐
BIDS dwi ──► QSIPrep ─────────┴──► comparison: data quality + model fits in each pipeline's own space
```

## Stages

| Folder | What it does | Entry points |
|---|---|---|
| [`preprocessing/`](preprocessing) | **DESIGNER v2**: MP-PCA denoising, Gibbs-ringing correction (partial Fourier), TOPUP + eddy (`-rpe_pair`), B1 bias correction. Detects magnitude or complex (phase) data from the BIDS files and builds the matching command. Reads phase-encoding direction, partial Fourier and TE from the JSON sidecars. | `submit_designer_cpu.py` (eddy_openmp), `submit_designer_gpu.py` (eddy_cuda, A100), `run_designer_interactive.py` |
| [`tmi/`](tmi) | **TMI** (in the DESIGNER image): DTI, DKI and WDKI maps. The noise map is divided by the B1 bias field so it matches the bias-corrected DWI intensities. | `submit_tmi_cpu.py`, `run_tmi_interactive.py` |
| [`noddi/`](noddi) | **NODDI** with AMICO; builds the scheme file from FSL bval/bvec. | `submit_noddi_cpu.py`, `run_noddi_interactive.py` |
| [`wmti/`](wmti) | **WMTI** (Fieremans et al., 2011) with DIPY's `dki_micro`: axonal water fraction, intra- and extra-axonal diffusivities, tortuosity, plus a validity mask (FA ≥ 0.4, AWF in [0, 1]). TMI's own WMTI option is disabled in the DESIGNER releases used, so this replaces it. | `submit_wmti_cpu.py` → `fit_wmti.py` |
| [`qsiprep/`](qsiprep) | **QSIPrep 0.23** pilot with settings matched to DESIGNER: native resolution, RPG Gibbs, MP-PCA, TOPUP on the b0 pair. A symlinked BIDS view moves the reverse-PE b0 to `fmap/` with `IntendedFor`; otherwise QSIPrep treats it as a second DWI series and eddy fails. | `make_qsiprep_bids.py` → `submit_qsiprep_pilot.sh`; `make_qsiprep_figure_pages.py` |
| [`comparison/`](comparison) | **DESIGNER vs QSIPrep** on the pilot participants (see below). | `submit_qsiprep_fits.sh` → `compare_pipelines.py` (`run_compare.sh` on SLURM) |

## Pipeline comparison (`comparison/compare_pipelines.py`)

Every metric is computed in each pipeline's **own space**, so neither pipeline pays for an extra interpolation. Only the regions of interest move, through a rigid b0-to-b0 registration. The metrics are:

- **b0 tSNR** over the repeated b = 0 volumes
- **Noise floor:** mean b = 2700 signal relative to b0 in the ventricles. The expected value there is about 3·10⁻⁴, so anything above it is noise floor.
- **Spherical-harmonic fit residuals** for each shell (left-over noise and artefacts)
- **eddy's own SNR and CNR maps**
- **Noise smoothness** (FWHM of the b0 residuals). This separates real SNR gains from gains made by smoothing.
- **Implausible-voxel fractions** for the DKI maps (MK < 0, MK > 3 or non-finite)
- **Agreement between the TMI and NODDI maps** fitted to each pipeline's output

## Design notes

- **One pattern per model:** a `*_utils.py` module holds discovery, command building, status tracking and per-subject logs. A `submit_*` script writes and submits one SLURM job per participant, and a `run_*_interactive.py` script runs the same steps on a node for debugging. Finished participants are skipped unless `--force` is given.
- **Paths** come from `TIGER_ROOT` and `SIF_DIR` (see `config/paths.example.sh`). The SLURM partition, memory and time settings sit at the top of each `*_utils.py`.
