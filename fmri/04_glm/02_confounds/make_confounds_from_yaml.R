#!/usr/bin/env Rscript

# -------------------------------------------------------------------------
# Script Name: make_confounds_from_yaml.R
# Author:      Anastasios Dadiotis
# Created:     24/11/2025
# Last Modified: 30/11/2025
#
# Description:
#   This script generates GLM-ready confound matrices for fMRI analysis
#   from fMRIPrep-derived confound files, based on a YAML configuration
#   file that defines confound sets.
#
#   It reads:
#       (1) fMRIPrep-derived *_desc-confounds_timeseries.tsv files
#       (2) A YAML configuration file defining confound sets
#       (3) Subject/session/task/pipeline parameters
#
#   and outputs, for each subject/run:
#
#       /GLMs/gambling_task/confounds/<pipeline>/<confset>/<task>/
#           sub-XX_ses-YY_task-TTT[_run-ZZ]_confounds_<confset>.tsv
#
# Pipelines (CLI) and how they are mapped:
#
#   --pipeline fmriprep_original
#       Read from derivatives: data/bids/derivatives/fmriprep_me
#       Write under:           GLMs/gambling_task/confounds/fmriprep_original
#
#   --pipeline tedana
#       Read from derivatives: data/bids/derivatives/fmriprep_me
#       Write under:           GLMs/gambling_task/confounds/tedana
#
#   --pipeline robust_tedana
#       Read from derivatives: data/bids_mppca_denoised/derivatives/fmriprep_me
#       Write under:           GLMs/gambling_task/confounds/robust_tedana
#
#   --pipeline mppca_optcom   (Option 1, added 19/11/2026)
#       Read from derivatives: data/bids_mppca_denoised/derivatives/fmriprep_me
#       Write under:           GLMs/gambling_task/confounds/mppca_optcom
#       For a confound set with `tedana_rejected:`, run
#       add_tedana_rejected.py afterwards to append the tedana components.
#
#   --pipeline vanilla        (Option 2, added 19/11/2026)
#       Read from derivatives: data/bids/derivatives/fmriprep_vanilla
#       Write under:           GLMs/gambling_task/confounds/vanilla
# Scrubbing logic:
#   For each run, we define outlier volumes as:
#
#       std_dvars > dvars_thresh  OR  FD > 0.5
#
#   where:
#
#       raw_dvars_thresh = quantile(std_dvars, 0.90)   # 10% highest DVARS
#       dvars_thresh     = max(raw_dvars_thresh, 1.5)  # safety guard
#
#   Outliers (plus nbefore/nafter neighbors) are encoded in a single
#   scrubbing regressor:
#
#       scrub_10percDVARS_FD
#
#   which is then included or not via the YAML "columns" section.
#
# Usage examples:
#
#   # TEDANA pipeline, SkewedGambling with runs and simple_tedana_set
#   Rscript make_confounds_from_yaml.R \
#     --pipeline tedana \
#     --task SkewedGambling \
#     --session S01 \
#     --runs "run-01,run-02,run-03" \
#     --yaml $TIGER_ROOT/code/04_glm/00_configs/confound_sets.yml \
#     --confset simple_tedana_set
#
#   # TEDANA pipeline, SkewedGambling with runs and simple_tedana_set_no_scrub
#    Rscript make_confounds_from_yaml.R \
#      --pipeline tedana \
#      --task SkewedGambling \
#      --session S01 \
#      --runs "run-01,run-02,run-03" \
#      --yaml $TIGER_ROOT/code/04_glm/00_configs/confound_sets.yml \
#      --confset simple_tedana_set_no_scrub
# 
#   # TEDANA pipeline, Hariri without runs
#   Rscript make_confounds_from_yaml.R \
#     --pipeline tedana \
#     --task Hariri \
#     --session S01 \
#     --yaml $TIGER_ROOT/code/04_glm/00_configs/confound_sets.yml \
#     --confset simple_tedana_set
#
#   # fMRIPrep original, all tasks, full_set (example for SkewedGambling)
#   Rscript make_confounds_from_yaml.R \
#     --pipeline fmriprep_original \
#     --task SkewedGambling \
#     --session S01 \
#     --runs "run-01,run-02,run-03" \
#     --yaml $TIGER_ROOT/code/04_glm/00_configs/confound_sets.yml \
#     --confset full_set
# -------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(readr)
  library(stringr)
  library(yaml)
})

# ------------------------- CLI options -------------------------

option_list <- list(
  make_option("--pipeline", type = "character",
              help = "Pipeline: fmriprep_original, tedana, robust_tedana, mppca_optcom or vanilla"),
  make_option("--task",     type = "character",
              help = "Task name, e.g. SkewedGambling, Hariri, PartlyCloudy, BigBuckBunny"),
  make_option("--session",  type = "character", default = "S01",
              help = "Session label WITHOUT 'ses-' prefix (default: S01)"),
  make_option("--subject",  type = "character", default = NULL,
              help = "Specific subject ID (e.g. sub-C01 or C01). If omitted, process all."),
  make_option("--subject_list", type = "character", default = NULL,
              help = "Comma-separated subject IDs (sub- prefix optional). Subjects without derivatives are skipped with a warning."),
  make_option("--runs",     type = "character", default = NULL,
              help = "Comma-separated run labels, e.g. 'run-01,run-02,run-03'. If NULL, assumes no run part in filename."),
  make_option("--base_path", type = "character",
              default = Sys.getenv("TIGER_ROOT", "/path/to/Tiger"),
              help = "Base project path (default: $TIGER_ROOT)"),
  make_option("--yaml", type = "character",
              help = "Path to confound_sets.yml"),
  make_option("--confset", type = "character",
              help = "Name of confound set defined in confound_sets.yml")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (any(sapply(list(opt$pipeline, opt$task, opt$yaml, opt$confset), is.null))) {
  stop("You must provide --pipeline, --task, --yaml, and --confset.")
}

pipeline_cli <- opt$pipeline
task         <- opt$task
session_raw  <- opt$session
subject_one  <- opt[["subject", exact = TRUE]]   # exact: opt$subject would partial-match subject_list
runs_arg     <- opt$runs
base_path    <- opt$base_path
yaml_file    <- opt$yaml
confset_id   <- opt$confset

# Normalize session to 'ses-XX'
session_norm <- if (startsWith(session_raw, "ses-")) session_raw else paste0("ses-", session_raw)

# Map CLI pipeline to derivatives read folder (same logic as motion script)



pipeline_read_map <- c(
  "fmriprep_original" = "fmriprep_me",
  "tedana"            = "fmriprep_me",
  "robust_tedana"     = "fmriprep_me",
  # Option 1: MPPCA + fMRIPrep-ME optimally combined MNI data (tedana rejected
  # components are appended afterwards by add_tedana_rejected.py)
  "mppca_optcom"      = "fmriprep_me",
  # Option 2: raw data, vanilla fMRIPrep
  "vanilla"           = "fmriprep_vanilla"
)

# pipelines whose fMRIPrep run used the MPPCA-denoised BIDS tree
mppca_pipelines <- c("robust_tedana", "mppca_optcom")

if (!pipeline_cli %in% names(pipeline_read_map)) {
  stop("Invalid --pipeline. Use one of: ",
       paste(names(pipeline_read_map), collapse = ", "))
}

pipeline_read   <- pipeline_read_map[[pipeline_cli]]
pipeline_folder <- pipeline_cli   # folder under GLMs/confounds

# Parse runs
if (!is.null(runs_arg) && nchar(runs_arg) > 0) {
  run_labels <- strsplit(runs_arg, ",")[[1]] |> trimws()
} else {
  run_labels <- NULL
}

# ---------------------- Load YAML confound sets ----------------------

cfg <- yaml::read_yaml(yaml_file)
if (!"confound_sets" %in% names(cfg)) {
  stop("YAML must have a top-level 'confound_sets' key.")
}
if (!confset_id %in% names(cfg$confound_sets)) {
  stop("Confound set '", confset_id, "' not found in YAML.")
}

confset <- cfg$confound_sets[[confset_id]]

# ---------------------- Scrubbing settings ---------------------------

scrub_cfg <- confset$scrubbing
cols_cfg  <- confset$columns

`%||%` <- function(x, y) if (is.null(x)) y else x

if (is.null(scrub_cfg$use))       scrub_cfg$use       <- TRUE
if (is.null(scrub_cfg$use_dvars)) scrub_cfg$use_dvars <- TRUE
if (is.null(scrub_cfg$use_fd))    scrub_cfg$use_fd    <- TRUE

nbefore <- as.integer(scrub_cfg$nbefore %||% 0)
nafter  <- as.integer(scrub_cfg$nafter  %||% 0)

fd_threshold_cfg <- as.numeric(scrub_cfg$fd_threshold %||% 0.5)

message("Confound set: ", confset_id)
message("  scrubbing use:     ", scrub_cfg$use)
message("  use_dvars:         ", scrub_cfg$use_dvars)
message("  use_fd:            ", scrub_cfg$use_fd)
message("  fd_threshold cfg:  ", fd_threshold_cfg)
message("  nbefore / nafter:  ", nbefore, " / ", nafter)

# -------------------------- Paths & subjects -------------------------

deriv_root <- if (pipeline_cli %in% mppca_pipelines) {
  file.path(base_path, "data", "bids_mppca_denoised", "derivatives", pipeline_read)
} else {
  file.path(base_path, "data", "bids", "derivatives", pipeline_read)
}

# GLM output root
glm_root      <- file.path(base_path, "GLMs", "gambling_task")
conf_root_top <- file.path(glm_root, "confounds")

subject_folders <- list.dirs(deriv_root, recursive = FALSE, full.names = TRUE)
subject_folders <- subject_folders[grepl("^sub-", basename(subject_folders))]

if (!is.null(opt$subject_list) && nzchar(opt$subject_list)) {
  wanted <- trimws(strsplit(opt$subject_list, ",")[[1]])
  wanted <- ifelse(startsWith(wanted, "sub-"), wanted, paste0("sub-", wanted))
  missing_subj <- setdiff(wanted, basename(subject_folders))
  if (length(missing_subj) > 0) {
    warning("No derivatives under ", deriv_root, " for: ", paste(missing_subj, collapse = ", "))
  }
  subject_folders <- subject_folders[basename(subject_folders) %in% wanted]
}

if (!is.null(subject_one)) {
  if (!startsWith(subject_one, "sub-")) {
    subject_one <- paste0("sub-", subject_one)
  }
  subject_folders <- subject_folders[basename(subject_folders) == subject_one]
  if (length(subject_folders) == 0) {
    stop("Subject ", subject_one, " not found under ", deriv_root)
  }
}

if (length(subject_folders) == 0) {
  stop("No subject folders (sub-*) found under ", deriv_root)
}

message("Pipeline (CLI):          ", pipeline_cli)
message("Reading from derivatives:", pipeline_read)
message("Writing under:           ", file.path(conf_root_top, pipeline_folder, confset_id))
message("Task:                    ", task)
message("Session:                 ", session_norm)
if (!is.null(subject_one)) message("Subject:                 ", subject_one)
if (!is.null(run_labels))  message("Runs:                    ", paste(run_labels, collapse = ", "))

# ---------------- Helper: add motion outliers (scrubbing) ------------

add_motion_outliers <- function(confounds,
                                nbefore = 0,
                                nafter  = 0,
                                use_dvars = TRUE,
                                use_fd    = TRUE,
                                fd_threshold = 0.5) {

  if (isFALSE(use_dvars) && isFALSE(use_fd)) {
    return(confounds)
  }

  if (use_dvars && !"std_dvars" %in% names(confounds)) {
    stop("Confounds file must contain 'std_dvars' for DVARS scrubbing.")
  }
  if (use_fd && !"framewise_displacement" %in% names(confounds)) {
    stop("Confounds file must contain 'framewise_displacement' for FD scrubbing.")
  }

  confounds$std_dvars <- suppressWarnings(as.numeric(confounds$std_dvars))
  confounds$FD        <- suppressWarnings(as.numeric(confounds$framewise_displacement))

  n_vol <- nrow(confounds)

  if (use_dvars) {
    raw_dvars_thresh <- suppressWarnings(
      quantile(confounds$std_dvars, 0.90, na.rm = TRUE)
    )
    dvars_threshold <- max(raw_dvars_thresh, 1.5)
  } else {
    dvars_threshold <- NA_real_
  }

  if (!use_fd) {
    fd_threshold <- NA_real_
  }

  is_outlier <- rep(FALSE, n_vol)

  if (use_dvars && !is.na(dvars_threshold)) {
    is_outlier <- is_outlier | (confounds$std_dvars > dvars_threshold)
  }
  if (use_fd && !is.na(fd_threshold)) {
    is_outlier <- is_outlier | (confounds$FD > fd_threshold)
  }

  if (nbefore > 0 || nafter > 0) {
    idx <- which(is_outlier)
    expanded <- rep(FALSE, n_vol)
    for (i in idx) {
      low  <- max(1,     i - nbefore)
      high <- min(n_vol, i + nafter)
      expanded[low:high] <- TRUE
    }
    is_outlier <- expanded
  }

  confounds$scrub_10percDVARS_FD <- as.integer(is_outlier)

  confounds
}

# --------------------- Helper: select confounds ----------------------

select_confounds_from_cfg <- function(confounds, cols_cfg) {

  cols_to_keep <- character(0)

  if (isTRUE(cols_cfg$include_motion_outliers)) {
    if ("scrub_10percDVARS_FD" %in% names(confounds)) {
      cols_to_keep <- c(cols_to_keep, "scrub_10percDVARS_FD")
    } else {
      warning("scrub_10percDVARS_FD not found in confounds.")
    }
  }

  if (!is.null(cols_cfg$include) && length(cols_cfg$include) > 0) {
    cols_to_keep <- c(cols_to_keep, cols_cfg$include)
  }

  cols_to_keep <- unique(cols_to_keep)

  missing_cols <- setdiff(cols_to_keep, names(confounds))
  if (length(missing_cols) > 0) {
    warning("Some requested confound columns not found: ",
            paste(missing_cols, collapse = ", "),
            "\nThey will be silently dropped for this file.")
  }

  keep_actual <- intersect(cols_to_keep, names(confounds))
  if (length(keep_actual) == 0) {
    stop("No confound columns left after selection; check your YAML and the confounds file.")
  }

  confounds[, keep_actual, drop = FALSE]
}


#-------------------------- Helper sanitize confouns ----------------------
# make sure no NA values are present in the confound files and replace them with 0, also ecerything is numeric
sanitize_confounds_for_fsl <- function(df) {
  df[] <- lapply(df, function(x) {
    x <- suppressWarnings(as.numeric(x))
    x[is.na(x)] <- 0
    x
  })
  df
}


# ------------------------- Main loop ---------------------------------

for (subject_path in subject_folders) {

  subj_id <- basename(subject_path)
  message("---- Subject: ", subj_id, " ----")

  func_path <- file.path(subject_path, session_norm, "func")
  if (!dir.exists(func_path)) {
    warning("  No func directory for ", subj_id, " session ", session_norm, "; skipping.")
    next
  }

  if (is.null(run_labels)) {
    patterns <- paste0("task-", task, "_desc-confounds_timeseries.tsv")
  } else {
    patterns <- paste0("task-", task, "_", run_labels, "_desc-confounds_timeseries.tsv")
  }

  for (pattern in patterns) {

    conf_files <- list.files(func_path, pattern = pattern, full.names = TRUE)

    if (length(conf_files) == 0) {
      warning("  No confounds file matching '", pattern, "' in ", func_path)
      next
    }

    for (confound_file in conf_files) {

      message("  Processing: ", basename(confound_file))

      confounds <- read.delim(confound_file, check.names = TRUE)

      if (isTRUE(scrub_cfg$use)) {
        confounds <- add_motion_outliers(
          confounds,
          nbefore      = nbefore,
          nafter       = nafter,
          use_dvars    = scrub_cfg$use_dvars %||% FALSE,
          use_fd       = scrub_cfg$use_fd    %||% FALSE,
          fd_threshold = fd_threshold_cfg
        )
      }

      selected_confounds <- select_confounds_from_cfg(confounds, cols_cfg)
      selected_confounds <- sanitize_confounds_for_fsl(selected_confounds)

      # checks to ensure no NA values are present
      if (any(is.na(selected_confounds))) {
              stop("NA values remain in confounds after sanitization — this should never happen.")
            }


      # --------- Build clean output path under GLMs/gambling_task/confounds -----

      # Parse subject, session, task, run from filename
      # e.g. sub-C01_ses-S01_task-SkewedGambling_run-01_desc-confounds_timeseries.tsv
      # or   sub-C01_ses-S01_task-Hariri_desc-confounds_timeseries.tsv
      fname <- basename(confound_file)
      m <- stringr::str_match(
        fname,
        "^(.+)_ses-([^_]+)_task-([^_]+)(?:_(run-[0-9]+))?_desc-confounds_timeseries\\.tsv$"
      )

      if (any(is.na(m[, 1:4]))) {
        stop("Could not parse confound filename: ", fname)
      }

      sub_id   <- m[1, 2]
      ses_lab  <- m[1, 3]            # e.g. "S01"
      task_lab <- m[1, 4]
      run_lab  <- m[1, 5]           # may be NA

      # Folder structure: confounds/<pipeline>/<confset>/<task>/subject
      task_dir <- file.path(conf_root_top, pipeline_folder, confset_id, task_lab, subj_id)
      dir.create(task_dir, recursive = TRUE, showWarnings = FALSE)

      run_part <- if (!is.na(run_lab) && nzchar(run_lab)) paste0("_", run_lab) else ""

      out_name <- paste0(
        sub_id,
        "_ses-", ses_lab,
        "_task-", task_lab,
        run_part,
        "_confounds_", confset_id, ".tsv"
      )

      output_file <- file.path(task_dir, out_name)

      write.table(selected_confounds,
                  file      = output_file,
                  row.names = FALSE,
                  col.names = FALSE, # no header for FSL
                  sep       = "\t",
                  quote     = FALSE)

      message("    -> wrote ", output_file)
    }
  }
}

message("All done.")
