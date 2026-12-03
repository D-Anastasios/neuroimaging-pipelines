#!/usr/bin/env Rscript

# Author: Anastasios Dadiotis
# Date created: 12/12/2025
# Date last modified: 12/12/2025
# Purpose: Wrapper script to run first-level GLM design generation for all subjects

# -------------------------------------------------------------------
# Wrapper to run first-level GLM design generation for all subjects
# -------------------------------------------------------------------

# CONFIGURATION NOTES:
# - Change model_id to switch between models (e.g., "sanity_check" vs "decoding_craving_model01")
# - Per-trial models will generate many more contrasts (one per trial)
# - Ensure regressors are already generated via make_regressors_from_yaml.R
# -------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# Load main design functions
source(file.path(Sys.getenv("TIGER_ROOT", "/path/to/Tiger"), "code/04_glm/03_designs/create_fsf_from_yaml.R"))

# ------------------------- SETTINGS -------------------------------

base_dir      <- Sys.getenv("TIGER_ROOT", "/path/to/Tiger")
template_file <- file.path(base_dir, "code/04_glm/03_designs/template_level1_gambling.fsf")

task_id       <- "SkewedGambling"
pipeline_id   <- "robust_tedana"
subject_root <- file.path(base_dir, "data/bids_mppca_denoised/derivatives/tedana")
confset_id    <- "simple_tedana_set"     # change if needed
model_id <- "sanity_check"  # change if needed

design_id <- paste(model_id, confset_id, sep = "_")

# Path to dims table
dims_csv <- file.path(
  base_dir,
  "QC/final_bold_info/robust_tedana/SkewedGambling/final_bold_dimensions_robust_tedana_SkewedGambling.csv"
)

# Choose subjects automatically by listing derivatives folder
subject_root <- file.path(base_dir, "data/bids_mppca_denoised/derivatives/tedana")
subjects <- list.dirs(subject_root, recursive = FALSE, full.names = FALSE)
subjects <- subjects[grepl("^sub-", subjects)]
# Excluded: split-session behavioral structure
# Excluded: BOLD filename missing space label in tedana output
subjects <- subjects[!subjects %in% c(
  "sub-G11", "sub-G15",
  "sub-C21",
  "sub-C07", "sub-C29", "sub-G03", "sub-G06"  # handled separately below with partial runs
)]

# If you want to manually test a subset:
# subjects <- c("sub-C01", "sub-C21", "sub-G01")

# Runs for SkewedGambling
runs <- c("run-01", "run-02", "run-03")

message("Running GLM design generation for subjects:")
print(subjects)

# ------------------------- MAIN LOOP ------------------------------

results_all <- list()

for (subj in subjects) {
  message("\n==============================")
  message(" Running subject: ", subj)
  message("==============================\n")

  res <- tryCatch(
    run_single_subject(
      base_dir      = base_dir,
      template_file = template_file,
      subject_id    = subj,
      task_id       = task_id,
      runs          = runs,
      model_id      = model_id,
      confset_id    = confset_id,
      dims_csv      = dims_csv,
      pipeline_id   = pipeline_id,
      use_hpf       = TRUE
    ),
    error = function(e) {
      message("ERROR for ", subj, ": ", e$message)
      return(NULL)
    }
  )

  results_all[[subj]] <- res
}

# Subjects with only 2 available runs — process with their specific run lists
partial_run_subjects <- list(
  "sub-C07" = c("run-01", "run-03"),
  "sub-C29" = c("run-02", "run-03"),
  "sub-G03" = c("run-01", "run-03"),
  "sub-G06" = c("run-01", "run-02")
)

for (subj in names(partial_run_subjects)) {
  message("\n==============================")
  message(" Running subject (partial runs): ", subj)
  message("==============================\n")

  res <- tryCatch(
    run_single_subject(
      base_dir      = base_dir,
      template_file = template_file,
      subject_id    = subj,
      task_id       = task_id,
      runs          = partial_run_subjects[[subj]],
      model_id      = model_id,
      confset_id    = confset_id,
      dims_csv      = dims_csv,
      pipeline_id   = pipeline_id,
      use_hpf       = TRUE
    ),
    error = function(e) {
      message("ERROR for ", subj, ": ", e$message)
      return(NULL)
    }
  )
  results_all[[subj]] <- res
}

# Save a summary of all fsf paths
summary_df <- dplyr::bind_rows(results_all)
write.csv(
  summary_df,
  file = file.path(base_dir, "GLMs/gambling_task/feats/", design_id, pipeline_id, "summary_all_subjects.csv"),
  row.names = FALSE
)

message("\n\nAll subjects processed.\nSummary saved.")
