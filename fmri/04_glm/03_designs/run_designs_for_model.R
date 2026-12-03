#!/usr/bin/env Rscript

# Author: Anastasios Dadiotis
# Purpose: Generate first-level FEAT designs (.fsf) for ONE model / confound set.
#
# This is run_all_subjects.R with the model, confound set and pipeline lifted out
# to the command line, so a loop can sweep several models without editing the
# script between runs.
#
# Two ways to decide which runs get a design:
#   * --run_exclusions <tsv>  (Tiger preregistered models): every requested
#     subject gets run-01..03 minus the rows of the exclusion file
#     (subject, run, reason). No hard-coded lists.
#   * no --run_exclusions (legacy): the hard-coded exclusions and partial-run
#     lists of run_all_subjects.R, unchanged.
#
# It writes design.fsf only. It does NOT run FEAT. It also writes
#   GLMs/gambling_task/feats/<design_id>/<pipeline>/design_status.tsv
# one row per subject/run (designed | not_estimated | no_regressors |
# excluded_qc | no_bold | error), merged with rows from earlier calls for
# subjects not processed this time.
#
# Usage:
#   Rscript run_designs_for_model.R \
#       --model tiger_glm1 \
#       --confset motion12_acompcor5 --pipeline vanilla \
#       --run_exclusions $TIGER_ROOT/code/04_glm/00_configs/run_exclusions.tsv \
#       [--base_dir $TIGER_ROOT] [--subjects sub-C01,C05]

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(readr)
})

option_list <- list(
  make_option("--model",    type = "character", help = "Model id in glm_models.yml"),
  make_option("--confset",  type = "character", help = "Confound set id in confound_sets.yml"),
  make_option("--pipeline", type = "character", default = "robust_tedana",
              help = "Preprocessing pipeline: robust_tedana, tedana, mppca_optcom or vanilla [default %default]"),
  make_option("--base_dir", type = "character", default = Sys.getenv("TIGER_ROOT", "/path/to/Tiger"),
              help = "Project root [default %default]"),
  make_option("--task",     type = "character", default = "SkewedGambling"),
  make_option("--subjects", type = "character", default = NULL,
              help = "Optional comma-separated subject subset (e.g. sub-C01,C05)"),
  make_option("--run_exclusions", type = "character", default = NULL,
              help = "TSV (subject, run, reason) of runs dropped at QC; replaces the hard-coded lists")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$model) || is.null(opt$confset)) {
  stop("Both --model and --confset are required.")
}

base_dir      <- opt$base_dir
model_id      <- opt$model
confset_id    <- opt$confset
pipeline_id   <- opt$pipeline
task_id       <- opt$task

source(file.path(base_dir, "code/04_glm/03_designs/create_fsf_from_yaml.R"))

template_file <- file.path(base_dir, "code/04_glm/03_designs/template_level1_gambling.fsf")
dims_csv      <- file.path(base_dir, "QC/final_bold_info", pipeline_id, task_id,
                           sprintf("final_bold_dimensions_%s_%s.csv", pipeline_id, task_id))
design_id     <- paste(model_id, confset_id, sep = "_")
runs          <- c("run-01", "run-02", "run-03")

subject_root <- switch(pipeline_id,
  robust_tedana = file.path(base_dir, "data/bids_mppca_denoised/derivatives/tedana"),
  mppca_optcom  = file.path(base_dir, "data/bids_mppca_denoised/derivatives/fmriprep_me"),
  vanilla       = file.path(base_dir, "data/bids/derivatives/fmriprep_vanilla"),
  file.path(base_dir, "data/bids/derivatives/tedana")
)

available <- list.dirs(subject_root, recursive = FALSE, full.names = FALSE)
available <- available[grepl("^sub-", available)]

norm_sub <- function(x) { x <- trimws(x); ifelse(startsWith(x, "sub-"), x, paste0("sub-", x)) }
requested <- if (!is.null(opt$subjects)) norm_sub(strsplit(opt$subjects, ",")[[1]]) else NULL

extra_rows <- list()   # status rows for runs that never reach run_single_subject
add_row <- function(subj, run, status, reason) {
  extra_rows[[length(extra_rows) + 1]] <<- data.frame(
    subject = subj, task = task_id, pipeline = pipeline_id, run = run,
    status = status, reason = reason, n_evs = NA_integer_, n_contrasts = NA_integer_,
    omitted_evs = "", fsf = "", summary = "", stringsAsFactors = FALSE)
}
clear_design <- function(subj, run) {
  unlink(file.path(base_dir, "GLMs/gambling_task/feats", design_id, pipeline_id, task_id,
                   subj, run, c("design.fsf", "design_summary.txt", "NOT_ESTIMATED.txt")))
}

if (!is.null(opt$run_exclusions)) {
  # ------------------------------------------------------------------
  # Config-driven run selection (Tiger preregistered models)
  # ------------------------------------------------------------------
  if (!file.exists(opt$run_exclusions)) stop("--run_exclusions not found: ", opt$run_exclusions)
  excl <- read.delim(opt$run_exclusions, stringsAsFactors = FALSE, colClasses = "character")
  if (!all(c("subject", "run") %in% names(excl))) stop("run_exclusions needs columns subject, run")
  if (nrow(excl) > 0) excl$subject <- norm_sub(excl$subject)

  subjects <- if (is.null(requested)) available else requested
  run_plan <- list()
  for (subj in subjects) {
    if (!subj %in% available) {
      for (r in runs) add_row(subj, r, "no_bold", paste("no BOLD folder under", subject_root))
      next
    }
    ex <- excl[excl$subject == subj, , drop = FALSE]
    for (r in intersect(runs, ex$run)) {
      add_row(subj, r, "excluded_qc", paste("run_exclusions.tsv:", ex$reason[ex$run == r][1]))
      clear_design(subj, r)
    }
    keep <- setdiff(runs, ex$run)
    if (length(keep) > 0) run_plan[[subj]] <- keep
  }
  exclusion_source <- opt$run_exclusions
} else {
  # ------------------------------------------------------------------
  # Legacy: same exclusions as run_all_subjects.R
  #   G11, G15 -> split-session behavioural structure (regressors land in
  #               pre_pause/ and after_pause/, which the design stage cannot see)
  #   C21      -> BOLD filename missing the space label in tedana output
  #               (only matters for the pipelines that read tedana's image)
  #   C07, C29, G03, G06 -> only two usable runs, handled separately below
  # ------------------------------------------------------------------
  partial_run_subjects <- list(
    "sub-C07" = c("run-01", "run-03"),
    "sub-C29" = c("run-02", "run-03"),
    "sub-G03" = c("run-01", "run-03"),
    "sub-G06" = c("run-01", "run-02")
  )
  excluded <- c("sub-G11", "sub-G15")
  if (pipeline_id %in% c("robust_tedana", "tedana")) excluded <- c(excluded, "sub-C21")
  subjects <- available[!available %in% c(excluded, names(partial_run_subjects))]

  if (!is.null(requested)) {
    subjects             <- subjects[subjects %in% requested]
    partial_run_subjects <- partial_run_subjects[names(partial_run_subjects) %in% requested]
  }
  run_plan <- c(setNames(rep(list(runs), length(subjects)), subjects), partial_run_subjects)
  exclusion_source <- "legacy hard-coded lists"
}

message("=======================================================")
message("Model      : ", model_id)
message("Confounds  : ", confset_id)
message("Pipeline   : ", pipeline_id)
message("Design id  : ", design_id)
message("Run QC     : ", exclusion_source)
message("Subjects   : ", length(run_plan), " with at least one run to design")
message("=======================================================")

results_all <- list()
for (subj in names(run_plan)) {
  message("\n--- ", subj, " (", paste(run_plan[[subj]], collapse = ", "), ") ---")
  results_all[[subj]] <- tryCatch(
    run_single_subject(
      base_dir      = base_dir,
      template_file = template_file,
      subject_id    = subj,
      task_id       = task_id,
      runs          = run_plan[[subj]],
      model_id      = model_id,
      confset_id    = confset_id,
      dims_csv      = dims_csv,
      pipeline_id   = pipeline_id,
      use_hpf       = TRUE
    ),
    error = function(e) {
      message("ERROR for ", subj, ": ", e$message)
      do.call(rbind, lapply(run_plan[[subj]], function(r) {
        data.frame(subject = subj, task = task_id, pipeline = pipeline_id, run = r,
                   status = "error", reason = e$message, n_evs = NA_integer_,
                   n_contrasts = NA_integer_, omitted_evs = "", fsf = "", summary = "",
                   stringsAsFactors = FALSE)
      }))
    }
  )
}

status_df <- dplyr::bind_rows(c(results_all, extra_rows))
out_dir <- file.path(base_dir, "GLMs/gambling_task/feats", design_id, pipeline_id)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Legacy summary (designed runs only, same columns as before)
designed <- status_df[status_df$status == "designed", c("subject", "task", "pipeline", "run", "fsf", "summary")]
write.csv(designed, file.path(out_dir, "summary_all_subjects.csv"), row.names = FALSE)

n_this_call <- sum(status_df$status == "designed")
tab_this    <- table(status_df$status)

# Status table, merged with rows for subjects not processed in this call
status_file <- file.path(out_dir, "design_status.tsv")
if (file.exists(status_file) && nrow(status_df) > 0) {
  old <- read.delim(status_file, stringsAsFactors = FALSE, colClasses = "character")
  old <- old[!old$subject %in% unique(status_df$subject), , drop = FALSE]
  status_df[] <- lapply(status_df, as.character)
  status_df <- dplyr::bind_rows(old, status_df)
}
status_df <- status_df[order(status_df$subject, status_df$run), , drop = FALSE]
write.table(status_df, status_file, sep = "\t", row.names = FALSE, quote = FALSE, na = "")

tab <- table(status_df$status)
message("\nDesigns written: ", n_this_call)
message("Run status: ", paste(sprintf("%s=%d", names(tab_this), as.integer(tab_this)), collapse = ", "),
        "   (whole status table: ", paste(sprintf("%s=%d", names(tab), as.integer(tab)), collapse = ", "), ")")
message("Summary: ", file.path(out_dir, "summary_all_subjects.csv"))
message("Status:  ", status_file)

# Non-zero exit only for real errors; not_estimated / excluded / missing
# behaviour are expected outcomes and are in the status table.
if (any(status_df$status == "error" & status_df$subject %in% names(run_plan))) {
  message("Some runs ended in 'error' -- see ", status_file)
  quit(status = 1)
}
