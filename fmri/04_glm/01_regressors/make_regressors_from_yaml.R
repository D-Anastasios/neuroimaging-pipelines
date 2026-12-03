#!/usr/bin/env Rscript

# Author: Anastasios Dadiotis
# Date:   12/12/2025  (Tiger preregistered-GLM extensions: 20/11/2026)
#
# Description:
# Generic regressor extractor driven by YAML model definitions.
# Designed for the Skewed Gambling Task behavioral file.
#
# USAGE NOTES:
# - scale: true mean-centres a parametric value within run, on the trials that
#   survive filtering and NA-dropping. Add scale_method: zscore to also divide
#   by the run SD (old behaviour; makes beta units run-dependent).
# - transform: square | abs  (optional) is applied to the value BEFORE centring,
#   e.g. Variance = sd^2 (value: sd, transform: square), |Skew| (value: Skew,
#   transform: abs). Filters always see the raw column.
# - filter conditions: >, <, ==, >=, <=, !=
# - Derived column available to every model: loss_prob = sum of the
#   probabilities of the gamble's negative outcomes. latent_mood is joined from
#   --latent_mood_file when (and only when) a model references it.
# - drop_if_constant: true (rating modulators) -> if the value has zero
#   variance in a run (or < 2 events), the EV is not written for that run
#   (--zero_variance_rating_pm drop, default) or written as zeros (keep_zero).
# - Every run gets ev_manifest.tsv: one row per EV with n_events, the value SD
#   before centring and a status (ok | kept_zero | dropped_zero_variance |
#   empty | zero_variance). The design stage reads it to leave out EVs that
#   have no usable events in that run (models with fsl: omit_empty_evs, the
#   default; legacy models keep writing every file exactly as before).
# - Set per_trial: true in YAML to generate one TSV per trial
# - Default behavior (per_trial omitted or false): one TSV per run with all trials
# - Per-trial files named: EV##_<name>_trial###.tsv, where ### is the TRUE
#   within-run trial number (trials.thisN + 1), not the position in the file
#   list. Numbers are therefore non-contiguous when trials are dropped.
#   A sidecar EV##_<name>_trialmap.tsv maps cope order -> trial number.
#
# Usage example:
#   conda activate r-env
#   Rscript make_regressors_from_yaml.R \
#       --behav_root $TIGER_ROOT/data/behavioural \
#       --model tiger_glm1 \
#       --yaml $TIGER_ROOT/code/04_glm/00_configs/glm_models.yml \
#       --glms_root $TIGER_ROOT/GLMs \
#       --verbose
#
# Optional:
#   --subjects C01,C02,G01   (process only subset; sub- prefix accepted)
#   --latent_mood_file <tsv> (subject, run, trial, latent_mood)
#   --zero_variance_rating_pm drop|keep_zero
#   --behav_run_map <tsv>    (subject, behav_file, block, bids_run, confirmed):
#                            participants listed there are processed ONLY
#                            through their confirmed rows; unconfirmed ->
#                            skipped with a warning.
#
# Output structure:
#   <GLMs>/<task_folder>/regressors/<model_id>/sub-<ID>/run<k>/EVxx_name.tsv
#   If exactly 2 matching CSVs per subject (and no run map):
#     .../sub-<ID>/pre_pause/run<k>/...
#     .../sub-<ID>/after_pause/run<k>/...

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(readr)
  library(yaml)
  library(glue)
  library(tidyr)
  library(stringr)
  library(lubridate)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

# shared per-model settings (glm_settings.R lives in ../utils)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_path)), "..", "utils", "glm_settings.R"))

# ------------------------- CLI options -------------------------
option_list <- list(
  make_option("--behav_root", type = "character",
              help = "Root dir containing subject folders (e.g., .../behavioural)"),
  make_option("--subjects", type = "character", default = NULL,
              help = "Optional comma-separated list of subjects (e.g., 'C01,C02,G01'; sub- prefix accepted). If omitted, auto-discover."),
  make_option("--model", type = "character",
              help = "Model name as defined in glm_models.yml"),
  make_option("--yaml", type = "character",
              help = "Path to glm_models.yml"),

  # provide EITHER out_dir OR glms_root
  make_option("--out_dir", type = "character", default = NULL,
              help = "FINAL regressors root to write into (e.g., /mnt/.../GLMs/gambling_task/regressors). If provided, used as-is."),
  make_option("--glms_root", type = "character", default = NULL,
              help = "GLMs root directory (e.g., /mnt/.../GLMs). If out_dir is not provided, output becomes <glms_root>/<task_folder>/regressors."),

  make_option("--latent_mood_file", type = "character", default = NULL,
              help = "TSV with subject, run, trial, latent_mood. Required only by models that use latent_mood."),
  make_option("--zero_variance_rating_pm", type = "character", default = "drop",
              help = "For EVs with drop_if_constant: drop (default) or keep_zero"),
  make_option("--behav_run_map", type = "character", default = NULL,
              help = "TSV mapping behavioural file/block -> BIDS run for split-file participants"),

  make_option("--verbose", action = "store_true", default = FALSE,
              help = "Verbose logging")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (any(sapply(list(opt$behav_root, opt$model, opt$yaml), is.null))) {
  stop("Missing arguments. Required: --behav_root --model --yaml and ( --out_dir OR --glms_root )")
}
if (is.null(opt$out_dir) && is.null(opt$glms_root)) {
  stop("You must provide either --out_dir (final regressors root) OR --glms_root (GLMs root).")
}
if (!opt$zero_variance_rating_pm %in% c("drop", "keep_zero")) {
  stop("--zero_variance_rating_pm must be 'drop' or 'keep_zero'")
}

behav_root <- opt$behav_root
model_id   <- opt$model
yaml_file  <- opt$yaml
verbose    <- isTRUE(opt$verbose)
zero_var_mode <- opt$zero_variance_rating_pm

vcat <- function(...) if (verbose) message(...)

# ------------------------- Load YAML ---------------------------
cfg <- yaml::read_yaml(yaml_file)
if (!"models" %in% names(cfg)) stop("YAML file must have a top-level 'models' key.")
if (!model_id %in% names(cfg$models)) stop("Model '", model_id, "' not found in YAML: ", yaml_file)

model <- cfg$models[[model_id]]
if (is.null(model$evs) || length(model$evs) == 0) stop("Model '", model_id, "' has no 'evs' defined.")
if (is.null(model$task)) stop("Model '", model_id, "' must define a 'task' field in YAML.")

settings  <- resolve_fsl_settings(model)
task_name <- as.character(model$task)

# Map YAML task -> GLM folder name
task_to_glm_folder <- function(task_name) {
  switch(task_name,
         "SkewedGambling" = "gambling_task",
         "Hariri"         = "hariri_task",
         "BigBuckBunny"   = "big_buck_bunny_task",
         "PartlyCloudy"   = "partly_cloudy_task",
         paste0(tolower(task_name), "_task")
  )
}
glm_task_folder <- task_to_glm_folder(task_name)

# Decide out_root:
# - if user gives out_dir: use it as-is
# - else: build from glms_root + task folder
out_root <- if (!is.null(opt$out_dir)) {
  opt$out_dir
} else {
  file.path(opt$glms_root, glm_task_folder, "regressors")
}

if (!is.null(opt$out_dir) && grepl(paste0("/", glm_task_folder, "/regressors$"), opt$out_dir)) {
  vcat("out_dir already looks task-specific: ", opt$out_dir)
}

message("Model: ", model_id)
message("Task : ", task_name, "  (-> ", glm_task_folder, ")")
message("YAML : ", yaml_file)
message("Behav: ", behav_root)
message("Out  : ", out_root)
message("Empty/zero-variance EVs: ",
        if (settings$omit_empty_evs) "omitted from the run (manifest)" else "written as before (legacy)",
        "; rating PMs with zero variance: ", zero_var_mode)

# ------------------- Latent mood (only if used) -------------------
ev_uses_column <- function(ev, col) {
  identical(ev$value, col) || identical(ev$filter$column, col) ||
    identical(ev$onset, col) || identical(ev$duration, col)
}
needs_latent <- any(vapply(model$evs, ev_uses_column, logical(1), col = "latent_mood"))

strip_sub <- function(x) sub("^sub-", "", trimws(as.character(x)))

load_latent_mood <- function(path) {
  if (is.null(path) || !nzchar(path)) {
    stop("Model '", model_id, "' uses latent_mood, but no --latent_mood_file was given. ",
         "The latent-state model output must exist before this model can be built.")
  }
  if (!file.exists(path)) {
    stop("Model '", model_id, "' uses latent_mood, but the file does not exist yet: ", path,
         "\nExpected columns: subject, run, trial, latent_mood (one row per trial).")
  }
  lm <- read_tsv(path, show_col_types = FALSE)
  need <- c("subject", "run", "trial", "latent_mood")
  miss <- setdiff(need, names(lm))
  if (length(miss) > 0) stop("latent mood file is missing column(s): ", paste(miss, collapse = ", "))
  lm %>%
    transmute(subject = strip_sub(subject),
              run     = as.integer(sub("^run-?0*", "", as.character(run))),
              trial   = as.integer(trial),
              latent_mood = as.numeric(latent_mood))
}
latent_tab <- if (needs_latent) load_latent_mood(opt$latent_mood_file) else NULL
if (needs_latent) message("Latent mood: ", opt$latent_mood_file, " (", nrow(latent_tab), " rows)")

# ------------------- Behavioural run map (optional) -------------------
behav_map <- NULL
if (!is.null(opt$behav_run_map) && nzchar(opt$behav_run_map)) {
  if (!file.exists(opt$behav_run_map)) stop("--behav_run_map not found: ", opt$behav_run_map)
  behav_map <- read_tsv(opt$behav_run_map, show_col_types = FALSE, col_types = cols(.default = "c"))
  need <- c("subject", "behav_file", "block", "bids_run", "confirmed")
  miss <- setdiff(need, names(behav_map))
  if (length(miss) > 0) stop("behav_run_map is missing column(s): ", paste(miss, collapse = ", "))
  behav_map$subject <- strip_sub(behav_map$subject)
}

# --------------------- Subject discovery -----------------------
discover_subjects <- function(behav_root) {
  dirs <- list.dirs(behav_root, full.names = FALSE, recursive = FALSE)
  dirs <- dirs[dirs != "" & !grepl("^\\.", dirs)]
  dirs
}

subjects <- if (!is.null(opt$subjects)) {
  str_split(opt$subjects, ",", simplify = TRUE) |> as.character() |> strip_sub()
} else {
  discover_subjects(behav_root)
}
subjects <- subjects[subjects != ""]
message("Subjects: ", paste(subjects, collapse = ", "))

# ------------------- Task -> filename matching -----------------
task_patterns <- list(
  SkewedGambling = c("_task_isi_fmri_"),
  Hariri         = c("_Hariri_Task_"),
  BigBuckBunny   = c("_big_buck_bunny_"),
  PartlyCloudy   = c("_partly_cloudy_")
)

get_task_patterns <- function(task_name) {
  if (task_name %in% names(task_patterns)) return(task_patterns[[task_name]])
  return(c(task_name))
}

parse_timestamp_from_filename <- function(fname) {
  m <- str_match(fname, "(\\d{4}-\\d{2}-\\d{2})_(\\d{2})h(\\d{2})\\.(\\d{2})\\.(\\d{3})")
  if (any(is.na(m))) return(NA)
  date_part <- m[2]
  hh <- m[3]; mm <- m[4]; ss <- m[5]; ms <- m[6]
  ts <- paste0(date_part, " ", hh, ":", mm, ":", ss, ".", ms)
  suppressWarnings(lubridate::ymd_hms(ts, tz = "UTC"))
}

select_matching_csvs <- function(subject_dir, subject_id, task_name) {
  pats <- get_task_patterns(task_name)
  all_csv <- list.files(subject_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(all_csv) == 0) return(tibble())

  bn <- basename(all_csv)
  keep <- rep(FALSE, length(all_csv))
  for (p in pats) keep <- keep | grepl(p, bn, fixed = TRUE)

  matched <- all_csv[keep]
  if (length(matched) == 0) return(tibble())

  ts_vec <- sapply(basename(matched), parse_timestamp_from_filename)
  ts_posix <- as.POSIXct(ts_vec, origin = "1970-01-01", tz = "UTC")

  tibble(
    subject = subject_id,
    file    = matched,
    base    = basename(matched),
    ts      = ts_posix
  ) %>%
    mutate(ts_is_na = is.na(ts)) %>%
    arrange(ts_is_na, ts)
}

label_sessions <- function(df_files) {
  n <- nrow(df_files)
  if (n == 1) {
    df_files$session_suffix <- ""   # no folder
    return(df_files)
  }
  if (n == 2) {
    df_files$session_suffix <- c("pre_pause", "after_pause")
    return(df_files)
  }
  df_files$session_suffix <- paste0("part", sprintf("%02d", seq_len(n)))
  df_files$session_suffix[1] <- "pre_pause"
  df_files$session_suffix[n] <- "after_pause"
  df_files
}

# -------------------------- Helpers ----------------------------
# Centring of parametric modulators.
#
# Called from create_ev_from_spec AFTER incomplete events have been dropped, so
# the modulator is centred on the trials that are actually written to the EV
# file. Trials that never reach the file (e.g. pass trials with no outcome
# event) must not pull the mean.
#
# Default is "demean": keeps the modulator in the units of the original
# variable, so betas stay comparable across runs. "zscore" additionally divides
# by the run SD, which makes the beta scale depend on how variable that run
# happened to be; kept only as an explicit opt-in via scale_method.
center_strength <- function(x, method, ev_name, quiet = FALSE) {
  if (length(x) == 0 || all(is.na(x))) return(x)

  mu   <- mean(x, na.rm = TRUE)
  sdev <- sd(x, na.rm = TRUE)

  if (is.na(sdev) || sdev == 0) {
    if (!quiet) {
      warning("EV '", ev_name, "': parametric value has zero variance across the ",
              "trials kept in this run -- the regressor will be all zeros.")
    }
    return(rep(0, length(x)))
  }

  if (identical(method, "zscore")) return((x - mu) / sdev)
  if (!identical(method, "demean")) {
    warning("EV '", ev_name, "': unknown scale_method '", method,
            "'. Supported: 'demean', 'zscore'. Using 'demean'.")
  }
  x - mu
}

# Value transforms applied before centring. Kept deliberately small: anything
# more elaborate belongs in add_derived_columns, where it is visible and tested.
apply_transform <- function(x, transform, ev_name) {
  if (is.null(transform)) return(x)
  switch(transform,
         square = x^2,
         abs    = abs(x),
         stop("EV '", ev_name, "': unknown transform '", transform,
              "'. Supported: square, abs."))
}

# Columns computed from the raw task columns, once per behavioural file.
# loss_prob: the gamble has three outcomes (prob_high/medium/low with rewards
# reward_probhigh/medium/low); PL is the summed probability of the negative ones.
add_derived_columns <- function(df) {
  p_cols <- c("prob_high", "prob_medium", "prob_low")
  m_cols <- c("reward_probhigh", "reward_probmedium", "reward_problow")
  if (all(c(p_cols, m_cols) %in% names(df))) {
    P <- as.matrix(sapply(df[p_cols], as.numeric))
    M <- as.matrix(sapply(df[m_cols], as.numeric))
    df$loss_prob <- rowSums(P * (M < 0))
  }
  # choice_press: time of the accept/reject button press (choice screen onset +
  # RT). The spin event starts here (spec: spin = button press -> wheel stop);
  # the wheel itself only appears ~0.7 s later (background_spinning_wheel.started).
  if (all(c("choise_gamble.started", "choise_gamble.rt") %in% names(df))) {
    df$choice_press <- as.numeric(df[["choise_gamble.started"]]) +
      as.numeric(df[["choise_gamble.rt"]])
  }
  df
}

# True within-run trial number, used to name per-trial EV files.
#
# Per-trial files must carry the trial's identity, not its position in the
# surviving subset: filtering and NA-dropping make those two diverge (a run
# with 51 trials but 23 outcome events would otherwise write trial001..trial023).
# trials.thisN is PsychoPy's 0-based within-block counter; +1 to keep the
# existing 1-based trialNNN convention.
trial_index_vec <- function(df, ev_name) {
  if ("trials.thisN" %in% names(df)) {
    tn <- suppressWarnings(as.integer(df[["trials.thisN"]]))
    if (!anyNA(tn)) return(tn + 1L)
    warning("EV '", ev_name, "': trials.thisN has missing values; ",
            "falling back to row position for per-trial numbering.")
  } else {
    warning("EV '", ev_name, "': no trials.thisN column; ",
            "falling back to row position for per-trial numbering.")
  }
  seq_len(nrow(df))
}

apply_filter <- function(df, ev) {
  if (is.null(ev$filter)) return(df)

  col <- ev$filter$column
  cond <- ev$filter$condition
  thr  <- ev$filter$threshold

  if (!col %in% names(df)) {
    warning("Filter column '", col, "' not found; filter ignored.")
    return(df)
  }

  x <- df[[col]]
  keep <- switch(cond,
                 ">"  = x >  thr,
                 "<"  = x <  thr,
                 "==" = x == thr,
                 ">=" = x >= thr,
                 "<=" = x <= thr,
                 "!=" = x != thr,
                 NULL)
  if (is.null(keep)) {
    warning("Unknown filter condition '", cond,
            "'. Supported: '>', '<', '==', '>=', '<=', '!='. Filter ignored.")
    return(df)
  }
  df[!is.na(keep) & keep, , drop = FALSE]
}

create_onset_vec <- function(df_tmp, onset_expr) {
  if (is.null(onset_expr)) stop("EV onset is NULL; each EV must have an 'onset' field.")

  if (grepl("\\+", onset_expr)) {
    parts <- strsplit(onset_expr, "\\+")[[1]] |> trimws()
    if (length(parts) != 2) stop("Onset expression must be 'colA + colB'. Got: ", onset_expr)
    col1 <- parts[1]; col2 <- parts[2]
    if (!col1 %in% names(df_tmp) || !col2 %in% names(df_tmp)) {
      stop("Onset expression columns not found: ", col1, ", ", col2)
    }
    onset <- df_tmp[[col1]] + df_tmp[[col2]]
  } else {
    if (!onset_expr %in% names(df_tmp)) stop("Onset column '", onset_expr, "' not found in data.")
    onset <- df_tmp[[onset_expr]]
  }
  onset
}

create_duration_vec <- function(df_tmp, ev) {
  dur <- ev$duration
  if (is.null(dur)) stop("EV '", ev$name, "': 'duration' must be provided.")

  if (is.numeric(dur)) return(rep(dur, nrow(df_tmp)))
  if (!is.character(dur)) stop("EV '", ev$name, "': duration must be numeric or character.")

  if (grepl("-", dur, fixed = TRUE)) {
    parts <- strsplit(dur, "-", fixed = TRUE)[[1]]
    if (length(parts) != 2) stop("EV '", ev$name, "': duration must be 'colB - colA'. Got: ", dur)
    col2 <- trimws(parts[1]); col1 <- trimws(parts[2])
    if (!col1 %in% names(df_tmp) || !col2 %in% names(df_tmp)) {
      stop("EV '", ev$name, "': duration columns not found: ", col1, ", ", col2)
    }
    duration <- df_tmp[[col2]] - df_tmp[[col1]]
  } else {
    if (!dur %in% names(df_tmp)) stop("EV '", ev$name, "': duration column '", dur, "' not found.")
    duration <- df_tmp[[dur]]
  }
  duration
}

create_strength_vec <- function(df_tmp, ev) {
  val <- ev$value
  if (is.null(val)) stop("EV '", ev$name, "': 'value' must be provided.")

  if (is.numeric(val)) {
    strength <- rep(val, nrow(df_tmp))
  } else if (is.character(val)) {
    if (!val %in% names(df_tmp)) stop("EV '", ev$name, "': value column '", val, "' not found.")
    strength <- df_tmp[[val]]
  } else {
    stop("EV '", ev$name, "': 'value' must be numeric or character.")
  }

  # NB: no centring here -- see create_ev_from_spec, which centres after the
  # incomplete events have been dropped.
  strength
}

# Returns list(df = 4-column tibble (trial, onset, duration, strength),
#              raw_sd = SD of the (transformed) value before centring,
#              is_pm  = whether the amplitude comes from a column).
create_ev_from_spec <- function(df_run, ev, trigger_run) {
  ev_name <- ev$name %||% "<unnamed>"

  df_tmp   <- apply_filter(df_run, ev)
  onset    <- create_onset_vec(df_tmp, ev$onset)
  duration <- create_duration_vec(df_tmp, ev)
  strength <- create_strength_vec(df_tmp, ev)

  # trial is carried for naming only; it is never written into the EV file,
  # which must stay in FSL's 3-column format.
  ev_df <- tibble(trial    = trial_index_vec(df_tmp, ev_name),
                  onset    = onset - trigger_run,
                  duration = duration,
                  strength = strength)

  # Drop incomplete events FIRST, then centre. An event with no onset (e.g. a
  # pass trial, where animation_outcome_routine.started is NA) is not in the
  # design, so it must not contribute to the modulator's mean.
  n_before <- nrow(ev_df)
  ev_df    <- ev_df %>% drop_na(onset, duration, strength)
  n_dropped <- n_before - nrow(ev_df)
  if (n_dropped > 0) {
    message("      dropped ", n_dropped, "/", n_before,
            " trial(s) with missing onset/duration/value")
  }

  ev_df$strength <- apply_transform(ev_df$strength, ev$transform, ev_name)

  is_pm  <- is.character(ev$value)
  raw_sd <- if (is_pm && nrow(ev_df) >= 2) sd(ev_df$strength) else NA_real_

  if (isTRUE(ev$scale)) {
    # rating PMs that will be dropped are not worth a warning per run; the
    # manifest and the "dropped (zero variance)" message cover them
    quiet <- isTRUE(ev$drop_if_constant)
    ev_df$strength <- center_strength(ev_df$strength,
                                      ev$scale_method %||% "demean",
                                      ev_name, quiet = quiet)
  }

  n_neg <- sum(ev_df$onset < 0)
  if (n_neg > 0) {
    warning("EV '", ev_name, "': ", n_neg,
            " onset(s) fall before the run trigger (negative onset).")
  }

  list(df = ev_df, raw_sd = raw_sd, is_pm = is_pm)
}

# What to do with an EV in this run. See the header for the status meanings.
classify_ev <- function(ev, res) {
  n <- nrow(res$df)
  if (n == 0) return("empty")
  degenerate <- res$is_pm && (n < 2 || is.na(res$raw_sd) || res$raw_sd == 0)
  if (!degenerate) return("ok")
  if (isTRUE(ev$drop_if_constant)) {
    return(if (zero_var_mode == "keep_zero") "kept_zero" else "dropped_zero_variance")
  }
  "zero_variance"
}

per_trial_files <- function(basepath, ev_idx, ev_name) {
  list.files(basepath, full.names = TRUE,
             pattern = paste0("^EV", ev_idx, "_", ev_name, "_trial[0-9]+\\.tsv$"))
}

# Process one behavioural block into one run folder.
process_block <- function(df_run, run_number, trigger_run, basepath, subject) {

  dir.create(basepath, recursive = TRUE, showWarnings = FALSE)
  message("    Output dir: ", basepath)

  # Start from an empty run folder. The folder belongs to this model only, so
  # every EV file in it comes from this script; clearing them all means a file
  # from an earlier build (e.g. an older EV numbering after an EV was added)
  # can never be left behind next to the current ones.
  stale <- list.files(basepath, full.names = TRUE,
                      pattern = "^(EV[0-9]+_.*\\.tsv|ev_manifest\\.tsv)$")
  if (length(stale) > 0) {
    unlink(stale)
    message("    Cleared ", length(stale), " file(s) from an earlier build")
  }

  if (needs_latent) {
    lm <- latent_tab %>% filter(subject == !!subject, run == run_number)
    tr <- suppressWarnings(as.integer(df_run[["trials.thisN"]])) + 1L
    df_run$latent_mood <- lm$latent_mood[match(tr, lm$trial)]
    cue_rows <- !is.na(df_run[["pie_chart_with_values.started"]])
    n_miss <- sum(cue_rows & is.na(df_run$latent_mood))
    if (n_miss > 0) {
      stop("latent mood missing for ", n_miss, " cue trial(s) of sub-", subject,
           " run ", run_number, " (file: ", opt$latent_mood_file, ")")
    }
  }

  fsl_cols <- c("onset", "duration", "strength")
  manifest <- list()

  for (i in seq_along(model$evs)) {
    ev <- model$evs[[i]]
    ev_name <- ev$name %||% glue("EV{i}")
    ev_idx  <- sprintf("%02d", i)
    message("    EV ", ev_idx, ": ", ev_name)

    res    <- create_ev_from_spec(df_run, ev, trigger_run)
    ev_df  <- res$df
    status <- classify_ev(ev, res)

    write_it <- status %in% EV_STATUS_IN_DESIGN ||
      (!settings$omit_empty_evs && status != "dropped_zero_variance")

    ev_file  <- file.path(basepath, glue("EV{ev_idx}_{ev_name}.tsv"))
    map_file <- file.path(basepath, glue("EV{ev_idx}_{ev_name}_trialmap.tsv"))

    if (isTRUE(ev$per_trial)) {
      # clear files from an earlier build so stale trials never linger
      unlink(c(per_trial_files(basepath, ev_idx, ev_name), map_file))
      if (write_it) {
        for (k in seq_len(nrow(ev_df))) {
          # Named by TRUE trial number, so the file (and the FEAT contrast
          # derived from it) can be joined back to the behavioural data.
          # Zero-padded, which keeps the downstream sort() in
          # create_fsf_from_yaml.R in ascending trial order.
          trial_no   <- ev_df$trial[k]
          trial_file <- file.path(basepath,
                                  glue("EV{ev_idx}_{ev_name}_trial{sprintf('%03d', trial_no)}.tsv"))
          write_tsv(ev_df[k, fsl_cols, drop = FALSE], trial_file, col_names = FALSE)
        }
        # Sidecar mapping cope order -> true trial, so downstream MVPA never has
        # to infer the alignment from filenames.
        write_tsv(tibble(cope = seq_len(nrow(ev_df)),
                         trial = ev_df$trial,
                         onset = ev_df$onset,
                         duration = ev_df$duration,
                         strength = ev_df$strength),
                  map_file)
        message("      Wrote ", nrow(ev_df), " per-trial files for ", ev_name,
                if (nrow(ev_df) > 0) paste0(" (trials ", paste0(range(ev_df$trial), collapse = "-"), ")") else "")
      }
    } else {
      if (write_it) {
        write_tsv(ev_df[, fsl_cols], ev_file, col_names = FALSE)
        message("      Wrote: ", ev_file, " (n=", nrow(ev_df), ")")
      } else {
        unlink(ev_file)   # a file from an earlier build must not be picked up
      }
    }

    if (status != "ok") {
      message("      status: ", status,
              switch(status,
                     dropped_zero_variance = " -- dropped (zero variance), not in this run's design",
                     kept_zero             = " -- zero variance, written as all zeros",
                     empty                 = " -- n=0 events in this run",
                     zero_variance         = " -- zero variance (not a rating PM)",
                     ""))
    }

    manifest[[length(manifest) + 1]] <- tibble(
      ev_idx   = i,
      name     = ev_name,
      per_trial = isTRUE(ev$per_trial),
      n_events = nrow(ev_df),
      value_sd = res$raw_sd,
      status   = status,
      written  = write_it
    )
  }

  write_tsv(bind_rows(manifest), file.path(basepath, "ev_manifest.tsv"), na = "NA")
}

read_behav <- function(behav_file) {
  df <- if (grepl("\\.tsv$", behav_file, ignore.case = TRUE)) {
    read_tsv(behav_file, show_col_types = FALSE)
  } else {
    read_csv(behav_file, show_col_types = FALSE)
  }
  needed_cols <- c("blocks.thisIndex", "background_ready_message.started")
  missing_cols <- setdiff(needed_cols, names(df))
  if (length(missing_cols) > 0) {
    stop("Behavioral file is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  add_derived_columns(df)
}

process_one_behav_file <- function(subject, behav_file, session_suffix, model, model_id, out_root) {

  message("------------------------------------------------------------")
  message("Subject: ", subject, if (nzchar(session_suffix)) paste0(" | Session: ", session_suffix) else "")
  message("Behavioral file: ", behav_file)

  df <- read_behav(behav_file)

  triggers <- na.omit(df$background_ready_message.started)
  if (length(triggers) == 0) stop("No triggers found in background_ready_message.started.")

  blocks <- sort(unique(df$blocks.thisIndex))
  message("Blocks found: ", paste(blocks, collapse = ", "))
  message("Triggers found: ", length(triggers))

  if (length(triggers) < length(blocks)) {
    warning("Fewer triggers (", length(triggers), ") than blocks (", length(blocks), ").")
  }

  for (block in blocks) {

    message("  Processing block ", block, " ...")

    df_run <- df %>% filter(blocks.thisIndex == block)

    run_number <- block + 1
    if (run_number > length(triggers)) {
      warning("No trigger for run_number ", run_number, " (block ", block, "); skipping block.")
      next
    }

    trigger_run <- triggers[run_number]

    basepath <- if (nzchar(session_suffix)) {
      file.path(out_root, model_id, glue("sub-{subject}"), session_suffix, glue("run{run_number}"))
    } else {
      file.path(out_root, model_id, glue("sub-{subject}"), glue("run{run_number}"))
    }

    process_block(df_run, run_number, trigger_run, basepath, subject)
  }

  message("Done for subject ", subject, if (nzchar(session_suffix)) paste0(" session ", session_suffix) else "")
}

# Participants whose task is split over several behavioural files: process only
# the confirmed (file, block) -> BIDS run rows of the map.
process_mapped_subject <- function(subject, subject_dir, rows) {
  message("Using behav_run_map (", nrow(rows), " confirmed row(s))")
  for (k in seq_len(nrow(rows))) {
    r <- rows[k, ]
    behav_file <- file.path(subject_dir, r$behav_file)
    if (!file.exists(behav_file)) stop("behav_run_map: file not found: ", behav_file)
    block      <- as.integer(r$block)
    run_number <- as.integer(sub("^run-?0*", "", r$bids_run))

    message("------------------------------------------------------------")
    message("Subject: ", subject, " | file ", r$behav_file, " block ", block, " -> run", run_number)

    df <- read_behav(behav_file)
    triggers <- na.omit(df$background_ready_message.started)
    if (block + 1 > length(triggers)) stop("behav_run_map: no trigger for block ", block, " in ", r$behav_file)

    df_run <- df %>% filter(blocks.thisIndex == block)
    process_block(df_run, run_number, triggers[block + 1],
                  file.path(out_root, model_id, glue("sub-{subject}"), glue("run{run_number}")),
                  subject)
  }
}

# ----------------------------- Run -----------------------------
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

for (subject in subjects) {

  subject_dir <- file.path(behav_root, subject)
  if (!dir.exists(subject_dir)) {
    warning("Subject dir not found: ", subject_dir, " (skipping)")
    next
  }

  message("\n============================================================")
  message("Processing subject: ", subject)
  message("Subject dir: ", subject_dir)

  if (!is.null(behav_map) && subject %in% behav_map$subject) {
    rows <- behav_map[behav_map$subject == subject, , drop = FALSE]
    ok   <- tolower(trimws(rows$confirmed)) == "yes"
    if (!all(ok)) {
      warning("sub-", subject, " is in the behav_run_map but not all rows are confirmed ",
              "(confirmed == yes); skipping this participant.")
      next
    }
    process_mapped_subject(subject, subject_dir, rows)
    next
  }

  df_files <- select_matching_csvs(subject_dir, subject, task_name)

  if (nrow(df_files) == 0) {
    warning("No matching CSV files for subject ", subject, " and task ", task_name, " (skipping).")
    next
  }

  df_files <- label_sessions(df_files)

  message("Matched files (sorted):")
  for (k in seq_len(nrow(df_files))) {
    sess <- df_files$session_suffix[k]
    sess_print <- if (nzchar(sess)) sess else "(no session folder)"
    message("  [", k, "] ", df_files$base[k], " | ts=", df_files$ts[k], " | session=", sess_print)
  }

  for (k in seq_len(nrow(df_files))) {
    process_one_behav_file(
      subject        = subject,
      behav_file     = df_files$file[k],
      session_suffix = df_files$session_suffix[k],
      model          = model,
      model_id       = model_id,
      out_root       = out_root
    )
  }
}

message("\nAll done.")
