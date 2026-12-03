# -----------------------------------------------------------------------------
# AUTHOR: Anastasios Dadiotis
# Date creates 12/12/2025
# Date last modified 20/11/2026 (Tiger preregistered GLMs: per-model settings,
#                                EV manifest, named-only contrasts, run status)
# PURPOSE: Functions to create FEAT design files (.fsf) from YAML model definitions
#
# Per-model settings (high-pass, temporal derivatives, smoothing, registration,
# identity contrasts, omission of empty EVs, post-stats) come from
# code/04_glm/utils/glm_settings.R: preregistration defaults, overridden by a
# model's `fsl:` block. The legacy models carry `fsl: *legacy_fsl`, so their
# designs are written exactly as before.
# -----------------------------------------------------------------------------

local({
    # glm_settings.R sits in ../utils relative to this file. This file is
    # source()d, so its own path is found from the source() call frame.
    here <- NULL
    for (i in rev(seq_len(sys.nframe()))) {
        f <- sys.frame(i)$ofile
        if (!is.null(f)) { here <- dirname(normalizePath(f)); break }
    }
    if (is.null(here)) here <- file.path(getwd())
    cand <- c(file.path(here, "..", "utils", "glm_settings.R"),
              file.path(Sys.getenv("TIGER_ROOT", "/path/to/Tiger"), "code/04_glm/utils/glm_settings.R"))
    cand <- cand[file.exists(cand)]
    if (length(cand) == 0) stop("glm_settings.R not found next to create_fsf_from_yaml.R")
    source(cand[1], local = globalenv())
})


# GET EV PATHS FROM YAML
#' Get EV file paths for a given model/run from glm_models.yml
#'
#' HANDLES PER-TRIAL EVs:
#' If an EV has per_trial: true in YAML, this function will find all
#' trial files (EV##_name_trial###.tsv) and return them as separate regressors.
#'
#' EV MANIFEST (models with omit_empty_evs, the default):
#' The regressor stage writes ev_manifest.tsv per run. EVs whose status is not
#' ok / kept_zero (empty, zero variance, dropped rating PM) are left out of the
#' run's design. If a named contrast needs one of them, the run is NOT
#' ESTIMATED for this model (status "not_estimated", with the reason).
#'
#' Regressors: GLMs/gambling_task/regressors/<model_id>/<subject_id>/<run_folder>/EV##_<name>.tsv
#'
#' @return list(status, reasons, regs, regs_name, contrasts, identity_cols,
#'              omitted, settings)
get_ev_paths_from_yaml <- function(
    base_dir,
    glm_models_yaml,
    model_id,
    task_id,
    subject_id,
    run_id
) {
    library(yaml)

    cfg <- yaml::read_yaml(glm_models_yaml)

    if (!("models" %in% names(cfg))) {
        stop("glm_models.yml does not contain a top-level 'models' key.")
    }
    if (!(model_id %in% names(cfg$models))) {
        stop("Model '", model_id, "' not found in glm_models.yml.")
    }

    model_cfg <- cfg$models[[model_id]]
    settings  <- resolve_fsl_settings(model_cfg)

    if (!("evs" %in% names(model_cfg))) {
        stop("Model '", model_id, "' has no 'evs' list in glm_models.yml.")
    }

    run_num    <- as.integer(gsub("run-", "", run_id))
    run_folder <- paste0("run", run_num)

    reg_base_dir <- file.path(
        base_dir,
        "GLMs/gambling_task/regressors",
        model_id,
        subject_id,
        run_folder
    )

    manifest_file <- file.path(reg_base_dir, "ev_manifest.tsv")
    manifest <- if (file.exists(manifest_file)) {
        read.delim(manifest_file, stringsAsFactors = FALSE)
    } else NULL

    if (settings$omit_empty_evs && is.null(manifest)) {
        return(list(status = "no_regressors",
                    reasons = paste0("no ev_manifest.tsv in ", reg_base_dir,
                                     " (regressors not built: missing behavioural file?)"),
                    settings = settings))
    }

    regs          <- character(0)
    regs_name     <- character(0)
    identity_cols <- integer(0)
    omitted       <- character(0)   # named: ev name -> manifest status

    # Base-column index of each named EV, so a YAML contrast can refer to EVs by
    # name. A per_trial EV expands to many columns, so it gets no single index
    # and cannot be used in a contrast; it is recorded here only to give a clear
    # error rather than a silent miss.
    ev_col        <- integer(0)
    per_trial_evs <- character(0)

    for (i in seq_along(model_cfg$evs)) {
        ev <- model_cfg$evs[[i]]
        ev_name <- ev$name
        ev_num  <- sprintf("EV%02d", i)

        status <- "ok"
        if (!is.null(manifest)) {
            hit <- manifest$status[manifest$ev_idx == i & manifest$name == ev_name]
            if (length(hit) != 1) {
                stop("ev_manifest.tsv in ", reg_base_dir, " does not match model '", model_id,
                     "' (EV ", i, " ", ev_name, "). Rebuild the regressors.")
            }
            status <- hit
        }
        if (settings$omit_empty_evs && !status %in% EV_STATUS_IN_DESIGN) {
            omitted[[ev_name]] <- status
            next
        }

        if (isTRUE(ev$per_trial)) {
            # Find all trial files for this EV
            pattern <- paste0("^", ev_num, "_", ev_name, "_trial[0-9]+\\.tsv$")
            trial_files <- list.files(reg_base_dir, pattern = pattern, full.names = TRUE)

            if (length(trial_files) == 0) {
                warning("No per-trial files found for EV ", i, " (", ev_name, ") in ", reg_base_dir)
            }

            # Sort by trial number (zero-padded, so lexical order = trial order)
            trial_files <- sort(trial_files)

            first <- length(regs) + 1L
            regs <- c(regs, trial_files)
            regs_name <- c(regs_name, basename(trial_files))
            per_trial_evs <- c(per_trial_evs, ev_name)
            # every trial gets its own contrast, in both contrast modes
            if (length(trial_files) > 0) {
                identity_cols <- c(identity_cols, seq(first, length(regs)))
            }
        } else {
            # Standard single-file EV
            reg_file <- file.path(reg_base_dir, paste0(ev_num, "_", ev_name, ".tsv"))
            regs <- c(regs, reg_file)
            regs_name <- c(regs_name, ev_name)
            ev_col[[ev_name]] <- length(regs)
            if (settings$identity_contrasts) identity_cols <- c(identity_cols, length(regs))
        }
    }

    res <- resolve_yaml_contrasts(
        model_cfg$contrasts, ev_col, per_trial_evs, length(regs), model_id,
        omitted = omitted, check_collision = settings$identity_contrasts
    )

    status  <- if (length(res$not_estimable) > 0) "not_estimated" else "ok"
    reasons <- if (length(res$not_estimable) > 0) paste(res$not_estimable, collapse = "; ") else ""

    return(list(status = status, reasons = reasons,
                regs = regs, regs_name = regs_name,
                contrasts = res$contrasts, identity_cols = identity_cols,
                omitted = omitted, settings = settings))
}


# RESOLVE COMPOSITE CONTRASTS FROM YAML
#' Turn a model's optional `contrasts:` block into numeric weight vectors
#'
#' Each entry is  - name: <label>
#'                  weights: { <ev name>: <weight>, ... }
#' and becomes a numeric vector of length n_base (one weight per base EV), with
#' unnamed EVs at 0. Weights are given by EV name rather than position so that
#' adding an EV to a model does not silently rewire existing contrasts.
#'
#' omitted: EVs left out of this run (name -> manifest status). A contrast that
#' needs one of them cannot be estimated in this run; it is reported in
#' not_estimable instead of stopping, so the caller can mark the run.
#'
#' Returns list(contrasts = list(list(name, weights)), not_estimable = chr).
resolve_yaml_contrasts <- function(spec, ev_col, per_trial_evs, n_base, model_id,
                                   omitted = character(0), check_collision = TRUE) {
    out  <- list(contrasts = list(), not_estimable = character(0))
    if (is.null(spec) || length(spec) == 0) return(out)

    seen  <- character(0)

    for (k in seq_along(spec)) {
        cs    <- spec[[k]]
        cname <- cs$name

        if (is.null(cname) || !nzchar(cname)) {
            stop("Model '", model_id, "': contrast ", k, " has no 'name'.")
        }
        if (cname %in% seen) {
            stop("Model '", model_id, "': duplicate contrast name '", cname, "'.")
        }
        if (check_collision && cname %in% c(names(ev_col), names(omitted))) {
            stop("Model '", model_id, "': contrast name '", cname,
                 "' collides with an EV name; the identity contrasts already use it.")
        }
        seen <- c(seen, cname)

        w <- cs$weights
        if (is.null(w) || length(w) == 0) {
            stop("Model '", model_id, "': contrast '", cname, "' has no 'weights'.")
        }

        vec <- numeric(n_base)
        missing_here <- character(0)
        for (nm in names(w)) {
            if (nm %in% per_trial_evs) {
                stop("Model '", model_id, "': contrast '", cname, "' refers to '", nm,
                     "', which is a per_trial EV spanning many columns. ",
                     "Composite contrasts can only reference single-column EVs.")
            }
            val <- suppressWarnings(as.numeric(w[[nm]]))
            if (is.na(val)) {
                stop("Model '", model_id, "': contrast '", cname, "', EV '", nm,
                     "': weight is not numeric.")
            }
            if (nm %in% names(omitted)) {
                if (abs(val) > 0) missing_here <- c(missing_here, paste0(nm, " (", omitted[[nm]], ")"))
                next
            }
            if (!nm %in% names(ev_col)) {
                stop("Model '", model_id, "': contrast '", cname,
                     "' refers to unknown EV '", nm, "'. Known EVs: ",
                     paste(c(names(ev_col), names(omitted)), collapse = ", "))
            }
            vec[ev_col[[nm]]] <- val
        }

        if (length(missing_here) > 0) {
            out$not_estimable <- c(out$not_estimable,
                                   paste0("contrast ", cname, " needs ",
                                          paste(missing_here, collapse = ", ")))
            next
        }

        if (all(abs(vec) < 1e-12)) {
            stop("Model '", model_id, "': contrast '", cname,
                 "' has all-zero weights; FEAT cannot estimate it.")
        }

        out$contrasts[[length(out$contrasts) + 1]] <- list(name = cname, weights = vec)
    }

    out
}

# -----------------------------------------------------------------------------
# WRITE FSF FROM TEMPLATE
#' Build a subject/run-specific FEAT design (.fsf) from a template
#'
#' @param template_file Path to the generic FEAT template (.fsf).
#' @param feat_outdir Output directory for the FEAT analysis (fmri(outputdir)).
#' @param bold_file Path to the 4D BOLD NIfTI file.
#' @param confound_file Path to the confound design matrix (tsv or txt).
#' @param npts Number of timepoints (volumes).
#' @param tr Repetition time in seconds (default 1.5).
#' @param smooth_fwhm Spatial smoothing FWHM in mm (default 5).
#' @param total_vox Number of spatial voxels per volume (dim1 * dim2 * dim3).
#' @param regs Character vector of full paths to 3-column EV files.
#' @param regs_name Character vector of EV names (same length as regs).
#' @param composite_contrasts list(list(name, weights)) from resolve_yaml_contrasts.
#' @param identity_cols EV columns that get their own +1 contrast (default: all).
#' @param nb_add_contrast Number of extra contrasts to reserve (default 0).
#' @param use_temporal_deriv Logical; if TRUE, adds temporal derivatives for
#'   each EV (so evs_real = 2 * evs_orig).
#' @param use_hpf Logical; if TRUE, enables high-pass filtering.
#' @param hpf_cutoff High-pass cutoff in seconds (used when use_hpf).
#' @param registration "template" (leave as in template) or "none".
#' @param poststats NULL (leave as in template), TRUE or FALSE.
#'
#' @return A character vector containing the full FSF file content.
#' @export
func_write_design_fsf <- function(
    template_file,
    feat_outdir,
    bold_file,
    confound_file,
    npts,
    tr              = 1.5,
    smooth_fwhm     = 5,
    total_vox,
    regs,
    regs_name,
    composite_contrasts = list(),
    identity_cols     = seq_along(regs),
    nb_add_contrast   = 0,
    use_temporal_deriv = FALSE,
    use_hpf = TRUE,
    hpf_cutoff = 128,
    registration = "template",
    poststats = NULL
) {
    # ---- Basic checks ----
    if (length(regs) == 0) {
        stop("func_write_design_fsf(): 'regs' is empty – no EVs provided.")
    }
    if (length(regs) != length(regs_name)) {
        stop("func_write_design_fsf(): 'regs' and 'regs_name' must have the same length.")
    }
    if (!file.exists(template_file)) {
        stop("Template file does not exist: ", template_file)
    }

    out <- readLines(template_file)

    set_field <- function(key_regex, line) {
        idx <- grep(paste0("^set fmri\\(", key_regex, "\\)"), out)
        if (length(idx) == 1) out[idx] <<- line
    }

    # ---- Global fields ----
    set_field("outputdir",   sprintf('set fmri(outputdir) "%s"', feat_outdir))
    set_field("tr",          sprintf("set fmri(tr) %.6f", tr))
    set_field("npts",        sprintf("set fmri(npts) %d", npts))
    set_field("smooth",      sprintf("set fmri(smooth) %.3f", smooth_fwhm))
    set_field("totalVoxels", sprintf("set fmri(totalVoxels) %d", total_vox))

    # 4D BOLD file
    idx <- grep("^set feat_files\\(1\\)", out)
    if (length(idx) == 1) {
        out[idx] <- sprintf('set feat_files(1) "%s"', bold_file)
    }

    # High-pass filter
    set_field("temphp_yn",   sprintf("set fmri(temphp_yn) %d", ifelse(use_hpf, 1, 0)))
    set_field("paradigm_hp", sprintf("set fmri(paradigm_hp) %g", ifelse(use_hpf, hpf_cutoff, 0)))

    # Registration: the data are already in MNI space, so "none" switches FEAT's
    # registration off (spec; first half of Mumford's FEAT registration
    # workaround -- the identity reg/ is added before any higher-level FEAT).
    if (identical(registration, "none")) {
        set_field("regstandard_yn", "set fmri(regstandard_yn) 0")
        set_field("reghighres_yn",  "set fmri(reghighres_yn) 0")
        set_field("reginitial_highres_yn", "set fmri(reginitial_highres_yn) 0")
    }

    # First-level post-stats (thresholding / rendering); not needed for the
    # parameter estimates or any higher-level analysis.
    # FEAT decides which stages to run from fmri(analysis), a bitmask
    # (1 = pre-stats, 2 = stats, 4 = post-stats; 7 = all), NOT from
    # fmri(poststats_yn) -- setting only poststats_yn 0 still thresholds every
    # z-map. So "no post-stats" = analysis 3 (pre-stats + stats).
    if (!is.null(poststats)) {
        set_field("poststats_yn", sprintf("set fmri(poststats_yn) %d", ifelse(poststats, 1, 0)))
        set_field("analysis",     sprintf("set fmri(analysis) %d",     ifelse(poststats, 7, 3)))
    }

    # Confound EV file
    idx <- grep("^set confoundev_files\\(1\\)", out)
    if (length(idx) == 1) {
        out[idx] <- sprintf('set confoundev_files(1) "%s"', confound_file)
    }

    # ---- EV / contrast counts ----
    n_reg_base <- length(regs)
    n_reg_real <- if (use_temporal_deriv) 2L * n_reg_base else n_reg_base
    n_identity <- length(identity_cols)
    n_composite <- length(composite_contrasts)
    # Identity contrasts first, composites appended. Keeping that order fixed is
    # what preserves existing cope numbering (and the 2nd/3rd-level .fsf files
    # that reference cope1, cope3, cope4 by index).
    n_con      <- n_identity + n_composite + nb_add_contrast
    if (n_con == 0) stop("func_write_design_fsf(): the design has no contrasts.")

    set_field("evs_orig",  sprintf("set fmri(evs_orig) %d", n_reg_base))
    set_field("evs_real",  sprintf("set fmri(evs_real) %d", n_reg_real))
    set_field("evs_vox",   "set fmri(evs_vox) 0")
    set_field("ncon_orig", sprintf("set fmri(ncon_orig) %d", n_con))
    set_field("ncon_real", sprintf("set fmri(ncon_real) %d", n_con))

    # ---- Truncate at EV section ----
    idx_ev_start <- grep("^# EV 1 title", out)
    if (length(idx_ev_start) != 1) {
        stop("Could not find '# EV 1 title' in template; please check template_file.")
    }

    head_part <- out[1:idx_ev_start]

    # ---- Build EV blocks ----
    ev_lines   <- character(0)
    deriv_flag <- if (use_temporal_deriv) 1L else 0L

    for (i in seq_len(n_reg_base)) {
        ev_title <- tools::file_path_sans_ext(regs_name[i])

        block <- c(
            sprintf("set fmri(evtitle%d) \"%s\"", i, ev_title),
            sprintf("set fmri(shape%d) 3", i),          # 3-column EV
            sprintf("set fmri(convolve%d) 3", i),       # double-gamma HRF
            sprintf("set fmri(convolve_phase%d) 0", i),
            sprintf("set fmri(tempfilt_yn%d) 1", i),    # filter the EV like the data
            sprintf("set fmri(deriv_yn%d) %d", i, deriv_flag),
            sprintf('set fmri(custom%d) "%s"', i, regs[i])
        )

        # No orthogonalisation
        for (j in 0:n_reg_base) {
            block <- c(block, sprintf("set fmri(ortho%d.%d) 0", i, j))
        }

        ev_lines <- c(ev_lines, "", sprintf("# EV %d", i), block)
    }

    # real column of base EV e (derivatives interleaved after their parent)
    real_col_of <- function(e) if (use_temporal_deriv) 2L * e - 1L else e

    # ---- Build contrasts ----
    con_lines <- c(
        "",
        "# Contrast & F-tests mode",
        "# real : control real EVs",
        "# orig : control original EVs",
        "set fmri(con_mode_old) orig",
        "set fmri(con_mode) orig",
        ""
    )

    # identity weight vectors (base-EV space) and names, then composites
    con_defs <- list()
    for (col in identity_cols) {
        w <- numeric(n_reg_base); w[col] <- 1
        con_defs[[length(con_defs) + 1]] <- list(
            name = tools::file_path_sans_ext(regs_name[col]), weights = w)
    }
    for (cc in composite_contrasts) con_defs[[length(con_defs) + 1]] <- cc

    # real-space contrasts: weight on the base EV's real column, 0 on derivatives
    for (c in seq_along(con_defs)) {
        cd <- con_defs[[c]]
        con_block <- c(
            "",
            sprintf("set fmri(conpic_real.%d) 1", c),
            sprintf("set fmri(conname_real.%d) \"%s\"", c, cd$name)
        )
        w_real <- numeric(n_reg_real)
        for (e in seq_len(n_reg_base)) w_real[real_col_of(e)] <- cd$weights[e]
        for (e in seq_len(n_reg_real)) {
            con_block <- c(con_block, sprintf("set fmri(con_real%d.%d) %g", c, e, w_real[e]))
        }
        con_lines <- c(con_lines, con_block)
    }

    # orig-space contrasts: one weight per base EV
    for (c in seq_along(con_defs)) {
        cd <- con_defs[[c]]
        con_block <- c(
            "",
            sprintf("set fmri(conpic_orig.%d) 1", c),
            sprintf("set fmri(conname_orig.%d) \"%s\"", c, cd$name)
        )
        for (e in seq_len(n_reg_base)) {
            con_block <- c(con_block, sprintf("set fmri(con_orig%d.%d) %g", c, e, cd$weights[e]))
        }
        con_lines <- c(con_lines, con_block)
    }

    # Add contrast masking section
    con_lines <- c(
        con_lines,
        "",
        "# Contrast masking - use >0 instead of thresholding?",
        "set fmri(conmask_zerothresh_yn) 0",
        ""
    )

    for (i in seq_len(n_con)) {
        for (j in setdiff(seq_len(n_con), i)) {
            con_lines <- c(
                con_lines,
                sprintf("# Mask real contrast/F-test %d with real contrast/F-test %d?", i, j),
                sprintf("set fmri(conmask%d_%d) 0", i, j)
            )
        }
    }

    con_lines <- c(
        con_lines,
        "# Do contrast masking at all?",
        "set fmri(conmask1_1) 0"
    )

    # ---- Combine everything ----
    out_final <- c(
        head_part,
        ev_lines,
        con_lines,
        "",
        "##########################################################",
        "# Now options that don't appear in the GUI",
        "",
        "# Alternative (to BETting) mask image",
        'set fmri(alternative_mask) ""',
        "",
        "# Initial structural space registration initialisation transform",
        'set fmri(init_initial_highres) ""',
        "",
        "# Structural space registration initialisation transform",
        'set fmri(init_highres) ""',
        "",
        "# Standard space registration initialisation transform",
        'set fmri(init_standard) ""',
        "",
        "# For full FEAT analysis: overwrite existing .feat output dir?",
        "set fmri(overwrite_yn) 0"
    )

    return(out_final)
}

# -----------------------------------------------------------------------------
# WRAPPER FUNCTION
#' Write a FEAT design (.fsf) and a human-readable summary text
#'
#' @inheritParams func_write_design_fsf
#' @param subject_id, run_id, task_id, model_id, confset_id, pipeline_id
#'   identifiers for the summary.
#' @param omitted EVs left out of this run (name -> manifest status).
#'
#' @return Invisibly returns a list with \code{fsf} and \code{summary} paths.
#' @export
write_design_fsf_and_summary <- function(
    template_file,
    feat_outdir,
    bold_file,
    confound_file,
    npts,
    tr              = 1.5,
    smooth_fwhm     = 5,
    total_vox,
    regs,
    regs_name,
    composite_contrasts = list(),
    identity_cols   = seq_along(regs),
    subject_id,
    run_id,
    task_id,
    model_id,
    confset_id,
    pipeline_id,
    use_temporal_deriv      = TRUE,
    use_hpf                 = TRUE,
    hpf_cutoff              = 128,
    registration            = "template",
    poststats               = NULL,
    omitted                 = character(0),
    hpf_description         = NULL,
    registration_description = "FEAT registration behaviour as defined in the template (regstandard_yn etc.)."
) {
    feat_parent <- dirname(feat_outdir)
    dir.create(feat_parent, recursive = TRUE, showWarnings = FALSE)

    if (is.null(hpf_description)) {
        hpf_description <- if (use_hpf) {
            sprintf("HPF enabled: %gs cutoff (temphp_yn=1, paradigm_hp=%g). Per-EV temporal filtering also enabled (tempfilt_yn=1).",
                    hpf_cutoff, hpf_cutoff)
        } else {
            "No HPF in FEAT (temphp_yn=0, paradigm_hp=0); per-EV filtering disabled. Any filtering must come from confound regressors."
        }
    }

    fsf_lines <- func_write_design_fsf(
        template_file       = template_file,
        feat_outdir         = feat_outdir,
        bold_file           = bold_file,
        confound_file       = confound_file,
        npts                = npts,
        tr                  = tr,
        smooth_fwhm         = smooth_fwhm,
        total_vox           = total_vox,
        regs                = regs,
        regs_name           = regs_name,
        composite_contrasts = composite_contrasts,
        identity_cols       = identity_cols,
        nb_add_contrast     = 0,
        use_temporal_deriv  = use_temporal_deriv,
        use_hpf             = use_hpf,
        hpf_cutoff          = hpf_cutoff,
        registration        = registration,
        poststats           = poststats
    )

    fsf_path <- file.path(feat_parent, "design.fsf")
    writeLines(fsf_lines, fsf_path)

    ev_info <- paste0(sprintf("  %02d: %s", seq_along(regs), regs_name), collapse = "\n")
    con_names <- c(tools::file_path_sans_ext(regs_name[identity_cols]),
                   vapply(composite_contrasts, function(cc) cc$name, character(1)))
    con_info <- paste0(sprintf("  cope%d: %s", seq_along(con_names), con_names), collapse = "\n")
    omit_info <- if (length(omitted) > 0) {
        paste0(sprintf("  %s (%s)", names(omitted), unlist(omitted)), collapse = "\n")
    } else "  (none)"

    summary_text <- paste(
        "Design summary",
        "==============",
        "",
        sprintf("Subject:   %s", subject_id),
        sprintf("Run:       %s", run_id),
        sprintf("Task:      %s", task_id),
        sprintf("Pipeline:  %s", pipeline_id),
        sprintf("Model ID:  %s", model_id),
        sprintf("Confset:   %s", confset_id),
        "",
        sprintf("TR:                 %.3f s", tr),
        sprintf("Volumes (npts):     %d", npts),
        sprintf("Spatial voxels:     %d", total_vox),
        sprintf("Smoothing FWHM:     %.2f mm", smooth_fwhm),
        sprintf("Temporal derivative: %s", ifelse(use_temporal_deriv, "YES", "NO")),
        "",
        "High-pass filtering:",
        sprintf("  %s", hpf_description),
        "",
        "Registration:",
        sprintf("  %s", registration_description),
        "",
        "BOLD file:",
        sprintf("  %s", bold_file),
        "",
        "Confound file:",
        sprintf("  %s", confound_file),
        "",
        "EV files:",
        ev_info,
        "",
        "EVs left out of this run (from ev_manifest.tsv):",
        omit_info,
        "",
        "Contrasts:",
        con_info,
        "",
        "FSF file:",
        sprintf("  %s", fsf_path),
        "",
        sep = "\n"
    )

    writeLines(summary_text, file.path(feat_parent, "design_summary.txt"))

    invisible(list(fsf = fsf_path, summary = file.path(feat_parent, "design_summary.txt")))
}

# -----------------------------------------------------------------------------
#' Generate FEAT designs for one subject (all requested runs)
#'
#' Each run is handled on its own: a problem in one run (missing BOLD,
#' confounds or regressors, or a contrast that cannot be estimated) is recorded
#' in the returned status table and the other runs still get their designs.
#'
#' Run status values:
#'   designed       design.fsf written
#'   not_estimated  a named contrast needs an EV with no usable events in this
#'                  run; no design.fsf, NOT_ESTIMATED.txt written (spec sec. 8)
#'   no_regressors  no ev_manifest.tsv for the run (behaviour not processed)
#'   error          anything else (message in `reason`)
#'
#' @return Invisibly returns a data.frame, one row per run.
#' @export
run_single_subject <- function(
    base_dir,
    template_file,
    subject_id,
    task_id,
    runs,
    model_id,
    confset_id,
    dims_csv,
    pipeline_id = "tedana",
    use_hpf = TRUE
) {
    library(dplyr)
    library(stringr)
    library(readr)

    bold_dims <- readr::read_csv(dims_csv, show_col_types = FALSE)
    design_id <- paste(model_id, confset_id, sep = "_")

    results <- list()

    status_row <- function(run_id, status, reason = "", fsf = "", summary = "",
                           n_evs = NA_integer_, n_contrasts = NA_integer_, omitted = "") {
        data.frame(subject = subject_id, task = task_id, pipeline = pipeline_id,
                   run = run_id, status = status, reason = reason,
                   n_evs = n_evs, n_contrasts = n_contrasts, omitted_evs = omitted,
                   fsf = fsf, summary = summary, stringsAsFactors = FALSE)
    }

    for (run_id in runs) {

        feat_parent <- file.path(base_dir, "GLMs/gambling_task/feats", design_id,
                                 pipeline_id, task_id, subject_id, run_id)
        feat_outdir <- file.path(feat_parent, run_id)
        not_est_file <- file.path(feat_parent, "NOT_ESTIMATED.txt")

        row <- tryCatch({

            this_info <- bold_dims %>%
                filter(subject == subject_id, task == task_id,
                       pipeline == pipeline_id, run == run_id)
            if (nrow(this_info) != 1) {
                stop("Could not uniquely find dims for ", subject_id, " ", task_id, " ",
                     pipeline_id, " ", run_id)
            }

            npts      <- this_info$n_trs
            total_vox <- this_info$dim_x * this_info$dim_y * this_info$dim_z

            # BOLD file path
            #   robust_tedana / tedana : tedana's denoised image (warped to MNI)
            #   mppca_optcom           : fMRIPrep-ME optimally combined MNI image of
            #                            the MPPCA-denoised data (Option 1; tedana
            #                            noise goes in as confound regressors)
            #   vanilla                : vanilla fMRIPrep MNI image of the raw data
            #                            (Option 2)
            fmriprep_bold <- function(deriv) file.path(
                base_dir, deriv, subject_id, "ses-S01", "func",
                sprintf("%s_ses-S01_task-%s_%s_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz",
                        subject_id, task_id, run_id)
            )

            if (pipeline_id %in% c("mppca_optcom", "vanilla")) {
                bold_file <- fmriprep_bold(if (pipeline_id == "mppca_optcom")
                    "data/bids_mppca_denoised/derivatives/fmriprep_me" else
                    "data/bids/derivatives/fmriprep_vanilla")
                if (!file.exists(bold_file)) stop("BOLD file not found: ", bold_file)
            } else {
                bold_base <- if (pipeline_id == "robust_tedana") {
                    file.path(base_dir, "data/bids_mppca_denoised/derivatives/tedana")
                } else {
                    file.path(base_dir, "data/bids/derivatives/tedana")
                }
                bold_file <- file.path(
                    bold_base, subject_id, "ses-S01",
                    sprintf("%s_ses-S01_task-%s_%s", subject_id, task_id, run_id),
                    "desc-denoised_space-MNI152NLin2009cAsym_bold.nii.gz"
                )
            }

            # Structure: GLMs/gambling_task/confounds/<pipeline>/<confset>/<task>/<subject>/
            #            <subject>_ses-S01_task-<task>_<run>_confounds_<confset>.tsv
            confound_file <- file.path(
                base_dir, "GLMs/gambling_task/confounds", pipeline_id, confset_id, task_id,
                subject_id,
                sprintf("%s_ses-S01_task-%s_%s_confounds_%s.tsv",
                        subject_id, task_id, run_id, confset_id)
            )
            # New pipelines: refuse to write a design without its confound file
            # (add_tedana_rejected.py renames a file it could not complete, so a
            # design can never silently fall back to motion + aCompCor only).
            if (pipeline_id %in% c("mppca_optcom", "vanilla") && !file.exists(confound_file)) {
                stop("Confound file not found: ", confound_file)
            }

            ev_info <- get_ev_paths_from_yaml(
                base_dir,
                glm_models_yaml = file.path(base_dir, "code", "04_glm", "00_configs", "glm_models.yml"),
                model_id   = model_id,
                task_id    = task_id,
                subject_id = subject_id,
                run_id     = run_id
            )
            s <- ev_info$settings

            if (ev_info$status != "ok") {
                # never leave a design from an earlier build behind
                unlink(file.path(feat_parent, c("design.fsf", "design_summary.txt")))
                if (ev_info$status == "not_estimated") {
                    dir.create(feat_parent, recursive = TRUE, showWarnings = FALSE)
                    writeLines(c(
                        sprintf("%s %s %s %s: NOT ESTIMATED for this model", model_id, pipeline_id,
                                subject_id, run_id),
                        "Stage:  design (a contrast of interest needs an EV with no usable events in this run)",
                        paste0("Reason: ", ev_info$reasons),
                        paste0("Date:   ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
                    ), not_est_file)
                }
                status_row(run_id, ev_info$status, ev_info$reasons,
                           omitted = paste(sprintf("%s(%s)", names(ev_info$omitted),
                                                   unlist(ev_info$omitted)), collapse = ";"))
            } else {
                if (grepl("\\.feat$", feat_outdir)) {
                    stop("feat_outdir must NOT end with '.feat': ", feat_outdir)
                }
                unlink(not_est_file)

                use_hpf_eff <- use_hpf && s$hpf_cutoff_s > 0
                reg_desc <- if (s$registration == "none") {
                    "FEAT registration OFF (regstandard_yn=0): data already in MNI152NLin2009cAsym. Identity reg/ to be added before any higher-level FEAT (Mumford workaround)."
                } else {
                    "FEAT registration as specified in template (e.g. regstandard_yn=1 to FSL MNI152_2mm)."
                }

                res_paths <- write_design_fsf_and_summary(
                    template_file       = template_file,
                    feat_outdir         = feat_outdir,
                    bold_file           = bold_file,
                    confound_file       = confound_file,
                    npts                = npts,
                    tr                  = 1.5,
                    smooth_fwhm         = s$smoothing_mm,
                    total_vox           = total_vox,
                    regs                = ev_info$regs,
                    regs_name           = ev_info$regs_name,
                    composite_contrasts = ev_info$contrasts,
                    identity_cols       = ev_info$identity_cols,
                    subject_id          = subject_id,
                    run_id              = run_id,
                    task_id             = task_id,
                    model_id            = model_id,
                    confset_id          = confset_id,
                    pipeline_id         = pipeline_id,
                    use_temporal_deriv  = isTRUE(s$temporal_derivatives),
                    use_hpf             = use_hpf_eff,
                    hpf_cutoff          = s$hpf_cutoff_s,
                    registration        = s$registration,
                    # TRUE -> leave the template as is (legacy); FALSE -> switch off
                    poststats           = if (isTRUE(s$poststats)) NULL else FALSE,
                    omitted             = ev_info$omitted,
                    hpf_description     = if (use_hpf_eff) {
                        sprintf("HPF in FEAT: %gs cutoff (temphp_yn=1, paradigm_hp=%g). Per-EV filtering enabled.",
                                s$hpf_cutoff_s, s$hpf_cutoff_s)
                    } else {
                        "No HPF in FEAT (temphp_yn=0, paradigm_hp=0); per-EV filtering disabled."
                    },
                    registration_description = reg_desc
                )

                message("Wrote design for ", subject_id, " ", run_id,
                        "\n  FSF:     ", res_paths$fsf,
                        "\n  Summary: ", res_paths$summary,
                        if (length(ev_info$omitted) > 0)
                            paste0("\n  Omitted: ", paste(names(ev_info$omitted), collapse = ", ")) else "")

                status_row(run_id, "designed", "", res_paths$fsf, res_paths$summary,
                           n_evs = length(ev_info$regs),
                           n_contrasts = length(ev_info$identity_cols) + length(ev_info$contrasts),
                           omitted = paste(sprintf("%s(%s)", names(ev_info$omitted),
                                                   unlist(ev_info$omitted)), collapse = ";"))
            }
        }, error = function(e) {
            message("ERROR for ", subject_id, " ", run_id, ": ", conditionMessage(e))
            status_row(run_id, "error", conditionMessage(e))
        })

        if (row$status != "designed") {
            message(subject_id, " ", run_id, ": ", row$status,
                    if (nzchar(row$reason)) paste0(" -- ", row$reason) else "")
        }
        results[[run_id]] <- row
    }

    results_df <- dplyr::bind_rows(results)
    invisible(results_df)
}
