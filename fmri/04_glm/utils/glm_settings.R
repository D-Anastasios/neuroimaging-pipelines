# -----------------------------------------------------------------------------
# glm_settings.R -- per-model FEAT/design settings, shared by the regressor and
# design scripts.
#
# Defaults follow the Tiger preregistration (tiger_glm_spec.md section 5):
#   50 s high-pass, no temporal derivatives, 5 mm smoothing, no FEAT
#   registration (data are already in MNI space), named contrasts only, EVs with
#   no usable events omitted from the run, no first-level post-stats.
#
# A model overrides any of them with an optional `fsl:` block in
# glm_models.yml. The legacy models (glm01_* ..., sanity_check, decoding_*)
# carry `fsl: *legacy_fsl`, which restores the settings they were built with.
#
#   hpf_cutoff_s          high-pass cutoff in seconds (0 = no high-pass)
#   temporal_derivatives  add a temporal derivative to every task EV
#   smoothing_mm          spatial smoothing FWHM
#   registration          "none"     -> regstandard_yn 0 (data already in MNI)
#                         "template" -> leave the template's registration on
#   identity_contrasts    TRUE  -> one +1 contrast per EV, then the named ones
#                         FALSE -> named contrasts only (per_trial EVs still
#                                  get one contrast per trial)
#   omit_empty_evs        TRUE  -> EVs the regressor stage marked empty /
#                                  zero-variance / dropped are left out of the
#                                  run's design (see ev_manifest.tsv)
#                         FALSE -> old behaviour: every EV file is used as is
#   poststats             FEAT first-level thresholding/rendering on or off
# -----------------------------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x)) y else x

GLM_FSL_DEFAULTS <- list(
  hpf_cutoff_s         = 50,
  temporal_derivatives = FALSE,
  smoothing_mm         = 5,
  registration         = "none",
  identity_contrasts   = FALSE,
  omit_empty_evs       = TRUE,
  poststats            = FALSE
)

resolve_fsl_settings <- function(model_cfg) {
  over <- model_cfg$fsl %||% list()
  unknown <- setdiff(names(over), names(GLM_FSL_DEFAULTS))
  if (length(unknown) > 0) {
    stop("Unknown key(s) in the model's fsl: block: ", paste(unknown, collapse = ", "),
         ". Allowed: ", paste(names(GLM_FSL_DEFAULTS), collapse = ", "))
  }
  s <- modifyList(GLM_FSL_DEFAULTS, over)
  if (!s$registration %in% c("none", "template")) {
    stop("fsl: registration must be 'none' or 'template', got '", s$registration, "'")
  }
  s
}

# EV manifest statuses that mean "a file was written and belongs in the design".
EV_STATUS_IN_DESIGN <- c("ok", "kept_zero")
