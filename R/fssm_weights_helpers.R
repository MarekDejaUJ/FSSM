# ==============================================================================
# FSSM Package - Weight Provider Helpers (CE branch, Phase 1)
# ==============================================================================
# Internal helpers that adhere to the unified weight-provider contract:
#
#   list(
#     weights      = numeric(n),   # normalized to sum to 1
#     method       = character(1),
#     estimand     = character(1), # "ATE", "ATT", "ATO", "POP", or NA
#     propensity   = numeric(n) | NULL,
#     diagnostics  = list(ess, ess_ratio, weight_cv, ...),
#     call         = NULL          # filled in by compute_fssm_weights()
#   )
#
# These helpers are intentionally minimal in Phase 1. They wrap the pre-existing
# calculate_gps_weights() and calculate_binary_weights() functions so that
# zero-behaviour-change is guaranteed: GPS and binary IPW must produce
# byte-identical numeric output to the pre-CE branch.
# ==============================================================================


# ------------------------------------------------------------------------------
# Uniform weights
# ------------------------------------------------------------------------------

#' Uniform weight provider
#'
#' Returns a flat 1/n weight vector. Used as the fallback whenever the user does
#' not supply confounders, or when an upstream model fails.
#'
#' @param n Integer. Number of observations.
#' @param note Optional character note recorded in `diagnostics$note`.
#'
#' @return A list following the FSSM weight-provider contract.
#' @keywords internal
#' @noRd
.weights_uniform <- function(n, note = "Uniform weights (no confounder adjustment)") {
  w <- rep(1 / n, n)
  list(
    weights     = w,
    method      = "none",
    estimand    = NA_character_,
    propensity  = NULL,
    diagnostics = list(
      method     = "uniform",
      note       = note,
      ess        = n,
      ess_ratio  = 1.0,
      weight_cv  = 0,
      max_to_mean = 1
    ),
    call = NULL
  )
}


# ------------------------------------------------------------------------------
# GPS (continuous-treatment propensity)
# ------------------------------------------------------------------------------

#' GPS weight provider
#'
#' Thin wrapper around [calculate_gps_weights()] that returns the weight-provider
#' contract shape. Used for `method = "gps"` in [compute_fssm_weights()].
#'
#' @param mu_S Numeric vector of fuzzy sufficiency membership values (0-1).
#' @param confounder_df Data frame of confounder variables.
#' @param trim_quantiles Numeric vector of length 2. Quantiles for weight trimming.
#'
#' @return A list following the FSSM weight-provider contract.
#' @keywords internal
#' @noRd
.weights_gps <- function(mu_S, confounder_df, trim_quantiles = c(0.01, 0.99)) {

  res <- calculate_gps_weights(
    mu_S            = mu_S,
    confounders     = confounder_df,
    trim_quantiles  = trim_quantiles
  )

  # If calculate_gps_weights fell back to uniform (e.g. no confounders) it
  # records method = "uniform" in diagnostics. Surface that as method = "none"
  # at the contract level so callers can tell.
  reported_method <- if (isTRUE(res$diagnostics$method == "uniform")) "none" else "gps"
  reported_estimand <- if (reported_method == "gps") "ATE" else NA_character_

  diag <- .augment_common_diagnostics(res$weights, diag = res$diagnostics)

  list(
    weights     = res$weights,
    method      = reported_method,
    estimand    = reported_estimand,
    propensity  = NULL,         # GPS uses densities, not a binary propensity
    diagnostics = diag,
    call        = NULL
  )
}


# ------------------------------------------------------------------------------
# Binary IPW
# ------------------------------------------------------------------------------

#' Binary IPW weight provider
#'
#' Thin wrapper around [calculate_binary_weights()]. Used for both
#' `method = "binary"` and `method = "ipw"` aliases in Phase 1.
#'
#' @param X_star Numeric vector of latent scores (0-100).
#' @param T_X Numeric bottleneck threshold.
#' @param confounder_df Data frame of confounder variables.
#' @param trim_quantiles Numeric vector of length 2. Quantiles for weight trimming.
#' @param method_label Character label to record in the returned contract
#'   (e.g. "binary" or "ipw"). Defaults to "binary".
#'
#' @return A list following the FSSM weight-provider contract.
#' @keywords internal
#' @noRd
.weights_binary_ipw <- function(X_star, T_X, confounder_df,
                                trim_quantiles = c(0.01, 0.99),
                                method_label = "binary") {

  res <- calculate_binary_weights(
    X_star          = X_star,
    T_X             = T_X,
    confounders     = confounder_df,
    trim_quantiles  = trim_quantiles
  )

  reported_method <- if (isTRUE(res$diagnostics$method == "uniform")) "none" else method_label
  reported_estimand <- if (reported_method != "none") "ATE" else NA_character_

  # Recover propensity scores when the model converged
  prop <- res$diagnostics$propensity_scores  # not exported today; leave NULL if absent
  if (is.null(prop)) prop <- NULL

  diag <- .augment_common_diagnostics(res$weights, diag = res$diagnostics)

  list(
    weights     = res$weights,
    method      = reported_method,
    estimand    = reported_estimand,
    propensity  = prop,
    diagnostics = diag,
    call        = NULL
  )
}


# ------------------------------------------------------------------------------
# Trim helper
# ------------------------------------------------------------------------------

#' Trim a numeric weight vector at fixed quantiles
#'
#' Winsorises weights at the supplied quantiles then renormalises to sum to 1.
#' Used by future Phase 2+ helpers; exposed here so the dispatcher can apply
#' an extra trim layer uniformly.
#'
#' @param w Numeric vector of weights (need not be normalised).
#' @param quantiles Numeric vector of length 2 (lower, upper) in \[0, 1\].
#'
#' @return Numeric vector of trimmed, normalised weights summing to 1.
#' @keywords internal
#' @noRd
.trim_weights <- function(w, quantiles = c(0.01, 0.99)) {
  if (length(w) == 0) return(w)
  if (anyNA(w)) {
    mean_w <- mean(w, na.rm = TRUE)
    w[is.na(w)] <- mean_w
  }
  qs <- stats::quantile(w, quantiles, na.rm = TRUE)
  w <- pmax(pmin(w, qs[2]), qs[1])
  s <- sum(w)
  if (!is.finite(s) || s <= 0) return(rep(1 / length(w), length(w)))
  w / s
}


# ------------------------------------------------------------------------------
# Common diagnostics
# ------------------------------------------------------------------------------

#' Compute method-agnostic diagnostics from a weight vector
#'
#' Returns the four diagnostics that are computable for every weight method:
#' effective sample size, ESS ratio, weight coefficient of variation, and the
#' max-to-mean weight ratio. Method-specific diagnostics (propensity R^2, SMD,
#' AUC, etc.) are produced by the individual helpers and merged on top.
#'
#' @param weights Numeric vector summing (approximately) to 1.
#' @param diag Existing diagnostics list to augment (default empty).
#'
#' @return A list merging the supplied `diag` with the common diagnostics.
#' @keywords internal
#' @noRd
.augment_common_diagnostics <- function(weights, diag = list()) {

  n <- length(weights)
  if (n == 0) {
    return(c(diag, list(ess = 0, ess_ratio = 0, weight_cv = NA_real_,
                        max_to_mean = NA_real_)))
  }

  # ESS is computed on the normalised vector (sum to 1). Re-normalise just in
  # case to keep the helper safe to call on arbitrary numeric vectors.
  s <- sum(weights, na.rm = TRUE)
  w <- if (is.finite(s) && s > 0) weights / s else rep(1 / n, n)

  ess <- 1 / sum(w^2, na.rm = TRUE)
  ess_ratio <- ess / n

  mean_w <- mean(w, na.rm = TRUE)
  sd_w <- stats::sd(w, na.rm = TRUE)
  weight_cv <- if (is.finite(mean_w) && mean_w > 0) sd_w / mean_w else NA_real_
  max_to_mean <- if (is.finite(mean_w) && mean_w > 0) max(w, na.rm = TRUE) / mean_w else NA_real_

  # If the underlying helper already computed ess/ess_ratio they take priority
  # so we don't break byte-identical output for legacy GPS/binary.
  out <- diag
  if (is.null(out$ess))         out$ess <- ess
  if (is.null(out$ess_ratio))   out$ess_ratio <- ess_ratio
  if (is.null(out$weight_cv))   out$weight_cv <- weight_cv
  if (is.null(out$max_to_mean)) out$max_to_mean <- max_to_mean

  out
}
