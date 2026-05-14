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


# ------------------------------------------------------------------------------
# Method name mapping between FSSM-facing names and WeightIt's internal config.
# ------------------------------------------------------------------------------

#' Translate an FSSM method name to WeightIt arguments
#'
#' Returns a list with `wi_method`, `wi_estimand`, and `stabilize` ready to
#' feed into [WeightIt::weightit()]. For `ebal` the `wi_estimand` is taken
#' from the user-supplied `estimand_override` (default `"ATE"`).
#'
#' @param method Character. FSSM-facing method name.
#' @param estimand_override Character or NULL. Only consulted for `ebal`.
#'
#' @return Named list with elements `wi_method`, `wi_estimand`, `stabilize`,
#'   `fssm_estimand` (the estimand label to record on the contract output).
#' @keywords internal
#' @noRd
.weightit_spec <- function(method,
                           estimand_override = NULL) {
  switch(method,
    "ipw" = list(
      wi_method     = "glm",
      wi_estimand   = "ATE",
      stabilize     = FALSE,
      fssm_estimand = "ATE"
    ),
    "sipw" = list(
      wi_method     = "glm",
      wi_estimand   = "ATE",
      stabilize     = TRUE,
      fssm_estimand = "ATE"
    ),
    "overlap" = list(
      wi_method     = "glm",
      wi_estimand   = "ATO",
      stabilize     = FALSE,
      fssm_estimand = "ATO"
    ),
    "matching" = list(
      wi_method     = "glm",
      wi_estimand   = "ATT",
      stabilize     = FALSE,
      fssm_estimand = "ATT"
    ),
    "ebal" = {
      est <- if (is.null(estimand_override)) "ATE" else estimand_override
      est <- match.arg(est, c("ATE", "ATT"))
      list(
        wi_method     = "ebal",
        wi_estimand   = est,
        stabilize     = FALSE,
        fssm_estimand = est
      )
    },
    "cbps" = list(
      wi_method     = "cbps",
      wi_estimand   = "ATE",
      stabilize     = FALSE,
      fssm_estimand = "ATE"
    ),
    stop(
      "Internal error: .weightit_spec() called with unknown method '",
      method, "'.",
      call. = FALSE
    )
  )
}


# ------------------------------------------------------------------------------
# Unified WeightIt-backed weight provider
# ------------------------------------------------------------------------------

#' WeightIt-backed weight provider (covers ipw, sipw, overlap, matching, ebal, cbps)
#'
#' Builds a binary treatment indicator `T_i = 1{X_i >= T_X}`, fits a WeightIt
#' model on the supplied confounders, and returns the FSSM weight-provider
#' contract. Failures (singular models, all-treated, etc.) are caught with
#' `tryCatch` and the helper falls back to uniform weights with a warning.
#'
#' @param X_star Numeric vector of latent scores (0-100).
#' @param T_X Numeric. Bottleneck threshold for binarisation.
#' @param confounder_df Data frame of confounders aligned with `X_star`.
#' @param method Character. FSSM-facing method name (`"ipw"`, `"sipw"`,
#'   `"overlap"`, `"matching"`, `"ebal"`, `"cbps"`).
#' @param estimand Optional character. Only consulted for `method = "ebal"`.
#' @param trim_quantiles Numeric vector of length 2 (lower, upper) used to
#'   winsorise the WeightIt-returned weights before renormalising.
#' @param min_complete Integer minimum number of complete cases.
#'
#' @return A list following the FSSM weight-provider contract.
#' @keywords internal
#' @noRd
.weights_weightit <- function(X_star,
                              T_X,
                              confounder_df,
                              method,
                              estimand = NULL,
                              trim_quantiles = c(0.01, 0.99),
                              min_complete = 10L) {

  n <- length(X_star)

  if (!requireNamespace("WeightIt", quietly = TRUE)) {
    stop(
      "Method '", method, "' requires the 'WeightIt' package. ",
      "Install it with: install.packages('WeightIt')",
      call. = FALSE
    )
  }

  spec <- .weightit_spec(method, estimand_override = estimand)

  # ----------------------------------------------------------------------------
  # Build binary treatment indicator and assemble the modelling frame.
  # We drop incomplete cases for the WeightIt call and re-insert them at the
  # end with the mean weight (matches the legacy binary IPW behaviour).
  # ----------------------------------------------------------------------------
  T_bin <- as.integer(X_star >= T_X)
  n_treated <- sum(T_bin == 1L, na.rm = TRUE)
  n_control <- sum(T_bin == 0L, na.rm = TRUE)

  if (n_treated < 5L || n_control < 5L) {
    warning(
      "Method '", method, "': extreme imbalance (",
      n_treated, " treated / ", n_control, " control). ",
      "Falling back to uniform weights.",
      call. = FALSE
    )
    res <- .weights_uniform(n,
      note = paste0("Fallback uniform weights for method = '", method,
                    "': extreme imbalance."))
    res$method <- "none"
    res$estimand <- NA_character_
    return(res)
  }

  if (is.null(confounder_df) || ncol(confounder_df) == 0L) {
    warning(
      "Method '", method, "': no confounders supplied. ",
      "Falling back to uniform weights.",
      call. = FALSE
    )
    return(.weights_uniform(n,
      note = paste0("Fallback uniform weights for method = '", method,
                    "': no confounders.")))
  }

  mf <- data.frame(.T_bin = T_bin, confounder_df, check.names = FALSE)
  complete_idx <- stats::complete.cases(mf)
  n_complete <- sum(complete_idx)
  if (n_complete < min_complete) {
    warning(
      "Method '", method, "': only ", n_complete,
      " complete cases. Falling back to uniform weights.",
      call. = FALSE
    )
    return(.weights_uniform(n,
      note = paste0("Fallback uniform weights for method = '", method,
                    "': insufficient complete cases.")))
  }
  mf_c <- mf[complete_idx, , drop = FALSE]

  conf_names <- names(confounder_df)
  fml <- stats::as.formula(
    paste(".T_bin ~", paste(conf_names, collapse = " + "))
  )

  W <- tryCatch(
    WeightIt::weightit(
      fml,
      data      = mf_c,
      method    = spec$wi_method,
      estimand  = spec$wi_estimand,
      stabilize = isTRUE(spec$stabilize)
    ),
    error = function(e) {
      warning(
        "WeightIt fit failed for method = '", method, "': ", conditionMessage(e),
        ". Falling back to uniform weights.",
        call. = FALSE
      )
      NULL
    }
  )

  if (is.null(W)) {
    return(.weights_uniform(n,
      note = paste0("Fallback uniform weights for method = '", method,
                    "': WeightIt fit failed.")))
  }

  # ----------------------------------------------------------------------------
  # Pull raw weights, winsorise, renormalise, reconstruct full-length vector.
  # ----------------------------------------------------------------------------
  raw_w <- as.numeric(W$weights)
  trimmed <- .trim_weights(raw_w, quantiles = trim_quantiles)

  full_w <- rep(NA_real_, n)
  full_w[complete_idx] <- trimmed
  if (anyNA(full_w)) {
    full_w[is.na(full_w)] <- mean(trimmed, na.rm = TRUE)
  }
  full_w <- full_w / sum(full_w)

  # ----------------------------------------------------------------------------
  # Propensity scores: WeightIt exposes them for ps/cbps but not ebal.
  # ----------------------------------------------------------------------------
  prop_full <- NULL
  if (!is.null(W$ps)) {
    ps_c <- as.numeric(W$ps)
    prop_full <- rep(NA_real_, n)
    prop_full[complete_idx] <- ps_c
  }

  # ----------------------------------------------------------------------------
  # Method-specific diagnostics + balance via cobalt (best-effort).
  # ----------------------------------------------------------------------------
  diag <- list(
    method        = method,
    wi_method     = spec$wi_method,
    wi_estimand   = spec$wi_estimand,
    stabilize     = isTRUE(spec$stabilize),
    n_complete    = n_complete,
    n_missing     = n - n_complete,
    n_treated     = n_treated,
    n_control     = n_control,
    p_treated     = mean(T_bin == 1L, na.rm = TRUE),
    trim_quantiles = trim_quantiles
  )

  bal <- .balance_diagnostics(W, fml, mf_c)
  diag$balance_smd_unweighted <- bal$smd_un
  diag$balance_smd_weighted   <- bal$smd_adj
  diag$max_smd                <- bal$max_smd
  diag$balance_table          <- bal$table

  diag <- .augment_common_diagnostics(full_w, diag = diag)

  list(
    weights     = full_w,
    method      = method,
    estimand    = spec$fssm_estimand,
    propensity  = prop_full,
    diagnostics = diag,
    call        = NULL
  )
}


# ------------------------------------------------------------------------------
# cobalt-based balance diagnostics
# ------------------------------------------------------------------------------

#' Compute pre/post-weighting absolute SMDs via cobalt
#'
#' Returns a list with:
#'   - `smd_un`   : named numeric of unweighted absolute SMDs per covariate
#'   - `smd_adj`  : named numeric of weighted   absolute SMDs per covariate
#'   - `max_smd`  : numeric scalar = max(|smd_adj|), NA if cobalt unavailable
#'   - `table`    : the cobalt::bal.tab() Balance data frame, or NULL
#'
#' Silently degrades to all-NA output if cobalt is not installed, so callers
#' never have to gate on `requireNamespace("cobalt")`.
#'
#' @param W A `weightit` object.
#' @param fml The formula used in the WeightIt fit.
#' @param data Data frame supplied to the WeightIt fit.
#'
#' @return A list (see Description).
#' @keywords internal
#' @noRd
.balance_diagnostics <- function(W, fml, data) {

  empty <- list(smd_un = NULL, smd_adj = NULL, max_smd = NA_real_, table = NULL)

  if (!requireNamespace("cobalt", quietly = TRUE)) return(empty)

  bt <- tryCatch(
    cobalt::bal.tab(W, un = TRUE, abs = TRUE),
    error = function(e) NULL
  )
  if (is.null(bt) || is.null(bt$Balance)) return(empty)

  bal <- bt$Balance

  # Drop the prop.score row if present; we want covariate balance only.
  if (!is.null(bal$Type)) {
    bal <- bal[bal$Type != "Distance", , drop = FALSE]
  }

  if (nrow(bal) == 0) return(empty)

  un_col  <- if ("Diff.Un"  %in% names(bal)) "Diff.Un"  else NULL
  adj_col <- if ("Diff.Adj" %in% names(bal)) "Diff.Adj" else NULL

  smd_un  <- if (!is.null(un_col))  setNames(abs(bal[[un_col]]),  rownames(bal)) else NULL
  smd_adj <- if (!is.null(adj_col)) setNames(abs(bal[[adj_col]]), rownames(bal)) else NULL
  max_smd <- if (!is.null(smd_adj)) max(smd_adj, na.rm = TRUE) else NA_real_

  list(smd_un = smd_un, smd_adj = smd_adj, max_smd = max_smd, table = bal)
}
