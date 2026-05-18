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
  prop <- res$diagnostics$propensity_scores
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
                              base_weights = NULL,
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

  weightit_args <- list(
      fml,
      data      = mf_c,
      method    = spec$wi_method,
      estimand  = spec$wi_estimand,
      stabilize = isTRUE(spec$stabilize)
  )
  if (!is.null(base_weights)) {
    weightit_args$s.weights <- base_weights[complete_idx]
  }

  W <- tryCatch(
    do.call(WeightIt::weightit, weightit_args),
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
    trim_quantiles = trim_quantiles,
    has_base_weights = !is.null(base_weights)
  )

  bal <- .balance_diagnostics(W, fml, mf_c)
  diag$balance_smd_unweighted <- bal$smd_un
  diag$balance_smd_weighted   <- bal$smd_adj
  diag$max_smd                <- bal$max_smd
  diag$balance_table          <- bal$table
  diag$propensity_scores      <- prop_full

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
# Kernel mean matching
# ------------------------------------------------------------------------------

#' Kernel mean matching weight provider
#'
#' Builds `T_i = 1{X_i >= T_X}` and solves one KMM problem within each treatment
#' group, matching that group's covariate distribution to the pooled covariate
#' distribution. This yields ATE-oriented distribution-balancing weights.
#'
#' @param X_star Numeric vector of latent scores (0-100).
#' @param T_X Numeric. Bottleneck threshold for binarisation.
#' @param confounder_df Data frame of confounders aligned with `X_star`.
#' @param kernel Character. Currently `"rbf"`.
#' @param bandwidth Character `"median"` or positive numeric RBF bandwidth.
#' @param kmm_B Numeric upper bound on individual source weights.
#' @param kmm_epsilon Numeric sum-constraint tolerance.
#' @param trim_quantiles Numeric vector of length 2 for winsorisation.
#' @param min_complete Integer minimum number of complete cases.
#'
#' @return A list following the FSSM weight-provider contract.
#' @keywords internal
#' @noRd
.weights_kmm <- function(X_star,
                         T_X,
                         confounder_df,
                         kernel = "rbf",
                         bandwidth = "median",
                         kmm_B = 1000,
                         kmm_epsilon = 0.01,
                         trim_quantiles = c(0.01, 0.99),
                         min_complete = 10L) {
  n <- length(X_star)
  kernel <- match.arg(kernel, c("rbf"))

  if (!is.numeric(kmm_B) || length(kmm_B) != 1L ||
      !is.finite(kmm_B) || kmm_B < 1) {
    stop("Method 'kmm': `kmm_B` must be a finite numeric value >= 1.",
         call. = FALSE)
  }
  if (!is.numeric(kmm_epsilon) || length(kmm_epsilon) != 1L ||
      !is.finite(kmm_epsilon) || kmm_epsilon < 0 || kmm_epsilon >= 1) {
    stop("Method 'kmm': `kmm_epsilon` must be in [0, 1).", call. = FALSE)
  }

  T_bin <- as.integer(X_star >= T_X)
  n_treated <- sum(T_bin == 1L, na.rm = TRUE)
  n_control <- sum(T_bin == 0L, na.rm = TRUE)
  if (n_treated < 5L || n_control < 5L) {
    warning(
      "Method 'kmm': extreme imbalance (",
      n_treated, " treated / ", n_control, " control). ",
      "Falling back to uniform weights.",
      call. = FALSE
    )
    return(.weights_uniform(n,
      note = "Fallback uniform weights for method = 'kmm': extreme imbalance."))
  }

  if (is.null(confounder_df) || ncol(confounder_df) == 0L) {
    warning(
      "Method 'kmm': no confounders supplied. Falling back to uniform weights.",
      call. = FALSE
    )
    return(.weights_uniform(n,
      note = "Fallback uniform weights for method = 'kmm': no confounders."))
  }

  mf <- data.frame(.T_bin = T_bin, confounder_df, check.names = FALSE)
  complete_idx <- stats::complete.cases(mf)
  n_complete <- sum(complete_idx)
  if (n_complete < min_complete) {
    warning(
      "Method 'kmm': only ", n_complete,
      " complete cases. Falling back to uniform weights.",
      call. = FALSE
    )
    return(.weights_uniform(n,
      note = "Fallback uniform weights for method = 'kmm': insufficient complete cases."))
  }

  if (!requireNamespace("quadprog", quietly = TRUE)) {
    stop(
      "Method 'kmm' requires the 'quadprog' package. ",
      "Install it with: install.packages('quadprog')",
      call. = FALSE
    )
  }

  mf_c <- mf[complete_idx, , drop = FALSE]
  T_c <- mf_c$.T_bin
  if (sum(T_c == 1L) < 5L || sum(T_c == 0L) < 5L) {
    warning(
      "Method 'kmm': complete cases have extreme imbalance. ",
      "Falling back to uniform weights.",
      call. = FALSE
    )
    return(.weights_uniform(n,
      note = "Fallback uniform weights for method = 'kmm': complete-case imbalance."))
  }

  x_mat <- .kmm_design_matrix(mf_c[, names(confounder_df), drop = FALSE])
  if (ncol(x_mat) == 0L) {
    warning(
      "Method 'kmm': no non-constant confounder columns after encoding. ",
      "Falling back to uniform weights.",
      call. = FALSE
    )
    return(.weights_uniform(n,
      note = "Fallback uniform weights for method = 'kmm': no usable confounders."))
  }

  bandwidth_value <- .kmm_bandwidth(x_mat, bandwidth)
  treated_idx <- which(T_c == 1L)
  control_idx <- which(T_c == 0L)

  fit_treated <- tryCatch(
    .kmm_solve_source(
      source = x_mat[treated_idx, , drop = FALSE],
      target = x_mat,
      bandwidth = bandwidth_value,
      B = kmm_B,
      epsilon = kmm_epsilon
    ),
    error = function(e) NULL
  )
  fit_control <- tryCatch(
    .kmm_solve_source(
      source = x_mat[control_idx, , drop = FALSE],
      target = x_mat,
      bandwidth = bandwidth_value,
      B = kmm_B,
      epsilon = kmm_epsilon
    ),
    error = function(e) NULL
  )

  if (is.null(fit_treated) || is.null(fit_control)) {
    warning(
      "Method 'kmm': quadratic program failed. Falling back to uniform weights.",
      call. = FALSE
    )
    return(.weights_uniform(n,
      note = "Fallback uniform weights for method = 'kmm': QP failed."))
  }

  raw_w_complete <- numeric(n_complete)
  raw_w_complete[treated_idx] <- fit_treated$weights
  raw_w_complete[control_idx] <- fit_control$weights
  raw_w_complete[!is.finite(raw_w_complete) | raw_w_complete < 0] <- 0
  if (sum(raw_w_complete) <= 0) {
    warning(
      "Method 'kmm': solver returned zero weights. Falling back to uniform weights.",
      call. = FALSE
    )
    return(.weights_uniform(n,
      note = "Fallback uniform weights for method = 'kmm': zero weights."))
  }

  trimmed <- .trim_weights(raw_w_complete, trim_quantiles)
  full_w <- rep(NA_real_, n)
  full_w[complete_idx] <- trimmed
  if (anyNA(full_w)) {
    full_w[is.na(full_w)] <- mean(trimmed, na.rm = TRUE)
  }
  full_w <- full_w / sum(full_w)

  mmd_pre_treated <- .kmm_mmd(
    source = x_mat[treated_idx, , drop = FALSE],
    target = x_mat,
    bandwidth = bandwidth_value
  )
  mmd_post_treated <- .kmm_mmd(
    source = x_mat[treated_idx, , drop = FALSE],
    target = x_mat,
    source_weights = fit_treated$weights,
    bandwidth = bandwidth_value
  )
  mmd_pre_control <- .kmm_mmd(
    source = x_mat[control_idx, , drop = FALSE],
    target = x_mat,
    bandwidth = bandwidth_value
  )
  mmd_post_control <- .kmm_mmd(
    source = x_mat[control_idx, , drop = FALSE],
    target = x_mat,
    source_weights = fit_control$weights,
    bandwidth = bandwidth_value
  )
  mmd_pre <- mean(c(mmd_pre_treated, mmd_pre_control), na.rm = TRUE)
  mmd_post <- mean(c(mmd_post_treated, mmd_post_control), na.rm = TRUE)

  diag <- list(
    method = "kmm",
    kernel = kernel,
    bandwidth = bandwidth_value,
    bandwidth_method = if (is.character(bandwidth)) bandwidth else "numeric",
    kmm_B = kmm_B,
    kmm_epsilon = kmm_epsilon,
    kmm_target = "pooled",
    n_complete = n_complete,
    n_missing = n - n_complete,
    n_treated = n_treated,
    n_control = n_control,
    p_treated = mean(T_bin == 1L, na.rm = TRUE),
    raw_weight_sum = sum(raw_w_complete),
    mmd_pre = mmd_pre,
    mmd_post = mmd_post,
    mmd_reduction = mmd_pre - mmd_post,
    mmd_pre_treated = mmd_pre_treated,
    mmd_post_treated = mmd_post_treated,
    mmd_pre_control = mmd_pre_control,
    mmd_post_control = mmd_post_control,
    kernel_condition_number = max(c(
      fit_treated$condition_number,
      fit_control$condition_number
    ), na.rm = TRUE),
    near_zero_weight_prop = mean(raw_w_complete < 1e-6),
    trim_quantiles = trim_quantiles
  )
  diag <- .augment_common_diagnostics(full_w, diag = diag)

  list(
    weights = full_w,
    method = "kmm",
    estimand = "ATE",
    propensity = NULL,
    diagnostics = diag,
    call = NULL
  )
}

#' @keywords internal
#' @noRd
.kmm_design_matrix <- function(confounder_df) {
  mm <- stats::model.matrix(~ . - 1, data = confounder_df)
  mm <- as.matrix(mm)
  if (ncol(mm) == 0L) return(mm)
  keep <- apply(mm, 2L, function(x) stats::sd(x, na.rm = TRUE) > 1e-12)
  mm <- mm[, keep, drop = FALSE]
  if (ncol(mm) == 0L) return(mm)
  mm <- scale(mm)
  mm[!is.finite(mm)] <- 0
  as.matrix(mm)
}

#' @keywords internal
#' @noRd
.kmm_bandwidth <- function(x, bandwidth = "median") {
  if (is.character(bandwidth)) {
    bandwidth <- match.arg(bandwidth, c("median"))
    d <- as.numeric(stats::dist(x))
    d <- d[is.finite(d) & d > 0]
    if (length(d) == 0L) return(1)
    out <- stats::median(d)
    if (!is.finite(out) || out <= 0) 1 else out
  } else {
    if (!is.numeric(bandwidth) || length(bandwidth) != 1L ||
        !is.finite(bandwidth) || bandwidth <= 0) {
      stop("Method 'kmm': `bandwidth` must be 'median' or a positive number.",
           call. = FALSE)
    }
    as.numeric(bandwidth)
  }
}

#' @keywords internal
#' @noRd
.rbf_kernel <- function(x, y, bandwidth) {
  x <- as.matrix(x)
  y <- as.matrix(y)
  x2 <- rowSums(x^2)
  y2 <- rowSums(y^2)
  d2 <- outer(x2, y2, "+") - 2 * tcrossprod(x, y)
  d2[d2 < 0] <- 0
  exp(-d2 / (2 * bandwidth^2))
}

#' @keywords internal
#' @noRd
.kmm_solve_source <- function(source, target, bandwidth, B, epsilon) {
  ns <- nrow(source)
  nt <- nrow(target)
  K <- .rbf_kernel(source, source, bandwidth)
  kappa_vec <- rowSums(.rbf_kernel(source, target, bandwidth))
  Dmat <- 2 * K / (ns^2)
  Dmat <- (Dmat + t(Dmat)) / 2
  jitter <- max(1e-8, max(abs(diag(Dmat)), na.rm = TRUE) * 1e-8)
  Dmat <- Dmat + diag(jitter, ns)
  dvec <- 2 * kappa_vec / (ns * nt)

  Amat <- cbind(
    rep(1, ns),
    rep(-1, ns),
    diag(ns),
    -diag(ns)
  )
  bvec <- c(
    ns * (1 - epsilon),
    -ns * (1 + epsilon),
    rep(0, ns),
    rep(-B, ns)
  )

  sol <- quadprog::solve.QP(Dmat = Dmat, dvec = dvec,
                            Amat = Amat, bvec = bvec, meq = 0L)
  w <- as.numeric(sol$solution)
  w <- pmin(pmax(w, 0), B)
  s <- sum(w)
  if (!is.finite(s) || s <= 0) {
    stop("KMM solver returned invalid weights.", call. = FALSE)
  }
  w <- w * ns / s
  list(
    weights = w,
    condition_number = tryCatch(kappa(K + diag(jitter, ns)),
                                error = function(e) NA_real_),
    objective = sol$value
  )
}

#' @keywords internal
#' @noRd
.kmm_mmd <- function(source,
                     target,
                     source_weights = NULL,
                     target_weights = NULL,
                     bandwidth) {
  ns <- nrow(source)
  nt <- nrow(target)
  sw <- if (is.null(source_weights)) rep(1 / ns, ns) else source_weights
  tw <- if (is.null(target_weights)) rep(1 / nt, nt) else target_weights
  sw <- sw / sum(sw)
  tw <- tw / sum(tw)
  Kss <- .rbf_kernel(source, source, bandwidth)
  Kst <- .rbf_kernel(source, target, bandwidth)
  Ktt <- .rbf_kernel(target, target, bandwidth)
  val <- as.numeric(
    t(sw) %*% Kss %*% sw -
      2 * t(sw) %*% Kst %*% tw +
      t(tw) %*% Ktt %*% tw
  )
  sqrt(max(0, val))
}


# ------------------------------------------------------------------------------
# Survey weighting: raking and post-stratification
# ------------------------------------------------------------------------------

#' Survey raking weight provider
#'
#' @param data Data frame with variables used in the population margins.
#' @param population_margins List with `sample` formulas and matching
#'   `population` data frames.
#' @param base_weights Optional numeric vector of base weights.
#' @param trim_quantiles Numeric vector of length 2 for winsorisation.
#'
#' @return A list following the FSSM weight-provider contract.
#' @keywords internal
#' @noRd
.weights_raking <- function(data,
                            population_margins,
                            base_weights = NULL,
                            trim_quantiles = c(0.01, 0.99)) {
  spec <- .validate_population_margins(population_margins, "raking", data)
  n <- nrow(data)

  if (!requireNamespace("survey", quietly = TRUE)) {
    stop(
      "Method 'raking' requires the 'survey' package. ",
      "Install it with: install.packages('survey')",
      call. = FALSE
    )
  }

  base_w <- .base_weights(n, base_weights)
  design_data <- data
  design_data$.fssm_base_weight <- base_w
  design <- survey::svydesign(
    ids = stats::as.formula("~1"),
    data = design_data,
    weights = stats::as.formula("~.fssm_base_weight")
  )

  raked <- tryCatch(
    survey::rake(
      design = design,
      sample.margins = spec$sample,
      population.margins = spec$population,
      control = list(maxit = 50, epsilon = 1e-07)
    ),
    error = function(e) {
      warning(
        "Survey raking failed: ", conditionMessage(e),
        ". Falling back to uniform weights.",
        call. = FALSE
      )
      NULL
    }
  )

  if (is.null(raked)) {
    return(.weights_uniform(n, "Fallback uniform weights: survey raking failed."))
  }

  raw_w <- as.numeric(stats::weights(raked, type = "sampling"))
  w <- .trim_weights(raw_w, trim_quantiles)
  margin_balance <- .margin_balance(data, w, spec)
  diag <- .survey_diagnostics(
    weights = w,
    base_weights = base_w,
    method = "raking",
    margin_names = spec$margin_names,
    margin_balance = margin_balance
  )

  list(
    weights = w,
    method = "raking",
    estimand = "POP",
    propensity = NULL,
    diagnostics = diag,
    call = NULL
  )
}

#' Post-stratification weight provider
#'
#' @param data Data frame with variables used in the population strata.
#' @param population_margins List with `sample` formula and `population` data frame.
#' @param base_weights Optional numeric vector of base weights.
#' @param trim_quantiles Numeric vector of length 2 for winsorisation.
#'
#' @return A list following the FSSM weight-provider contract.
#' @keywords internal
#' @noRd
.weights_poststrat <- function(data,
                               population_margins,
                               base_weights = NULL,
                               trim_quantiles = c(0.01, 0.99)) {
  spec <- .validate_population_margins(population_margins, "poststrat", data)
  n <- nrow(data)
  if (length(spec$sample) > 1L) {
    warning(
      "method = 'poststrat' uses the first `population_margins$sample` formula as the stratum definition.",
      call. = FALSE
    )
  }

  vars <- all.vars(spec$sample[[1L]])
  pop <- spec$population[[1L]]
  base_w <- .base_weights(n, base_weights)
  sample_key <- .stratum_key(data[, vars, drop = FALSE])
  pop_key <- .stratum_key(pop[, vars, drop = FALSE])

  sample_totals <- tapply(base_w, sample_key, sum, na.rm = TRUE)
  sample_prop <- sample_totals / sum(sample_totals, na.rm = TRUE)
  pop_prop <- stats::setNames(pop$Freq / sum(pop$Freq, na.rm = TRUE), pop_key)

  missing_sample <- setdiff(names(pop_prop), names(sample_prop))
  if (length(missing_sample) > 0L) {
    warning(
      "Post-stratification population strata absent from sample: ",
      paste(missing_sample, collapse = ", "),
      ". They cannot receive sample weight.",
      call. = FALSE
    )
  }

  ratio <- pop_prop[names(sample_prop)] / sample_prop
  names(ratio) <- names(sample_prop)
  ratio[!is.finite(ratio)] <- 1
  missing_pop <- setdiff(unique(sample_key), names(pop_prop))
  if (length(missing_pop) > 0L) {
    warning(
      "Sample strata missing from population margins: ",
      paste(missing_pop, collapse = ", "),
      ". Retaining base weights for those cases.",
      call. = FALSE
    )
  }

  adj <- ratio[sample_key]
  adj[!is.finite(adj)] <- 1
  raw_w <- base_w * adj
  w <- .trim_weights(raw_w, trim_quantiles)
  margin_balance <- .margin_balance(data, w, spec[ c("sample", "population", "margin_names") ])
  diag <- .survey_diagnostics(
    weights = w,
    base_weights = base_w,
    method = "poststrat",
    margin_names = spec$margin_names[1L],
    margin_balance = margin_balance
  )
  diag$strata <- vars
  diag$n_population_strata_absent_from_sample <- length(missing_sample)

  list(
    weights = w,
    method = "poststrat",
    estimand = "POP",
    propensity = NULL,
    diagnostics = diag,
    call = NULL
  )
}

#' @keywords internal
#' @noRd
.validate_population_margins <- function(population_margins, method, data) {
  if (is.null(population_margins)) {
    stop(
      "method='", method, "' requires population_margins. See ?fssm for format.",
      call. = FALSE
    )
  }
  if (!is.list(population_margins) ||
      is.null(population_margins$sample) ||
      is.null(population_margins$population)) {
    stop(
      "`population_margins` must be a list with `sample` and `population` components.",
      call. = FALSE
    )
  }

  sample_margins <- population_margins$sample
  if (inherits(sample_margins, "formula")) sample_margins <- list(sample_margins)
  if (!is.list(sample_margins) ||
      !all(vapply(sample_margins, inherits, logical(1), what = "formula"))) {
    stop("`population_margins$sample` must be a formula or list of formulas.",
         call. = FALSE)
  }

  population <- population_margins$population
  if (is.data.frame(population)) population <- list(population)
  if (!is.list(population) || length(population) != length(sample_margins)) {
    stop(
      "`population_margins$population` must provide one data frame per sample margin.",
      call. = FALSE
    )
  }

  population <- Map(function(pop, fml) {
    vars <- all.vars(fml)
    missing_vars <- setdiff(vars, names(data))
    if (length(missing_vars) > 0L) {
      stop(
        "`population_margins` variables not found in `data`: ",
        paste(missing_vars, collapse = ", "),
        call. = FALSE
      )
    }
    .standardize_population_margin(pop, vars)
  }, population, sample_margins)

  list(
    sample = sample_margins,
    population = population,
    margin_names = vapply(sample_margins, function(fml) {
      paste(all.vars(fml), collapse = ":")
    }, character(1))
  )
}

#' @keywords internal
#' @noRd
.standardize_population_margin <- function(pop, vars) {
  if (!is.data.frame(pop)) {
    stop("Each population margin must be a data frame.", call. = FALSE)
  }
  missing_vars <- setdiff(vars, names(pop))
  if (length(missing_vars) > 0L) {
    stop(
      "Population margin data frame missing variable(s): ",
      paste(missing_vars, collapse = ", "),
      call. = FALSE
    )
  }

  count_candidates <- c("Freq", "freq", "N", "n", "count", "Count",
                        "population", "Population", "prop", "proportion",
                        "Proportion")
  count_col <- count_candidates[count_candidates %in% names(pop)][1L]
  if (is.na(count_col)) {
    numeric_cols <- names(pop)[vapply(pop, is.numeric, logical(1))]
    numeric_cols <- setdiff(numeric_cols, vars)
    count_col <- numeric_cols[1L]
  }
  if (is.na(count_col) || is.null(count_col)) {
    stop(
      "Population margin data frames must include a numeric count/proportion column such as `Freq`.",
      call. = FALSE
    )
  }

  out <- pop[, c(vars, count_col), drop = FALSE]
  names(out)[ncol(out)] <- "Freq"
  out$Freq <- as.numeric(out$Freq)
  if (any(!is.finite(out$Freq)) || any(out$Freq < 0)) {
    stop("Population margin frequencies/proportions must be finite and non-negative.",
         call. = FALSE)
  }
  out
}

#' @keywords internal
#' @noRd
.base_weights <- function(n, base_weights = NULL) {
  if (is.null(base_weights)) return(rep(1, n))
  if (!is.numeric(base_weights) || length(base_weights) != n ||
      any(!is.finite(base_weights)) || any(base_weights < 0) ||
      sum(base_weights) <= 0) {
    stop("`base_weights` must be a finite, non-negative numeric vector with positive sum.",
         call. = FALSE)
  }
  base_weights
}

#' @keywords internal
#' @noRd
.stratum_key <- function(df) {
  if (ncol(df) == 1L) return(as.character(df[[1L]]))
  apply(df, 1L, paste, collapse = " | ")
}

#' @keywords internal
#' @noRd
.margin_balance <- function(data, weights, spec) {
  rows <- list()
  for (i in seq_along(spec$sample)) {
    vars <- all.vars(spec$sample[[i]])
    pop <- spec$population[[i]]
    sample_key <- .stratum_key(data[, vars, drop = FALSE])
    pop_key <- .stratum_key(pop[, vars, drop = FALSE])
    sample_prop <- tapply(weights, sample_key, sum, na.rm = TRUE)
    sample_prop <- sample_prop / sum(sample_prop, na.rm = TRUE)
    pop_prop <- stats::setNames(pop$Freq / sum(pop$Freq, na.rm = TRUE), pop_key)
    keys <- union(names(sample_prop), names(pop_prop))
    rows[[length(rows) + 1L]] <- data.frame(
      margin = spec$margin_names[[i]],
      level = keys,
      weighted_prop = as.numeric(sample_prop[keys]),
      population_prop = as.numeric(pop_prop[keys]),
      diff = as.numeric(sample_prop[keys]) - as.numeric(pop_prop[keys]),
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' @keywords internal
#' @noRd
.survey_diagnostics <- function(weights,
                                base_weights,
                                method,
                                margin_names,
                                margin_balance) {
  diag <- .augment_common_diagnostics(weights, diag = list(
    method = method,
    margin_names = margin_names,
    n_margins = length(margin_names),
    design_effect = length(weights) / (1 / sum(weights^2)),
    base_weight_cv = stats::sd(base_weights) / mean(base_weights),
    margin_balance = margin_balance,
    max_margin_diff = max(abs(margin_balance$diff), na.rm = TRUE)
  ))
  diag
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
