# ==============================================================================
# FSSM Package - Weighting Functions
# ==============================================================================
# These functions compute case weights for causal inference adjustment.
# Weights are applied AFTER the cIPMA baseline (importance, performance, NCA)
# and only affect the fuzzy/crisp causal claims calculations.
#
# The unified entry point is compute_fssm_weights() (Phase 1 of the CE branch),
# which dispatches by `method`. Legacy entry points calculate_gps_weights() and
# calculate_binary_weights() are retained for backward compatibility and are
# called by the dispatcher under the hood.
#
# Methods available:
#   "none"     -> uniform weights (unweighted/associational analysis)
#   "gps"      -> Generalized Propensity Score (continuous treatment)
#   "binary"   -> Stabilized binary IPW via the in-house implementation
#                  (kept byte-identical for backward compatibility)
#
# Phase 2 (WeightIt-backed):
#   "ipw"      -> Basic IPW (WeightIt: method="glm", estimand="ATE")
#   "sipw"     -> Stabilised IPW (WeightIt: method="glm", estimand="ATE",
#                                  stabilize=TRUE)
#   "overlap"  -> Overlap weights (WeightIt: method="glm", estimand="ATO")
#   "matching" -> Matching weights (WeightIt: method="glm", estimand="ATT")
#   "ebal"     -> Entropy balancing (WeightIt: method="ebal", user-supplied
#                                     estimand: "ATE" or "ATT")
#   "cbps"     -> Covariate balancing propensity score (WeightIt: method="cbps")
#
# Phase 4 (survey):
#   "raking"   -> Population raking weights (POP estimand)
#   "poststrat" -> Post-stratification weights (POP estimand)
#
# Phase 5:
#   "aipw"      -> Propensity part for augmented IPW claims (ATE)
#
# Phase 7:
#   "kmm"       -> Kernel mean matching distribution weights (ATE)
# ==============================================================================


#' Compute case weights for FSSM causal adjustment
#'
#' Unified entry point that dispatches to the appropriate weighting method based
#' on `method`. Returns a single, well-defined list shape (the FSSM
#' weight-provider contract) regardless of which method was used. This is the
#' new public-facing API introduced in the CE branch; legacy callers should
#' migrate from passing `weighting = "gps"` / `"binary"` to [fssm()].
#'
#' @param X_star Numeric vector of latent scores for the focal construct
#'   (0-100 scale, the same scale used by `lv_df`).
#' @param mu_S Numeric vector of fuzzy sufficiency membership values for the
#'   focal construct (0-1). Required for `method = "gps"`.
#' @param T_X Numeric. Bottleneck threshold for the focal construct (the value
#'   at which the binary treatment indicator turns on). Required for binary
#'   methods (`"binary"`, `"ipw"`, and all Phase 2+ methods).
#' @param data Data frame holding the confounder variables.
#' @param confounders Character vector of confounder column names in `data`.
#'   If `NULL` or empty, uniform weights are returned regardless of `method`.
#' @param method Character. One of:
#'   \itemize{
#'     \item `"none"` — uniform weights (associational).
#'     \item `"gps"` — Generalized Propensity Score (continuous treatment).
#'     \item `"binary"` — Stabilized binary IPW (legacy in-house implementation).
#'     \item `"ipw"` — Basic IPW via WeightIt (ATE).
#'     \item `"sipw"` — Stabilised IPW via WeightIt (ATE).
#'     \item `"overlap"` — Overlap weights via WeightIt (ATO).
#'     \item `"matching"` — Matching weights via WeightIt (ATT).
#'     \item `"ebal"` — Entropy balancing via WeightIt (ATE or ATT, see `estimand`).
#'     \item `"cbps"` — Covariate balancing propensity score via WeightIt (ATE).
#'     \item `"raking"` — Survey raking to known population margins (POP).
#'     \item `"poststrat"` — Post-stratification to known population strata (POP).
#'     \item `"aipw"` — Augmented IPW, used with outcome models in [fssm()] (ATE).
#'     \item `"kmm"` — Kernel mean matching distribution weights (ATE).
#'   }
#' @param estimand Optional character. Only consulted for `method = "ebal"`,
#'   where it must be `"ATE"` (default) or `"ATT"`. Ignored otherwise.
#' @param trim Numeric vector of length 2 (lower, upper quantiles) used to
#'   winsorise the raw weights. Default `c(0.01, 0.99)`.
#' @param stabilize Logical. Reserved for finer control of WeightIt's
#'   stabilisation behaviour (currently inferred from `method`).
#' @param outcome_model Reserved for [fssm()] AIPW outcome models. Ignored by
#'   the weight dispatcher.
#' @param population_margins Population margin specification for `method =
#'   "raking"` or `"poststrat"`. Must be a list with `sample` formulas and
#'   matching `population` data frames.
#' @param base_weights Optional numeric vector of sampling/base weights. For
#'   WeightIt-backed methods these are passed as sampling weights; for survey
#'   methods they define the starting design weights.
#' @param kernel Character. Kernel for `method = "kmm"`. Currently only `"rbf"`
#'   is supported. Ignored by other methods.
#' @param bandwidth Character or numeric. RBF bandwidth for `method = "kmm"`.
#'   `"median"` uses the median pairwise distance heuristic. Ignored otherwise.
#' @param kmm_B Numeric. Upper bound on each KMM source weight. Ignored by
#'   non-KMM methods.
#' @param kmm_epsilon Numeric. Sum-constraint tolerance for KMM. Ignored by
#'   non-KMM methods.
#'
#' @return A list with the following components (the FSSM weight-provider
#'   contract):
#' \describe{
#'   \item{weights}{Numeric vector of length `nrow(data)` summing to 1.}
#'   \item{method}{Character. The method actually used (may differ from the
#'     requested method if a model failed and uniform weights were returned
#'     as a fall-back, in which case `method = "none"`).}
#'   \item{estimand}{Character. The estimand implied by the method, one of
#'     `"ATE"`, `"ATT"`, `"ATO"`, `"POP"`, or `NA`.}
#'   \item{propensity}{Numeric vector or `NULL`. Per-case propensity scores
#'     when the method estimates them (binary methods); `NULL` for `"gps"`,
#'     `"none"`.}
#'   \item{diagnostics}{List with `ess`, `ess_ratio`, `weight_cv`,
#'     `max_to_mean`, plus method-specific diagnostics (e.g. propensity model
#'     R-squared for GPS, AUC for binary).}
#'   \item{call}{The matched call to `compute_fssm_weights()`.}
#' }
#'
#' @details
#' Edge cases handled:
#' \itemize{
#'   \item `confounders = NULL` or `length(confounders) == 0` -> uniform.
#'   \item Confounders not present in `data` -> error.
#'   \item Underlying model fails (e.g. singular design, all-treated) -> the
#'     legacy helpers emit a `warning()` and return uniform weights.
#' }
#'
#' @examples
#' \dontrun{
#' n <- 100
#' set.seed(1)
#' dat <- data.frame(
#'   Z1 = rnorm(n),
#'   Z2 = sample(0:1, n, replace = TRUE)
#' )
#' X  <- 50 + 20 * dat$Z1 + 10 * dat$Z2 + rnorm(n, sd = 5)
#'
#' w <- compute_fssm_weights(
#'   X_star      = X,
#'   mu_S        = pmax(0, pmin(1, (X - 50) / 50)),
#'   T_X         = 50,
#'   data        = dat,
#'   confounders = c("Z1", "Z2"),
#'   method      = "gps"
#' )
#' w$estimand              # "ATE"
#' w$diagnostics$ess_ratio # Effective sample size as a fraction of n
#' }
#'
#' @export
compute_fssm_weights <- function(X_star,
                                 mu_S = NULL,
                                 T_X = NULL,
                                 data,
                                 confounders = NULL,
                                 method = c("none", "gps", "binary", "ipw",
                                            "sipw", "overlap", "matching",
                                            "ebal", "cbps", "aipw",
                                            "raking", "poststrat", "kmm"),
                                 estimand = NULL,
                                 trim = c(0.01, 0.99),
                                 stabilize = FALSE,
                                 outcome_model = NULL,
                                 population_margins = NULL,
                                 base_weights = NULL,
                                 kernel = "rbf",
                                 bandwidth = "median",
                                 kmm_B = 1000,
                                 kmm_epsilon = 0.01) {

  cl <- match.call()
  method <- match.arg(method)

  n <- length(X_star)
  if (n == 0L) {
    stop("compute_fssm_weights(): `X_star` has length zero.", call. = FALSE)
  }
  if (!is.data.frame(data)) {
    stop("compute_fssm_weights(): `data` must be a data frame.", call. = FALSE)
  }
  if (nrow(data) != n) {
    stop("compute_fssm_weights(): nrow(data) != length(X_star).", call. = FALSE)
  }
  if (!is.null(base_weights)) {
    if (!is.numeric(base_weights) || length(base_weights) != n) {
      stop("compute_fssm_weights(): `base_weights` must be a numeric vector with length `length(X_star)`.",
           call. = FALSE)
    }
    if (any(!is.finite(base_weights)) || any(base_weights < 0)) {
      stop("compute_fssm_weights(): `base_weights` must be finite and non-negative.",
           call. = FALSE)
    }
  }

  # ----------------------------------------------------------------------------
  # NULL / empty confounders -> uniform short-circuit
  # ----------------------------------------------------------------------------
  methods_without_confounder_short_circuit <- c("raking", "poststrat", "aipw")
  if (!method %in% methods_without_confounder_short_circuit &&
      (is.null(confounders) || length(confounders) == 0L)) {
    res <- .weights_uniform(n,
      note = "No confounders supplied; uniform weights returned.")
    res$call <- cl
    return(res)
  }

  confounders <- if (is.null(confounders)) character(0) else confounders
  missing_cols <- setdiff(confounders, names(data))
  if (length(missing_cols) > 0L) {
    stop(
      "compute_fssm_weights(): confounders not found in `data`: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  confounder_df <- if (length(confounders) > 0L) {
    data[, confounders, drop = FALSE]
  } else {
    data.frame(row.names = seq_len(n))
  }

  # ----------------------------------------------------------------------------
  # Phase 1 dispatch
  # ----------------------------------------------------------------------------
  res <- switch(method,
    "none" = .weights_uniform(n,
      note = "method = 'none'; uniform weights returned."),

    "gps" = {
      if (is.null(mu_S)) {
        stop("compute_fssm_weights(): method = 'gps' requires `mu_S`.",
             call. = FALSE)
      }
      .weights_gps(
        mu_S            = mu_S,
        confounder_df   = confounder_df,
        trim_quantiles  = trim
      )
    },

    "binary" = .phase1_require_T_X(T_X, "binary", function() {
      .weights_binary_ipw(
        X_star          = X_star,
        T_X             = T_X,
        confounder_df   = confounder_df,
        trim_quantiles  = trim,
        method_label    = "binary"
      )
    }),

    # ------------------------------------------------------------------------
    # Phase 2: WeightIt-backed methods.
    # `binary` (above) stays on the legacy in-house implementation so the
    # pre-CE `weighting = "binary"` numeric output is preserved byte-for-byte.
    # `ipw`, `sipw`, `overlap`, `matching`, `ebal`, and `cbps` all route
    # through .weights_weightit().
    # ------------------------------------------------------------------------
    "ipw"      = ,
    "sipw"     = ,
    "overlap"  = ,
    "matching" = ,
    "ebal"     = ,
    "cbps"     = .phase1_require_T_X(T_X, method, function() {
      .weights_weightit(
        X_star          = X_star,
        T_X             = T_X,
        confounder_df   = confounder_df,
        method          = method,
        estimand        = estimand,
        trim_quantiles  = trim,
        base_weights    = base_weights
      )
    }),

    "kmm" = .phase1_require_T_X(T_X, "kmm", function() {
      .weights_kmm(
        X_star          = X_star,
        T_X             = T_X,
        confounder_df   = confounder_df,
        kernel          = kernel,
        bandwidth       = bandwidth,
        kmm_B           = kmm_B,
        kmm_epsilon     = kmm_epsilon,
        trim_quantiles  = trim
      )
    }),

    "raking" = .weights_raking(
      data               = data,
      population_margins = population_margins,
      base_weights       = base_weights,
      trim_quantiles     = trim
    ),

    "poststrat" = .weights_poststrat(
      data               = data,
      population_margins = population_margins,
      base_weights       = base_weights,
      trim_quantiles     = trim
    ),

    "aipw" = .phase1_require_T_X(T_X, "aipw", function() {
      .weights_aipw_propensity(
        X_star          = X_star,
        T_X             = T_X,
        confounder_df   = confounder_df,
        trim_quantiles  = trim,
        base_weights    = base_weights
      )
    })
  )

  res$call <- cl
  res
}


#' Internal: require T_X for binary methods
#' @keywords internal
#' @noRd
.phase1_require_T_X <- function(T_X, method, fn) {
  if (is.null(T_X) || !is.finite(T_X)) {
    stop(
      "compute_fssm_weights(): method = '", method,
      "' requires a finite `T_X` (the bottleneck threshold).",
      call. = FALSE
    )
  }
  fn()
}


#' Calculate GPS Weights for Continuous Treatment
#'
#' @description Estimates Generalized Propensity Score (GPS) weights for continuous
#' fuzzy sufficiency membership. Uses a linear model to estimate the conditional
#' density of the treatment given confounders, then computes stabilized weights.
#'
#' @param mu_S Numeric vector. Fuzzy sufficiency membership values (0-1 scale).
#' @param confounders Data frame. Confounder variables to adjust for.
#' @param trim_quantiles Numeric vector of length 2. Quantiles for weight trimming.
#'   Default c(0.01, 0.99) trims at 1st and 99th percentiles.
#' @param min_complete Integer. Minimum complete cases required. Default 10.
#'
#' @return A list containing:
#'   \item{weights}{Numeric vector of normalized weights (sum to 1)}
#'   \item{diagnostics}{List with ESS, ESS ratio, model info, and balance stats}
#'
#' @details
#' The GPS weighting procedure:
#' 1. Fit linear model: mu_S ~ confounders
#' 2. Compute conditional density: f(mu_S | Z) using residual SD
#' 3. Compute marginal density: f(mu_S) using overall mean/SD
#' 4. Calculate stabilized weight: w = f(mu_S) / f(mu_S | Z)
#' 5. Trim extreme weights and normalize
#'
#' Stabilized weights reduce variance compared to unstabilized weights.
#'
#' @references
#' Hirano, K., & Imbens, G. W. (2004). The propensity score with continuous treatments.
#' Applied Bayesian Modeling and Causal Inference from Incomplete-Data Perspectives.
#'
#' @importFrom stats lm predict sd dnorm quantile residuals coef cor
#' @export
calculate_gps_weights <- function(mu_S,
                                  confounders,
                                  trim_quantiles = c(0.01, 0.99),
                                  min_complete = 10) {


  n <- length(mu_S)


  # ============================================================================
  # Input Validation
  # ============================================================================

  # Check for empty/invalid confounders

  if (is.null(confounders) || ncol(confounders) == 0 || nrow(confounders) != n) {
    return(list(
      weights = rep(1/n, n),
      diagnostics = list(
        method = "uniform",
        note = "No valid confounders provided",
        ess = n,
        ess_ratio = 1.0
      )
    ))
  }

  # Check mu_S validity
  if (any(is.na(mu_S)) || any(mu_S < 0) || any(mu_S > 1)) {
    warning("mu_S contains NA or out-of-range values. These cases will receive mean weight.")
  }

  # ============================================================================
  # Prepare Data & Handle Missingness
  # ============================================================================

  gps_data <- data.frame(mu_S = mu_S, confounders, check.names = FALSE)
  complete_idx <- complete.cases(gps_data)
  n_complete <- sum(complete_idx)
  gps_data_complete <- gps_data[complete_idx, , drop = FALSE]

  if (n_complete < min_complete) {
    warning(paste0(
      "Only ", n_complete, " complete cases (minimum ", min_complete, " required). ",
      "Returning uniform weights."
    ))
    return(list(
      weights = rep(1/n, n),
      diagnostics = list(
        method = "uniform",
        note = paste("Insufficient complete cases:", n_complete),
        ess = n,
        ess_ratio = 1.0
      )
    ))
  }

  # ============================================================================
  # Fit GPS Model (Linear Regression)
  # ============================================================================

  confounder_names <- names(confounders)
  formula_str <- paste("mu_S ~", paste(confounder_names, collapse = " + "))

  gps_model <- tryCatch({
    stats::lm(stats::as.formula(formula_str), data = gps_data_complete)
  }, error = function(e) {
    warning(paste("GPS model fitting failed:", e$message))
    NULL
  })

  if (is.null(gps_model)) {
    return(list(
      weights = rep(1/n, n),
      diagnostics = list(
        method = "uniform",
        note = "GPS model fitting failed",
        ess = n,
        ess_ratio = 1.0
      )
    ))
  }

  # ============================================================================
  # Calculate Densities
  # ============================================================================

  # Conditional density: f(mu_S | Z)
  mu_hat <- stats::predict(gps_model)
  sigma_hat <- stats::sd(stats::residuals(gps_model))

  # Protect against zero/tiny sigma
  if (is.na(sigma_hat) || sigma_hat < 1e-10) {
    sigma_hat <- stats::sd(gps_data_complete$mu_S) / 2
    if (sigma_hat < 1e-10) sigma_hat <- 0.1
  }

  conditional_density <- pmax(
    stats::dnorm(gps_data_complete$mu_S, mean = mu_hat, sd = sigma_hat),
    1e-10
  )

  # Marginal density: f(mu_S) - stabilizer
  marginal_mean <- mean(gps_data_complete$mu_S, na.rm = TRUE)
  marginal_sd <- stats::sd(gps_data_complete$mu_S, na.rm = TRUE)

  if (is.na(marginal_sd) || marginal_sd < 1e-10) {
    marginal_sd <- 0.1
  }

  marginal_density <- pmax(
    stats::dnorm(gps_data_complete$mu_S, mean = marginal_mean, sd = marginal_sd),
    1e-10
  )

  # ============================================================================
  # Calculate Stabilized Weights
  # ============================================================================

  raw_weights <- marginal_density / conditional_density

  # Trim extreme weights
  w_quantiles <- stats::quantile(raw_weights, trim_quantiles, na.rm = TRUE)
  trimmed_weights <- pmax(pmin(raw_weights, w_quantiles[2]), w_quantiles[1])

  # Normalize (sum to 1 for complete cases)
  normalized_weights <- trimmed_weights / sum(trimmed_weights)

  # ============================================================================
  # Reconstruct Full Weight Vector
  # ============================================================================

  full_weights <- rep(NA_real_, n)
  full_weights[complete_idx] <- normalized_weights

  # Impute missing cases with mean weight (neutral contribution)
  if (any(is.na(full_weights))) {
    mean_weight <- mean(normalized_weights, na.rm = TRUE)
    full_weights[is.na(full_weights)] <- mean_weight
  }

  # Final renormalization
  full_weights <- full_weights / sum(full_weights)

  # ============================================================================
  # Diagnostics
  # ============================================================================

  # Effective Sample Size
  ess <- (sum(full_weights)^2) / sum(full_weights^2)
  ess_ratio <- ess / n

  # Model R-squared (how much variation in mu_S explained by confounders)
  r_squared <- tryCatch({
    summary(gps_model)$r.squared
  }, error = function(e) NA_real_)

  # Weight statistics
  weight_stats <- list(
    min = min(full_weights),
    max = max(full_weights),
    cv = stats::sd(full_weights) / mean(full_weights)
  )

  diagnostics <- list(
    method = "gps",
    n_complete = n_complete,
    n_missing = n - n_complete,
    ess = ess,
    ess_ratio = ess_ratio,
    sigma_hat = sigma_hat,
    r_squared = r_squared,
    trim_quantiles = trim_quantiles,
    weight_stats = weight_stats
  )

  list(weights = full_weights, diagnostics = diagnostics)
}


#' Calculate Binary IPW Weights
#'
#' @description Estimates Inverse Probability of Treatment Weights (IPTW) for
#' binary treatment indicator. Uses logistic regression to estimate propensity
#' scores, then computes stabilized weights.
#'
#' @param X_star Numeric vector. Latent scores (0-100 scale).
#' @param T_X Numeric. Threshold for dichotomization (bottleneck level).
#' @param confounders Data frame. Confounder variables to adjust for.
#' @param trim_quantiles Numeric vector of length 2. Quantiles for weight trimming.
#'   Default c(0.01, 0.99).
#' @param ps_bounds Numeric vector of length 2. Bounds for propensity scores to
#'   avoid extreme weights. Default c(0.01, 0.99).
#' @param min_complete Integer. Minimum complete cases required. Default 10.
#'
#' @return A list containing:
#'   \item{weights}{Numeric vector of normalized weights (sum to 1)}
#'   \item{diagnostics}{List with ESS, ESS ratio, model info, and balance stats}
#'
#' @details
#' The binary IPW procedure:
#' 1. Dichotomize treatment: T = 1 if X >= T_X, else 0
#' 2. Fit logistic model: P(T=1 | Z) using the inverse-logit of Z * beta
#' 3. Calculate propensity score: e(Z) = predicted probability
#' 4. Calculate stabilized weight:
#'    - Treated (T=1): w = P(T=1) / e(Z)
#'    - Control (T=0): w = P(T=0) / (1 - e(Z))
#' 5. Trim extreme weights and normalize
#'
#' @references
#' Austin, P. C. (2011). An introduction to propensity score methods for reducing
#' the effects of confounding in observational studies.
#'
#' @importFrom stats glm binomial predict quantile
#' @export
calculate_binary_weights <- function(X_star,
                                     T_X,
                                     confounders,
                                     trim_quantiles = c(0.01, 0.99),
                                     ps_bounds = c(0.01, 0.99),
                                     min_complete = 10) {

  n <- length(X_star)

  # ============================================================================
  # Create Binary Treatment Indicator
  # ============================================================================

  T_binary <- as.integer(X_star >= T_X)

  # Check for separation issues
  n_treated <- sum(T_binary, na.rm = TRUE)
  n_control <- sum(!T_binary, na.rm = TRUE)

  if (n_treated < 5 || n_control < 5) {
    warning(paste0(
      "Extreme imbalance: ", n_treated, " treated, ", n_control, " control. ",
      "Binary IPW may be unstable. Consider GPS weighting instead."
    ))
  }

  # ============================================================================
  # Input Validation
  # ============================================================================

  if (is.null(confounders) || ncol(confounders) == 0 || nrow(confounders) != n) {
    return(list(
      weights = rep(1/n, n),
      diagnostics = list(
        method = "uniform",
        note = "No valid confounders provided",
        n_treated = n_treated,
        n_control = n_control,
        ess = n,
        ess_ratio = 1.0
      )
    ))
  }

  # ============================================================================
  # Prepare Data & Handle Missingness
  # ============================================================================

  ipw_data <- data.frame(T_bin = T_binary, confounders, check.names = FALSE)
  complete_idx <- complete.cases(ipw_data)
  n_complete <- sum(complete_idx)
  ipw_data_complete <- ipw_data[complete_idx, , drop = FALSE]

  if (n_complete < min_complete) {
    warning(paste0(
      "Only ", n_complete, " complete cases. Returning uniform weights."
    ))
    return(list(
      weights = rep(1/n, n),
      diagnostics = list(
        method = "uniform",
        note = paste("Insufficient complete cases:", n_complete),
        ess = n,
        ess_ratio = 1.0
      )
    ))
  }

  # ============================================================================
  # Fit Propensity Score Model (Logistic Regression)
  # ============================================================================

  confounder_names <- names(confounders)
  formula_str <- paste("T_bin ~", paste(confounder_names, collapse = " + "))

  ps_model <- tryCatch({
    stats::glm(
      stats::as.formula(formula_str),
      data = ipw_data_complete,
      family = stats::binomial(link = "logit")
    )
  }, error = function(e) {
    warning(paste("Propensity score model failed:", e$message))
    NULL
  })

  if (is.null(ps_model)) {
    return(list(
      weights = rep(1/n, n),
      diagnostics = list(
        method = "uniform",
        note = "Propensity score model failed",
        ess = n,
        ess_ratio = 1.0
      )
    ))
  }

  # Check convergence
  if (!ps_model$converged) {
    warning("Propensity score model did not converge. Results may be unreliable.")
  }

  # ============================================================================
  # Calculate Propensity Scores
  # ============================================================================

  propensity_scores <- stats::predict(ps_model, type = "response")

  # Bound propensity scores to avoid extreme weights
  propensity_scores <- pmax(pmin(propensity_scores, ps_bounds[2]), ps_bounds[1])

  # ============================================================================
  # Calculate Stabilized Weights
  # ============================================================================

  # Marginal probability of treatment (stabilizer)
  p_treated <- mean(ipw_data_complete$T_bin, na.rm = TRUE)
  p_control <- 1 - p_treated

  # Stabilized weights
  raw_weights <- ifelse(
    ipw_data_complete$T_bin == 1,
    p_treated / propensity_scores,
    p_control / (1 - propensity_scores)
  )

  # Trim extreme weights
  w_quantiles <- stats::quantile(raw_weights, trim_quantiles, na.rm = TRUE)
  trimmed_weights <- pmax(pmin(raw_weights, w_quantiles[2]), w_quantiles[1])

  # Normalize
  normalized_weights <- trimmed_weights / sum(trimmed_weights)

  # ============================================================================
  # Reconstruct Full Weight Vector
  # ============================================================================

  full_weights <- rep(NA_real_, n)
  full_weights[complete_idx] <- normalized_weights
  full_propensity <- rep(NA_real_, n)
  full_propensity[complete_idx] <- propensity_scores

  # Impute missing with mean weight
  if (any(is.na(full_weights))) {
    mean_weight <- mean(normalized_weights, na.rm = TRUE)
    full_weights[is.na(full_weights)] <- mean_weight
  }
  if (any(is.na(full_propensity))) {
    full_propensity[is.na(full_propensity)] <- p_treated
  }

  # Final renormalization
  full_weights <- full_weights / sum(full_weights)

  # ============================================================================
  # Diagnostics
  # ============================================================================

  # Effective Sample Size
  ess <- (sum(full_weights)^2) / sum(full_weights^2)
  ess_ratio <- ess / n

  # Model AUC (if possible)
  auc <- tryCatch({
    # Simple AUC calculation without extra packages
    pred <- propensity_scores
    actual <- ipw_data_complete$T_bin
    n1 <- sum(actual == 1)
    n0 <- sum(actual == 0)
    if (n1 > 0 && n0 > 0) {
      sum(outer(pred[actual == 1], pred[actual == 0], ">")) / (n1 * n0)
    } else {
      NA_real_
    }
  }, error = function(e) NA_real_)

  # Weight statistics
  weight_stats <- list(
    min = min(full_weights),
    max = max(full_weights),
    cv = stats::sd(full_weights) / mean(full_weights)
  )

  diagnostics <- list(
    method = "binary_ipw",
    n_complete = n_complete,
    n_missing = n - n_complete,
    n_treated = sum(ipw_data_complete$T_bin == 1),
    n_control = sum(ipw_data_complete$T_bin == 0),
    p_treated = p_treated,
    ess = ess,
    ess_ratio = ess_ratio,
    model_converged = ps_model$converged,
    auc = auc,
    propensity_scores = full_propensity,
    ps_bounds = ps_bounds,
    trim_quantiles = trim_quantiles,
    weight_stats = weight_stats
  )

  list(weights = full_weights, diagnostics = diagnostics)
}


#' Create Uniform Weights (No Adjustment)
#'
#' @description Returns uniform weights when no confounder adjustment is needed.
#' Useful as explicit "no weighting" option.
#'
#' @param n Integer. Number of observations.
#'
#' @return A list with uniform weights and diagnostics.
#' @export
calculate_uniform_weights <- function(n) {

  list(
    weights = rep(1/n, n),
    diagnostics = list(
      method = "uniform",
      note = "No confounder adjustment applied",
      ess = n,
      ess_ratio = 1.0
    )
  )
}


#' Summarize Weight Diagnostics
#'
#' @description Prints a summary of weighting diagnostics for all predictors.
#'
#' @param weight_diagnostics List of diagnostics from fssm object.
#' @param predictors Character vector of predictor names.
#'
#' @return Invisibly returns a summary data frame.
#' @export
summarize_weights <- function(weight_diagnostics, predictors) {

  summary_df <- data.frame(
    Construct = predictors,
    Method = NA_character_,
    ESS = NA_real_,
    ESS_Ratio = NA_real_,
    Note = NA_character_,
    stringsAsFactors = FALSE
  )

  for (i in seq_along(predictors)) {
    pred <- predictors[i]
    diag <- weight_diagnostics[[pred]]

    if (!is.null(diag)) {
      summary_df$Method[i] <- diag$method %||% "unknown"
      summary_df$ESS[i] <- diag$ess %||% NA_real_
      summary_df$ESS_Ratio[i] <- diag$ess_ratio %||% NA_real_
      summary_df$Note[i] <- diag$note %||% ""
    }
  }

  cat("\n=== Weighting Diagnostics ===\n\n")
  print(summary_df, row.names = FALSE)

  cat("\nInterpretation:\n")
  cat("- ESS Ratio > 0.8: Good (minimal information loss)\
")
  cat("- ESS Ratio 0.5-0.8: Acceptable (moderate adjustment)\n")
  cat("- ESS Ratio < 0.5: Caution (substantial information loss)\n\n")

  invisible(summary_df)
}


# Null coalescing operator (if not already defined)
`%||%` <- function(a, b) if (is.null(a)) b else a
