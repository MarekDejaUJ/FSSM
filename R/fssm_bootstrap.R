# ==============================================================================
# FSSM Package - Bootstrap Inference (CE branch, Phase 3)
# ==============================================================================
# bootstrap_fssm() wraps a completed fssm() result in a non-parametric
# respondent-level bootstrap. Each replicate re-runs the full pipeline:
# resample rows -> rebuild membership functions -> re-estimate weights
# (propensity / balance / etc.) -> recompute all four claims (alpha, epsilon,
# delta, beta). This guarantees CIs that correctly absorb the uncertainty in
# weight estimation, which is the most common bootstrap-IPW mistake to skip.
# ==============================================================================


#' Bootstrap confidence intervals for the four FSSM claims
#'
#' Non-parametric bootstrap that resamples respondents with replacement and
#' re-estimates the full FSSM pipeline (membership, weights, claims) within
#' each replicate. Returns BCa (default) or percentile intervals plus the
#' joint bootstrap distribution required to assess claim correlations and to
#' feed downstream simulation studies.
#'
#' @param fssm_result An object of class `fssm` produced by [fssm()].
#' @param R Integer. Number of bootstrap replicates. Default 2000.
#' @param ci_type Character. Either `"bca"` (bias-corrected and accelerated,
#'   the default) or `"perc"` (plain percentile).
#' @param ci_level Numeric in (0, 1). Nominal coverage level. Default 0.95.
#' @param seed Optional integer. Sets the RNG seed for reproducibility. When
#'   `parallel = TRUE`, an L'Ecuyer-CMRG stream is launched from this seed.
#' @param parallel Logical. If `TRUE`, dispatch replicates via
#'   [parallel::parLapply()]. Default `FALSE` (sequential, fully reproducible).
#' @param ncores Integer. Number of worker processes when `parallel = TRUE`.
#'   Defaults to `parallel::detectCores() - 1`.
#'
#' @return An object of class `fssm_boot`. See `bootstrap_fssm` Details.
#' @details
#' The returned list has components:
#' \describe{
#'   \item{`claims`}{Data frame of point estimates (predictor x claim).}
#'   \item{`boot_claims`}{Array of dimension `R x 4 x n_predictors` with the
#'     replicate-level fuzzy claims. The simulation interface.}
#'   \item{`ci`}{Data frame: `predictor`, `claim`, `lower`, `upper`,
#'     `ci_type`, `ci_level`.}
#'   \item{`claim_correlations`}{Named list (one per predictor) of 4x4
#'     correlation matrices computed from the bootstrap.}
#'   \item{`diagnostics`}{`R`, `ci_type`, `ci_level`, `n_failures`,
#'     `failure_rate`, `boot_se` (per-claim SD across replicates), `seed`.}
#'   \item{`method`}{Weighting method used by the underlying fssm result.}
#'   \item{`estimand`}{Estimand label from the underlying fssm result.}
#'   \item{`call`}{The matched call.}
#' }
#'
#' Each bootstrap replicate re-runs the full pipeline, including propensity /
#' balance model re-estimation. Replicates that fail (singular model,
#' all-treated resample) are counted in `diagnostics$n_failures` and excluded.
#'
#' @examples
#' \dontrun{
#' fit <- fssm(input, target_construct = "Y",
#'             method = "ebal", confounders = c("Z1", "Z2"))
#' boot <- bootstrap_fssm(fit, R = 500, ci_type = "bca", seed = 1L)
#' boot$ci
#' boot$boot_claims   # R x 4 x p, the simulation interface
#' }
#'
#' @seealso [fssm()]
#' @export
bootstrap_fssm <- function(fssm_result,
                           R = 2000,
                           ci_type = c("bca", "perc"),
                           ci_level = 0.95,
                           seed = NULL,
                           parallel = FALSE,
                           ncores = NULL) {
  cl <- match.call()
  if (!inherits(fssm_result, "fssm")) {
    stop("bootstrap_fssm(): `fssm_result` must be an object of class 'fssm'.",
         call. = FALSE)
  }
  ci_type <- match.arg(ci_type)
  if (!is.numeric(R) || length(R) != 1L || R < 2L) {
    stop("bootstrap_fssm(): `R` must be a positive integer >= 2.",
         call. = FALSE)
  }
  R <- as.integer(R)
  if (!is.numeric(ci_level) || ci_level <= 0 || ci_level >= 1) {
    stop("bootstrap_fssm(): `ci_level` must be in (0, 1).", call. = FALSE)
  }

  spec <- .boot_spec_from_fssm(fssm_result)
  predictors <- spec$predictors
  n_pred <- length(predictors)
  claim_names <- c("alpha", "epsilon", "delta", "beta")

  # ----------------------------------------------------------------------------
  # Point estimates (already in fssm_result; we re-shape into a tidy frame).
  # ----------------------------------------------------------------------------
  claims_point <- .extract_point_claims(fssm_result, predictors)

  # ----------------------------------------------------------------------------
  # Dispatch the replicates.
  # ----------------------------------------------------------------------------
  if (isTRUE(parallel)) {
    boot_list <- .run_boot_parallel(spec, R = R, seed = seed, ncores = ncores)
  } else {
    if (!is.null(seed)) set.seed(seed)
    boot_list <- lapply(seq_len(R), function(b) .single_boot_rep(spec))
  }

  # ----------------------------------------------------------------------------
  # Stack replicate results into the R x 4 x n_pred array. Failed replicates
  # contribute NA rows that we drop when computing summaries.
  # ----------------------------------------------------------------------------
  boot_arr <- array(NA_real_, dim = c(R, 4L, n_pred),
                    dimnames = list(NULL, claim_names, predictors))
  failed <- logical(R)
  for (b in seq_len(R)) {
    res <- boot_list[[b]]
    if (is.null(res) || isTRUE(res$failed)) {
      failed[b] <- TRUE
      next
    }
    for (p in seq_len(n_pred)) {
      pred <- predictors[p]
      cl_b <- res$claims[[pred]]
      if (is.null(cl_b)) {
        failed[b] <- TRUE
        next
      }
      boot_arr[b, , p] <- c(cl_b$alpha, cl_b$epsilon, cl_b$delta, cl_b$beta)
    }
  }
  n_failures <- sum(failed)
  failure_rate <- n_failures / R
  if (failure_rate > 0.05) {
    warning(
      "bootstrap_fssm(): ", n_failures, " of ", R,
      " replicates failed (", round(100 * failure_rate, 1),
      "%). Inspect $diagnostics and consider an alternative method.",
      call. = FALSE
    )
  }

  # ----------------------------------------------------------------------------
  # CI computation (BCa or percentile). BCa needs jackknife influence values
  # from the original sample.
  # ----------------------------------------------------------------------------
  if (identical(ci_type, "bca")) {
    jack <- .jackknife_claims(spec, predictors)
  } else {
    jack <- NULL
  }

  alpha_lvl <- 1 - ci_level
  ci_df <- .build_ci_df(
    boot_arr     = boot_arr,
    claims_point = claims_point,
    predictors   = predictors,
    claim_names  = claim_names,
    ci_type      = ci_type,
    ci_level     = ci_level,
    alpha_lvl    = alpha_lvl,
    jack         = jack
  )

  # ----------------------------------------------------------------------------
  # Joint claim correlations per predictor.
  # ----------------------------------------------------------------------------
  claim_corrs <- vector("list", n_pred)
  names(claim_corrs) <- predictors
  for (p in seq_len(n_pred)) {
    sub <- boot_arr[, , p, drop = FALSE]
    dim(sub) <- dim(sub)[1:2]
    colnames(sub) <- claim_names
    sub <- sub[stats::complete.cases(sub), , drop = FALSE]
    if (nrow(sub) >= 2L) {
      mat <- suppressWarnings(stats::cor(sub))
    } else {
      mat <- matrix(NA_real_, 4L, 4L,
                    dimnames = list(claim_names, claim_names))
    }
    claim_corrs[[p]] <- mat
  }

  boot_se <- apply(boot_arr, c(2L, 3L), function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 2L) NA_real_ else stats::sd(v)
  })

  out <- list(
    claims             = claims_point,
    boot_claims        = boot_arr,
    ci                 = ci_df,
    claim_correlations = claim_corrs,
    diagnostics        = list(
      R            = R,
      ci_type      = ci_type,
      ci_level     = ci_level,
      n_failures   = n_failures,
      failure_rate = failure_rate,
      boot_se      = boot_se,
      seed         = seed
    ),
    method   = fssm_result$method %||% NA_character_,
    estimand = fssm_result$estimand %||% NA_character_,
    call     = cl
  )
  class(out) <- "fssm_boot"
  out
}


# ------------------------------------------------------------------------------
# Internal: derive a self-contained `spec` describing what a replicate must do.
# Holds latent scores, raw data, confounders, thresholds, method, etc.
# ------------------------------------------------------------------------------

#' @keywords internal
#' @noRd
.boot_spec_from_fssm <- function(x) {
  predictors <- x$predictors
  target <- x$target_construct
  lv <- x$data_rescaled
  if (is.null(lv) || nrow(lv) == 0L) {
    stop("bootstrap_fssm(): fssm_result has no rescaled data to resample.",
         call. = FALSE)
  }
  conf <- x$confounders %||% character(0)
  raw <- if (is.data.frame(x$raw_data)) x$raw_data else as.data.frame(x$raw_data)
  if (length(conf) > 0L) {
    miss <- setdiff(conf, names(raw))
    if (length(miss) > 0L) {
      stop("bootstrap_fssm(): confounders missing from raw_data: ",
           paste(miss, collapse = ", "), call. = FALSE)
    }
  }
  if (nrow(raw) != nrow(lv)) {
    raw <- raw[seq_len(nrow(lv)), , drop = FALSE]
  }
  list(
    predictors        = predictors,
    target            = target,
    lv                = as.data.frame(lv),
    raw               = raw,
    confounders       = conf,
    method            = x$method %||% "none",
    estimand          = x$estimand %||% NA_character_,
    population_margins = x$population_margins %||% NULL,
    base_weights      = x$base_weights %||% NULL,
    outcome_model     = x$outcome_model %||% NULL,
    kmm_args          = x$kmm_args %||% list(
      kernel = "rbf",
      bandwidth = "median",
      kmm_B = 1000,
      kmm_epsilon = 0.01
    ),
    bottleneck_levels = x$bottleneck_levels,
    target_level      = x$thresholds$target_level
  )
}


#' @keywords internal
#' @noRd
.extract_point_claims <- function(x, predictors) {
  rows <- lapply(predictors, function(p) {
    fz <- x$claims[[p]]$fuzzy
    data.frame(
      predictor = p,
      alpha     = fz$alpha   %||% NA_real_,
      epsilon   = fz$epsilon %||% NA_real_,
      delta     = fz$delta   %||% NA_real_,
      beta      = fz$beta    %||% NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}


# ------------------------------------------------------------------------------
# Single replicate: resample, recompute membership / weights / claims.
# Caught failures return list(failed = TRUE).
# ------------------------------------------------------------------------------

#' @keywords internal
#' @noRd
.single_boot_rep <- function(spec) {
  n <- nrow(spec$lv)
  idx <- sample.int(n, n, replace = TRUE)
  lv_b <- spec$lv[idx, , drop = FALSE]
  raw_b <- spec$raw[idx, , drop = FALSE]
  base_b <- if (!is.null(spec$base_weights)) spec$base_weights[idx] else NULL

  out <- list(failed = FALSE, claims = vector("list", length(spec$predictors)))
  names(out$claims) <- spec$predictors

  for (pred in spec$predictors) {
    T_X <- spec$bottleneck_levels[[pred]]
    if (is.null(T_X) || !is.finite(T_X)) T_X <- spec$target_level

    X_b <- lv_b[[pred]]
    Y_b <- lv_b[[spec$target]]

    mem <- tryCatch(
      calculate_membership(X_b, Y_b, T_X = T_X, T_Y = spec$target_level),
      error = function(e) NULL
    )
    if (is.null(mem)) {
      out$failed <- TRUE
      return(out)
    }

    use_method <- if (length(spec$confounders) == 0L &&
                      !spec$method %in% c("raking", "poststrat", "aipw")) "none" else spec$method

    w_res <- tryCatch(
      suppressWarnings(
        compute_fssm_weights(
          X_star      = X_b,
          mu_S        = mem$mu_S,
          T_X         = T_X,
          data        = raw_b,
          confounders = if (length(spec$confounders) > 0L) spec$confounders else NULL,
          method      = use_method,
          estimand    = spec$estimand,
          trim        = c(0.01, 0.99),
          population_margins = spec$population_margins,
          base_weights = base_b,
          kernel = spec$kmm_args$kernel,
          bandwidth = spec$kmm_args$bandwidth,
          kmm_B = spec$kmm_args$kmm_B,
          kmm_epsilon = spec$kmm_args$kmm_epsilon
        )
      ),
      error = function(e) NULL
    )
    if (is.null(w_res)) {
      out$failed <- TRUE
      return(out)
    }

    cl_b <- tryCatch({
      if (identical(spec$method, "aipw") && identical(w_res$method, "aipw")) {
        T_i <- as.integer(X_b >= T_X)
        om <- .fit_aipw_claim_models(
          membership = mem,
          T_i = T_i,
          data = raw_b,
          confounders = spec$confounders,
          outcome_model = .select_outcome_model(spec$outcome_model, pred),
          weights = base_b
        )
        calculate_aipw_claims(
          membership = mem,
          X_star = X_b,
          mu_Y = mem$mu_Y,
          T_i = T_i,
          propensity = w_res$propensity,
          outcome_models = om,
          Y_star = Y_b,
          T_X = T_X,
          T_Y = spec$target_level,
          weights = w_res$weights
        )
      } else {
        calculate_all_claims(
          membership = mem,
          X_star     = X_b,
          Y_star     = Y_b,
          T_X        = T_X,
          T_Y        = spec$target_level,
          weights    = w_res$weights
        )
      }
    }, error = function(e) NULL)
    if (is.null(cl_b)) {
      out$failed <- TRUE
      return(out)
    }
    out$claims[[pred]] <- cl_b$fuzzy
  }
  out
}


# ------------------------------------------------------------------------------
# Parallel dispatch (L'Ecuyer-CMRG when a seed is supplied).
# ------------------------------------------------------------------------------

#' @keywords internal
#' @noRd
.run_boot_parallel <- function(spec, R, seed = NULL, ncores = NULL) {
  if (!requireNamespace("parallel", quietly = TRUE)) {
    stop("bootstrap_fssm(parallel = TRUE) requires the 'parallel' package.",
         call. = FALSE)
  }
  if (is.null(ncores)) {
    ncores <- max(1L, parallel::detectCores(logical = TRUE) - 1L)
  }
  ncores <- min(as.integer(ncores), R)
  cl <- parallel::makeCluster(ncores)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  if (!is.null(seed)) {
    parallel::clusterSetRNGStream(cl, iseed = as.integer(seed))
  }

  parallel::clusterExport(
    cl, varlist = c("spec"), envir = environment()
  )
  parallel::clusterEvalQ(cl, {
    requireNamespace("fssm", quietly = TRUE)
    NULL
  })

  parallel::parLapply(cl, seq_len(R), function(b) {
    getFromNamespace(".single_boot_rep", "fssm")(spec)
  })
}


# ------------------------------------------------------------------------------
# Jackknife influence values for BCa acceleration. Leave-one-out on the
# *original* sample, recomputing the four fuzzy claims per predictor.
# ------------------------------------------------------------------------------

#' @keywords internal
#' @noRd
.jackknife_claims <- function(spec, predictors) {
  n <- nrow(spec$lv)
  claim_names <- c("alpha", "epsilon", "delta", "beta")
  jack <- array(NA_real_, dim = c(n, 4L, length(predictors)),
                dimnames = list(NULL, claim_names, predictors))

  for (i in seq_len(n)) {
    keep <- setdiff(seq_len(n), i)
    lv_i <- spec$lv[keep, , drop = FALSE]
    raw_i <- spec$raw[keep, , drop = FALSE]
    base_i <- if (!is.null(spec$base_weights)) spec$base_weights[keep] else NULL
    for (p in predictors) {
      T_X <- spec$bottleneck_levels[[p]]
      if (is.null(T_X) || !is.finite(T_X)) T_X <- spec$target_level
      X_i <- lv_i[[p]]
      Y_i <- lv_i[[spec$target]]
      mem <- tryCatch(
        calculate_membership(X_i, Y_i, T_X = T_X, T_Y = spec$target_level),
        error = function(e) NULL
      )
      if (is.null(mem)) next
      use_method <- if (length(spec$confounders) == 0L &&
                        !spec$method %in% c("raking", "poststrat", "aipw")) "none" else spec$method
      w_res <- tryCatch(
        suppressWarnings(
          compute_fssm_weights(
            X_star      = X_i,
            mu_S        = mem$mu_S,
            T_X         = T_X,
            data        = raw_i,
            confounders = if (length(spec$confounders) > 0L) spec$confounders else NULL,
            method      = use_method,
            estimand    = spec$estimand,
            trim        = c(0.01, 0.99),
            population_margins = spec$population_margins,
            base_weights = base_i,
            kernel = spec$kmm_args$kernel,
            bandwidth = spec$kmm_args$bandwidth,
            kmm_B = spec$kmm_args$kmm_B,
            kmm_epsilon = spec$kmm_args$kmm_epsilon
          )
        ),
        error = function(e) NULL
      )
      if (is.null(w_res)) next
      cl_i <- tryCatch({
        if (identical(spec$method, "aipw") && identical(w_res$method, "aipw")) {
          T_i <- as.integer(X_i >= T_X)
          om <- .fit_aipw_claim_models(
            membership = mem,
            T_i = T_i,
            data = raw_i,
            confounders = spec$confounders,
            outcome_model = .select_outcome_model(spec$outcome_model, p),
            weights = base_i
          )
          calculate_aipw_claims(
            membership = mem,
            X_star = X_i,
            mu_Y = mem$mu_Y,
            T_i = T_i,
            propensity = w_res$propensity,
            outcome_models = om,
            Y_star = Y_i,
            T_X = T_X,
            T_Y = spec$target_level,
            weights = w_res$weights
          )
        } else {
          calculate_all_claims(
            membership = mem,
            X_star     = X_i,
            Y_star     = Y_i,
            T_X        = T_X,
            T_Y        = spec$target_level,
            weights    = w_res$weights
          )
        }
      }, error = function(e) NULL)
      if (is.null(cl_i)) next
      jack[i, , p] <- c(cl_i$fuzzy$alpha, cl_i$fuzzy$epsilon,
                        cl_i$fuzzy$delta, cl_i$fuzzy$beta)
    }
  }
  jack
}


# ------------------------------------------------------------------------------
# BCa quantile transformation. `boot_theta` is a numeric vector; `theta_hat`
# the point estimate; `jack_theta` the leave-one-out vector for the same
# (predictor, claim).
# ------------------------------------------------------------------------------

#' @keywords internal
#' @noRd
.bca_ci <- function(boot_theta, theta_hat, jack_theta, alpha_lvl = 0.05) {
  boot_theta <- boot_theta[is.finite(boot_theta)]
  R <- length(boot_theta)
  if (R < 10L || !is.finite(theta_hat)) {
    return(.percentile_ci(boot_theta, alpha_lvl))
  }

  prop_lt <- mean(boot_theta < theta_hat)
  prop_lt <- min(max(prop_lt, 1 / (R + 1)), R / (R + 1))
  z0 <- stats::qnorm(prop_lt)
  if (!is.finite(z0)) return(.percentile_ci(boot_theta, alpha_lvl))

  jack_theta <- jack_theta[is.finite(jack_theta)]
  if (length(jack_theta) < 3L) return(.percentile_ci(boot_theta, alpha_lvl))
  jbar <- mean(jack_theta)
  num <- sum((jbar - jack_theta)^3)
  den <- 6 * (sum((jbar - jack_theta)^2))^(3 / 2)
  a <- if (is.finite(den) && den > 0) num / den else 0
  if (!is.finite(a)) a <- 0

  z_a <- stats::qnorm(c(alpha_lvl / 2, 1 - alpha_lvl / 2))
  adj <- z0 + (z0 + z_a) / (1 - a * (z0 + z_a))
  probs <- stats::pnorm(adj)
  probs <- pmin(pmax(probs, 1 / (R + 1)), R / (R + 1))
  unname(stats::quantile(boot_theta, probs, na.rm = TRUE, type = 7L))
}


#' @keywords internal
#' @noRd
.percentile_ci <- function(boot_theta, alpha_lvl = 0.05) {
  boot_theta <- boot_theta[is.finite(boot_theta)]
  if (length(boot_theta) < 2L) return(c(NA_real_, NA_real_))
  unname(stats::quantile(boot_theta,
                         probs = c(alpha_lvl / 2, 1 - alpha_lvl / 2),
                         na.rm = TRUE, type = 7L))
}


#' @keywords internal
#' @noRd
.build_ci_df <- function(boot_arr, claims_point, predictors, claim_names,
                         ci_type, ci_level, alpha_lvl, jack) {
  rows <- list()
  for (p in seq_along(predictors)) {
    pred <- predictors[p]
    pt_row <- claims_point[claims_point$predictor == pred, , drop = FALSE]
    for (cn in claim_names) {
      bvec <- boot_arr[, cn, p]
      bvec_clean <- bvec[is.finite(bvec)]
      theta_hat <- pt_row[[cn]]
      if (length(bvec_clean) < 2L) {
        lo <- NA_real_; up <- NA_real_; eff_type <- ci_type
      } else if (identical(ci_type, "bca")) {
        jv <- if (!is.null(jack)) jack[, cn, p] else numeric(0)
        ci_v <- tryCatch(.bca_ci(bvec_clean, theta_hat, jv, alpha_lvl),
                         error = function(e) .percentile_ci(bvec_clean, alpha_lvl))
        if (any(!is.finite(ci_v))) {
          ci_v <- .percentile_ci(bvec_clean, alpha_lvl)
          eff_type <- "perc"
        } else {
          eff_type <- "bca"
        }
        lo <- ci_v[1]; up <- ci_v[2]
      } else {
        ci_v <- .percentile_ci(bvec_clean, alpha_lvl)
        lo <- ci_v[1]; up <- ci_v[2]
        eff_type <- "perc"
      }
      rows[[length(rows) + 1L]] <- data.frame(
        predictor = pred,
        claim     = cn,
        estimate  = theta_hat,
        lower     = lo,
        upper     = up,
        ci_type   = eff_type,
        ci_level  = ci_level,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}


# ------------------------------------------------------------------------------
# S3 methods: print, summary, plot.
# ------------------------------------------------------------------------------

#' Print method for `fssm_boot`
#'
#' @param x An `fssm_boot` object.
#' @param digits Integer. Decimal places. Default 3.
#' @param ... Ignored.
#' @export
print.fssm_boot <- function(x, digits = 3, ...) {
  cat("\n")
  cat("FSSM Bootstrap Inference\n")
  cat("------------------------\n")
  cat("  Method:           ", x$method, "\n")
  cat("  Estimand:         ", x$estimand, "\n")
  cat("  Replicates (R):   ", x$diagnostics$R, "\n")
  cat("  CI type:          ", x$diagnostics$ci_type,
      "(level = ", x$diagnostics$ci_level, ")\n")
  if (x$diagnostics$n_failures > 0L) {
    cat("  Failed replicates:", x$diagnostics$n_failures,
        sprintf(" (%.1f%%)\n", 100 * x$diagnostics$failure_rate))
  } else {
    cat("  Failed replicates: 0\n")
  }
  cat("\nClaim CIs:\n")
  df <- x$ci
  df$estimate <- round(df$estimate, digits)
  df$lower    <- round(df$lower, digits)
  df$upper    <- round(df$upper, digits)
  print(df, row.names = FALSE)
  cat("\n")
  invisible(x)
}


#' Summary method for `fssm_boot`
#'
#' @param object An `fssm_boot` object.
#' @param digits Integer. Decimal places. Default 3.
#' @param ... Ignored.
#' @export
summary.fssm_boot <- function(object, digits = 3, ...) {
  x <- object
  cat("\nFSSM Bootstrap Summary\n")
  cat("======================\n")
  cat("  Method:           ", x$method, "\n")
  cat("  Estimand:         ", x$estimand, "\n")
  cat("  Replicates (R):   ", x$diagnostics$R, "\n")
  cat("  CI type / level:  ", x$diagnostics$ci_type, "/",
      x$diagnostics$ci_level, "\n")
  cat("  Failed replicates:", x$diagnostics$n_failures,
      sprintf(" (%.2f%%)\n", 100 * x$diagnostics$failure_rate))
  cat("\nBootstrap SEs (per predictor x claim):\n")
  se <- round(x$diagnostics$boot_se, digits)
  print(se)
  cat("\nCIs:\n")
  df <- x$ci
  df$estimate <- round(df$estimate, digits)
  df$lower    <- round(df$lower, digits)
  df$upper    <- round(df$upper, digits)
  print(df, row.names = FALSE)
  cat("\nClaim correlations (from bootstrap distribution):\n")
  for (p in names(x$claim_correlations)) {
    cat("\n  [", p, "]\n", sep = "")
    print(round(x$claim_correlations[[p]], digits))
  }
  cat("\n")
  invisible(x)
}


#' Plot method for `fssm_boot`
#'
#' Density plots of bootstrap distributions per claim, faceted by predictor,
#' with point estimate and CI overlay.
#'
#' @param x An `fssm_boot` object.
#' @param ... Ignored.
#' @return A `ggplot` object.
#' @export
plot.fssm_boot <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("plot.fssm_boot() requires ggplot2.", call. = FALSE)
  }
  predictors <- dimnames(x$boot_claims)[[3L]]
  claim_names <- dimnames(x$boot_claims)[[2L]]
  rows <- list()
  for (p in predictors) {
    for (cn in claim_names) {
      v <- x$boot_claims[, cn, p]
      v <- v[is.finite(v)]
      if (length(v) > 0L) {
        rows[[length(rows) + 1L]] <- data.frame(
          predictor = p, claim = cn, value = v,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  df <- do.call(rbind, rows)
  ci_df <- x$ci
  point_df <- x$claims
  point_long <- do.call(rbind, lapply(claim_names, function(cn) {
    data.frame(predictor = point_df$predictor, claim = cn,
               value = point_df[[cn]], stringsAsFactors = FALSE)
  }))

  ggplot2::ggplot(df, ggplot2::aes(x = .data$value, fill = .data$claim)) +
    ggplot2::geom_density(alpha = 0.4, colour = NA) +
    ggplot2::geom_vline(
      data = point_long,
      ggplot2::aes(xintercept = .data$value),
      linetype = "solid"
    ) +
    ggplot2::geom_vline(
      data = ci_df,
      ggplot2::aes(xintercept = .data$lower),
      linetype = "dashed", colour = "grey40"
    ) +
    ggplot2::geom_vline(
      data = ci_df,
      ggplot2::aes(xintercept = .data$upper),
      linetype = "dashed", colour = "grey40"
    ) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$predictor),
                        cols = ggplot2::vars(.data$claim),
                        scales = "free") +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Bootstrap distributions of FSSM claims",
      subtitle = sprintf("R = %d, CI type = %s (%.0f%%)",
                         x$diagnostics$R, x$diagnostics$ci_type,
                         100 * x$diagnostics$ci_level),
      x = "Claim value", y = "Density", fill = "Claim"
    )
}


# Re-declare the local null coalescer to keep this file self-contained.
`%||%` <- function(a, b) if (is.null(a)) b else a
