#' Threshold sensitivity analysis for FSSM claims
#'
#' Recomputes membership, weights, and claims across a grid of target outcome
#' thresholds while holding method, confounders, and other fitted inputs fixed.
#'
#' @param fssm_result An object of class `fssm`.
#' @param T_Y_grid Numeric vector of target outcome thresholds.
#'
#' @return An object of class `fssm_sensitivity` with a long-form `results`
#'   data frame containing `predictor`, `claim`, `T_Y`, and `estimate`.
#' @export
sensitivity_threshold <- function(fssm_result, T_Y_grid = seq(70, 95, by = 5)) {
  if (!inherits(fssm_result, "fssm")) {
    stop("sensitivity_threshold(): `fssm_result` must be an object of class 'fssm'.",
         call. = FALSE)
  }
  if (!is.numeric(T_Y_grid) || length(T_Y_grid) == 0L ||
      any(!is.finite(T_Y_grid)) || any(T_Y_grid <= 0)) {
    stop("sensitivity_threshold(): `T_Y_grid` must contain positive finite values.",
         call. = FALSE)
  }

  rows <- list()
  for (T_Y in T_Y_grid) {
    claims <- .claims_at_threshold(fssm_result, T_Y)
    for (pred in names(claims)) {
      vals <- claims[[pred]]
      rows[[length(rows) + 1L]] <- data.frame(
        predictor = pred,
        claim = c("alpha", "epsilon", "delta", "beta"),
        T_Y = T_Y,
        estimate = c(vals$alpha, vals$epsilon, vals$delta, vals$beta),
        stringsAsFactors = FALSE
      )
    }
  }

  out <- list(
    results = do.call(rbind, rows),
    T_Y_grid = T_Y_grid,
    method = fssm_result$method %||% NA_character_,
    estimand = fssm_result$estimand %||% NA_character_,
    call = match.call()
  )
  class(out) <- "fssm_sensitivity"
  out
}

#' Plot FSSM threshold sensitivity results
#'
#' @param sensitivity_result An object produced by `sensitivity_threshold()`.
#'
#' @return A `ggplot` object.
#' @export
plot_sensitivity <- function(sensitivity_result) {
  if (!inherits(sensitivity_result, "fssm_sensitivity")) {
    stop("plot_sensitivity(): `sensitivity_result` must come from sensitivity_threshold().",
         call. = FALSE)
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("plot_sensitivity() requires ggplot2.", call. = FALSE)
  }

  ggplot2::ggplot(sensitivity_result$results,
                  ggplot2::aes(x = .data$T_Y, y = .data$estimate,
                               colour = .data$claim, group = .data$claim)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::facet_wrap(~ predictor) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "FSSM threshold sensitivity",
      x = "Target outcome threshold",
      y = "Claim estimate",
      colour = "Claim"
    )
}

#' @keywords internal
#' @noRd
.claims_at_threshold <- function(x, T_Y) {
  out <- vector("list", length(x$predictors))
  names(out) <- x$predictors

  for (pred in x$predictors) {
    T_X <- .threshold_for_grid_value(x, pred, T_Y)
    X_star <- x$data_rescaled[[pred]]
    Y_star <- x$data_rescaled[[x$target_construct]]
    membership <- calculate_membership(X_star, Y_star, T_X = T_X, T_Y = T_Y)
    method <- if (length(x$confounders) == 0L &&
                  !x$method %in% c("raking", "poststrat", "aipw")) "none" else x$method
    wt <- tryCatch(
      compute_fssm_weights(
        X_star = X_star,
        mu_S = membership$mu_S,
        T_X = T_X,
        data = as.data.frame(x$raw_data),
        confounders = if (length(x$confounders) > 0L) x$confounders else NULL,
        method = method,
        estimand = x$estimand,
        trim = c(0.01, 0.99),
        population_margins = x$population_margins,
        base_weights = x$base_weights,
        kernel = (x$kmm_args %||% list(kernel = "rbf"))$kernel,
        bandwidth = (x$kmm_args %||% list(bandwidth = "median"))$bandwidth,
        kmm_B = (x$kmm_args %||% list(kmm_B = 1000))$kmm_B,
        kmm_epsilon = (x$kmm_args %||% list(kmm_epsilon = 0.01))$kmm_epsilon
      ),
      error = function(e) list(weights = rep(1 / length(X_star), length(X_star)),
                               method = "none", propensity = NULL)
    )
    claims <- if (identical(x$method, "aipw") && identical(wt$method, "aipw")) {
      T_i <- as.integer(X_star >= T_X)
      om <- .fit_aipw_claim_models(
        membership = membership,
        T_i = T_i,
        data = as.data.frame(x$raw_data),
        confounders = x$confounders,
        outcome_model = .select_outcome_model(x$outcome_model, pred),
        weights = x$base_weights
      )
      calculate_aipw_claims(
        membership = membership,
        X_star = X_star,
        mu_Y = membership$mu_Y,
        T_i = T_i,
        propensity = wt$propensity,
        outcome_models = om,
        Y_star = Y_star,
        T_X = T_X,
        T_Y = T_Y,
        weights = wt$weights
      )
    } else {
      calculate_all_claims(
        membership = membership,
        X_star = X_star,
        Y_star = Y_star,
        T_X = T_X,
        T_Y = T_Y,
        weights = wt$weights
      )
    }
    out[[pred]] <- claims$fuzzy
  }
  out
}

#' @keywords internal
#' @noRd
.threshold_for_grid_value <- function(x, pred, T_Y) {
  slope <- x$membership[[pred]]$bottleneck_slope %||% NA_real_
  if (is.finite(slope) && slope > 0) return(slope * T_Y)

  old_T_Y <- x$thresholds$target_level
  old_T_X <- x$bottleneck_levels[[pred]]
  if (is.finite(old_T_X) && is.finite(old_T_Y) && old_T_Y > 0) {
    return(old_T_X * T_Y / old_T_Y)
  }
  T_Y
}
