# ==============================================================================
# FSSM Package - AIPW Claims (CE branch, Phase 5)
# ==============================================================================

#' Fit outcome models for AIPW estimation
#'
#' Fits separate outcome regressions for treated and control cases. The default
#' model is a quasibinomial GLM for bounded fuzzy outcomes; formula and fitted
#' model overrides are accepted for advanced use.
#'
#' @param mu_Y Numeric outcome vector in the unit interval.
#' @param T_i Integer treatment indicator, 1 for sufficient X and 0 otherwise.
#' @param data Data frame containing confounders.
#' @param confounders Character vector of confounder names.
#' @param outcome_model Optional model override: `NULL`, formula, fitted model,
#'   or list with `m0` and `m1` fitted models.
#' @param weights Optional numeric case weights.
#'
#' @return A list with fitted models, predictions, diagnostics, and the formula.
#' @export
fit_outcome_models <- function(mu_Y,
                               T_i,
                               data,
                               confounders,
                               outcome_model = NULL,
                               weights = NULL) {
  n <- length(mu_Y)
  if (length(T_i) != n || nrow(data) != n) {
    stop("fit_outcome_models(): outcome, treatment, and data sizes must match.",
         call. = FALSE)
  }
  weights <- .base_weights(n, weights)
  confounders <- if (is.null(confounders)) character(0) else confounders
  missing_cols <- setdiff(confounders, names(data))
  if (length(missing_cols) > 0L) {
    stop("fit_outcome_models(): confounders not found: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  mf <- data.frame(.outcome = pmin(pmax(mu_Y, 0), 1),
                   .T_i = as.integer(T_i),
                   data[, confounders, drop = FALSE],
                   check.names = FALSE)
  rhs <- if (inherits(outcome_model, "formula")) {
    paste(deparse(outcome_model[[length(outcome_model)]]), collapse = "")
  } else if (length(confounders) > 0L) {
    paste(confounders, collapse = " + ")
  } else {
    "1"
  }
  fml <- stats::as.formula(paste(".outcome ~", rhs))

  if (is.list(outcome_model) && all(c("m0", "m1") %in% names(outcome_model))) {
    m0 <- outcome_model$m0
    m1 <- outcome_model$m1
    p0 <- .predict_outcome_model(m0, mf)
    p1 <- .predict_outcome_model(m1, mf)
  } else if (!is.null(outcome_model) && !inherits(outcome_model, "formula")) {
    m0 <- outcome_model
    m1 <- outcome_model
    p0 <- .predict_outcome_model(m0, transform(mf, .T_i = 0L))
    p1 <- .predict_outcome_model(m1, transform(mf, .T_i = 1L))
  } else {
    m0 <- .fit_single_outcome_model(fml, mf[mf$.T_i == 0L, , drop = FALSE],
                                    weights[mf$.T_i == 0L])
    m1 <- .fit_single_outcome_model(fml, mf[mf$.T_i == 1L, , drop = FALSE],
                                    weights[mf$.T_i == 1L])
    p0 <- .predict_outcome_model(m0, mf)
    p1 <- .predict_outcome_model(m1, mf)
  }

  p0 <- pmin(pmax(as.numeric(p0), 0), 1)
  p1 <- pmin(pmax(as.numeric(p1), 0), 1)
  list(
    m0 = m0,
    m1 = m1,
    predictions = list(m0_hat = p0, m1_hat = p1),
    diagnostics = list(
      r2_m0 = .model_r2(m0, mf$.outcome[mf$.T_i == 0L]),
      r2_m1 = .model_r2(m1, mf$.outcome[mf$.T_i == 1L]),
      n_control = sum(mf$.T_i == 0L, na.rm = TRUE),
      n_treated = sum(mf$.T_i == 1L, na.rm = TRUE)
    ),
    formula = fml
  )
}

#' Calculate AIPW FSSM claims
#'
#' @param membership List from [calculate_membership()].
#' @param X_star Numeric vector of predictor scores.
#' @param mu_Y Numeric outcome membership vector.
#' @param T_i Integer treatment indicator.
#' @param propensity Numeric propensity scores.
#' @param outcome_models Named list of fitted outcome model objects.
#' @param Y_star Optional raw outcome scores for crisp claims.
#' @param T_X Optional predictor threshold for crisp claims.
#' @param T_Y Optional outcome threshold for crisp claims.
#' @param weights Optional weights for the crisp and dose-response fallback.
#'
#' @return A list shaped like [calculate_all_claims()] with AIPW fuzzy claims,
#'   influence-function standard errors, and outcome-model diagnostics.
#' @export
calculate_aipw_claims <- function(membership,
                                  X_star,
                                  mu_Y,
                                  T_i,
                                  propensity,
                                  outcome_models,
                                  Y_star = NULL,
                                  T_X = NULL,
                                  T_Y = NULL,
                                  weights = NULL) {
  n <- length(mu_Y)
  weights <- if (is.null(weights)) rep(1 / n, n) else .normalise_weights_safe(weights)
  e <- pmin(pmax(as.numeric(propensity), 0.01), 0.99)
  T_i <- as.integer(T_i)

  y <- .aipw_pair(mu_Y, T_i, e, outcome_models$mu_Y)
  alpha_num <- .aipw_pair(membership$mu_S * mu_Y, T_i, e,
                          outcome_models$alpha_num)
  alpha_den <- .aipw_pair(membership$mu_S, T_i, e,
                          outcome_models$alpha_den)
  beta_num <- .aipw_pair(membership$mu_not_S * mu_Y, T_i, e,
                         outcome_models$beta_num)
  beta_den <- .aipw_pair(membership$mu_not_S, T_i, e,
                         outcome_models$beta_den)
  eta_num <- .aipw_pair(mu_Y * membership$mu_N, T_i, e,
                        outcome_models$eta_num)

  alpha <- .safe_ratio(alpha_num$theta1, alpha_den$theta1)
  beta <- .safe_ratio(beta_num$theta0, beta_den$theta0)
  delta <- y$theta1 - y$theta0
  eta <- .safe_ratio(eta_num$theta1, y$theta1)
  epsilon <- if (is.finite(eta)) 1 - eta else NA_real_

  infl <- list(
    alpha = .ratio_influence(alpha_num$if1, alpha_den$if1,
                             alpha_num$theta1, alpha_den$theta1),
    beta = .ratio_influence(beta_num$if0, beta_den$if0,
                            beta_num$theta0, beta_den$theta0),
    delta = y$if1 - y$if0,
    epsilon = -.ratio_influence(eta_num$if1, y$if1,
                                eta_num$theta1, y$theta1)
  )
  se <- vapply(infl[c("alpha", "epsilon", "delta", "beta")],
               .aipw_if_se, numeric(1))

  fuzzy <- list(
    alpha = pmin(pmax(alpha, 0), 1),
    eta = pmin(pmax(eta, 0), 1),
    epsilon = pmin(pmax(epsilon, 0), 1),
    delta = pmin(pmax(delta, -1), 1),
    beta = pmin(pmax(beta, 0), 1),
    violation_mass = sum(weights * mu_Y * (1 - membership$mu_N) *
                           membership$necessity_deficit, na.rm = TRUE),
    discriminative_power = .safe_ratio(sum(weights * membership$mu_S * mu_Y, na.rm = TRUE),
                                       sum(weights * membership$mu_S * (1 - mu_Y), na.rm = TRUE)),
    coverage = .safe_ratio(sum(weights * membership$mu_S * mu_Y, na.rm = TRUE),
                           sum(weights * mu_Y, na.rm = TRUE)),
    consistency = pmin(pmax(alpha, 0), 1),
    mean_mu_S = mean(membership$mu_S, na.rm = TRUE),
    mean_mu_N = mean(membership$mu_N, na.rm = TRUE),
    mean_mu_Y = mean(mu_Y, na.rm = TRUE)
  )

  crisp <- if (!is.null(Y_star) && !is.null(T_X) && !is.null(T_Y)) {
    calculate_crisp_claims(X_star, Y_star, T_X, T_Y, weights,
                           membership$bottleneck_slope)
  } else {
    list(alpha = NA_real_, epsilon = NA_real_, delta = NA_real_, beta = NA_real_)
  }

  list(
    crisp = crisp,
    fuzzy = fuzzy,
    dose_response = estimate_dose_response(membership$mu_S, mu_Y, weights),
    se = se,
    influence = infl,
    outcome_diagnostics = .aipw_model_diagnostics(outcome_models)
  )
}

#' @keywords internal
#' @noRd
.weights_aipw_propensity <- function(X_star,
                                     T_X,
                                     confounder_df,
                                     trim_quantiles = c(0.01, 0.99),
                                     base_weights = NULL) {
  n <- length(X_star)
  T_bin <- as.integer(X_star >= T_X)
  p_t <- mean(T_bin, na.rm = TRUE)
  if (sum(T_bin == 1L, na.rm = TRUE) < 2L || sum(T_bin == 0L, na.rm = TRUE) < 2L) {
    warning("AIPW requires both treatment groups. Falling back to uniform weights.",
            call. = FALSE)
    return(.weights_uniform(n, "Fallback uniform weights: AIPW treatment imbalance."))
  }
  if (is.null(confounder_df) || ncol(confounder_df) == 0L) {
    prop <- rep(pmin(pmax(p_t, 0.01), 0.99), n)
    w <- .trim_weights(ifelse(T_bin == 1L, p_t / prop, (1 - p_t) / (1 - prop)),
                       trim_quantiles)
    diag <- .augment_common_diagnostics(w, list(
      method = "aipw",
      n_treated = sum(T_bin == 1L),
      n_control = sum(T_bin == 0L),
      p_treated = p_t,
      note = "No confounders supplied; constant propensity used."
    ))
    return(list(weights = w, method = "aipw", estimand = "ATE",
                propensity = prop, diagnostics = diag, call = NULL))
  }
  res <- .weights_weightit(
    X_star = X_star,
    T_X = T_X,
    confounder_df = confounder_df,
    method = "ipw",
    estimand = "ATE",
    trim_quantiles = trim_quantiles,
    base_weights = base_weights
  )
  res$method <- if (identical(res$method, "none")) "none" else "aipw"
  res$estimand <- if (identical(res$method, "none")) NA_character_ else "ATE"
  res$diagnostics$method <- res$method
  res$diagnostics$aipw <- TRUE
  res
}

#' @keywords internal
#' @noRd
.fit_aipw_claim_models <- function(membership,
                                   T_i,
                                   data,
                                   confounders,
                                   outcome_model = NULL,
                                   weights = NULL) {
  outcomes <- list(
    mu_Y = membership$mu_Y,
    alpha_num = membership$mu_S * membership$mu_Y,
    alpha_den = membership$mu_S,
    beta_num = membership$mu_not_S * membership$mu_Y,
    beta_den = membership$mu_not_S,
    eta_num = membership$mu_Y * membership$mu_N
  )
  stats::setNames(lapply(names(outcomes), function(nm) {
    fit_outcome_models(outcomes[[nm]], T_i, data, confounders,
                       outcome_model = outcome_model, weights = weights)
  }), names(outcomes))
}

#' @keywords internal
#' @noRd
.select_outcome_model <- function(outcome_model, pred) {
  if (is.list(outcome_model) && !inherits(outcome_model, "formula") &&
      !inherits(outcome_model, c("lm", "glm")) &&
      !all(c("m0", "m1") %in% names(outcome_model)) &&
      pred %in% names(outcome_model)) {
    return(outcome_model[[pred]])
  }
  outcome_model
}

#' @keywords internal
#' @noRd
.aipw_se_fssm <- function(x) {
  rows <- lapply(x$predictors, function(pred) {
    se <- x$claims[[pred]]$se
    if (is.null(se)) return(NULL)
    data.frame(
      predictor = pred,
      claim = names(se),
      se = unname(se),
      method = "aipw_if",
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(predictor = character(0), claim = character(0),
                      se = numeric(0), method = character(0),
                      stringsAsFactors = FALSE)
  }
  rownames(out) <- NULL
  out
}

#' @keywords internal
#' @noRd
.fit_single_outcome_model <- function(fml, data, weights) {
  if (nrow(data) < 3L || length(unique(data$.outcome)) < 2L) {
    return(list(type = "mean", value = mean(data$.outcome, na.rm = TRUE)))
  }
  tryCatch(
    stats::glm(fml, data = data, weights = weights,
               family = stats::quasibinomial(link = "logit")),
    error = function(e) {
      list(type = "mean", value = mean(data$.outcome, na.rm = TRUE),
           error = conditionMessage(e))
    }
  )
}

#' @keywords internal
#' @noRd
.predict_outcome_model <- function(model, newdata) {
  if (is.list(model) && identical(model$type, "mean")) {
    return(rep(model$value, nrow(newdata)))
  }
  tryCatch(
    stats::predict(model, newdata = newdata, type = "response"),
    error = function(e) rep(mean(newdata$.outcome, na.rm = TRUE), nrow(newdata))
  )
}

#' @keywords internal
#' @noRd
.model_r2 <- function(model, y) {
  if (is.list(model) && identical(model$type, "mean")) return(0)
  fit <- tryCatch(stats::predict(model, type = "response"), error = function(e) NULL)
  if (is.null(fit) || length(fit) != length(y)) return(NA_real_)
  den <- sum((y - mean(y, na.rm = TRUE))^2, na.rm = TRUE)
  if (!is.finite(den) || den <= 0) return(NA_real_)
  1 - sum((y - fit)^2, na.rm = TRUE) / den
}

#' @keywords internal
#' @noRd
.aipw_pair <- function(y, T_i, e, model_pair) {
  m0 <- model_pair$predictions$m0_hat
  m1 <- model_pair$predictions$m1_hat
  psi1 <- m1 + T_i * (y - m1) / e
  psi0 <- m0 + (1 - T_i) * (y - m0) / (1 - e)
  theta1 <- mean(psi1, na.rm = TRUE)
  theta0 <- mean(psi0, na.rm = TRUE)
  list(theta1 = theta1, theta0 = theta0,
       if1 = psi1 - theta1, if0 = psi0 - theta0)
}

#' @keywords internal
#' @noRd
.safe_ratio <- function(num, den) {
  if (!is.finite(num) || !is.finite(den) || abs(den) < 1e-10) return(NA_real_)
  num / den
}

#' @keywords internal
#' @noRd
.ratio_influence <- function(num_if, den_if, num, den) {
  theta <- .safe_ratio(num, den)
  if (!is.finite(theta)) return(rep(NA_real_, length(num_if)))
  (num_if - theta * den_if) / den
}

#' @keywords internal
#' @noRd
.aipw_if_se <- function(influence) {
  influence <- influence[is.finite(influence)]
  if (length(influence) < 2L) return(NA_real_)
  stats::sd(influence) / sqrt(length(influence))
}

#' @keywords internal
#' @noRd
.aipw_model_diagnostics <- function(outcome_models) {
  data.frame(
    outcome = names(outcome_models),
    r2_m0 = vapply(outcome_models, function(x) x$diagnostics$r2_m0 %||% NA_real_,
                   numeric(1)),
    r2_m1 = vapply(outcome_models, function(x) x$diagnostics$r2_m1 %||% NA_real_,
                   numeric(1)),
    stringsAsFactors = FALSE
  )
}
