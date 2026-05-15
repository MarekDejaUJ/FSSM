# Shared fixtures for testthat tests.
# Loaded automatically by testthat before any test files run.

# A small reproducible toy frame used by dispatcher and helper tests.
# n is large enough that ebal / cbps converge on the binary indicator.
.toy_weights_fixture <- function(seed = 1L, n = 200L) {
  withr::local_seed(seed)
  dat <- data.frame(
    Z1 = rnorm(n),
    Z2 = sample(0:1, n, replace = TRUE),
    Z3 = factor(sample(c("a", "b", "c"), n, replace = TRUE))
  )
  X <- 50 + 15 * dat$Z1 + 8 * dat$Z2 + rnorm(n, sd = 5)
  list(
    n   = n,
    dat = dat,
    X   = X,
    mu_S = pmax(0, pmin(1, (X - 50) / 50)),
    T_X = 50
  )
}

# A modest tam_data-based Route-B fixture used by integration tests.
# Wrapped in skip_if_not() so individual tests opt in cheaply.
.tam_raw_fixture <- function() {
  data("tam_data", package = "fssm")
  my_scales <- list(
    PU_01  = c(1, 5), PU_02  = c(1, 5), PU_03  = c(1, 5),
    CO_01  = c(1, 5), CO_02  = c(1, 5), CO_03  = c(1, 5),
    EOU_01 = c(1, 5), EOU_02 = c(1, 5), EOU_03 = c(1, 5),
    EMV_01 = c(1, 5), EMV_02 = c(1, 5), EMV_03 = c(1, 5),
    AD_01  = c(1, 5), AD_02  = c(1, 5), AD_03  = c(1, 5),
    USE_01 = c(1, 7)
  )
  syntax <- "
    Perceived_Usefulness =~ PU_01 + PU_02 + PU_03;
    Compatibility        =~ CO_01 + CO_02 + CO_03;
    Ease_of_Use          =~ EOU_01 + EOU_02 + EOU_03;
    Emotional_Value      =~ EMV_01 + EMV_02 + EMV_03;
    Adoption_Intention   =~ AD_01 + AD_02 + AD_03;
    Technology_Use       =~ USE_01
  "
  fssm_extract(
    input               = tam_data,
    syntax              = syntax,
    scales              = my_scales,
    target_construct    = "Technology_Use",
    treatment_construct = "Adoption_Intention",
    indicator_weighting = "entropy"
  )
}

.toy_fssm_result <- function(seed = 1L, n = 80L, method = "none") {
  withr::local_seed(seed)
  raw <- data.frame(
    Z1 = rnorm(n),
    Z2 = rbinom(n, 1, 0.5)
  )
  lv <- data.frame(
    X1 = pmin(100, pmax(0, 55 + 12 * raw$Z1 + rnorm(n, sd = 8))),
    X2 = pmin(100, pmax(0, 52 + 10 * raw$Z2 + rnorm(n, sd = 9))),
    Y = pmin(100, pmax(0, 50 + 0.25 * (55 + 12 * raw$Z1) +
                         0.20 * (52 + 10 * raw$Z2) + rnorm(n, sd = 10)))
  )
  predictors <- c("X1", "X2")
  bottlenecks <- list(X1 = 55, X2 = 50)
  memberships <- list()
  weights <- list()
  weight_results <- list()
  weight_diagnostics <- list()
  propensity_scores <- list()
  claims <- list()
  confounders <- if (identical(method, "none")) character(0) else c("Z1", "Z2")

  for (pred in predictors) {
    mem <- calculate_membership(lv[[pred]], lv$Y, bottlenecks[[pred]], 75)
    wt <- compute_fssm_weights(
      X_star = lv[[pred]],
      mu_S = mem$mu_S,
      T_X = bottlenecks[[pred]],
      data = raw,
      confounders = if (length(confounders) > 0L) confounders else NULL,
      method = method
    )
    memberships[[pred]] <- mem
    weights[[pred]] <- wt$weights
    weight_results[[pred]] <- wt
    weight_diagnostics[[pred]] <- wt$diagnostics
    ps <- wt$propensity
    if (is.null(ps)) ps <- wt$diagnostics$propensity_scores
    if (!is.null(ps)) propensity_scores[[pred]] <- ps
    if (identical(method, "aipw") && identical(wt$method, "aipw")) {
      om <- fssm:::.fit_aipw_claim_models(
        membership = mem,
        T_i = as.integer(lv[[pred]] >= bottlenecks[[pred]]),
        data = raw,
        confounders = confounders
      )
      claims[[pred]] <- calculate_aipw_claims(
        membership = mem,
        X_star = lv[[pred]],
        mu_Y = mem$mu_Y,
        T_i = as.integer(lv[[pred]] >= bottlenecks[[pred]]),
        propensity = wt$propensity,
        outcome_models = om,
        Y_star = lv$Y,
        T_X = bottlenecks[[pred]],
        T_Y = 75,
        weights = wt$weights
      )
    } else {
      claims[[pred]] <- calculate_all_claims(
        membership = mem,
        X_star = lv[[pred]],
        Y_star = lv$Y,
        T_X = bottlenecks[[pred]],
        T_Y = 75,
        weights = wt$weights
      )
    }
  }

  res <- list(
    results = data.frame(
      Construct = predictors,
      Fuzzy_Alpha = vapply(claims, function(x) x$fuzzy$alpha, numeric(1)),
      Fuzzy_Epsilon = vapply(claims, function(x) x$fuzzy$epsilon, numeric(1)),
      Fuzzy_Delta = vapply(claims, function(x) x$fuzzy$delta, numeric(1)),
      Fuzzy_Beta = vapply(claims, function(x) x$fuzzy$beta, numeric(1)),
      stringsAsFactors = FALSE
    ),
    claims = claims,
    bottleneck_levels = bottlenecks,
    membership = memberships,
    weights = weights,
    weight_results = weight_results,
    weight_diagnostics = weight_diagnostics,
    propensity_scores = propensity_scores,
    weighting_method = method,
    method = method,
    estimand = if (identical(method, "none")) NA_character_ else "ATE",
    thresholds = list(alpha = 0.85, epsilon = 0.05, delta = 0.15,
                      beta = 0.20, target_level = 75),
    data_rescaled = lv,
    raw_data = raw,
    metadata = list(type = "toy"),
    scales = NULL,
    confounders = confounders,
    predictors = predictors,
    target_construct = "Y",
    boot_model = NULL,
    pls_model = NULL
  )
  res$se <- if (identical(method, "aipw")) {
    fssm:::.aipw_se_fssm(res)
  } else {
    fssm:::.analytic_se_fssm(res)
  }
  class(res) <- "fssm"
  res
}
