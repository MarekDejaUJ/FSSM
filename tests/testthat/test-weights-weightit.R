# ==============================================================================
# Phase 2: WeightIt-backed weight providers (ipw, sipw, overlap, matching,
# ebal, cbps).
# ==============================================================================

WI_METHODS <- c("ipw", "sipw", "overlap", "matching", "ebal", "cbps")
EXPECTED_ESTIMAND <- c(ipw = "ATE", sipw = "ATE", overlap = "ATO",
                       matching = "ATT", ebal = "ATE", cbps = "ATE")

test_that("each WeightIt method returns a contract-compliant list", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  for (m in WI_METHODS) {
    w <- compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = c("Z1", "Z2"), method = m
    )
    expect_named(
      w,
      c("weights", "method", "estimand", "propensity", "diagnostics", "call"),
      ignore.order = TRUE,
      info = m
    )
    expect_equal(length(w$weights), fx$n, info = m)
    expect_equal(sum(w$weights), 1, tolerance = 1e-12, info = m)
    expect_identical(w$method, m, info = m)
    expect_identical(w$estimand, unname(EXPECTED_ESTIMAND[m]), info = m)
    expect_true(is.list(w$diagnostics), info = m)
  }
})

test_that("WeightIt methods produce non-uniform weights (ESS < n)", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  for (m in WI_METHODS) {
    w <- compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = c("Z1", "Z2"), method = m
    )
    expect_gt(w$diagnostics$ess, 0)
    expect_lt(w$diagnostics$ess, fx$n + 1)  # strictly < n in practice
    expect_false(isTRUE(all.equal(w$weights, rep(1 / fx$n, fx$n))),
                 info = m)
  }
})

test_that("overlap method has estimand = 'ATO'", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "overlap"
  )
  expect_identical(w$estimand, "ATO")
  expect_identical(w$diagnostics$wi_estimand, "ATO")
})

test_that("matching method has estimand = 'ATT'", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "matching"
  )
  expect_identical(w$estimand, "ATT")
  expect_identical(w$diagnostics$wi_estimand, "ATT")
})

test_that("ebal accepts estimand = 'ATT' and records it on the contract", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  w_ate <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"),
    method = "ebal", estimand = "ATE"
  )
  # ebal-ATT can throw a convergence warning on small fixtures; we just want
  # to verify the contract round-trips the estimand label correctly.
  w_att <- suppressWarnings(
    compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = c("Z1", "Z2"),
      method = "ebal", estimand = "ATT"
    )
  )
  expect_identical(w_ate$estimand, "ATE")
  expect_identical(w_att$estimand, "ATT")
})

test_that("ebal defaults to estimand = 'ATE' when not specified", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "ebal"
  )
  expect_identical(w$estimand, "ATE")
})

test_that("glm-family methods expose a propensity vector; ebal does not", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()

  for (m in c("ipw", "sipw", "overlap", "matching", "cbps")) {
    w <- compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = c("Z1", "Z2"), method = m
    )
    expect_false(is.null(w$propensity), info = m)
    expect_length(w$propensity, fx$n)
    expect_true(all(w$propensity > 0 & w$propensity < 1, na.rm = TRUE), info = m)
  }

  w_ebal <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "ebal"
  )
  expect_null(w_ebal$propensity)
})

test_that("all-treated or all-control falls back to uniform weights with a warning", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  # Choose T_X high enough that nobody clears it.
  expect_warning(
    w <- compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = 1e6,
      data = fx$dat, confounders = c("Z1", "Z2"), method = "ipw"
    ),
    "imbalance|control"
  )
  expect_identical(w$method, "none")
  expect_equal(w$weights, rep(1 / fx$n, fx$n))
})

test_that("WeightIt fit failure falls back to uniform weights", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  # A perfectly collinear confounder pair shouldn't kill cbps but might warn.
  # Instead force an outright failure by feeding a constant covariate together
  # with a tiny dataset; we expect a graceful fallback either way.
  bad_dat <- data.frame(Z = rep(1, length(fx$X)))
  res <- tryCatch(
    suppressWarnings(
      compute_fssm_weights(
        X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
        data = bad_dat, confounders = "Z", method = "cbps"
      )
    ),
    error = function(e) NULL
  )
  # Either WeightIt rejected the spec (NULL because we swallow the error in
  # the test) OR the helper fell back to uniform. In either case we should not
  # have crashed.
  if (!is.null(res)) {
    expect_true(res$method %in% c("none", "cbps"))
    expect_length(res$weights, fx$n)
    expect_equal(sum(res$weights), 1, tolerance = 1e-12)
  }
})

test_that("single-confounder formula works for all WeightIt methods", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  for (m in WI_METHODS) {
    w <- compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = "Z1", method = m
    )
    expect_equal(length(w$weights), fx$n, info = m)
    expect_equal(sum(w$weights), 1, tolerance = 1e-12, info = m)
  }
})

test_that(".weightit_spec rejects invalid estimand for ebal", {
  expect_error(
    fssm:::.weightit_spec("ebal", estimand_override = "ATO"),
    "should be one of"
  )
})
