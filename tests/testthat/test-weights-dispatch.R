# ==============================================================================
# Phase 1 unified weight dispatcher (compute_fssm_weights)
# ==============================================================================
# Covers:
#   - return-shape contract (weights, method, estimand, propensity, diagnostics, call)
#   - method = "none" always returns uniform
#   - method = "gps" matches the legacy calculate_gps_weights() byte-for-byte
#   - method = "binary"/"ipw" match legacy calculate_binary_weights() byte-for-byte
#   - NULL or empty confounders -> uniform regardless of method
#   - Missing columns -> informative error
#   - Phase 2+ methods stopped with informative error
# ==============================================================================

test_that("dispatcher returns the contract shape for method = 'none'", {
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = NULL, method = "none"
  )
  expect_named(
    w,
    c("weights", "method", "estimand", "propensity", "diagnostics", "call"),
    ignore.order = TRUE
  )
  expect_length(w$weights, fx$n)
  expect_equal(sum(w$weights), 1, tolerance = 1e-12)
  expect_identical(w$method, "none")
  expect_true(is.na(w$estimand))
  expect_null(w$propensity)
  expect_true(is.list(w$diagnostics))
  expect_true(is.call(w$call))
})

test_that("method = 'none' returns truly uniform 1/n weights", {
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = NULL, method = "none"
  )
  expect_equal(w$weights, rep(1 / fx$n, fx$n))
})

test_that("NULL confounders -> uniform regardless of requested method", {
  fx <- .toy_weights_fixture()
  for (m in c("gps", "binary", "ipw")) {
    w <- compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = NULL, method = m
    )
    expect_identical(w$method, "none", info = paste("requested =", m))
    expect_equal(w$weights, rep(1 / fx$n, fx$n), info = paste("requested =", m))
  }
})

test_that("method = 'gps' matches legacy calculate_gps_weights() exactly", {
  fx <- .toy_weights_fixture()
  legacy <- calculate_gps_weights(fx$mu_S, fx$dat[, c("Z1", "Z2")])
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "gps"
  )
  expect_equal(w$weights, legacy$weights)
  expect_identical(w$method, "gps")
  expect_identical(w$estimand, "ATE")
})

test_that("method = 'binary' matches legacy calculate_binary_weights() exactly", {
  fx <- .toy_weights_fixture()
  legacy <- calculate_binary_weights(
    fx$X, fx$T_X, fx$dat[, c("Z1", "Z2")]
  )
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "binary"
  )
  expect_equal(w$weights, legacy$weights)
  expect_identical(w$method, "binary")
  expect_identical(w$estimand, "ATE")
})

test_that("method = 'ipw' is a label-only alias of 'binary' in Phase 1", {
  fx <- .toy_weights_fixture()
  w_b <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "binary"
  )
  w_i <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "ipw"
  )
  expect_equal(w_i$weights, w_b$weights)
  expect_identical(w_i$method, "ipw")
  expect_identical(w_i$estimand, "ATE")
})

test_that("a single confounder works for gps and binary", {
  fx <- .toy_weights_fixture()
  for (m in c("gps", "binary")) {
    w <- compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = "Z1", method = m
    )
    expect_length(w$weights, fx$n)
    expect_equal(sum(w$weights), 1, tolerance = 1e-12)
    expect_identical(w$estimand, "ATE", info = m)
  }
})

test_that("non-existent confounder column -> informative error", {
  fx <- .toy_weights_fixture()
  expect_error(
    compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = c("Z1", "Znope"), method = "gps"
    ),
    "confounders not found"
  )
})

test_that("binary method requires finite T_X", {
  fx <- .toy_weights_fixture()
  expect_error(
    compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = NULL,
      data = fx$dat, confounders = "Z1", method = "binary"
    ),
    "T_X"
  )
})

test_that("gps method requires non-NULL mu_S", {
  fx <- .toy_weights_fixture()
  expect_error(
    compute_fssm_weights(
      X_star = fx$X, mu_S = NULL, T_X = fx$T_X,
      data = fx$dat, confounders = "Z1", method = "gps"
    ),
    "mu_S"
  )
})

test_that("Phase 2+ methods produce informative errors", {
  fx <- .toy_weights_fixture()
  for (m in c("sipw", "overlap", "matching", "ebal", "cbps")) {
    expect_error(
      compute_fssm_weights(
        X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
        data = fx$dat, confounders = "Z1", method = m
      ),
      "Phase 2"
    )
  }
  for (m in c("raking", "poststrat")) {
    expect_error(
      compute_fssm_weights(
        X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
        data = fx$dat, confounders = "Z1", method = m
      ),
      "Phase 3"
    )
  }
  expect_error(
    compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = "Z1", method = "aipw"
    ),
    "Phase 4"
  )
})

test_that("diagnostics include common method-agnostic fields", {
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "gps"
  )
  expect_true(all(c("ess", "ess_ratio", "weight_cv", "max_to_mean") %in%
                    names(w$diagnostics)))
  expect_gt(w$diagnostics$ess, 0)
  expect_lte(w$diagnostics$ess_ratio, 1 + 1e-8)
})
