# ==============================================================================
# Phase 1 weight-provider helpers (.weights_uniform, .weights_gps,
# .weights_binary_ipw, .trim_weights, .augment_common_diagnostics).
# ==============================================================================

test_that(".weights_uniform returns flat 1/n weights with the contract shape", {
  res <- fssm:::.weights_uniform(50L)
  expect_named(
    res,
    c("weights", "method", "estimand", "propensity", "diagnostics", "call"),
    ignore.order = TRUE
  )
  expect_equal(res$weights, rep(1 / 50, 50))
  expect_equal(sum(res$weights), 1)
  expect_identical(res$method, "none")
  expect_true(is.na(res$estimand))
  expect_null(res$propensity)
  expect_equal(res$diagnostics$ess, 50)
  expect_equal(res$diagnostics$ess_ratio, 1.0)
})

test_that(".trim_weights winsorises and renormalises", {
  w <- c(rep(1, 8), 1e6, 1e-6)  # extreme tails
  trimmed <- fssm:::.trim_weights(w, quantiles = c(0.1, 0.9))
  expect_equal(sum(trimmed), 1, tolerance = 1e-12)
  expect_lt(max(trimmed), max(w) / sum(w))  # the giant weight is capped
  expect_gt(min(trimmed), min(w))           # the tiny weight is lifted
})

test_that(".trim_weights handles NA inputs gracefully", {
  w <- c(1, 2, NA, 4, 5)
  out <- fssm:::.trim_weights(w)
  expect_false(any(is.na(out)))
  expect_equal(sum(out), 1, tolerance = 1e-12)
})

test_that(".trim_weights returns uniform on a zero-sum vector", {
  w <- rep(0, 10)
  out <- fssm:::.trim_weights(w)
  expect_equal(out, rep(1 / 10, 10))
})

test_that(".augment_common_diagnostics computes ESS, ess_ratio, weight_cv, max_to_mean", {
  w <- c(rep(0.05, 10), rep(0.10, 5))
  w <- w / sum(w)
  diag <- fssm:::.augment_common_diagnostics(w)
  expect_true(all(c("ess", "ess_ratio", "weight_cv", "max_to_mean") %in% names(diag)))
  # ESS for uniform on n items is exactly n
  expect_equal(diag$ess, 1 / sum(w^2))
  expect_equal(diag$ess_ratio, diag$ess / length(w))
  expect_gt(diag$weight_cv, 0)
  expect_gt(diag$max_to_mean, 1)
})

test_that(".augment_common_diagnostics preserves existing diagnostic fields", {
  w <- rep(1 / 20, 20)
  existing <- list(ess = 42, weight_cv = 0.5, r_squared = 0.1)
  diag <- fssm:::.augment_common_diagnostics(w, diag = existing)
  # Existing values should NOT be overwritten - byte-identical legacy behaviour
  expect_equal(diag$ess, 42)
  expect_equal(diag$weight_cv, 0.5)
  expect_equal(diag$r_squared, 0.1)
  # But ess_ratio and max_to_mean were missing, so they get filled in
  expect_true(!is.null(diag$ess_ratio))
  expect_true(!is.null(diag$max_to_mean))
})

test_that(".weights_gps matches calculate_gps_weights() byte-for-byte", {
  fx <- .toy_weights_fixture()
  ref <- calculate_gps_weights(fx$mu_S, fx$dat[, c("Z1", "Z2")])
  new <- fssm:::.weights_gps(fx$mu_S, fx$dat[, c("Z1", "Z2")])
  expect_equal(new$weights, ref$weights)
  expect_identical(new$method, "gps")
  expect_identical(new$estimand, "ATE")
})

test_that(".weights_binary_ipw matches calculate_binary_weights() byte-for-byte", {
  fx <- .toy_weights_fixture()
  ref <- calculate_binary_weights(fx$X, fx$T_X, fx$dat[, c("Z1", "Z2")])
  new <- fssm:::.weights_binary_ipw(fx$X, fx$T_X, fx$dat[, c("Z1", "Z2")])
  expect_equal(new$weights, ref$weights)
  expect_identical(new$method, "binary")
  expect_identical(new$estimand, "ATE")
})
