test_that("KMM reports missing quadprog clearly", {
  if (requireNamespace("quadprog", quietly = TRUE)) skip("quadprog is installed")
  fx <- .toy_weights_fixture()
  expect_error(
    compute_fssm_weights(
      X_star = fx$X,
      mu_S = fx$mu_S,
      T_X = fx$T_X,
      data = fx$dat,
      confounders = c("Z1", "Z2"),
      method = "kmm"
    ),
    "requires the 'quadprog' package"
  )
})

test_that("KMM returns the dispatcher contract and improves MMD", {
  skip_if_not_installed("quadprog")
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X,
    mu_S = fx$mu_S,
    T_X = fx$T_X,
    data = fx$dat,
    confounders = c("Z1", "Z2"),
    method = "kmm",
    trim = c(0, 1)
  )

  expect_named(
    w,
    c("weights", "method", "estimand", "propensity", "diagnostics", "call"),
    ignore.order = TRUE
  )
  expect_identical(w$method, "kmm")
  expect_identical(w$estimand, "ATE")
  expect_null(w$propensity)
  expect_length(w$weights, fx$n)
  expect_true(all(w$weights >= 0))
  expect_equal(sum(w$weights), 1, tolerance = 1e-12)
  expect_equal(w$diagnostics$raw_weight_sum,
               w$diagnostics$n_complete,
               tolerance = w$diagnostics$n_complete * 0.02)
  expect_gt(w$diagnostics$bandwidth, 0)
  expect_true(is.finite(w$diagnostics$kernel_condition_number))
  expect_lte(w$diagnostics$mmd_post, w$diagnostics$mmd_pre + 1e-8)
})

test_that("KMM supports custom bandwidth and a single confounder", {
  skip_if_not_installed("quadprog")
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X,
    mu_S = fx$mu_S,
    T_X = fx$T_X,
    data = fx$dat,
    confounders = "Z1",
    method = "kmm",
    bandwidth = 2,
    trim = c(0, 1)
  )

  expect_identical(w$method, "kmm")
  expect_equal(w$diagnostics$bandwidth, 2)
  expect_equal(sum(w$weights), 1, tolerance = 1e-12)
})

test_that("KMM all-treated edge case falls back to uniform", {
  fx <- .toy_weights_fixture()
  expect_warning(
    w <- compute_fssm_weights(
      X_star = rep(100, fx$n),
      mu_S = fx$mu_S,
      T_X = fx$T_X,
      data = fx$dat,
      confounders = c("Z1", "Z2"),
      method = "kmm"
    ),
    "extreme imbalance"
  )
  expect_identical(w$method, "none")
  expect_equal(w$weights, rep(1 / fx$n, fx$n))
})
