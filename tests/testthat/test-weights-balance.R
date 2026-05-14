# ==============================================================================
# Phase 2: cobalt-based balance diagnostics surfaced by the weight dispatcher.
# ==============================================================================

test_that("balance diagnostics are populated for WeightIt methods", {
  skip_if_not_installed("WeightIt")
  skip_if_not_installed("cobalt")
  fx <- .toy_weights_fixture()

  for (m in c("ipw", "sipw", "overlap", "matching", "ebal", "cbps")) {
    w <- compute_fssm_weights(
      X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
      data = fx$dat, confounders = c("Z1", "Z2"), method = m
    )
    expect_true(!is.null(w$diagnostics$balance_smd_weighted), info = m)
    expect_true(!is.null(w$diagnostics$balance_smd_unweighted), info = m)
    expect_true(is.finite(w$diagnostics$max_smd), info = m)
    # Unweighted absolute SMDs should be >= 0.
    expect_true(all(w$diagnostics$balance_smd_unweighted >= 0,
                    na.rm = TRUE), info = m)
  }
})

test_that("entropy balancing achieves near-zero max SMD on the toy fixture", {
  skip_if_not_installed("WeightIt")
  skip_if_not_installed("cobalt")
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "ebal"
  )
  # Entropy balancing solves the moment-balance optimisation exactly, so the
  # weighted max |SMD| should be effectively zero.
  expect_lt(w$diagnostics$max_smd, 1e-3)
})

test_that("overlap weighting beats no weighting on the toy fixture", {
  skip_if_not_installed("WeightIt")
  skip_if_not_installed("cobalt")
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "overlap"
  )
  smd_un <- w$diagnostics$balance_smd_unweighted
  smd_ad <- w$diagnostics$balance_smd_weighted
  expect_true(max(smd_ad, na.rm = TRUE) <= max(smd_un, na.rm = TRUE))
})

test_that("ipw improves on the worst pre-weighting SMD", {
  skip_if_not_installed("WeightIt")
  skip_if_not_installed("cobalt")
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "ipw"
  )
  smd_un <- w$diagnostics$balance_smd_unweighted
  smd_ad <- w$diagnostics$balance_smd_weighted
  expect_lt(max(smd_ad, na.rm = TRUE), max(smd_un, na.rm = TRUE) + 1e-6)
})

test_that(".balance_diagnostics degrades gracefully when cobalt is missing", {
  # We can't easily 'uninstall' cobalt for a single test; instead make sure
  # the helper has explicit NULL/NA branches for the no-cobalt case and that
  # they're reachable via direct call with a contrived non-weightit input.
  fake <- list()  # not a weightit object
  res <- fssm:::.balance_diagnostics(fake,
                                     stats::as.formula("y ~ x"),
                                     data.frame(y = 1:2, x = 1:2))
  expect_true(is.list(res))
  expect_true(all(c("smd_un", "smd_adj", "max_smd", "table") %in% names(res)))
})

test_that("balance_table is a data.frame when cobalt succeeds", {
  skip_if_not_installed("WeightIt")
  skip_if_not_installed("cobalt")
  fx <- .toy_weights_fixture()
  w <- compute_fssm_weights(
    X_star = fx$X, mu_S = fx$mu_S, T_X = fx$T_X,
    data = fx$dat, confounders = c("Z1", "Z2"), method = "ipw"
  )
  expect_s3_class(w$diagnostics$balance_table, "data.frame")
  expect_true(nrow(w$diagnostics$balance_table) >= 1)
})
