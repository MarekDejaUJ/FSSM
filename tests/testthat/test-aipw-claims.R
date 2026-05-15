test_that("calculate_aipw_claims returns the FSSM claim shape", {
  res <- .toy_fssm_result(method = "aipw")
  cl <- res$claims[[1]]
  expect_named(cl, c("crisp", "fuzzy", "dose_response", "se", "influence",
                     "outcome_diagnostics"))
  expect_true(all(c("alpha", "epsilon", "delta", "beta") %in% names(cl$fuzzy)))
  expect_true(all(is.finite(unlist(cl$fuzzy[c("alpha", "epsilon", "beta")]))))
  expect_true(all(unlist(cl$fuzzy[c("alpha", "epsilon", "beta")]) >= 0))
  expect_true(all(unlist(cl$fuzzy[c("alpha", "epsilon", "beta")]) <= 1))
  expect_true(is.finite(cl$fuzzy$delta))
  expect_true(cl$fuzzy$delta >= -1 && cl$fuzzy$delta <= 1)
})

test_that("AIPW influence-function SEs are positive and finite", {
  res <- .toy_fssm_result(method = "aipw")
  expect_equal(nrow(res$se), length(res$predictors) * 4)
  expect_true(all(res$se$method == "aipw_if"))
  expect_true(all(is.finite(res$se$se)))
  expect_true(all(res$se$se > 0))
})

test_that("AIPW claims remain close to IPW claims on the toy fixture", {
  ipw <- .toy_fssm_result(method = "ipw")
  aipw <- .toy_fssm_result(method = "aipw")
  for (pred in aipw$predictors) {
    expect_lt(abs(aipw$claims[[pred]]$fuzzy$alpha -
                    ipw$claims[[pred]]$fuzzy$alpha), 0.25)
    expect_lt(abs(aipw$claims[[pred]]$fuzzy$beta -
                    ipw$claims[[pred]]$fuzzy$beta), 0.25)
  }
})

test_that("fit_outcome_models accepts formula overrides", {
  fx <- .toy_weights_fixture()
  T_i <- as.integer(fx$X >= fx$T_X)
  fit <- fit_outcome_models(
    mu_Y = pmax(0, pmin(1, fx$mu_S + rnorm(fx$n, sd = 0.05))),
    T_i = T_i,
    data = fx$dat,
    confounders = c("Z1", "Z2"),
    outcome_model = ~ Z1 + Z2
  )
  expect_named(fit$predictions, c("m0_hat", "m1_hat"))
  expect_length(fit$predictions$m0_hat, fx$n)
  expect_length(fit$predictions$m1_hat, fx$n)
})
