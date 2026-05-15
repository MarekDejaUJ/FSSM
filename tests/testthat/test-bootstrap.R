test_that("bootstrap_fssm returns the required fssm_boot contract", {
  res <- .toy_fssm_result()
  boot <- bootstrap_fssm(res, R = 30, ci_type = "perc", seed = 10)

  expect_s3_class(boot, "fssm_boot")
  expect_named(boot, c(
    "claims", "boot_claims", "ci", "claim_correlations", "diagnostics",
    "method", "estimand", "call"
  ))
  expect_equal(dim(boot$boot_claims), c(30, 4, length(res$predictors)))
  expect_equal(dimnames(boot$boot_claims)[[2]], c("alpha", "epsilon", "delta", "beta"))
  expect_true(all(c("predictor", "claim", "lower", "upper", "ci_type", "ci_level") %in%
                    names(boot$ci)))
})

test_that("percentile CIs match manual bootstrap quantiles", {
  res <- .toy_fssm_result()
  boot <- bootstrap_fssm(res, R = 35, ci_type = "perc", ci_level = 0.90, seed = 11)

  row <- boot$ci[boot$ci$predictor == "X1" & boot$ci$claim == "alpha", ]
  manual <- unname(stats::quantile(
    boot$boot_claims[, "alpha", "X1"],
    probs = c(0.05, 0.95),
    na.rm = TRUE
  ))
  expect_equal(c(row$lower, row$upper), manual, tolerance = 1e-10)
})

test_that("BCa CIs are finite and include diagnostics", {
  res <- .toy_fssm_result()
  boot <- bootstrap_fssm(res, R = 30, ci_type = "bca", seed = 12)

  expect_true(all(is.finite(boot$ci$lower)))
  expect_true(all(is.finite(boot$ci$upper)))
  expect_true(is.list(boot$diagnostics))
  expect_true(all(c("n_failures", "failure_rate", "boot_se") %in%
                    names(boot$diagnostics)))
})

test_that("claim correlations are valid correlation matrices when estimable", {
  res <- .toy_fssm_result()
  boot <- bootstrap_fssm(res, R = 30, seed = 13)

  for (mat in boot$claim_correlations) {
    expect_equal(dim(mat), c(4, 4))
    expect_equal(mat, t(mat), tolerance = 1e-10)
    expect_true(all(diag(mat) == 1 | is.na(diag(mat))))
  }
})

test_that("bootstrap_fssm is reproducible with a sequential seed", {
  res <- .toy_fssm_result()
  boot1 <- bootstrap_fssm(res, R = 25, seed = 14)
  boot2 <- bootstrap_fssm(res, R = 25, seed = 14)

  expect_equal(boot1$boot_claims, boot2$boot_claims)
  expect_equal(boot1$ci, boot2$ci)
})

test_that("plot and summary methods for fssm_boot run", {
  res <- .toy_fssm_result()
  boot <- bootstrap_fssm(res, R = 20, seed = 15)

  expect_output(print(boot), "FSSM Bootstrap Inference")
  expect_output(summary(boot), "FSSM Bootstrap Summary")
  expect_s3_class(plot(boot), "ggplot")
})
