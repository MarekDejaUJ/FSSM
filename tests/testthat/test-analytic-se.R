test_that("analytic SEs are populated for fitted FSSM-like objects", {
  res <- .toy_fssm_result()

  expect_true("se" %in% names(res))
  expect_true(all(c("predictor", "claim", "se", "method") %in% names(res$se)))
  expect_equal(nrow(res$se), length(res$predictors) * 4)
  expect_true(all(is.finite(res$se$se)))
  expect_true(all(res$se$se >= 0))
})

test_that("analytic SEs are roughly consistent with bootstrap SEs", {
  res <- .toy_fssm_result()
  boot <- bootstrap_fssm(res, R = 40, seed = 16)
  boot_se <- as.numeric(boot$diagnostics$boot_se["alpha", "X1"])
  analytic <- res$se$se[res$se$predictor == "X1" & res$se$claim == "alpha"]

  expect_true(is.finite(boot_se))
  expect_true(analytic > 0)
  expect_true(boot_se / analytic > 0.25)
  expect_true(boot_se / analytic < 4)
})
