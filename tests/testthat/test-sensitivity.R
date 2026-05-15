test_that("sensitivity_threshold returns long-form claim grid", {
  res <- .toy_fssm_result()
  sens <- sensitivity_threshold(res, T_Y_grid = c(70, 75, 80))

  expect_s3_class(sens, "fssm_sensitivity")
  expect_true(all(c("predictor", "claim", "T_Y", "estimate") %in%
                    names(sens$results)))
  expect_equal(nrow(sens$results), length(res$predictors) * 4 * 3)
  bounded <- sens$results[sens$results$claim != "delta", ]
  delta <- sens$results[sens$results$claim == "delta", ]
  expect_true(all(bounded$estimate >= 0 - 1e-10 &
                    bounded$estimate <= 1 + 1e-10))
  expect_true(all(delta$estimate >= -1 - 1e-10 &
                    delta$estimate <= 1 + 1e-10))
})

test_that("different thresholds can change claim estimates", {
  res <- .toy_fssm_result()
  sens <- sensitivity_threshold(res, T_Y_grid = c(65, 90))
  wide <- reshape(
    sens$results[sens$results$predictor == "X1" & sens$results$claim == "alpha", ],
    idvar = c("predictor", "claim"),
    timevar = "T_Y",
    direction = "wide"
  )

  expect_false(isTRUE(all.equal(wide$estimate.65, wide$estimate.90)))
})

test_that("plot_sensitivity returns a ggplot", {
  res <- .toy_fssm_result()
  sens <- sensitivity_threshold(res, T_Y_grid = c(70, 75, 80))

  expect_s3_class(plot_sensitivity(sens), "ggplot")
})
