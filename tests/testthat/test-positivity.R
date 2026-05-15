test_that("check_positivity returns summaries for propensity methods", {
  skip_if_not_installed("WeightIt")
  res <- .toy_fssm_result(method = "ipw")
  pos <- check_positivity(res)

  expect_s3_class(pos, "fssm_positivity")
  expect_true(all(c("summaries", "extreme", "overlap") %in% names(pos)))
  expect_true(nrow(pos$summaries) > 0)
  expect_true(all(pos$summaries$min >= 0 & pos$summaries$max <= 1))
  expect_true(all(pos$extreme$prop_extreme >= 0 & pos$extreme$prop_extreme <= 1))
})

test_that("check_positivity handles method none gracefully", {
  res <- .toy_fssm_result(method = "none")
  pos <- check_positivity(res)

  expect_s3_class(pos, "fssm_positivity")
  expect_equal(nrow(pos$summaries), 0)
  expect_match(pos$message, "propensity scores not available")
})

test_that("plot_positivity returns ggplot objects", {
  skip_if_not_installed("WeightIt")
  res_ipw <- .toy_fssm_result(method = "ipw")
  res_none <- .toy_fssm_result(method = "none")

  expect_s3_class(plot_positivity(res_ipw), "ggplot")
  expect_s3_class(plot_positivity(res_none), "ggplot")
})
