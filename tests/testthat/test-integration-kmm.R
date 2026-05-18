test_that("fssm(method = 'kmm') runs end-to-end", {
  skip_if_not_installed("quadprog")
  fx <- .tam_raw_fixture()
  res <- suppressWarnings(
    fssm(
      input = fx,
      target_construct = "Technology_Use",
      method = "kmm",
      confounders = c("Age", "Gender"),
      nca_rep = 50
    )
  )

  expect_s3_class(res, "fssm")
  expect_identical(res$method, "kmm")
  expect_identical(res$estimand, "ATE")
  expect_true(all(vapply(res$weight_diagnostics, function(d) {
    isTRUE(d$method == "kmm") &&
      is.finite(d$mmd_pre) &&
      is.finite(d$mmd_post)
  }, logical(1))))
  expect_true(all(res$results$Fuzzy_Alpha >= 0 & res$results$Fuzzy_Alpha <= 1))
  expect_true(all(res$results$Fuzzy_Epsilon >= 0 & res$results$Fuzzy_Epsilon <= 1))
  expect_true(all(res$results$Fuzzy_Beta >= 0 & res$results$Fuzzy_Beta <= 1))

  checked <- capture.output(invisible(check_fssm(res)))
  expect_true(any(grepl("MMD \\(pre/post-weighting\\)", checked)))
})

test_that("KMM claims differ from uniform weights", {
  skip_if_not_installed("quadprog")
  base <- .toy_fssm_result(method = "none")
  res <- .toy_fssm_result(method = "kmm")

  same <- isTRUE(all.equal(base$results$Fuzzy_Alpha, res$results$Fuzzy_Alpha))
  expect_false(same)
})

test_that("bootstrap_fssm() and positivity diagnostics support KMM", {
  skip_if_not_installed("quadprog")
  res <- .toy_fssm_result(method = "kmm")
  boot <- bootstrap_fssm(res, R = 8, ci_type = "perc", seed = 71)
  pos <- check_positivity(res)

  expect_s3_class(boot, "fssm_boot")
  expect_equal(dim(boot$boot_claims)[1], 8)
  expect_s3_class(pos, "fssm_positivity")
  expect_true("kernel_weights" %in% names(pos))
  expect_equal(nrow(pos$kernel_weights), length(res$predictors))
  expect_true(all(pos$kernel_weights$near_zero_weight_prop >= 0 &
                    pos$kernel_weights$near_zero_weight_prop <= 1))
})
