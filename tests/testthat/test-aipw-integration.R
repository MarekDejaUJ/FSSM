test_that("fssm(method = 'aipw') runs end-to-end", {
  fx <- .tam_raw_fixture()
  res <- suppressWarnings(
    fssm(
      input = fx,
      target_construct = "Technology_Use",
      method = "aipw",
      confounders = c("Age", "Gender"),
      nca_rep = 50
    )
  )

  expect_s3_class(res, "fssm")
  expect_identical(res$method, "aipw")
  expect_identical(res$estimand, "ATE")
  expect_equal(nrow(res$se), length(res$predictors) * 4)
  expect_true(all(res$se$method == "aipw_if"))
  expect_true(length(res$outcome_diagnostics) == length(res$predictors))

  printed <- capture.output(print(res))
  expect_true(any(grepl("ATE \\(doubly robust\\)", printed)))
  checked <- capture.output(invisible(check_fssm(res)))
  expect_true(any(grepl("OUTCOME MODEL DIAGNOSTICS", checked)))
})

test_that("AIPW supports formula and named-list outcome model overrides", {
  fx <- .tam_raw_fixture()
  res_formula <- suppressWarnings(
    fssm(
      input = fx,
      target_construct = "Technology_Use",
      method = "aipw",
      confounders = c("Age", "Gender"),
      outcome_model = ~ Age + Gender,
      nca_rep = 50
    )
  )
  expect_s3_class(res_formula, "fssm")

  named_models <- stats::setNames(
    rep(list(~ Age + Gender), length(res_formula$predictors)),
    res_formula$predictors
  )
  res_named <- suppressWarnings(
    fssm(
      input = fx,
      target_construct = "Technology_Use",
      method = "aipw",
      confounders = c("Age", "Gender"),
      outcome_model = named_models,
      nca_rep = 50
    )
  )
  expect_s3_class(res_named, "fssm")
  expect_identical(res_named$method, "aipw")
})

test_that("bootstrap_fssm() refits AIPW models and produces CIs", {
  res <- .toy_fssm_result(method = "aipw")
  boot <- bootstrap_fssm(res, R = 12, ci_type = "perc", seed = 51)
  expect_s3_class(boot, "fssm_boot")
  expect_equal(dim(boot$boot_claims)[1], 12)
  expect_true(all(c("alpha", "epsilon", "delta", "beta") %in%
                    dimnames(boot$boot_claims)[[2]]))
  expect_true(all(c("lower", "upper") %in% names(boot$ci)))
})
