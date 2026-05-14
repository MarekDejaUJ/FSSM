# ==============================================================================
# Phase 1 backward-compatibility: the legacy `weighting` argument must still
# work and produce identical numeric output to the new `method` argument.
# ==============================================================================

test_that("fssm(weighting = 'gps') emits a deprecation warning and works", {
  fx <- .tam_raw_fixture()
  got_dep <- FALSE
  res <- withCallingHandlers(
    fssm(
      input = fx, target_construct = "Technology_Use",
      weighting = "gps", confounders = c("Age", "Gender"),
      nca_rep = 50
    ),
    warning = function(w) {
      if (grepl("deprecated", conditionMessage(w), ignore.case = TRUE)) {
        got_dep <<- TRUE
        invokeRestart("muffleWarning")
      }
    }
  )
  expect_true(got_dep)
  expect_s3_class(res, "fssm")
  expect_identical(res$method, "gps")
  expect_identical(res$estimand, "ATE")
})

test_that("fssm(weighting = 'binary') emits deprecation warning and works", {
  fx <- .tam_raw_fixture()
  got_dep <- FALSE
  res <- withCallingHandlers(
    fssm(
      input = fx, target_construct = "Technology_Use",
      weighting = "binary", confounders = c("Age", "Gender"),
      nca_rep = 50
    ),
    warning = function(w) {
      if (grepl("deprecated", conditionMessage(w), ignore.case = TRUE)) {
        got_dep <<- TRUE
        invokeRestart("muffleWarning")
      }
    }
  )
  expect_true(got_dep)
  expect_identical(res$method, "binary")
  expect_identical(res$estimand, "ATE")
})

test_that("legacy weighting='gps' produces identical claims to method='gps'", {
  fx <- .tam_raw_fixture()
  r_new <- fssm(
    input = fx, target_construct = "Technology_Use",
    method = "gps", confounders = c("Age", "Gender"),
    nca_rep = 50
  )
  r_old <- suppressWarnings(
    fssm(
      input = fx, target_construct = "Technology_Use",
      weighting = "gps", confounders = c("Age", "Gender"),
      nca_rep = 50
    )
  )
  expect_equal(r_new$results$Fuzzy_Alpha,   r_old$results$Fuzzy_Alpha)
  expect_equal(r_new$results$Fuzzy_Beta,    r_old$results$Fuzzy_Beta)
  expect_equal(r_new$results$Fuzzy_Delta,   r_old$results$Fuzzy_Delta)
  expect_equal(r_new$results$Fuzzy_Epsilon, r_old$results$Fuzzy_Epsilon)
})

test_that("supplying both method and weighting is an error", {
  fx <- .tam_raw_fixture()
  expect_error(
    fssm(
      input = fx, target_construct = "Technology_Use",
      method = "binary", weighting = "gps",
      confounders = c("Age", "Gender"),
      nca_rep = 50
    ),
    "either"
  )
})

test_that("fssm() output includes estimand field; print.fssm shows it", {
  fx <- .tam_raw_fixture()
  res <- fssm(
    input = fx, target_construct = "Technology_Use",
    method = "gps", confounders = c("Age", "Gender"),
    nca_rep = 50
  )
  expect_true("estimand" %in% names(res))
  expect_identical(res$estimand, "ATE")

  out <- capture.output(print(res))
  expect_true(any(grepl("Estimand:", out)))
})

test_that("fssm(method = 'none') produces uniform weights and NA estimand", {
  fx <- .tam_raw_fixture()
  res <- fssm(
    input = fx, target_construct = "Technology_Use",
    method = "none", nca_rep = 50
  )
  expect_identical(res$method, "none")
  expect_true(is.na(res$estimand))
  # All per-predictor weight vectors are uniform 1/n.
  n <- nrow(res$data_rescaled)
  for (pred in res$predictors) {
    expect_equal(res$weights[[pred]], rep(1 / n, n))
  }
})
