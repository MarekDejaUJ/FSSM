# ==============================================================================
# Phase 2 integration: end-to-end fssm() runs for each new weighting method.
# Validates that the dispatcher and the predictor loop play nicely together
# under realistic data, and that the four claims stay finite and in [0, 1].
# ==============================================================================

WI_METHODS <- c("ipw", "sipw", "overlap", "matching", "ebal", "cbps")

test_that("fssm() runs end-to-end for every WeightIt method on tam_data", {
  skip_if_not_installed("WeightIt")
  skip_if_not_installed("cobalt")
  fx <- .tam_raw_fixture()

  for (m in WI_METHODS) {
    res <- suppressWarnings(
      fssm(
        input            = fx,
        target_construct = "Technology_Use",
        method           = m,
        confounders      = c("Age", "Gender"),
        nca_rep          = 50
      )
    )
    expect_s3_class(res, "fssm")
    expect_identical(res$method, m, info = m)
    expect_false(is.null(res$estimand), info = m)

    # All four fuzzy claims should be finite and in [0, 1] for every predictor.
    for (claim in c("Fuzzy_Alpha", "Fuzzy_Epsilon", "Fuzzy_Beta")) {
      vals <- res$results[[claim]]
      expect_true(all(is.finite(vals)), info = paste(m, claim))
      expect_true(all(vals >= 0 - 1e-10 & vals <= 1 + 1e-10),
                  info = paste(m, claim))
    }
    # delta = alpha - beta lives in [-1, 1]
    expect_true(all(is.finite(res$results$Fuzzy_Delta)), info = m)
    expect_true(all(res$results$Fuzzy_Delta >= -1 - 1e-10 &
                      res$results$Fuzzy_Delta <= 1 + 1e-10), info = m)
  }
})

test_that("WeightIt methods produce claims that differ from uniform-weighted", {
  skip_if_not_installed("WeightIt")
  fx <- .tam_raw_fixture()

  base <- fssm(input = fx, target_construct = "Technology_Use",
               method = "none", nca_rep = 50)

  # Pick three diverse methods to keep the test fast.
  for (m in c("ipw", "overlap", "ebal")) {
    res <- suppressWarnings(
      fssm(input = fx, target_construct = "Technology_Use",
           method = m, confounders = c("Age", "Gender"),
           nca_rep = 50)
    )
    # Claims differ from uniform somewhere (otherwise the weights aren't doing
    # anything). Allow some predictors to match by chance, but not all four
    # fuzzy alphas at once.
    same <- isTRUE(all.equal(base$results$Fuzzy_Alpha, res$results$Fuzzy_Alpha))
    expect_false(same, info = m)
  }
})

test_that("estimand on the fssm object reflects the WeightIt method", {
  skip_if_not_installed("WeightIt")
  fx <- .tam_raw_fixture()
  estimands <- list(
    ipw = "ATE", sipw = "ATE", overlap = "ATO",
    matching = "ATT", ebal = "ATE", cbps = "ATE"
  )
  for (m in names(estimands)) {
    res <- suppressWarnings(
      fssm(input = fx, target_construct = "Technology_Use",
           method = m, confounders = c("Age", "Gender"), nca_rep = 50)
    )
    expect_identical(res$estimand, estimands[[m]], info = m)
  }
})

test_that("ebal with estimand = 'ATT' is reflected in fssm output", {
  skip_if_not_installed("WeightIt")
  fx <- .tam_raw_fixture()
  res <- suppressWarnings(
    fssm(input = fx, target_construct = "Technology_Use",
         method = "ebal", estimand = "ATT",
         confounders = c("Age", "Gender"), nca_rep = 50)
  )
  expect_identical(res$method, "ebal")
  expect_identical(res$estimand, "ATT")
})

test_that("check_fssm() prints balance diagnostics for WeightIt methods", {
  skip_if_not_installed("WeightIt")
  skip_if_not_installed("cobalt")
  fx <- .tam_raw_fixture()
  res <- suppressWarnings(
    fssm(input = fx, target_construct = "Technology_Use",
         method = "ebal", confounders = c("Age", "Gender"), nca_rep = 50)
  )
  out <- capture.output(invisible(check_fssm(res)))
  # The new balance table should mention SMD somewhere.
  expect_true(any(grepl("SMD|Balance|smd", out, ignore.case = TRUE)))
})
