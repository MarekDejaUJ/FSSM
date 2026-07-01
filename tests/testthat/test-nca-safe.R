test_that(".fssm_prepare_nca_data coerces character to numeric", {
  d <- data.frame(x = c("1", "2", "3"), y = c("10", "20", "30"),
                  stringsAsFactors = FALSE)
  out <- fssm:::.fssm_prepare_nca_data(d, "x", "y")
  expect_true(is.numeric(out$x))
  expect_true(is.numeric(out$y))
  expect_equal(nrow(out), 3L)
})

test_that(".fssm_prepare_nca_data drops NA and Inf rows", {
  d <- data.frame(x = c(1, NA, Inf, 4), y = c(10, 20, 30, 40))
  out <- fssm:::.fssm_prepare_nca_data(d, "x", "y")
  expect_equal(nrow(out), 2L)
  expect_equal(out$x, c(1, 4))
})

test_that(".fssm_prepare_nca_data errors when no finite rows remain", {
  d <- data.frame(x = c(NA, Inf), y = c(NA, NA))
  expect_error(
    fssm:::.fssm_prepare_nca_data(d, "x", "y"),
    "no complete finite rows"
  )
})

test_that(".fssm_unique_nca_geometry deduplicates exact rows", {
  d <- data.frame(x = c(1, 1, 2, 3), y = c(10, 10, 20, 30))
  out <- fssm:::.fssm_unique_nca_geometry(d, "x", "y")
  expect_equal(nrow(out), 3L)
  expect_equal(sort(out$x), c(1, 2, 3))
})

test_that(".fssm_jitter_nca_ties produces symmetric offsets (mean ~ 0)", {
  d <- data.frame(x = c(1, 1, 1, 2, 2), y = c(5, 5, 5, 6, 6))
  out <- fssm:::.fssm_jitter_nca_ties(d, cols = c("x", "y"))
  expect_equal(mean(out$x - d$x), 0, tolerance = 1e-12)
  expect_equal(mean(out$y - d$y), 0, tolerance = 1e-12)
  # Values that appear more than once must be offset; unique values unchanged
  expect_true(any(out$x != d$x))
  expect_true(any(out$y != d$y))
})

test_that(".fssm_safe_nca_analysis returns ok=TRUE on healthy data", {
  skip_if_not_installed("NCA")
  d <- data.frame(
    x = c(10, 20, 30, 40, 50, 60, 70, 80, 90, 100),
    y = c(15, 25, 35, 45, 55, 65, 75, 85, 90, 95)
  )
  res <- fssm:::.fssm_safe_nca_analysis(d, x = "x", y = "y",
                                         ceilings = "ce_fdh", corner = 1,
                                         test.rep = 0, steps = 5,
                                         context = "test")
  expect_true(res$ok)
  expect_equal(res$attempt, "full")
  expect_equal(res$context, "test")
  expect_equal(res$n_original, 10L)
  expect_false(is.null(res$result))
})

test_that(".fssm_safe_nca_analysis retries on unique when full fails", {
  skip_if_not_installed("NCA")
  skip_if_not_installed("mockery")
  d <- data.frame(
    x = c(10, 20, 30, 40, 50),
    y = c(15, 25, 35, 45, 55)
  )
  call_count <- 0L
  mock_nca <- function(data, ...) {
    call_count <<- call_count + 1L
    if (call_count == 1L) stop("simulated full-attempt failure")
    NCA::nca_analysis(data = data, ...)
  }
  local_safe <- fssm:::.fssm_safe_nca_analysis
  mockery::stub(local_safe, "NCA::nca_analysis", mock_nca)
  res <- local_safe(d, x = "x", y = "y",
                    ceilings = "ce_fdh", corner = 1,
                    test.rep = 0, steps = 5,
                    context = "retry_test")
  expect_true(res$ok)
  expect_equal(res$attempt, "unique")
  expect_true(length(res$errors) >= 1L)
})

test_that("fssm() returns valid fssm object with nca_errors/nca_warnings when NCA always fails", {
  skip_if_not_installed("mockery")
  fx <- .tam_raw_fixture()
  fail_engine <- function(score_data, predictors, target_construct, target_level,
                          necessity_engine = "NCA", ...) {
    bottlenecks <- stats::setNames(
      as.list(rep(target_level, length(predictors))),
      predictors
    )
    fail_counts <- stats::setNames(
      as.list(rep(0L, length(predictors))),
      predictors
    )
    fail_pcts <- stats::setNames(
      as.list(rep(0, length(predictors))),
      predictors
    )
    list(
      nca_results = list(
        nca_stats = data.frame(
          Construct = predictors,
          NCA_d = NA_real_,
          NCA_p_value = NA_real_,
          Is_Necessary = FALSE,
          stringsAsFactors = FALSE
        ),
        bottleneck_levels = bottlenecks,
        bottleneck_fail_counts = fail_counts,
        bottleneck_fail_pcts = fail_pcts,
        bottleneck_full = NULL,
        nca_full = list(),
        engine = necessity_engine
      ),
      nca_errors = list(
        significance = list(full = "simulated NCA failure"),
        full_bottleneck = list(full = "simulated NCA failure")
      ),
      nca_warnings = "simulated NCA failure"
    )
  }
  mockery::stub(fssm, ".fssm_run_necessity_engine", fail_engine)
  res <- suppressWarnings(
    fssm(input = fx, target_construct = "Technology_Use",
         method = "none", nca_rep = 0, necessity_engine = "NCA")
  )
  expect_s3_class(res, "fssm")
  expect_true(length(res$nca_errors) >= 1L)
  expect_true(length(res$nca_warnings) >= 1L)
  expect_true("significance" %in% names(res$nca_errors))
  expect_true("full_bottleneck" %in% names(res$nca_errors))
  preds <- res$predictors
  for (p in preds) {
    expect_equal(res$bottleneck_levels[[p]], res$thresholds$target_level,
                 info = paste("bottleneck fallback for", p))
  }
  claims_df <- res$results
  expect_true(all(is.finite(claims_df$Fuzzy_Alpha)))
  expect_true(all(is.finite(claims_df$Fuzzy_Beta)))
  expect_true(all(is.finite(claims_df$Fuzzy_Delta)))
  expect_true(all(is.finite(claims_df$Fuzzy_Epsilon)))
})
