test_that("fssm() runs end-to-end with post-stratification", {
  fx <- .tam_raw_fixture()
  genders <- sort(unique(as.character(fx$raw_data$Gender)))
  pm <- list(
    sample = list(~Gender),
    population = list(data.frame(Gender = genders,
                                 Freq = rep(1 / length(genders), length(genders))))
  )

  res <- suppressWarnings(
    fssm(
      input = fx,
      target_construct = "Technology_Use",
      method = "poststrat",
      population_margins = pm,
      nca_rep = 50
    )
  )

  expect_s3_class(res, "fssm")
  expect_identical(res$method, "poststrat")
  expect_identical(res$estimand, "POP")
  expect_true(all(vapply(res$weight_diagnostics, function(d) {
    identical(d$method, "poststrat") && is.finite(d$design_effect)
  }, logical(1))))

  printed <- capture.output(print(res))
  expect_true(any(grepl("POP \\(post-stratified by: Gender\\)", printed)))

  checked <- capture.output(invisible(check_fssm(res)))
  expect_true(any(grepl("SURVEY WEIGHT DIAGNOSTICS", checked)))
})

test_that("bootstrap_fssm() works with post-stratification", {
  res <- .toy_fssm_result(method = "none")
  res$method <- "poststrat"
  res$weighting_method <- "poststrat"
  res$estimand <- "POP"
  res$population_margins <- list(
    sample = list(~Z2),
    population = list(data.frame(Z2 = c(0, 1), Freq = c(0.55, 0.45)))
  )
  res$confounders <- character(0)

  boot <- bootstrap_fssm(res, R = 15, ci_type = "perc", seed = 40)
  expect_s3_class(boot, "fssm_boot")
  expect_equal(dim(boot$boot_claims)[1], 15)
  expect_equal(dim(boot$boot_claims)[2], 4)
  expect_equal(dim(boot$boot_claims)[3], length(res$predictors))
})

test_that("WeightIt methods accept base_weights", {
  skip_if_not_installed("WeightIt")
  fx <- .toy_weights_fixture()
  base_weights <- seq(1, 2, length.out = fx$n)
  w <- compute_fssm_weights(
    X_star = fx$X,
    mu_S = fx$mu_S,
    T_X = fx$T_X,
    data = fx$dat,
    confounders = c("Z1", "Z2"),
    method = "ipw",
    base_weights = base_weights
  )
  expect_identical(w$method, "ipw")
  expect_true(isTRUE(w$diagnostics$has_base_weights))
  expect_equal(sum(w$weights), 1, tolerance = 1e-12)
})
