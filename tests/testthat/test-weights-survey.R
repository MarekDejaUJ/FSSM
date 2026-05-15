test_that("post-stratification matches known population proportions", {
  dat <- data.frame(
    Role = c("student", "student", "faculty", "faculty", "faculty"),
    Z1 = seq_len(5)
  )
  pm <- list(
    sample = list(~Role),
    population = list(data.frame(Role = c("student", "faculty"),
                                 Freq = c(0.80, 0.20)))
  )

  w <- compute_fssm_weights(
    X_star = seq_len(nrow(dat)),
    T_X = 3,
    data = dat,
    confounders = NULL,
    method = "poststrat",
    population_margins = pm
  )

  expect_identical(w$method, "poststrat")
  expect_identical(w$estimand, "POP")
  expect_equal(sum(w$weights), 1, tolerance = 1e-12)
  expect_equal(unname(tapply(w$weights, dat$Role, sum)["student"]),
               0.80, tolerance = 1e-8)
  expect_equal(unname(tapply(w$weights, dat$Role, sum)["faculty"]),
               0.20, tolerance = 1e-8)
  expect_lt(w$diagnostics$max_margin_diff, 1e-8)
})

test_that("survey methods validate population_margins", {
  dat <- data.frame(Role = c("a", "b", "b"), Z1 = 1:3)
  expect_error(
    compute_fssm_weights(
      X_star = 1:3, T_X = 2, data = dat, confounders = NULL,
      method = "poststrat"
    ),
    "requires population_margins"
  )
  expect_error(
    compute_fssm_weights(
      X_star = 1:3, T_X = 2, data = dat, confounders = NULL,
      method = "poststrat", population_margins = list(sample = list(~Role))
    ),
    "sample.*population"
  )
  expect_error(
    compute_fssm_weights(
      X_star = 1:3, T_X = 2, data = dat, confounders = NULL,
      method = "poststrat",
      population_margins = list(
        sample = list(~Missing),
        population = list(data.frame(Missing = c("a", "b"), Freq = c(1, 1)))
      )
    ),
    "not found"
  )
})

test_that("base_weights validation is enforced", {
  dat <- data.frame(Role = c("a", "b", "b"), Z1 = 1:3)
  pm <- list(
    sample = list(~Role),
    population = list(data.frame(Role = c("a", "b"), Freq = c(1, 1)))
  )
  expect_error(
    compute_fssm_weights(
      X_star = 1:3, T_X = 2, data = dat, confounders = NULL,
      method = "poststrat", population_margins = pm,
      base_weights = c(1, 1)
    ),
    "base_weights"
  )
})

test_that("post-stratification warns for population strata absent from sample", {
  dat <- data.frame(Role = c("a", "a", "b", "b"), Z1 = 1:4)
  pm <- list(
    sample = list(~Role),
    population = list(data.frame(Role = c("a", "b", "c"),
                                 Freq = c(0.3, 0.3, 0.4)))
  )
  expect_warning(
    w <- compute_fssm_weights(
      X_star = 1:4, T_X = 2, data = dat, confounders = NULL,
      method = "poststrat", population_margins = pm
    ),
    "absent from sample"
  )
  expect_equal(sum(w$weights), 1, tolerance = 1e-12)
  expect_equal(w$diagnostics$n_population_strata_absent_from_sample, 1)
})

test_that("raking matches known margins when survey is installed", {
  skip_if_not_installed("survey")
  dat <- data.frame(
    Role = c("student", "student", "faculty", "faculty", "faculty", "student"),
    Discipline = c("A", "B", "A", "B", "B", "A")
  )
  pm <- list(
    sample = list(~Role, ~Discipline),
    population = list(
      data.frame(Role = c("student", "faculty"), Freq = c(0.60, 0.40)),
      data.frame(Discipline = c("A", "B"), Freq = c(0.50, 0.50))
    )
  )
  w <- compute_fssm_weights(
    X_star = seq_len(nrow(dat)),
    T_X = 3,
    data = dat,
    confounders = NULL,
    method = "raking",
    population_margins = pm
  )
  expect_identical(w$method, "raking")
  expect_identical(w$estimand, "POP")
  expect_equal(sum(w$weights), 1, tolerance = 1e-12)
  expect_lt(w$diagnostics$max_margin_diff, 0.02)
})
