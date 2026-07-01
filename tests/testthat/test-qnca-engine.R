test_that("fssm() defaults to QNCA with pi = 1", {
  fx <- .tam_raw_fixture()
  res <- withr::with_seed(
    101,
    fssm(
      input = fx,
      target_construct = "Technology_Use",
      method = "none",
      nca_rep = 10
    )
  )

  expect_s3_class(res, "fssm")
  expect_identical(res$necessity_engine, "QNCA")
  expect_equal(res$qnca_pi, 1)
  expect_equal(res$necessity_cores, 1L)
  expect_true(all(is.finite(res$results$NCA_d)))
})

test_that("legacy NCA engine remains selectable", {
  skip_if_not_installed("NCA")
  fx <- .tam_raw_fixture()
  res <- suppressWarnings(
    fssm(
      input = fx,
      target_construct = "Technology_Use",
      method = "none",
      nca_rep = 0,
      necessity_engine = "NCA"
    )
  )

  expect_s3_class(res, "fssm")
  expect_identical(res$necessity_engine, "NCA")
  expect_true(is.na(res$qnca_pi))
})

test_that("QNCA p-value is seed-invariant across core counts", {
  withr::local_seed(202)
  x <- runif(80, 0, 100)
  y <- pmin(100, pmax(0, 20 + 0.6 * x + rnorm(80, sd = 18)))

  one_core <- fssm:::qnca(
    x, y,
    pi = 1,
    B = 120,
    scope = c(0, 100, 0, 100),
    seed = 777,
    n_cores = 1,
    chunk_size = 20
  )
  two_cores <- fssm:::qnca(
    x, y,
    pi = 1,
    B = 120,
    scope = c(0, 100, 0, 100),
    seed = 777,
    n_cores = 2,
    chunk_size = 20
  )

  expect_identical(one_core$d_pi, two_cores$d_pi)
  expect_identical(one_core$p_pi, two_cores$p_pi)
})

test_that("QNCA_FORCE_SERIAL overrides requested cores", {
  withr::local_envvar(QNCA_FORCE_SERIAL = "1")
  x <- seq(1, 100, length.out = 40)
  y <- rev(x)
  res <- fssm:::qnca(
    x, y,
    pi = 1,
    B = 5,
    scope = c(0, 100, 0, 100),
    seed = 1,
    n_cores = 2
  )
  expect_equal(res$n_cores, 1L)
})
