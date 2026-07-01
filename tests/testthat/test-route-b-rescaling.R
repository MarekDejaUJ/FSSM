test_that("raw theoretical rescaling is invariant to companion rows", {
  syntax <- "
    X =~ x1 + x2;
    Y =~ y1
  "
  scales <- list(
    x1 = c(1, 5),
    x2 = c(1, 7),
    y1 = c(1, 5)
  )
  focal <- data.frame(x1 = 3, x2 = 4, y1 = 4)
  low_high_companions <- data.frame(
    x1 = c(1, 5),
    x2 = c(1, 7),
    y1 = c(1, 5)
  )
  mid_companions <- data.frame(
    x1 = c(2, 2),
    x2 = c(2, 2),
    y1 = c(2, 2)
  )
  dat_a <- rbind(focal, low_high_companions)
  dat_b <- rbind(focal, mid_companions)

  theoretical_a <- suppressMessages(fssm_extract(
    dat_a,
    syntax = syntax,
    scales = scales,
    target_construct = "Y",
    indicator_weighting = "equal"
  ))
  theoretical_b <- suppressMessages(fssm_extract(
    dat_b,
    syntax = syntax,
    scales = scales,
    target_construct = "Y",
    indicator_weighting = "equal"
  ))

  expect_equal(theoretical_a$scores$X[1], theoretical_b$scores$X[1])
  expect_equal(theoretical_a$scores$X[1], 50)
  expect_identical(theoretical_a$metadata$rescaling, "theoretical")
})

test_that("sample_range rescaling remains available but is sample-relative", {
  syntax <- "
    X =~ x1 + x2;
    Y =~ y1
  "
  focal <- data.frame(x1 = 3, x2 = 4, y1 = 4)
  dat_a <- rbind(
    focal,
    data.frame(x1 = c(1, 5), x2 = c(1, 7), y1 = c(1, 5))
  )
  dat_b <- rbind(
    focal,
    data.frame(x1 = c(2, 2), x2 = c(2, 2), y1 = c(2, 2))
  )

  sample_a <- suppressMessages(fssm_extract(
    dat_a,
    syntax = syntax,
    target_construct = "Y",
    indicator_weighting = "equal",
    rescaling = "sample_range"
  ))
  sample_b <- suppressMessages(fssm_extract(
    dat_b,
    syntax = syntax,
    target_construct = "Y",
    indicator_weighting = "equal",
    rescaling = "sample_range"
  ))

  expect_false(isTRUE(all.equal(sample_a$scores$X[1], sample_b$scores$X[1])))
  expect_identical(sample_a$metadata$rescaling, "sample_range")
})

test_that("raw theoretical rescaling requires scales by default", {
  dat <- data.frame(x1 = c(1, 2), x2 = c(2, 3), y1 = c(3, 4))
  syntax <- "X =~ x1 + x2; Y =~ y1"

  expect_error(
    suppressMessages(fssm_extract(
      dat,
      syntax = syntax,
      target_construct = "Y",
      indicator_weighting = "equal"
    )),
    "requires complete `scales`"
  )
})
