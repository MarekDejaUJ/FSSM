.dashboard_fixture <- function(route = c("A", "B")) {
  route <- match.arg(route)
  x <- .toy_fssm_result()
  n <- nrow(x$results)

  x$results$Importance <- if (identical(route, "A")) c(0.42, 0.28) else rep(NA_real_, n)
  x$results$Performance <- c(72, 68)
  x$results$NCA_d <- c(0.24, 0.31)
  x$results$NCA_p_value <- c(0.01, 0.03)
  x$results$Bottleneck_Level <- c(55, 50)
  x$results$Fail_Percentage <- c(18, 22)
  x$results$Violation_Mass <- c(0.015, 0.025)
  x$results$Discriminative_Power <- c(65, 70)
  x$results$Typical_Suff_Supported <- c(FALSE, FALSE)
  x$results$Typical_Nec_Supported <- c(TRUE, FALSE)
  x$results$Prob_Suff_Supported <- c(TRUE, TRUE)
  x$results$Prob_Nec_Supported <- c(FALSE, TRUE)
  x$estimand <- "ATE"

  for (pred in x$predictors) {
    x$weight_diagnostics[[pred]]$ess <- 72
    x$weight_diagnostics[[pred]]$max_smd <- 0.03
  }

  y <- seq(0, 100, by = 10)
  x$bottleneck_full <- data.frame(
    Y = y,
    X1 = pmin(100, pmax(0, y * 0.65)),
    X2 = pmin(100, pmax(0, y * 0.72)),
    check.names = FALSE
  )
  x
}

.dashboard_boot_fixture <- function(x) {
  ci <- do.call(rbind, lapply(x$predictors, function(pred) {
    data.frame(
      predictor = pred,
      claim = c("alpha", "epsilon", "delta", "beta"),
      estimate = c(
        x$claims[[pred]]$fuzzy$alpha,
        x$claims[[pred]]$fuzzy$epsilon,
        x$claims[[pred]]$fuzzy$delta,
        x$claims[[pred]]$fuzzy$beta
      ),
      lower = c(0.55, 0.04, 0.08, 0.10),
      upper = c(0.85, 0.18, 0.28, 0.30),
      ci_type = "perc",
      ci_level = 0.95,
      stringsAsFactors = FALSE
    )
  }))
  structure(list(ci = ci), class = "fssm_boot")
}

test_that("dashboard renders for Route A and includes method metadata", {
  testthat::skip_if_not_installed("patchwork")

  x <- .dashboard_fixture("A")
  p <- plot_dashboard(x)

  expect_true(inherits(p, "patchwork"))
  expect_match(p$patches$annotation$title, "Estimand: ATE", fixed = TRUE)
  expect_match(p$patches$annotation$subtitle, "Method: none", fixed = TRUE)
  expect_equal(p$patches$layout$guides, "collect")
})

test_that("dashboard renders for Route B without Importance", {
  testthat::skip_if_not_installed("patchwork")

  x <- .dashboard_fixture("B")
  p <- plot_dashboard(x)

  expect_true(inherits(p, "patchwork"))
  expect_false(fssm:::.has_route_a_importance(x))
})

test_that("dashboard renders across weighting method labels", {
  testthat::skip_if_not_installed("patchwork")

  methods <- c("none", "gps", "binary", "ipw", "sipw", "overlap",
               "matching", "ebal", "cbps")

  for (method in methods) {
    x <- .dashboard_fixture("A")
    x$method <- method
    x$weighting_method <- method
    x$estimand <- switch(method,
      overlap = "ATO",
      matching = "ATT",
      none = NA_character_,
      "ATE"
    )
    expect_true(inherits(plot_dashboard(x), "patchwork"))
  }
})

test_that("dashboard Route A IPMA uses NCA_d as bubble size", {
  x <- .dashboard_fixture("A")
  p <- plot.fssm(
    x,
    x_axis = "importance",
    y_axis = "performance",
    bubble_size = "nca_d",
    color_by = "necessity"
  )

  scale_names <- vapply(p$scales$scales, function(scale) {
    if (is.null(scale$name)) "" else scale$name
  }, character(1))
  expect_true("NCA Effect Size" %in% scale_names)
})

test_that("claims heatmap adds CI bars only when bootstrap output is supplied", {
  x <- .dashboard_fixture("A")
  p_plain <- plot_claims_comparison(x, type = "heatmap")
  p_boot <- plot_claims_comparison(x, type = "heatmap", boot = .dashboard_boot_fixture(x))

  plain_geoms <- vapply(p_plain$layers, function(layer) class(layer$geom)[1], character(1))
  boot_geoms <- vapply(p_boot$layers, function(layer) class(layer$geom)[1], character(1))

  expect_false("GeomSegment" %in% plain_geoms)
  expect_true("GeomSegment" %in% boot_geoms)
})

test_that("dashboard exports at standard publication widths", {
  testthat::skip_if_not_installed("patchwork")

  x <- .dashboard_fixture("A")
  p <- plot_dashboard(x, boot = .dashboard_boot_fixture(x))
  narrow <- tempfile(fileext = ".pdf")
  wide <- tempfile(fileext = ".pdf")

  expect_silent(ggplot2::ggsave(narrow, p, width = 3.5, height = 5, units = "in"))
  expect_silent(ggplot2::ggsave(wide, p, width = 7, height = 5, units = "in"))
  expect_true(file.exists(narrow))
  expect_true(file.exists(wide))
})
