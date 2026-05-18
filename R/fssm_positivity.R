#' Check positivity and propensity overlap diagnostics
#'
#' @param fssm_result An object of class `fssm`.
#' @param extreme Numeric vector of length 2. Propensity score cutoffs used to
#'   flag extreme values. Default `c(0.05, 0.95)`.
#'
#' @return An object of class `fssm_positivity` with propensity summaries,
#'   extreme propensity counts, overlap coefficients, and KMM weight sparsity
#'   diagnostics when available.
#' @export
check_positivity <- function(fssm_result, extreme = c(0.05, 0.95)) {
  if (!inherits(fssm_result, "fssm")) {
    stop("check_positivity(): `fssm_result` must be an object of class 'fssm'.",
         call. = FALSE)
  }
  if (!is.numeric(extreme) || length(extreme) != 2L ||
      any(!is.finite(extreme)) || extreme[1] <= 0 || extreme[2] >= 1 ||
      extreme[1] >= extreme[2]) {
    stop("check_positivity(): `extreme` must be two cutoffs inside (0, 1).",
         call. = FALSE)
  }

  rows_summary <- list()
  rows_extreme <- list()
  rows_overlap <- list()
  rows_kernel <- list()
  messages <- character(0)

  for (pred in fssm_result$predictors) {
    kdiag <- fssm_result$weight_diagnostics[[pred]] %||% NULL
    if (!is.null(kdiag) && isTRUE(kdiag$method == "kmm")) {
      rows_kernel[[length(rows_kernel) + 1L]] <- data.frame(
        predictor = pred,
        near_zero_weight_prop = kdiag$near_zero_weight_prop %||% NA_real_,
        mmd_pre = kdiag$mmd_pre %||% NA_real_,
        mmd_post = kdiag$mmd_post %||% NA_real_,
        mmd_reduction = kdiag$mmd_reduction %||% NA_real_,
        stringsAsFactors = FALSE
      )
    }

    ps <- .extract_propensity(fssm_result, pred)
    if (is.null(ps) || all(!is.finite(ps))) {
      messages <- c(messages, paste0(pred, ": propensity scores not available."))
      next
    }

    treatment <- .extract_treatment_indicator(fssm_result, pred)
    ok <- is.finite(ps) & !is.na(treatment)
    ps <- ps[ok]
    treatment <- treatment[ok]
    if (length(ps) == 0L || length(unique(treatment)) < 2L) {
      messages <- c(messages, paste0(pred, ": both treatment groups are required."))
      next
    }

    for (grp in c(0L, 1L)) {
      vals <- ps[treatment == grp]
      qs <- stats::quantile(vals, c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
      rows_summary[[length(rows_summary) + 1L]] <- data.frame(
        predictor = pred,
        treatment = grp,
        n = length(vals),
        min = unname(qs[1]),
        q1 = unname(qs[2]),
        median = unname(qs[3]),
        q3 = unname(qs[4]),
        max = unname(qs[5]),
        stringsAsFactors = FALSE
      )
    }

    n_extreme <- sum(ps < extreme[1] | ps > extreme[2], na.rm = TRUE)
    rows_extreme[[length(rows_extreme) + 1L]] <- data.frame(
      predictor = pred,
      n = length(ps),
      n_extreme = n_extreme,
      prop_extreme = n_extreme / length(ps),
      lower = extreme[1],
      upper = extreme[2],
      stringsAsFactors = FALSE
    )

    rows_overlap[[length(rows_overlap) + 1L]] <- data.frame(
      predictor = pred,
      overlap = .overlap_coefficient(ps[treatment == 1L], ps[treatment == 0L]),
      stringsAsFactors = FALSE
    )
  }

  out <- list(
    summaries = .bind_or_empty(rows_summary, c(
      "predictor", "treatment", "n", "min", "q1", "median", "q3", "max"
    )),
    extreme = .bind_or_empty(rows_extreme, c(
      "predictor", "n", "n_extreme", "prop_extreme", "lower", "upper"
    )),
    overlap = .bind_or_empty(rows_overlap, c("predictor", "overlap")),
    kernel_weights = .bind_or_empty(rows_kernel, c(
      "predictor", "near_zero_weight_prop", "mmd_pre", "mmd_post",
      "mmd_reduction"
    )),
    message = if (length(messages) == 0L) NULL else paste(messages, collapse = " ")
  )
  class(out) <- "fssm_positivity"
  out
}

#' Plot propensity overlap diagnostics
#'
#' @param fssm_result An object of class `fssm`.
#' @param extreme Numeric vector of length 2. Optional vertical reference lines.
#'
#' @return A `ggplot` object.
#' @export
plot_positivity <- function(fssm_result, extreme = c(0.05, 0.95)) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("plot_positivity() requires ggplot2.", call. = FALSE)
  }
  diag <- check_positivity(fssm_result, extreme = extreme)
  df <- .positivity_long_data(fssm_result)

  if (nrow(df) == 0L) {
    msg <- diag$message %||% "No propensity scores available."
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0, y = 0, label = msg, hjust = 0) +
        ggplot2::theme_void() +
        ggplot2::labs(title = "Positivity diagnostics")
    )
  }

  ggplot2::ggplot(df, ggplot2::aes(x = .data$propensity,
                                   colour = .data$treatment,
                                   fill = .data$treatment)) +
    ggplot2::geom_density(alpha = 0.25, na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = extreme, linetype = "dashed",
                        colour = "grey40") +
    ggplot2::facet_wrap(~ predictor, scales = "free_y") +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Propensity overlap diagnostics",
      x = "Propensity score",
      y = "Density",
      colour = "Treatment",
      fill = "Treatment"
    )
}

#' @export
print.fssm_positivity <- function(x, digits = 3, ...) {
  cat("\nFSSM Positivity Diagnostics\n")
  cat("---------------------------\n")
  if (!is.null(x$message)) cat(x$message, "\n\n")
  if (nrow(x$summaries) > 0L) {
    cat("Propensity summaries by treatment group:\n")
    print(round_df(x$summaries, digits), row.names = FALSE)
    cat("\n")
  }
  if (nrow(x$extreme) > 0L) {
    cat("Extreme propensity counts:\n")
    print(round_df(x$extreme, digits), row.names = FALSE)
    cat("\n")
  }
  if (nrow(x$overlap) > 0L) {
    cat("Overlap coefficients:\n")
    print(round_df(x$overlap, digits), row.names = FALSE)
    cat("\n")
  }
  if (nrow(x$kernel_weights) > 0L) {
    cat("Kernel weight sparsity:\n")
    print(round_df(x$kernel_weights, digits), row.names = FALSE)
    cat("\n")
  }
  invisible(x)
}

#' @keywords internal
#' @noRd
.extract_propensity <- function(x, pred) {
  ps <- x$propensity_scores[[pred]] %||% NULL
  if (is.null(ps)) ps <- x$weight_results[[pred]]$propensity %||% NULL
  if (is.null(ps)) ps <- x$weight_diagnostics[[pred]]$propensity_scores %||% NULL
  if (is.null(ps)) return(NULL)
  as.numeric(ps)
}

#' @keywords internal
#' @noRd
.extract_treatment_indicator <- function(x, pred) {
  T_X <- x$bottleneck_levels[[pred]]
  if (is.null(T_X) || !is.finite(T_X)) T_X <- x$thresholds$target_level
  as.integer(x$data_rescaled[[pred]] >= T_X)
}

#' @keywords internal
#' @noRd
.overlap_coefficient <- function(treated, control) {
  treated <- treated[is.finite(treated)]
  control <- control[is.finite(control)]
  if (length(treated) < 2L || length(control) < 2L ||
      length(unique(treated)) < 2L || length(unique(control)) < 2L) {
    return(NA_real_)
  }
  grid <- seq(0, 1, length.out = 256L)
  d1 <- stats::density(treated, from = 0, to = 1, n = length(grid))
  d0 <- stats::density(control, from = 0, to = 1, n = length(grid))
  sum(pmin(d1$y, d0$y)) * mean(diff(grid))
}

#' @keywords internal
#' @noRd
.positivity_long_data <- function(x) {
  rows <- list()
  for (pred in x$predictors) {
    ps <- .extract_propensity(x, pred)
    if (is.null(ps) || all(!is.finite(ps))) next
    treatment <- .extract_treatment_indicator(x, pred)
    ok <- is.finite(ps) & !is.na(treatment)
    if (!any(ok)) next
    rows[[length(rows) + 1L]] <- data.frame(
      predictor = pred,
      propensity = ps[ok],
      treatment = factor(treatment[ok], levels = c(0, 1),
                         labels = c("Control", "Treated")),
      stringsAsFactors = FALSE
    )
  }
  .bind_or_empty(rows, c("predictor", "propensity", "treatment"))
}

#' @keywords internal
#' @noRd
.bind_or_empty <- function(rows, cols) {
  if (length(rows) == 0L) {
    out <- as.data.frame(stats::setNames(rep(list(logical(0)), length(cols)), cols))
    return(out)
  }
  do.call(rbind, rows)
}

#' @keywords internal
#' @noRd
round_df <- function(x, digits = 3) {
  num <- vapply(x, is.numeric, logical(1))
  x[num] <- lapply(x[num], round, digits = digits)
  x
}
