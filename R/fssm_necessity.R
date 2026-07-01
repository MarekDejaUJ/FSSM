# Internal necessity-engine dispatcher.
# Public output names keep the historical NCA labels for backward compatibility.

.fssm_run_necessity_engine <- function(score_data,
                                       predictors,
                                       target_construct,
                                       target_level,
                                       necessity_engine = c("QNCA", "NCA"),
                                       nca_rep = 10000L,
                                       qnca_pi = 1,
                                       necessity_cores = 1L,
                                       qnca_chunk_size = 100L,
                                       qnca_n_grid = 50L) {
  necessity_engine <- match.arg(necessity_engine)
  nca_data <- score_data[, c(predictors, target_construct), drop = FALSE]

  if (identical(necessity_engine, "QNCA")) {
    return(.fssm_run_qnca_necessity(
      score_data = score_data,
      nca_data = nca_data,
      predictors = predictors,
      target_construct = target_construct,
      target_level = target_level,
      nca_rep = nca_rep,
      qnca_pi = qnca_pi,
      necessity_cores = necessity_cores,
      qnca_chunk_size = qnca_chunk_size,
      qnca_n_grid = qnca_n_grid
    ))
  }

  .fssm_run_nca_necessity(
    score_data = score_data,
    nca_data = nca_data,
    predictors = predictors,
    target_construct = target_construct,
    target_level = target_level,
    nca_rep = nca_rep
  )
}

.fssm_run_qnca_necessity <- function(score_data,
                                     nca_data,
                                     predictors,
                                     target_construct,
                                     target_level,
                                     nca_rep,
                                     qnca_pi,
                                     necessity_cores,
                                     qnca_chunk_size,
                                     qnca_n_grid) {
  qnca_pi <- .fssm_validate_probability(qnca_pi, "qnca_pi")
  nca_rep <- .fssm_validate_nonnegative_integer(nca_rep, "nca_rep")
  necessity_cores <- .fssm_validate_positive_integer(necessity_cores, "necessity_cores")
  qnca_chunk_size <- .fssm_validate_positive_integer(qnca_chunk_size, "qnca_chunk_size")
  qnca_n_grid <- .fssm_validate_positive_integer(qnca_n_grid, "qnca_n_grid")

  nca_errors <- list(significance = list())
  nca_warnings <- character(0)
  nca_stats <- data.frame(
    Construct = predictors,
    NCA_d = NA_real_,
    NCA_p_value = NA_real_,
    Is_Necessary = FALSE,
    stringsAsFactors = FALSE
  )
  bottleneck_levels <- list()
  bottleneck_fail_counts <- list()
  bottleneck_fail_pcts <- list()
  qnca_results <- list()
  n_cases <- nrow(score_data)
  eps <- .Machine$double.eps^0.5

  for (i in seq_along(predictors)) {
    pred <- predictors[i]
    pair_data <- tryCatch(
      .fssm_prepare_nca_data(nca_data, x = pred, y = target_construct),
      error = function(e) e
    )

    if (inherits(pair_data, "error")) {
      msg <- conditionMessage(pair_data)
      nca_errors$significance[[pred]] <- msg
      nca_warnings <- c(nca_warnings, paste0(
        "QNCA CE-FDH significance call failed for ", pred,
        "; diagnostics set to NA."
      ))
      raw_threshold <- NA_real_
    } else {
      qnca_res <- tryCatch(
        qnca(
          X = pair_data[[pred]],
          Y = pair_data[[target_construct]],
          pi = qnca_pi,
          n_grid = qnca_n_grid,
          B = nca_rep,
          scope = NULL,
          seed = NULL,
          n_cores = necessity_cores,
          chunk_size = qnca_chunk_size
        ),
        error = function(e) e
      )

      if (inherits(qnca_res, "error")) {
        msg <- conditionMessage(qnca_res)
        nca_errors$significance[[pred]] <- msg
        nca_warnings <- c(nca_warnings, paste0(
          "QNCA CE-FDH significance call failed for ", pred,
          "; diagnostics set to NA."
        ))
        raw_threshold <- NA_real_
      } else {
        qnca_results[[pred]] <- qnca_res
        nca_stats$NCA_d[i] <- qnca_res$d_pi
        nca_stats$NCA_p_value[i] <- qnca_res$p_pi
        d_val <- nca_stats$NCA_d[i]
        p_val <- nca_stats$NCA_p_value[i]
        if (!is.na(d_val) && !is.na(p_val)) {
          nca_stats$Is_Necessary[i] <- (d_val >= 0.10 & p_val < 0.05)
        }
        raw_threshold <- .fssm_qnca_threshold(
          pair_data[[pred]],
          pair_data[[target_construct]],
          target_level,
          pi = qnca_pi
        )
      }
    }

    bottleneck_levels[[pred]] <- raw_threshold
    if (is.na(raw_threshold)) {
      count_below <- 0L
    } else {
      count_below <- sum(score_data[[pred]] < (raw_threshold - eps), na.rm = TRUE)
    }
    bottleneck_fail_counts[[pred]] <- as.integer(count_below)
    bottleneck_fail_pcts[[pred]] <- (count_below / n_cases) * 100
  }

  bottleneck_full <- .fssm_qnca_bottleneck_table(
    score_data = score_data,
    predictors = predictors,
    target_construct = target_construct,
    pi = qnca_pi,
    y_grid = seq(0, 100, length.out = 20L)
  )

  nca_results <- list(
    nca_stats = nca_stats,
    bottleneck_levels = bottleneck_levels,
    bottleneck_fail_counts = bottleneck_fail_counts,
    bottleneck_fail_pcts = bottleneck_fail_pcts,
    bottleneck_full = bottleneck_full,
    nca_full = qnca_results,
    engine = "QNCA",
    qnca_pi = qnca_pi,
    necessity_cores = necessity_cores
  )

  list(
    nca_results = nca_results,
    nca_errors = nca_errors,
    nca_warnings = unique(nca_warnings)
  )
}

.fssm_run_nca_necessity <- function(score_data,
                                    nca_data,
                                    predictors,
                                    target_construct,
                                    target_level,
                                    nca_rep) {
  nca_errors   <- list()
  nca_warnings <- character(0)

  nca_sig_safe <- .fssm_safe_nca_analysis(
    data    = nca_data,
    x       = predictors,
    y       = target_construct,
    ceilings = "ce_fdh",
    corner  = 1,
    test.rep = nca_rep,
    steps   = 10,
    context = "significance"
  )
  nca_errors$significance <- nca_sig_safe$errors
  if (nca_sig_safe$ok) {
    nca_res_sig <- nca_sig_safe$result
  } else {
    nca_res_sig <- list(tests = list(), summaries = list())
    nca_warnings <- c(
      nca_warnings,
      "NCA CE-FDH significance call failed; NCA diagnostics set to NA."
    )
  }

  nca_stats <- data.frame(
    Construct = predictors,
    NCA_d = NA_real_,
    NCA_p_value = NA_real_,
    Is_Necessary = FALSE,
    stringsAsFactors = FALSE
  )

  for (i in seq_along(predictors)) {
    pred <- predictors[i]

    if (!is.null(nca_res_sig$tests[[pred]])) {
      nca_stats$NCA_d[i] <- nca_res_sig$tests[[pred]]$ce_fdh$observed
      nca_stats$NCA_p_value[i] <- nca_res_sig$tests[[pred]]$ce_fdh$p_value
    } else if (!is.null(nca_res_sig$summaries[[pred]])) {
      nca_stats$NCA_d[i] <- nca_res_sig$summaries[[pred]]$params[2]
    }

    d_val <- nca_stats$NCA_d[i]
    p_val <- nca_stats$NCA_p_value[i]
    if (!is.na(d_val) && !is.na(p_val)) {
      nca_stats$Is_Necessary[i] <- (d_val >= 0.10 & p_val < 0.05)
    }
  }

  bottleneck_levels <- list()
  bottleneck_fail_counts <- list()
  bottleneck_fail_pcts <- list()
  ceiling_params <- list()
  eps <- .Machine$double.eps^0.5
  n_cases <- nrow(score_data)

  for (pred in predictors) {
    raw_threshold <- NA_real_

    if (!is.null(nca_res_sig$summaries[[pred]])) {
      smry <- nca_res_sig$summaries[[pred]]
      line_params <- NULL

      if (!is.null(smry$lines$ce_fdh)) {
        line_params <- smry$lines$ce_fdh
      } else if (!is.null(smry$ce_fdh$line)) {
        line_params <- smry$ce_fdh$line
      }

      if (!is.null(line_params) && length(line_params) >= 2) {
        intercept <- line_params[1]
        slope <- line_params[2]

        if (!is.na(intercept) && !is.na(slope)) {
          raw_threshold <- intercept + slope * target_level
          ceiling_params[[pred]] <- list(intercept = intercept, slope = slope)
        }
      }
    }

    if (is.na(raw_threshold)) {
      model_b_safe <- .fssm_safe_nca_analysis(
        data = nca_data,
        x = pred,
        y = target_construct,
        ceilings = "ce_fdh",
        corner = 1,
        bottleneck.y = "actual",
        bottleneck.x = "actual",
        steps = c(target_level, NA),
        context = paste0("bottleneck:", pred)
      )
      nca_errors[[paste0("bottleneck:", pred)]] <- model_b_safe$errors
      if (!model_b_safe$ok) {
        raw_threshold <- target_level
        nca_warnings <- c(nca_warnings, paste0(
          "NCA CE-FDH bottleneck failed for ", pred,
          "; using target_level fallback for T_X."
        ))
      } else {
        model_b <- model_b_safe$result

        if (!is.null(model_b$summaries[[pred]]$lines$ce_fdh)) {
          line_params <- model_b$summaries[[pred]]$lines$ce_fdh
          if (length(line_params) >= 2) {
            intercept <- line_params[1]
            slope <- line_params[2]
            if (!is.na(intercept) && !is.na(slope)) {
              raw_threshold <- intercept + slope * target_level
              ceiling_params[[pred]] <- list(intercept = intercept, slope = slope)
            }
          }
        }

        if (is.na(raw_threshold)) {
          full_bn_table <- model_b$bottlenecks$ce_fdh

          if (target_construct %in% colnames(full_bn_table)) {
            y_vals <- as.numeric(as.character(full_bn_table[[target_construct]]))
          } else {
            y_vals <- as.numeric(as.character(full_bn_table[, 1]))
          }

          target_idx <- which(abs(y_vals - target_level) < 0.001)[1]

          if (!is.na(target_idx)) {
            bn_val <- full_bn_table[target_idx, pred]
            if (is.numeric(bn_val)) {
              raw_threshold <- bn_val
            } else if (is.factor(bn_val)) {
              raw_threshold <- suppressWarnings(as.numeric(levels(bn_val)[bn_val]))
            } else {
              raw_threshold <- suppressWarnings(as.numeric(as.character(bn_val)))
            }
          }
        }
      }
    }

    bottleneck_levels[[pred]] <- raw_threshold

    if (is.na(raw_threshold)) {
      count_below <- 0L
    } else {
      count_below <- sum(score_data[[pred]] < (raw_threshold - eps), na.rm = TRUE)
    }
    bottleneck_fail_counts[[pred]] <- as.integer(count_below)
    bottleneck_fail_pcts[[pred]] <- (count_below / n_cases) * 100
  }

  nca_full_safe <- .fssm_safe_nca_analysis(
    data = nca_data,
    x = predictors,
    y = target_construct,
    ceilings = "ce_fdh",
    corner = 1,
    bottleneck.y = "actual",
    bottleneck.x = "actual",
    steps = 20,
    context = "full_bottleneck"
  )
  nca_errors$full_bottleneck <- nca_full_safe$errors
  if (nca_full_safe$ok) {
    bottleneck_full <- nca_full_safe$result$bottlenecks$ce_fdh
  } else {
    bottleneck_full <- NULL
    nca_warnings <- c(
      nca_warnings,
      "NCA CE-FDH full bottleneck table failed; bottleneck_full set to NULL."
    )
  }

  nca_results <- list(
    nca_stats = nca_stats,
    bottleneck_levels = bottleneck_levels,
    bottleneck_fail_counts = bottleneck_fail_counts,
    bottleneck_fail_pcts = bottleneck_fail_pcts,
    bottleneck_full = bottleneck_full,
    nca_full = nca_res_sig,
    engine = "NCA"
  )

  list(
    nca_results = nca_results,
    nca_errors = nca_errors,
    nca_warnings = unique(nca_warnings)
  )
}

.fssm_qnca_threshold <- function(X, Y, target_level, pi) {
  target_level <- as.numeric(target_level)
  if (length(target_level) != 1L || !is.finite(target_level)) {
    return(NA_real_)
  }
  if (target_level > max(Y, na.rm = TRUE)) {
    return(NA_real_)
  }
  val <- qnca_frontier(X, Y, pi = pi, y_grid = target_level, x_max = 100)
  val <- suppressWarnings(as.numeric(val[1]))
  x_min <- min(X, na.rm = TRUE)
  if (!is.finite(val) || val <= x_min + .Machine$double.eps^0.5) {
    NA_real_
  } else {
    val
  }
}

.fssm_qnca_bottleneck_table <- function(score_data,
                                        predictors,
                                        target_construct,
                                        pi,
                                        y_grid) {
  out <- data.frame(y_grid, stringsAsFactors = FALSE)
  names(out)[1] <- target_construct

  for (pred in predictors) {
    pair_data <- tryCatch(
      .fssm_prepare_nca_data(score_data, x = pred, y = target_construct),
      error = function(e) e
    )
    if (inherits(pair_data, "error")) {
      out[[pred]] <- NA_real_
      next
    }
    vals <- qnca_frontier(
      pair_data[[pred]],
      pair_data[[target_construct]],
      pi = pi,
      y_grid = y_grid,
      x_max = 100
    )
    x_min <- min(pair_data[[pred]], na.rm = TRUE)
    vals[vals <= x_min + .Machine$double.eps^0.5] <- NA_real_
    vals[y_grid > max(pair_data[[target_construct]], na.rm = TRUE)] <- NA_real_
    out[[pred]] <- suppressWarnings(as.numeric(vals))
  }

  out
}

.fssm_validate_probability <- function(x, name) {
  value <- suppressWarnings(as.numeric(x))
  if (length(value) != 1L || !is.finite(value) || value <= 0 || value > 1) {
    stop("`", name, "` must be a single number in (0, 1].", call. = FALSE)
  }
  value
}

.fssm_validate_nonnegative_integer <- function(x, name) {
  value <- suppressWarnings(as.numeric(x))
  if (length(value) != 1L || !is.finite(value) || value < 0 ||
      value != floor(value)) {
    stop("`", name, "` must be a single non-negative integer.", call. = FALSE)
  }
  as.integer(value)
}

.fssm_validate_positive_integer <- function(x, name) {
  value <- suppressWarnings(as.numeric(x))
  if (length(value) != 1L || !is.finite(value) || value < 1 ||
      value != floor(value)) {
    stop("`", name, "` must be a single positive integer.", call. = FALSE)
  }
  as.integer(value)
}
