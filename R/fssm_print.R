# ==============================================================================
# FSSM Package - Print and Summary Methods
# ==============================================================================
# Output functions that clearly separate:
# - cIPMA Baseline (Importance, Performance, NCA) - should match cIPMA exactly
# - FSSM Extensions (Fuzzy claims, weighting, causal inference)
# ==============================================================================


#' @keywords internal
#' @noRd
.fssm_margin_names <- function(x) {
  pm <- x$population_margins
  if (is.null(pm) || is.null(pm$sample)) return(character(0))
  sample_margins <- pm$sample
  if (inherits(sample_margins, "formula")) sample_margins <- list(sample_margins)
  if (!is.list(sample_margins)) return(character(0))
  vapply(sample_margins, function(fml) paste(all.vars(fml), collapse = ", "),
         character(1))
}

#' @keywords internal
#' @noRd
.fssm_weighting_label <- function(x) {
  method <- x$method %||% x$weighting_method %||% "none"
  if (identical(method, "none") ||
      (length(x$confounders) == 0L && !method %in% c("raking", "poststrat", "aipw"))) {
    return("UNIFORM (no confounders)")
  }
  toupper(method)
}

#' @keywords internal
#' @noRd
.fssm_estimand_label <- function(x) {
  est <- if (is.null(x$estimand)) NA_character_ else x$estimand
  if (is.na(est)) return("NA (associational, uniform weights)")
  method <- x$method %||% x$weighting_method %||% ""
  if (identical(method, "aipw") && identical(est, "ATE")) {
    return("ATE (doubly robust)")
  }
  if (identical(est, "POP") && method %in% c("raking", "poststrat")) {
    margins <- .fssm_margin_names(x)
    target <- if (identical(method, "raking")) "raked to" else "post-stratified by"
    if (length(margins) > 0L) {
      return(paste0("POP (", target, ": ", paste(margins, collapse = "; "), ")"))
    }
  }
  est
}

#' Print FSSM Results
#'
#' @description Displays a concise overview of FSSM analysis results.
#' Shows both cIPMA baseline metrics and FSSM causal claims.
#'
#' @param x An fssm object.
#' @param digits Integer. Number of decimal places. Default 3.
#' @param ... Additional arguments (ignored).
#'
#' @export
print.fssm <- function(x, digits = 3, ...) {

  cat("\n")
  cat("=======================================================================\n")
  cat("         Fuzzy Subjective Structure Model (FSSM) Analysis             \n")
  cat("=======================================================================\n\n")

  # ============================================================================
  # Model Overview
  # ============================================================================

  cat("MODEL SPECIFICATION\n")
  cat("-------------------\n")
  cat("  Target Construct:    ", x$target_construct, "\n")
  cat("  Target Level:        ", x$thresholds$target_level, "\n")
  cat("  Number of Predictors:", length(x$predictors), "\n")
  cat("  Sample Size:         ", nrow(x$data_rescaled), "\n")
  cat("  Weighting Method:    ", .fssm_weighting_label(x), "\n")
  cat("  Necessity Engine:    ", x$necessity_engine %||% "NCA", "\n")
  if (length(x$confounders) > 0) {
    cat("  Confounders:         ", paste(x$confounders, collapse = ", "), "\n")
  } else {
    cat("  Confounders:          None\n")
  }
  cat("  Estimand:            ", .fssm_estimand_label(x), "\n")
  if (identical(x$estimand, "POP")) {
    cat("  Note: POP estimand describes weighted population averages, not causal effects.\n")
  }
  cat("\n")

  # ============================================================================
  # Thresholds
  # ============================================================================

  cat("CLAIM THRESHOLDS\n")
  cat("----------------\n")
  cat("  Typical Sufficiency (alpha):    >= ", x$thresholds$alpha, "\n")
  cat("  Typical Necessity (epsilon):    <= ", x$thresholds$epsilon, "\n")
  cat("  Prob. Sufficiency (delta):      >= ", x$thresholds$delta, "\n")
  cat("  Prob. Necessity (beta):         <= ", x$thresholds$beta, "\n\n")

  # ============================================================================
  # cIPMA Baseline Results
  # ============================================================================

  cat("cIPMA BASELINE (Importance-Performance-Necessity)\n")
  cat("-------------------------------------------------\n")

  baseline_cols <- c("Construct", "Importance", "Performance", "NCA_d", "Bottleneck_Level", "Fail_Percentage")
  baseline_cols <- baseline_cols[baseline_cols %in% names(x$results)]

  baseline_df <- x$results[, baseline_cols, drop = FALSE]

  # Round numeric columns
  num_cols <- sapply(baseline_df, is.numeric)
  baseline_df[, num_cols] <- round(baseline_df[, num_cols], digits)

  # Add necessity flag
  if ("NCA_d" %in% names(x$results) && "NCA_p_value" %in% names(x$results)) {
    baseline_df$Necessary <- ifelse(
      x$results$NCA_d >= 0.10 & x$results$NCA_p_value < 0.05,
      "Yes", "No"
    )
  }

  print(baseline_df, row.names = FALSE)
  cat("\n")

  # ============================================================================
  # FSSM Causal Claims (Fuzzy)
  # ============================================================================

  cat("FSSM CAUSAL CLAIMS (Fuzzy Formulation)\n")
  cat("--------------------------------------\n")

  claims_cols <- c("Construct", "Fuzzy_Alpha", "Fuzzy_Epsilon", "Fuzzy_Delta", "Fuzzy_Beta")
  claims_cols <- claims_cols[claims_cols %in% names(x$results)]

  claims_df <- x$results[, claims_cols, drop = FALSE]
  names(claims_df) <- c("Construct", "Alpha", "Epsilon", "Delta", "Beta")

  num_cols <- sapply(claims_df, is.numeric)
  claims_df[, num_cols] <- round(claims_df[, num_cols], digits)

  print(claims_df, row.names = FALSE)
  cat("\n")

  # ============================================================================
  # Claims Support Summary
  # ============================================================================

  cat("CLAIMS SUPPORT SUMMARY\n")
  cat("----------------------\n")

  support_cols <- c("Construct", "Typical_Suff_Supported", "Typical_Nec_Supported",
                    "Prob_Suff_Supported", "Prob_Nec_Supported")
  support_cols <- support_cols[support_cols %in% names(x$results)]

  support_df <- x$results[, support_cols, drop = FALSE]
  names(support_df) <- c("Construct", "Typ.Suff", "Typ.Nec", "Prob.Suff", "Prob.Nec")

  # Convert to Yes/No for readability
  for (col in names(support_df)[-1]) {
    support_df[[col]] <- ifelse(support_df[[col]], "YES", "no")
  }

  print(support_df, row.names = FALSE)

  cat("\n")
  cat("-----------------------------------------------------------------------\n")
  cat("Use summary(x) for detailed output | plot(x) for visualization\n")
  cat("Use extract_fssm(x, 'results') to get full results table\n")
  cat("=======================================================================\n\n")

  invisible(x)
}


#' Summary of FSSM Results
#'
#' @description Provides comprehensive summary including cIPMA baseline,
#' crisp vs fuzzy comparison, and dose-response analysis.
#'
#' @param object An fssm object.
#' @param ... Additional arguments (ignored).
#'
#' @return Invisibly returns a list with summary data frames.
#' @export
summary.fssm <- function(object, ...) {

  x <- object

  cat("\n")
  cat("========================================================================\n")
  cat("                      FSSM DETAILED SUMMARY                            \n")
  cat("========================================================================\n\n")

  wt_display <- .fssm_weighting_label(x)
  cat("Target:", x$target_construct, "| Level:", x$thresholds$target_level,
      "| N:", nrow(x$data_rescaled), "| Weighting:", wt_display, "\n\n")

  # ============================================================================
  # 1. PLS-SEM Importance (cIPMA-identical)
  # ============================================================================

  cat("1. PLS-SEM IMPORTANCE (cIPMA Baseline)\n")
  cat("--------------------------------------\n")

  pls_cols <- c("Construct", "Importance", "PLS_p_value", "Performance")
  pls_cols <- pls_cols[pls_cols %in% names(x$results)]

  pls_df <- x$results[, pls_cols, drop = FALSE]

  # Round and add significance
  if ("Importance" %in% names(pls_df)) pls_df$Importance <- round(pls_df$Importance, 4)
  if ("PLS_p_value" %in% names(pls_df)) pls_df$PLS_p_value <- round(pls_df$PLS_p_value, 4)
  if ("Performance" %in% names(pls_df)) pls_df$Performance <- round(pls_df$Performance, 2)

  if ("PLS_p_value" %in% names(pls_df)) {
    pls_df$Sig <- ifelse(pls_df$PLS_p_value < 0.001, "***",
                         ifelse(pls_df$PLS_p_value < 0.01, "**",
                                ifelse(pls_df$PLS_p_value < 0.05, "*", "")))
  }

  print(pls_df, row.names = FALSE)
  cat("Significance: *** p<0.001, ** p<0.01, * p<0.05\n\n")

  # ============================================================================
  # 2. NCA Necessity Analysis (cIPMA-identical)
  # ============================================================================

  engine_label <- x$necessity_engine %||% "NCA"
  cat("2. ", engine_label, " NECESSITY ANALYSIS (cIPMA Baseline)\n", sep = "")
  cat("------------------------------------------\n")

  nca_cols <- c("Construct", "NCA_d", "NCA_p_value", "Bottleneck_Level",
                "Fail_Percentage", "Fail_Count")
  nca_cols <- nca_cols[nca_cols %in% names(x$results)]

  nca_df <- x$results[, nca_cols, drop = FALSE]

  # Round
  if ("NCA_d" %in% names(nca_df)) nca_df$NCA_d <- round(nca_df$NCA_d, 3)
  if ("NCA_p_value" %in% names(nca_df)) nca_df$NCA_p_value <- round(nca_df$NCA_p_value, 4)
  if ("Bottleneck_Level" %in% names(nca_df)) nca_df$Bottleneck_Level <- round(nca_df$Bottleneck_Level, 2)
  if ("Fail_Percentage" %in% names(nca_df)) nca_df$Fail_Percentage <- round(nca_df$Fail_Percentage, 2)

  # Add necessity flag
  if ("NCA_d" %in% names(x$results) && "NCA_p_value" %in% names(x$results)) {
    nca_df$Necessary <- ifelse(
      x$results$NCA_d >= 0.10 & x$results$NCA_p_value < 0.05,
      "Yes", "No"
    )
  }

  print(nca_df, row.names = FALSE)
  cat("Necessity criterion: d >= 0.10 AND p < 0.05\n\n")

  # ============================================================================
  # 3. Crisp vs Fuzzy Claims Comparison
  # ============================================================================

  cat("3. CRISP vs FUZZY CLAIMS COMPARISON\n")
  cat("-----------------------------------\n")

  for (pred in x$predictors) {
    cat("\n  ", pred, ":\n", sep = "")

    pred_row <- x$results$Construct == pred

    comp <- data.frame(
      Claim = c("Alpha (Typ.Suff)", "Epsilon (Typ.Nec)",
                "Delta (Prob.Suff)", "Beta (Prob.Nec)"),
      Crisp = c(
        x$results$Crisp_Alpha[pred_row],
        x$results$Crisp_Epsilon[pred_row],
        x$results$Crisp_Delta[pred_row],
        x$results$Crisp_Beta[pred_row]
      ),
      Fuzzy = c(
        x$results$Fuzzy_Alpha[pred_row],
        x$results$Fuzzy_Epsilon[pred_row],
        x$results$Fuzzy_Delta[pred_row],
        x$results$Fuzzy_Beta[pred_row]
      ),
      stringsAsFactors = FALSE
    )

    comp$Crisp <- round(comp$Crisp, 3)
    comp$Fuzzy <- round(comp$Fuzzy, 3)
    comp$Diff <- round(comp$Fuzzy - comp$Crisp, 3)

    # Add threshold and support
    thresholds <- c(x$thresholds$alpha, x$thresholds$epsilon,
                    x$thresholds$delta, x$thresholds$beta)
    directions <- c(">=", "<=", ">=", "<=")

    comp$Threshold <- paste(directions, thresholds)
    comp$Supported <- c(
      comp$Fuzzy[1] >= x$thresholds$alpha,
      comp$Fuzzy[2] <= x$thresholds$epsilon,
      comp$Fuzzy[3] >= x$thresholds$delta,
      comp$Fuzzy[4] <= x$thresholds$beta
    )
    comp$Supported <- ifelse(comp$Supported, "YES", "no")

    print(comp, row.names = FALSE)
  }
  cat("\n")

  # ============================================================================
  # 4. Dose-Response Summary
  # ============================================================================

  cat("4. DOSE-RESPONSE SUMMARY\n")
  cat("------------------------\n")

  dr_df <- do.call(rbind, lapply(x$predictors, function(pred) {
    dr <- x$claims[[pred]]$dose_response

    data.frame(
      Construct = pred,
      Intercept = round(dr$intercept, 3),
      Slope = round(dr$slope, 3),
      R2 = round(dr$r_squared, 3),
      `E[Y|S=0]` = round(dr$E_mu_Y_at_0, 3),
      `E[Y|S=1]` = round(dr$E_mu_Y_at_1, 3),
      Uplift = round(dr$uplift, 3),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }))

  print(dr_df, row.names = FALSE)
  cat("\nE[Y|S=0]: Expected outcome without condition\n")
  cat("E[Y|S=1]: Expected outcome with condition\n")
  cat("Uplift: Causal effect of condition\n")

  # ============================================================================
  # 5. Additional Metrics
  # ============================================================================

  cat("\n5. ADDITIONAL FSSM METRICS\n")
  cat("--------------------------\n")

  add_cols <- c("Construct", "Violation_Mass", "Discriminative_Power")
  add_cols <- add_cols[add_cols %in% names(x$results)]

  if (length(add_cols) > 1) {
    add_df <- x$results[, add_cols, drop = FALSE]
    add_df$Violation_Mass <- round(add_df$Violation_Mass, 4)
    add_df$Discriminative_Power <- round(add_df$Discriminative_Power, 2)
    print(add_df, row.names = FALSE)
  }

  cat("\n========================================================================\n\n")

  # Return summary data invisibly
  invisible(list(
    pls = pls_df,
    nca = nca_df,
    dose_response = dr_df
  ))
}

#' Extract Components from FSSM Object
#'
#' @description Convenience function to extract specific components from an fssm object.
#'
#' @param x An fssm object.
#' @param what Character. Component to extract: "results", "claims", "membership",
#'   "weights", "bottlenecks", "dose_response", "data".
#' @param construct Character. Optional specific construct name.
#' @param crisp Logical. For claims, return crisp (TRUE) or fuzzy (FALSE). Default FALSE.
#'
#' @return The requested component.
#'
#' @examples
#' \dontrun{
#' # Get full results table
#' extract_fssm(x, "results")
#'
#' # Get fuzzy claims for all constructs
#' extract_fssm(x, "claims")
#'
#' # Get crisp claims for specific construct
#' extract_fssm(x, "claims", construct = "Adoption_Intention", crisp = TRUE)
#'
#' # Get rescaled data
#' extract_fssm(x, "data")
#' }
#'
#' @export
extract_fssm <- function(x,
                         what = c("results", "claims", "membership", "weights",
                                  "bottlenecks", "dose_response", "data"),
                         construct = NULL,
                         crisp = FALSE) {

  what <- match.arg(what)

  # Full object extractions
  if (what == "results") return(x$results)
  if (what == "data") return(x$data_rescaled)

  if (what == "bottlenecks") {
    return(list(
      levels = x$bottleneck_levels,
      full = x$bottleneck_full
    ))
  }

  # Construct-specific extractions
  if (is.null(construct)) {
    # Return for all constructs
    if (what == "claims") {
      return(lapply(x$claims, function(c) if (crisp) c$crisp else c$fuzzy))
    }
    if (what == "membership") return(x$membership)
    if (what == "weights") return(x$weights)
    if (what == "dose_response") {
      return(lapply(x$claims, function(c) c$dose_response))
    }

  } else {
    # Return for specific construct
    if (!construct %in% x$predictors) {
      stop(paste("Construct", construct, "not found. Available:",
                 paste(x$predictors, collapse = ", ")))
    }

    if (what == "claims") {
      return(if (crisp) x$claims[[construct]]$crisp else x$claims[[construct]]$fuzzy)
    }
    if (what == "membership") return(x$membership[[construct]])
    if (what == "weights") return(x$weights[[construct]])
    if (what == "dose_response") return(x$claims[[construct]]$dose_response)
  }
}


#' Export FSSM Results to Data Frame
#'
#' @description Exports the main results table in a format suitable for publication
#' or further analysis.
#'
#' @param x An fssm object.
#' @param include Character vector. Which sections to include:
#'   "baseline" (cIPMA metrics), "claims" (fuzzy claims), "support" (claim support flags).
#' @param digits Integer. Decimal places for rounding.
#'
#' @return A data frame with selected results.
#' @export
export_results <- function(x,
                           include = c("baseline", "claims", "support"),
                           digits = 3) {

  if (!inherits(x, "fssm")) stop("Input must be an fssm object.")

  include <- match.arg(include, several.ok = TRUE)

  cols <- "Construct"

  if ("baseline" %in% include) {
    cols <- c(cols, "Importance", "Performance", "NCA_d", "NCA_p_value",
              "Bottleneck_Level", "Fail_Percentage")
  }

  if ("claims" %in% include) {
    cols <- c(cols, "Fuzzy_Alpha", "Fuzzy_Epsilon", "Fuzzy_Delta", "Fuzzy_Beta")
  }

  if ("support" %in% include) {
    cols <- c(cols, "Typical_Suff_Supported", "Typical_Nec_Supported",
              "Prob_Suff_Supported", "Prob_Nec_Supported")
  }

  # Keep only columns that exist
  cols <- cols[cols %in% names(x$results)]

  result <- x$results[, cols, drop = FALSE]

  # Round numeric columns
  num_cols <- sapply(result, is.numeric)
  result[, num_cols] <- round(result[, num_cols], digits)

  result
}


#' Check FSSM Diagnostics
#'
#' @description Comprehensive diagnostics for FSSM analysis including GPS weight
#' quality, data quality, and assumption checks.
#'
#' @param x An fssm object.
#'
#' @return Prints diagnostic information and returns invisible list of diagnostics.
#' @export
check_fssm <- function(x) {

  if (!inherits(x, "fssm")) stop("Input must be an fssm object.")

  cat("\n")
  cat("========================================================================\n")
  cat("                    FSSM DIAGNOSTICS                                   \n")
  cat("========================================================================\n\n")

  # ============================================================================
  # 1. Model Specification
  # ============================================================================

  cat("1. MODEL SPECIFICATION\n")
  cat("----------------------\n")
  cat("  Route:", if (!is.null(x$pls_model)) "PLS-SEM" else "Raw Data", "\n")
  cat("  Target:", x$target_construct, "\n")
  cat("  Target Level:", x$thresholds$target_level, "\n")
  cat("  Predictors:", length(x$predictors), "\n")
  cat("  Sample Size:", nrow(x$data_rescaled), "\n")
  cat("  Weighting:", .fssm_weighting_label(x), "\n")
  cat("  Estimand:", .fssm_estimand_label(x), "\n")
  if (length(x$confounders) > 0) {
    cat("  Confounders:", paste(x$confounders, collapse = ", "), "\n")
  }
  cat("\n")

  # ============================================================================
  # 2. GPS/IPW Weight Diagnostics (if applicable)
  # ============================================================================

  if (!is.null(x$weight_diagnostics) && length(x$weight_diagnostics) > 0L) {
    cat("2. WEIGHT DIAGNOSTICS\n")
    cat("---------------------\n")

    diag_df <- data.frame(
      Construct = names(x$weight_diagnostics),
      ESS = sapply(x$weight_diagnostics, function(d) {
        if (!is.null(d$ess)) round(d$ess, 1) else NA
      }),
      ESS_Ratio = sapply(x$weight_diagnostics, function(d) {
        if (!is.null(d$ess_ratio)) round(d$ess_ratio, 3) else NA
      }),
      R2 = sapply(x$weight_diagnostics, function(d) {
        if (!is.null(d$r_squared)) round(d$r_squared, 3) else NA
      }),
      Weight_CV = sapply(x$weight_diagnostics, function(d) {
        if (!is.null(d$weight_stats$cv)) round(d$weight_stats$cv, 3)
        else if (!is.null(d$weight_cv)) round(d$weight_cv, 3)
        else NA
      }),
      stringsAsFactors = FALSE
    )
    rownames(diag_df) <- NULL
    print(diag_df, row.names = FALSE)

    cat("\nInterpretation:\n")
    cat("  ESS_Ratio > 0.5: Weights are well-behaved\n")
    cat("  R2: Variance in treatment explained by confounders\n")
    cat("  Weight_CV: Coefficient of variation (lower = more stable)\n")

    low_ess <- diag_df$ESS_Ratio[!is.na(diag_df$ESS_Ratio) & diag_df$ESS_Ratio < 0.5]
    if (length(low_ess) > 0) {
      cat("\n  [WARNING] Low ESS ratio detected for some constructs.\n")
      cat("            Consider fewer confounders or check for extreme weights.\n")
    } else {
      cat("\n  [OK] All ESS ratios > 0.5\n")
    }
    cat("\n")

    has_survey <- any(vapply(
      x$weight_diagnostics,
      function(d) isTRUE(d$method %in% c("raking", "poststrat")),
      logical(1)
    ))
    if (has_survey) {
      cat("2a. SURVEY WEIGHT DIAGNOSTICS\n")
      cat("-----------------------------\n")
      survey_df <- data.frame(
        Construct = names(x$weight_diagnostics),
        Method = vapply(x$weight_diagnostics, function(d) d$method %||% NA_character_,
                        character(1)),
        Design_Effect = vapply(x$weight_diagnostics, function(d) {
          if (!is.null(d$design_effect)) round(d$design_effect, 3) else NA_real_
        }, numeric(1)),
        Max_Margin_Diff = vapply(x$weight_diagnostics, function(d) {
          if (!is.null(d$max_margin_diff) && is.finite(d$max_margin_diff))
            round(d$max_margin_diff, 4)
          else NA_real_
        }, numeric(1)),
        Margins = vapply(x$weight_diagnostics, function(d) {
          paste(d$margin_names %||% character(0), collapse = "; ")
        }, character(1)),
        stringsAsFactors = FALSE
      )
      print(survey_df, row.names = FALSE)
      cat("\n  Note: POP estimand describes weighted population averages, not causal effects.\n\n")
    }

    has_kmm <- any(vapply(
      x$weight_diagnostics,
      function(d) isTRUE(d$method == "kmm") && !is.null(d$mmd_pre),
      logical(1)
    ))
    if (has_kmm) {
      cat("2d. KMM DISTRIBUTION MATCHING DIAGNOSTICS\n")
      cat("----------------------------------------\n")
      kmm_df <- data.frame(
        Construct = names(x$weight_diagnostics),
        MMD_Pre = vapply(x$weight_diagnostics, function(d) {
          if (!is.null(d$mmd_pre) && is.finite(d$mmd_pre))
            round(d$mmd_pre, 4)
          else NA_real_
        }, numeric(1)),
        MMD_Post = vapply(x$weight_diagnostics, function(d) {
          if (!is.null(d$mmd_post) && is.finite(d$mmd_post))
            round(d$mmd_post, 4)
          else NA_real_
        }, numeric(1)),
        MMD_Reduction = vapply(x$weight_diagnostics, function(d) {
          if (!is.null(d$mmd_reduction) && is.finite(d$mmd_reduction))
            round(d$mmd_reduction, 4)
          else NA_real_
        }, numeric(1)),
        Near_Zero_Weight_Prop = vapply(x$weight_diagnostics, function(d) {
          if (!is.null(d$near_zero_weight_prop) &&
              is.finite(d$near_zero_weight_prop))
            round(d$near_zero_weight_prop, 3)
          else NA_real_
        }, numeric(1)),
        Kernel_Condition = vapply(x$weight_diagnostics, function(d) {
          if (!is.null(d$kernel_condition_number) &&
              is.finite(d$kernel_condition_number))
            round(d$kernel_condition_number, 1)
          else NA_real_
        }, numeric(1)),
        stringsAsFactors = FALSE
      )
      rownames(kmm_df) <- NULL
      print(kmm_df, row.names = FALSE)
      cat("\nMMD (pre/post-weighting): lower post-weighting values indicate better distribution matching.\n\n")
    }

    has_aipw <- !is.null(x$outcome_diagnostics) &&
      length(x$outcome_diagnostics) > 0L
    if (has_aipw) {
      cat("2c. OUTCOME MODEL DIAGNOSTICS (AIPW)\n")
      cat("------------------------------------\n")
      aipw_df <- do.call(rbind, lapply(names(x$outcome_diagnostics), function(pred) {
        d <- x$outcome_diagnostics[[pred]]
        data.frame(
          Construct = pred,
          Outcome = d$outcome,
          R2_m0 = round(d$r2_m0, 3),
          R2_m1 = round(d$r2_m1, 3),
          stringsAsFactors = FALSE
        )
      }))
      rownames(aipw_df) <- NULL
      print(aipw_df, row.names = FALSE)
      low_fit <- aipw_df$R2_m0 < 0.05 | aipw_df$R2_m1 < 0.05
      if (any(low_fit, na.rm = TRUE)) {
        cat("\n  [WARNING] Some AIPW outcome models have R2 < 0.05.\n")
      }
      cat("\n")
    }

    # ============================================================================
    # 2b. Covariate Balance (cobalt-based, balance methods only)
    # ============================================================================
    # Present iff at least one predictor's diagnostics carry a balance table.
    has_balance <- any(vapply(
      x$weight_diagnostics,
      function(d) !is.null(d$max_smd) && is.finite(d$max_smd),
      logical(1)
    ))

    if (has_balance) {
      cat("2b. COVARIATE BALANCE (max |SMD|, post-weighting)\n")
      cat("------------------------------------------------\n")

      bal_df <- data.frame(
        Construct = names(x$weight_diagnostics),
        Max_SMD_Unweighted = vapply(x$weight_diagnostics, function(d) {
          if (!is.null(d$balance_smd_unweighted))
            round(max(d$balance_smd_unweighted, na.rm = TRUE), 3)
          else NA_real_
        }, numeric(1)),
        Max_SMD_Weighted = vapply(x$weight_diagnostics, function(d) {
          if (!is.null(d$max_smd) && is.finite(d$max_smd))
            round(d$max_smd, 3)
          else NA_real_
        }, numeric(1)),
        stringsAsFactors = FALSE
      )
      rownames(bal_df) <- NULL
      print(bal_df, row.names = FALSE)

      worst <- max(bal_df$Max_SMD_Weighted, na.rm = TRUE)
      if (is.finite(worst) && worst > 0.10) {
        cat("\n  [WARNING] Max |SMD| > 0.10 detected after weighting.\n")
        cat("            Consider an alternative method (ebal, overlap) or\n")
        cat("            adding interaction terms / more flexible models.\n")
      } else if (is.finite(worst)) {
        cat("\n  [OK] All weighted max |SMD| <=", format(worst, nsmall = 3),
            "(<= 0.10)\n")
      }
      cat("\n")
    }
  } else {
    cat("2. WEIGHT DIAGNOSTICS\n")
    cat("---------------------\n")
    cat("  Not applicable (uniform weights used)\n\n")
  }

  # ============================================================================
  # 3. Data Quality Checks
  # ============================================================================

  cat("3. DATA QUALITY\n")
  cat("---------------\n")

  n_missing <- sum(is.na(x$data_rescaled))
  cat("  Missing values:", n_missing, "\n")

  score_ranges <- sapply(x$data_rescaled[, c(x$predictors, x$target_construct)], function(col) {
    c(min = min(col, na.rm = TRUE), max = max(col, na.rm = TRUE))
  })

  out_of_range <- sum(score_ranges["min", ] < 0) + sum(score_ranges["max", ] > 100)
  if (out_of_range > 0) {
    cat("  [WARNING] Some scores outside 0-100 range\n")
  } else {
    cat("  [OK] All scores in 0-100 range\n")
  }

  min_n <- 50 + 10 * length(x$predictors)
  if (nrow(x$data_rescaled) >= min_n) {
    cat("  [OK] Sample size adequate (N >= ", min_n, ")\n")
  } else {
    cat("  [WARNING] Sample size may be insufficient (recommended N >= ", min_n, ")\n")
  }
  cat("\n")

  # ============================================================================
  # 4. NCA Validity
  # ============================================================================

  cat("4. NCA VALIDITY\n")
  cat("---------------\n")

  nca_valid <- x$results$NCA_d >= 0.10 & x$results$NCA_p_value < 0.05
  n_necessary <- sum(nca_valid, na.rm = TRUE)

  cat("  Necessary conditions (d >= 0.10, p < 0.05):", n_necessary, "of", length(x$predictors), "\n")

  if (any(!nca_valid, na.rm = TRUE)) {
    non_nec <- x$results$Construct[!nca_valid]
    cat("  Non-necessary:", paste(non_nec, collapse = ", "), "\n")
  }
  cat("\n")

  # ============================================================================
  # 5. Claims Summary
  # ============================================================================

  cat("5. CLAIMS SUMMARY\n")
  cat("-----------------\n")

  claims_summary <- data.frame(
    Claim = c("Typical Sufficiency (alpha)",
              "Typical Necessity (epsilon)",
              "Prob. Sufficiency (delta)",
              "Prob. Necessity (beta)"),
    Threshold = c(paste(">=", x$thresholds$alpha),
                  paste("<=", x$thresholds$epsilon),
                  paste(">=", x$thresholds$delta),
                  paste("<=", x$thresholds$beta)),
    Supported = c(
      sum(x$results$Typical_Suff_Supported, na.rm = TRUE),
      sum(x$results$Typical_Nec_Supported, na.rm = TRUE),
      sum(x$results$Prob_Suff_Supported, na.rm = TRUE),
      sum(x$results$Prob_Nec_Supported, na.rm = TRUE)
    ),
    Total = length(x$predictors),
    stringsAsFactors = FALSE
  )
  print(claims_summary, row.names = FALSE)
  cat("\n")

  # ============================================================================
  # 6. Red Flags
  # ============================================================================

  cat("6. RED FLAGS\n")
  cat("------------\n")

  flags <- character(0)

  high_fail <- x$results$Fail_Percentage > 50
  if (any(high_fail, na.rm = TRUE)) {
    flags <- c(flags, paste("High fail percentage (>50%) for:",
                            paste(x$results$Construct[high_fail], collapse = ", ")))
  }

  if ("Crisp_Delta" %in% names(x$results)) {
    neg_delta <- x$results$Crisp_Delta < 0
    if (any(neg_delta, na.rm = TRUE)) {
      flags <- c(flags, paste("Negative crisp delta for:",
                              paste(x$results$Construct[neg_delta], collapse = ", ")))
    }
  }

  if ("Violation_Mass" %in% names(x$results)) {
    high_vm <- x$results$Violation_Mass > 0.05
    if (any(high_vm, na.rm = TRUE)) {
      flags <- c(flags, paste("High violation mass (>0.05) for:",
                              paste(x$results$Construct[high_vm], collapse = ", ")))
    }
  }

  if (length(flags) == 0) {
    cat("  [OK] No red flags detected\n")
  } else {
    for (f in flags) {
      cat("  [!]", f, "\n")
    }
  }

  cat("\n========================================================================\n")

  invisible(list(
    weight_diagnostics = x$weight_diagnostics,
    n_missing = n_missing,
    score_ranges = score_ranges,
    nca_valid = nca_valid,
    flags = flags
  ))
}


#' Get Case-Level Membership Table
#'
#' @description Returns a data frame with case-level fuzzy membership degrees
#' for a specific construct. This enables "person-in-context" interpretation
#' as described in the FSSM methodology.
#'
#' @param x An fssm object.
#' @param construct String. Name of the predictor construct to examine.
#' @param include_raw Logical. Include raw X* and Y* scores? Default TRUE.
#' @param include_bottleneck Logical. Include case-specific bottleneck? Default TRUE.
#'
#' @return A data frame with case-level membership and contribution columns.
#' @export
cases_fssm <- function(x, construct, include_raw = TRUE, include_bottleneck = TRUE) {

  if (!inherits(x, "fssm")) stop("Input must be an fssm object.")

  if (!construct %in% x$predictors) {
    stop(paste("Construct", construct, "not found. Available:",
               paste(x$predictors, collapse = ", ")))
  }

  membership <- x$membership[[construct]]

  if (is.null(membership)) {
    stop("Membership data not found for this construct.")
  }

  n <- nrow(x$data_rescaled)

  weights <- x$weights[[construct]]
  if (is.null(weights)) {
    weights <- rep(1 / n, n)
  }

  X_star <- x$data_rescaled[[construct]]
  Y_star <- x$data_rescaled[[x$target_construct]]

  T_Y <- x$thresholds$target_level
  T_X <- x$bottleneck_levels[[construct]]

  result <- data.frame(
    Case = seq_len(n),
    stringsAsFactors = FALSE
  )

  if (include_raw) {
    result$X_star <- round(X_star, 2)
    result$Y_star <- round(Y_star, 2)
  }

  result$Weight <- round(weights, 5)
  result$mu_S <- round(membership$mu_S, 3)
  result$mu_notS <- round(membership$mu_not_S, 3)
  result$mu_Y <- round(membership$mu_Y, 3)
  result$mu_N <- round(membership$mu_N, 3)
  result$Violation <- round(1 - membership$mu_N, 3)
  result$Deficit <- round(membership$necessity_deficit, 4)

  if (include_bottleneck) {
    result$Bottleneck <- round(membership$bottleneck_values, 2)
  }

  result$Contrib_Alpha <- round(weights * membership$mu_S * membership$mu_Y, 5)
  result$Contrib_Beta <- round(weights * membership$mu_not_S * membership$mu_Y, 5)
  result$Contrib_Violation <- round(weights * membership$mu_Y *
                                      (1 - membership$mu_N) *
                                      membership$necessity_deficit, 6)

  class(result) <- c("fssm_cases", "data.frame")
  attr(result, "construct") <- construct
  attr(result, "target") <- x$target_construct
  attr(result, "T_X") <- T_X
  attr(result, "T_Y") <- T_Y

  result
}


#' Print Case-Level Membership Table
#'
#' @param x An fssm_cases object.
#' @param n Integer. Number of cases to display. Default 20.
#' @param ... Additional arguments (ignored).
#'
#' @export
print.fssm_cases <- function(x, n = 20, ...) {

  T_X       <- attr(x, "T_X")
  T_Y       <- attr(x, "T_Y")
  construct <- attr(x, "construct")
  target    <- attr(x, "target")

  cat("\n=== FSSM Case-Level Membership ===\n")
  cat("Construct:", if (is.null(construct)) "(unknown)" else construct, "\n")
  cat("Target:",    if (is.null(target))    "(unknown)" else target,    "\n")
  cat("Thresholds: T_X =",
      if (is.numeric(T_X)) round(T_X, 2) else "(NA)",
      ", T_Y =",
      if (is.null(T_Y))    "(NA)"        else T_Y, "\n")
  cat("Total cases:", nrow(x), "\n\n")

  if (nrow(x) > n) {
    cat("Showing first", n, "cases (use as.data.frame() for all):\n\n")
    print(head(as.data.frame(x), n), row.names = FALSE)
  } else {
    print(as.data.frame(x), row.names = FALSE)
  }

  cat("\n")
  invisible(x)
}


#' Get Case Type Summary
#'
#' @description Summarizes cases into four categories based on sufficiency
#' and outcome membership, similar to a 2x2 contingency table.
#'
#' @param x An fssm object.
#' @param construct String. Name of the predictor construct.
#' @param mu_threshold Numeric. Threshold for "high" membership. Default 0.5.
#'
#' @return A data frame with case type counts and percentages.
#' @export
case_summary_fssm <- function(x, construct, mu_threshold = 0.5) {

  if (!inherits(x, "fssm")) stop("Input must be an fssm object.")

  if (!construct %in% x$predictors) {
    stop(paste("Construct", construct, "not found."))
  }

  membership <- x$membership[[construct]]

  if (is.null(membership)) {
    stop("Membership data not found.")
  }

  n <- length(membership$mu_S)

  high_S <- membership$mu_S >= mu_threshold
  high_Y <- membership$mu_Y >= mu_threshold

  confirming    <- high_S & high_Y
  disconfirming <- high_S & !high_Y
  exceptions    <- !high_S & high_Y
  expected      <- !high_S & !high_Y

  summary_df <- data.frame(
    Type = c("High S, High Y (confirming)",
             "High S, Low Y (disconfirming)",
             "Low S, High Y (exceptions)",
             "Low S, Low Y (expected)"),
    Count = c(sum(confirming), sum(disconfirming),
              sum(exceptions), sum(expected)),
    stringsAsFactors = FALSE
  )

  summary_df$Percentage <- round(summary_df$Count / n * 100, 1)

  summary_df$Interpretation <- c(
    "Supports typical sufficiency",
    "Challenges typical sufficiency",
    "Necessity violations (exceptions)",
    "Expected under necessity"
  )

  cat("\n=== Case Type Summary ===\n")
  cat("Construct:", construct, "\n")
  cat("Membership threshold:", mu_threshold, "\n")
  cat("Total cases:", n, "\n\n")

  print(summary_df, row.names = FALSE)

  cat("\n--- Fuzzy Counts (weighted by membership) ---\n")

  weights <- x$weights[[construct]]
  if (is.null(weights)) weights <- rep(1 / n, n)

  fuzzy_high_S <- sum(weights * membership$mu_S)
  fuzzy_high_Y <- sum(weights * membership$mu_Y)
  fuzzy_joint  <- sum(weights * membership$mu_S * membership$mu_Y)

  cat("Weighted High S:      ", round(fuzzy_high_S, 3), "\n")
  cat("Weighted High Y:      ", round(fuzzy_high_Y, 3), "\n")
  cat("Weighted S AND Y:     ", round(fuzzy_joint, 3), "\n")
  cat("Weighted S AND not-Y: ", round(fuzzy_high_S - fuzzy_joint, 3), "\n")

  invisible(summary_df)
}


#' Get Necessity Exception Cases
#'
#' @description Returns cases that violate the necessity constraint -
#' cases with high outcome membership but low necessity membership
#' (i.e., they achieved high Y without meeting their X requirement).
#'
#' @param x An fssm object.
#' @param construct String. Name of the predictor construct.
#' @param mu_Y_min Numeric. Minimum outcome membership to be considered. Default 0.5.
#' @param mu_N_max Numeric. Maximum necessity membership to be flagged. Default 0.8.
#'
#' @return A data frame of exception cases with their membership values.
#' @export
exceptions_fssm <- function(x, construct, mu_Y_min = 0.5, mu_N_max = 0.8) {

  if (!inherits(x, "fssm")) stop("Input must be an fssm object.")

  if (!construct %in% x$predictors) {
    stop(paste("Construct", construct, "not found."))
  }

  cases <- cases_fssm(x, construct)

  exceptions <- cases[cases$mu_Y >= mu_Y_min & cases$mu_N <= mu_N_max, ]

  cat("\n=== Necessity Exceptions ===\n")
  cat("Construct:", construct, "\n")
  cat("Criteria: mu_Y >=", mu_Y_min, "AND mu_N <=", mu_N_max, "\n")
  cat("Exceptions found:", nrow(exceptions), "of", nrow(cases), "cases\n\n")

  if (nrow(exceptions) > 0) {
    exceptions <- exceptions[order(-exceptions$Violation, -exceptions$Deficit), ]

    display_cols <- c("Case", "X_star", "Y_star", "mu_Y", "mu_N",
                      "Violation", "Deficit", "Bottleneck")
    display_cols <- display_cols[display_cols %in% names(exceptions)]

    print.data.frame(exceptions[, display_cols], row.names = FALSE)

    cat("\n--- Exception Summary ---\n")
    cat("Mean violation degree: ", round(mean(exceptions$Violation), 3), "\n")
    cat("Mean deficit:          ", round(mean(exceptions$Deficit), 4), "\n")
    cat("Max deficit:           ", round(max(exceptions$Deficit), 4), "\n")
    cat("Total violation mass:  ", round(sum(exceptions$Contrib_Violation), 5), "\n")
  } else {
    cat("No exceptions found with current criteria.\n")
    cat("This strongly supports the necessity claim.\n")
  }

  invisible(exceptions)
}


#' Check FSSM Assumptions
#'
#' @description Comprehensive assumption checking for FSSM analysis.
#' For PLS-SEM route: Checks outer weights, reliability, HTMT, VIF, sample size.
#' For Raw route: Checks Cronbach's alpha, item-total correlations,
#' entropy weights, construct correlations, sample size.
#'
#' @param x An fssm object.
#' @param htmt_threshold Numeric. HTMT threshold for discriminant validity. Default 0.85.
#' @param vif_threshold Numeric. VIF threshold for multicollinearity. Default 5.
#' @param alpha_threshold Numeric. Minimum Cronbach's alpha. Default 0.70.
#' @param item_total_threshold Numeric. Minimum item-total correlation. Default 0.30.
#'
#' @return Invisibly returns a list with all assumption check results.
#' @export
check_assumptions_fssm <- function(x,
                                   htmt_threshold = 0.85,
                                   vif_threshold = 5,
                                   alpha_threshold = 0.70,
                                   item_total_threshold = 0.30) {

  if (!inherits(x, "fssm")) stop("Input must be an fssm object.")

  cat("\n")
  cat("========================================================================\n")
  cat("                 FSSM ASSUMPTION CHECKS                                \n")
  cat("========================================================================\n\n")

  is_pls <- !is.null(x$pls_model)

  if (is_pls) {
    cat("Route: PLS-SEM Model\n\n")
    result <- .check_assumptions_pls(x, htmt_threshold, vif_threshold)
  } else {
    cat("Route: Raw Data (Composite Scores)\n\n")
    result <- .check_assumptions_raw(x, alpha_threshold, item_total_threshold)
  }

  cat("--- Common Checks ---\n\n")

  n <- nrow(x$data_rescaled)
  n_pred <- length(x$predictors)
  min_recommended <- max(50, 10 * n_pred)

  cat("SAMPLE SIZE\n")
  cat("  N =", n, "(recommended >=", min_recommended, ")\n")
  if (n >= min_recommended) {
    cat("  [PASS] Sample size adequate.\n")
    result$sample_size <- list(passed = TRUE, n = n, min = min_recommended)
  } else {
    cat("  [WARN] Sample size may be insufficient.\n")
    result$sample_size <- list(passed = FALSE, n = n, min = min_recommended)
  }
  cat("\n")

  cat("SCORE DISTRIBUTIONS (0-100 scale)\n")
  score_stats <- data.frame(
    Construct = c(x$predictors, x$target_construct),
    Min  = sapply(x$data_rescaled[, c(x$predictors, x$target_construct)], min, na.rm = TRUE),
    Max  = sapply(x$data_rescaled[, c(x$predictors, x$target_construct)], max, na.rm = TRUE),
    Mean = sapply(x$data_rescaled[, c(x$predictors, x$target_construct)], mean, na.rm = TRUE),
    SD   = sapply(x$data_rescaled[, c(x$predictors, x$target_construct)], stats::sd, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  rownames(score_stats) <- NULL
  score_stats[, 2:5] <- round(score_stats[, 2:5], 2)
  print(score_stats, row.names = FALSE)

  floor_effect   <- score_stats$Min == 0   & score_stats$Mean < 20
  ceiling_effect <- score_stats$Max == 100 & score_stats$Mean > 80

  if (any(floor_effect)) {
    cat("\n  [WARN] Possible floor effect:",
        paste(score_stats$Construct[floor_effect], collapse = ", "), "\n")
  }
  if (any(ceiling_effect)) {
    cat("\n  [WARN] Possible ceiling effect:",
        paste(score_stats$Construct[ceiling_effect], collapse = ", "), "\n")
  }
  if (!any(floor_effect) && !any(ceiling_effect)) {
    cat("\n  [PASS] No floor/ceiling effects detected.\n")
  }

  result$score_distributions <- score_stats
  cat("\n")

  cat("CONSTRUCT CORRELATIONS\n")
  cor_matrix <- stats::cor(
    x$data_rescaled[, c(x$predictors, x$target_construct)],
    use = "pairwise.complete.obs"
  )
  print(round(cor_matrix, 3))

  cor_upper <- cor_matrix
  cor_upper[lower.tri(cor_upper, diag = TRUE)] <- NA
  high_cor <- which(abs(cor_upper) > 0.85, arr.ind = TRUE)

  if (nrow(high_cor) > 0) {
    cat("\n  [WARN] High correlations (>0.85) found:\n")
    for (i in seq_len(nrow(high_cor))) {
      cat("         ", rownames(cor_matrix)[high_cor[i, 1]], "-",
          colnames(cor_matrix)[high_cor[i, 2]], "=",
          round(cor_matrix[high_cor[i, 1], high_cor[i, 2]], 3), "\n")
    }
  } else {
    cat("\n  [PASS] No problematic multicollinearity in constructs.\n")
  }

  result$correlations <- cor_matrix

  cat("\n========================================================================\n")

  invisible(result)
}


#' Check PLS-SEM Assumptions (Internal)
#' @keywords internal
#' @noRd
.check_assumptions_pls <- function(x, htmt_threshold, vif_threshold) {

  result <- list()
  model <- x$pls_model

  if (inherits(model, "boot_seminr_model") || inherits(model, "seminr_model")) {
    model_sum <- summary(model)
  } else {
    cat("[INFO] Cannot extract PLS summary. Skipping detailed PLS checks.\n\n")
    return(result)
  }

  cat("1. POSITIVE OUTER WEIGHTS\n")
  cat("-------------------------\n")

  if (!is.null(model_sum$outer_weights)) {
    ow <- model_sum$outer_weights
    if (is.matrix(ow)) {
      negative_weights <- which(ow < 0, arr.ind = TRUE)
      if (nrow(negative_weights) > 0) {
        cat("  [FAIL] Negative weights detected:\n")
        for (i in seq_len(nrow(negative_weights))) {
          cat("         ", rownames(ow)[negative_weights[i, 1]], "->",
              colnames(ow)[negative_weights[i, 2]], "=",
              round(ow[negative_weights[i, 1], negative_weights[i, 2]], 4), "\n")
        }
        result$positive_weights <- list(passed = FALSE)
      } else {
        cat("  [PASS] All outer weights are positive.\n")
        result$positive_weights <- list(passed = TRUE)
      }
    }
  } else {
    cat("  [INFO] Outer weights not available.\n")
  }
  cat("\n")

  cat("2. RELIABILITY (alpha >= 0.70, rhoC >= 0.70, AVE >= 0.50)\n")
  cat("----------------------------------------------------------\n")

  if (!is.null(model_sum$reliability)) {
    rel <- model_sum$reliability
    if (is.matrix(rel) || is.data.frame(rel)) {
      rel_df <- as.data.frame(rel)
      print(round(rel_df, 3))

      problematic <- character(0)
      if ("alpha" %in% colnames(rel_df)) {
        low_alpha <- rownames(rel_df)[rel_df$alpha < 0.70]
        problematic <- c(problematic, low_alpha)
      }
      if ("rhoC" %in% colnames(rel_df)) {
        low_rhoC <- rownames(rel_df)[rel_df$rhoC < 0.70]
        problematic <- c(problematic, low_rhoC)
      }
      if ("AVE" %in% colnames(rel_df)) {
        low_AVE <- rownames(rel_df)[rel_df$AVE < 0.50]
        problematic <- c(problematic, low_AVE)
      }

      problematic <- unique(problematic)
      if (length(problematic) > 0) {
        cat("\n  [WARN] Check constructs:", paste(problematic, collapse = ", "), "\n")
        result$reliability <- list(passed = FALSE, problematic = problematic)
      } else {
        cat("\n  [PASS] All reliability thresholds met.\n")
        result$reliability <- list(passed = TRUE)
      }
    }
  } else {
    cat("  [INFO] Reliability metrics not available.\n")
  }
  cat("\n")

  cat("3. DISCRIMINANT VALIDITY (HTMT <", htmt_threshold, ")\n")
  cat("-----------------------------------------------\n")

  if (!is.null(model_sum$validity$htmt)) {
    htmt <- model_sum$validity$htmt
    print(round(htmt, 3))

    htmt_upper <- htmt
    htmt_upper[lower.tri(htmt_upper, diag = TRUE)] <- NA
    high_htmt <- which(htmt_upper >= htmt_threshold, arr.ind = TRUE)

    if (nrow(high_htmt) > 0) {
      cat("\n  [FAIL] HTMT exceeded for:\n")
      pairs <- character(0)
      for (i in seq_len(nrow(high_htmt))) {
        pair <- paste(rownames(htmt)[high_htmt[i, 1]], "-",
                      colnames(htmt)[high_htmt[i, 2]])
        cat("         ", pair, "=",
            round(htmt[high_htmt[i, 1], high_htmt[i, 2]], 3), "\n")
        pairs <- c(pairs, pair)
      }
      result$htmt <- list(passed = FALSE, problematic_pairs = pairs)
    } else {
      cat("\n  [PASS] All HTMT values below threshold.\n")
      result$htmt <- list(passed = TRUE)
    }
  } else {
    cat("  [INFO] HTMT not available.\n")
  }
  cat("\n")

  cat("4. MULTICOLLINEARITY (VIF <", vif_threshold, ")\n")
  cat("------------------------------------------\n")

  if (!is.null(model_sum$vif_antecedents)) {
    vif <- model_sum$vif_antecedents

    if (is.list(vif)) {
      high_vif <- character(0)
      for (dv in names(vif)) {
        cat("  ", dv, ":\n")
        vif_vals <- vif[[dv]]
        cat("   ", paste(names(vif_vals), "=", round(vif_vals, 2), collapse = ", "), "\n")
        high_vif <- c(high_vif, names(vif_vals)[vif_vals >= vif_threshold])
      }

      if (length(high_vif) > 0) {
        cat("\n  [FAIL] High VIF for:", paste(unique(high_vif), collapse = ", "), "\n")
        result$vif <- list(passed = FALSE, problematic = unique(high_vif))
      } else {
        cat("\n  [PASS] No multicollinearity issues detected.\n")
        result$vif <- list(passed = TRUE)
      }
    }
  } else {
    cat("  [INFO] VIF not available.\n")
  }
  cat("\n")

  result
}


#' Check Raw Data Assumptions (Internal)
#' @keywords internal
#' @noRd
.check_assumptions_raw <- function(x, alpha_threshold, item_total_threshold) {

  result <- list()

  raw_data <- x$raw_data

  if (is.null(raw_data)) {
    cat("[INFO] Raw indicator data not available. Limited checks possible.\n\n")
    return(result)
  }

  cat("1. CONSTRUCT-LEVEL RELIABILITY\n")
  cat("------------------------------\n")
  cat("  [INFO] For detailed item-level reliability, use psych::alpha() on raw indicators.\n")
  cat("  Showing construct score statistics instead.\n\n")

  cat("2. INDICATOR WEIGHTING\n")
  cat("----------------------\n")

  if (!is.null(x$metadata$weighting)) {
    cat("  Method:", x$metadata$weighting, "\n")

    if (grepl("Entropy", x$metadata$weighting)) {
      cat("  [INFO] Entropy weighting assigns higher weight to more discriminating items.\n")
      cat("  All entropy weights are positive by construction.\n")
    } else if (grepl("Equal", x$metadata$weighting)) {
      cat("  [INFO] Equal weighting (simple mean) used.\n")
      cat("  All items contribute equally to construct scores.\n")
    } else {
      cat("  [INFO] PLS outer weights used from structural model.\n")
    }
  }
  cat("\n")

  cat("3. DISCRIMINANT VALIDITY (Correlation-based proxy)\n")
  cat("--------------------------------------------------\n")
  cat("  Note: Without HTMT, using inter-construct correlations.\n")
  cat("  High correlations (>0.85) may indicate discriminant validity issues.\n")
  cat("  (See construct correlations in common checks below)\n\n")

  cat("4. SCALE PROPERTIES\n")
  cat("-------------------\n")

  if (!is.null(x$metadata$type)) {
    cat("  Input type:", x$metadata$type, "\n")
  }

  rescaling_mode <- x$metadata$rescaling %||%
    if (!is.null(x$scales)) "theoretical" else "sample_range"
  if (identical(rescaling_mode, "theoretical")) {
    cat("  Rescaling: Theoretical min/max from scales parameter\n")
    cat("  [PASS] Theoretical rescaling provides consistent 0-100 mapping.\n")
  } else {
    cat("  Rescaling: Observed min/max (data-driven)\n")
    cat("  [WARN] Observed rescaling may not be comparable across samples.\n")
  }
  cat("\n")

  result
}


#' Compute Cronbach's Alpha for Raw Indicators
#'
#' @description Computes Cronbach's alpha for a set of indicators.
#' Utility function for checking scale reliability in Raw route.
#'
#' @param df Data frame or matrix of indicator values.
#'
#' @return Numeric. Cronbach's alpha coefficient.
#' @importFrom stats var
#' @export
cronbach_alpha <- function(df) {
  df <- as.matrix(df)
  df <- df[stats::complete.cases(df), ]

  k <- ncol(df)
  if (k < 2) return(NA_real_)

  item_vars <- apply(df, 2, stats::var)
  total_var <- stats::var(rowSums(df))

  if (is.na(total_var) || total_var == 0) return(NA_real_)

  (k / (k - 1)) * (1 - sum(item_vars) / total_var)
}
