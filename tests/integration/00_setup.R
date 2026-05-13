# =============================================================================
# Integration tests: shared setup
# =============================================================================
# Loaded by run_all.R. Defines:
#   - Constants: NCA_REP, NBOOT, SEED, FIG_DIR
#   - Data: tam_data, fssm_sim_data
#   - Scales lists: my_scales (tam), sim_scales
#   - Raw-route syntax: fssm_syntax (tam), sim_syntax_raw
#   - PLS-SEM model: boot_tam (fitted once, reused for A1/A2/A3)
#   - Helpers: banner(), save_dashboard(), run_diagnostics()
# =============================================================================

suppressPackageStartupMessages({
  library(seminr)
  library(NCA)
  library(ggplot2)
  devtools::load_all(".", quiet = TRUE)
})

# -- Constants ----------------------------------------------------------------
SEED     <- 2026
NCA_REP  <- 1000        # NCA permutations
NBOOT    <- 500         # seminr bootstrap reps
FIG_DIR  <- "tests/integration/out/figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

set.seed(SEED)

# -- Data ---------------------------------------------------------------------
data("tam_data",      package = "fssm")
data("fssm_sim_data", package = "fssm")

# -- Scales (theoretical min/max per indicator) -------------------------------
# tam_data: indicators 1-5, USE_01 is 1-7
my_scales <- list(
  PU_01  = c(1, 5), PU_02  = c(1, 5), PU_03  = c(1, 5),
  CO_01  = c(1, 5), CO_02  = c(1, 5), CO_03  = c(1, 5),
  EOU_01 = c(1, 5), EOU_02 = c(1, 5), EOU_03 = c(1, 5),
  EMV_01 = c(1, 5), EMV_02 = c(1, 5), EMV_03 = c(1, 5),
  AD_01  = c(1, 5), AD_02  = c(1, 5), AD_03  = c(1, 5),
  USE_01 = c(1, 7)
)

# fssm_sim_data: all indicators 1-9
sim_scales <- setNames(
  rep(list(c(1, 9)), 20),
  c(paste0("IM_", 1:4), paste0("IC_", 1:4), paste0("IE_", 1:4),
    paste0("IL_", 1:4), paste0("IB_", 1:4))
)

# -- Raw-route syntax (lavaan-style) ------------------------------------------
fssm_syntax <- "
  Perceived_Usefulness =~ PU_01 + PU_02 + PU_03;
  Compatibility        =~ CO_01 + CO_02 + CO_03;
  Ease_of_Use          =~ EOU_01 + EOU_02 + EOU_03;
  Emotional_Value      =~ EMV_01 + EMV_02 + EMV_03;
  Adoption_Intention   =~ AD_01 + AD_02 + AD_03;
  Technology_Use       =~ USE_01
"

sim_syntax_raw <- "
  IM =~ IM_1 + IM_2 + IM_3 + IM_4;
  IC =~ IC_1 + IC_2 + IC_3 + IC_4;
  IE =~ IE_1 + IE_2 + IE_3 + IE_4;
  IL =~ IL_1 + IL_2 + IL_3 + IL_4;
  IB =~ IB_1 + IB_2 + IB_3 + IB_4
"

# -- PLS-SEM model (TAM-style with Adoption_Intention as mediator) -----------
banner <- function(txt) {
  bar <- strrep("=", 72)
  cat("\n", bar, "\n", txt, "\n", bar, "\n", sep = "")
}

banner("Fitting PLS-SEM model on tam_data (TAM-style with Adoption_Intention mediator)")

tam_mm <- constructs(
  composite("Perceived_Usefulness", multi_items("PU_0",  1:3)),
  composite("Compatibility",        multi_items("CO_0",  1:3)),
  composite("Ease_of_Use",          multi_items("EOU_0", 1:3)),
  composite("Emotional_Value",      multi_items("EMV_0", 1:3)),
  composite("Adoption_Intention",   multi_items("AD_0",  1:3)),
  composite("Technology_Use",       single_item("USE_01"))
)

tam_sm <- relationships(
  paths(from = c("Compatibility", "Perceived_Usefulness",
                 "Ease_of_Use", "Emotional_Value"),
        to   = "Adoption_Intention"),
  paths(from = c("Adoption_Intention", "Compatibility", "Perceived_Usefulness",
                 "Ease_of_Use", "Emotional_Value"),
        to   = "Technology_Use")
)

tam_pls <- estimate_pls(tam_data, tam_mm, tam_sm)
set.seed(SEED)
boot_tam <- bootstrap_model(tam_pls, nboot = NBOOT, cores = 1, seed = SEED)

cat("PLS-SEM model fitted. nboot =", NBOOT, "\n")

# -- Helpers ------------------------------------------------------------------
save_dashboard <- function(result, tag) {
  p <- tryCatch(plot_dashboard(result), error = function(e) {
    cat("  [plot_dashboard FAILED for", tag, "]:", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(p)) {
    fn <- file.path(FIG_DIR, paste0(tag, "_dashboard.png"))
    ggsave(fn, p, width = 12, height = 9, dpi = 100)
    cat("  Saved:", fn, "\n")
  }
}

run_diagnostics <- function(result, tag, pick_predictor = NULL) {
  banner(paste0("DIAGNOSTICS for ", tag))

  cat("\n--- print(result) ---\n")
  print(result)

  cat("\n--- check_fssm(result) ---\n")
  invisible(check_fssm(result))

  cat("\n--- check_assumptions_fssm(result) ---\n")
  invisible(check_assumptions_fssm(result))

  pred <- if (!is.null(pick_predictor)) pick_predictor else result$predictors[1]

  cat("\n--- cases_fssm(result, '", pred, "') ---\n", sep = "")
  print(cases_fssm(result, pred), n = 10)

  cat("\n--- case_summary_fssm(result, '", pred, "') ---\n", sep = "")
  invisible(case_summary_fssm(result, pred))

  cat("\n--- exceptions_fssm(result, '", pred, "') ---\n", sep = "")
  invisible(exceptions_fssm(result, pred))

  save_dashboard(result, tag)
}
