# =============================================================================
# Route A: PLS-SEM with tam_data
# A1: no confounders (uniform weights)
# A2: GPS weighting (Age + Gender)
# A3: Binary IPW (Age + Gender)
# =============================================================================
# Expects 00_setup.R to have been sourced first.

banner("ROUTE A1: PLS-SEM, no confounders, uniform weights")

A1 <- fssm(
  input            = boot_tam,
  target_construct = "Technology_Use",
  data             = tam_data,
  scales           = my_scales,
  target_level     = 85,
  confounders      = NULL,
  nca_rep          = NCA_REP,
  pls_model        = tam_pls
)
run_diagnostics(A1, "A1_pls_uniform", pick_predictor = "Adoption_Intention")

banner("ROUTE A2: PLS-SEM, confounders = c(Age, Gender), weighting = GPS")

A2 <- fssm(
  input            = boot_tam,
  target_construct = "Technology_Use",
  data             = tam_data,
  scales           = my_scales,
  target_level     = 85,
  confounders      = c("Age", "Gender"),
  weighting        = "gps",
  nca_rep          = NCA_REP,
  pls_model        = tam_pls
)
run_diagnostics(A2, "A2_pls_gps", pick_predictor = "Adoption_Intention")

banner("ROUTE A3: PLS-SEM, confounders = c(Age, Gender), weighting = binary IPW")

A3 <- fssm(
  input            = boot_tam,
  target_construct = "Technology_Use",
  data             = tam_data,
  scales           = my_scales,
  target_level     = 85,
  confounders      = c("Age", "Gender"),
  weighting        = "binary",
  nca_rep          = NCA_REP,
  pls_model        = tam_pls
)
run_diagnostics(A3, "A3_pls_binary", pick_predictor = "Adoption_Intention")

# -- Side-by-side comparison of fuzzy claims across A1/A2/A3 ------------------
banner("ROUTE A: Side-by-side fuzzy claims (A1 uniform vs A2 GPS vs A3 binary)")

comp_A <- data.frame(
  Construct  = A1$results$Construct,
  A1_Alpha   = round(A1$results$Fuzzy_Alpha,   3),
  A2_Alpha   = round(A2$results$Fuzzy_Alpha,   3),
  A3_Alpha   = round(A3$results$Fuzzy_Alpha,   3),
  A1_Delta   = round(A1$results$Fuzzy_Delta,   3),
  A2_Delta   = round(A2$results$Fuzzy_Delta,   3),
  A3_Delta   = round(A3$results$Fuzzy_Delta,   3),
  A1_Epsilon = round(A1$results$Fuzzy_Epsilon, 3),
  A2_Epsilon = round(A2$results$Fuzzy_Epsilon, 3),
  A3_Epsilon = round(A3$results$Fuzzy_Epsilon, 3),
  A1_Beta    = round(A1$results$Fuzzy_Beta,    3),
  A2_Beta    = round(A2$results$Fuzzy_Beta,    3),
  A3_Beta    = round(A3$results$Fuzzy_Beta,    3)
)
print(comp_A, row.names = FALSE)
