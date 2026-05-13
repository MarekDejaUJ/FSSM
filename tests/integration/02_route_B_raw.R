# =============================================================================
# Route B: Raw data with entropy / equal indicator weighting
# Tests on tam_data (B1-B5) and fssm_sim_data (C1-C2)
# =============================================================================
# Expects 00_setup.R to have been sourced first.

# -- tam_data extractions (Raw route) -----------------------------------------
banner("Extracting Raw composites from tam_data (entropy + equal)")

tam_raw_entropy <- fssm_extract(
  input               = tam_data,
  syntax              = fssm_syntax,
  scales              = my_scales,
  target_construct    = "Technology_Use",
  treatment_construct = "Adoption_Intention",
  indicator_weighting = "entropy"
)

tam_raw_equal <- fssm_extract(
  input               = tam_data,
  syntax              = fssm_syntax,
  scales              = my_scales,
  target_construct    = "Technology_Use",
  treatment_construct = "Adoption_Intention",
  indicator_weighting = "equal"
)

# -- B1: entropy, no confounders ----------------------------------------------
banner("ROUTE B1: Raw + entropy, no confounders, uniform weights")
B1 <- fssm(
  input            = tam_raw_entropy,
  target_construct = "Technology_Use",
  target_level     = 85,
  confounders      = NULL,
  nca_rep          = NCA_REP
)
run_diagnostics(B1, "B1_raw_entropy_uniform", pick_predictor = "Adoption_Intention")

# -- B2: entropy + GPS --------------------------------------------------------
banner("ROUTE B2: Raw + entropy, confounders = c(Age, Gender), GPS")
B2 <- fssm(
  input            = tam_raw_entropy,
  target_construct = "Technology_Use",
  target_level     = 85,
  confounders      = c("Age", "Gender"),
  weighting        = "gps",
  nca_rep          = NCA_REP
)
run_diagnostics(B2, "B2_raw_entropy_gps", pick_predictor = "Adoption_Intention")

# -- B3: entropy + binary IPW -------------------------------------------------
banner("ROUTE B3: Raw + entropy, confounders = c(Age, Gender), binary IPW")
B3 <- fssm(
  input            = tam_raw_entropy,
  target_construct = "Technology_Use",
  target_level     = 85,
  confounders      = c("Age", "Gender"),
  weighting        = "binary",
  nca_rep          = NCA_REP
)
run_diagnostics(B3, "B3_raw_entropy_binary", pick_predictor = "Adoption_Intention")

# -- B4: equal weighting, no confounders --------------------------------------
banner("ROUTE B4: Raw + equal, no confounders, uniform weights")
B4 <- fssm(
  input            = tam_raw_equal,
  target_construct = "Technology_Use",
  target_level     = 85,
  confounders      = NULL,
  nca_rep          = NCA_REP
)
run_diagnostics(B4, "B4_raw_equal_uniform", pick_predictor = "Adoption_Intention")

# -- B5: equal + GPS ----------------------------------------------------------
banner("ROUTE B5: Raw + equal, confounders = c(Age, Gender), GPS")
B5 <- fssm(
  input            = tam_raw_equal,
  target_construct = "Technology_Use",
  target_level     = 85,
  confounders      = c("Age", "Gender"),
  weighting        = "gps",
  nca_rep          = NCA_REP
)
run_diagnostics(B5, "B5_raw_equal_gps", pick_predictor = "Adoption_Intention")

# -- fssm_sim_data: categorical confounders -----------------------------------
banner("Extracting Raw composites from fssm_sim_data (entropy)")

sim_raw_entropy <- fssm_extract(
  input               = fssm_sim_data,
  syntax              = sim_syntax_raw,
  scales              = sim_scales,
  target_construct    = "IB",
  treatment_construct = "IL",
  indicator_weighting = "entropy"
)

# -- C1: sim + entropy, no confounders ----------------------------------------
banner("ROUTE C1: fssm_sim + entropy, no confounders")
C1 <- fssm(
  input            = sim_raw_entropy,
  target_construct = "IB",
  target_level     = 75,
  confounders      = NULL,
  nca_rep          = NCA_REP
)
run_diagnostics(C1, "C1_sim_entropy_uniform", pick_predictor = "IL")

# -- C2: sim + entropy + GPS with categorical confounders ---------------------
banner("ROUTE C2: fssm_sim + entropy, confounders = c(Age_Group, Discipline), GPS")
C2 <- fssm(
  input            = sim_raw_entropy,
  target_construct = "IB",
  target_level     = 75,
  confounders      = c("Age_Group", "Discipline"),
  weighting        = "gps",
  nca_rep          = NCA_REP
)
run_diagnostics(C2, "C2_sim_entropy_gps", pick_predictor = "IL")

# -- Side-by-side comparisons --------------------------------------------------
banner("ROUTE B (tam_data): Fuzzy claims B1 uniform vs B2 GPS vs B3 binary")
comp_B <- data.frame(
  Construct = B1$results$Construct,
  B1_Alpha  = round(B1$results$Fuzzy_Alpha, 3),
  B2_Alpha  = round(B2$results$Fuzzy_Alpha, 3),
  B3_Alpha  = round(B3$results$Fuzzy_Alpha, 3),
  B1_Delta  = round(B1$results$Fuzzy_Delta, 3),
  B2_Delta  = round(B2$results$Fuzzy_Delta, 3),
  B3_Delta  = round(B3$results$Fuzzy_Delta, 3)
)
print(comp_B, row.names = FALSE)

banner("ROUTE B (tam_data): Entropy vs Equal indicator weighting (no confounders)")
comp_BE <- data.frame(
  Construct     = B1$results$Construct,
  Entropy_Perf  = round(B1$results$Performance, 2),
  Equal_Perf    = round(B4$results$Performance, 2),
  Entropy_Alpha = round(B1$results$Fuzzy_Alpha, 3),
  Equal_Alpha   = round(B4$results$Fuzzy_Alpha, 3),
  Entropy_Delta = round(B1$results$Fuzzy_Delta, 3),
  Equal_Delta   = round(B4$results$Fuzzy_Delta, 3),
  Entropy_NCA_d = round(B1$results$NCA_d, 3),
  Equal_NCA_d   = round(B4$results$NCA_d, 3)
)
print(comp_BE, row.names = FALSE)
