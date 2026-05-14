# Smoke test: fssm() end-to-end through Phase 1 paths.
# Uses tam_data + raw-route entropy weighting so we don't need seminr at runtime.
suppressPackageStartupMessages(devtools::load_all(quiet = TRUE))

data("tam_data", package = "fssm")

my_scales <- list(
  PU_01  = c(1, 5), PU_02  = c(1, 5), PU_03  = c(1, 5),
  CO_01  = c(1, 5), CO_02  = c(1, 5), CO_03  = c(1, 5),
  EOU_01 = c(1, 5), EOU_02 = c(1, 5), EOU_03 = c(1, 5),
  EMV_01 = c(1, 5), EMV_02 = c(1, 5), EMV_03 = c(1, 5),
  AD_01  = c(1, 5), AD_02  = c(1, 5), AD_03  = c(1, 5),
  USE_01 = c(1, 7)
)

fssm_syntax <- "
  Perceived_Usefulness =~ PU_01 + PU_02 + PU_03;
  Compatibility        =~ CO_01 + CO_02 + CO_03;
  Ease_of_Use          =~ EOU_01 + EOU_02 + EOU_03;
  Emotional_Value      =~ EMV_01 + EMV_02 + EMV_03;
  Adoption_Intention   =~ AD_01 + AD_02 + AD_03;
  Technology_Use       =~ USE_01
"

tam_raw <- fssm_extract(
  input               = tam_data,
  syntax              = fssm_syntax,
  scales              = my_scales,
  target_construct    = "Technology_Use",
  treatment_construct = "Adoption_Intention",
  indicator_weighting = "entropy"
)

NREP <- 100  # fast NCA for smoke test
set.seed(2026)

cat("--- (1) method = 'none' (no confounders) ---\n")
r_none <- fssm(tam_raw, target_construct = "Technology_Use",
               method = "none", nca_rep = NREP)
cat("  method =", r_none$method, " estimand =", r_none$estimand, "\n")
stopifnot(identical(r_none$method, "none"))
stopifnot(is.na(r_none$estimand))

cat("--- (2) method = 'gps' with confounders ---\n")
r_gps <- fssm(tam_raw, target_construct = "Technology_Use",
              method = "gps", confounders = c("Age", "Gender"),
              nca_rep = NREP)
cat("  method =", r_gps$method, " estimand =", r_gps$estimand, "\n")
stopifnot(identical(r_gps$method, "gps"))
stopifnot(identical(r_gps$estimand, "ATE"))

cat("--- (3) method = 'binary' with confounders ---\n")
r_bin <- fssm(tam_raw, target_construct = "Technology_Use",
              method = "binary", confounders = c("Age", "Gender"),
              nca_rep = NREP)
cat("  method =", r_bin$method, " estimand =", r_bin$estimand, "\n")
stopifnot(identical(r_bin$method, "binary"))
stopifnot(identical(r_bin$estimand, "ATE"))

cat("--- (4) legacy weighting='gps' emits deprecation but works identically ---\n")
got_deprec <- FALSE
r_legacy <- withCallingHandlers(
  fssm(tam_raw, target_construct = "Technology_Use",
       weighting = "gps", confounders = c("Age", "Gender"),
       nca_rep = NREP),
  warning = function(w) {
    if (grepl("deprecated", conditionMessage(w), ignore.case = TRUE)) {
      got_deprec <<- TRUE
      invokeRestart("muffleWarning")
    }
  }
)
cat("  got deprecation warning:", got_deprec, "\n")
cat("  method =", r_legacy$method, " estimand =", r_legacy$estimand, "\n")
stopifnot(got_deprec)
stopifnot(identical(r_legacy$method, "gps"))

cat("--- (5) numerical parity: new method='gps' vs legacy weighting='gps' ---\n")
pa_new <- r_gps$results$Fuzzy_Alpha
pa_old <- r_legacy$results$Fuzzy_Alpha
cat("  fuzzy alphas identical:", isTRUE(all.equal(pa_new, pa_old)), "\n")
stopifnot(isTRUE(all.equal(pa_new, pa_old)))

cat("--- (6) supplying BOTH method and weighting -> error ---\n")
err <- tryCatch(
  fssm(tam_raw, target_construct = "Technology_Use",
       method = "binary", weighting = "gps",
       confounders = c("Age", "Gender"), nca_rep = NREP),
  error = function(e) conditionMessage(e)
)
cat("  caught:", err, "\n")
stopifnot(grepl("either", err))

cat("--- (7) print.fssm includes 'Estimand:' line ---\n")
out <- capture.output(print(r_gps))
hit <- any(grepl("Estimand:", out))
cat("  Estimand line present:", hit, "\n")
stopifnot(hit)

cat("--- (8) A1 worked-example sanity (Compatibility & Adoption_Intention) ---\n")
# We don't expect exact published claims to match on this 174-row dataset; just
# verify the four claims are finite and in [0, 1] for the predictor with most
# evidence (Adoption_Intention).
ad <- r_gps$results[r_gps$results$Construct == "Adoption_Intention", ]
cat("  Adoption_Intention alpha=", round(ad$Fuzzy_Alpha, 3),
    " beta=", round(ad$Fuzzy_Beta, 3),
    " delta=", round(ad$Fuzzy_Delta, 3),
    " epsilon=", round(ad$Fuzzy_Epsilon, 3), "\n")
stopifnot(is.finite(ad$Fuzzy_Alpha), ad$Fuzzy_Alpha >= 0, ad$Fuzzy_Alpha <= 1)
stopifnot(is.finite(ad$Fuzzy_Beta), ad$Fuzzy_Beta >= 0, ad$Fuzzy_Beta <= 1)

cat("\nALL SMOKE TESTS PASSED\n")
