# Shared fixtures for testthat tests.
# Loaded automatically by testthat before any test files run.

# A small reproducible toy frame used by dispatcher and helper tests.
# n is large enough that ebal / cbps converge on the binary indicator.
.toy_weights_fixture <- function(seed = 1L, n = 200L) {
  withr::local_seed(seed)
  dat <- data.frame(
    Z1 = rnorm(n),
    Z2 = sample(0:1, n, replace = TRUE),
    Z3 = factor(sample(c("a", "b", "c"), n, replace = TRUE))
  )
  X <- 50 + 15 * dat$Z1 + 8 * dat$Z2 + rnorm(n, sd = 5)
  list(
    n   = n,
    dat = dat,
    X   = X,
    mu_S = pmax(0, pmin(1, (X - 50) / 50)),
    T_X = 50
  )
}

# A modest tam_data-based Route-B fixture used by integration tests.
# Wrapped in skip_if_not() so individual tests opt in cheaply.
.tam_raw_fixture <- function() {
  data("tam_data", package = "fssm")
  my_scales <- list(
    PU_01  = c(1, 5), PU_02  = c(1, 5), PU_03  = c(1, 5),
    CO_01  = c(1, 5), CO_02  = c(1, 5), CO_03  = c(1, 5),
    EOU_01 = c(1, 5), EOU_02 = c(1, 5), EOU_03 = c(1, 5),
    EMV_01 = c(1, 5), EMV_02 = c(1, 5), EMV_03 = c(1, 5),
    AD_01  = c(1, 5), AD_02  = c(1, 5), AD_03  = c(1, 5),
    USE_01 = c(1, 7)
  )
  syntax <- "
    Perceived_Usefulness =~ PU_01 + PU_02 + PU_03;
    Compatibility        =~ CO_01 + CO_02 + CO_03;
    Ease_of_Use          =~ EOU_01 + EOU_02 + EOU_03;
    Emotional_Value      =~ EMV_01 + EMV_02 + EMV_03;
    Adoption_Intention   =~ AD_01 + AD_02 + AD_03;
    Technology_Use       =~ USE_01
  "
  fssm_extract(
    input               = tam_data,
    syntax              = syntax,
    scales              = my_scales,
    target_construct    = "Technology_Use",
    treatment_construct = "Adoption_Intention",
    indicator_weighting = "entropy"
  )
}
