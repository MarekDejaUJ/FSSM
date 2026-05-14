devtools::load_all(quiet = TRUE)
set.seed(1)
n <- 100
dat <- data.frame(Z1 = rnorm(n), Z2 = sample(0:1, n, replace = TRUE))
X <- 50 + 20 * dat[["Z1"]] + 10 * dat[["Z2"]] + rnorm(n, sd = 5)
muS <- pmax(0, pmin(1, (X - 50) / 50))

cat("--- method = none ---\n")
w0 <- compute_fssm_weights(X_star = X, mu_S = muS, T_X = 50, data = dat,
                           confounders = NULL, method = "none")
cat("method=", w0[["method"]], " estimand=", w0[["estimand"]],
    " sum(w)=", sum(w0[["weights"]]), "\n")

cat("--- method = gps ---\n")
w1 <- compute_fssm_weights(X_star = X, mu_S = muS, T_X = 50, data = dat,
                           confounders = c("Z1", "Z2"), method = "gps")
cat("method=", w1[["method"]], " estimand=", w1[["estimand"]],
    " sum(w)=", sum(w1[["weights"]]), "\n")
cat("ess=", w1[["diagnostics"]][["ess"]],
    " ess_ratio=", w1[["diagnostics"]][["ess_ratio"]], "\n")

cat("--- method = binary ---\n")
w2 <- compute_fssm_weights(X_star = X, mu_S = muS, T_X = 50, data = dat,
                           confounders = c("Z1", "Z2"), method = "binary")
cat("method=", w2[["method"]], " estimand=", w2[["estimand"]],
    " sum(w)=", sum(w2[["weights"]]), "\n")

cat("--- legacy parity GPS:",
    isTRUE(all.equal(calculate_gps_weights(muS, dat[, c("Z1","Z2")])[["weights"]],
                     w1[["weights"]])), "\n")
cat("--- legacy parity binary:",
    isTRUE(all.equal(calculate_binary_weights(X, 50, dat[, c("Z1","Z2")])[["weights"]],
                     w2[["weights"]])), "\n")

cat("--- ipw alias parity:",
    isTRUE(all.equal(w2[["weights"]],
      compute_fssm_weights(X_star = X, mu_S = muS, T_X = 50, data = dat,
                           confounders = c("Z1","Z2"), method = "ipw")[["weights"]])),
    "\n")

cat("--- Phase 2 stub error ---\n")
e <- tryCatch(
  compute_fssm_weights(X_star = X, mu_S = muS, T_X = 50, data = dat,
                       confounders = c("Z1","Z2"), method = "sipw"),
  error = function(e) conditionMessage(e)
)
cat("caught:", e, "\n")

cat("--- missing T_X for binary ---\n")
e2 <- tryCatch(
  compute_fssm_weights(X_star = X, mu_S = muS, T_X = NULL, data = dat,
                       confounders = c("Z1","Z2"), method = "binary"),
  error = function(e) conditionMessage(e)
)
cat("caught:", e2, "\n")

cat("--- missing column ---\n")
e3 <- tryCatch(
  compute_fssm_weights(X_star = X, mu_S = muS, T_X = 50, data = dat,
                       confounders = c("Z1", "Z99"), method = "gps"),
  error = function(e) conditionMessage(e)
)
cat("caught:", e3, "\n")
