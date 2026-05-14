# Probe: what does WeightIt actually return for each method we plan to use?
suppressPackageStartupMessages({
  library(WeightIt)
  library(cobalt)
})

cat("WeightIt version:", as.character(packageVersion("WeightIt")), "\n")
cat("cobalt   version:", as.character(packageVersion("cobalt")),   "\n")

set.seed(1)
n <- 200
dat <- data.frame(
  Tt = rbinom(n, 1, .5),
  Z1 = rnorm(n),
  Z2 = rnorm(n)
)

probe <- function(label, ...) {
  cat("\n=== ", label, " ===\n", sep = "")
  W <- weightit(Tt ~ Z1 + Z2, data = dat, ...)
  cat("class            :", paste(class(W), collapse = "/"), "\n")
  cat("$method          :", W$method, "\n")
  cat("$estimand        :", W$estimand, "\n")
  cat("length($weights) :", length(W$weights), "\n")
  cat("sum($weights)    :", sum(W$weights), "\n")
  cat("$ps available?   :", !is.null(W$ps), "\n")
  if (!is.null(W$ps)) cat("length($ps)      :", length(W$ps), "\n")
}

probe("ipw  (glm,  estimand=ATE)",            method = "glm", estimand = "ATE")
probe("sipw (glm,  estimand=ATE, stabilize)", method = "glm", estimand = "ATE",
       stabilize = TRUE)
probe("overlap (glm,  estimand=ATO)",          method = "glm", estimand = "ATO")
probe("matching (glm, estimand=ATT)",          method = "glm", estimand = "ATT")
probe("ebal  (ATE)",                          method = "ebal", estimand = "ATE")
probe("ebal  (ATT)",                          method = "ebal", estimand = "ATT")
probe("cbps  (ATE)",                          method = "cbps", estimand = "ATE")

cat("\n=== bal.tab() smoke ===\n")
W <- weightit(Tt ~ Z1 + Z2, data = dat, method = "glm", estimand = "ATE")
bt <- bal.tab(W, un = TRUE)
print(bt$Balance)
cat("\nmax |Diff.Adj| =", max(abs(bt$Balance$Diff.Adj)), "\n")
