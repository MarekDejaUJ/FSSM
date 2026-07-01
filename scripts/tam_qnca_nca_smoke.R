#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  devtools::load_all(".", quiet = TRUE)
})

parse_numeric <- function(x) {
  if (is.numeric(x)) return(x)
  if (is.factor(x)) return(suppressWarnings(as.numeric(levels(x)[x])))
  suppressWarnings(as.numeric(as.character(x)))
}

to_numeric_table <- function(tab, target) {
  out <- as.data.frame(tab, stringsAsFactors = FALSE)
  names(out)[1] <- target
  for (nm in names(out)) out[[nm]] <- parse_numeric(out[[nm]])
  out
}

elapsed <- function(expr) {
  gc()
  timing <- system.time(value <- force(expr))
  list(value = value, elapsed = unname(timing[["elapsed"]]))
}

tam <- read.csv("tam.csv", stringsAsFactors = FALSE)

scales <- list(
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

B <- as.integer(Sys.getenv("FSSM_TAM_B", "1000"))
qnca_cores <- as.integer(Sys.getenv("FSSM_TAM_CORES", "8"))
qnca_cores <- max(1L, min(qnca_cores, parallel::detectCores(logical = TRUE)))
target <- "Technology_Use"
target_level <- 85
grid <- seq(5, 100, by = 5)

cat("TAM QNCA/NCA smoke\n")
cat("  N =", nrow(tam), "\n")
cat("  B =", B, "\n")
cat("  QNCA cores =", qnca_cores, "\n\n")

tam_raw <- fssm_extract(
  input = tam,
  syntax = syntax,
  scales = scales,
  target_construct = target,
  treatment_construct = "Adoption_Intention",
  indicator_weighting = "entropy"
)
stopifnot(identical(tam_raw$metadata$rescaling, "theoretical"))

set.seed(20260701)
qnca_run <- elapsed(fssm(
  input = tam_raw,
  target_construct = target,
  target_level = target_level,
  method = "none",
  nca_rep = B,
  necessity_engine = "QNCA",
  qnca_pi = 1,
  necessity_cores = qnca_cores
))

set.seed(20260701)
nca_run <- elapsed(fssm(
  input = tam_raw,
  target_construct = target,
  target_level = target_level,
  method = "none",
  nca_rep = B,
  necessity_engine = "NCA"
))

res_q <- qnca_run$value
res_n <- nca_run$value
preds <- res_q$predictors

thresholds <- data.frame(
  Construct = preds,
  QNCA_Tx_85 = vapply(preds, function(p) res_q$bottleneck_levels[[p]], numeric(1)),
  NCA_Tx_85 = vapply(preds, function(p) res_n$bottleneck_levels[[p]], numeric(1)),
  QNCA_d = res_q$nca_summary$NCA_d,
  NCA_d = res_n$nca_summary$NCA_d,
  QNCA_p = res_q$nca_summary$NCA_p_value,
  NCA_p = res_n$nca_summary$NCA_p_value,
  stringsAsFactors = FALSE
)
thresholds$Tx_delta <- thresholds$QNCA_Tx_85 - thresholds$NCA_Tx_85
thresholds$d_delta <- thresholds$QNCA_d - thresholds$NCA_d

score_data <- res_q$data_rescaled[, c(preds, target), drop = FALSE]
qnca_bn <- .fssm_qnca_bottleneck_table(
  score_data = score_data,
  predictors = preds,
  target_construct = target,
  pi = 1,
  y_grid = grid
)

nca_bn_safe <- .fssm_safe_nca_analysis(
  data = score_data,
  x = preds,
  y = target,
  ceilings = "ce_fdh",
  corner = 1,
  bottleneck.y = "actual",
  bottleneck.x = "actual",
  steps = c(grid, NA),
  context = "tam_bottleneck"
)
if (!nca_bn_safe$ok) {
  stop("NCA bottleneck table failed: ",
       paste(unlist(nca_bn_safe$errors), collapse = " | "), call. = FALSE)
}
nca_bn <- to_numeric_table(nca_bn_safe$result$bottlenecks$ce_fdh, target)

common_cols <- intersect(names(qnca_bn), names(nca_bn))
bn_delta <- qnca_bn[, common_cols, drop = FALSE]
bn_delta[, preds] <- qnca_bn[, preds, drop = FALSE] - nca_bn[, preds, drop = FALSE]

cat("Runtime\n")
cat("  QNCA elapsed:", round(qnca_run$elapsed, 3), "sec\n")
cat("  NCA  elapsed:", round(nca_run$elapsed, 3), "sec\n")
cat("  Speedup (NCA / QNCA):", round(nca_run$elapsed / qnca_run$elapsed, 2), "x\n\n")

cat("Threshold and d comparison at T_Y = 85\n")
print(thresholds, digits = 4, row.names = FALSE)

cat("\nBottleneck table: QNCA\n")
print(qnca_bn, digits = 4, row.names = FALSE)

cat("\nBottleneck table: NCA\n")
print(nca_bn[, common_cols, drop = FALSE], digits = 4, row.names = FALSE)

cat("\nBottleneck table deltas (QNCA - NCA)\n")
print(bn_delta, digits = 6, row.names = FALSE)

max_tx_delta <- max(abs(thresholds$Tx_delta), na.rm = TRUE)
max_d_delta <- max(abs(thresholds$d_delta), na.rm = TRUE)
max_bn_delta <- max(abs(as.matrix(bn_delta[, preds, drop = FALSE])), na.rm = TRUE)

cat("\nMax abs deltas\n")
cat("  T_X at 85:", signif(max_tx_delta, 6), "\n")
cat("  d:", signif(max_d_delta, 6), "\n")
cat("  bottleneck table:", signif(max_bn_delta, 6), "\n")

stopifnot(max_tx_delta < 1e-3)
stopifnot(max_d_delta < 1e-8)
stopifnot(max_bn_delta < 1e-3)

cat("\nOK: QNCA(pi=1) matches NCA CE-FDH thresholds, d, and 5-point bottleneck table on tam.csv.\n")
