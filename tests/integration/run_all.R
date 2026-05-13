# =============================================================================
# Orchestrator: runs the full integration test matrix
# Run from package root:
#   Rscript tests/integration/run_all.R
# Output:
#   tests/integration/out/run_<timestamp>.log    (full text log)
#   tests/integration/out/figures/*.png          (dashboard plots per config)
# =============================================================================

stopifnot(file.exists("DESCRIPTION"))

dir.create("tests/integration/out", showWarnings = FALSE, recursive = TRUE)
log_path <- file.path(
  "tests", "integration", "out",
  paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)
log_con <- file(log_path, open = "wt", encoding = "UTF-8")
sink(log_con, split = TRUE)
sink(log_con, type = "message")

t0 <- Sys.time()
cat("FSSM integration test run\n")
cat("Started:", format(t0), "\n")
cat("R version:", R.version.string, "\n")
cat("Log:", log_path, "\n\n")

success <- TRUE
err_handler <- function(e) {
  cat("\n!!! ERROR:", conditionMessage(e), "\n")
  cat("Call:", paste(deparse(conditionCall(e)), collapse = " "), "\n")
  success <<- FALSE
}

tryCatch({
  source("tests/integration/00_setup.R",     echo = FALSE)
  source("tests/integration/01_route_A_pls.R", echo = FALSE)
  source("tests/integration/02_route_B_raw.R", echo = FALSE)
}, error = err_handler)

t1 <- Sys.time()
cat("\n", strrep("=", 72), "\n", sep = "")
cat("Finished:", format(t1), "\n")
cat("Elapsed: ", format(round(t1 - t0, 1)), "\n")
cat("Status:  ", if (success) "OK" else "FAILED", "\n")
cat(strrep("=", 72), "\n")

sink(type = "message")
sink()
close(log_con)

cat("\nLog written to:", log_path, "\n")
if (!success) quit(status = 1)
