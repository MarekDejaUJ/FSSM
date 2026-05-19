# Internal helpers for robust NCA call handling.
# These operate on a local nca_data copy only — never on lv_df or any column
# consumed by membership, weighting, matching, or claims.

# ---- .fssm_prepare_nca_data --------------------------------------------------

#' Prepare NCA data: coerce to numeric and drop non-finite rows
#'
#' @param data data.frame
#' @param x character vector of predictor column names
#' @param y character name of outcome column
#' @return data.frame with only finite numeric rows
#' @keywords internal
.fssm_prepare_nca_data <- function(data, x, y) {
  cols <- unique(c(x, y))
  d <- data[, cols, drop = FALSE]
  for (col in cols) {
    d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
  }
  keep <- apply(d, 1, function(row) all(is.finite(row)))
  d <- d[keep, , drop = FALSE]
  if (nrow(d) == 0L) {
    stop("NCA data has no complete finite rows.", call. = FALSE)
  }
  d
}

# ---- .fssm_unique_nca_geometry -----------------------------------------------

#' Deduplicate (X, Y) rows for FDH geometry
#'
#' @param data data.frame
#' @param x character vector of predictor column names
#' @param y character name of outcome column
#' @return data.frame with unique rows across x and y columns
#' @keywords internal
.fssm_unique_nca_geometry <- function(data, x, y) {
  cols <- unique(c(x, y))
  unique(data[, cols, drop = FALSE])
}

# ---- .fssm_jitter_nca_ties ---------------------------------------------------

#' Apply symmetric tie-breaking jitter to selected columns
#'
#' @param data data.frame
#' @param cols character vector of column names to jitter
#' @param eps numeric; half-width of per-rank offset (default 1e-8)
#' @return data.frame with jittered values in `cols`
#' @keywords internal
.fssm_jitter_nca_ties <- function(data, cols, eps = 1e-8) {
  for (col in cols) {
    values <- data[[col]]
    dup_group <- stats::ave(seq_along(values), values, FUN = seq_along)
    dup_count <- stats::ave(seq_along(values), values, FUN = length)
    offset <- (dup_group - (dup_count + 1) / 2) * eps
    data[[col]] <- values + offset
  }
  data
}

# ---- .fssm_safe_nca_analysis -------------------------------------------------

#' Attempt NCA analysis with progressive fallbacks
#'
#' Tries three data variants in order: `full`, `unique`, `jittered_unique`.
#' Returns on the first successful call.
#'
#' @param data data.frame (already prepared/coerced)
#' @param x character vector of predictor names
#' @param y character name of outcome
#' @param ... additional arguments forwarded to `NCA::nca_analysis`
#' @param context character; label used in the returned list (e.g. `"significance"`)
#' @param allow_jitter logical; whether to attempt jitter as a last resort
#' @return named list: `ok`, `result`, `attempt`, `context`, `n_original`,
#'   `n_attempt`, `n_unique`, `errors`
#' @keywords internal
.fssm_safe_nca_analysis <- function(data, x, y, ...,
                                    context = "nca",
                                    allow_jitter = TRUE) {
  n_original <- nrow(data)
  unique_data <- .fssm_unique_nca_geometry(data, x, y)
  n_unique <- nrow(unique_data)

  all_cols <- unique(c(x, y))
  jitter_data <- .fssm_jitter_nca_ties(unique_data, cols = all_cols)

  attempts <- list(
    full   = data,
    unique = unique_data
  )
  if (allow_jitter) {
    attempts$jittered_unique <- jitter_data
  }

  errors <- list()
  for (nm in names(attempts)) {
    attempt_data <- attempts[[nm]]
    res <- tryCatch(
      NCA::nca_analysis(data = attempt_data, x = x, y = y, ...),
      error = function(e) e
    )
    if (inherits(res, "error")) {
      errors[[nm]] <- conditionMessage(res)
    } else {
      return(list(
        ok         = TRUE,
        result     = res,
        attempt    = nm,
        context    = context,
        n_original = n_original,
        n_attempt  = nrow(attempt_data),
        n_unique   = n_unique,
        errors     = errors
      ))
    }
  }

  list(
    ok         = FALSE,
    result     = NULL,
    attempt    = NA_character_,
    context    = context,
    n_original = n_original,
    n_attempt  = NA_integer_,
    n_unique   = n_unique,
    errors     = errors
  )
}
