#' Approximate analytic standard errors for FSSM fuzzy claims
#'
#' @param x An `fssm` object.
#'
#' @return A data frame with columns `predictor`, `claim`, `se`, and `method`.
#' @keywords internal
#' @noRd
.analytic_se_fssm <- function(x) {
  if (is.null(x$predictors) || is.null(x$membership) || is.null(x$weights)) {
    return(data.frame(
      predictor = character(0), claim = character(0), se = numeric(0),
      method = character(0), stringsAsFactors = FALSE
    ))
  }

  rows <- lapply(x$predictors, function(pred) {
    mem <- x$membership[[pred]]
    w <- x$weights[[pred]]
    if (is.null(mem) || is.null(w)) return(NULL)

    se <- .analytic_se_membership(mem, w)
    data.frame(
      predictor = pred,
      claim = names(se),
      se = unname(se),
      method = "analytic",
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(
      predictor = character(0), claim = character(0), se = numeric(0),
      method = character(0), stringsAsFactors = FALSE
    )
  }
  rownames(out) <- NULL
  out
}

#' @keywords internal
#' @noRd
.analytic_se_membership <- function(membership, weights) {
  w <- .normalise_weights_safe(weights)
  mu_S <- membership$mu_S
  mu_not_S <- membership$mu_not_S
  mu_N <- membership$mu_N
  mu_Y <- membership$mu_Y

  alpha_if <- .ratio_if(w, mu_S * mu_Y, mu_S)
  eta_if <- .ratio_if(w, mu_Y * mu_N, mu_Y)
  beta_if <- .ratio_if(w, mu_not_S * mu_Y, mu_not_S)
  epsilon_if <- -eta_if$influence
  delta_if <- alpha_if$influence - beta_if$influence

  c(
    alpha = .if_se(alpha_if$influence),
    epsilon = .if_se(epsilon_if),
    delta = .if_se(delta_if),
    beta = .if_se(beta_if$influence)
  )
}

#' @keywords internal
#' @noRd
.ratio_if <- function(weights, numerator, denominator) {
  ok <- is.finite(weights) & is.finite(numerator) & is.finite(denominator)
  w <- weights[ok]
  a <- numerator[ok]
  b <- denominator[ok]
  den <- sum(w * b)
  theta <- if (is.finite(den) && den > 1e-12) sum(w * a) / den else NA_real_
  influence <- rep(NA_real_, length(weights))
  if (is.finite(theta)) {
    influence[ok] <- w * (a - theta * b) / den
  }
  list(theta = theta, influence = influence)
}

#' @keywords internal
#' @noRd
.if_se <- function(influence) {
  influence <- influence[is.finite(influence)]
  if (length(influence) < 2L) return(NA_real_)
  sqrt(sum(influence^2))
}

#' @keywords internal
#' @noRd
.normalise_weights_safe <- function(weights) {
  n <- length(weights)
  if (n == 0L) return(weights)
  weights[!is.finite(weights)] <- NA_real_
  if (anyNA(weights)) weights[is.na(weights)] <- mean(weights, na.rm = TRUE)
  s <- sum(weights, na.rm = TRUE)
  if (!is.finite(s) || s <= 0) return(rep(1 / n, n))
  weights / s
}
