#' Quantile Necessary Condition Analysis (QNCA)
#'
#' QNCA generalises Dul's Necessary Condition Analysis. The deterministic NCA
#' ceiling is the \code{pi = 1} limit of the QNCA frontier family; lowering
#' \code{pi} discards the most efficient cases and raises the necessity floor,
#' trading a controlled amount of crispness for robustness to outliers.
#'
#' The estimator itself stays dependency-light (base R + recommended packages)
#' so it agrees, to floating point, with the Python and Julia siblings.

#' R quantile type 1 (inverse empirical CDF), returning the sample minimum at
#' prob = 0 so that pi = 1 reproduces the CE-FDH boundary exactly.
qnca_quantile_type1 <- function(values, prob) {
  if (length(values) == 0L) return(NA_real_)
  as.numeric(stats::quantile(values, probs = prob, type = 1L, names = FALSE))
}

#' Quantile necessity frontier phi_pi(y), isotonic-fit and carried forward to the
#' scope ceiling so a fixed scope reproduces NCA's effect size.
#'
#' @param X,Y numeric vectors (condition, outcome).
#' @param pi tolerance in (0, 1].
#' @param y_grid numeric grid of outcome levels.
#' @param x_max optional fixed-scope condition ceiling.
#' @return numeric vector of required-X values, one per grid level.
#' @export
qnca_frontier <- function(X, Y, pi, y_grid, x_max = NULL) {
  phi <- vapply(y_grid, function(y) {
    hit <- Y >= y
    if (!any(hit)) return(NA_real_)
    qnca_quantile_type1(X[hit], 1 - pi)
  }, numeric(1))
  fin <- which(is.finite(phi))
  if (length(fin) >= 2L) {
    phi[fin] <- stats::isoreg(y_grid[fin], phi[fin])$yf
  }
  # Under a fixed scope Dul's CE-FDH counts the whole high-outcome band as empty.
  # Frontier-only calls without x_max keep the last finite value.
  if (length(fin) >= 1L) {
    last <- fin[length(fin)]
    if (last < length(phi)) {
      phi[(last + 1L):length(phi)] <- if (is.null(x_max)) phi[last] else x_max
    }
  }
  phi
}

#' Effect size d_pi: trapezoidal empty-zone area left of the frontier / scope.
#' @export
qnca_d <- function(phi, y_grid, x_min, scope) {
  w <- pmax(0, phi - x_min)
  ok <- which(is.finite(w))
  if (length(ok) < 2L || scope <= 0) return(0)
  yg <- y_grid[ok]; wv <- w[ok]
  area <- sum(diff(yg) * (utils::head(wv, -1) + utils::tail(wv, -1)) / 2)
  max(0, min(1, area / scope))
}

qnca_validate_permutations <- function(permutations, n) {
  if (is.vector(permutations) && !is.matrix(permutations)) {
    perm <- matrix(permutations, nrow = 1L)
  } else {
    perm <- as.matrix(permutations)
  }
  storage.mode(perm) <- "integer"
  if (ncol(perm) != n) stop("permutations must be a B x n matrix")
  expected <- seq_len(n)
  for (i in seq_len(nrow(perm))) {
    if (!all(sort(as.integer(perm[i, ])) == expected)) {
      stop("each permutation row must contain 1:n exactly once")
    }
  }
  perm
}

qnca_truthy_env <- function(name) {
  value <- tolower(Sys.getenv(name, unset = ""))
  value %in% c("1", "true", "t", "yes", "y", "on")
}

qnca_validate_n_cores <- function(n_cores) {
  value <- suppressWarnings(as.numeric(n_cores))
  if (length(value) != 1L || !is.finite(value) || value != floor(value) || value < 1) {
    stop("n_cores must be a single positive integer")
  }
  as.integer(value)
}

qnca_effective_n_cores <- function(n_cores) {
  n_cores <- qnca_validate_n_cores(n_cores)
  if (qnca_truthy_env("QNCA_FORCE_SERIAL")) return(1L)
  n_cores
}

qnca_validate_chunk_size <- function(chunk_size) {
  value <- suppressWarnings(as.numeric(chunk_size))
  if (length(value) != 1L || !is.finite(value) || value != floor(value) || value < 1) {
    stop("chunk_size must be a single positive integer")
  }
  as.integer(value)
}

qnca_is_strict_pi1 <- function(pi) {
  length(pi) == 1L && is.finite(pi) && abs(pi - 1) <= sqrt(.Machine$double.eps)
}

qnca_chunk_lengths <- function(B, chunk_size) {
  n_chunks <- ceiling(B / chunk_size)
  rep_len <- rep.int(chunk_size, n_chunks)
  rep_len[n_chunks] <- B - chunk_size * (n_chunks - 1L)
  rep_len
}

qnca_chunk_rows <- function(B, chunk_size) {
  idx <- seq_len(B)
  split(idx, ceiling(idx / chunk_size))
}

qnca_restore_rng <- function(kind, seed, seed_exists) {
  do.call(RNGkind, as.list(kind))
  if (seed_exists) {
    assign(".Random.seed", seed, envir = .GlobalEnv)
  } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }
}

qnca_master_seed <- function(seed) {
  if (is.null(seed)) {
    return(sample.int(.Machine$integer.max, 1L))
  }
  value <- suppressWarnings(as.numeric(seed))
  if (length(value) != 1L || !is.finite(value) || value != floor(value) || value < 0) {
    stop("seed must be NULL or a non-negative integer")
  }
  as.integer(value)
}

qnca_rng_streams <- function(n_streams, seed = NULL) {
  if (n_streams < 1L) return(list())
  master_seed <- qnca_master_seed(seed)
  old_kind <- RNGkind()
  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (old_seed_exists) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit(qnca_restore_rng(old_kind, old_seed, old_seed_exists), add = TRUE)

  RNGkind("L'Ecuyer-CMRG")
  set.seed(master_seed)
  streams <- vector("list", n_streams)
  streams[[1L]] <- get(".Random.seed", envir = .GlobalEnv)
  if (n_streams > 1L) {
    for (i in 2:n_streams) {
      streams[[i]] <- parallel::nextRNGStream(streams[[i - 1L]])
    }
  }
  streams
}

qnca_with_rng_stream <- function(stream, expr) {
  old_kind <- RNGkind()
  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (old_seed_exists) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit(qnca_restore_rng(old_kind, old_seed, old_seed_exists), add = TRUE)

  RNGkind("L'Ecuyer-CMRG")
  assign(".Random.seed", as.integer(stream), envir = .GlobalEnv)
  force(expr)
}

qnca_random_count_chunk <- function(n_perm, stream, X, Y, pi, y_grid, x_max,
                                   x_min, scope_area, d_obs, strict_pi1,
                                   scope_tuple) {
  qnca_with_rng_stream(stream, {
    count <- 0L
    n <- length(Y)
    for (b in seq_len(n_perm)) {
      Yp <- Y[sample.int(n, n, replace = FALSE)]
      if (strict_pi1) {
        d_p <- nca_ce_fdh_d(X, Yp, scope = scope_tuple)
      } else {
        phi_p <- qnca_frontier(X, Yp, pi, y_grid, x_max = x_max)
        d_p <- qnca_d(phi_p, y_grid, x_min, scope_area)
      }
      if (is.finite(d_p) && d_p >= d_obs) count <- count + 1L
    }
    count
  })
}

qnca_matrix_count_chunk <- function(rows, perm, X, Y, pi, y_grid, x_max,
                                   x_min, scope_area, d_obs, strict_pi1,
                                   scope_tuple) {
  count <- 0L
  for (b in rows) {
    Yp <- Y[perm[b, ]]
    if (strict_pi1) {
      d_p <- nca_ce_fdh_d(X, Yp, scope = scope_tuple)
    } else {
      phi_p <- qnca_frontier(X, Yp, pi, y_grid, x_max = x_max)
      d_p <- qnca_d(phi_p, y_grid, x_min, scope_area)
    }
    if (is.finite(d_p) && d_p >= d_obs) count <- count + 1L
  }
  count
}

qnca_random_worker <- function(task) {
  env <- .GlobalEnv
  qnca_random_count_chunk(
    task$n_perm, task$stream,
    get("X", envir = env), get("Y", envir = env), get("pi", envir = env),
    get("y_grid", envir = env), get("x_max", envir = env),
    get("x_min", envir = env), get("scope_area", envir = env),
    get("d_obs", envir = env), get("strict_pi1", envir = env),
    get("scope_tuple", envir = env)
  )
}

qnca_matrix_worker <- function(rows) {
  env <- .GlobalEnv
  qnca_matrix_count_chunk(
    rows,
    get("perm", envir = env), get("X", envir = env), get("Y", envir = env),
    get("pi", envir = env), get("y_grid", envir = env),
    get("x_max", envir = env), get("x_min", envir = env),
    get("scope_area", envir = env), get("d_obs", envir = env),
    get("strict_pi1", envir = env), get("scope_tuple", envir = env)
  )
}

qnca_export_worker_state <- function(cl, values) {
  worker_env <- list2env(values, parent = emptyenv())
  parallel::clusterExport(cl, names(values), envir = worker_env)
}

qnca_parallel_counts <- function(tasks, n_cores, values, worker_name) {
  if (length(tasks) == 0L) return(integer())
  n_cores <- min(n_cores, length(tasks))
  if (n_cores <= 1L) stop("qnca_parallel_counts requires at least two effective cores")

  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  qnca_export_worker_state(cl, values)
  unlist(
    parallel::parLapply(
      cl, tasks,
      function(task, worker_name) get(worker_name, envir = .GlobalEnv)(task),
      worker_name = worker_name
    ),
    use.names = FALSE
  )
}

qnca_count_random_permutations <- function(B, X, Y, pi, y_grid, x_max, x_min,
                                           scope_area, d_obs, n_cores,
                                           chunk_size, seed, strict_pi1,
                                           scope_tuple) {
  chunk_lengths <- qnca_chunk_lengths(B, chunk_size)
  streams <- qnca_rng_streams(length(chunk_lengths), seed = seed)
  tasks <- Map(function(n_perm, stream) list(n_perm = n_perm, stream = stream),
               chunk_lengths, streams)
  values <- list(
    X = X, Y = Y, pi = pi, y_grid = y_grid, x_max = x_max, x_min = x_min,
    scope_area = scope_area, d_obs = d_obs, strict_pi1 = strict_pi1,
    scope_tuple = scope_tuple,
    qnca_quantile_type1 = qnca_quantile_type1,
    qnca_frontier = qnca_frontier,
    qnca_d = qnca_d,
    nca_ce_fdh_d = nca_ce_fdh_d,
    qnca_restore_rng = qnca_restore_rng,
    qnca_with_rng_stream = qnca_with_rng_stream,
    qnca_random_count_chunk = qnca_random_count_chunk,
    qnca_random_worker = qnca_random_worker
  )
  if (n_cores <= 1L || length(tasks) <= 1L) {
    return(sum(vapply(
      tasks,
      function(task) qnca_random_count_chunk(
        task$n_perm, task$stream, X, Y, pi, y_grid, x_max, x_min, scope_area, d_obs,
        strict_pi1, scope_tuple
      ),
      integer(1L)
    )))
  }
  sum(qnca_parallel_counts(tasks, n_cores, values, "qnca_random_worker"))
}

qnca_count_matrix_permutations <- function(perm, X, Y, pi, y_grid, x_max, x_min,
                                           scope_area, d_obs, n_cores,
                                           chunk_size, strict_pi1,
                                           scope_tuple) {
  chunks <- qnca_chunk_rows(nrow(perm), chunk_size)
  values <- list(
    perm = perm, X = X, Y = Y, pi = pi, y_grid = y_grid, x_max = x_max,
    x_min = x_min, scope_area = scope_area, d_obs = d_obs,
    strict_pi1 = strict_pi1, scope_tuple = scope_tuple,
    qnca_quantile_type1 = qnca_quantile_type1,
    qnca_frontier = qnca_frontier,
    qnca_d = qnca_d,
    nca_ce_fdh_d = nca_ce_fdh_d,
    qnca_matrix_count_chunk = qnca_matrix_count_chunk,
    qnca_matrix_worker = qnca_matrix_worker
  )
  if (n_cores <= 1L || length(chunks) <= 1L) {
    return(sum(vapply(
      chunks,
      function(rows) qnca_matrix_count_chunk(
        rows, perm, X, Y, pi, y_grid, x_max, x_min, scope_area, d_obs,
        strict_pi1, scope_tuple
      ),
      integer(1L)
    )))
  }
  sum(qnca_parallel_counts(chunks, n_cores, values, "qnca_matrix_worker"))
}

#' Fit QNCA at a single tolerance.
#'
#' @param X,Y numeric vectors.
#' @param pi tolerance in (0, 1]; pi = 1 reproduces Dul's CE-FDH ceiling.
#' @param n_grid number of outcome grid levels.
#' @param B permutation repetitions; set 0 (or NA) to skip the p-value.
#' @param scope optional length-4 vector c(x_min, x_max, y_min, y_max).
#' @param permutations optional one-based B x n permutation matrix.
#' @param seed optional master seed for deterministic permutation streams.
#' @param n_cores number of worker processes for the permutation test. Defaults
#'   to 1 and is forced to 1 when \code{QNCA_FORCE_SERIAL=1}.
#' @param chunk_size number of permutations per worker task.
#' @return list with pi, d_pi, p_pi, scope and the bottleneck data frame.
#' @export
qnca <- function(X, Y, pi = 1, n_grid = 50L, B = 1999L, scope = NULL,
                 permutations = NULL, seed = NULL, n_cores = 1L,
                 chunk_size = 100L) {
  n_cores <- qnca_effective_n_cores(n_cores)
  chunk_size <- qnca_validate_chunk_size(chunk_size)
  if (is.null(scope)) {
    x_min <- min(X); x_max <- max(X); y_min <- min(Y); y_max <- max(Y)
  } else {
    x_min <- scope[1]; x_max <- scope[2]; y_min <- scope[3]; y_max <- scope[4]
  }
  scope_area <- (x_max - x_min) * (y_max - y_min)
  scope_tuple <- c(x_min, x_max, y_min, y_max)
  y_grid <- seq(y_min, y_max, length.out = n_grid)
  phi_obs <- qnca_frontier(X, Y, pi, y_grid, x_max = x_max)
  strict_pi1 <- qnca_is_strict_pi1(pi)
  d_obs <- if (strict_pi1) {
    nca_ce_fdh_d(X, Y, scope = scope_tuple)
  } else {
    qnca_d(phi_obs, y_grid, x_min, scope_area)
  }

  p_pi <- NA_real_
  if (!is.null(permutations)) {
    perm <- qnca_validate_permutations(permutations, length(Y))
    count <- qnca_count_matrix_permutations(
      perm, X, Y, pi, y_grid, x_max, x_min, scope_area, d_obs,
      n_cores = n_cores, chunk_size = chunk_size, strict_pi1 = strict_pi1,
      scope_tuple = scope_tuple
    )
    p_pi <- (1 + count) / (nrow(perm) + 1)
  } else if (!is.na(B) && B > 0L) {
    B <- as.integer(B)
    count <- qnca_count_random_permutations(
      B, X, Y, pi, y_grid, x_max, x_min, scope_area, d_obs,
      n_cores = n_cores, chunk_size = chunk_size, seed = seed,
      strict_pi1 = strict_pi1, scope_tuple = scope_tuple
    )
    p_pi <- (1 + count) / (B + 1)
  }

  list(pi = pi, d_pi = d_obs, p_pi = p_pi, scope = scope_area,
       n_cores = n_cores, chunk_size = chunk_size,
       bottleneck = data.frame(outcome_level = y_grid, X_required = phi_obs))
}

#' Native CE-FDH effect size, computed the way Dul's NCA defines it.
#'
#' Builds the upper-left free-disposal hull directly from the data and integrates
#' the empty zone exactly. Lets the validation invariant d_pi(pi = 1) == this be
#' checked without the \pkg{NCA} package. Equivalent to \code{qnca}'s d at pi = 1
#' up to grid discretization.
#' @export
nca_ce_fdh_d <- function(X, Y, scope = NULL) {
  if (is.null(scope)) {
    x_min <- min(X); x_max <- max(X); y_min <- min(Y); y_max <- max(Y)
  } else {
    x_min <- scope[1]; x_max <- scope[2]; y_min <- scope[3]; y_max <- scope[4]
  }
  scope_area <- (x_max - x_min) * (y_max - y_min)
  if (scope_area <= 0) return(0)

  ord <- order(-Y)
  Ys <- Y[ord]; Xs <- X[ord]
  run_min <- cummin(Xs)               # run_min[j] = min(Xs[1..j])
  clamp_y <- function(v) min(max(v, y_min), y_max)

  area <- 0
  top_lo <- clamp_y(Ys[1])
  if (y_max > top_lo) area <- area + (y_max - top_lo) * max(0, x_max - x_min)
  if (length(Ys) >= 2L) {
    for (k in 2:length(Ys)) {
      hi <- clamp_y(Ys[k - 1]); lo <- clamp_y(Ys[k])
      if (hi > lo) area <- area + (hi - lo) * max(0, run_min[k - 1] - x_min)
    }
  }
  bot_hi <- clamp_y(Ys[length(Ys)])
  if (bot_hi > y_min) area <- area + (bot_hi - y_min) * max(0, run_min[length(run_min)] - x_min)

  max(0, min(1, area / scope_area))
}

qnca_scope_tuple <- function(X, Y, scope = NULL) {
  if (is.null(scope)) {
    c(min(X), max(X), min(Y), max(Y))
  } else {
    as.numeric(scope)
  }
}

qnca_d_for_pi <- function(X, Y, pi, scope, n_grid) {
  qnca(X, Y, pi = pi, n_grid = n_grid, B = NA, scope = scope)$d_pi
}

qnca_empirical_quantile_values <- function(values, probs) {
  x <- sort(as.numeric(values))
  p <- pmin(1, pmax(0, as.numeric(probs)))
  idx <- ceiling(length(x) * p)
  idx <- pmin(length(x), pmax(1L, idx))
  x[idx]
}

qnca_quantile_type7 <- function(values, prob) {
  x <- sort(as.numeric(values))
  if (length(x) == 0L) return(NA_real_)
  if (length(x) == 1L || prob <= 0) return(x[1])
  if (prob >= 1) return(x[length(x)])
  h <- 1 + (length(x) - 1) * prob
  j <- floor(h)
  gamma <- h - j
  if (j >= length(x)) return(x[length(x)])
  (1 - gamma) * x[j] + gamma * x[j + 1L]
}

qnca_rank_normal_correlation <- function(X, Y) {
  n <- length(X)
  ax <- stats::qnorm(rank(X, ties.method = "average") / (n + 1))
  ay <- stats::qnorm(rank(Y, ties.method = "average") / (n + 1))
  if (stats::sd(ax) == 0 || stats::sd(ay) == 0) return(0)
  r <- suppressWarnings(stats::cor(ax, ay))
  if (!is.finite(r)) return(0)
  max(-0.999999, min(0.999999, r))
}

#' Proposed pi-resolved spuriousness band.
#'
#' Compares the observed d_pi curve with a Gaussian-copula null that preserves
#' the empirical marginals and observed normal-score rank correlation. This is a
#' diagnostic with unestablished operating characteristics; it does not modify
#' the QNCA estimator.
#'
#' @param X,Y numeric vectors.
#' @param pi_grid tolerance values.
#' @param n_grid number of outcome grid levels.
#' @param M number of null datasets.
#' @param scope optional length-4 vector c(x_min, x_max, y_min, y_max).
#' @param seed optional random seed.
#' @param normal_draws optional normal array with dimensions M x n x 2.
#' @param uniform_draws optional uniform array with dimensions M x n x 2.
#' @return list with a band data frame, null effect matrix and rank correlation.
#' @export
spuriousness_band <- function(X, Y, pi_grid = c(1, 0.95, 0.90), n_grid = 50L,
                              M = 999L, scope = NULL, seed = NULL,
                              normal_draws = NULL, uniform_draws = NULL) {
  X <- as.numeric(X); Y <- as.numeric(Y); pi_grid <- as.numeric(pi_grid)
  scope_tuple <- qnca_scope_tuple(X, Y, scope)
  n <- length(X)
  if (!is.null(normal_draws) && !is.null(uniform_draws)) {
    stop("supply at most one of normal_draws and uniform_draws")
  }
  if (!is.null(uniform_draws)) {
    uniforms <- uniform_draws
    if (length(dim(uniforms)) != 3L || dim(uniforms)[2L] != n || dim(uniforms)[3L] != 2L) {
      stop("uniform_draws must have dimensions M x n x 2")
    }
    M <- dim(uniforms)[1L]
    draws <- NULL
  } else if (is.null(normal_draws)) {
    if (!is.null(seed)) set.seed(seed)
    draws <- array(stats::rnorm(M * n * 2L), dim = c(M, n, 2L))
    uniforms <- NULL
  } else {
    draws <- normal_draws
    if (length(dim(draws)) != 3L || dim(draws)[2L] != n || dim(draws)[3L] != 2L) {
      stop("normal_draws must have dimensions M x n x 2")
    }
    M <- dim(draws)[1L]
    uniforms <- NULL
  }
  if (M <= 0L) stop("M must be positive")

  d_obs <- vapply(pi_grid, function(pi) {
    qnca_d_for_pi(X, Y, pi, scope_tuple, n_grid)
  }, numeric(1))
  d_null <- matrix(NA_real_, nrow = M, ncol = length(pi_grid))
  r <- qnca_rank_normal_correlation(X, Y)
  scale <- sqrt(max(0, 1 - r * r))

  for (j in seq_len(M)) {
    if (!is.null(uniforms)) {
      Xj <- qnca_empirical_quantile_values(X, uniforms[j, , 1L])
      Yj <- qnca_empirical_quantile_values(Y, uniforms[j, , 2L])
    } else {
      zx <- draws[j, , 1L]
      zy <- r * zx + scale * draws[j, , 2L]
      Xj <- qnca_empirical_quantile_values(X, stats::pnorm(zx))
      Yj <- qnca_empirical_quantile_values(Y, stats::pnorm(zy))
    }
    for (k in seq_along(pi_grid)) {
      d_null[j, k] <- qnca_d_for_pi(Xj, Yj, pi_grid[k], scope_tuple, n_grid)
    }
  }

  lower <- vapply(seq_along(pi_grid), function(k) qnca_quantile_type7(d_null[, k], 0.025), numeric(1))
  median <- vapply(seq_along(pi_grid), function(k) qnca_quantile_type7(d_null[, k], 0.500), numeric(1))
  upper <- vapply(seq_along(pi_grid), function(k) qnca_quantile_type7(d_null[, k], 0.975), numeric(1))
  excess <- d_obs - upper
  p_null <- (1 + colSums(sweep(d_null, 2L, d_obs, FUN = ">="))) / (M + 1)

  list(
    band = data.frame(pi = pi_grid, d_obs = d_obs, lower = lower,
                      median = median, upper = upper, excess = excess,
                      p_null = p_null),
    d_null = d_null,
    rank_correlation = r
  )
}

#' Proposed extreme-vs-consistent consistency probe.
#'
#' Tracks d_pi across increasing subsample sizes for pi = 1 and a lower
#' tolerance. This is a descriptive diagnostic and can be confounded by hard
#' support bounds or marginal skewness.
#'
#' @param X,Y numeric vectors.
#' @param pi_pair two tolerance values, usually c(1, 0.90).
#' @param sizes integer subsample sizes.
#' @param reps number of subsamples per size.
#' @param n_grid number of outcome grid levels.
#' @param scope optional length-4 vector c(x_min, x_max, y_min, y_max).
#' @param seed optional random seed.
#' @param subsamples optional list of one-based reps x size matrices.
#' @return list with per-size summaries, effects, drift slopes and divergence.
#' @export
consistency_probe <- function(X, Y, pi_pair = c(1, 0.90), sizes = NULL,
                              reps = 100L, n_grid = 50L, scope = NULL,
                              seed = NULL, subsamples = NULL) {
  X <- as.numeric(X); Y <- as.numeric(Y); pi_pair <- as.numeric(pi_pair)
  if (length(pi_pair) != 2L) stop("pi_pair must contain exactly two tolerances")
  n <- length(X)
  if (is.null(sizes)) {
    sizes <- unique(pmin(n, pmax(2L, c(n %/% 4L, n %/% 2L, 3L * n %/% 4L, n))))
  }
  sizes <- as.integer(sizes)
  if (length(sizes) < 2L) stop("at least two subsample sizes are required")
  if (any(sizes < 2L) || any(sizes > n)) stop("subsample sizes must be between 2 and n")
  if (reps <= 0L) stop("reps must be positive")
  if (!is.null(seed)) set.seed(seed)
  if (!is.null(subsamples) && length(subsamples) != length(sizes)) {
    stop("subsamples must contain one matrix per subsample size")
  }

  scope_tuple <- qnca_scope_tuple(X, Y, scope)
  effects <- array(NA_real_, dim = c(length(sizes), reps, length(pi_pair)))

  for (k in seq_along(sizes)) {
    m <- sizes[k]
    if (is.null(subsamples)) {
      rows <- t(replicate(reps, sample.int(n, m, replace = FALSE)))
    } else {
      rows <- as.matrix(subsamples[[k]])
      storage.mode(rows) <- "integer"
      if (!all(dim(rows) == c(reps, m))) stop("each subsample matrix must be reps x size")
      if (any(rows < 1L) || any(rows > n)) {
        stop("subsample indices must be one-based and within 1:n")
      }
    }
    for (rr in seq_len(reps)) {
      idx <- rows[rr, ]
      for (p in seq_along(pi_pair)) {
        effects[k, rr, p] <- qnca_d_for_pi(X[idx], Y[idx], pi_pair[p], scope_tuple, n_grid)
      }
    }
  }

  mean_d <- apply(effects, c(1, 3), mean)
  sd_d <- if (reps > 1L) apply(effects, c(1, 3), stats::sd) else matrix(0, nrow = length(sizes), ncol = length(pi_pair))
  g <- 1 / as.numeric(sizes)
  denom <- sum((g - mean(g))^2)
  beta <- rep(NA_real_, length(pi_pair))
  if (denom > 0) {
    for (p in seq_along(pi_pair)) {
      ybar <- mean_d[, p]
      beta[p] <- sum((g - mean(g)) * (ybar - mean(ybar))) / denom
    }
  }
  divergence <- if (all(is.finite(beta))) abs(beta[1]) - abs(beta[2]) else NA_real_
  summary <- data.frame(
    size = rep(sizes, times = length(pi_pair)),
    pi = rep(pi_pair, each = length(sizes)),
    mean_d = as.vector(mean_d),
    sd_d = as.vector(sd_d)
  )
  list(summary = summary, effects = effects, beta_drift = beta,
       divergence = divergence, sizes = sizes, pi_values = pi_pair)
}
