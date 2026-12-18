.column_name <- function(expr, data, arg, value = NULL) {
  if (is.character(expr) && length(expr) == 1L) {
    name <- expr
  } else if (is.symbol(expr)) {
    name <- as.character(expr)
    if (!name %in% names(data) && is.character(value) && length(value) == 1L) {
      name <- value
    }
  } else {
    stop(sprintf("`%s` must be a column name or string.", arg), call. = FALSE)
  }

  if (!name %in% names(data)) {
    stop(sprintf("`%s` must identify a column in `data`.", arg), call. = FALSE)
  }

  name
}

.column_value <- function(expr, env) {
  tryCatch(eval(expr, env), error = function(e) NULL)
}

.expit <- function(x) {
  1 / (1 + exp(-x))
}

.binary_treatment <- function(x) {
  if (!is.atomic(x) || !is.null(dim(x))) {
    stop("Treatment must be a one-dimensional atomic vector.", call. = FALSE)
  }
  if (anyNA(x) || ((is.factor(x) || is.character(x)) &&
                   (anyNA(as.character(x)) || any(!nzchar(trimws(as.character(x))))))) {
    stop("Treatment labels must not be missing or blank.", call. = FALSE)
  }
  if (is.logical(x)) {
    return(as.integer(x))
  }

  if (is.factor(x)) {
    if (nlevels(x) != 2L) {
      stop("Factor treatment variables must have exactly two levels.", call. = FALSE)
    }
    return(as.integer(x == levels(x)[2L]))
  }

  if (is.character(x)) {
    levels_x <- sort(unique(x))
    if (length(levels_x) != 2L) {
      stop("Character treatment variables must have exactly two unique values.", call. = FALSE)
    }
    return(as.integer(x == levels_x[2L]))
  }

  if (is.numeric(x)) {
    unique_x <- sort(unique(stats::na.omit(x)))
    if (all(unique_x %in% c(0, 1))) {
      return(as.numeric(x))
    }
    if (all(unique_x %in% c(-1, 1))) {
      return(as.numeric(x == 1))
    }
    stop("Numeric treatment variables must be coded as 0/1 or -1/1.", call. = FALSE)
  }

  stop("Treatment must be logical, factor, character, or numeric 0/1 or -1/1.",
       call. = FALSE)
}

.signed_treatment <- function(x) {
  # The paper's treatment coding is T = 1 for treatment and T = -1 for control.
  # This helper is the single conversion point for users who provide a more
  # common 0/1 binary treatment variable.
  2 * .binary_treatment(x) - 1
}

.check_propensity <- function(ps, treatment, n) {
  if (is.null(ps)) {
    return(rep(0.5, n))
  }

  if (length(ps) == 1L && is.null(dim(ps))) {
    ps <- rep(ps, n)
  }

  if (!is.numeric(ps) || !is.null(dim(ps)) || length(ps) != n || any(!is.finite(ps)) ||
      any(ps <= 0) || any(ps >= 1)) {
    stop("Supply `ps` as one probability or one per row, strictly between 0 and 1.",
         call. = FALSE)
  }

  ps
}

.propensity_for_received <- function(ps, treatment_signed) {
  # Convert pi_1(Z) into pi_T(Z): use pi_1 for treated subjects and 1 - pi_1
  # for controls. A single probability weights the full subject trajectory.
  ifelse(treatment_signed == 1, ps, 1 - ps)
}

.check_data_frame <- function(data) {
  if (!is.data.frame(data) || !nrow(data) || !ncol(data) || anyNA(names(data)) ||
      any(!nzchar(names(data))) || anyDuplicated(names(data))) {
    stop("Supply a nonempty data frame with unique column names.", call. = FALSE)
  }
}

.check_numeric_column <- function(x, name, role) {
  if (!is.numeric(x) || !is.null(dim(x))) {
    stop(sprintf("Use a finite numeric vector for `%s` (column '%s').", role, name),
         call. = FALSE)
  }
  bad <- match(FALSE, is.finite(x))
  if (!is.na(bad)) {
    stop(sprintf("Use finite numeric values for `%s`. Column '%s' has a missing or nonfinite value at row %d.",
                 role, name, bad), call. = FALSE)
  }
}

.check_schedule <- function(id, time, time_name) {
  .check_id(id)
  .check_numeric_column(time, time_name, "time")
  duplicate <- anyDuplicated(data.frame(id = id, time = time))
  if (duplicate) {
    stop(sprintf("Each subject must have distinct measurement times. Duplicate subject/time pair at row %d.",
                 duplicate), call. = FALSE)
  }
}

.validate_complete_data <- function(data, cols) {
  used <- as.data.frame(data)[, unique(cols), drop = FALSE]
  bad <- names(used)[!vapply(used, is.atomic, logical(1))]
  if (length(bad)) {
    stop(sprintf("Use ordinary predictor and response columns. Unnest list columns first (%s).",
                 paste(bad, collapse = ", ")), call. = FALSE)
  }
  for (name in names(used)) {
    x <- used[[name]]
    if (is.factor(x) && anyNA(levels(x))) x <- as.character(x)
    bad <- match(TRUE, if (is.numeric(x)) !is.finite(x) else is.na(x))
    if (!is.na(bad)) {
      row <- (bad - 1L) %% nrow(used) + 1L
      stop(sprintf("Column '%s' has a missing or nonfinite value at row %d.", name, row),
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Section S5.1: C_i = sqrt(a_i / pi_Ti) L_i^{-1}, where L_i L_i' = V_i.
# Transform each block once, retaining original row order for fitting and CV.
.transform_gls <- function(x, y, id, time, covariance, rho, sigma2, weights,
                           fixed = NULL) {
  xy <- cbind(y, x)
  if (!is.null(fixed)) {
    sigma2 <- 1
    for (i in seq_along(fixed$rows)) {
      idx <- fixed$rows[[i]]
      xy[idx, ] <- forwardsolve(fixed$factors[[i]], xy[idx, , drop = FALSE])
    }
  } else if (covariance != "independence") {
    for (idx in .subject_rows(id, time)) {
      r <- .correlation_matrix(time[idx], covariance, rho)
      xy[idx, ] <- forwardsolve(t(chol(r)), xy[idx, , drop = FALSE])
    }
  }
  # Form the square roots first if the ratio alone would overflow or vanish.
  scale <- sqrt(weights / sigma2)
  if (any(!is.finite(scale) | scale == 0)) scale <- sqrt(weights) / sqrt(sigma2)
  xy <- xy * scale
  if (any(!is.finite(xy))) {
    stop("Nonfinite transformed design. Check covariance and inverse weights.", call. = FALSE)
  }
  list(x = xy[, -1L, drop = FALSE], y = xy[, 1L])
}

# QR gives X[, omitted] = X[, kept] %*% map. These are the linear
# restrictions a new row must satisfy to have a unique fitted value.
.estimability <- function(q) {
  r <- q$rank
  if (r == length(q$pivot)) return(NULL)
  keep <- seq_len(r)
  omit <- seq.int(r + 1L, length(q$pivot))
  R <- qr.R(q)
  # Express both sides in units of the training column norms so that
  # neither the overall whitening scale nor predictor units set the tolerance.
  scale <- apply(abs(R), 2L, max)
  scale[scale == 0] <- if (r) scale[1L] else 1
  R <- sweep(R, 2L, scale, "/")
  map <- if (r) {
    backsolve(R[keep, keep, drop = FALSE], R[keep, omit, drop = FALSE])
  } else matrix(0, 0L, length(omit))
  list(keep = q$pivot[keep], omit = q$pivot[omit], map = map,
       scale = scale[order(q$pivot)])
}

.check_estimable <- function(fit, x, role) {
  info <- fit$estimability
  if (is.null(info)) return(invisible(TRUE))
  z <- sweep(x, 2L, info$scale, "/")
  size <- apply(abs(z), 1L, max)
  size[size == 0] <- 1
  z <- z / size
  residual <- z[, info$omit, drop = FALSE] - z[, info$keep, drop = FALSE] %*% info$map
  tol <- sqrt(.Machine$double.eps) *
    outer(sqrt(rowSums(z^2)), sqrt(1 + colSums(info$map^2)))
  bad <- which(rowSums(!is.finite(residual) | abs(residual) > tol) > 0)
  if (length(bad)) {
    stop(sprintf("The %s prediction is not estimable for row %d of the supplied design. Check the rank-deficient basis or use a regularized fit.",
                 role, bad[1L]), call. = FALSE)
  }
  invisible(TRUE)
}

# Use a relative numerical rank tolerance. The lm.fit default can discard
# linearly independent predictors with large offsets, such as calendar times.
.qr_tol <- function(x) 8 * max(dim(x)) * .Machine$double.eps

.least_squares <- function(x, y) {
  fit <- stats::lm.fit(x, y, tol = .qr_tol(x))
  beta <- fit$coefficients
  beta[is.na(beta)] <- 0
  out <- list(coefficients = beta, rank = fit$rank, df.residual = fit$df.residual)
  out$estimability <- .estimability(fit$qr)
  out
}

.cluster_fold_id <- function(id, treatment, nfolds, seed) {
  # The simulation study chooses cross-validation folds at the subject level so
  # repeated observations from one individual never appear in both training and
  # validation folds. This avoids leakage across correlated measurements.
  subjects <- unique(id)
  arms <- treatment[match(subjects, id)]
  if (min(sum(arms == 1), sum(arms == -1)) < 2L) {
    stop("Cross-validation requires at least two subjects per treatment arm.",
         call. = FALSE)
  }
  if (!is.numeric(nfolds) || !is.null(dim(nfolds)) || length(nfolds) != 1L || !is.finite(nfolds) ||
      nfolds < 2L || nfolds != floor(nfolds)) {
    stop("`nfolds` must be an integer of at least two.", call. = FALSE)
  }
  nfolds <- as.integer(min(nfolds, length(subjects)))

  # Deal subjects across folds within each arm. Every training split
  # contains both arms, including when only two folds are requested.
  shuffled <- order(arms, .with_seed(seed, stats::runif(length(subjects))))
  fold <- integer(length(subjects))
  fold[shuffled] <- rep_len(seq_len(nfolds), length(subjects))
  fold[match(id, subjects)]
}

# Define the admissible domain from the intended measurement schedules.
# It must cover the validation schedules as well as the training blocks.
.rho_lower <- function(id, time, covariance) {
  if (covariance == "exchangeable") {
    largest <- max(tabulate(match(id, unique(id))))
    if (largest > 1L) return(max(-0.95, -1 / (largest - 1L) + 1e-6))
  }
  if (covariance == "ar1") {
    time <- as.numeric(time)
    lag <- time - time[match(id, id)]
    if (any(!is.finite(lag))) stop("Rescale `time` to give finite time gaps.", call. = FALSE)
    if (any(lag != round(lag))) return(0)
  }
  -0.95
}

.estimate_working_rho <- function(residuals, id, time, covariance, fallback,
                                  lower = .rho_lower(id, time, covariance)) {
  covariance <- match.arg(covariance, c("independence", "exchangeable", "ar1"))
  if (covariance == "independence") return(0)
  variance <- mean(residuals^2)
  if (!is.finite(variance) || variance <= 0 || !anyDuplicated(id)) return(fallback)

  blocks <- split(seq_along(id), id, drop = TRUE)
  # Standardize before accumulating pair products. A finite variance can
  # still overflow when multiplied by the total number of pairs.
  residuals <- residuals / sqrt(variance)
  if (covariance == "exchangeable") {
    # Sum over all distinct within-subject pairs without making pair matrices.
    products <- vapply(blocks, function(ii) {
      r <- residuals[ii]
      (sum(r)^2 - sum(r^2)) / 2
    }, numeric(1))
    rho <- sum(products) / sum(choose(lengths(blocks), 2))
    return(max(lower, min(0.95, rho)))
  }

  pairs <- do.call(cbind, lapply(blocks[lengths(blocks) > 1L], utils::combn, m = 2L))
  time <- as.numeric(time)
  lag <- abs(time[pairs[1L, ]] - time[pairs[2L, ]])
  if (any(!is.finite(lag))) stop("Rescale `time` to give finite time gaps.", call. = FALSE)
  observed <- residuals[pairs[1L, ]] * residuals[pairs[2L, ]]
  # Collapse equal gaps without changing pair weights. Dropping the sum
  # of squared observed products leaves the same minimizer.
  gaps <- unique(lag)
  group <- match(lag, gaps)
  count <- tabulate(group)
  total <- as.numeric(rowsum(observed, group, reorder = FALSE))
  objective <- function(rho) {
    predicted <- rho^gaps
    sum(predicted * (count * predicted - 2 * total))
  }
  # Multiple lag lengths can yield several local minima on the same
  # side of zero. Scan for competing basins and refine them separately.
  # Keep the original whole-interval result for an isolated minimum.
  search_interval <- function(lo, hi, fn = objective, tol = .Machine$double.eps^0.25) {
    grid <- seq(lo, hi, length.out = 65L)
    values <- vapply(grid, fn, numeric(1))
    mid <- seq.int(2L, length(grid) - 1L)
    left <- values[mid - 1L]
    right <- values[mid + 1L]
    local <- mid[values[mid] <= pmin(left, right) & values[mid] < pmax(left, right)]
    best <- stats::optimize(fn, c(lo, hi), tol = tol)$minimum
    competing <- local[abs(grid[local] - best) > (hi - lo) / 64]
    minima <- vapply(competing, function(i) {
      stats::optimize(fn, grid[c(i - 1L, i + 1L)], tol = tol)$minimum
    }, numeric(1))
    c(lo, hi, best, minima)
  }
  candidates <- search_interval(0, 0.95)
  if (min(gaps) < 1) {
    # For short intervals the optimum can lie far below the absolute
    # tolerance in rho. Also search on the shortest-gap correlation scale.
    gap <- min(gaps)
    to_rho <- function(u) pmin(0.95, u^(1 / gap))
    short <- search_interval(0, 0.95^gap, function(u) objective(to_rho(u)),
                             tol = sqrt(.Machine$double.eps))
    candidates <- c(candidates, to_rho(short), .Machine$double.xmin * .Machine$double.eps)
  }
  if (lower < 0 && all(gaps == round(gaps)) && any(gaps %% 2 != 0)) {
    candidates <- c(candidates, search_interval(lower, 0))
  }
  candidates[which.min(vapply(candidates, objective, numeric(1)))]
}

.rho_control <- function(covariance, rho, estimate_rho, rho_max_iter, rho_tol) {
  covariance <- match.arg(covariance, c("independence", "exchangeable", "ar1"))
  if (is.null(estimate_rho)) {
    estimate_rho <- is.null(rho) && covariance != "independence"
  }
  if (!is.logical(estimate_rho) || !is.null(dim(estimate_rho)) ||
      length(estimate_rho) != 1L || is.na(estimate_rho)) {
    stop("`estimate_rho` must be TRUE or FALSE.", call. = FALSE)
  }
  if (covariance == "independence") {
    estimate_rho <- FALSE
  }
  if (!is.numeric(rho_max_iter) || !is.null(dim(rho_max_iter)) ||
      length(rho_max_iter) != 1L || !is.finite(rho_max_iter) || rho_max_iter < 1L ||
      rho_max_iter != floor(rho_max_iter) || rho_max_iter > .Machine$integer.max) {
    stop("`rho_max_iter` must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(rho_tol) || !is.null(dim(rho_tol)) || length(rho_tol) != 1L ||
      !is.finite(rho_tol) || rho_tol <= 0) {
    stop("`rho_tol` must be a positive finite number.", call. = FALSE)
  }

  list(
    estimate = estimate_rho,
    initial = .default_rho(covariance, rho),
    tol = rho_tol
  )
}

.default_rho <- function(covariance, rho) {
  # `rho` is the working correlation parameter theta in the paper notation. It
  # can be fixed by the user or used as a fallback for a first-stage estimate.
  covariance <- match.arg(covariance, c("independence", "exchangeable", "ar1"))
  if (!is.null(rho)) {
    if (!is.numeric(rho) || !is.null(dim(rho)) || length(rho) != 1L || !is.finite(rho) ||
        rho <= -0.99 || rho >= 0.99) {
      stop("`rho` must be a finite number between -0.99 and 0.99.", call. = FALSE)
    }
    if (covariance != "independence") return(rho)
  }

  if (covariance == "independence") {
    0
  } else {
    0.3
  }
}

.correlation_matrix <- function(time, covariance, rho) {
  # Build V_i(theta) up to a marginal variance scale. AR(1) uses the observed
  # time lag, so irregular and unbalanced visit schedules are supported.
  n <- length(time)
  if (!is.numeric(time) || n == 0L || any(!is.finite(time))) {
    stop("`time` must contain finite numeric measurement times.", call. = FALSE)
  }
  if (n == 1L || covariance == "independence") {
    return(diag(1, n))
  }

  if (covariance == "exchangeable") {
    if (rho <= -1 / (n - 1L)) {
      stop(sprintf("Exchangeable `rho` must exceed -1/(m-1) for each subject; m = %d.", n),
           call. = FALSE)
    }
    out <- matrix(rho, nrow = n, ncol = n)
    diag(out) <- 1
    return(out)
  }

  distance <- abs(outer(as.numeric(time), as.numeric(time), "-"))
  if (any(!is.finite(distance))) stop("Rescale `time` to give finite time gaps.", call. = FALSE)
  if (anyDuplicated(time)) {
    stop("AR(1) requires distinct measurement times within each subject.", call. = FALSE)
  }
  if (rho < 0 && any(distance != round(distance))) {
    stop("Negative AR(1) `rho` requires integer time gaps; use nonnegative `rho` for fractional gaps.",
         call. = FALSE)
  }
  out <- rho ^ distance
  if (inherits(tryCatch(chol(out), error = function(e) e), "error")) {
    stop("AR(1) working correlation is not numerically positive definite; check time spacing and `rho`.",
         call. = FALSE)
  }
  out
}
