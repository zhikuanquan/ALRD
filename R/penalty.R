# Computing the variance first can underflow or overflow even when the
# standard deviation is representable. Retain exact zeros for constants.
.stable_sd <- function(x) {
  if (all(x == x[1L])) return(0)
  s <- stats::sd(x)
  if (is.finite(s) && s > 0) return(s)
  size <- max(abs(x))
  size * stats::sd(x / size)
}

# Project out the unpenalized intercept (the transformed T_i/2 column in
# stage two). It is generally not a column of ones after whitening.
.penalty_design <- function(x, y, basis, n, standardize) {
  b <- x[, 1L]
  slopes <- x[, -1L, drop = FALSE]
  sd_basis <- apply(basis[, -1L, drop = FALSE], 2L, .stable_sd)
  constant <- sd_basis == 0
  scale <- if (standardize) sd_basis else rep(1, ncol(slopes))
  scale[constant] <- 1
  norm2 <- sum(b^2)
  if (!is.finite(norm2) || norm2 < .Machine$double.xmin) {
    size <- max(abs(b))
    if (size == 0) stop("The transformed intercept vanished. Check weights and covariance.",
                        call. = FALSE)
    direction <- b / size
    intercept <- sum(direction * y) / sum(direction^2) / size
    adjustment <- as.numeric(crossprod(direction, slopes)) / sum(direction^2) / size
  } else {
    intercept <- sum(b * y) / norm2
    adjustment <- as.numeric(crossprod(b, slopes)) / norm2
  }
  z <- y - b * intercept
  g <- sweep(slopes - outer(b, adjustment), 2L, scale, "/")
  # A constant predictor is collinear with the transformed intercept.
  # Covariance whitening may leave tiny projection errors in these columns.
  g[, constant] <- 0
  # KKT threshold for zero slopes, on the per-subject loss scale.
  maximum <- 2 * max(abs(crossprod(g, z))) / n
  if (any(!is.finite(c(maximum, intercept, adjustment, scale)))) {
    stop("Nonfinite penalty design. Rescale the predictors, outcomes or covariance.",
         call. = FALSE)
  }
  list(x = g, y = z, n = n, scale = scale, maximum = maximum,
       intercept = intercept, adjustment = adjustment, terms = colnames(x))
}

# With no supplied grid, compare the same fractions of the training-set
# threshold in every fold. Neither the grid nor scaling uses validation outcomes.
.lambda_grid <- function(maximum) {
  if (!is.finite(maximum)) {
    stop("Automatic penalty too large. Supply a finite grid or rescale the data.",
         call. = FALSE)
  }
  if (maximum == 0) maximum <- .Machine$double.eps
  maximum * 10^seq(0, -3, length.out = 60L)
}

# Map projected, standardized slopes to coefficients on the supplied basis.
.restore_path <- function(design, slopes) {
  slopes <- slopes / design$scale
  intercept <- design$intercept - design$adjustment %*% slopes
  beta <- rbind(intercept, slopes)
  dimnames(beta) <- list(design$terms, NULL)
  beta
}

# For vastly different predictor units a single singular-value cutoff can
# discard an independent slope. Identify aliases on equilibrated columns,
# then solve in the row space of the original (unscaled) design. This
# preserves both the original ridge metric and the minimum norm at zero.
.ridge_mixed_units <- function(design, lambda, size) {
  x <- design$x
  index <- order(size, decreasing = TRUE)
  size[size == 0] <- 1
  q <- qr(sweep(x, 2L, size, "/")[, index, drop = FALSE], tol = .qr_tol(x))
  pivot <- index[q$pivot]
  rank <- min(q$rank, nrow(x) - 1L)
  kept <- seq_len(rank)
  basis <- x[, pivot[kept], drop = FALSE]
  if (rank < ncol(x)) {
    # X[, pivot] = basis %*% [I, A]. Factor [I, A]' = Q U and write the
    # minimum-norm coefficients as Q theta. Only theta needs to be fitted.
    R <- qr.R(q)
    A <- backsolve(R[kept, kept, drop = FALSE], R[kept, -kept, drop = FALSE])
    A[abs(A) < .qr_tol(x)] <- 0
    A <- sweep(A / size[pivot[kept]], 2L, size[pivot[-kept]], "*")
    space <- qr(rbind(diag(rank), t(A)), tol = 0)
    basis <- basis %*% t(qr.R(space))
  }
  theta <- vapply(lambda, function(value) {
    augmented <- rbind(basis, sqrt(design$n / 2) * sqrt(value) * diag(rank))
    stats::lm.fit(augmented, c(design$y, numeric(rank)),
                  tol = .qr_tol(augmented))$coefficients
  }, numeric(rank))
  dim(theta) <- c(rank, length(lambda))
  slopes <- if (rank < ncol(x)) qr.Q(space) %*% theta else theta
  list(beta = .restore_path(design, slopes[order(pivot), , drop = FALSE]),
       lambda = lambda, scale = design$scale, rank = 1L + rank)
}

# In singular-vector coordinates the penalty adds n * lambda / 2 to
# each eigenvalue of X'X. Use the minimum-norm solution for lambda = 0.
.ridge_path <- function(design, lambda) {
  decomp <- svd(design$x)
  s <- decomp$d
  if (is.null(lambda)) {
    curvature <- (sqrt(2 / design$n) * max(s))^2
    if (curvature == 0) curvature <- .Machine$double.eps
    lambda <- curvature * 10^seq(3, -3, length.out = 61L)
    if (any(!is.finite(lambda))) {
      stop("Automatic ridge penalty too large. Supply a finite grid or rescale the data.",
           call. = FALSE)
    }
  }
  keep <- s > max(dim(design$x)) * max(s) * .Machine$double.eps
  # The projected design is orthogonal to one nonzero intercept column.
  if (length(s) == nrow(design$x)) keep[length(s)] <- FALSE
  if (any(!keep)) {
    size <- apply(abs(design$x), 2L, max)
    if (any(size > 0 & size < max(size) * sqrt(.Machine$double.eps))) {
      return(.ridge_mixed_units(design, lambda, size))
    }
  }
  s[!keep] <- 0
  # Divide the numerator and denominator by the same squared scale before
  # squaring singular values or multiplying lambda by the subject count.
  strength <- sqrt(design$n / 2) * sqrt(lambda)
  size <- outer(s, strength, pmax)
  size[!keep, ] <- 1
  direction <- s / size
  denominator <- direction^2 + (strength[col(size)] / size)^2
  denominator[!keep, ] <- 1
  component <- direction * (as.numeric(crossprod(decomp$u, design$y)) / size) / denominator
  slopes <- decomp$v %*% component
  list(beta = .restore_path(design, slopes), lambda = lambda,
       scale = design$scale, rank = 1L + sum(keep))
}

.solver_threshold <- function(alpha, threshold) {
  if (!is.null(threshold)) threshold else if (alpha == 1) 1e-10 else 1e-13
}

.lasso_path <- function(design, lambda, alpha = 1, glmnet_thresh = NULL) {
  p <- ncol(design$x)
  slopes <- matrix(0, p, length(lambda))
  # A floating-point remainder at the KKT threshold must not trigger an
  # unpenalized refit. Keep these solutions exactly zero.
  active <- lambda < (design$maximum / alpha) * (1 - 64 * .Machine$double.eps)
  if (any(active)) {
    # A zero row leaves the sum of squares unchanged and prevents glmnet
    # from dropping a nonzero constant column after projection. glmnet
    # requires at least two columns even for a single penalized feature.
    x <- rbind(design$x, 0)
    if (p == 1L) x <- cbind(x, 0)
    y <- c(design$y, 0)
    # Gaussian glmnet normalizes the response. For elastic net, give it
    # unit RMS y and divide x by the same number to retain slope units.
    peaks <- c(max(abs(y)), max(abs(x)))
    if (min(peaks) >= .Machine$double.eps && max(peaks) <= 1 / .Machine$double.eps) {
      divisor <- rms <- if (alpha == 1) 1 else sqrt(mean(y^2))
      unit <- mix <- 1
      grid <- lambda * design$n / (2 * nrow(x) * rms^2)
    } else {
      # Bound extreme inputs separately to avoid coefficient clipping.
      # For y/r and X/c, beta = (r/c) * beta_solver. Adjust both penalties
      # for this change and for glmnet's 1/(2*N) versus 1/n.
      rms <- peaks[1L] * sqrt(mean((y / peaks[1L])^2))
      divisor <- peaks[2L]
      unit <- rms / divisor
      mix <- alpha + (1 - alpha) * unit
      grid <- (lambda / rms / divisor) * mix * (design$n / (2 * nrow(x)))
    }
    if (!is.finite(unit) || unit == 0 || any(!is.finite(grid))) {
      stop("Unrepresentable glmnet scale. Rescale predictors or outcomes.", call. = FALSE)
    }
    args <- list(x = x / divisor, y = y / rms, family = "gaussian",
                 intercept = FALSE, standardize = FALSE, alpha = alpha / mix,
                 lambda = grid)
    threshold <- .solver_threshold(alpha, glmnet_thresh)
    if ("control" %in% names(formals(glmnet::glmnet))) {
      args$control <- list(thresh = threshold, maxit = 1000000L)
    } else {
      args$thresh <- threshold
      args$maxit <- 1000000L
    }
    fit <- do.call(glmnet::glmnet, args)
    if (!is.null(fit$jerr) && !isTRUE(fit$jerr == 0L)) {
      stop(sprintf("glmnet did not complete successfully (code %s). Check predictor scales and the lambda grid.",
                   fit$jerr), call. = FALSE)
    }
    if (length(fit$lambda) != length(grid)) {
      stop("Incomplete glmnet path. Check the design and lambda grid.", call. = FALSE)
    }
    slopes <- unit * as.matrix(fit$beta)[seq_len(p), , drop = FALSE]
    slopes[, !active] <- 0
  }
  .restore_path(design, slopes)
}

# Use one common tuning parameter for the two separate arm regressions.
# Inner CV sees only subjects from the current outer training sample.
.arm_lasso <- function(x, y, id, treatment, nfolds, seed, standardize,
                       basis_split = NULL, glmnet_thresh = NULL) {
  fold <- .cluster_fold_id(id, treatment, nfolds, seed)
  arm_paths <- function(train, design) {
    designs <- lapply(list(control = -1, treated = 1), function(a) {
      rows <- train & treatment == a
      basis <- design[rows, , drop = FALSE]
      .penalty_design(basis, y[rows], basis, length(unique(id[rows])), standardize)
    })
    grid <- .lambda_grid(max(designs$control$maximum, designs$treated$maximum))
    list(control = .lasso_path(designs$control, grid, glmnet_thresh = glmnet_thresh),
         treated = .lasso_path(designs$treated, grid, glmnet_thresh = glmnet_thresh),
         lambda = grid)
  }

  loss <- 0
  for (k in seq_len(max(fold))) {
    # Use the same inner-training recipe for both the fit and its predictions.
    inner_x <- if (is.null(basis_split)) x else basis_split(fold != k)
    fits <- arm_paths(fold != k, inner_x)
    for (arm in c("control", "treated")) {
      rows <- (fold == k) & ((treatment == 1) == (arm == "treated"))
      residual <- y[rows] - inner_x[rows, , drop = FALSE] %*% fits[[arm]]
      loss <- loss + colSums(residual^2)
    }
  }
  if (any(!is.finite(loss))) {
    stop("Nonfinite arm validation loss. Check outcome and predictor scales.", call. = FALSE)
  }
  best <- which.min(loss)
  fits <- arm_paths(rep(TRUE, length(y)), x)
  list(control = list(coefficients = fits$control[, best]),
       treated = list(coefficients = fits$treated[, best]),
       lambda = fits$lambda[best], penalty = "lasso")
}

# A row of the CV loss matrix is a whole subject, regardless of visit count.
.ite_path <- function(stage, d, train, lambda) {
  x <- stage$x[train, , drop = FALSE]
  y <- stage$y[train]
  n <- length(unique(d$id[train]))
  if (!is.null(d$root)) return(.spline_path(x, y, n, d$root, lambda))
  design <- .penalty_design(x, y, d$basis[train, , drop = FALSE], n, d$standardize)
  if (identical(d$penalty, "ridge")) {
    path <- .ridge_path(design, lambda)
    # Positive ridge penalties identify the slopes even when p exceeds n.
    if (path$rank < ncol(x) && any(path$lambda == 0)) {
      path$estimability <- vector("list", length(path$lambda))
      path$estimability[path$lambda == 0] <- list(.estimability(qr(x, tol = .qr_tol(x))))
    }
    return(path)
  }
  alpha <- if (identical(d$penalty, "elastic_net")) d$alpha else 1
  if (is.null(lambda)) lambda <- .lambda_grid(design$maximum / alpha)
  if (all(lambda > 0)) {
    return(list(beta = .lasso_path(design, lambda, alpha, d$glmnet_thresh),
                lambda = lambda, scale = design$scale))
  }
  # A user-specified zero is an ordinary least-squares candidate. Solve
  # it directly to retain rank information and avoid a coordinate-descent
  # approximation at the unregularized endpoint.
  fit <- .least_squares(x, y)
  beta <- matrix(fit$coefficients, nrow = ncol(x), ncol = length(lambda),
                 dimnames = list(colnames(x), NULL))
  if (any(lambda > 0)) {
    beta[, lambda > 0] <- .lasso_path(design, lambda[lambda > 0], alpha, d$glmnet_thresh)
  }
  info <- vector("list", length(lambda))
  info[lambda == 0] <- list(fit$estimability)
  list(beta = beta, lambda = lambda, scale = design$scale, estimability = info)
}

.ite_cv <- function(d, lambda) {
  fold <- d$foldid
  if (is.null(fold)) fold <- .cluster_fold_id(d$id, d$treatment, d$nfolds, d$seed)
  subjects <- unique(d$id)
  subject_index <- match(d$id, subjects)
  losses <- grid <- vector("list", max(fold))
  rho <- sigma2 <- numeric(max(fold))
  rho_fallback <- logical(max(fold))
  for (k in seq_len(max(fold))) {
    train <- fold != k
    fold_data <- .design_split(d, train)
    stage <- .first_stage(fold_data, train)
    rho[k] <- stage$rho
    rho_fallback[k] <- stage$rho_estimation$fallback
    sigma2[k] <- stage$sigma2
    path <- .ite_path(stage, fold_data, train, lambda)
    for (info in path$estimability) {
      if (!is.null(info)) {
        .check_estimable(list(estimability = info), fold_data$basis[!train, , drop = FALSE],
                         "validation contrast")
      }
    }
    grid[[k]] <- path$lambda
    error <- stage$y[!train] - stage$x[!train, , drop = FALSE] %*% path$beta
    losses[[k]] <- rowsum(error^2, subject_index[!train], reorder = FALSE)
  }
  losses <- do.call(rbind, losses)
  losses <- losses[order(as.integer(rownames(losses))), , drop = FALSE]
  rownames(losses) <- as.character(subjects)
  if (any(!is.finite(losses))) {
    stop("Non-finite validation loss. Check the fitted designs and subject weights.",
         call. = FALSE)
  }
  cvm <- colMeans(losses)
  cvsd <- apply(losses, 2L, .stable_sd) / sqrt(nrow(losses))
  best <- which.min(cvm)
  list(foldid = fold, fold_lambda = do.call(rbind, grid), subject_loss = losses,
       rho = rho, rho_fallback = rho_fallback, sigma2 = sigma2, cvm = cvm, cvsd = cvsd,
       best = best, one_se = which(cvm <= cvm[best] + cvsd[best])[1L])
}

# For a precomputed spline basis, S = R'R. Appending sqrt(n*lambda) R
# to the whitened design gives the penalized normal equations in S5.2.
.spline_root <- function(S, p) {
  if (!is.matrix(S) || !is.numeric(S) || !all(dim(S) == p) ||
      any(!is.finite(S)) || any(S[1L, ] != 0) || any(S[, 1L] != 0)) {
    stop("Supply a finite symmetric `S` matching the full ITE basis with an unpenalized intercept.",
         call. = FALSE)
  }
  # Equilibrate each basis term separately. A small diagonal entry can
  # represent a genuine penalty in different units from its neighbors.
  size <- sqrt(abs(diag(S)))
  size[size == 0] <- 1
  normalized <- sweep(S / size, 2L, size, "/")
  if (any(!is.finite(normalized)) || !isSymmetric(unname(normalized))) {
    stop("`S` must be symmetric on the scale of the basis terms.", call. = FALSE)
  }
  zero <- diag(S) == 0
  if (any(diag(S) < 0) || any(S[zero, , drop = FALSE] != 0) ||
      any(S[, zero, drop = FALSE] != 0) || any(abs(normalized) > 1 + sqrt(.Machine$double.eps))) {
    stop("`S` must be positive semidefinite.", call. = FALSE)
  }
  eig <- eigen(normalized, symmetric = TRUE)
  tol <- p * .Machine$double.eps * max(abs(eig$values))
  if (min(eig$values) < -tol) {
    stop("`S` must be positive semidefinite.", call. = FALSE)
  }
  # Preserve the penalty null space even at very large smoothing parameters.
  eig$values[eig$values <= tol] <- 0
  sweep(sqrt(eig$values) * t(eig$vectors), 2L, size, "*")
}

.spline_path <- function(x, y, n, root, lambda) {
  estimates <- lapply(lambda, function(value) {
    .least_squares(rbind(x, sqrt(n) * sqrt(value) * root), c(y, numeric(ncol(x))))
  })
  list(beta = do.call(cbind, lapply(estimates, `[[`, "coefficients")),
       rank = vapply(estimates, `[[`, integer(1), "rank"), lambda = lambda,
       estimability = lapply(estimates, `[[`, "estimability"))
}
