numerics_panel <- function() {
  d <- data.frame(id = rep(1:12, each = 2), visit = c(0.2, 1.5))
  d$a <- ifelse(d$id %% 2 == 0, 1, -1)
  d$x <- sin(d$id) + d$visit
  d$y <- d$a * (1.5 - 2.3 * d$x) / 2 + cos(d$id + 2 * d$visit)
  d
}

test_that("a fixed custom V gives the scalar soft threshold and exact zero at the boundary", {
  skip_if_not_installed("glmnet")
  d <- numerics_panel()
  n <- length(unique(d$id))
  V <- matrix(c(2, 0.4, 0.4, 0.8), 2)
  p <- 0.2 + d$id / 30
  w <- 1 + d$id / 20
  received <- ifelse(d$a == 1, p, 1 - p)
  W <- kronecker(diag((w / received)[!duplicated(d$id)]), solve(V))
  inner <- function(u, v) drop(crossprod(u, W %*% v))
  b <- d$a / 2
  slope <- b * d$x
  adj <- inner(b, slope) / inner(b, b)
  mu <- inner(b, d$y) / inner(b, b)
  for (standardize in c(TRUE, FALSE)) {
    s <- if (standardize) sd(d$x) else 1
    g <- (slope - adj * b) / s
    score <- 2 * inner(g, d$y - mu * b) / n
    h <- 2 * inner(g, g) / n
    for (alpha in c(0.25, 1)) {
      run <- function(fraction, refit) {
        fit_lrd(d, id, visit, a, y, "x", ps = p, weights = w, covariance = V,
                penalty = if (alpha == 1) "lasso" else "elastic_net",
                alpha = if (alpha < 1) alpha, refit = refit, standardize = standardize,
                lambda = fraction * abs(score) / alpha)
      }
      fit <- run(0.4, FALSE)
      expected <- (score - sign(score) * alpha * fit$lambda) /
        ((h + (1 - alpha) * fit$lambda) * s)
      expect_equal(unname(fit$coefficients), c(mu - adj * expected, expected),
                   tolerance = 1e-9)
      boundary <- run(1, TRUE)
      expect_identical(unname(boundary$penalized_coefficients[2]), 0)
      expect_equal(unname(boundary$coefficients), c(mu, 0), tolerance = 1e-10)
    }
  }
})

test_that("rescaling a custom covariance rescales automatic paths and validation losses", {
  d <- numerics_panel()
  penalties <- "ridge"
  if (requireNamespace("glmnet", quietly = TRUE)) {
    penalties <- c(penalties, "lasso", "elastic_net")
  }
  for (penalty in penalties) {
    run <- function(k) {
      fit_lrd(d, id, visit, a, y, "x", ps = 0.5, penalty = penalty, refit = FALSE,
              foldid = 1L + d$id %% 3L, covariance = k * matrix(c(1, 0.2, 0.2, 2), 2))
    }
    one <- run(1)
    large <- run(1e22)
    expect_equal(large$cv_model$lambda * 1e22, one$cv_model$lambda)
    expect_equal(large$cv_model$fold_lambda * 1e22, one$cv_model$fold_lambda)
    expect_equal(large$cv_model$cvm * 1e22, one$cv_model$cvm)
    expect_equal(large$coefficients, one$coefficients)
  }
})

test_that("wide ridge agrees with the dual solution on the projected design", {
  d <- numerics_panel()
  n <- length(unique(d$id))
  N <- nrow(d)
  z <- sin(outer(seq_len(N), 1:40, "*") / 3)
  colnames(z) <- paste0("z", 1:40)
  wide <- cbind(d, z)
  lambda <- 0.35
  fit <- fit_lrd(wide, id, visit, a, y, colnames(z), ps = 0.5,
                 penalty = "ridge", lambda = lambda, standardize = FALSE)
  b <- d$a / sqrt(2)
  projection <- diag(N) - tcrossprod(b) / sum(b^2)
  g <- projection %*% (b * z)
  y <- d$y * sqrt(2)
  dual <- solve(tcrossprod(g) + diag(n * lambda / 2, N), projection %*% y)
  slopes <- crossprod(g, dual)
  intercept <- drop(crossprod(b, y - (b * z) %*% slopes)) / sum(b^2)
  expect_equal(unname(fit$coefficients), c(intercept, slopes), tolerance = 1e-9)
  expect_lte(fit$rank, N)
  expect_true(all(is.finite(predict(fit, transform(wide, z1 = 5)))))
})

test_that("spline roughness checks and the null space are invariant to units", {
  S <- matrix(0, 8, 8)
  S[-1, -1] <- crossprod(diff(diag(7), differences = 2))
  root <- .spline_root(S * 1e-28, 8) * 1e14
  expect_equal(crossprod(root), S, tolerance = 1e-11)
  expect_lt(max(abs(root %*% c(7, 1:7))), 1e-12)
  mixed <- .spline_root(diag(c(0, 1e-30, 1e30)), 3)
  expect_equal(diag(crossprod(mixed))[-1] / c(1e-30, 1e30), c(1, 1))
  expect_error(.spline_root(diag(c(0, -1e-25)), 2), "positive semidefinite")
  asymmetric <- S * 1e-25
  asymmetric[3, 2] <- 0
  expect_error(.spline_root(asymmetric, 8), "symmetric")
})

test_that("AR moments recover short elapsed-time correlations and allow long integer gaps", {
  # Each pair has second moment one and product equal to its target.
  target <- c(0.5, 0.25, 0.5)
  first <- sqrt(1 + sqrt(1 - target^2))
  e <- as.numeric(rbind(first, target / first))
  id <- rep(1:3, each = 2L)
  time <- c(0, 0.01, 0, 0.02, 0, 0.01)
  rho <- .estimate_working_rho(e, id, time, "ar1", 0.3)
  expect_equal(rho^0.01, 0.5, tolerance = 1e-7)
  expect_equal(rho^0.02, 0.25, tolerance = 1e-7)
  time <- c(0L, 1L, -2000000000L, 2000000000L, 0L, 1L)
  expect_equal(.estimate_working_rho(e, id, time, "ar1", 0.3), 0.5, tolerance = 1e-7)
  expect_equal(.estimate_working_rho(e * rep(c(1, -1), 3), id, time, "ar1", 0.3),
               -0.5, tolerance = 1e-7)
})

test_that("the exchangeable pair average stays finite for large residual units", {
  e <- rep(c(1, 0.5), 500)
  id <- rep(1:500, each = 2)
  rho <- .estimate_working_rho(e * 1e153, id, rep(1:2, 500), "exchangeable", 0.3)
  expect_equal(rho, 0.8)
})

test_that("whitening preserves representable scales when the squared ratio underflows", {
  X <- cbind(1, 1:4)
  fit <- .transform_gls(X, 1:4, 1:4, 1:4, "independence", 0, 1e150, rep(1e-200, 4))
  expect_equal(unname(fit$x / 1e-175), unname(X))
  expect_equal(unname(fit$y / 1e-175), 1:4)
})

test_that("QR preserves resolvable offsets and detects nonestimable rows after pivoting", {
  x <- cbind(1, 1e9 + 1:50)
  fit <- .least_squares(x, 1:50)
  expect_equal(fit$rank, 2L)
  expect_equal(unname(fit$coefficients[2]), 1, tolerance = 1e-6)
  expect_null(fit$estimability)
  basis <- cbind(1, 1:50, 1e-10 * (1:50), cos(1:50))
  for (unit in c(1, 1e-15, 1e17)) {
    fit <- .least_squares(basis * unit, 1:50)
    expect_equal(fit$rank, 3L)
    expect_true(.check_estimable(fit, basis, "test"))
    changed <- basis
    changed[3, 3] <- 0
    expect_error(.check_estimable(fit, changed, "test"), "not estimable for row 3")
    expect_true(.check_estimable(list(rank = 3L), changed, "legacy"))
  }
})

test_that("validation rejects unidentified candidates and permits positive ridge", {
  d <- numerics_panel()
  fold <- 1L + d$id %% 3L
  d$x <- as.numeric(fold == 1L)
  tune <- function(lambda, penalty = "ridge", S = NULL) {
    fit_lrd(d, id, visit, a, y, "x", ps = 0.5, penalty = penalty, S = S,
            foldid = fold, lambda = lambda)
  }
  expect_error(tune(c(1, 0)), "not estimable")
  expect_error(tune(c(1, 0), "spline", diag(c(0, 1))), "not estimable")
  expect_true(all(is.finite(tune(c(1, 0.1))$cv_model$cvm)))
})

test_that("matrix and list treatment columns are rejected before recoding", {
  for (x in list(matrix(c(-1, 1), 2), list(0, 1))) {
    expect_error(.binary_treatment(x), "atomic vector")
    expect_error(.signed_treatment(x), "atomic vector")
  }
  d <- numerics_panel()
  expect_error(make_subject_folds(d, id, a, matrix(3)), "nfolds")
  expect_error(.check_propensity(matrix(0.5), d$a, nrow(d)), "probability")
})

test_that("ridge preserves independent effects when unscaled columns use different units", {
  # The last slope is orthogonal to both the intercept and a huge column.
  effect <- c(-1, -1, 1, 1)
  large <- 1e20 * c(-1, 1, -1, 1)
  for (x in list(cbind(1, large, effect), cbind(1, large, 2 * large, effect))) {
    design <- .penalty_design(x, effect, x, 4, FALSE)
    fit <- .ridge_path(design, c(1, 0))
    expect_equal(fit$rank, 3L)
    expect_equal(fit$beta[ncol(x), ], c(2 / 3, 1), tolerance = 1e-10)
    expect_equal(as.numeric(x %*% fit$beta[, 2]), effect, tolerance = 1e-10)
  }
})

test_that("extreme response units retain the requested elastic-net mix", {
  skip_if_not_installed("glmnet")
  x <- cbind(1, c(-1, -1, 1, 1))
  for (unit in c(1e-60, 1e60)) {
    design <- .penalty_design(x, unit * x[, 2], x, 4, FALSE)
    for (alpha in c(1, 0.3)) {
      lambda <- unit / alpha
      # Here the score is 2 * unit and the curvature is 2.
      expected <- unit / (2 + (1 - alpha) * lambda)
      value <- .lasso_path(design, lambda, alpha)[2L, 1L]
      expect_equal(unname(value / expected), 1, tolerance = 1e-10)
    }
  }
})

test_that("the zero tuning endpoint retains rank information for future predictions", {
  skip_if_not_installed("glmnet")
  d <- numerics_panel()
  d$alias <- d$x
  ols <- fit_lrd(d, id, visit, a, y, c("x", "alias"), ps = 0.5)
  for (penalty in c("lasso", "elastic_net", "ridge", "spline")) {
    run <- function(value) {
      fit_lrd(d, id, visit, a, y, c("x", "alias"), ps = 0.5, penalty = penalty,
              lambda = value, seed = 746,
              S = if (penalty == "spline") diag(c(0, 1, 1)))
    }
    fit <- run(0)
    expect_equal(predict(fit), predict(ols))
    expect_error(predict(fit, data.frame(x = 1, alias = 0)), "not estimable")
    if (penalty %in% c("lasso", "elastic_net")) {
      cv <- run(c(1, 0))$cv_model
      expect_equal(cv$lambda, c(1, 0))
      expect_true(all(is.finite(cv$cvm)))
    }
  }
})

test_that("high-dimensional penalized fits satisfy the projected score bounds", {
  skip_if_not_installed("glmnet")
  d <- numerics_panel()
  n <- length(unique(d$id))
  z <- cos(outer(seq_len(nrow(d)), 1:36, "*") / 5)
  colnames(z) <- paste0("z", 1:36)
  wide <- cbind(d, z)
  X <- d$a * cbind(1, z) / 2
  for (alpha in c(0.45, 1)) {
    lambda <- 0.2
    fit <- fit_lrd(wide, id, visit, a, y, colnames(z), ps = 0.5, lambda = lambda,
                   penalty = if (alpha == 1) "lasso" else "elastic_net",
                   alpha = if (alpha < 1) alpha, standardize = FALSE, refit = FALSE)
    beta <- fit$coefficients
    score <- as.numeric(4 * crossprod(X, d$y - X %*% beta) / n)
    b <- beta[-1]
    smooth <- score[-1] - (1 - alpha) * lambda * b
    gap <- ifelse(b == 0, pmax(abs(smooth) - lambda * alpha, 0),
                  abs(smooth - lambda * alpha * sign(b)))
    expect_lt(abs(score[1]), 1e-10)
    expect_lt(max(gap), 1e-4)
  }
})
