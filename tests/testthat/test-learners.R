test_that("assignment learners use treated-arm probabilities under each coding", {
  y <- rep(c(0, 1, 0, 0, 1), 4L)
  labels <- ifelse(y == 1, "treatment", "control")
  for (arm in list(y, 2 * y - 1, y == 1, labels, factor(labels),
                   factor(1 - y, levels = c(1, 0)))) {
    d <- data.frame(arm)
    fit <- estimate_ps(d, arm, character(0), ps_method = ridge_ps())
    expect_equal(fit$raw_scores, rep(mean(y), length(y)))
    expect_equal(unname(fit$learner$coefficients), qlogis(mean(y)))
    callback <- function(x, y, newx) {
      expect_equal(dim(x), c(20L, 1L))
      expect_true(all(x == newx))
      y
    }
    custom <- estimate_ps(d, "arm", ~ 1, trim = c(0.1, 0.95), ps_method = callback)
    expect_equal(custom$raw_scores, y)
    expect_equal(custom$scores, ifelse(y == 1, 0.95, 0.1))
  }
  expect_s3_class(estimate_ps(d, arm, ~ 1)$model, "glm")
})

test_that("ridge solves the declared penalized Bernoulli score equations", {
  d <- simulate_alrd_data(124, scenario = 3, seed = 37)
  b <- d[!duplicated(d$id), ]
  x <- model.matrix(~ z1 + z2 + z11 * z12, b)
  y <- as.numeric(b$treatment == 1)
  for (std in c(TRUE, FALSE)) {
    learner <- ridge_ps(0.12, standardize = std)
    fit <- estimate_ps(b, treatment, ~ z1 + z2 + z11 * z12, ps_method = learner)
    beta <- fit$learner$coefficients
    p <- as.numeric(plogis(x %*% beta))
    expect_equal(p, fit$raw_scores)
    expect_equal(learner(x, y, x[1:4, ]), p[1:4])
    scale2 <- if (std) colMeans(sweep(x, 2L, colMeans(x))^2) else rep(1, ncol(x))
    scale2[1] <- 0
    score <- as.numeric(crossprod(x, p - y)) / nrow(x) + 0.12 * beta * scale2
    expect_lt(max(abs(score)), 1e-7)
  }
})

test_that("ridge handles separation, aliases and unequal visit counts", {
  subject <- rep(seq_len(15L), c(1:5, 5:1, 1:5))
  d <- data.frame(id = subject, time = seq_along(subject), arm = as.numeric(subject > 9),
                  outcome = sin(subject), a = as.numeric(subject > 9), constant = 42)
  d$copy <- d$a
  base <- d[!duplicated(d$id), ]
  model <- ridge_ps(0.005)
  intercept <- estimate_ps(base, arm, ~ constant, ps_method = model)
  expect_equal(intercept$scores, rep(6 / 15, 15))
  fit <- fit_lrd(d, id, time, arm, outcome, ~ 1, ps_covariates = ~ a + copy + constant,
                 ps_method = model, ps_trim = c(0.2, 0.7))
  expect_identical(fit$ps_method, "ridge")
  expect_null(fit$ps_model$model)
  beta <- fit$ps_model$learner$coefficients
  expect_equal(unname(beta["constant"]), 0)
  expect_equal(unname(beta["a"]), unname(beta["copy"]))
  expect_true(all(is.finite(beta)))
  expect_equal(fit$propensity_scores, ifelse(d$arm == 1, 0.7, 0.2))
  expect_equal(fit$propensity_for_received, ifelse(d$arm == 1, 0.7, 0.8))
  expect_equal(alrd_diagnostics(fit)$n_clipped, nrow(base))
  tiny <- data.frame(arm = c(-1, 1), z = c(-1, 1))
  p <- estimate_ps(tiny, arm, ~ z, ps_method = ridge_ps())$raw_scores
  expect_true(p[1] < 0.5 && p[2] > 0.5 && all(p > 0 & p < 1))
})

test_that("wide ridge designs preserve the penalty and ignore prediction rows when fitting", {
  set.seed(91)
  d <- data.frame(arm = rep(0:1, 6), matrix(rnorm(240), 12), fixed = 3)
  variables <- names(d)[-1]
  x <- model.matrix(reformulate(variables), d)
  method <- ridge_ps(0.3, FALSE)
  fit <- estimate_ps(d, arm, variables, ps_method = method)
  beta <- fit$learner$coefficients
  score <- crossprod(x, fit$raw_scores - d$arm) / nrow(x) + 0.3 * c(0, beta[-1])
  expect_lt(max(abs(score)), 1e-7)
  expect_equal(unname(beta["fixed"]), 0)
  newx <- x[1:2, ]
  newx[2, -1] <- 1e6
  expect_equal(method(x, d$arm, newx), as.numeric(plogis(newx %*% beta)))
})

test_that("GAM arm means match marginal predictions and observed-arm residuals", {
  skip_if_not_installed("mgcv")
  d <- simulate_alrd_data(66, scenario = 2, seed = 74)
  form <- as.formula("outcome ~ s(time, bs='cr', k=4) + s(z1, bs='cr', k=4) + z2",
                     env = asNamespace("mgcv"))
  for (method in c("REML", "ML")) {
    fitter <- if (method == "REML") fit_alrd else fit_lrd
    fit <- fitter(d, id, time, treatment, outcome, ~ time * z1, ps = 0.5,
                  main_covariates = ~ time + z1 + z2,
                  main_method = gam_learner(c("time", "z1"), 4, method),
                  covariance = "exchangeable")
    expect_identical(fit$main_method, "gam")
    expect_identical(fit$main_model$penalty, "smoothing")
    ref <- lapply(c(-1, 1), function(a) {
      mgcv::gam(form, data = d[d$treatment == a, ], method = method)
    })
    m0 <- as.numeric(predict(ref[[1]], d))
    m1 <- as.numeric(predict(ref[[2]], d))
    expect_equal(fit$main_model$mu_minus1, m0)
    expect_equal(fit$main_model$mu1, m1)
    expect_equal(fit$main_effect, if (method == "REML") (m0 + m1) / 2 else numeric(nrow(d)))
    e <- d$outcome - ifelse(d$treatment == 1, m1, m0)
    expect_equal(fit$sigma2, mean(e^2))
    info <- fit$main_model$control$learner
    expect_identical(info$method, method)
    expect_equal(unname(info$sp), unname(ref[[1]]$sp))
    expect_identical(names(info$edf), c("time", "z1"))
    expect_true(all(info$edf > 0 & info$edf <= 3 + 1e-7))
  }
})

test_that("GAM smooths use expanded design names and tolerate shifted visit times", {
  skip_if_not_installed("mgcv")
  d <- simulate_alrd_data(40, seed = 86)
  d <- d[d$treatment == 1, ]
  original <- model.matrix(~ time + z2, d)
  shifted <- model.matrix(~ I(time + 1e9) + z2, d)
  means <- function(x) {
    learner <- gam_learner(colnames(x)[2], 4)
    learner(x, d$outcome, d$id, d$time, x)
  }
  expect_equal(means(original), means(shifted), tolerance = 1e-6)
})

test_that("validation refits both learners and uses frozen training covariance", {
  skip_if_not_installed("mgcv")
  d <- simulate_alrd_data(52, scenario = 3, seed = 81)[-c(1, 2, 14, 29, 71, 90, 93), ]
  d <- d[order(d$time, d$id), ]
  fold <- make_subject_folds(d, id, treatment, nfolds = 2, seed = 233)
  grid <- c(1, 0.2)
  fit <- fit_alrd(d, id, time, treatment, outcome, ~ time + z1,
                  main_covariates = ~ time + z2, main_method = gam_learner("time", 4),
                  ps_covariates = ~ scale(z1) + z2, ps_method = ridge_ps(0.1, FALSE),
                  ps_trim = c(0.2, 0.85), penalty = "ridge", standardize = FALSE,
                  lambda = grid, foldid = fold, covariance = "exchangeable")
  cv <- fit$cv_model
  for (k in 1:2) {
    train <- fold != k
    base <- train & !duplicated(d$id)
    n <- sum(base)
    # Independent Newton updates using baseline rows and training-only scaling.
    z <- cbind(1, (d$z1 - mean(d$z1[base])) / sd(d$z1[base]), d$z2)
    x <- z[base, ]
    y <- as.numeric(d$treatment[base] == 1)
    beta <- numeric(3)
    penalty <- n * diag(c(0, 0.1, 0.1))
    for (i in 1:12) {
      p <- as.numeric(plogis(x %*% beta))
      h <- crossprod(x, x * (p * (1 - p))) + penalty
      beta <- beta - solve(h, crossprod(x, p - y) + penalty %*% beta)
    }
    p <- pmin(0.85, pmax(0.2, as.numeric(plogis(z %*% beta))))
    received <- ifelse(d$treatment == 1, p, 1 - p)

    form <- as.formula("outcome ~ s(time, bs='cr', k=4) + z2", env = asNamespace("mgcv"))
    arm <- function(a) {
      model <- mgcv::gam(form, data = d[train & d$treatment == a, ], method = "REML")
      as.numeric(predict(model, d))
    }
    m1 <- arm(1)
    m0 <- arm(-1)
    e <- d$outcome - ifelse(d$treatment == 1, m1, m0)
    sigma2 <- mean(e[train]^2)
    products <- lapply(split(e[train], d$id[train]), function(v) utils::combn(v, 2, prod))
    rho <- mean(unlist(products)) / sigma2
    expect_equal(cv$sigma2[k], sigma2)
    expect_equal(cv$rho[k], rho)

    # One weighted cross-product per subject suffices for the entire grid.
    xy <- cbind(d$outcome - (m1 + m0) / 2, model.matrix(~ time + z1, d) * d$treatment / 2)
    blocks <- split(seq_len(nrow(d)), d$id)
    q <- lapply(blocks, function(rows) {
      v <- sigma2 * ((1 - rho) * diag(length(rows)) + rho)
      crossprod(xy[rows, ], solve(v, xy[rows, ])) / received[rows[1L]]
    })
    total <- Reduce("+", q[as.character(d$id[base])]) / n
    heldout <- q[as.character(unique(d$id[!train]))]
    for (j in seq_along(grid)) {
      coef <- solve(total[-1, -1] + grid[j] / 2 * diag(c(0, 1, 1)), total[-1, 1])
      v <- c(1, -coef)
      loss <- vapply(heldout, function(block) drop(crossprod(v, block %*% v)), numeric(1))
      expect_equal(cv$subject_loss[names(loss), j], loss, tolerance = 2e-6)
    }
  }
})

test_that("learner misuse and unsupported training designs fail with guidance", {
  for (bad in list(0, -1, NA, Inf, c(0.1, 1), matrix(0.2))) {
    expect_error(ridge_ps(bad), "lambda")
  }
  expect_error(ridge_ps(standardize = 1), "standardize")
  expect_error(gam_learner(character(0)), "smooth")
  expect_error(gam_learner(c("time", "time")), "smooth")
  expect_error(gam_learner("time", k = 2), "integer")
  expect_error(gam_learner("time", k = 3.5), "integer")
  expect_error(gam_learner("time", method = "unknown"), "REML")
  d <- simulate_alrd_data(40, seed = 6)
  b <- d[!duplicated(d$id), ]
  x <- model.matrix(~ z1, b)
  expect_error(ridge_ps()(x, b$treatment, x), "both 0 and 1")
  expect_error(ridge_ps()(x, as.numeric(b$treatment == 1), x[, 2:1]), "intercept")
  expect_error(estimate_ps(b[b$treatment == 1, ], treatment, ~ 1, ps_method = ridge_ps()),
               "both treatment arms")
  expect_error(estimate_ps(b, treatment, ~ z1, ps_method = gam_learner("z1")), "main_method")
  expect_error(estimate_ps(b, treatment, ~ z1, ps_method = function(...) -1), "probabilities")
  fit <- function(method, formula = ~ time) {
    fit_alrd(d, id, time, treatment, outcome, ~ 1, ps = 0.5,
             main_covariates = formula, main_method = method)
  }
  expect_error(fit(ridge_ps()), "ps_method")
  if (requireNamespace("mgcv", quietly = TRUE)) {
    expect_error(fit(gam_learner("z1")), "Missing smooth")
    expect_error(fit(gam_learner("time", 6)), "distinct values")
    expect_error(fit(gam_learner("time"), ~ time + I(time * 2)), "full-rank")
  }
})

test_that("singular fits distinguish aliased predictors from unsupported predictions", {
  d <- data.frame(id = 1:28, time = 1, arm = rep(c(-1, 1), 14), y = cos(1:28),
                  z = sin(1:28), v = rep(0:1, each = 14))
  d$zcopy <- d$z
  d$observed <- as.numeric(d$arm == 1)
  tune <- function(ps_covariates, method = "logistic") {
    fit_lrd(d, id, time, arm, y, ~ z, ps_covariates = ps_covariates, ps_method = method,
            penalty = "ridge", lambda = c(1, 0.1), foldid = d$v + 1)
  }
  ref <- tune(~ z)
  alias <- tune(~ scale(z) + zcopy)
  expect_equal(alias$cv_model$cvm, ref$cv_model$cvm)
  expect_error(tune(~ v), "propensity prediction is not estimable")
  expect_true(all(is.finite(tune(~ v, ridge_ps())$cv_model$cvm)))
  expect_error(fit_alrd(d, id, time, arm, y, ~ z, ps = 0.5, main_covariates = ~ observed),
               "control arm prediction is not estimable")
})
