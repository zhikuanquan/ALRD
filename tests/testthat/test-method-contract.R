# Unbalanced visits, nonconstant propensities, and interleaved subject rows.
method_data <- function() {
  d <- simulate_alrd_data(n = 40, times = c(0, 0.5, 2), scenario = 3, seed = 19)
  d <- d[-c(2, 8, 20), ]
  d[sample.int(nrow(d)), ]
}

# Solve S5 directly with small dense precision blocks, without whitening.
direct_subject_gls <- function(x, y, dat, weights, covariance, rho, sigma2 = 1) {
  groups <- split(seq_len(nrow(dat)), dat$id)
  w <- matrix(0, nrow(dat), nrow(dat))
  for (ii in groups) {
    tt <- dat$time[ii]
    v <- switch(covariance,
      independence = diag(length(ii)),
      exchangeable = (1 - rho) * diag(length(ii)) + rho,
      ar1 = rho ^ abs(outer(tt, tt, "-")))
    w[ii, ii] <- solve(sigma2 * v) * weights[ii[1]]
  }
  beta <- drop(solve(crossprod(x, w %*% x), crossprod(x, w %*% y)))
  r <- y - drop(x %*% beta)
  loss <- vapply(groups, function(ii) {
    drop(crossprod(r[ii], w[ii, ii, drop = FALSE] %*% r[ii]))
  }, numeric(1))
  list(beta = unname(beta), loss = loss)
}

test_that("LRD and ALRD match the fixed-V normal equations and subject loss", {
  dat <- method_data()
  basis <- model.matrix(~ time + z1 + z2, dat)
  design <- basis * dat$treatment / 2
  user_weights <- 1 + dat$id / 40
  received <- ifelse(dat$treatment == 1, dat$propensity, 1 - dat$propensity)
  weights <- user_weights / received
  plus <- lm(outcome ~ time + z1 + z2, dat, subset = treatment == 1)
  minus <- lm(outcome ~ time + z1 + z2, dat, subset = treatment == -1)
  main <- (coef(plus) + coef(minus)) / 2
  augmented <- dat$outcome - drop(basis %*% main)
  for (covariance in c("independence", "exchangeable", "ar1")) {
    args <- list(data = dat, id = "id", time = "time", treatment = "treatment",
                 outcome = "outcome", covariates = c("time", "z1", "z2"),
                 ps = dat$propensity, weights = user_weights,
                 covariance = covariance, rho = 0.4)
    for (f in list(fit_lrd, fit_alrd)) {
      fit <- do.call(f, args)
      y <- if (inherits(fit, "alrd_fit")) augmented else dat$outcome
      oracle <- direct_subject_gls(design, y, dat, weights, covariance, 0.4)
      expect_equal(unname(fit$coefficients), oracle$beta, tolerance = 1e-9)
      expect_equal(predict_ite(fit), as.numeric(basis %*% oracle$beta))
      expect_equal(fit$subject_loss[names(oracle$loss)], oracle$loss)
      expect_equal(fit$empirical_loss, mean(oracle$loss))
      if (inherits(fit, "alrd_fit")) {
        expect_equal(unname(fit$main_model$coefficients), unname(main))
        expect_equal(unname(fit$main_effect), as.numeric(basis %*% main))
      }
      binary <- args
      binary$data$treatment <- (dat$treatment + 1) / 2
      expect_equal(do.call(f, binary)$coefficients, fit$coefficients)
    }
  }
})

test_that("pooled observed-arm residuals fix V before either contrast fit", {
  d <- method_data()
  plus <- lm(outcome ~ time + z1 + z2, d, subset = treatment == 1)
  minus <- lm(outcome ~ time + z1 + z2, d, subset = treatment == -1)
  e <- d$outcome - ifelse(d$treatment == 1, predict(plus, d), predict(minus, d))
  products <- unlist(lapply(split(e, d$id), function(x) combn(x, 2, prod)))
  sigma2 <- mean(e^2)
  rho <- mean(products) / sigma2
  main <- (predict(plus, d) + predict(minus, d)) / 2
  for (f in list(fit_lrd, fit_alrd)) {
    fit <- f(d, id, time, treatment, outcome, "z1", ps = 0.5,
             main_covariates = c("time", "z1", "z2"), covariance = "exchangeable")
    other <- f(d, id, time, treatment, outcome, c("time", "z2"), ps = d$propensity,
               main_covariates = c("time", "z1", "z2"), covariance = "exchangeable")
    expect_equal(fit$rho_estimation$iterations, 1L)
    expect_equal(fit$rho, rho)
    expect_equal(fit$sigma2, sigma2)
    expect_equal(other$rho, rho)
    expect_equal(other$sigma2, sigma2)
    y <- if (inherits(fit, "alrd_fit")) d$outcome - main else d$outcome
    oracle <- direct_subject_gls(model.matrix(~ z1, d) * d$treatment / 2, y, d,
                                 rep(2, nrow(d)), "exchangeable", rho, sigma2)
    expect_equal(unname(fit$coefficients), oracle$beta)
    expect_equal(fit$empirical_loss, mean(oracle$loss))
  }
})

test_that("baseline propensity is fitted once per subject and mapped to input order", {
  d <- method_data()
  base <- d[!duplicated(d$id), ]
  model <- glm(I(treatment == 1) ~ z1 + z2, base, family = binomial())
  ps <- as.numeric(fitted(model))[match(d$id, base$id)]
  for (f in list(fit_lrd, fit_alrd)) {
    fit <- f(d, id, time, treatment, outcome, "time", ps_covariates = c("z1", "z2"))
    expect_equal(unname(fit$propensity_scores), ps)
    expect_equal(unname(fit$propensity_for_received), ifelse(d$treatment == 1, ps, 1 - ps))
  }
})

test_that("treatment, propensity, and positive weights must be subject-level", {
  d <- method_data()
  changed <- d
  changed$treatment[1] <- -d$treatment[1]
  for (f in list(fit_lrd, fit_alrd)) {
    expect_error(f(changed, id, time, treatment, outcome, "z1", ps = 0.5), "treatment")
    expect_error(f(d, id, time, treatment, outcome, "z1", ps = 0.4 + d$time / 10),
                 "ps|propensity")
    for (w in list(1 + d$time, as.numeric(d$id != 1))) {
      expect_error(f(d, id, time, treatment, outcome, "z1", ps = 0.5, weights = w),
                   "weight")
    }
  }
})

test_that("invalid correlation domains fail with actionable errors", {
  d <- data.frame(id = rep(1, 5), time = 1:5)
  expect_error(working_covariance(d, id, time, "exchangeable", -0.5), "must exceed")
  expect_error(working_covariance(d, id, time, "exchangeable", -0.25), "must exceed")
  d$time <- c(0, 0.5, 1, 2, 3)
  expect_error(working_covariance(d, id, time, "ar1", -0.5), "integer time gaps")
  d$time[2] <- 0
  expect_error(working_covariance(d, id, time, "ar1", 0.5), "distinct")
  d$time[1] <- Inf
  expect_error(working_covariance(d, id, time, "independence"), "finite numeric")
  dat <- simulate_alrd_data(n = 20, seed = 12)
  for (f in list(fit_lrd, fit_alrd)) {
    expect_error(f(dat, id, time, treatment, outcome, "z1", ps = 0.5,
                   covariance = "exchangeable", rho = -0.5), "must exceed")
  }
})

test_that("valid correlations retain the actual time-gap definition", {
  d <- data.frame(id = rep(1, 3), time = c(0, 0.5, 2))
  expect_equal(working_covariance(d, id, time, "ar1", 0.4)[[1]],
                0.4 ^ abs(outer(d$time, d$time, "-")))
  d$time <- c(1, 2, 4)
  expect_equal(working_covariance(d, id, time, "ar1", -0.4)[[1]],
                (-0.4) ^ abs(outer(d$time, d$time, "-")))
  expect_gt(min(eigen(working_covariance(d, id, time, "exchangeable", -0.4)[[1]],
                      symmetric = TRUE)$values), 0)
})

test_that("residual updates respect subject size and fractional time domains", {
  residual <- rep(c(1, -1, 1, -1, 0), 6)
  id <- rep(1:6, each = 5)
  rho <- ALRD:::.estimate_working_rho(residual, id, rep(1:5, 6),
                                    "exchangeable", 0.3)
  expect_gt(rho, -0.25)
  v <- ALRD:::.correlation_matrix(1:5, "exchangeable", rho)
  expect_gt(min(eigen(v, symmetric = TRUE)$values), 0)
  rho_ar <- ALRD:::.estimate_working_rho(residual, id, rep(c(0, 0.5, 1, 2, 3), 6),
                                       "ar1", 0.3)
  expect_gte(rho_ar, 0)
  expect_true(all(is.finite(ALRD:::.correlation_matrix(c(0, 0.5, 1, 2, 3), "ar1", rho_ar))))
})
