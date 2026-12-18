test_that("arm averaging recovers a contrast with unequal allocation and wrong PS", {
  d <- data.frame(id = rep(1:10, each = 3), t = 1:3)
  d$a <- ifelse(d$id <= 8, 1, -1)
  d$y <- d$t + d$a
  expect_warning(
    fit <- fit_alrd(d, id, t, a, y, "t", ps = 0.5, covariance = "exchangeable"),
    "fallback"
  )
  expect_equal(fit$main_effect, d$t)
  expect_equal(predict_ite(fit), rep(2, nrow(d)))
  expect_equal(fit$sigma2, 1)
  expect_true(fit$rho_estimation$fallback)
  expect_equal(fit$empirical_loss, 0, tolerance = 1e-12)
})

test_that("AR(1) moments use observed-arm residuals and actual times only once", {
  d <- simulate_alrd_data(52, times = c(0, 0.5, 2, 3), seed = 41)[-c(3, 14, 32), ]
  fit <- fit_alrd(d, id, time, treatment, outcome, "time", ps = 0.4,
                  main_covariates = c("time", "z1"), covariance = "ar1")
  arm <- lm(outcome ~ (time + z1) * treatment, d)
  e <- unname(resid(arm))
  pairs <- do.call(cbind, lapply(split(seq_len(nrow(d)), d$id), combn, 2))
  lag <- abs(d$time[pairs[1, ]] - d$time[pairs[2, ]])
  target <- function(r) sum((e[pairs[1, ]] * e[pairs[2, ]] / mean(e^2) - r^lag)^2)
  expect_equal(fit$rho, optimize(target, c(0, 0.95))$minimum, tolerance = 2e-4)
  expect_equal(fit$main_model$residuals, e)
  replay <- fit_alrd(d, id, time, treatment, outcome, "time", ps = 0.4,
                     main_covariates = c("time", "z1"), covariance = "ar1",
                     rho = fit$rho, sigma2 = fit$sigma2)
  expect_equal(replay$rho_estimation$iterations, 0L)
  expect_equal(replay$coefficients, fit$coefficients)
  expect_equal(replay$subject_loss, fit$subject_loss)
  v <- working_covariance(d, id, time, "ar1", fit$rho, fit$sigma2)
  tt <- d$time[d$id == 1]
  expect_equal(v[["1"]], fit$sigma2 * fit$rho^abs(outer(tt, tt, "-")))
  expect_error(working_covariance(d, id, time, sigma2 = 0), "sigma2")
})

test_that("spline fits solve S5.2 with n subjects and an unpenalized intercept", {
  d <- simulate_alrd_data(32, seed = 32)[-c(1, 3, 7), ]
  d$t2 <- d$time^2
  x <- model.matrix(~ time + t2, d) * d$treatment / 2
  S <- crossprod(matrix(c(0, 1, -1), 1))
  for (f in list(fit_alrd, fit_lrd)) {
    fit <- f(d, id, time, treatment, outcome, c("time", "t2"),
             ps = 0.5, penalty = "spline", S = S, sigma2 = 2, lambda = 0.2)
    z <- d$outcome - fit$main_effect
    beta <- solve(crossprod(x) + 32 * 0.2 * S, crossprod(x, z))
    expect_equal(unname(fit$coefficients), as.numeric(beta), tolerance = 1e-9)
  }
  expect_error(fit_lrd(d, id, time, treatment, outcome, "time", ps = 0.5,
                       penalty = "spline", S = diag(2), lambda = 1), "intercept")
  expect_error(fit_lrd(d, id, time, treatment, outcome, "time", ps = 0.5,
                       penalty = "spline", S = diag(c(0, -1)), lambda = 1), "semidefinite")
})

test_that("CV uses the training nuisances and scores whole held-out trajectories", {
  d <- simulate_alrd_data(61, times = c(1, 2, 4), seed = 44)[-c(2, 9, 18), ]
  grid <- c(0.2, 0.01)
  fit <- fit_alrd(d, id, time, treatment, outcome, c("time", "z1"),
                  ps_covariates = "z1", covariance = "exchangeable",
                  penalty = "spline", S = diag(c(0, 1, 1)), lambda = grid,
                  nfolds = 2, seed = 1)
  cv <- fit$cv_model
  expect_true(all(vapply(split(cv$foldid, d$id), function(x) length(unique(x)) == 1,
                         logical(1))))
  totals <- numeric(length(grid))
  for (k in 1:2) {
    train <- d[cv$foldid != k, ]
    test <- d[cv$foldid == k, ]
    ps_fit <- glm(I(treatment == 1) ~ z1, train[!duplicated(train$id), ], family = binomial())
    p <- pmin(0.99, pmax(0.01, predict(ps_fit, test, type = "response")))
    pr <- ifelse(test$treatment == 1, p, 1 - p)
    arm <- lm(outcome ~ (time + z1) * treatment, train)
    main <- predict(arm, transform(test, treatment = 0))
    for (j in seq_along(grid)) {
      one <- fit_alrd(train, id, time, treatment, outcome, c("time", "z1"),
                      ps_covariates = "z1", covariance = "exchangeable",
                      penalty = "spline", S = diag(c(0, 1, 1)), lambda = grid[j])
      expect_equal(cv$rho[k], one$rho)
      expect_equal(cv$sigma2[k], one$sigma2)
      r <- test$outcome - main - test$treatment * predict_ite(one, test) / 2
      for (ii in split(seq_len(nrow(test)), test$id)) {
        v <- one$sigma2 * ((1 - one$rho) * diag(length(ii)) + one$rho)
        totals[j] <- totals[j] + drop(crossprod(r[ii], solve(v, r[ii]))) / pr[ii[1]]
      }
    }
  }
  expect_equal(cv$cvm, totals / length(unique(d$id)), tolerance = 1e-8)
  expect_equal(fit$lambda, grid[which.min(totals)])
})

test_that("fold covariance domains accommodate a longer irregular validation schedule", {
  d <- data.frame(id = rep(1:20, each = 2), t = 1:2,
                  a = rep(c(-1, 1), each = 20), y = c(-1, 1))
  d <- rbind(d, data.frame(id = 1, t = 2.5, a = -1, y = 0))
  for (cov in c("ar1", "exchangeable")) {
    fit <- fit_lrd(d, id, t, a, y, "t", main_covariates = NULL, ps = 0.5,
                   covariance = cov, penalty = "spline", S = diag(c(0, 1)),
                   lambda = c(0.2, 0.01), nfolds = 5, seed = 42)
    expect_true(all(is.finite(fit$cv_model$cvm)))
    if (cov == "ar1") expect_gte(min(fit$cv_model$rho), 0)
    if (cov == "exchangeable") expect_gt(min(fit$cv_model$rho), -0.5)
  }
})

test_that("lasso uses the S5 gradient and refitting cannot change V", {
  skip_if_not_installed("glmnet")
  d <- simulate_alrd_data(58, times = c(1, 2, 4), seed = 528)[-c(3, 8, 19), ]
  for (f in list(fit_alrd, fit_lrd)) {
    run <- function(refit) f(d, id, time, treatment, outcome, "z1",
                             main_covariates = c("time", "z1"), main_penalty = "none",
                             covariance = "exchangeable", ps = 0.4,
                             penalty = "lasso", standardize = FALSE,
                             lambda = 0.03, refit = refit)
    fit <- run(FALSE)
    x <- model.matrix(~ z1, d) * d$treatment / 2
    score <- Reduce("+", lapply(split(seq_len(nrow(d)), d$id), function(ii) {
      v <- fit$sigma2 * ((1 - fit$rho) * diag(length(ii)) + fit$rho)
      crossprod(x[ii, ], solve(v, fit$residuals[ii])) / fit$propensity_for_received[ii[1]]
    }))
    expect_true(fit$coefficients[2] != 0)
    expect_equal(as.numeric(2 * score / 58), c(0, 0.03 * sign(unname(fit$coefficients[2]))),
                 tolerance = 1e-6)
    refit <- run(TRUE)
    expect_equal(refit$rho, fit$rho)
    expect_equal(refit$sigma2, fit$sigma2)
    expect_equal(refit$main_effect, fit$main_effect)
    expect_equal(refit$lasso_coefficients, fit$coefficients)
    expect_lte(refit$empirical_loss, fit$empirical_loss + 1e-10)
  }
})

test_that("two-fold lasso preserves the arm intercept and matches V across methods", {
  skip_if_not_installed("glmnet")
  d <- simulate_alrd_data(50, times = c(0, 1, 2), seed = 31)
  d$outcome <- 100 + d$outcome
  run <- function(f) f(d, id, time, treatment, outcome, c("time", "z1"),
                       ps = 0.5, penalty = "lasso", nfolds = 2L, seed = 27,
                       covariance = "exchangeable")
  alrd <- run(fit_alrd)
  lrd <- run(fit_lrd)
  expect_gt(mean(alrd$main_effect), 90)
  expect_equal(lrd$rho, alrd$rho)
  expect_equal(lrd$sigma2, alrd$sigma2)
  expect_equal(lrd$cv_model$rho, alrd$cv_model$rho)
  expect_equal(lrd$cv_model$sigma2, alrd$cv_model$sigma2)
  expect_equal(alrd$refit_model$rho, alrd$rho)
  expect_true(all(is.finite(alrd$cv_model$cvm)))
})
