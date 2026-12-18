test_that("solver precision is explicit, reproducible, and independent of lambda", {
  skip_if_not_installed("glmnet")
  d <- simulate_alrd_data(84, times = c(0, 0.5, 1.25, 2.5), seed = 47)
  d <- d[!(d$time == 1.25 & d$id %% 2L == 0L), ]
  main <- ~ time * (z1 + z2 + z11 + z12)
  basic <- function(...) {
    fit_alrd(d, id, time, treatment, outcome, main, ps = 0.5,
             covariance = "exchangeable", main_method = "lm",
             penalty = "lasso", refit = FALSE, lambda = 0.07, ...)
  }
  usual <- basic()
  explicit <- basic(glmnet_thresh = 1e-10)
  tight <- basic(glmnet_thresh = 1e-13)
  expect_identical(usual$glmnet_thresh, list(arm = NULL, contrast = 1e-10))
  expect_identical(explicit$coefficients, usual$coefficients)
  expect_identical(tight$glmnet_thresh$contrast, 1e-13)
  expect_identical(tight$lambda, usual$lambda)
  expect_identical(covariance_blocks(tight), covariance_blocks(usual))
  objective <- function(f) {
    f$empirical_loss + f$lambda * sum(abs(coef(f)[-1L]) * f$scale)
  }
  expect_lte(objective(tight), objective(usual) + 1e-9)
  model <- fit_lrd(d, id, time, treatment, outcome, main, ps = 0.5,
                   penalty = "elastic_net", lambda = c(1, 0, 0.1),
                   main_method = "lasso", covariance = "exchangeable",
                   nfolds = 3, seed = 2)
  expect_identical(model$glmnet_thresh, list(arm = 1e-10, contrast = 1e-13))
  x <- fit_alrd(d, id, time, treatment, outcome, main, ps = 0.5, main_method = "lasso",
                glmnet_thresh = 1e-12, seed = 3, nfolds = 3)
  expect_identical(x$glmnet_thresh, list(arm = 1e-12, contrast = NULL))
  out <- validate_alrd(d, id, time, treatment, outcome, main, ps = 0.5, seed = 5,
                       outer_folds = 3, glmnet_thresh = 1e-12, penalty = "lasso",
                       lambda = 0.01, main_method = "lm")
  expect_true(is.finite(out$summary$loss))
  for (val in list(-1, 0, 1, Inf, NA_real_, c(1e-8, 1e-9), matrix(0.1), "tight")) {
    expect_error(basic(glmnet_thresh = val), "glmnet_thresh")
  }
  expect_error(fit_alrd(d, id, time, treatment, outcome, main, ps = 0.5,
                        glmnet_thresh = 1e-8), "glmnet_thresh")
})
