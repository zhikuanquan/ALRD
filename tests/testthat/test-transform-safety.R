test_that("scale options are matched once and learned only on training rows", {
  d <- data.frame(x = c(1:8, 70, 99))
  train <- d$x <= 8
  centered <- d$x - mean(d$x[train])
  standardized <- centered / sd(d$x[train])
  rms <- sqrt(sum(d$x[train]^2) / (sum(train) - 1))
  check <- function(formula, expected) {
    recipe <- .train_basis(.basis_spec(formula, d, "covariates"), d, train)
    expect_equal(as.numeric(recipe$matrix[, 2]), expected)
    single <- .predict_basis(recipe, d[10, , drop = FALSE])
    expect_equal(as.numeric(single[, 2]), expected[10])
  }
  check(~ scale(x, TRUE), standardized)
  check(~ scale(x, , TRUE), standardized)
  check(~ scale(x, TRUE, FALSE), centered)
  check(~ scale(x, FALSE, TRUE), d$x / rms)
  suppressWarnings(check(~ scale(x, ce = TRUE, sc = FALSE), centered))
  check(~ scale(x, 2, 3), (d$x - 2) / 3)
  check(~ scale(center = TRUE, x = x), standardized)
  expect_error(.basis_spec(~ scale(center = TRUE), d, "covariates"), "predictor")
  expect_error(.basis_spec(~ scale(x, x), d, "covariates"), "fixed")
})

test_that("named scale options retain labels alongside other fitted transforms", {
  d <- data.frame(x = c(1:12, 4.5, 10.5))
  train <- seq_len(nrow(d)) <= 12
  formula <- ~ scale(log(x), scale = FALSE, center = TRUE) +
    splines::bs(log(x), df = 4) + stats::poly(sqrt(x), 2)
  recipe <- .train_basis(.basis_spec(formula, d, "covariates"), d, train)
  expect_identical(recipe$columns, colnames(model.matrix(formula, d[train, , drop = FALSE])))
  expected <- cbind(1, log(d$x) - mean(log(1:12)),
                    predict(splines::bs(log(1:12), df = 4), log(d$x)),
                    predict(stats::poly(sqrt(1:12), 2), sqrt(d$x)))
  expect_equal(as.numeric(recipe$matrix), as.numeric(expected))
  single <- .predict_basis(recipe, d[14, , drop = FALSE])
  expect_equal(as.numeric(single), as.numeric(expected[14, ]))
})

test_that("scale works across treatment, main and propensity formulas in CV", {
  d <- simulate_alrd_data(64, scenario = 3, seed = 7)
  run <- function(ite, main, ps) {
    fit_alrd(d, id, time, treatment, outcome, ite, main_covariates = main,
             ps_covariates = ps, penalty = "ridge", lambda = c(0.05, 0.5),
             nfolds = 3, seed = 42)
  }
  fit <- run(~ time * scale(z1, TRUE), ~ scale(z2, TRUE, FALSE) + time,
             ~ scale(z1, TRUE, FALSE))
  ref <- run(~ time * scale(z1, center = TRUE), ~ scale(z2, center = TRUE, scale = FALSE) + time,
             ~ scale(z1, center = TRUE, scale = FALSE))
  expect_equal(fit$cv_model$subject_loss, ref$cv_model$subject_loss)
  expect_equal(predict(fit), predict(ref))
  expect_equal(predict(fit, d[1, , drop = FALSE]), predict(ref)[1])
})
