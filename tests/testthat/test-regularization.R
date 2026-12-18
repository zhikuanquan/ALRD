# An independent block-matrix calculation on unequal and interleaved visits.
regularization_data <- function() {
  d <- simulate_alrd_data(54, times = c(0, 0.5, 2), scenario = 3, seed = 724)
  d <- d[-c(2, 3, 18, 22, 71), ]
  d[sample.int(nrow(d)), ]
}

regularization_score <- function(d, fit) {
  x <- model.matrix(~ time + z1 + z2, d) * d$treatment / 2
  blocks <- split(seq_len(nrow(d)), d$id)
  gradient <- lapply(blocks, function(i) {
    v <- 2 * (0.6 * diag(length(i)) + 0.4)
    w <- (1 + d$id[i[1]] / 54) / fit$propensity_for_received[i[1]]
    w * crossprod(x[i, , drop = FALSE], solve(v, fit$residuals[i]))
  })
  as.numeric(2 * Reduce("+", gradient) / length(blocks))
}

test_that("ridge satisfies the per-subject normal equations on the original basis", {
  d <- regularization_data()
  for (f in list(fit_alrd, fit_lrd)) {
    for (scale in c(FALSE, TRUE)) {
      fit <- f(d, id, time, treatment, outcome, c("time", "z1", "z2"),
               covariance = "exchangeable", rho = 0.4, sigma2 = 2, ps = d$propensity,
               weights = 1 + d$id / 54, penalty = "ridge", lambda = 0.6,
               standardize = scale)
      s <- if (scale) vapply(d[c("time", "z1", "z2")], sd, numeric(1)) else 1
      expect_equal(regularization_score(d, fit),
                   c(0, unname(0.6 * s^2 * fit$coefficients[-1])), tolerance = 1e-9)
    }
  }
})

test_that("elastic net respects both KKT terms and a free intercept", {
  skip_if_not_installed("glmnet")
  d <- regularization_data()
  for (value in c(0.3, 1000)) {
    fit <- fit_alrd(d, id, time, treatment, outcome, c("time", "z1", "z2"),
                    covariance = "exchangeable", rho = 0.4, sigma2 = 2, ps = d$propensity,
                    weights = 1 + d$id / 54, penalty = "elastic_net", alpha = 0.4,
                    lambda = value, standardize = TRUE, refit = FALSE)
    score <- regularization_score(d, fit)
    s <- vapply(d[c("time", "z1", "z2")], sd, numeric(1))
    b <- fit$coefficients[-1]
    if (value == 0.3) expect_true(any(b != 0)) else expect_true(all(b == 0))
    smooth <- score[-1] / s - value * 0.6 * s * b
    gap <- ifelse(b == 0, pmax(abs(smooth) - value * 0.4, 0),
                  abs(smooth - value * 0.4 * sign(b)))
    expect_lt(max(abs(score[1]), gap), 1e-5)
  }
})

test_that("ridge handles a zero penalty and collinear slopes", {
  d <- regularization_data()
  d$duplicate <- d$z1
  base <- fit_lrd(d, id, time, treatment, outcome, "z1", ps = 0.5)
  fit <- fit_lrd(d, id, time, treatment, outcome, c("z1", "duplicate"), ps = 0.5,
                 penalty = "ridge", lambda = 0)
  expect_equal(fit$fitted.values, base$fitted.values)
  expect_equal(unname(fit$coefficients[2]), unname(fit$coefficients[3]))
  d$constant <- 10.3
  flat <- fit_lrd(d, id, time, treatment, outcome, "constant", ps = d$propensity,
                  covariance = "exchangeable", rho = 0.3, penalty = "ridge", lambda = 0)
  expect_equal(flat$rank, 1)
  expect_equal(unname(flat$coefficients[2]), 0)
})

test_that("ridge CV stores reusable subject losses and training-specific grids", {
  d <- regularization_data()
  fold <- as.integer(1 + d$id %% 3)
  fit <- fit_lrd(d, id, time, treatment, outcome, "time", ps = 0.5,
                 penalty = "ridge", foldid = fold, lambda_rule = "1se")
  cv <- fit$cv_model
  expect_equal(cv$foldid, fold)
  expect_equal(rownames(cv$subject_loss), as.character(unique(d$id)))
  expect_equal(colMeans(cv$subject_loss), cv$cvm)
  expect_equal(fit$lambda, cv$lambda[which(cv$cvm <= min(cv$cvm) + cv$cvsd[cv$best])[1]])
  for (k in 1:3) {
    tr <- d[fold != k, ]
    te <- d[fold == k, ]
    # For a single slope and ps=0.5 the curvature after intercept projection
    # and sample-SD scaling reduces to (number of visits - 1) / subjects.
    curvature <- (nrow(tr) - 1) / length(unique(tr$id))
    expect_equal(max(cv$fold_lambda[k, ]), 1000 * curvature)
    ref <- fit_lrd(tr, id, time, treatment, outcome, "time", ps = 0.5,
                   penalty = "ridge", lambda = cv$fold_lambda[k, cv$one_se])
    err <- te$outcome - te$treatment * predict_ite(ref, te) / 2
    loss <- tapply(2 * err^2, te$id, sum)
    expect_equal(unname(cv$subject_loss[names(loss), cv$one_se]), as.numeric(loss))
  }
})

test_that("held-out data cannot move the elastic-net grid for that split", {
  skip_if_not_installed("glmnet")
  d <- regularization_data()
  fold <- as.integer(1 + d$id %% 3)
  run <- function(dat) fit_alrd(
    dat, id, time, treatment, outcome, ~ time * z1, ps = 0.5, foldid = fold,
    main_covariates = ~ time + splines::ns(z2, df = 3), main_method = "lasso",
    covariance = "exchangeable", penalty = "elastic_net", alpha = 0.55, seed = 392
  )
  old <- run(d)
  d$outcome[fold == 1] <- d$outcome[fold == 1] + 7
  d$z2[fold == 1] <- d$z2[fold == 1] * 1.3
  changed <- run(d)
  expect_equal(old$cv_model$fold_lambda[1, ], changed$cv_model$fold_lambda[1, ])
  expect_equal(old$cv_model$rho[1], changed$cv_model$rho[1])
  expect_equal(old$cv_model$sigma2[1], changed$cv_model$sigma2[1])
  expect_false(isTRUE(all.equal(old$cv_model$cvm, changed$cv_model$cvm)))
})
