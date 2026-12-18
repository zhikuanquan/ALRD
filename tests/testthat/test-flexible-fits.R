test_that("custom covariance is time ordered, reusable and matches the direct loss", {
  d <- simulate_alrd_data(38, times = c(0, 0.5, 1.75), seed = 42)
  d <- d[d$id %% 3 != 0 | d$time != 0.5, ]
  d <- d[sample.int(nrow(d)), ]
  ids <- as.character(38:1)
  ps <- setNames(seq(0.2, 0.8, length.out = 38), ids)
  w <- setNames(1 + seq_along(ids) / 38, ids)
  block <- function(t) exp(-abs(outer(t, t, "-"))) + diag(1 + t, nrow = length(t))
  run <- function(v) fit_alrd(d, id, time, treatment, outcome, ~ time * z1,
                              ps = ps, weights = w, covariance = v)
  fit <- run(block)
  blocks <- covariance_blocks(fit)
  expect_equal(blocks, working_covariance(d, id, time, block))
  expect_equal(fit$propensity_scores, unname(ps[as.character(d$id)]))
  expect_equal(fit$weights, unname(w[as.character(d$id)]))
  loss <- vapply(names(blocks), function(key) {
    ii <- which(d$id == as.integer(key))
    rows <- ii[order(d$time[ii])]
    p <- if (d$treatment[rows[1]] == 1) ps[key] else 1 - ps[key]
    r <- residuals(fit)[rows]
    as.numeric(w[key] / p * crossprod(r, solve(block(d$time[rows]), r)))
  }, numeric(1))
  expect_equal(fit$subject_loss[names(blocks)], loss)
  expect_equal(coef(run(rev(blocks))), coef(fit))
  expect_equal(fit$rho_estimation$iterations, 0L)
  expect_error(run(diag(3)), "size 2")
  expect_error(run(blocks[-1]), "every subject")
  expect_error(run(function(t) matrix(1, length(t), length(t))), "positive definite")
  expect_error(run(function(t) outer(t, t, "-")), "symmetric")
  expect_error(fit_lrd(d, id, time, treatment, outcome, ps = 0.5,
                       covariance = block, rho = 0.2), "already specify")
  estimated <- run("exchangeable")
  replay <- run(covariance_blocks(estimated))
  expect_equal(coef(estimated), coef(replay))
  expect_equal(estimated$subject_loss, replay$subject_loss)
  expect_false(any(grepl("Rho:", capture.output(print(replay)))))
})

test_that("random-intercept arm fits use marginal predictions for g and V", {
  skip_if_not_installed("nlme")
  d <- simulate_alrd_data(60, times = 0:3, seed = 20)
  d <- d[d$id %% 2 == 0 | d$time != 2, ]
  fit <- fit_alrd(d, id, time, treatment, outcome, ~ time + z1, ps = 0.5,
                  main_covariates = ~ time * z1, main_method = "random_intercept",
                  covariance = "exchangeable")
  arm <- function(a) {
    m <- nlme::lme(outcome ~ time * z1, data = d[d$treatment == a, ],
                   random = ~ 1 | id, method = "REML")
    as.numeric(predict(m, d, level = 0))
  }
  plus <- arm(1)
  minus <- arm(-1)
  expect_equal(fit$main_effect, (plus + minus) / 2)
  expect_equal(fit$sigma2, mean((d$outcome - ifelse(d$treatment == 1, plus, minus))^2))
  expect_equal(fit$rho_estimation$iterations, 1L)
  expect_error(fit_alrd(d, id, time, treatment, outcome, ~ time + I(2 * time),
                        ps = 0.5, main_method = "random_intercept"), "full-rank")
})

test_that("custom learners train on whole training subjects only and trim fitted scores", {
  d <- simulate_alrd_data(60, times = 0:2, seed = 611)
  d$key <- d$id
  set.seed(341)
  old <- .Random.seed
  fold <- make_subject_folds(d, id, treatment, 3, seed = 11)
  expect_identical(.Random.seed, old)
  named <- rev(setNames(fold[!duplicated(d$id)], unique(d$id)))
  arms <- baseline <- list()
  mean_fn <- function(x, y, id, time, newx) {
    arms[[length(arms) + 1L]] <<- unique(id)
    stopifnot(nrow(x) == length(y), nrow(x) == length(time), all(x[, 1] == 1))
    rep(mean(y), nrow(newx))
  }
  ps_fn <- function(x, y, newx) {
    baseline[[length(baseline) + 1L]] <<- unname(x[, "key"])
    stopifnot(nrow(x) == length(y), all(y %in% c(0, 1)), all(x[, 1] == 1))
    ifelse(newx[, "key"] %% 2 == 0, 0, 1)
  }
  fit <- fit_alrd(d, id, time, treatment, outcome, ~ time * z1,
                  main_method = mean_fn, ps_method = ps_fn, ps_covariates = ~ key,
                  ps_trim = c(0.15, 0.8), penalty = "ridge", lambda = c(1, 0.1),
                  covariance = "exchangeable", foldid = named, seed = 81)
  expect_identical(old, .Random.seed)
  expect_identical(fit$cv_model$foldid, fold)
  expect_length(arms, 8)
  expect_length(baseline, 4)
  for (i in 1:4) {
    training <- unique(d$id[fold != i])
    expect_setequal(baseline[[i]], training)
    expect_setequal(c(arms[[2*i - 1]], arms[[2*i]]), training)
  }
  expect_equal(fit$propensity_scores, ifelse(d$key %% 2 == 0, 0.15, 0.8))
  expect_equal(alrd_diagnostics(fit)$n_clipped, 60)
  expect_error(fit_alrd(d, id, time, treatment, outcome, ~ z1,
                        main_method = function(...) 1), "finite numeric vector")
  expect_error(fit_lrd(d, id, time, treatment, outcome, ~ z1,
                       ps_method = function(...) rep(-1, 60)), "probabilities")
  expect_error(fit_lrd(d, id, time, treatment, outcome, ~ z1,
                       ps = 0.5, ps_method = ps_fn), "supplied")
  bad <- fold
  bad[1] <- 1 + bad[1] %% 3
  tune <- function(f) fit_lrd(d, id, time, treatment, outcome, ~ z1, ps = 0.5,
                              foldid = f, penalty = "ridge")
  expect_error(tune(bad), "constant within subject")
  expect_error(tune(1L + (d$treatment == 1)), "both treatment arms")
  expect_error(tune(2 * fold), "consecutive")
  expect_error(tune(setNames(named, rep("x", 60))), "exactly once")
})

test_that("formula propensity scores agree with a one-row-per-subject logistic fit", {
  d <- simulate_alrd_data(120, scenario = 3, seed = 41)
  base <- d[!duplicated(d$id), ]
  ref <- glm(I(treatment == 1) ~ poly(z1, 2) + z2 * z12, binomial(), data = base)
  fit <- fit_lrd(d, id, time, treatment, outcome, ~ z1 + z2,
                 ps_covariates = ~ poly(z1, 2) + z2 * z12, ps_trim = c(0.1, 0.9))
  expect_equal(fit$ps_model$raw_scores, unname(fitted(ref)))
  expect_equal(fit$propensity_scores, pmin(0.9, pmax(0.1, fitted(ref)[d$id])))
  fixed <- fit_lrd(d, id, time, treatment, outcome, ps = 0.02, ps_trim = c(0.1, 0.9))
  expect_equal(unique(fixed$propensity_scores), 0.02)
})

test_that("AR(1) estimation considers competing minima for unequal lags", {
  a <- merge(data.frame(lag = c(1, 1, rep(7, 20)), p = rep(c(1, -1, 1, -1), c(1, 1, 14, 6))),
             expand.grid(arm = c(-1, 1), s = c(-1, 1)))
  d <- data.frame(id = rep(seq_len(nrow(a)), each = 2), t = c(rbind(0, a$lag)),
                  y = c(rbind(a$s, a$s * a$p)), arm = rep(a$arm, each = 2))
  fit <- fit_lrd(d, id, t, arm, y, ps = 0.5, covariance = "ar1")
  objective <- function(rho) sum((a$p - rho^a$lag)^2)
  expect_lt(objective(fit$rho), 81.4)
  expect_equal(fit$rho, optimize(objective, c(0.8, 0.95))$minimum, tolerance = 1e-4)
})

test_that("at lambda max a rounding error cannot select a term for refitting", {
  skip_if_not_installed("glmnet")
  d <- simulate_alrd_data(50, seed = 1)
  d$outcome <- rnorm(nrow(d))
  fit <- fit_lrd(d, id, time, treatment, outcome, ~ time + z1 + z2, ps = 0.5,
                 penalty = "lasso", seed = 1, lambda_rule = "1se")
  expect_equal(fit$cv_model$selected, 1L)
  expect_identical(fit$selected_terms, "ite_(Intercept)")
  expect_true(all(coef(fit)[-1] == 0))
})
