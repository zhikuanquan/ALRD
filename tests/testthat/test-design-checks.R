test_that("before-fitting checks use subject counts and original treatment labels", {
  d <- simulate_alrd_data(50, times = c(0, 2, 3), seed = 19)
  d$treatment <- factor(ifelse(d$treatment < 0, "usual", "active"),
                        levels = c("usual", "active"))
  z <- check_alrd_data(d, id, time, treatment, outcome, ~ time * z1,
                       ps_covariates = ~ z1 + z2)
  expect_s3_class(z, "alrd_data_check")
  expect_equal(z$subjects, 50)
  expect_equal(z$visits, 150)
  expect_equal(z$pairs, 150)
  expect_equal(z$arms$label, c("usual", "active"))
  expect_equal(z$arms$subjects, as.numeric(table(d$treatment)) / 3)
  expect_equal(z$arms$visits, as.numeric(table(d$treatment)))
  expect_equal(z$designs$rank, c(4, 4, 4, 3))
  expect_equal(z$designs$rows[4], 50)
  expect_true(z$common_schedule)
  expect_length(z$messages, 0)
  expect_output(print(z), "Common schedule: yes")
  d$time[1] <- 4
  # Visit counts still agree, but subject 1 now has a different schedule.
  z <- check_alrd_data(d, id, time, treatment, outcome, ps = 0.5)
  expect_false(z$common_schedule)
  expect_length(z$messages, 1)
  expect_equal(z$time_range, c(0, 4))
  d <- d[-c(1, 2), ]
  z <- check_alrd_data(d, "id", "time", "treatment", "outcome",
                       ~ time * (z1 + z2), ps = 0.5)
  expect_equal(z$singletons, 1L)
  expect_equal(z$visits_per_subject[["1"]], 1)
  expect_equal(z$pairs, 147)
  expect_equal(nrow(z$designs), 3)
})

test_that("design checks distinguish data errors from advisory messages", {
  d <- simulate_alrd_data(n = 35, scenario = 3, seed = 3)
  d$copy <- d$z1
  d$unused <- NA_real_
  nm <- "id"
  z <- check_alrd_data(d, nm, time, treatment, outcome, ~ time + z1 + copy)
  expect_identical(z$ps_covariates, c("z1", "copy"))
  expect_true(all(z$designs$rank < z$designs$columns))
  expect_true(any(grepl("Rank-deficient", z$messages)))
  one <- d[!duplicated(d$id), ]
  z <- check_alrd_data(one, id, time, treatment, outcome, ps = 0.99)
  expect_true(any(grepl("No repeated", z$messages)))
  expect_true(any(grepl("0.05", z$messages)))
  expect_error(check_alrd_data(rbind(d, d[1, ]), id, time, treatment, outcome), "distinct")
  expect_error(check_alrd_data(d, id, time, treatment, outcome,
                               ps_covariates = ~time), "baseline")
  d$nested <- rep(list(1, 2), length.out = nrow(d))
  expect_error(check_alrd_data(d, id, time, treatment, outcome, ~ nested), "list columns")
  d$treatment <- I(matrix(d$treatment, ncol = 1))
  expect_error(check_alrd_data(d, id, time, treatment, outcome))
  expect_error(fit_lrd(d, id, time, treatment, outcome, NULL, ps = 0.5))
})

test_that("fixed intercept and slope blocks match an independent GLS solution", {
  d <- simulate_alrd_data(63, times = c(0, 0.25, 1.5), scenario = 3, seed = 11)
  d <- d[!(d$id %% 3 == 0 & d$time != 0.25), ]
  d <- d[sample.int(nrow(d)), ]
  G <- matrix(c(1, -0.1, -0.1, 0.15), 2)
  V <- random_slope_covariance(G, sigma2 = 0.4, origin = 1)
  wt <- 0.8 + d$id / 70
  fit <- fit_alrd(d, id, time, treatment, outcome, ~ time * z1,
                  ps = d$propensity, weights = wt, covariance = V)
  expect_identical(fit$covariance, "custom")
  blocks <- covariance_blocks(fit)
  expect_equal(working_covariance(d, id, time, V), blocks)
  sums <- lapply(split(seq_len(nrow(d)), d$id), function(r) {
    r <- r[order(d$time[r])]
    trt <- d$treatment[r[1]]
    Z <- cbind(1, d$time[r] - 1)
    v <- Z %*% G %*% t(Z) + diag(0.4, length(r))
    stopifnot(isTRUE(all.equal(v, blocks[[as.character(d$id[r[1]])]])))
    p <- d$propensity[r[1]]
    p <- if (trt > 0) p else 1 - p
    X <- model.matrix(~ time * z1, d[r, ]) * trt / 2
    y <- d$outcome[r] - fit$main_effect[r]
    e <- y - X %*% coef(fit)
    M <- cbind(X, y)
    w <- wt[r[1]] / p
    list(H = w * crossprod(M, solve(v, M)), loss = drop(w * crossprod(e, solve(v, e))))
  })
  H <- Reduce("+", lapply(sums, "[[", "H"))
  expect_equal(unname(coef(fit)), unname(solve(H[1:4, 1:4], H[1:4, 5])), tolerance = 1e-10)
  loss <- vapply(sums, "[[", numeric(1), "loss")
  expect_equal(fit$subject_loss, loss[names(fit$subject_loss)], tolerance = 1e-10)
  expect_equal(fit$empirical_loss, mean(loss), tolerance = 1e-10)
  expect_equal(V(1), matrix(1.4))
  expect_equal(random_slope_covariance(diag(c(1, 0)), 0.5)(1:2), diag(0.5, 2) + 1)
  expect_equal(random_slope_covariance(matrix(0, 2, 2), 1)(1:2), diag(2))
  expect_error(random_slope_covariance(diag(c(1e-16, -1e-16)), 1), "semidefinite")
  expect_error(random_slope_covariance(matrix(c(1, 0, 0.2, 1), 2), 1), "symmetric")
  expect_error(random_slope_covariance(diag(2), 0), "variance")
  expect_error(random_slope_covariance(diag(2), 1, Inf), "origin")
  expect_error(V(c(NA, 1)), "finite")
  expect_error(working_covariance(data.frame(id = c(1, 1), t = 1:2), id, t,
                                  matrix(c(2, 0, 0.2, 2), 2) * 1e-20), "symmetric")
})

test_that("simulation arguments, penalties and nonestimable rows are checked", {
  for (x in list(NA_real_, -1, c(2, 3), 1.01, 0, Inf, "3", matrix(2))) {
    expect_error(simulate_alrd_data(n = x), "positive integer")
    expect_error(simulate_alrd_data(scenario = x), "scenario")
  }
  for (t in list(1:2 * Inf, c(1, 1), NULL, numeric(), matrix(1))) {
    expect_error(simulate_alrd_data(times = t), "times")
  }
  expect_error(simulate_alrd_data(correlated = 1), "correlated")
  expect_error(simulate_alrd_data(seed = 1.2), "seed")
  d <- simulate_alrd_data(60, scenario = 3, seed = 7)
  expect_error(fit_lrd(d, id, time, treatment, outcome, ~ z1, ps = 0.5, lambda = 1),
               "penalty")
  expect_error(fit_alrd(d, id, time, treatment, outcome, ~ z1, ps = 0.5, refit = TRUE),
               "refit")
  d$dup <- d$z1
  bad <- data.frame(z1 = 1, dup = 3)
  good <- data.frame(z1 = 1, dup = 1)
  a <- fit_lrd(d, id, time, treatment, outcome, ~ z1 + dup, ps = 0.5)
  b <- fit_lrd(d, id, time, treatment, outcome, ~ dup + z1, ps = 0.5)
  expect_equal(predict(a, good), predict(b, good))
  expect_error(predict(a, bad), "not estimable")
  expect_error(predict(b, bad), "not estimable")
  d$dup[d$treatment == 1] <- 0
  expect_error(fit_alrd(d, id, time, treatment, outcome, ~ z1, ps = 0.5,
                        main_covariates = ~ z1 + dup), "not estimable")
})
