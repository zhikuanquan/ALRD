test_that("weight diagnostics count each subject once despite unbalanced visits", {
  d <- simulate_alrd_data(30, times = 1:3, seed = 11)
  d <- d[-c(2, 3, 7, 12, 20), ]
  d <- d[sample.int(nrow(d)), ]
  d$group <- factor(ifelse(d$treatment == 1, "treated", "control"))
  p <- 0.15 + d$id / 50
  a <- 1 + d$id / 10
  first <- !duplicated(d$id)
  w <- (a / ifelse(d$treatment == 1, p, 1 - p))[first]
  arm <- d$treatment[first]
  ess <- function(w) sum(w)^2 / sum(w^2)
  for (f in list(fit_alrd, fit_lrd)) {
    fit <- f(d, id, time, group, outcome, c("time", "z1"), ps = p, weights = a)
    diag <- alrd_diagnostics(fit)
    expect_equal(diag$by_arm$arm, c("overall", "control", "treated"))
    expect_equal(diag$by_arm$ess, c(ess(w), ess(w[arm == -1]), ess(w[arm == 1])))
    expect_equal(diag$by_arm$max_weight[1], max(w))
    expect_equal(diag$by_arm$subjects, c(30, sum(arm == -1), sum(arm == 1)))
    expect_equal(diag$visits_per_subject, c(min = 1, median = 3, max = 3))
    expect_equal(diag$n_subjects, 30)
    expect_equal(diag$n_visits, nrow(d))
    expect_equal(diag$n_clipped, 0L)
    expect_equal(nobs(fit), 30L)
    expect_identical(coef(fit), fit$coefficients)
    expect_equal(fitted(fit), d$treatment * predict_ite(fit) / 2)
    expect_equal(residuals(fit), d$outcome - fit$main_effect - fitted(fit))
    expect_identical(summary(fit)$diagnostics, diag)
    expect_output(print(summary(fit), max_terms = 1), "more terms")
  }
})

test_that("checks distinguish disjoint support, clipping, fallback and aliasing", {
  d <- data.frame(id = rep(1:16, each = 3), t = 1:3, a = rep(0:1, each = 24))
  d$y <- d$t + d$a
  d$duplicate <- d$t
  p <- ifelse(d$a == 1, 0.7, 0.2)
  expect_warning(
    fit <- fit_alrd(d, id, t, a, y, c("t", "duplicate"), ps = p, covariance = "exchangeable"),
    "fallback"
  )
  diag <- alrd_diagnostics(fit)
  expect_true(diag$overlap$disjoint)
  expect_equal(diag$overlap$outside, 16)
  expect_true(diag$covariance$fallback)
  expect_true(all(diag$rank_deficient))
  expect_true(any(grepl("fallback", diag$messages)))
  fit$ps_model <- list(raw_scores = c(0.01, rep(0.2, 7), rep(0.7, 7), 1), trim = c(0.2, 0.7))
  expect_equal(alrd_diagnostics(fit)$n_clipped, 2)
  equal <- fit_lrd(d, id, t, a, y, "t", ps = 0.5)
  expect_false(alrd_diagnostics(equal)$overlap$disjoint)
  expect_equal(alrd_diagnostics(equal)$by_arm$ess, c(16, 8, 8))
  expect_error(alrd_diagnostics(list()), "Supply a fit")
})

test_that("diagnostic plots handle zero lambda and reject nonfinite input", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  d <- simulate_alrd_data(30, seed = 11)
  fit <- fit_lrd(d, id, time, treatment, outcome, "time", ps = 0.5,
                 penalty = "spline", S = diag(c(0, 1)), lambda = c(0, 1), seed = 7)
  expect_invisible(plot(fit, which = "cv", main = "Validation"))
  expect_invisible(plot(fit, which = "overlap"))
  expect_invisible(plot(fit, which = "residuals", pch = 1))
  fit$cv_model$cvm[1] <- Inf
  expect_error(plot(fit, "cv"), "finite")
  fit$cv_model <- NULL
  expect_error(plot(fit, "cv"), "cross-validation")
  fit$residuals[1] <- NA_real_
  expect_error(plot(fit, "residuals"), "finite")
  fit$propensity_scores[1] <- NaN
  expect_error(plot(fit), "probability")
})
