test_that("balance is per subject and uses the probability of the arm received", {
  base <- data.frame(id = letters[1:4], age = c(0, 2, 2, 6),
                     group = factor(c("usual", "usual", "active", "active"),
                                    levels = c("usual", "active")))
  d <- base[c(3, 1, 4, 1, 3, 2, 1, 3), ]
  d$visit <- seq_len(nrow(d))
  d$outcome <- d$age + sqrt(d$visit)
  fit <- fit_alrd(data = d, id = id, time = visit, treatment = group, outcome = outcome,
                  covariates = ~ age, ps = c(a = .25, b = .75, c = .8, d = .2),
                  weights = c(a = 1, b = 3, c = 4, d = 2))
  x <- balance_alrd(object = fit, covariates = ~ age)
  expect_identical(x, balance_alrd(fit, "age", base))
  expect_equal(x$control_before, 1.5)
  expect_equal(x$treated_before, 10 / 3)
  expect_equal(x$control_after, 1.8)
  expect_equal(x$treated_after, 14 / 3)
  sd0 <- sqrt((0.75 + 32 / 9) / 2)
  expect_equal(x$smd_before, (10 / 3 - 1.5) / sd0)
  expect_equal(x$smd_after, (14 / 3 - 1.8) / sd0)
})

test_that("binary indicators and categorical levels are checked on the fitted IDs", {
  dat <- data.frame(id = 1:8, a = rep(0:1, each = 4), visit = 1, y = seq(10, 80, 10))
  fit <- fit_alrd(dat, id, visit, a, y, covariates = NULL, ps = 0.5)
  baseline <- data.frame(id = 9:1, site = factor(c("extra", "a", "b", "b", "a",
                                                 "a", "c", "b", "b")))
  baseline$binary <- baseline$site == "a"
  baseline$fixed <- 9
  baseline$separated <- as.integer(baseline$id > 4)
  x <- balance_alrd(fit, ~ site + binary + fixed + separated, data = baseline)
  expect_identical(x$covariate, c("site=a", "site=b", "site=c", "binary", "fixed", "separated"))
  expect_equal(x$control_before, c(.25, .5, .25, .25, 9, 0))
  expect_equal(x$treated_before, c(.5, .5, 0, .5, 9, 1))
  expect_equal(x$smd_before[1], x$smd_before[4])
  expect_equal(x$smd_before, x$smd_after)
  expect_true(all(is.na(x$smd_after[5:6])))
  baseline$site <- as.character(baseline$site)
  expect_equal(balance_alrd(fit, "site", baseline), x[1:3, ])
  baseline$huge <- 1e299 * baseline$id
  baseline$tiny <- 1e-299 * baseline$id
  baseline$offset <- 1e15 + baseline$id
  y <- balance_alrd(fit, ~ huge + tiny + offset, baseline)
  expect_true(all(is.finite(y$smd_after)))
  expect_equal(y$smd_after, rep(4 / sqrt(1.25), 3))
})

test_that("balance checks protect subject alignment and baseline inputs", {
  d <- data.frame(id = rep(1:8, each = 2), a = rep(0:1, each = 8),
                  t = 1:2, y = 1:16, age = rep(1:8, each = 2))
  fit <- fit_alrd(d, id, t, a, y, covariates = ~ age + t, ps = .5)
  expect_error(balance_alrd(list(), "age"), "fit_alrd")
  expect_error(balance_alrd(fit), "column names")
  for (bad in list(c("age", ""), ~ ., ~ 1, ~ age * t, ~ I(age^2), y ~ age)) {
    expect_error(balance_alrd(fit, bad), "column names")
  }
  for (bad in c("id", "a", "y", "t")) {
    expect_error(balance_alrd(fit, bad), "Exclude")
  }
  expect_error(balance_alrd(fit, "new"), "Supply")
  expect_error(balance_alrd(fit, "age", subset(d, id != 1)), "every fitted")
  expect_error(balance_alrd(fit, "age", transform(d, age = age + 1)), "disagree")
  expect_error(balance_alrd(fit, "new", transform(d, new = t)), "baseline value")
  expect_error(balance_alrd(fit, "new", transform(d, new = NA)), "nonmissing")
  expect_error(balance_alrd(fit, "new", transform(d, new = Inf)), "finite")
  d$new <- as.list(d$age)
  expect_error(balance_alrd(fit, "new", d), "ordinary")
})
