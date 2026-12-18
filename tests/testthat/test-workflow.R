workflow_data <- function() {
  d <- expand.grid(visit = 1:3, person = 1:12)
  d$z <- (d$person - 6) / 2
  d$active <- d$person %% 2L == 1L
  d$arm <- factor(ifelse(d$active, "active", "usual"), levels = c("usual", "active"))
  d$stratum <- factor(ifelse(d$person %% 3L == 0L, "B", "A"))
  d$y <- (d$active - 0.5) * (d$z + d$visit - 2 + 2 * (d$stratum == "B"))
  d
}

test_that("rules keep the raw contrast and return signed and original assignments", {
  d <- workflow_data()
  grid <- expand.grid(person = c("z", "b", "a"), visit = c(3, 1, 2))
  grid$z <- rep(c(1, -2, -2), 3)
  grid$stratum <- rep(c("A", "A", "B"), 3)
  for (estimator in list(fit_alrd, fit_lrd)) {
    fit <- estimator(d, person, visit, arm, y, ~ z + visit + stratum, ps = 0.5)
    high <- recommend_treatment(fit, grid, tolerance = 1e-8)
    low <- recommend_treatment(fit, grid, "lower", tolerance = 1e-8)
    expect_identical(high$id, unique(grid$person))
    expect_equal(high$visits, rep(3, 3))
    expect_equal(high$average_ite, c(1, -2, 0))
    expect_equal(low$average_ite, unname(predict(fit, grid, type = "average")))
    expect_equal(high$benefit, -low$benefit)
    expect_identical(high$recommendation, c("treated", "control", "tie"))
    expect_identical(low$recommended_signed, c(-1L, 1L, NA_integer_))
    expect_identical(low$recommended_arm, factor(c("usual", "active", NA),
                                                 levels = levels(d$arm)))
    unrelated <- transform(grid, arm = NA, y = Inf)
    expect_identical(recommend_treatment(fit, unrelated, tolerance = 1e-8), high)
    fit$treatment_levels <- NULL
    expect_identical(recommend_treatment(fit, grid, tolerance = 1e-8), high)
    expect_error(recommend_treatment(fit, transform(grid, stratum = "C")), "new levels")
  }
})

test_that("a prespecified improvement threshold has inclusive tie boundaries", {
  d <- workflow_data()
  d$binary <- as.integer(d$active)
  d$signed <- 2 * d$binary - 1
  d$label <- ifelse(d$active, "B", "A")
  grid <- data.frame(person = 11:15, visit = 1, z = c(0.25, 0.5, 1, 1.5, 1.75))
  for (coding in c("active", "binary", "signed", "label")) {
    fit <- fit_lrd(d, person, visit, coding, y, ~ z, ps = 0.5)
    # An exact contrast avoids numerical uncertainty at the two boundaries.
    fit$coefficients[] <- c(0, 1)
    r <- recommend_treatment(fit, grid, threshold = 1, tolerance = 0.5)
    expect_identical(r$recommendation, c("control", "tie", "tie", "tie", "treated"))
    expect_identical(r$recommended_arm, d[[coding]][c(4L, NA, NA, NA, 1L)])
    exact <- recommend_treatment(fit, grid, threshold = 1)
    expect_identical(exact$recommendation, c("control", "control", "tie", "treated", "treated"))
    groups <- summarize_subgroups(fit, grid, threshold = 1, tolerance = 0.5)
    expect_equal(groups$n, c(1, 3, 1))
    expect_equal(groups$mean_ite, c(0.25, 1, 1.75))
  }
})

test_that("unequal schedules require an explicit choice and summaries count profiles", {
  d <- workflow_data()
  fit <- fit_lrd(d, person, visit, arm, y, ~ z + visit + stratum, ps = 0.5)
  grid <- data.frame(person = c(6, 3, 6, 3), visit = c(1, 1, 2, 3),
                     z = c(-2, -1, -2, -1), stratum = "A")
  expect_error(recommend_treatment(fit, grid), "common prediction grid")
  expect_error(summarize_subgroups(fit, grid), "common prediction grid")
  grid <- grid[-4, ]
  r <- recommend_treatment(fit, grid, "lower", require_common = FALSE)
  expect_equal(r$visits, c(2, 1))
  expect_equal(r$benefit, c(2.5, 2))
  s <- summarize_subgroups(fit, grid, "lower", require_common = FALSE)
  expect_equal(s$recommendation, c("control", "tie", "treated"))
  expect_equal(s$n, c(0, 0, 2))
  expect_equal(s$proportion, c(0, 0, 1))
  expect_equal(s$mean_ite, c(NA, NA, -2.25))
  expect_equal(s$mean_benefit, c(NA, NA, 2.25))
  expect_equal(s$median_ite, s$mean_ite)
  expect_equal(s$min_ite, c(NA, NA, -2.5))
  expect_equal(s$max_ite, c(NA, NA, -2))
  expect_equal(sum(summarize_subgroups(fit)$n), nobs(fit))
})

test_that("grid and rule checks fail early on ambiguous inputs", {
  d <- workflow_data()
  fit <- fit_lrd(d, person, visit, arm, y, ~ z, ps = 0.5)
  expect_error(recommend_treatment(list()), "Supply a fit")
  expect_error(recommend_treatment(fit, d[0, ]), "nonempty")
  expect_error(recommend_treatment(fit, d["z"]), "person.*visit")
  expect_error(recommend_treatment(fit, transform(d, visit = NA_real_)), "finite numeric")
  expect_error(recommend_treatment(fit, transform(d, person = "")), "subject IDs")
  expect_error(recommend_treatment(fit, d[c(1, 1), ], require_common = FALSE), "distinct")
  expect_error(recommend_treatment(fit, direction = "bad"), "higher")
  expect_error(recommend_treatment(fit, threshold = -1), "nonnegative")
  expect_error(recommend_treatment(fit, tolerance = NA_real_), "nonnegative")
  expect_error(recommend_treatment(fit, threshold = c(1, 2)), "nonnegative")
  expect_error(recommend_treatment(fit, require_common = 1), "TRUE or FALSE")
})

test_that("contrast plots use supplied rows and descriptive visit quantiles", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  d <- workflow_data()
  d <- d[order(-d$visit, d$person), ]
  fit <- fit_alrd(d, person, visit, arm, y, ~ z + visit + stratum, ps = 0.5)
  grid <- d[c(1, 2, 13, 26, 25), ]
  expect_invisible(profiles <- plot_ite(fit, grid, legend = NULL, main = "Profiles"))
  expect_equal(profiles$id, grid$person)
  expect_equal(profiles$time, grid$visit)
  expect_equal(profiles$ite, predict_ite(fit, grid))
  expect_error(plot_ite(fit, grid, type = "summary"), "common prediction grid")
  expect_error(plot_ite(fit, type = "profiles"), "up to eight")
  expect_invisible(s <- plot_ite(fit))
  expect_equal(s$time, 1:3)
  p <- predict_ite(fit)
  for (i in 1:3) {
    expected <- stats::quantile(p[d$visit == i], c(0.25, 0.5, 0.75), names = FALSE)
    expect_equal(unname(unlist(s[i, -1])), expected)
  }
  expect_equal(plot_ite(fit, d[d$visit == 1, ]), s[1, ])
  expect_invisible(plot_ite(fit, d[1, ], xlim = c(0, 4), ylim = c(-5, 5)))
})

test_that("overlap uses one score per subject and shows pre-clipping scores on request", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  d <- workflow_data()
  d <- d[-c(1, 5, 6, 12, 23), ]
  d <- d[order(-d$visit, d$person), ]
  first <- !duplicated(d$person)
  known <- fit_lrd(d, person, visit, arm, y, ~ z, ps = 0.5)
  expect_invisible(s <- plot_overlap(known, legend = NULL))
  expect_identical(s$id, d$person[first])
  expect_equal(s$arm, 2 * d$active[first] - 1)
  expect_equal(s$ps, rep(0.5, nobs(known)))
  expect_error(plot_overlap(known, raw = TRUE), "internally estimated")
  expect_error(plot_overlap(known, raw = NA), "TRUE or FALSE")
  score <- function(x, y, newx) (newx[, "z"] + 2.5) / 5.5
  fit <- fit_alrd(d, person, visit, arm, y, ~ z, ps_method = score, ps_trim = c(0.2, 0.8))
  raw <- plot_overlap(fit, raw = TRUE)
  clipped <- plot_overlap(fit, xlab = "Score")
  expect_equal(raw$ps, (d$z[first] + 2.5) / 5.5)
  expect_equal(clipped$ps, pmax(0.2, pmin(0.8, raw$ps)))
  expect_equal(clipped$ps, fit$propensity_scores[first])
})
