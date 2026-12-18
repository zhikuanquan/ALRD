test_that("formula bases learn transformations exclusively on training rows", {
  d <- data.frame(x = c(1:12, 20, 35), t = seq_len(14))
  train <- d$x <= 12
  spec <- .basis_spec(~ scale(x) + stats::poly(x, 2) + splines::ns(x, df = 3),
                      d, "covariates")
  recipe <- .train_basis(spec, d, train)
  expected <- cbind(1, (d$x - mean(1:12)) / sd(1:12),
                    predict(stats::poly(1:12, 2), d$x),
                    predict(splines::ns(1:12, df = 3), d$x))
  expect_equal(as.numeric(recipe$matrix), as.numeric(expected), tolerance = 1e-10)
  single <- .predict_basis(recipe, d[14, , drop = FALSE])
  expect_equal(as.numeric(single), as.numeric(expected[14, ]), tolerance = 1e-10)
})

test_that("unsupported formula specifications fail before transformation", {
  d <- data.frame(x = 1:8, y = 8:1)
  check <- function(x) .basis_spec(x, d, "covariates")
  expect_error(check(y ~ x), "one-sided")
  expect_error(check(~ .), "explicit")
  expect_error(check(~ x - 1), "intercept")
  expect_error(check(~ x + offset(y)), "offset")
  expect_error(check(~ I(x - mean(x))), "Unsupported")
  expect_error(check(~ I(scale(x)^2)), "Unsupported")
  expect_error(check(~ stats::poly(x, y, degree = 2)), "fixed")
  expect_error(check(~ poly(x, 2, simple = TRUE)), "training coefficients")
  expect_error(check(~ I(x + c(1, 2))), "fixed basis arguments")
  expect_error(check(~ factor(x, labels = c("L", "H"))), "levels")
  expect_error(check(~ absent), "absent")
})

test_that("formula interactions agree with explicit bases in both fitters", {
  d <- simulate_alrd_data(50, seed = 9)
  d$z2sq <- d$z2^2
  for (f in list(fit_alrd, fit_lrd)) {
    fit <- f(d, id, time, treatment, outcome, ~ time * z1 + I(z2^2), ps = 0.5)
    old <- f(d, id, time, treatment, outcome, c("time", "z1", "time_z1", "z2sq"), ps = 0.5)
    expect_equal(predict(fit), predict_ite(old), tolerance = 1e-9)
    old$basis_recipe <- NULL
    expect_equal(predict_ite(old), predict(fit), tolerance = 1e-9)
    grid <- data.frame(id = c("B", "A", "B"), time = 1:3, z1 = 0.8, z2 = -0.2)
    ite <- predict_ite(fit, grid)
    expect_equal(predict(fit, grid, type = "average"), c(B = mean(ite[c(1, 3)]), A = ite[2]))
    expect_equal(predict_ite(fit, grid[2, ], type = "average"), c(A = ite[2]))
    expect_error(predict(fit, grid[-1], type = "average"), "identifier")
    expect_error(predict(fit, grid[-2]), "missing covariates")
    expect_error(predict(fit, transform(grid, z1 = NA_real_)), "missing")
    expect_error(predict(fit, transform(grid, z2 = Inf)), "finite")
  }
})

test_that("prediction preserves factor levels, contrasts and one-row designs", {
  d <- simulate_alrd_data(60, seed = 15)
  d$site <- factor(c("south", "east", "west")[1 + d$id %% 3])
  contrasts(d$site) <- contr.sum(3)
  d$group <- ifelse(d$z1 > 0, "large", "small")
  fit <- fit_alrd(d, id, time, treatment, outcome, ~ site * time + group, ps = 0.5)
  expected <- as.numeric(model.matrix(~ site * time + group, d) %*% fit$coefficients)
  nd <- d[c("site", "time", "group")]
  nd$site <- factor(nd$site, levels = rev(levels(nd$site)))
  expect_equal(predict(fit, nd), expected)
  reloaded <- unserialize(serialize(fit, NULL))
  expect_equal(predict(reloaded, droplevels(nd[3, ])), expected[3])
  expect_error(predict(fit, transform(nd, site = "north")), "new levels")
  expect_error(predict(fit, transform(nd, group = "unknown")), "new levels")
  expect_error(predict(fit, transform(nd, time = as.character(time))), "type")
})

test_that("intercept-only and nonsyntactic column names remain usable", {
  d <- simulate_alrd_data(45, seed = 8)
  d[["mass (kg)"]] <- d$z1
  fit <- fit_lrd(d, id, time, treatment, outcome, "mass (kg)", ps = 0.5)
  expect_equal(predict(fit), predict(fit_lrd(d, id, time, treatment, outcome, "z1", ps = 0.5)))
  constant <- fit_lrd(d, id, time, treatment, outcome, ~ 1, ps = 0.5)
  expect_equal(predict(constant, data.frame(id = 1:3)), rep(unname(constant$coefficients), 3))
})
