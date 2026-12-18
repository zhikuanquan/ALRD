validation_panel <- function() {
  d <- data.frame(id = rep(1:20, each = 3L), visit = c(0, 1, 3))
  d$arm <- ifelse(d$id %% 2L == 0, 1, -1)
  d$x <- sin(d$id)
  d$score <- 0.1 * d$id + cos(d$id + d$visit) + 0.2 * d$arm
  d
}

test_that("fit and prediction identify incomplete and nonfinite analysis columns", {
  d <- validation_panel()
  fit <- function(data) fit_alrd(data, id, visit, arm, score, ~ visit + x, ps = 0.5)
  expect_error(fit(transform(d, visit = as.character(visit))), "finite numeric.*visit")
  expect_error(fit(transform(d, visit = replace(visit, 2, Inf))), "visit.*row 2")
  expect_error(fit(transform(d, score = factor(score))), "finite numeric.*score")
  expect_error(fit(transform(d, score = replace(score, 7, NA))), "score.*row 7")
  expect_error(fit(transform(d, arm = replace(arm, 4, NA))), "arm.*row 4")
  expect_error(fit(transform(d, x = replace(x, 6, NaN))), "x.*row 6")
  expect_error(fit(transform(d, x = replace(x, 8, -Inf))), "x.*row 8")
  model <- fit(transform(d, unused = NA_real_))
  expect_equal(coef(model), coef(fit(d)))
  expect_error(predict_ite(model, transform(d, x = replace(x, 2, NA))), "x.*row 2")
  subjects <- d[!duplicated(d$id), ]
  subjects$x[3] <- Inf
  expect_error(estimate_ps(subjects, arm, ~ x), "x.*row 3")
})

test_that("IDs, treatment and propensity inputs represent baseline assignment", {
  d <- validation_panel()
  fit <- function(data, ...) fit_alrd(data, id, visit, arm, score, ~ visit + x, ...)
  expect_error(fit(transform(d, id = addNA(factor(replace(id, 2, NA))))), "subject IDs")
  expect_error(fit(transform(d, arm = addNA(factor(replace(arm, 2, NA))))), "missing")
  expect_error(fit(transform(d, arm = ifelse(arm == 1, "yes", " "))), "blank")
  expect_error(fit(transform(d, arm = replace(arm, 2, 1))), "constant.*rows 1 and 2")
  expect_error(fit(transform(d, arm = 1)), "both treatment arms")
  expect_error(fit(d, ps_covariates = ~ visit + x), "baseline.*visit time")
  expect_error(fit(transform(d, change = x + visit), ps_covariates = ~ change + x),
               "constant within.*change")
  expect_error(fit(d, ps = 0.3 + d$visit / 10), "constant within")
  expect_error(fit(d, ps = 1), "strictly between 0 and 1")
})

test_that("all covariance structures require an unambiguous visit schedule", {
  d <- validation_panel()
  d$visit[3] <- d$visit[1]
  for (v in list("independence", "exchangeable", "ar1", diag(3))) {
    expect_error(working_covariance(d, id, visit, covariance = v), "distinct.*row 3")
    expect_error(fit_alrd(d, id, visit, arm, score, "x", ps = 0.5, covariance = v),
                 "distinct.*row 3")
  }
  expect_error(working_covariance(d, id, id), "distinct id and time")
  expect_error(working_covariance(d[0, ], id, visit), "nonempty")
})

test_that("rho status records a single estimation step or a fixed value", {
  d <- validation_panel()
  fit <- function(...) fit_alrd(d, id, visit, arm, score, ~ visit + x, ps = 0.5,
                                covariance = "exchangeable", ...)
  estimated <- fit(rho_max_iter = 1)
  expect_true(estimated$rho_estimation$converged)
  expect_true(estimated$rho_estimation$estimated)
  expect_false(estimated$rho_estimation$fallback)
  expect_null(estimated$rho_estimation$reason)
  expect_identical(estimated$rho_estimation$iterations, 1L)
  expect_identical(fit(rho_max_iter = 99)$rho, estimated$rho)
  fixed <- fit(rho = 0.5)
  expect_false(fixed$rho_estimation$estimated)
  expect_true(fixed$rho_estimation$converged)
  expect_identical(fixed$rho_estimation$iterations, 0L)
  for (x in list(0, 1.25, Inf, NA, c(1, 2), matrix(1), 2^31)) {
    expect_error(fit(rho_max_iter = x), "positive integer")
  }
  expect_error(fit(rho = matrix(0.1)), "rho")
  expect_error(fit(rho_tol = matrix(0.1)), "rho_tol")
  expect_error(fit(estimate_rho = matrix(TRUE)), "estimate_rho")
})

test_that("no repeated visits warn once and retain an explicit fallback correlation", {
  d <- validation_panel()
  d <- d[!duplicated(d$id), ]
  expect_warning(
    fit <- fit_alrd(d, id, visit, arm, score, "x", ps = 0.5, covariance = "ar1",
                    estimate_rho = TRUE, rho = 0.24),
    "no repeated visits.*fallback rho = 0.24"
  )
  expect_identical(fit$rho, 0.24)
  expect_equal(fit$sigma2, mean(fit$main_model$residuals^2))
  expect_identical(fit$rho_estimation$reason, "no repeated visits")
  expect_true(fit$rho_estimation$fallback)
  expect_false(fit$rho_estimation$estimated)
  expect_false(fit$rho_estimation$converged)
})

test_that("correlation warnings distinguish training splits from the final fit", {
  d <- validation_panel()
  fit <- function(data) fit_alrd(data, id, visit, arm, score, ~ visit + x, ps = 0.5,
                                covariance = "exchangeable", penalty = "ridge",
                                lambda = c(0.01, 0.1), foldid = 1L + (data$id > 10))
  expect_warning(
    flat <- fit(transform(d, score = 0)),
    "final fit.*negligible residual variation.*2 tuning splits.*fallback rho = 0.3"
  )
  expect_identical(flat$sigma2, 1)
  expect_false(flat$rho_estimation$converged)
  expect_identical(flat$cv_model$rho_fallback, c(TRUE, TRUE))
  expect_warning(
    partial <- fit(transform(d, score = ifelse(id <= 10, 0, score))),
    "in 1 tuning split.*fallback rho = 0.3"
  )
  expect_true(partial$rho_estimation$converged)
  expect_identical(partial$cv_model$rho_fallback, c(FALSE, TRUE))
})

test_that("unconverged assignment models cannot silently supply fitted scores", {
  people <- data.frame(x = seq_len(100L), arm = rep(0:1, each = 50L))
  # Complete separation. Compare with the convergence flag of the installed R.
  check <- suppressWarnings(glm(arm ~ x, data = people, family = binomial()))
  if (!isTRUE(check$converged)) {
    expect_error(suppressWarnings(estimate_ps(people, arm, ~ x)),
                 "did not converge.*separation.*ridge_ps")
  }
  ridge <- estimate_ps(people, arm, ~ x, ps_method = ridge_ps())
  expect_true(all(is.finite(ridge$scores) & ridge$scores > 0 & ridge$scores < 1))
})
