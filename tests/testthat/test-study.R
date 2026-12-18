test_that("alrd_study distinguishes baseline variables from visit outcomes", {
  d <- alrd_study
  expect_identical(dim(d), c(1200L, 10L))
  expect_named(d, c("id", "month", "treatment", "age", "baseline", "prior",
                    "score", "truth_ps", "truth_main", "truth_ite"))
  expect_identical(d$id, rep(seq_len(300L), each = 4L))
  expect_identical(d$month, rep(c(3L, 6L, 9L, 12L), 300L))
  expect_true(all(is.finite(as.matrix(d))))
  constant <- c("treatment", "age", "baseline", "prior", "truth_ps")
  first <- match(d$id, d$id)
  for (v in constant) expect_identical(d[[v]], d[[v]][first])
  expect_setequal(d$treatment, c(-1L, 1L))
  expect_setequal(d$prior, c(0L, 1L))
  expect_true(all(d$age %in% 30:70 & d$baseline %in% 30:70))
})

test_that("the stored simulation quantities match the documented mechanism", {
  d <- alrd_study
  a <- (d$age - 50) / 10
  b <- (d$baseline - 50) / 10
  u <- (d$month - 3) / 9
  expect_equal(qlogis(d$truth_ps), -0.2 + 0.35 * a - 0.55 * b + 0.7 * d$prior)
  expect_equal(d$truth_main, 55 + 6 * u + 7 * b - 2 * a + 2 * d$prior)
  expect_equal(d$truth_ite, 2 + 3 * u - (4 + 2 * u) * b)
  expect_true(any(d$truth_ite < 0) && any(d$truth_ite > 0))
})

test_that("the example works without simulation truth and either PS workflow agrees", {
  d <- transform(alrd_study[, 1:7], a = (age - 50) / 10,
                 b = (baseline - 50) / 10, u = (month - 3) / 9)
  people <- d[!duplicated(d$id), ]
  people <- people[rev(seq_len(nrow(people))), ]
  ps <- estimate_ps(data = people, treatment = treatment,
                    covariates = ~ age + baseline + prior)
  prob <- ps$scores[match(d$id, people$id)]
  fit <- function(...) {
    fit_alrd(data = d, id = id, time = month, treatment = treatment,
             outcome = score, covariates = ~ u * b,
             main_covariates = ~ u * (a + b + prior),
             covariance = "exchangeable", ...)
  }
  manual <- fit(ps = prob)
  automatic <- fit(ps_covariates = ~ age + baseline + prior)
  expect_equal(automatic$propensity_scores, prob, tolerance = 1e-9)
  expect_equal(coef(automatic), coef(manual), tolerance = 1e-9)
  expect_true(automatic$rho_estimation$converged)
  profiles <- data.frame(u = c(0, 1, 0, 1), b = c(-1, -1, 1.5, 1.5))
  expect_equal(sign(predict_ite(automatic, profiles)), c(1, 1, -1, -1))
})

test_that("the tutorial recovers the arm averages, working covariance and weighted fit", {
  d <- transform(alrd_study[, 1:7], a = (age - 50) / 10, b = (baseline - 50) / 10,
                 u = (month - 3) / 9)
  fit <- fit_alrd(data = d, id = id, time = month, treatment = treatment,
                  outcome = score, covariates = ~ u * b,
                  main_covariates = ~ u * (a + b + prior),
                  ps_covariates = ~ age + baseline + prior, covariance = "exchangeable")
  # Independent calculations use only the observed columns of the example.
  base <- d[!duplicated(d$id), ]
  ps <- glm(I(treatment == 1) ~ age + baseline + prior, base, family = binomial())
  p <- unname(fitted(ps))[match(d$id, base$id)]
  received <- ifelse(d$treatment == 1, p, 1 - p)
  predict_arm <- function(arm) {
    mod <- lm(score ~ u * (a + b + prior), data = d[d$treatment == arm, ])
    unname(predict(mod, newdata = d))
  }
  m1 <- predict_arm(1)
  m0 <- predict_arm(-1)
  m <- (m1 + m0) / 2
  er <- d$score - ifelse(d$treatment == 1, m1, m0)
  variance <- mean(er^2)
  pair_products <- crossprod(matrix(er, ncol = 4, byrow = TRUE)) / nrow(base)
  rho <- mean(pair_products[lower.tri(pair_products)]) / variance
  expect_equal(fit$propensity_scores, p, tolerance = 1e-10)
  expect_equal(fit$main_effect, m, tolerance = 1e-10)
  expect_equal(fit$sigma2, variance, tolerance = 1e-10)
  expect_equal(fit$rho, rho, tolerance = 1e-10)
  Vinv <- solve(variance * ((1 - rho) * diag(4) + rho))
  z <- model.matrix(~ u * b, d) * d$treatment / 2
  blocks <- split(seq_len(nrow(d)), d$id)
  products <- lapply(blocks, function(i) {
    lhs <- z[i, ]
    crossprod(lhs, Vinv %*% cbind(lhs, d$score[i] - m[i])) / received[i[1]]
  })
  system <- Reduce('+', products)
  beta <- solve(system[, 1:4], system[, 5])
  expect_equal(unname(coef(fit)), unname(beta), tolerance = 1e-10)
  e <- d$score - m - drop(z %*% beta)
  loss <- vapply(blocks, function(i) {
    drop(crossprod(e[i], Vinv %*% e[i])) / received[i[1]]
  }, numeric(1))
  expect_equal(fit$empirical_loss, mean(loss), tolerance = 1e-10)
})
