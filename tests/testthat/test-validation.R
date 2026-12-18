validation_data <- function() {
  d <- simulate_alrd_data(48, times = 0:3, seed = 317)
  d <- d[d$time <= d$id %% 4, ]
  d <- d[order(d$time, -d$id), ]
  d$id <- factor(sprintf("study-%03d", d$id))
  d
}

test_that("repeated validation uses subject trajectory errors and paired metrics", {
  d <- validation_data()
  models <- list(augmented = list(), constant = list(covariates = NULL))
  set.seed(123)
  old <- .Random.seed
  run <- function(folds = NULL) {
    compare_alrd(d, id, time, treatment, outcome, ~ time * z1, models,
                 ps = 0.5, truth = true_ite, outer_folds = 3, repeats = 2,
                 foldid = folds, seed = 207)
  }
  res <- run()
  expect_identical(old, .Random.seed)
  expect_identical(run(res$foldid), res)
  expect_s3_class(res, "alrd_validation")
  expect_output(print(res), "PE loss for 48 subjects")
  expect_null(res$propensity_scores)
  expect_equal(dim(res$predictions), c(nrow(d), 2, 2))
  expect_equal(dim(res$subject_loss), c(48, 2, 2))
  expect_equal(dimnames(res$subject_loss)[[1L]], as.character(unique(d$id)))
  expect_equal(res$summary$model, names(models))
  expect_equal(res$summary$delta, res$summary$loss - res$summary$loss[1L])
  expect_false(identical(res$foldid[, 1L], res$foldid[, 2L]))
  target <- tapply(d$true_ite, d$id, mean)
  for (r in 1:2) {
    expect_equal(res$foldid[, r], res$foldid[match(d$id, d$id), r])
    for (m in names(models)) {
      pred <- res$predictions[, m, r]
      err <- tapply((pred - d$true_ite)^2, d$id, sum)
      avg <- tapply(pred, d$id, mean)
      idx <- res$by_repeat$model == m & res$by_repeat$repetition == r
      expect_equal(unname(res$subject_loss[names(err), m, r]), as.numeric(err))
      expect_equal(res$by_repeat$loss[idx], mean(err))
      expect_equal(res$by_repeat$ACC[idx], mean(sign(avg) == sign(target)))
      expect_equal(res$by_repeat$SCC[idx], cor(avg, target, method = "spearman"))
    }
  }
  d$true_ite <- 0
  zero <- run()
  expect_identical(res$predictions, zero$predictions)
  expect_true(all(is.na(zero$summary$SCC)))
  expect_equal(zero$summary$ACC, c(0, 0))
})

test_that("each outer training sample refits the basis, stage one and ITE tuning", {
  d <- validation_data()
  run <- function(dat, foldid = NULL) {
    validate_alrd(dat, "id", "time", "treatment", "outcome", ~ poly(time, 2) + z1,
                  ps = 0.5, covariance = "exchangeable", main_covariates = ~ time * z1,
                  penalty = "ridge", lambda = c(0.1, 1, 2), nfolds = 3,
                  outer_folds = 3, foldid = foldid, seed = 619)
  }
  res <- run(d)
  expect_equal(dim(res$predictions), c(nrow(d), 1, 1))
  info <- res$fold_info
  expect_equal(info$n_train + info$n_test, rep(48, 3))
  expect_equal(info$inner_folds, rep(3, 3))
  for (k in 1:3) {
    test <- res$foldid[, 1L] == k
    fit <- fit_alrd(d[!test, ], id, time, treatment, outcome, ~ poly(time, 2) + z1,
                    ps = 0.5, covariance = "exchangeable", main_covariates = ~ time * z1,
                    penalty = "ridge", lambda = c(0.1, 1, 2), nfolds = 3,
                    seed = info$inner_seed[k])
    expect_equal(res$predictions[test, 1L, 1L], predict(fit, d[test, ]))
    expect_equal(c(info$lambda[k], info$rho[k], info$sigma2[k]),
                 c(fit$lambda, fit$rho, fit$sigma2))
  }
  heldout <- res$foldid[, 1L] == 1L
  d$outcome[heldout] <- d$outcome[heldout] + 1000
  changed <- run(d, res$foldid)
  expect_identical(changed$predictions[heldout, , ], res$predictions[heldout, , ])
  expect_identical(changed$fold_info[1, ], res$fold_info[1, ])
  expect_false(isTRUE(all.equal(changed$summary$loss, res$summary$loss)))
})

test_that("scoring learns a shared propensity on training subjects only", {
  d <- validation_data()
  d$treatment <- (d$treatment + 1) / 2
  cb <- function(x, y, newx) rep(mean(y), nrow(newx))
  fits <- list(fixed = list(ps = 0.6),
               custom = list(ps_method = cb, ps_trim = c(0.48, 0.52)))
  res <- compare_alrd(d, id, time, treatment, outcome, ~ time + z1, fits,
                      ps_covariates = ~ scale(z1) + z2, outer_folds = 3, seed = 17)
  expect_identical(res$criterion, "IPW")
  ps <- numeric(nrow(d))
  for (k in 1:3) {
    test <- res$foldid[, 1L] == k
    base <- d[!test & !duplicated(d$id), ]
    fit <- glm(treatment ~ z1 + z2, data = base, family = binomial())
    ps[test] <- pmin(0.99, pmax(0.01, predict(fit, d[test, ], type = "response")))
  }
  expect_equal(res$propensity_scores[, 1L], ps)
  received <- ifelse(d$treatment == 1, ps, 1 - ps)
  for (m in names(fits)) {
    f <- res$predictions[, m, 1L]
    err <- (d$outcome - (2 * d$treatment - 1) * f / 2)^2 / received
    expect_equal(res$summary$loss[res$summary$model == m], sum(err) / 48)
  }
  heldout <- res$foldid[, 1L] == 1
  d$treatment[heldout] <- 1 - d$treatment[heldout]
  changed <- compare_alrd(d, id, time, treatment, outcome, ~ time + z1, fits,
                          ps_covariates = ~ scale(z1) + z2, foldid = res$foldid, seed = 17)
  expect_identical(changed$propensity_scores[heldout, ], res$propensity_scores[heldout, ])
  expect_identical(changed$predictions[heldout, , ], res$predictions[heldout, , ])
})

test_that("known scoring probabilities remain distinct from each fitting model", {
  d <- validation_data()
  models <- list(known = list(), estimated = list(ps_covariates = ~ 1),
                 supplied = list(ps = 0.2))
  no_truth <- NULL
  res <- compare_alrd(d, id, time, treatment, outcome, ~ z1, models,
                      ps = 0.55, truth = no_truth, outer_folds = 2, seed = 17)
  expect_equal(res$propensity_scores[, 1L], rep(0.55, nrow(d)))
  expect_equal(res$fold_info$ps_method, rep(c("supplied", "logistic", "supplied"), 2))
  test <- res$foldid[, 1L] == 1
  fit <- fit_alrd(d[!test, ], id, time, treatment, outcome, ~ z1, ps_covariates = ~ 1)
  expect_equal(res$predictions[test, "estimated", 1L], predict(fit, d[test, ]))
  fit <- fit_alrd(d[!test, ], id, time, treatment, outcome, ~ z1, ps = 0.2)
  expect_equal(res$predictions[test, "supplied", 1L], predict(fit, d[test, ]))
})

test_that("named blocks, weights, probabilities and fold matrices follow subject IDs", {
  d <- validation_data()
  ids <- rev(as.character(unique(d$id)))
  ps <- setNames(seq(0.25, 0.75, length.out = 48), ids)
  weights <- setNames(seq_len(48), ids)
  blocks <- rev(working_covariance(d, id, time, "exchangeable", rho = 0.4))
  folds <- vapply(1:2, function(seed) {
    f <- make_subject_folds(d, id, treatment, 3, seed)
    setNames(f[match(ids, d$id)], ids)
  }, integer(48))
  id_key <- "id"
  res <- validate_alrd(d, id_key, time, treatment, outcome, "z1",
                       ps = ps, weights = weights, covariance = blocks, foldid = folds)
  expect_equal(res$foldid, unname(folds[as.character(d$id), ]))
  expect_equal(res$propensity_scores[, 2L], unname(ps[as.character(d$id)]))
  test <- res$foldid[, 2L] == 1
  keep <- as.character(unique(d$id[!test]))
  fit <- fit_alrd(d[!test, ], id, time, treatment, outcome, "z1",
                 ps = ps[keep], weights = weights[keep], covariance = blocks[keep])
  expect_equal(res$predictions[test, "alrd", 2L], predict(fit, d[test, ]))
  expect_error(validate_alrd(d, id, time, treatment, outcome, ps = ps,
                             covariance = blocks[-1]), "each subject")
})

test_that("callbacks see training subjects and shared seeds survive model reordering", {
  d <- validation_data()
  seen <- list()
  arm <- function(x, y, id, time, newx) {
    seen[[length(seen) + 1L]] <<- as.character(id)
    rep(mean(y) + runif(1), nrow(newx))
  }
  models <- list(custom = list(main_method = arm), plain = list())
  run <- function(specs) compare_alrd(d, id, time, treatment, outcome, ~ time * z1,
                                      specs, ps = 0.5, outer_folds = 3, seed = 17)
  a <- run(models)
  expect_length(seen, 6)
  for (k in 1:3) {
    expect_equal(sort(c(seen[[2 * k - 1]], seen[[2 * k]])),
                 sort(as.character(d$id[a$foldid[, 1L] != k])))
  }
  b <- run(rev(models))
  expect_identical(a$predictions, b$predictions[, names(models), , drop = FALSE])
})

test_that("validation rejects leakage, invalid partitions and ambiguous specifications", {
  d <- validation_data()
  run <- function(...) validate_alrd(d, id, time, treatment, outcome, ..., seed = 1)
  compare <- function(models) compare_alrd(d, id, time, treatment, outcome, models = models,
                                          ps = 0.5, seed = 2)
  expect_error(run(), "requires")
  expect_error(run(~ true_ite, truth = "true_ite"), "true_ite")
  expect_error(run(ps = 0.5, main_covariates = ~ true_ite, truth = "true_ite"), "true_ite")
  expect_error(run(~ outcome, ps = 0.5), "cannot be included")
  expect_error(validate_alrd(d, id, time, treatment, outcome, truth = outcome), "separate")
  expect_error(run(ps = 0.5, ps_covariates = ~ z1), "either")
  expect_error(run(ps_covariates = ~ time), "baseline")
  expect_error(run(ps_covariates = ~ treatment), "cannot be included")
  expect_error(run(ps = matrix(0.5)), "vector")
  expect_error(run(ps = rep(0.5, 48)), "subject name")
  expect_error(run(ps = ifelse(d$time == 0, 0.4, 0.5)), "within subject")
  expect_error(compare(list(x = list(ps = 1))), "probability")
  expect_error(compare(list(x = list(ps = 0.3, ps_covariates = ~ 1))), "omit")
  expect_error(compare(list(x = list(ps_method = function(...) 0.5))), "omit")
  expect_error(run(ps = 0.5, repeats = 1.2), "positive integer")
  expect_error(run(ps = 0.5, foldid = seq_len(nrow(d))), "within subject")
  expect_error(run(ps = 0.5, foldid = ifelse(d$treatment == 1, 1, 2)), "both treatment")
  expect_error(run(ps = 0.5, foldid = rep(1, nrow(d)), repeats = 2), "per repetition")
  expect_error(compare(list(list())), "distinct names")
  expect_error(compare(list(x = list(), x = list())), "distinct names")
  expect_error(compare(list(x = list(foldid = 3))), "foldid")
  expect_error(compare(list(x = list(method = "bogus"))), "method")
  expect_error(compare(list(x = list(foo = 7))), "foo")
  expect_error(compare(list(x = list(seed = 8))), "seed")
  old <- .Random.seed
  expect_error(compare(list(bad = list(main_method = function(...) stop("callback")))),
               "bad.*outer fold 1.*callback")
  expect_identical(.Random.seed, old)
})

test_that("only the augmented fitter is available to analysts", {
  expect_false(any(c("fit_lrd", "simulate_alrd_data") %in% getNamespaceExports("ALRD")))
  expect_error(validate_alrd(alrd_study, id, month, treatment, score, ~ month, ps = 0.5,
                             method = "lrd"), "Remove .*method")
  expect_error(compare_alrd(alrd_study, id, month, treatment, score, ~ month, ps = 0.5,
                            models = list(old = list(method = "lrd"))), "Remove .*method")
})
