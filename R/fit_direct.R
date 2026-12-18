# Resolve data roles once. The design itself is learned on each training split.
.direct_data <- function(data, call, env, covariates, main_covariates,
                         ps, ps_covariates, weights, need_main) {
  .check_data_frame(data)
  data <- as.data.frame(data)
  roles <- c("id", "time", "treatment", "outcome")
  columns <- vapply(roles, function(arg) {
    expr <- call[[arg]]
    .column_name(expr, data, arg, .column_value(expr, env))
  }, character(1))
  if (anyDuplicated(columns)) {
    stop("Use distinct id, time, treatment and outcome columns.", call. = FALSE)
  }
  id <- data[[columns["id"]]]
  time <- data[[columns["time"]]]
  y <- data[[columns["outcome"]]]
  .check_schedule(id, time, columns["time"])
  .check_numeric_column(y, columns["outcome"], "outcome")
  .validate_complete_data(data, columns["treatment"])
  first <- match(id, id)
  constant <- function(x) is.null(dim(x)) && all(x == x[first])
  treatment <- .signed_treatment(data[[columns["treatment"]]])
  changed <- match(TRUE, treatment != treatment[first])
  if (!is.na(changed)) {
    stop(sprintf("Baseline treatment must be constant within subject. Check rows %d and %d of '%s'.",
                 first[changed], changed, columns["treatment"]), call. = FALSE)
  }
  if (length(unique(treatment)) != 2L) {
    stop("Include subjects from both treatment arms.", call. = FALSE)
  }
  ite <- .basis_spec(covariates, data, "covariates")
  main <- .basis_spec(main_covariates, data, "main_covariates")
  .validate_complete_data(data, c(ite$variables, main$variables))
  baseline <- NULL
  if (is.null(ps)) {
    if (is.null(ps_covariates)) {
      candidates <- setdiff(ite$variables, columns[c("id", "time")])
      ps_covariates <- candidates[vapply(data[candidates], constant, logical(1))]
    }
    baseline <- .basis_spec(ps_covariates, data, "ps_covariates")
    .validate_complete_data(data, baseline$variables)
    if (any(columns[c("id", "time")] %in% baseline$variables)) {
      stop("Use baseline predictors in `ps_covariates`. Exclude subject ID and visit time.",
           call. = FALSE)
    }
    varies <- !vapply(data[baseline$variables], constant, logical(1))
    if (any(varies)) {
      stop(sprintf("Use baseline `ps_covariates` constant within each subject. Check %s.",
                   paste(baseline$variables[varies], collapse = ", ")), call. = FALSE)
    }
  } else {
    if (!is.null(ps_covariates)) {
      stop("Supply either `ps` or `ps_covariates`.", call. = FALSE)
    }
    ps <- .check_propensity(.subject_values(ps, id, "ps"), treatment, nrow(data))
  }
  predictors <- unique(c(ite$variables, main$variables, baseline$variables))
  if (any(columns[c("treatment", "outcome", "id")] %in% predictors)) {
    stop("Subject ID, treatment and outcome cannot be included as predictors.", call. = FALSE)
  }
  if (is.null(weights)) weights <- 1
  weights <- .subject_values(weights, id, "weights")
  if (any(weights <= 0)) stop("Use strictly positive `weights`.", call. = FALSE)
  list(data = data[, unique(c(columns, predictors)), drop = FALSE], columns = columns,
       id = id, time = time, y = y, treatment = treatment, ps = ps, weights = weights,
       treatment_name = unname(columns["treatment"]), need_main = need_main,
       ite_spec = ite, main_spec = main, ps_spec = baseline)
}

.design_split <- function(d, train) {
  recipe <- .train_basis(d$ite_spec, d$data, train)
  d$basis <- recipe$matrix
  recipe$matrix <- NULL
  d$basis_recipe <- recipe
  d$x <- d$basis * (d$treatment / 2)
  colnames(d$x) <- paste0("ite_", colnames(d$basis))
  if (d$need_main) {
    d$main_basis <- if (identical(d$main_spec, d$ite_spec)) d$basis else
      .train_basis(d$main_spec, d$data, train)$matrix
  }
  if (d$penalty != "none" && ncol(d$basis) < 2L) {
    stop("Include at least one ITE predictor for a penalized fit.", call. = FALSE)
  }
  if (d$penalty == "spline") d$root <- .spline_root(d$S, ncol(d$basis))
  d
}

# Reuse exactly the same transformed blocks for the optional refit.
.fit_contrast <- function(d, stage, lambda, cv, refit) {
  if (d$penalty == "none") {
    fit <- .least_squares(stage$x, stage$y)
    fit$selected_terms <- names(fit$coefficients)
    return(fit)
  }

  path <- .ite_path(stage, d, rep(TRUE, length(d$id)), lambda)
  best <- 1L
  if (!is.null(cv)) {
    best <- if (d$lambda_rule == "1se") cv$one_se else cv$best
    cv$selected <- best
    cv$lambda <- path$lambda
    cv$lambda.min <- path$lambda[cv$best]
    cv$lambda.1se <- path$lambda[cv$one_se]
  }
  beta <- path$beta[, best]
  tuning <- list(lambda = path$lambda[best], cv_model = cv,
                 lambda_1se = if (is.null(cv)) NA_real_ else cv$lambda.1se,
                 nfolds = if (is.null(cv)) 0L else max(cv$foldid),
                 penalized_coefficients = beta, scale = path$scale, alpha = d$alpha,
                 estimability = path$estimability[[best]])
  if (d$penalty %in% c("spline", "ridge")) {
    rank <- if (d$penalty == "spline") path$rank[best] else path$rank
    return(c(tuning, list(coefficients = beta, rank = rank, refit = FALSE,
                          selected_terms = colnames(stage$x), S = d$S)))
  }
  if (d$penalty == "lasso") tuning$lasso_coefficients <- beta
  selected <- beta != 0
  selected[1L] <- TRUE
  refit_fit <- NULL
  active <- stage$x[, selected, drop = FALSE]
  if (refit) {
    refit_fit <- .least_squares(active, stage$y)
    beta[selected] <- refit_fit$coefficients
    rank <- refit_fit$rank
    refit_fit$rho <- stage$rho
    refit_fit$sigma2 <- stage$sigma2
    refit_fit$covariance <- d$covariance
    refit_fit$fitted.values <- as.numeric(d$x %*% beta)
    refit_fit$residuals <- d$y - stage$main_effect - refit_fit$fitted.values
  } else {
    rank <- qr(active, tol = .qr_tol(active))$rank
  }
  c(tuning, list(coefficients = beta, rank = rank, df.residual = length(d$id) - rank,
                 selected_terms = names(beta)[selected], refit_model = refit_fit,
                 refit = refit))
}

.fit_direct <- function(call, env, data, augmented, covariates, ps, penalty, refit,
                        nfolds, lambda, seed, standardize, covariance, rho, estimate_rho,
                        rho_max_iter, rho_tol, weights, main_covariates, ps_covariates,
                        main_penalty, sigma2, S, main_method, ps_method, ps_trim, alpha,
                        foldid, lambda_rule, glmnet_thresh) {
  custom <- !is.character(covariance)
  if (custom && (!is.null(rho) || !is.null(sigma2) || isTRUE(estimate_rho))) {
    stop("Fixed covariance blocks already specify the correlation and variance.", call. = FALSE)
  }
  ctl <- .rho_control(if (custom) "independence" else covariance,
                      rho, estimate_rho, rho_max_iter, rho_tol)
  if (!is.null(sigma2)) .check_sigma2(sigma2)
  d <- .direct_data(data, call, env, covariates, main_covariates,
                    ps, ps_covariates, weights, augmented || ctl$estimate)
  if (custom) {
    d$fixed <- .fixed_blocks(covariance, d$id, d$time)
    covariance <- "custom"
  }
  if (ctl$estimate) d$rho_lower <- .rho_lower(d$id, d$time, covariance)
  d$main_method <- .main_method(main_method, main_penalty, penalty, d$need_main)
  if (!is.function(ps_method)) ps_method <- match.arg(ps_method, "logistic")
  if (!is.null(ps) && is.function(ps_method)) {
    stop("Use either supplied `ps` or a custom `ps_method`.", call. = FALSE)
  }
  .check_trim(ps_trim)
  if (penalty == "spline") {
    if (is.null(lambda)) stop("Supply a spline smoothing parameter or grid in `lambda`.",
                              call. = FALSE)
  } else if (!is.null(S)) {
    stop("Use `S` with the spline penalty.", call. = FALSE)
  }
  if (penalty == "elastic_net") {
    if (is.null(alpha)) alpha <- 0.5
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
        alpha <= 0 || alpha >= 1) {
      stop("Elastic net requires 0 < `alpha` < 1. Use ridge or lasso at the endpoints.",
           call. = FALSE)
    }
  } else {
    if (!is.null(alpha)) stop("Use `alpha` only with penalty = 'elastic_net'.", call. = FALSE)
    alpha <- switch(penalty, lasso = 1, ridge = 0, NULL)
  }
  if (penalty == "none" && !is.null(lambda)) {
    stop("Select a penalty when supplying `lambda`.", call. = FALSE)
  }
  if (isTRUE(refit) && !penalty %in% c("lasso", "elastic_net")) {
    stop("Use `refit = TRUE` only for lasso or elastic net.", call. = FALSE)
  }
  if (is.null(refit)) refit <- penalty == "lasso"
  for (flag in list(refit, standardize)) {
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
      stop("`refit` and `standardize` must be TRUE or FALSE.", call. = FALSE)
    }
  }
  use_glmnet <- penalty %in% c("lasso", "elastic_net") || identical(d$main_method, "lasso")
  if (!is.null(glmnet_thresh)) {
    if (!use_glmnet || !is.numeric(glmnet_thresh) || !is.null(dim(glmnet_thresh)) ||
        length(glmnet_thresh) != 1L || !is.finite(glmnet_thresh) ||
        glmnet_thresh <= 0 || glmnet_thresh >= 1) {
      stop("Use 0 < `glmnet_thresh` < 1 only with a lasso or elastic-net solver.",
           call. = FALSE)
    }
    d$glmnet_thresh <- glmnet_thresh
  }
  if (use_glmnet && !requireNamespace("glmnet", quietly = TRUE)) {
    stop("Install the `glmnet` package for lasso or elastic net.", call. = FALSE)
  }
  if (penalty != "none" && !is.null(lambda)) {
    if (!is.numeric(lambda) || !is.null(dim(lambda)) || !length(lambda) ||
        any(!is.finite(lambda)) || any(lambda < 0)) {
      stop("Supply nonnegative finite `lambda` values.", call. = FALSE)
    }
    lambda <- sort(unique(lambda), decreasing = TRUE)
  }
  tune <- penalty != "none" && length(lambda) != 1L
  if (!is.null(foldid)) {
    if (!tune) stop("Use `foldid` only when tuning the ITE penalty.", call. = FALSE)
    foldid <- .check_folds(foldid, d$id, d$treatment)
  }
  d <- c(d, list(augmented = augmented, ctl = ctl, covariance = covariance, sigma2 = sigma2,
                 nfolds = nfolds, seed = seed, standardize = standardize, penalty = penalty,
                 alpha = alpha, lambda_rule = lambda_rule, foldid = foldid, S = S,
                 ps_method = ps_method, ps_trim = ps_trim))
  cv <- if (tune) .with_seed(seed, .ite_cv(d, lambda))
  train <- rep(TRUE, nrow(data))
  d <- .design_split(d, train)
  stage <- .with_seed(seed, .first_stage(d, train))
  fit <- .fit_contrast(d, stage, lambda, cv, refit)
  fit$penalty <- penalty
  if (use_glmnet) fit$glmnet_thresh <- list(
    arm = if (identical(d$main_method, "lasso")) .solver_threshold(1, glmnet_thresh),
    contrast = if (penalty %in% c("lasso", "elastic_net")) .solver_threshold(alpha, glmnet_thresh)
  )
  if (tune) fit$lambda_rule <- lambda_rule
  fit$main_method <- .learner_label(d$main_method)
  fit$ps_method <- if (!is.null(ps)) "supplied" else .learner_label(ps_method)
  fit$treatment_levels <- d$data[[d$treatment_name]][match(c(-1, 1), d$treatment)]
  fit$selected_covariates <- sub("^ite_", "", fit$selected_terms)
  fit$fitted.values <- as.numeric(d$x %*% fit$coefficients)
  fit$residuals <- d$y - stage$main_effect - fit$fitted.values
  errors <- stage$y - as.numeric(stage$x %*% fit$coefficients)
  fit$subject_loss <- rowsum(errors^2, d$id, reorder = FALSE)[, 1L]
  fit$empirical_loss <- mean(fit$subject_loss)
  if (!is.finite(fit$empirical_loss)) {
    stop("Nonfinite fit. Check predictor scales, subject weights and covariance.", call. = FALSE)
  }
  stage$x <- stage$y <- NULL
  out <- c(fit, stage, as.list(d$columns),
           list(call = call, covariance = covariance, weights = d$weights,
                fixed_covariance = d$fixed$matrices,
                covariates = d$ite_spec$variables, main_covariates = d$main_spec$variables,
                ps_covariates = d$ps_spec$variables, basis_formula = d$ite_spec$formula,
                basis_terms = d$basis_recipe$terms, basis_recipe = d$basis_recipe,
                model_frame = d$data))
  class(out) <- if (augmented) "alrd_fit" else "lrd_fit"
  .warn_rho_fallback(stage$rho_estimation, cv, ctl$initial)
  out
}
