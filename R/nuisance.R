# Callbacks see training responses only, plus design rows to predict.
.learner_predictions <- function(value, n, label, probability = FALSE) {
  if (!is.numeric(value) || !is.null(dim(value)) || length(value) != n ||
      any(!is.finite(value)) || (probability && any(value < 0 | value > 1))) {
    stop(sprintf("%s must return a finite numeric vector of length %d%s.", label, n,
                 if (probability) " with probabilities in [0, 1]" else ""), call. = FALSE)
  }
  unname(value)
}

.baseline_ps <- function(d, train) {
  first <- !duplicated(d$id)
  fit <- .fit_ps_split(d$data[first, , drop = FALSE], d$treatment_name,
                       d$ps_spec, d$ps_trim, d$ps_method, train[first])
  fit$scores <- fit$scores[match(d$id, d$id[first])]
  fit
}

.main_method <- function(method, legacy, penalty, needed) {
  if (!is.null(legacy)) {
    if (!is.null(method)) stop("Choose either `main_method` or `main_penalty`.", call. = FALSE)
    method <- switch(match.arg(legacy, c("none", "lasso")), none = "lm", lasso = "lasso")
  }
  if (is.null(method)) method <- if (penalty == "lasso") "lasso" else "lm"
  if (!is.function(method)) method <- match.arg(method, c("lm", "lasso", "random_intercept"))
  if (needed) method else "unused"
}

# Separate REML fits. Only population-level fixed effects enter augmentation
# and covariance estimation, so the random-intercept variation is retained.
.mixed_mean <- function(x, y, id, label) {
  if (!requireNamespace("nlme", quietly = TRUE)) {
    stop("Install 'nlme' to fit random-intercept arm means.", call. = FALSE)
  }
  if (length(unique(id)) < 2L || !anyDuplicated(id) || nrow(x) <= ncol(x) ||
      qr(x)$rank < ncol(x)) {
    stop(sprintf("The %s random-intercept fit needs repeated visits, at least two subjects and a full-rank, nonsaturated design. Reduce main_covariates or use a different main_method.",
                 label), call. = FALSE)
  }
  # Synthetic labels protect interactions and transformed terms when the
  # already evaluated model matrix is passed through the nlme formula API.
  frame <- data.frame(response = y, subject = factor(id))
  terms <- if (ncol(x) > 1L) paste0("b", seq_len(ncol(x) - 1L)) else "1"
  if (ncol(x) > 1L) frame[terms] <- as.data.frame(x[, -1L, drop = FALSE])
  fixed <- stats::reformulate(terms, response = "response")
  fit <- tryCatch(nlme::lme(fixed, random = ~ 1 | subject, data = frame, method = "REML"),
                  error = function(e) {
                    stop(sprintf("Random-intercept fit failed in the %s arm. %s",
                                 label, conditionMessage(e)), call. = FALSE)
                  })
  list(coefficients = stats::setNames(as.numeric(nlme::fixef(fit)), colnames(x)),
       rank = ncol(x), variance = as.numeric(nlme::VarCorr(fit)[1, "Variance"]),
       residual_variance = fit$sigma^2)
}

.arm_means <- function(d, train) {
  method <- d$main_method
  x <- d$main_basis
  if (identical(method, "lasso") && ncol(x) > 1L) {
    basis_split <- function(inner) {
      .train_basis(d$main_spec, d$data[train, , drop = FALSE], inner)$matrix
    }
    fit <- .arm_lasso(x[train, , drop = FALSE], d$y[train], d$id[train],
                      d$treatment[train], d$nfolds, d$seed, d$standardize,
                      basis_split = basis_split, glmnet_thresh = d$glmnet_thresh)
  } else {
    arm <- function(a, label) {
      rows <- train & d$treatment == a
      design <- x[rows, , drop = FALSE]
      if (is.function(method)) {
        return(.run_learner(method, "main_method", x = design, y = d$y[rows],
                            id = d$id[rows], time = d$time[rows], newx = x,
                            label = paste("Custom main_method for", label)))
      }
      if (method == "random_intercept") {
        return(.mixed_mean(design, d$y[rows], d$id[rows], label))
      }
      fit <- .least_squares(design, d$y[rows])
      .check_estimable(fit, x, paste(label, "arm"))
      fit
    }
    penalty <- if (identical(.learner_label(method), "gam")) "smoothing" else "none"
    fit <- list(control = arm(-1, "control"), treated = arm(1, "treated"), penalty = penalty)
  }
  if (is.function(method)) {
    fit$mu1 <- fit$treated$predictions
    fit$mu_minus1 <- fit$control$predictions
  } else {
    fit$coefficients <- (fit$treated$coefficients + fit$control$coefficients) / 2
    fit$mu1 <- as.numeric(x %*% fit$treated$coefficients)
    fit$mu_minus1 <- as.numeric(x %*% fit$control$coefficients)
  }
  fit$residuals <- d$y - ifelse(d$treatment == 1, fit$mu1, fit$mu_minus1)
  fit
}

# Section 2.3. This is the only covariance estimation step. The same pooled
# parameter values apply to both arms, including when LRD sets g = 0.
.stage_covariance <- function(d, train, main) {
  ctl <- d$ctl
  sigma2 <- d$sigma2
  rho <- ctl$initial
  fallback <- FALSE
  reason <- NULL
  if (ctl$estimate) {
    residual <- main$residuals[train]
    variance <- mean(residual^2)
    if (!is.finite(variance)) {
      stop("Residual variance is not finite. Rescale the outcome and check arm predictions.",
           call. = FALSE)
    }
    # Roundoff in a perfectly fitted arm model cannot identify a scale.
    negligible <- mean((100 * .Machine$double.eps * d$y[train])^2)
    usable <- variance > negligible
    if (!anyDuplicated(d$id[train])) {
      reason <- "no repeated visits"
    } else if (!usable) {
      reason <- "negligible residual variation"
    }
    fallback <- !is.null(reason)
    if (!fallback) {
      rho <- .estimate_working_rho(residual, d$id[train], d$time[train],
                                   d$covariance, rho, d$rho_lower)
    }
    if (is.null(sigma2) && usable) sigma2 <- variance
  }
  if (is.null(sigma2)) sigma2 <- 1
  if (d$covariance == "custom") sigma2 <- rho <- NA_real_
  list(rho = rho, sigma2 = sigma2, rho_estimation = list(
    estimated = ctl$estimate && !fallback, fallback = fallback, reason = reason,
    history = if (ctl$estimate) c(ctl$initial, rho) else rho,
    iterations = as.integer(ctl$estimate), converged = !fallback, tolerance = ctl$tol
  ))
}

# Warn once after fitting, even if several training splits have the same issue.
.warn_rho_fallback <- function(status, cv, initial) {
  n <- sum(cv$rho_fallback)
  if (!status$fallback && !n) return(invisible(NULL))
  affected <- c(if (status$fallback) sprintf("the final fit (%s)", status$reason),
                if (n) sprintf("%d tuning %s", n, if (n == 1L) "split" else "splits"))
  warning(sprintf(paste("Could not estimate the working correlation in %s.",
                        "Used fallback rho = %g. Check repeated visits and residual",
                        "variation or supply a fixed rho."),
                  paste(affected, collapse = " and "), initial), call. = FALSE)
}

# Fit nuisance models on train only, then transform both training and validation
# blocks with the resulting frozen estimates. There is no feedback from the ITE.
.first_stage <- function(d, train) {
  ps_model <- main <- NULL
  ps <- d$ps
  if (is.null(ps)) {
    assignment <- .baseline_ps(d, train)
    ps_model <- assignment$model
    ps <- assignment$scores
  }
  received <- .propensity_for_received(ps, d$treatment)
  if (d$need_main) main <- .arm_means(d, train)
  working <- .stage_covariance(d, train, main)
  g <- if (d$augmented) (main$mu1 + main$mu_minus1) / 2 else numeric(length(d$y))
  gls <- .transform_gls(d$x, d$y - g, d$id, d$time, d$covariance,
                        working$rho, working$sigma2, d$weights / received, d$fixed)
  c(gls, working, list(main_model = main, main_effect = g, ps_model = ps_model,
                       propensity_scores = ps, propensity_for_received = received))
}
