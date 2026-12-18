# Legacy research generators and zero-augmentation checks live only in tests.
# Keep these functions outside the installed package namespace.
simulate_alrd_data <- function(n = 200, times = 1:5,
                               scenario = 1L,
                               main_effect_size = c("large", "small"),
                               correlated = TRUE,
                               seed = NULL) {
  scalar_integer <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x) &&
      abs(x) <= .Machine$integer.max && x == trunc(x)
  }
  if (!scalar_integer(n) || n < 1) {
    stop("`n` must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(times) || !is.null(dim(times)) || !length(times) ||
      any(!is.finite(times)) || anyDuplicated(times)) {
    stop("Use a nonempty vector of distinct finite numeric `times`.", call. = FALSE)
  }
  if (!is.logical(correlated) || !is.null(dim(correlated)) ||
      length(correlated) != 1L || is.na(correlated)) {
    stop("`correlated` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(seed) && !scalar_integer(seed)) {
    stop("`seed` must be a single integer.", call. = FALSE)
  }
  if (!scalar_integer(scenario) || !scenario %in% 1:5) {
    stop("`scenario` must be an integer from 1 to 5.", call. = FALSE)
  }
  scenario <- as.integer(scenario)
  main_effect_size <- match.arg(main_effect_size)
  if (!is.null(seed)) {
    set.seed(seed)
  }

  p_cont <- 10L
  p_bin <- 10L
  p <- p_cont + p_bin

  # Generate ten continuous and ten binary baseline covariates. The correlated
  # option uses an AR(1)-style covariance matrix, matching the paper's contrast
  # between independent and correlated covariate settings.
  if (correlated) {
    sigma <- 0.5 ^ abs(outer(seq_len(p), seq_len(p), "-"))
    latent <- matrix(stats::rnorm(n * p), nrow = n) %*% chol(sigma)
  } else {
    latent <- matrix(stats::rnorm(n * p), nrow = n)
  }

  z <- matrix(NA_real_, nrow = n, ncol = p)
  z[, seq_len(p_cont)] <- latent[, seq_len(p_cont)]
  z[, p_cont + seq_len(p_bin)] <- as.numeric(latent[, p_cont + seq_len(p_bin)] > 0)
  colnames(z) <- paste0("z", seq_len(p))

  ps <- if (scenario %in% c(3L, 4L)) {
    # Scenarios 3 and 4 create observational treatment assignment through a
    # logistic propensity model; the other scenarios mimic a randomized trial.
    .expit(z[, "z1"] - z[, "z2"] + z[, "z11"] - z[, "z12"])
  } else {
    rep(0.5, n)
  }
  treatment <- ifelse(stats::runif(n) < ps, 1, -1)

  beta_idx <- c(1:5, 11:15)
  # Main-effect coefficients follow Table 1's large/small main-effect settings.
  if (main_effect_size == "large") {
    beta0 <- 0.5
    beta_t <- 0.3
    beta <- c(1, -1, 1, -1, 1, -1, 1, -1, 1, -1)
  } else {
    beta0 <- 0.05
    beta_t <- 0.03
    beta <- c(0.1, -0.1, 0.1, -0.1, 0.1, -0.1, 0.1, -0.1, 0.1, -0.1)
  }
  names(beta) <- paste0("z", beta_idx)

  gamma_idx <- c(1, 2, 11, 12)
  # Only z1, z2, z11, and z12 are true treatment moderators in the linear
  # scenarios; the remaining variables are prognostic covariates or distractors.
  gamma <- c(1, -1, 1, -1)
  names(gamma) <- paste0("z", gamma_idx)
  gamma0 <- 0.5
  gamma_t <- 0.3

  rows <- vector("list", length(times))
  # A subject-specific random intercept induces exchangeable within-subject
  # correlation in the simulated longitudinal outcomes.
  alpha <- stats::rnorm(n, sd = 1)

  for (k in seq_along(times)) {
    tt <- times[k]
    z_df <- as.data.frame(z)
    main_linear <- beta0 + beta_t * tt
    for (nm in names(beta)) {
      main_linear <- main_linear + beta[[nm]] * (z_df[[nm]] + tt * z_df[[nm]])
    }
    main <- if (scenario %in% c(2L, 4L, 5L)) main_linear^2 else main_linear

    ite <- gamma0 + gamma_t * tt
    for (nm in names(gamma)) {
      if (scenario == 5L) {
        # Scenario 5 deliberately violates the linear ITE working model by
        # using a nonlinear moderator effect.
        ite <- ite + gamma[[nm]] * (z_df[[nm]] + 5 * z_df[[nm]]^2)
      } else {
        ite <- ite + gamma[[nm]] * (z_df[[nm]] + tt * z_df[[nm]])
      }
    }

    y <- main + treatment * ite / 2 + alpha + stats::rnorm(n, sd = 1)
    one_time <- data.frame(
      id = seq_len(n),
      time = tt,
      treatment = treatment,
      outcome = y,
      true_main = main,
      true_ite = ite,
      propensity = ps
    )
    one_time <- cbind(one_time, z_df)
    for (q in seq_len(p)) {
      one_time[[paste0("time_z", q)]] <- tt * one_time[[paste0("z", q)]]
    }
    rows[[k]] <- one_time
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$id, out$time), , drop = FALSE]
}


fit_lrd <- function(data, id, time, treatment, outcome, covariates = NULL,
                    ps = NULL,
                    covariance = c("independence", "exchangeable", "ar1"),
                    rho = NULL, estimate_rho = NULL, rho_max_iter = 5L,
                    rho_tol = 1e-3, weights = NULL,
                    penalty = c("none", "lasso", "spline", "ridge", "elastic_net"),
                    refit = NULL, nfolds = 5L,
                    lambda = NULL, seed = NULL, standardize = TRUE,
                    main_covariates = covariates, ps_covariates = NULL,
                    main_penalty = NULL, sigma2 = NULL, S = NULL,
                    main_method = NULL, ps_method = "logistic",
                    ps_trim = c(0.01, 0.99), alpha = NULL, foldid = NULL,
                    lambda_rule = c("min", "1se"), glmnet_thresh = NULL) {
  if (is.character(covariance)) covariance <- match.arg(covariance)
  .fit_direct(match.call(), parent.frame(), data, FALSE, covariates, ps,
              match.arg(penalty), refit, nfolds, lambda, seed, standardize,
              covariance, rho, estimate_rho, rho_max_iter, rho_tol,
              weights, main_covariates, ps_covariates, main_penalty, sigma2, S,
              main_method, ps_method, ps_trim, alpha, foldid, match.arg(lambda_rule),
              glmnet_thresh)
}
