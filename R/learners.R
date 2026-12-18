# Keep exported learners compatible with user callbacks. Only the package
# factories opt in to returning an additional summary for the fitted object.
.learner_label <- function(method) {
  if (!is.function(method)) return(method)
  name <- attr(method, "alrd_learner", exact = TRUE)
  if (is.null(name)) "custom" else name
}

.run_learner <- function(method, target, newx, ..., label = target) {
  name <- .learner_label(method)
  if (identical(name, "custom")) {
    fit <- list(predictions = method(..., newx = newx))
  } else {
    expected <- switch(name, ridge = "ps_method", gam = "main_method")
    if (!identical(target, expected)) {
      stop(sprintf("Use the %s learner with `%s`.", name, expected), call. = FALSE)
    }
    fit <- method(..., newx = newx, .details = TRUE)
  }
  fit$predictions <- .learner_predictions(fit$predictions, nrow(newx), label,
                                          probability = target == "ps_method")
  fit
}

.check_learner_data <- function(x, y, newx) {
  valid <- function(z) {
    is.matrix(z) && is.numeric(z) && ncol(z) >= 1L && nrow(z) >= 1L &&
      all(is.finite(z)) && all(z[, 1L] == 1)
  }
  if (!valid(x) || !valid(newx) || ncol(x) != ncol(newx) ||
      !identical(colnames(x), colnames(newx))) {
    stop("Use finite design matrices with matching columns and a leading intercept.",
         call. = FALSE)
  }
  if (!is.numeric(y) || !is.null(dim(y)) || length(y) != nrow(x) || any(!is.finite(y))) {
    stop("Supply one finite numeric training response per row of x.", call. = FALSE)
  }
}

#' Ridge logistic regression for baseline treatment assignment
#'
#' Build a propensity learner with a fixed penalty on the slopes. A positive
#' penalty permits estimation under separation or collinear predictors.
#'
#' @param lambda One positive finite penalty. Specify this value before
#'   fitting. The default of 0.1 is illustrative. Contrast tuning has no
#'   effect on this parameter.
#' @param standardize If TRUE, divide each nonconstant slope column by its
#'   training standard deviation computed with divisor \eqn{n}, the number of
#'   training subjects. If FALSE, penalize slopes on the input design scale.
#' @details
#' The learner minimizes the mean negative Bernoulli log likelihood plus
#' \eqn{\lambda\sum_j b_j^2/2}{lambda * sum(b^2) / 2} for the slopes on the
#' specified scale. The intercept is unpenalized. A constant predictor gets
#' coefficient zero. An intercept-only design estimates the training
#' proportion treated. Use one row per subject with [estimate_ps()].
#'
#' With [fit_alrd()], preprocessing and estimation use only
#' training subjects at each split. A fixed positive penalty can shrink the
#' coefficients even in large samples. Check sensitivity to `lambda` and
#' inspect overlap before and after clipping.
#' Penalization cannot create support where treatment is deterministic.
#'
#' @return A function for `ps_method`. Given training design `x`, binary
#'   response `y` (0 or 1), and prediction design `newx`, it returns a numeric
#'   vector of treated-arm probabilities before clipping. The two matrices
#'   must include a leading intercept. The propensity fit stores `lambda`,
#'   `standardize`, design-scale `coefficients`, `center` and `scale` in
#'   `learner`. For a direct learning fit, see `fit$ps_model$learner`.
#' @seealso [estimate_ps()], [gam_learner()]
#' @examples
#' data("alrd_study", package = "ALRD")
#' subjects <- alrd_study[!duplicated(alrd_study$id), ]
#' ps_fit <- estimate_ps(data = subjects, treatment = treatment,
#'                       covariates = ~ age + baseline + prior,
#'                       ps_method = ridge_ps(lambda = 0.05))
#' ps_fit$learner$coefficients
#' range(ps_fit$raw_scores)
#' @export
ridge_ps <- function(lambda = 0.1, standardize = TRUE) {
  if (!is.numeric(lambda) || !is.null(dim(lambda)) || length(lambda) != 1L ||
      !is.finite(lambda) || lambda <= 0) {
    stop("Supply one positive finite `lambda` to ridge_ps().", call. = FALSE)
  }
  if (!is.logical(standardize) || !is.null(dim(standardize)) ||
      length(standardize) != 1L || is.na(standardize)) {
    stop("`standardize` must be TRUE or FALSE.", call. = FALSE)
  }
  learner <- function(x, y, newx, .details = FALSE) {
    .check_learner_data(x, y, newx)
    if (!setequal(y, c(0, 1))) {
      stop("Ridge assignment fitting requires both 0 and 1 in `y`.", call. = FALSE)
    }
    fit <- .ridge_assignment(x, y, newx, lambda, standardize)
    if (.details) fit else fit$predictions
  }
  attr(learner, "alrd_learner") <- "ridge"
  learner
}

.ridge_assignment <- function(x, y, newx, lambda, standardize) {
  # The correction in mean() keeps long constant columns at their exact
  # value. Tiny centering errors would otherwise be amplified by scaling.
  center <- apply(x, 2L, mean)
  center[1L] <- 0
  z <- sweep(x, 2L, center, "-")
  # Scaling before squaring avoids overflow for predictors in large units.
  rms <- apply(z, 2L, function(v) {
    m <- max(abs(v))
    if (m == 0) 0 else m * sqrt(mean((v / m)^2))
  })
  if (any(!is.finite(rms))) {
    stop("Rescale the propensity design before fitting ridge_ps().", call. = FALSE)
  }
  scale <- rms
  scale[!standardize | rms == 0] <- 1
  z <- sweep(z, 2L, scale, "/")
  beta <- c(stats::qlogis(mean(y)), numeric(ncol(x) - 1L))
  if (any(rms[-1L] > 0)) {
    # In a wide design only the row space of the centered slopes contributes
    # to the linear predictor. Orthogonal coordinates preserve the penalty.
    wide <- ncol(z) > nrow(z)
    if (wide) {
      decomp <- svd(z[, -1L, drop = FALSE])
      z <- cbind(1, sweep(decomp$u, 2L, decomp$d, "*"))
      beta <- beta[seq_len(ncol(z))]
      units <- decomp$d / sqrt(nrow(z))
    } else {
      units <- rms[-1L] / scale[-1L]
    }
    objective <- function(b) {
      margin <- (1 - 2 * y) * as.numeric(z %*% b)
      mean(pmax(margin, 0) + log1p(exp(-abs(margin)))) + lambda / 2 * sum(b[-1L]^2)
    }
    gradient <- function(b) {
      residual <- stats::plogis(as.numeric(z %*% b)) - y
      as.numeric(crossprod(z, residual)) / nrow(z) + c(0, lambda * b[-1L])
    }
    # Numerical conditioning is separate from the scale used for the penalty.
    step <- c(1, 1 / pmax(units, sqrt(lambda)))
    fit <- stats::optim(beta, objective, gradient, method = "L-BFGS-B",
                        control = list(parscale = step, pgtol = 1e-8,
                                       factr = 20, lmm = 20L, maxit = 3000L))
    if (!isTRUE(fit$convergence == 0L) ||
        !isTRUE(max(abs(step * gradient(fit$par))) <= 1e-6)) {
      stop("Ridge propensity fit did not converge. Check predictor scales and lambda.",
           call. = FALSE)
    }
    beta <- fit$par
    if (wide) beta <- c(beta[1L], decomp$v %*% beta[-1L])
    beta[rms == 0] <- 0
  }
  # Use the centered design for prediction to avoid cancellation.
  newz <- sweep(sweep(newx, 2L, center, "-"), 2L, scale, "/")
  newz[, rms == 0] <- 0
  predictions <- stats::plogis(as.numeric(newz %*% beta))
  coefficients <- beta / scale
  coefficients[1L] <- coefficients[1L] - sum(coefficients * center)
  if (any(!is.finite(coefficients)) || any(!is.finite(predictions))) {
    stop("Rescale the propensity design before fitting ridge_ps().", call. = FALSE)
  }
  list(predictions = predictions,
       learner = list(lambda = lambda, standardize = standardize,
                      coefficients = coefficients, center = center, scale = scale))
}

#' Additive models for treatment-arm means
#'
#' Build an outcome learner that fits separate Gaussian additive models
#' in the two treatment arms. Choose smooth terms by design column.
#'
#' @param smooth Character vector of distinct columns in the design from
#'   `main_covariates`. For example, use `"baseline"` with `~ month + baseline`.
#'   Specify the column names after formula expansion. Other columns enter
#'   linearly, including any interactions already in the design.
#' @param k Integer basis dimension of each cubic regression spline, at
#'   least 3. Each arm in every training split must have at least `k`
#'   distinct values for each selected column.
#' @param method Select smoothing parameters by restricted maximum likelihood
#'   (`"REML"`) or maximum likelihood (`"ML"`).
#'
#' @details
#' Requires the optional package `mgcv`. Each selected column uses a
#' centered cubic regression spline with at most `k - 1` degrees of freedom.
#' Each arm needs a full-rank design and more rows than the combined number
#' of linear and spline coefficients, including the intercept.
#' The training arm determines the knots and smoothing parameters. Each
#' outcome regression uses working independence and gives every observed
#' visit equal weight. The resulting means are population predictions
#' without subject-specific effects. Repeated visits can affect smoothing
#' selection. Estimated working covariance is computed separately using
#' observed-arm residuals.
#'
#' @return A function for `main_method` in [fit_alrd()].
#'   It accepts `x`, `y`, `id`, `time` and `newx` and returns one mean per
#'   row of `newx`. See `fit$main_model$treated$learner` and its `control`
#'   counterpart for the selected columns (`smooth`), basis dimension (`k`),
#'   smoothing criterion (`method`), smoothing parameters (`sp`) and effective
#'   degrees of freedom (`edf`) for each smooth.
#' @seealso [ridge_ps()], [fit_alrd()]
#' @examples
#' if (requireNamespace("mgcv", quietly = TRUE)) {
#'   data("alrd_study", package = "ALRD")
#'   fit <- fit_alrd(data = alrd_study, id = id, time = month,
#'                   treatment = treatment, outcome = score,
#'                   covariates = ~ month + baseline,
#'                   ps_covariates = ~ age + baseline + prior,
#'                   main_covariates = ~ month + age + baseline + prior,
#'                   main_method = gam_learner(smooth = "baseline", k = 4L))
#'   fit$main_model$treated$learner
#' }
#' @export
gam_learner <- function(smooth, k = 5L, method = c("REML", "ML")) {
  if (missing(smooth) || !is.character(smooth) || !is.null(dim(smooth)) ||
      !length(smooth) || anyNA(smooth) || any(!nzchar(smooth)) ||
      anyDuplicated(smooth) || "(Intercept)" %in% smooth) {
    stop("Specify distinct non-intercept design column names in `smooth`.", call. = FALSE)
  }
  if (!is.numeric(k) || !is.null(dim(k)) || length(k) != 1L || !is.finite(k) ||
      k < 3 || k > .Machine$integer.max || k != floor(k)) {
    stop("Use an integer `k` of at least 3.", call. = FALSE)
  }
  k <- as.integer(k)
  method <- match.arg(method)
  learner <- function(x, y, id, time, newx, .details = FALSE) {
    if (!requireNamespace("mgcv", quietly = TRUE)) {
      stop("Install 'mgcv' to fit additive arm means.", call. = FALSE)
    }
    .check_learner_data(x, y, newx)
    fit <- .gam_arm(x, y, newx, smooth, k, method)
    if (.details) fit else fit$predictions
  }
  attr(learner, "alrd_learner") <- "gam"
  learner
}

.gam_arm <- function(x, y, newx, smooth, k, method) {
  index <- match(smooth, colnames(x)[-1L])
  if (anyNA(index)) {
    stop(sprintf("Missing smooth terms %s in the main design.",
                 paste(smooth[is.na(index)], collapse = ", ")), call. = FALSE)
  }
  few <- vapply(index, function(j) length(unique(x[, j + 1L])) < k, logical(1))
  if (any(few)) {
    stop(sprintf("Each training arm needs at least k = %d distinct values for %s. Reduce k or use linear terms.",
                 k, paste(smooth[few], collapse = ", ")), call. = FALSE)
  }
  if (nrow(x) <= ncol(x) + length(smooth) * (k - 2) ||
      qr(x, tol = .qr_tol(x))$rank < ncol(x)) {
    stop("GAM arm fits need a full-rank main design and more rows than spline and linear coefficients. Reduce k or simplify main_covariates.",
         call. = FALSE)
  }
  # Synthetic labels let model-matrix columns contain arbitrary names and
  # transformations without inserting user text into an executable formula.
  labels <- paste0("b", seq_len(ncol(x) - 1L))
  frame <- function(z) stats::setNames(as.data.frame(z[, -1L, drop = FALSE]), labels)
  terms <- c(sprintf("s(%s, bs = 'cr', k = %d)", labels[index], k), labels[-index])
  formula <- stats::reformulate(terms, response = "response", env = asNamespace("mgcv"))
  train <- frame(x)
  train$response <- y
  fit <- mgcv::gam(formula, data = train, method = method)
  if (!isTRUE(fit$converged) ||
      (!is.null(fit$outer.info$conv) && !isTRUE(fit$outer.info$conv == "full convergence"))) {
    stop("GAM arm fit did not converge. Check k and main_covariates.", call. = FALSE)
  }
  predictions <- as.numeric(stats::predict(fit, newdata = frame(newx), type = "response"))
  edf <- vapply(fit$smooth, function(s) sum(fit$edf[s$first.para:s$last.para]), numeric(1))
  list(predictions = predictions,
       learner = list(smooth = smooth, k = k, method = method,
                      sp = stats::setNames(fit$sp, smooth),
                      edf = stats::setNames(edf, smooth)))
}
