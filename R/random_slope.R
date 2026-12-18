# For tiny covariance matrices an absolute tolerance may mask asymmetry.
.symmetric_block <- function(v) {
  scale <- max(abs(v))
  scale == 0 || isSymmetric(unname(v / scale))
}

#' Fixed working covariance with a random intercept and slope
#'
#' Build a function of visit times for use as the covariance argument to
#' [fit_alrd()], [working_covariance()]. This gives a
#' time-dependent marginal variance and permits unequal visit schedules.
#'
#' @param G Finite symmetric positive semidefinite two-by-two covariance
#'   of the random intercept and slope, in that order.
#' @param sigma2 Strictly positive variance of independent residual errors.
#' @param origin Finite numeric time at which the random intercept is defined.
#'
#' @details With rows of \eqn{Z_i} given by \eqn{(1,t_{ij}-o)} at origin
#'   \eqn{o}, the block is
#'   \deqn{V_i=Z_iGZ_i^\top+\sigma^2 I.}{V_i = Z_i G Z_i' + sigma2 I.}
#'   Supply parameters in the same units as the time variable. This helper
#'   fixes all parameters. It does not estimate random effects or fit a
#'   mixed model. A singular G is allowed because residual variance is
#'   positive. For validation use values prespecified independently of
#'   held-out outcomes. Changing the origin without transforming G
#'   generally changes the working covariance.
#'
#' @return A function accepting a numeric vector of visit times and returning
#'   a square covariance matrix in the supplied order.
#' @examples
#' data("alrd_study", package = "ALRD")
#' V <- random_slope_covariance(G = diag(c(1, 0.015)), sigma2 = 0.8,
#'                              origin = 3)
#' V(c(3, 6, 9, 12))
#' fit <- fit_alrd(
#'   data = alrd_study, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ month * baseline,
#'   main_covariates = ~ month * (age + baseline + prior),
#'   ps_covariates = ~ age + baseline + prior,
#'   covariance = V
#' )
#' covariance_blocks(object = fit)[[1]]
#' @export
random_slope_covariance <- function(G, sigma2, origin = 0) {
  if (!is.matrix(G) || !is.numeric(G) || !identical(dim(G), c(2L, 2L)) ||
      any(!is.finite(G)) || !.symmetric_block(G)) {
    stop("Use a symmetric, finite 2 by 2 covariance matrix for G.", call. = FALSE)
  }
  if (!is.numeric(origin) || !is.null(dim(origin)) || length(origin) != 1L ||
      !is.finite(origin)) {
    stop("Supply one finite numeric time origin.", call. = FALSE)
  }
  .check_sigma2(sigma2)
  s <- max(abs(G))
  if (s > 0) {
    E <- eigen(G / s, symmetric = TRUE)
    if (min(E$values) < -100 * .Machine$double.eps) {
      stop("G must be positive semidefinite.", call. = FALSE)
    }
    # Remove negative eigenvalues due to floating-point roundoff.
    if (min(E$values) < 0) G <- tcrossprod(sweep(E$vectors, 2L, pmax(E$values, 0),
                                                "*"), E$vectors) * s
  }
  function(time) {
    if (!is.numeric(time) || !is.null(dim(time)) || !length(time) ||
        any(!is.finite(time))) {
      stop("Supply a nonempty vector of finite numeric times.", call. = FALSE)
    }
    Z <- cbind(1, time - origin)
    V <- tcrossprod(Z %*% G, Z)
    if (any(!is.finite(V))) {
      stop("Nonfinite covariance. Check the time scale and G.", call. = FALSE)
    }
    V <- 0.5 * V + 0.5 * t(V)
    diag(V) <- diag(V) + sigma2
    if (any(!is.finite(V))) stop("Nonfinite variance. Check sigma2.", call. = FALSE)
    unname(V)
  }
}
