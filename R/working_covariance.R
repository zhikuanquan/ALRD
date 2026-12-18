#' Build subject-specific working covariance matrices
#'
#' Use `working_covariance()` to inspect a proposed covariance structure.
#' Use `covariance_blocks()` to recover the matrices used by [fit_alrd()].
#'
#' @param data Data frame with complete identifiers and numeric measurement times.
#' @param id Subject identifier column name or bare column.
#' @param time Numeric time column name or bare column. Times must be finite
#'   and distinct within each subject. Matrices follow ascending time order.
#' @param covariance `"independence"` (default), `"exchangeable"`, `"ar1"`,
#'   or a fixed covariance supplied as a matrix, a list named by subject ID,
#'   or a function of one sorted numeric time vector returning a matrix.
#'   Each matrix must be symmetric positive definite, in ascending time order.
#'   Fixed matrices include their variance scale. Omit `rho` and `sigma2` for them.
#' @param object A fitted [fit_alrd()] object.
#' @param rho Correlation parameter strictly between -0.99 and 0.99.
#'   `NULL` gives zero for independence and 0.3 otherwise.
#'   This inspection function does not estimate `rho`.
#' @param sigma2 Positive common variance, default one. To reconstruct the
#'   working covariance used in a fit, supply its `covariance`, `rho` and `sigma2`.
#'
#' @details
#' Independence gives a diagonal covariance with entries `sigma2`. Exchangeable correlation has
#' off-diagonal entries \eqn{\rho}{rho}. For a subject with \eqn{m > 1}{m > 1} measurements, positive
#' definiteness requires \eqn{-1/(m-1) < \rho < 1}{-1/(m-1) < rho < 1}.
#' First-stage exchangeable estimates from [fit_alrd()] stay above the
#' lower bound for the largest subject block.
#'
#' The AR(1) covariance entries are
#' \deqn{(V_i)_{jk} = \sigma^2 \rho^{|t_{ij}-t_{ik}|}.}{V_i[j, k] = sigma2 * rho^abs(time[j] - time[k]).}
#' The exponent is the elapsed time between measurements. For example,
#' visits at months 1 and 4 have correlation `rho^3` when time is measured in
#' months. Changing time units changes the interpretation of `rho`. Use
#' nonnegative `rho` for fractional gaps. The function checks the numerical
#' positive definiteness of AR(1) matrices.
#'
#' A single supplied matrix must match every subject's visit count. A function
#' can adapt to irregular times and unequal counts. Use a common rule for both
#' arms. Any external blocks must be prespecified independently of held-out
#' outcomes. The function `covariance_blocks()` recovers the actual blocks of a
#' completed fit, including custom matrices, without re-estimating parameters.
#'
#' @section Ordering:
#' The list follows the group order of `split()`. Match matrices to subjects
#' by name because list order may differ from input order. Matrix rows and
#' columns correspond to ascending times within each subject.
#'
#' @return Named list of square numeric covariance matrices, one per subject.
#'   Invalid correlation domains cause an informative error.
#' @seealso [fit_alrd()], [random_slope_covariance()]
#' @examples
#' visits <- data.frame(id = c("b", "a", "a", "b"),
#'                      time = c(2, 0, 2, 0))
#' matrices <- working_covariance(data = visits, id = id, time = time,
#'                                covariance = "ar1", rho = 0.5)
#' # Visits two time units apart have correlation 0.5^2.
#' matrices[["a"]]
#' decay <- function(t) exp(-abs(outer(t, t, "-")) / 2)
#' working_covariance(data = visits, id = id, time = time, covariance = decay)
#' @export
working_covariance <- function(data, id, time,
                               covariance = c("independence", "exchangeable", "ar1"),
                               rho = NULL, sigma2 = 1) {
  .check_data_frame(data)
  id_expr <- substitute(id)
  time_expr <- substitute(time)
  id_name <- .column_name(id_expr, data, "id", .column_value(id_expr, parent.frame()))
  time_name <- .column_name(time_expr, data, "time", .column_value(time_expr, parent.frame()))
  if (id_name == time_name) {
    stop("Use distinct id and time columns.", call. = FALSE)
  }
  ids <- data[[id_name]]
  times <- data[[time_name]]
  .check_schedule(ids, times, time_name)
  if (!is.character(covariance)) {
    if (!is.null(rho) || !missing(sigma2)) {
      stop("Fixed covariance blocks already specify the correlation and variance.", call. = FALSE)
    }
    return(.fixed_blocks(covariance, ids, times)$matrices)
  }
  .check_sigma2(sigma2)
  covariance <- match.arg(covariance)
  rho <- .default_rho(covariance, rho)
  .working_blocks(ids, times, covariance, rho, sigma2)
}

#' @rdname working_covariance
#' @export
covariance_blocks <- function(object) {
  if (!inherits(object, c("alrd_fit", "lrd_fit"))) {
    stop("Supply an ALRD fit from fit_alrd().", call. = FALSE)
  }
  if (identical(object$covariance, "custom")) return(object$fixed_covariance)
  .working_blocks(object$model_frame[[object$id]], object$model_frame[[object$time]],
                  object$covariance, object$rho, object$sigma2)
}

.subject_rows <- function(id, time) {
  lapply(split(seq_along(id), id, drop = TRUE), function(ii) ii[order(time[ii])])
}

.working_blocks <- function(id, time, covariance, rho, sigma2) {
  lapply(.subject_rows(id, time), function(ii) {
    sigma2 * .correlation_matrix(time[ii], covariance, rho)
  })
}

.fixed_blocks <- function(covariance, id, time) {
  rows <- .subject_rows(id, time)
  if (is.matrix(covariance)) {
    blocks <- rep(list(covariance), length(rows))
  } else if (is.function(covariance)) {
    blocks <- lapply(rows, function(ii) covariance(time[ii]))
  } else if (is.list(covariance) && !is.data.frame(covariance) &&
             !anyDuplicated(names(covariance)) && setequal(names(covariance), names(rows))) {
    blocks <- covariance[names(rows)]
  } else {
    stop("Use a covariance structure, a matrix, a list named by every subject ID or a function of time.",
         call. = FALSE)
  }
  names(blocks) <- names(rows)
  factors <- lapply(names(rows), function(key) {
    v <- blocks[[key]]
    if (!is.matrix(v) || !is.numeric(v) || !all(dim(v) == length(rows[[key]])) ||
        any(!is.finite(v)) || !.symmetric_block(v)) {
      stop(sprintf("Subject %s needs a finite symmetric covariance matrix of size %d.",
                   key, length(rows[[key]])), call. = FALSE)
    }
    tryCatch(t(chol(v)), error = function(e) {
      stop(sprintf("Covariance for subject %s must be positive definite.", key), call. = FALSE)
    })
  })
  list(matrices = blocks, factors = factors, rows = rows)
}

.check_sigma2 <- function(sigma2) {
  if (!is.numeric(sigma2) || !is.null(dim(sigma2)) || length(sigma2) != 1L ||
      !is.finite(sigma2) || sigma2 <= 0) {
    stop("`sigma2` must be a positive finite variance.", call. = FALSE)
  }
}
