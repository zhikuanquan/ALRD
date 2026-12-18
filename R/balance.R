#' Compare baseline characteristics before and after propensity weighting
#'
#' Compare treated and control groups using one observation per subject,
#' regardless of the number of visits. Smaller absolute standardized mean
#' differences (SMDs) indicate closer agreement in the measured means.
#'
#' @param object A fitted model from [fit_alrd()].
#' @param covariates A character vector of baseline column names or an
#'   additive one-sided formula such as `~ age + baseline + prior`. Use raw
#'   column names. Each covariate must be constant within each subject.
#' @param data Optional data frame containing the fitted ID column and the
#'   requested covariates. Supply this when checking variables absent from
#'   the fitted model frame. One row per subject or repeated rows are allowed.
#'   The function matches subjects by ID and ignores additional subjects.
#'
#' @details
#' The before weights are the subject weights supplied to [fit_alrd()],
#' or one by default. The after weights divide these by the fitted probability
#' of the treatment actually received, after any clipping. The weights are
#' normalized separately within each arm. Visit counts and the working
#' covariance do not enter these summaries.
#'
#' Each SMD is the treated mean minus the control mean divided by
#' \eqn{\sqrt{(v_1 + v_{-1})/2}}{sqrt((v1 + v_control)/2)}.
#' Both comparisons use the same denominator. Each variance is the mean
#' squared deviation from the corresponding arm mean using the normalized
#' before weights, without a degrees-of-freedom correction.
#'
#' Check only variables measured before treatment. A variable may be constant
#' across visits yet measured after treatment. Balance on observed covariates
#' cannot rule out unmeasured confounding. Inspect overlap separately with
#' [plot_overlap()]. This diagnostic summarizes a completed fit. It does
#' not update the propensity model, covariance or treatment contrasts.
#'
#' @return A data frame with one row per numeric or logical variable and
#'   one indicator per observed level of a factor or character variable.
#'   `covariate` identifies the variable or level. `control_before`,
#'   `treated_before`, `control_after` and `treated_after` are arm means
#'   (proportions for indicators). `smd_before` and `smd_after` are signed
#'   standardized differences. If the pooled standard deviation is zero,
#'   both SMDs are `NA`. Compare the means directly in that case.
#' @references Austin PC, Stuart EA (2015). Moving towards best practice
#'   when using inverse probability of treatment weighting (IPTW) using the
#'   propensity score to estimate causal treatment effects in observational
#'   studies. Statistics in Medicine, 34(28), 3661--3679.
#'   \doi{10.1002/sim.6607}.
#' @seealso [alrd_diagnostics()], [estimate_ps()], [plot_overlap()]
#' @examples
#' fit <- fit_alrd(data = alrd_study, id = id, time = month,
#'                 treatment = treatment, outcome = score,
#'                 covariates = ~ month * baseline,
#'                 main_covariates = ~ month * (age + baseline + prior),
#'                 ps_covariates = ~ age + baseline + prior)
#' balance_alrd(object = fit, covariates = ~ age + baseline + prior)
#' @export
balance_alrd <- function(object, covariates, data = NULL) {
  if (!inherits(object, "alrd_fit")) stop("Supply a fit from fit_alrd().", call. = FALSE)
  s <- .diagnostic_subjects(object)
  vars <- .balance_names(if (!missing(covariates)) covariates)
  if (any(vars %in% c(object$id, object$time, object$treatment, object$outcome))) {
    stop("Exclude ID, time, treatment and outcome from baseline balance checks.",
         call. = FALSE)
  }
  id <- object$model_frame[[object$id]]
  first <- !duplicated(id)
  if (is.null(data)) data <- object$model_frame
  if (!is.data.frame(data) || anyDuplicated(names(data)) ||
      !all(c(object$id, vars) %in% names(data))) {
    stop(sprintf("Supply `data` with '%s' and all requested baseline columns.", object$id),
         call. = FALSE)
  }
  data <- as.data.frame(data)
  .check_id(data[[object$id]])
  group <- match(data[[object$id]], id[first])
  index <- match(seq_len(nrow(s)), group)
  if (anyNA(index)) stop("Include every fitted subject in `data`.", call. = FALSE)
  before <- if (is.null(object$weights)) rep(1, nrow(s)) else object$weights[first]
  summarize <- function(name) {
    x <- data[[name]]
    if (!is.null(dim(x)) || !(is.numeric(x) || is.logical(x) ||
                             is.factor(x) || is.character(x))) {
      stop(sprintf("Use an ordinary numeric, logical or categorical column for '%s'.", name),
           call. = FALSE)
    }
    if (is.factor(x)) x <- as.character(x)
    value <- x[index]
    used <- !is.na(group)
    if (anyNA(x[used]) || (is.numeric(x) && any(!is.finite(value))) ||
        any(x[used] != value[group[used]])) {
      stop(sprintf("Check '%s'. Use one finite, nonmissing baseline value per subject.", name),
           call. = FALSE)
    }
    if (name %in% names(object$model_frame) &&
        any(value[match(id, id[first])] != object$model_frame[[name]])) {
      stop(sprintf("Values of '%s' disagree with the fitted data.", name), call. = FALSE)
    }
    if (!is.character(value)) return(.balance_row(name, value, s, before))
    do.call(rbind, lapply(sort(unique(value)), function(level) {
      .balance_row(paste0(name, "=", level), value == level, s, before)
    }))
  }
  out <- do.call(rbind, lapply(vars, summarize))
  rownames(out) <- NULL
  out
}

.balance_names <- function(x) {
  invalid <- function() stop("Use baseline column names or an additive formula such as ~ age + prior.",
                             call. = FALSE)
  terms <- function(z) {
    if (is.name(z)) return(as.character(z))
    if (is.call(z) && identical(z[[1L]], quote(`+`)) && length(z) == 3L) {
      return(c(terms(z[[2L]]), terms(z[[3L]])))
    }
    invalid()
  }
  if (inherits(x, "formula") && length(x) == 2L) x <- terms(x[[2L]])
  if (!is.character(x) || !is.null(dim(x)) || !length(x) || anyNA(x) ||
      any(!nzchar(x)) || "." %in% x) invalid()
  unique(unname(x))
}

.balance_row <- function(name, x, s, before) {
  # Center before scaling to preserve small differences at large offsets.
  lo <- min(x)
  hi <- max(x)
  center <- lo / 2 + hi / 2
  x <- x - center
  scale <- max(abs(x))
  if (scale == 0) scale <- 1
  restore <- function(z) min(hi, max(lo, center + z * scale))
  moments <- function(i) {
    v <- x[i] / scale
    if (all(v == v[1L])) return(c(v[1L], v[1L], 0))
    w <- before[i] / max(before[i])
    mean0 <- stats::weighted.mean(v, w)
    mean1 <- stats::weighted.mean(v, s$weight[i] / max(s$weight[i]))
    c(mean0, mean1, stats::weighted.mean((v - mean0)^2, w))
  }
  a <- moments(s$arm == -1)
  b <- moments(s$arm == 1)
  pooled <- sqrt((a[3L] + b[3L]) / 2)
  if (pooled == 0) pooled <- NA_real_
  data.frame(covariate = name, control_before = restore(a[1L]), treated_before = restore(b[1L]),
             control_after = restore(a[2L]), treated_after = restore(b[2L]),
             smd_before = (b[1L] - a[1L]) / pooled, smd_after = (b[2L] - a[2L]) / pooled)
}
