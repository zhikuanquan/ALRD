# A baseline treatment, score and weight contribute once per person even
# when follow-up is unbalanced or rows are interleaved.
.diagnostic_subjects <- function(object) {
  if (!inherits(object, c("alrd_fit", "lrd_fit"))) {
    stop("Supply a fit from fit_alrd().", call. = FALSE)
  }
  data <- object$model_frame
  id <- data[[object$id]]
  assignment <- data[[object$treatment]]
  arm <- if (is.null(object$treatment_levels)) .signed_treatment(assignment) else
    c(-1, 1)[match(assignment, object$treatment_levels)]
  ps <- object$propensity_scores
  weight <- object$weights
  if (is.null(weight)) weight <- rep(1, length(id))
  group <- match(id, unique(id))
  first <- !duplicated(id)
  if (!length(id) || anyNA(id) || length(arm) != length(id) || anyNA(arm) ||
      length(unique(arm)) != 2L || length(ps) != length(id) ||
      any(!is.finite(ps)) || any(ps <= 0 | ps >= 1) ||
      length(weight) != length(id) || any(!is.finite(weight)) || any(weight <= 0) ||
      any(arm != arm[first][group] | ps != ps[first][group] |
          weight != weight[first][group])) {
    stop("Diagnostics require a valid baseline treatment, probability and weight per subject.",
         call. = FALSE)
  }
  received <- .propensity_for_received(ps[first], arm[first])
  w <- weight[first] / received
  if (any(!is.finite(w))) stop("Subject weights must be finite.", call. = FALSE)
  data.frame(arm = arm[first], visits = tabulate(group), ps = ps[first],
             received = received, weight = w)
}

#' Inspect subject overlap, weighting and the fitted model
#'
#' Summarize the observed treatment arms, visit schedules, propensity scores
#' and working covariance. These checks describe the analysis sample. They
#' cannot establish exchangeability, positivity or causal identification.
#'
#' @param object A fit from [fit_alrd()].
#' @param x A fitted object for plotting, or the result of `summary()` for
#'   printing.
#' @param digits Significant digits for summary output.
#' @param max_terms Maximum number of selected design columns to print.
#'   Use `coef(object)` for all coefficients, including zeros.
#' @param which Plot treatment probabilities by observed arm (`"overlap"`),
#'   held-out loss by penalty (`"cv"`), or visit-level residuals against
#'   fitted treatment contributions (`"residuals"`).
#' @param ... Graphical arguments passed to the base plot or boxplot.
#'   Other methods ignore additional arguments.
#'
#' @details
#' For subject weights \eqn{w_i = a_i/\hat\pi_{T_i,i}}{w_i = a_i / pi_received_i},
#' the effective sample size (ESS) is
#' \eqn{(\sum_i w_i)^2 / \sum_i w_i^2}{sum(w)^2 / sum(w^2)}.
#' This describes concentration of the scalar loss weights. It excludes
#' within-subject covariance and visit counts. The overlap interval intersects
#' the two empirical ranges of the treated-arm scores used in fitting.
#' Clipping may conceal poor overlap. A received probability below 0.05 or
#' ESS below half the corresponding subject count triggers a descriptive
#' prompt to inspect weights. Neither threshold is a statistical test.
#'
#' The validation plot shows mean held-out subject loss and one standard error
#' on either side, with the chosen penalty marked. Automatic paths are labeled
#' on the full-sample penalty scale. The plot requires a tuned fit.
#'
#' @return `alrd_diagnostics()` returns a list with subject and visit counts,
#'   `visits_per_subject` (minimum, median, maximum), `by_arm` (overall and
#'   arm-specific scores, weights and ESS), `overlap`, `n_clipped`, `covariance`,
#'   `rank_deficient` and `messages`. Rank checks refer to unpenalized designs
#'   or the selected refit. NA indicates an unavailable check.
#'   `summary()` includes the diagnostics and all contrast coefficients.
#'   `coef()` returns the named ITE coefficients. `fitted()` returns the signed
#'   treatment contribution, and `residuals()` subtracts that contribution and
#'   the augmentation from the outcome. Both use the input visit order.
#'   `nobs()` counts independent subjects. Plot and print return `x` invisibly.
#' @seealso [predict_ite()], [plot_overlap()], [balance_alrd()]
#' @examples
#' data("alrd_study", package = "ALRD")
#' fit <- fit_alrd(
#'   data = alrd_study, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ month * baseline,
#'   main_covariates = ~ month * (age + baseline + prior),
#'   ps_covariates = ~ age + baseline + prior,
#'   covariance = "exchangeable"
#' )
#' summary(fit)
#' alrd_diagnostics(object = fit)$by_arm
#' nobs(fit)
#' head(fitted(fit))
#' plot(fit, which = "overlap")
#' @importFrom stats coef fitted residuals nobs
#' @export
alrd_diagnostics <- function(object) {
  s <- .diagnostic_subjects(object)
  control <- s$arm == -1
  group_stats <- function(group, label) {
    # Rescaling prevents overflow when squaring large weights.
    w <- group$weight / max(group$weight)
    data.frame(arm = label, subjects = nrow(group), visits = sum(group$visits),
               ps_min = min(group$ps), ps_max = max(group$ps),
               min_received = min(group$received), max_weight = max(group$weight),
               ess = sum(w)^2 / sum(w^2))
  }
  by_arm <- rbind(group_stats(s, "overall"), group_stats(s[control, ], "control"),
                  group_stats(s[!control, ], "treated"))
  lower <- max(by_arm$ps_min)
  upper <- min(by_arm$ps_max)
  overlap <- list(lower = lower, upper = upper, disjoint = lower > upper,
                  outside = sum(s$ps < lower | s$ps > upper))
  raw <- object$ps_model$raw_scores
  clipped <- if (is.null(object$ps_model)) 0L else NA_integer_
  if (length(raw) == nrow(s) && all(is.finite(raw))) {
    limits <- object$ps_model$trim
    clipped <- if (length(limits) == 2L) sum(raw < limits[1] | raw > limits[2]) else sum(raw != s$ps)
  }
  covariance <- list(structure = object$covariance, rho = object$rho, sigma2 = object$sigma2,
                     estimated = isTRUE(object$rho_estimation$estimated),
                     fallback = isTRUE(object$rho_estimation$fallback))

  deficient <- function(fit) {
    if (!is.list(fit) || length(fit$rank) != 1L || is.null(fit$coefficients)) return(NA)
    fit$rank < length(fit$coefficients)
  }
  ite <- if (identical(object$penalty, "none")) object else object$refit_model
  rank_deficient <- c(ite = deficient(ite),
                      control = deficient(object$main_model$control),
                      treated = deficient(object$main_model$treated))
  messages <- character()
  if (overlap$disjoint) {
    messages <- c(messages, "Propensity ranges are disjoint. Review support in both arms.")
  }
  if (isTRUE(clipped > 0)) {
    messages <- c(messages, sprintf("Clipped %d scores. Check raw scores and sensitivity to trimming.", clipped))
  }
  if (inherits(object$ps_model$model, "glm") && identical(object$ps_model$model$converged, FALSE)) {
    messages <- c(messages, "The propensity model did not converge. Review the assignment model.")
  }
  if (min(s$received) < 0.05 || any(by_arm$ess < by_arm$subjects / 2)) {
    messages <- c(messages, "Inspect low received probabilities and influential subject weights.")
  }
  if (covariance$fallback) {
    messages <- c(messages, "Working correlation used a fallback. Check repeated visits and arm residuals.")
  }
  if (any(rank_deficient, na.rm = TRUE)) {
    labels <- paste(names(rank_deficient)[which(rank_deficient)], collapse = ", ")
    messages <- c(messages, sprintf("Check redundant or unsupported predictors in these designs (%s).", labels))
  }
  list(n_subjects = nrow(s), n_visits = sum(s$visits),
       visits_per_subject = c(min = min(s$visits), median = stats::median(s$visits),
                              max = max(s$visits)),
       by_arm = by_arm, overlap = overlap, n_clipped = clipped, covariance = covariance,
       rank_deficient = rank_deficient, messages = messages)
}

#' @rdname alrd_diagnostics
#' @export
summary.alrd_fit <- function(object, ...) {
  method <- if (inherits(object, "alrd_fit")) "ALRD" else "LRD"
  out <- list(method = method, coefficients = object$coefficients,
              selected_terms = object$selected_terms, penalty = object$penalty,
              lambda = object$lambda, lambda_rule = object$lambda_rule,
              nfolds = object$nfolds, refit = isTRUE(object$refit),
              main_method = object$main_method, ps_method = object$ps_method,
              empirical_loss = object$empirical_loss,
              diagnostics = alrd_diagnostics(object))
  class(out) <- if (method == "ALRD") "summary.alrd_fit" else "summary.lrd_fit"
  out
}

#' @rdname alrd_diagnostics
#' @export
summary.lrd_fit <- function(object, ...) summary.alrd_fit(object)

#' @rdname alrd_diagnostics
#' @export
print.summary.alrd_fit <- function(x, digits = 4L, max_terms = 12L, ...) {
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits < 1 || digits > 22 || digits != floor(digits)) {
    stop("`digits` must be an integer from 1 to 22.", call. = FALSE)
  }
  if (!is.numeric(max_terms) || length(max_terms) != 1L || !is.finite(max_terms) ||
      max_terms < 0 || max_terms != floor(max_terms)) {
    stop("`max_terms` must be a nonnegative integer.", call. = FALSE)
  }
  d <- x$diagnostics
  v <- d$covariance
  cat(sprintf("%s fit with %d subjects and %d visits\n", x$method, d$n_subjects, d$n_visits))
  if (!is.null(x$ps_method)) cat("  Propensity model  ", x$ps_method, "\n")
  if (!is.null(x$main_method)) cat("  Arm models        ", x$main_method, "\n")
  cat("  Covariance        ", v$structure)
  if (!identical(v$structure, "custom")) {
    cat("   rho =", signif(v$rho, digits), "  variance =", signif(v$sigma2, digits))
  }
  cat("\n  ITE penalty       ", x$penalty)
  if (!is.null(x$lambda)) {
    cat("   lambda =", signif(x$lambda, digits))
    if (isTRUE(x$nfolds > 0)) cat("  ", x$nfolds, "folds", x$lambda_rule)
    if (x$refit) cat("   unpenalized refit")
  }
  cat("\n  Empirical loss    ", signif(x$empirical_loss, digits), "\n\n")
  print(d$by_arm, digits = digits, row.names = FALSE)
  terms <- x$selected_terms
  if (is.null(terms)) terms <- names(x$coefficients)
  shown <- utils::head(terms, max_terms)
  if (length(shown)) {
    cat("\nTreatment contrast coefficients\n")
    print(cbind(Estimate = x$coefficients[shown]), digits = digits)
  }
  if (length(shown) < length(terms)) {
    cat(sprintf("  %d more terms. Use coef() for the full vector.\n", length(terms) - length(shown)))
  }
  if (length(d$messages)) cat("\n", paste(d$messages, collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' @rdname alrd_diagnostics
#' @export
print.summary.lrd_fit <- function(x, digits = 4L, max_terms = 12L, ...) {
  print.summary.alrd_fit(x, digits, max_terms, ...)
}

#' @rdname alrd_diagnostics
#' @export
coef.alrd_fit <- function(object, ...) object$coefficients

#' @rdname alrd_diagnostics
#' @export
coef.lrd_fit <- function(object, ...) object$coefficients

#' @rdname alrd_diagnostics
#' @export
fitted.alrd_fit <- function(object, ...) object$fitted.values

#' @rdname alrd_diagnostics
#' @export
fitted.lrd_fit <- function(object, ...) object$fitted.values

#' @rdname alrd_diagnostics
#' @export
residuals.alrd_fit <- function(object, ...) object$residuals

#' @rdname alrd_diagnostics
#' @export
residuals.lrd_fit <- function(object, ...) object$residuals

#' @rdname alrd_diagnostics
#' @export
nobs.alrd_fit <- function(object, ...) length(unique(object$model_frame[[object$id]]))

#' @rdname alrd_diagnostics
#' @export
nobs.lrd_fit <- function(object, ...) nobs.alrd_fit(object)

#' @rdname alrd_diagnostics
#' @export
plot.alrd_fit <- function(x, which = c("overlap", "cv", "residuals"), ...) {
  which <- match.arg(which)
  args <- list(...)
  if (which == "overlap") {
    s <- .diagnostic_subjects(x)
    scores <- list(Control = s$ps[s$arm == -1], Treated = s$ps[s$arm == 1])
    defaults <- list(x = scores, ylim = c(0, 1), col = c("#90BCD1", "#F1BB7A"),
                     ylab = "Probability of treatment", main = "Subject propensity scores")
    do.call(graphics::boxplot, utils::modifyList(defaults, args))
  } else if (which == "cv") {
    cv <- x$cv_model
    if (is.null(cv) || !length(cv$lambda)) {
      stop("The CV plot requires a penalty tuned by cross-validation.", call. = FALSE)
    }
    if (length(x$lambda) != 1L || length(cv$cvm) != length(cv$lambda) ||
        length(cv$cvsd) != length(cv$lambda) ||
        any(!is.finite(c(cv$lambda, cv$cvm, cv$cvsd, x$lambda))) || any(cv$cvsd < 0)) {
      stop("Expected finite penalties, mean losses and standard errors.", call. = FALSE)
    }
    lower <- cv$cvm - cv$cvsd
    upper <- cv$cvm + cv$cvsd
    defaults <- list(x = cv$lambda, y = cv$cvm, ylim = range(lower, upper),
                     log = if (all(cv$lambda > 0)) "x" else "", type = "b", pch = 16,
                     col = "#1C627C", xlab = "Lambda (full-sample scale)",
                     ylab = "Mean held-out subject loss", main = "Penalty selection")
    do.call(graphics::plot, utils::modifyList(defaults, args))
    graphics::segments(cv$lambda, lower, cv$lambda, upper, col = "#1C627C66")
    graphics::abline(v = x$lambda, col = "#B3481D", lty = 2, lwd = 2)
  } else {
    if (!length(x$residuals) || length(x$residuals) != length(x$fitted.values) ||
        any(!is.finite(c(x$fitted.values, x$residuals)))) {
      stop("Expected finite fitted treatment contributions and residuals.", call. = FALSE)
    }
    defaults <- list(x = x$fitted.values, y = x$residuals, pch = 16, col = "#1C627C88",
                     xlab = "Fitted treatment contribution", ylab = "Residual",
                     main = "Visit-level residuals")
    do.call(graphics::plot, utils::modifyList(defaults, args))
    graphics::abline(h = 0, col = "#B3481D", lty = 2)
  }
  invisible(x)
}

#' @rdname alrd_diagnostics
#' @export
plot.lrd_fit <- function(x, which = c("overlap", "cv", "residuals"), ...) {
  plot.alrd_fit(x, match.arg(which), ...)
}
