.workflow_grid <- function(object, newdata) {
  if (!inherits(object, c("alrd_fit", "lrd_fit"))) {
    stop("Supply a fit from fit_alrd().", call. = FALSE)
  }
  if (is.null(newdata)) newdata <- object$model_frame
  if (!is.data.frame(newdata) || !nrow(newdata) || anyDuplicated(names(newdata))) {
    stop("Supply nonempty `newdata` with unique column names.", call. = FALSE)
  }
  if (!all(c(object$id, object$time) %in% names(newdata))) {
    stop(sprintf("Supply both '%s' and '%s' in the prediction grid.", object$id, object$time),
         call. = FALSE)
  }
  id <- newdata[[object$id]]
  time <- newdata[[object$time]]
  .check_id(id)
  if (!is.numeric(time) || !is.null(dim(time)) || any(!is.finite(time))) {
    stop("Use finite numeric measurement times.", call. = FALSE)
  }
  group <- match(id, unique(id))
  if (anyDuplicated(data.frame(group, time))) {
    stop("Each subject must have distinct measurement times.", call. = FALSE)
  }
  list(data = newdata, id = id, time = time, group = group, visits = tabulate(group))
}

.check_common_grid <- function(grid) {
  # With distinct times per subject, matching the union size implies equal schedules.
  if (any(grid$visits != length(unique(grid$time)))) {
    stop("Supply a common prediction grid with the same times for every subject.",
         call. = FALSE)
  }
}

#' Apply a baseline treatment rule to predicted contrasts
#'
#' Compare each subject's average predicted improvement over control with a
#' prespecified threshold. Summarize the resulting groups descriptively.
#'
#' @param object A fit from [fit_alrd()].
#' @param newdata Data frame containing the original ID and numeric time
#'   columns and the ITE predictors, with one row per profile and visit.
#'   NULL uses the training rows. Outcomes and assignments are unnecessary.
#' @param direction Choose `"higher"` when larger outcomes are preferable
#'   or `"lower"` when smaller outcomes are preferable.
#' @param threshold Nonnegative improvement over control required to favor
#'   treatment, in outcome units. The default is zero.
#' @param tolerance Nonnegative half-width of the tie interval, in outcome
#'   units. Zero treats exact equality as a tie.
#' @param require_common Require identical visit times for every profile.
#'   Set to FALSE only to compare averages over profile-specific schedules.
#'
#' @details
#' Visits receive equal weight regardless of spacing. The contrast is always
#' treated minus control. Predicted benefit equals the contrast's average for
#' `"higher"` and its negative for `"lower"`. Treatment is favored above
#' `threshold + tolerance` and control below `threshold - tolerance`.
#' Values on or between the boundaries yield a tie.
#'
#' The rule concerns one baseline assignment. Use a planned schedule and
#' predictors available at assignment. Different schedules can change the rule
#' even for otherwise identical profiles. Each profile contributes once to
#' the summaries, regardless of fitting weights. Group differences reflect
#' selection on predictions. They provide no test of effect modification or
#' estimate of the rule's performance on independent data.
#'
#' @return `recommend_treatment()` returns a data frame in order of first ID
#'   appearance with `id`, `visits`, `average_ite`, `benefit`, `recommendation`
#'   (control, tie or treated), `recommended_signed` (-1 for control and 1
#'   for treated) and `recommended_arm` in the training data's coding.
#'   Both arm columns are missing for ties. See [fit_alrd()] for the mapping.
#'   `summarize_subgroups()` returns one row per recommendation with counts,
#'   proportions, the mean, median, minimum and maximum of `average_ite`, and
#'   mean benefit. Empty groups have missing contrast and benefit summaries.
#' @seealso [predict_ite()], [plot_ite()], [alrd_diagnostics()]
#' @examples
#' data("alrd_study", package = "ALRD")
#' fit <- fit_alrd(
#'   data = alrd_study, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ month * baseline,
#'   main_covariates = ~ month * (age + baseline + prior),
#'   ps_covariates = ~ age + baseline + prior,
#'   covariance = "exchangeable"
#' )
#' profiles <- expand.grid(id = c("A", "B"), month = c(3, 6, 9, 12))
#' profiles$baseline <- ifelse(profiles$id == "A", 40, 65)
#' recommend_treatment(object = fit, newdata = profiles,
#'                     direction = "higher", threshold = 0.5)
#' summarize_subgroups(object = fit, newdata = profiles,
#'                     direction = "higher", threshold = 0.5)
#' @export
recommend_treatment <- function(object, newdata = NULL, direction = c("higher", "lower"),
                                threshold = 0, tolerance = 0, require_common = TRUE) {
  direction <- match.arg(direction)
  for (value in list(threshold, tolerance)) {
    if (!is.numeric(value) || length(value) != 1L || !is.null(dim(value)) ||
        !is.finite(value) || value < 0) {
      stop("`threshold` and `tolerance` must be finite nonnegative numbers.", call. = FALSE)
    }
  }
  if (!is.logical(require_common) || length(require_common) != 1L || is.na(require_common)) {
    stop("`require_common` must be TRUE or FALSE.", call. = FALSE)
  }
  grid <- .workflow_grid(object, newdata)
  if (require_common) .check_common_grid(grid)
  average <- unname(predict_ite(object, grid$data, type = "average"))
  if (any(!is.finite(average))) stop("Nonfinite average contrast.", call. = FALSE)
  benefit <- if (direction == "higher") average else -average
  decision <- (benefit > threshold + tolerance) - (benefit < threshold - tolerance)
  recommendation <- c("control", "tie", "treated")[decision + 2L]
  decision[decision == 0L] <- NA_integer_
  arms <- object$treatment_levels
  if (is.null(arms)) {
    observed <- object$model_frame[[object$treatment]]
    arms <- observed[match(c(-1, 1), .signed_treatment(observed))]
  }
  data.frame(id = unique(grid$id), visits = grid$visits, average_ite = average,
             benefit = benefit, recommendation = recommendation, recommended_signed = decision,
             recommended_arm = arms[match(decision, c(-1L, 1L))], row.names = NULL)
}

#' @rdname recommend_treatment
#' @export
summarize_subgroups <- function(object, newdata = NULL, direction = c("higher", "lower"),
                                threshold = 0, tolerance = 0, require_common = TRUE) {
  d <- recommend_treatment(object, newdata, match.arg(direction), threshold, tolerance,
                           require_common)
  group <- function(label) {
    keep <- d$recommendation == label
    x <- d$average_ite[keep]
    n <- length(x)
    data.frame(recommendation = label, n = n, proportion = n / nrow(d),
               mean_ite = if (n) mean(x) else NA_real_,
               median_ite = stats::median(x),
               min_ite = if (n) min(x) else NA_real_,
               max_ite = if (n) max(x) else NA_real_,
               mean_benefit = if (n) mean(d$benefit[keep]) else NA_real_)
  }
  rbind(group("control"), group("tie"), group("treated"))
}

# A profile label can be wider than the plotting region in a small panel.
.workflow_legend <- function(position, ...) {
  if (is.null(position)) return(invisible(NULL))
  key <- graphics::legend(position, ..., plot = FALSE, bty = "n")
  width <- abs(diff(graphics::par("usr")[1:2]))
  size <- min(1, 0.95 * width / abs(key$rect$w))
  graphics::legend(position, ..., cex = size, bty = "n")
}

#' Plot predicted contrast profiles or propensity score distributions
#'
#' Inspect individual trajectories, the distribution of predicted contrasts
#' at each visit, or overlap between the observed assignment arms.
#'
#' @inheritParams recommend_treatment
#' @param type `"auto"` draws profiles for up to eight IDs and a summary for
#'   larger groups. Use `"profiles"` with up to eight IDs on any schedules.
#'   Use `"summary"` with a common schedule to show visit medians and
#'   interquartile ranges across profiles.
#' @param raw If TRUE, plot internally estimated probabilities before clipping.
#'   The default uses the probabilities supplied to or estimated by the fit,
#'   after any clipping.
#' @param legend Position keyword for `graphics::legend()` or NULL to omit.
#' @param main,xlab,ylab Plot title and axis labels.
#' @param ... Graphical arguments for the base plot frame, such as `xlim` and
#'   `ylim`.
#'
#' @details
#' Contrasts are treated minus control. Lines join the supplied visits.
#' Use short, anonymized IDs as profile labels when sharing a figure.
#' The interquartile range describes variation between profiles at a visit.
#' It gives no measure of estimation uncertainty.
#'
#' `plot_overlap()` displays empirical cumulative distributions of the
#' treated-arm probability, with one observation per subject in each subject's
#' assigned arm. Coincident curves can arise with a common randomization
#' probability. Clipping can obscure poor overlap. Inspect the raw probabilities
#' where available and check [alrd_diagnostics()] for influential weights.
#'
#' @return Invisibly, the plotted data frame. Profiles give `id`, `time` and
#'   `ite` in input order. Summaries give `time`, `q25`, `median` and `q75`
#'   in time order. Overlap gives `id`, signed observed `arm` and `ps` in order
#'   of first subject appearance.
#' @seealso [recommend_treatment()], [predict_ite()], [balance_alrd()]
#' @examples
#' data("alrd_study", package = "ALRD")
#' fit <- fit_alrd(
#'   data = alrd_study, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ month * baseline,
#'   main_covariates = ~ month * (age + baseline + prior),
#'   ps_covariates = ~ age + baseline + prior,
#'   covariance = "exchangeable"
#' )
#' profiles <- expand.grid(id = c("A", "B"), month = c(3, 6, 9, 12))
#' profiles$baseline <- ifelse(profiles$id == "A", 40, 65)
#' plot_ite(object = fit, newdata = profiles)
#' plot_ite(object = fit, type = "summary")
#' plot_overlap(object = fit, raw = TRUE)
#' @export
plot_ite <- function(object, newdata = NULL, type = c("auto", "profiles", "summary"),
                     legend = "top", main = "Predicted treatment contrasts",
                     xlab = object$time, ylab = "Treated minus control", ...) {
  type <- match.arg(type)
  grid <- .workflow_grid(object, newdata)
  n <- length(grid$visits)
  if (type == "auto") type <- if (n <= 8L) "profiles" else "summary"
  if (type == "summary") .check_common_grid(grid)
  if (type == "profiles" && n > 8L) {
    stop("Choose up to eight IDs for profiles or use a summary on a common grid.",
         call. = FALSE)
  }
  ite <- predict_ite(object, grid$data)
  times <- sort(unique(grid$time))
  if (type == "summary") {
    groups <- split(ite, match(grid$time, times))
    q <- vapply(groups, stats::quantile, numeric(3), probs = c(0.25, 0.5, 0.75),
                names = FALSE)
    out <- data.frame(time = times, q25 = q[1, ], median = q[2, ], q75 = q[3, ],
                      row.names = NULL)
    limits <- range(0, q)
  } else {
    out <- data.frame(id = grid$id, time = grid$time, ite = ite, row.names = NULL)
    limits <- range(0, ite)
  }
  if (identical(legend, "top")) limits[2] <- limits[2] + 0.25 * diff(limits)
  # Label short schedules at the actual visits unless the caller controls the axis.
  axes <- names(match.call(expand.dots = FALSE)$...)
  if (length(times) <= 8L && !any(axes %in% c("axes", "xaxt", "xaxp", "xlim", "log"))) {
    graphics::plot(range(times), limits, type = "n", main = main, xlab = xlab,
                   ylab = ylab, xaxt = "n", ...)
    graphics::axis(1, at = times)
  } else {
    graphics::plot(range(times), limits, type = "n", main = main, xlab = xlab,
                   ylab = ylab, ...)
  }
  graphics::abline(h = 0, lty = 3, col = "grey50")
  if (type == "summary") {
    cols <- c("#00527C", "#80C3CD")
    graphics::segments(times, out$q25, times, out$q75, col = cols[2], lwd = 5)
    graphics::lines(times, out$median, type = "o", pch = 16, col = cols[1], lwd = 2)
    .workflow_legend(legend, c("Median", "Interquartile range"), col = cols,
                     lwd = c(2, 5), pch = c(16, NA), horiz = TRUE)
  } else {
    cols <- c("#006DA9", "#BE4B00", "#007E64", "#AA4985", "#453995", "#946600",
              "#238CA6", "#393939")
    pch <- c(16, 17, 15, 18, 3, 4, 8, 7)
    rows <- .subject_rows(grid$group, grid$time)
    for (i in seq_along(rows)) {
      r <- rows[[i]]
      graphics::lines(out$time[r], out$ite[r], type = "o", col = cols[i],
                      pch = pch[i], lwd = 2)
    }
    .workflow_legend(legend, as.character(unique(out$id)), col = cols, pch = pch,
                     lwd = 2, ncol = min(n, 4L))
  }
  invisible(out)
}

#' @rdname plot_ite
#' @export
plot_overlap <- function(object, raw = FALSE, legend = "bottomright",
                         main = if (raw) "Overlap before clipping" else "Propensity score overlap",
                         xlab = "Probability of treatment", ylab = "Cumulative proportion", ...) {
  if (!is.logical(raw) || length(raw) != 1L || is.na(raw)) {
    stop("`raw` must be TRUE or FALSE.", call. = FALSE)
  }
  s <- .diagnostic_subjects(object)
  if (raw) {
    ps <- object$ps_model$raw_scores
    if (length(ps) != nrow(s) || any(!is.finite(ps)) || any(ps < 0 | ps > 1)) {
      stop("Raw scores require valid internally estimated propensities.", call. = FALSE)
    }
    s$ps <- ps
  }
  graphics::plot(0:1, 0:1, type = "n", main = main, xlab = xlab, ylab = ylab, ...)
  cols <- c("#006DA9", "#BE4B00")
  groups <- split(s$ps, s$arm)
  for (i in seq_along(groups)) {
    p <- sort(groups[[i]])
    graphics::lines(c(0, p, 1), c(0, seq_along(p) / length(p), 1),
                    type = "s", col = cols[i], lty = i, lwd = 2)
  }
  labs <- sprintf("%s (n = %d)", c("Control", "Treated"), lengths(groups))
  .workflow_legend(legend, labs, col = cols, lty = 1:2, lwd = 2)
  id <- unique(object$model_frame[[object$id]])
  invisible(data.frame(id = id, arm = s$arm, ps = s$ps, row.names = NULL))
}
