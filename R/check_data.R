#' Check a longitudinal data set and proposed model designs
#'
#' Inspect subject counts, treatment coding, visit schedules and design ranks
#' before fitting. Uses the data checks and basis construction in [fit_alrd()].
#'
#' @inheritParams fit_alrd
#' @param covariates Contrast predictors. The default NULL checks an
#'   intercept-only contrast. See [fit_alrd()] for supported formulas.
#' @details Structural errors such as duplicate visits, time-varying treatment,
#'   missing model values or invalid probabilities stop the check. Rank and
#'   schedule messages are advisory. Ranks are numerical QR ranks of the raw
#'   design matrices, before weighting or regularization. For the two outcome
#'   models the design is constructed jointly and evaluated within each arm.
#'   A supplied propensity score bypasses the propensity design. Only selected
#'   columns are checked. No model is fitted. This cannot establish causal
#'   identification, check whether visit attendance is informative, or certify
#'   that a model can be fitted in every validation split.
#'
#' @return An object of class `alrd_data_check` with total `subjects`
#'   and `visits`, arm counts and labels (`arms`), the range of times
#'   (`time_range`), named `visits_per_subject`, `common_schedule`,
#'   `singletons`, `pairs`, a table of `designs`, names of propensity
#'   predictors (`ps_covariates`) and advisory `messages`.
#' @seealso [alrd_diagnostics()], [make_subject_folds()], [validate_alrd()]
#' @examples
#' data("alrd_study", package = "ALRD")
#' check_alrd_data(
#'   data = alrd_study, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ month * baseline,
#'   main_covariates = ~ month * (age + baseline + prior),
#'   ps_covariates = ~ age + baseline + prior
#' )
#' @export
check_alrd_data <- function(data, id, time, treatment, outcome, covariates = NULL,
                            ps = NULL, main_covariates = covariates,
                            ps_covariates = NULL, weights = NULL) {
  auto_ps <- is.null(ps) && is.null(ps_covariates)
  d <- .direct_data(data, match.call(), parent.frame(), covariates, main_covariates,
                    ps, ps_covariates, weights, TRUE)
  first <- !duplicated(d$id)
  group <- match(d$id, d$id[first])
  counts <- stats::setNames(tabulate(group), as.character(d$id[first]))
  common <- length(unique(counts)) == 1L &&
    length(unique(d$time)) == unname(counts[1L])
  arms <- data.frame(arm = c("control", "treated"), signed = c(-1, 1),
                     label = as.character(d$data[[d$treatment_name]][
                       match(c(-1, 1), d$treatment)]),
                     subjects = tabulate(1L + (d$treatment[first] == 1), 2L),
                     visits = tabulate(1L + (d$treatment == 1), 2L))
  probe <- function(label, x) {
    data.frame(model = label, rows = nrow(x), columns = ncol(x), rank = qr(x, tol = .qr_tol(x))$rank)
  }
  rows <- rep(TRUE, nrow(d$data))
  ite <- .train_basis(d$ite_spec, d$data, rows)$matrix
  arm <- if (identical(d$ite_spec, d$main_spec)) ite else
    .train_basis(d$main_spec, d$data, rows)$matrix
  designs <- rbind(probe("contrast", ite),
                   probe("control", arm[d$treatment == -1, , drop = FALSE]),
                   probe("treated", arm[d$treatment == 1, , drop = FALSE]))
  if (is.null(ps)) {
    x <- .train_basis(d$ps_spec, d$data[first, , drop = FALSE], rows[first])$matrix
    designs <- rbind(designs, probe("propensity", x))
  }
  messages <- character()
  if (auto_ps) {
    messages <- c(messages, paste("Check the inferred baseline predictors.",
                                  "Use known probabilities in randomized trials."))
  }
  if (any(arms$subjects < 2L)) {
    messages <- c(messages, "A single subject in one arm precludes whole-subject validation.")
  }
  if (!common) {
    messages <- c(messages, "Visits differ. Compare averages on a common prediction schedule.")
  }
  if (all(counts == 1L)) {
    messages <- c(messages, "No repeated visits. A correlation cannot be estimated.")
  }
  deficient <- designs$model[designs$rank < designs$columns]
  if (length(deficient)) {
    messages <- c(messages, sprintf("Rank-deficient design in %s. Check redundant terms and support.",
                                    paste(deficient, collapse = ", ")))
  }
  if (!is.null(ps) && any(.propensity_for_received(d$ps, d$treatment) < 0.05)) {
    messages <- c(messages, "Some received probabilities are below 0.05. Inspect subject weights.")
  }
  structure(list(subjects = sum(first), visits = length(first), arms = arms,
                 time_range = range(d$time), visits_per_subject = counts,
                 common_schedule = common, singletons = sum(counts == 1L),
                 pairs = sum(choose(counts, 2)), designs = designs,
                 ps_covariates = d$ps_spec$variables, messages = messages),
            class = "alrd_data_check")
}

#' @rdname check_alrd_data
#' @param x An object returned by `check_alrd_data()`.
#' @param ... Reserved for future extensions.
#' @export
print.alrd_data_check <- function(x, ...) {
  cat(x$subjects, "subjects,", x$visits, "visits,",
      x$singletons, "subjects with one visit\n")
  cat("Visits per subject (min / median / max):",
      paste(c(min(x$visits_per_subject), stats::median(x$visits_per_subject),
              max(x$visits_per_subject)), collapse = " / "), "\n")
  cat("Common schedule:", if (x$common_schedule) "yes" else "no", "\n")
  print(x$arms, row.names = FALSE)
  print(x$designs, row.names = FALSE)
  if ("propensity" %in% x$designs$model) {
    cat("Propensity predictors:", if (length(x$ps_covariates))
      paste(x$ps_covariates, collapse = ", ") else "intercept only", "\n")
  }
  for (message in x$messages) cat("*", message, "\n")
  invisible(x)
}
