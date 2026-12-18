#' Validate and compare treatment contrasts on held-out subjects
#'
#' Refit one procedure with `validate_alrd()` or compare several with
#' `compare_alrd()`. Each subject is held out once per repetition. All models
#' use the same outer folds, evaluation rule and split-specific seeds.
#'
#' @inheritParams fit_alrd
#' @param covariates Common ITE predictors. NULL gives an intercept only.
#' @param models Named list of ALRD argument lists. Each inherits the common
#'   fitting arguments. Override individual arguments by name, for example
#'   `list(covariates = ~ month)`.
#'   The data, four column roles, seed and fold assignments are shared.
#' @param ... Named arguments to [fit_alrd()], including
#'   `nfolds` for inner tuning, `penalty`, `main_covariates`, `main_method`,
#'   `ps_method` or `covariance`. For printing, arguments to `print.data.frame()`.
#' @param ps Known treated-arm probabilities, as in [fit_alrd()]. Used for
#'   both fitting and scoring by default. For equal randomization use 0.5.
#' @param ps_covariates Alternative to `ps`. Specify baseline predictors for
#'   propensity estimation, or `~ 1` for an intercept alone. When scoring
#'   observed outcomes, supply exactly one of `ps` and `ps_covariates`.
#' @param truth Optional bare name or string identifying the column of true
#'   visit-specific treatment contrasts in a simulation. Removed before fitting.
#' @param outer_folds Number of stratified outer folds, as in [make_subject_folds()].
#' @param repeats Positive integer number of outer partitions. Defaults to
#'   the number of columns of a supplied fold matrix, otherwise one.
#' @param foldid Optional outer fold assignments in the format returned by
#'   [make_subject_folds()] or a vector named by subject ID. For repetitions,
#'   supply a matrix with a partition per column and the same number of folds
#'   in each. Overrides `outer_folds`. Inner folds are generated separately.
#' @param seed Optional integer. A supplied seed preserves the caller's random
#'   number state and reproduces the split-specific seeds when reusing folds.
#' @param x A validation result.
#'
#' @details
#' Every outer training set runs the entire fitting procedure, including any
#' inner penalty selection and refit. Supply only prespecified external
#' probabilities, weights, features and covariance blocks. These inputs are
#' subset by subject and treated as fixed. Learn transformations from training
#' data using the formula or learner interfaces. Callbacks must avoid referring
#' to full-sample data. Keep all copies of simulation truth out of predictors.
#'
#' With `truth`, the loss (PE) is the mean over subjects of the sum over
#' observed visits of squared contrast errors. ACC is the fraction of subjects
#' whose predicted and true visit averages have equal signs, with zero a
#' separate category. SCC is the Spearman correlation of those averages,
#' undefined (NA) if either is constant.
#'
#' Otherwise the common inverse probability weighted (IPW) score is
#' \deqn{\frac{1}{n}\sum_i\frac{\sum_j(Y_{ij}-T_i\widehat f_{ij}/2)^2}
#' {\widehat\pi_{T_i,i}}.}{
#' mean over subjects of sum_j (Y_ij - T_i * f_ij / 2)^2 / pi_received_i.}
#' Here treatment is signed and the denominator is the probability of the
#' received treatment. For scoring, use known probabilities or a logistic
#' model fitted to one row per outer training subject with `ps_covariates`,
#' clipping its predictions to `[0.01, 0.99]`. In a candidate, specifying
#' either `ps` or `ps_covariates` replaces the common pair for fitting alone.
#' When only some candidates estimate scores with a custom learner, supply
#' `ps_method` inside those candidates so fixed-score fits do not inherit it.
#' Candidate weights, covariance, augmentation, propensity learners and
#' clipping settings never change the scoring rule.
#'
#' Lower loss is preferable. Longer observed trajectories contribute more
#' terms to either score. IPW loss includes outcome variation and depends on
#' the assignment model and overlap. It does not directly measure ITE error.
#' Treat comparisons as descriptive. Repeated partitions reuse subjects.
#' Selecting a model on these scores and reporting its minimum as test
#' performance can be optimistic. Use independent test data to assess a winner.
#'
#' @return An `alrd_validation` list with components
#'   \describe{
#'     \item{\code{criterion}}{Either "PE" or "IPW".}
#'     \item{\code{summary}, \code{by_repeat}}{Mean scores across repetitions and scores
#'       per repetition. Each includes the model, loss, difference in loss
#'       (`delta`) from the first model and, with truth, ACC and SCC. An
#'       undefined SCC in any repetition yields NA in the summary.}
#'     \item{\code{predictions}, \code{subject_loss}}{Arrays indexed by row (or subject
#'       in order of first appearance), model and repetition.}
#'     \item{\code{foldid}, \code{propensity_scores}}{Row-by-repetition matrices of outer
#'       fold IDs and treated probabilities for scoring (NULL with truth).}
#'     \item{\code{fold_info}}{Training and test subject counts, inner seed and
#'       number of ITE tuning folds, nuisance methods, fitted penalty and
#'       working covariance by model and outer split.}
#'   }
#' @seealso [fit_alrd()], [make_subject_folds()]
#' @examples
#' data("alrd_study", package = "ALRD")
#' result <- validate_alrd(
#'   data = alrd_study, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ month * baseline,
#'   main_covariates = ~ month * (age + baseline + prior),
#'   ps_covariates = ~ age + baseline + prior,
#'   outer_folds = 3, seed = 10
#' )
#' print(result)
#' models <- list(independent = list(), correlated = list(covariance = "exchangeable"))
#' comparison <- compare_alrd(
#'   data = alrd_study, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ month * baseline,
#'   main_covariates = ~ month * (age + baseline + prior),
#'   ps_covariates = ~ age + baseline + prior,
#'   models = models, foldid = result$foldid, seed = 10
#' )
#' comparison$summary
#' head(comparison$predictions[, "correlated", 1])
#' @export
validate_alrd <- function(data, id, time, treatment, outcome, covariates = NULL, ...,
                          ps = NULL, ps_covariates = NULL,
                          truth = NULL, outer_folds = 5L, repeats = 1L,
                          foldid = NULL, seed = NULL) {
  models <- list(alrd = list())
  .validate_procedures(match.call(), parent.frame(), data, covariates, models, list(...),
                       ps, ps_covariates, outer_folds, repeats, foldid, seed)
}

#' @rdname validate_alrd
#' @export
compare_alrd <- function(data, id, time, treatment, outcome, covariates = NULL, models,
                         ..., ps = NULL, ps_covariates = NULL, truth = NULL,
                         outer_folds = 5L, repeats = 1L, foldid = NULL, seed = NULL) {
  if (missing(models)) stop("Supply a named list of `models`.", call. = FALSE)
  .validate_procedures(match.call(), parent.frame(), data, covariates, models, list(...),
                       ps, ps_covariates, outer_folds, repeats, foldid, seed)
}

#' @rdname validate_alrd
#' @export
print.alrd_validation <- function(x, ...) {
  nr <- ncol(x$foldid)
  cat(sprintf("Held-out %s loss for %d subjects over %d %s\n",
              x$criterion, dim(x$subject_loss)[1L], nr,
              if (nr == 1L) "partition" else "partitions"))
  print(x$summary, ...)
  invisible(x)
}

.validation_models <- function(models, common, d) {
  named <- function(x) {
    is.list(x) && !is.data.frame(x) && (!length(x) ||
      (!is.null(names(x)) && !anyNA(names(x)) && all(nzchar(trimws(names(x)))) &&
         !anyDuplicated(names(x))))
  }
  if (!length(models) || !named(models)) {
    stop("Supply a nonempty list of `models` with distinct names.", call. = FALSE)
  }
  allowed <- setdiff(names(formals(fit_alrd)),
                     c("data", "id", "time", "treatment", "outcome", "seed", "foldid"))
  check <- function(x, permitted, label) {
    if (!named(x)) stop(sprintf("Use a list of uniquely named arguments in %s.", label),
                        call. = FALSE)
    if ("method" %in% names(x)) {
      stop("Remove `method`. Validation now compares fit_alrd() specifications only.",
           call. = FALSE)
    }
    bad <- setdiff(names(x), permitted)
    if (length(bad)) {
      stop(sprintf("Unsupported fitting argument(s) in %s: %s.",
                   label, paste(bad, collapse = ", ")), call. = FALSE)
    }
  }
  check(common, allowed, "`...`")
  for (key in names(models)) {
    model <- models[[key]]
    check(model, allowed, key)
    args <- common
    if (any(c("ps", "ps_covariates") %in% names(model))) {
      args[c("ps", "ps_covariates")] <- list(NULL, NULL)
    }
    args[names(model)] <- model
    if (!is.null(args[["ps"]])) {
      if (!is.null(args[["ps_covariates"]]) || is.function(args[["ps_method"]])) {
        stop(sprintf("For %s, omit `ps` when estimating propensities.", key), call. = FALSE)
      }
      args$ps <- .check_propensity(.subject_values(args$ps, d$id, "ps"),
                                   d$treatment, length(d$id))
    }
    if (!is.null(args[["weights"]])) {
      args$weights <- .subject_values(args$weights, d$id, "weights")
    }
    blocks <- args[["covariance"]]
    if (is.list(blocks) && (is.data.frame(blocks) || anyDuplicated(names(blocks)) ||
        !setequal(names(blocks), as.character(unique(d$id))))) {
      stop(sprintf("Name each subject exactly once in `covariance` for %s.", key),
           call. = FALSE)
    }
    models[[key]] <- args
  }
  models
}

.validation_folds <- function(d, outer_folds, repeats, foldid) {
  if (!is.numeric(repeats) || length(repeats) != 1L || !is.finite(repeats) ||
      repeats < 1 || repeats > .Machine$integer.max || repeats != trunc(repeats)) {
    stop("Use a positive integer for `repeats`.", call. = FALSE)
  }
  if (!is.null(foldid)) {
    if (is.numeric(foldid) && is.null(dim(foldid))) foldid <- cbind(foldid)
    if (!is.matrix(foldid) || !is.numeric(foldid) || ncol(foldid) != repeats) {
      stop("Provide one numeric `foldid` column per repetition.", call. = FALSE)
    }
  }
  folds <- vapply(seq_len(repeats), function(r) {
    if (is.null(foldid)) .cluster_fold_id(d$id, d$treatment, outer_folds, NULL)
    else .check_folds(foldid[, r], d$id, d$treatment)
  }, integer(length(d$id)))
  if (length(unique(apply(folds, 2L, max))) != 1L) {
    stop("Use the same number of outer folds in all repetitions.", call. = FALSE)
  }
  folds
}

.validation_fit <- function(args, d, train, training, newdata, seed) {
  for (arg in c("ps", "weights")) {
    if (!is.null(args[[arg]])) args[[arg]] <- args[[arg]][train]
  }
  if (is.list(args[["covariance"]])) {
    args$covariance <- args$covariance[as.character(unique(d$id[train]))]
  }
  call <- c(list(data = training, seed = seed), as.list(d$columns), args)
  fit <- do.call(fit_alrd, call)
  list(predictions = stats::predict(fit, newdata),
       main_method = fit$main_method, ps_method = fit$ps_method, penalty = fit$penalty,
       inner_folds = if (is.null(fit$nfolds)) 0L else fit$nfolds,
       lambda = if (is.null(fit[["lambda"]])) NA_real_ else fit[["lambda"]],
       covariance = fit$covariance, rho = fit$rho, sigma2 = fit$sigma2,
       fallback = fit$rho_estimation$fallback)
}

.validation_scores <- function(pred, d, truth, ps, r) {
  error <- if (is.null(truth)) {
    (d$y - pred * d$treatment / 2)^2 / .propensity_for_received(ps, d$treatment)
  } else (pred - truth)^2
  losses <- rowsum(error, d$id, reorder = FALSE)
  if (any(!is.finite(losses))) {
    stop("Nonfinite validation loss. Check outcome scales and overlap.", call. = FALSE)
  }
  results <- data.frame(repetition = r, model = colnames(pred), loss = colMeans(losses),
                        delta = colMeans(losses - losses[, 1L]), row.names = NULL)
  if (!is.null(truth)) {
    # Center within subject so repeated identical predictions remain exact ties
    # for the rank correlation, even with different visit counts.
    first <- match(d$id, d$id)
    counts <- tabulate(match(d$id, unique(d$id)))
    values <- cbind(truth, pred)
    centered <- values - values[first, , drop = FALSE]
    averages <- values[!duplicated(d$id), , drop = FALSE] +
      rowsum(centered, d$id, reorder = FALSE) / counts
    target <- averages[, 1L]
    avg <- averages[, -1L, drop = FALSE]
    results$ACC <- colMeans(sign(avg) == sign(target))
    results$SCC <- apply(avg, 2L, function(x) {
      if (length(unique(x)) < 2L || length(unique(target)) < 2L) return(NA_real_)
      stats::cor(x, target, method = "spearman")
    })
  }
  list(subject_loss = losses, by_repeat = results)
}

.validate_procedures <- function(call, env, data, covariates, models, dots,
                                 ps, ps_covariates, outer_folds, repeats, foldid, seed) {
  d <- .direct_data(data, call, env, NULL, NULL, ps, ps_covariates, NULL, FALSE)
  data <- as.data.frame(data)
  truth <- NULL
  expr <- call[["truth"]]
  if (is.symbol(expr) && !as.character(expr) %in% names(data)) {
    expr <- tryCatch(eval(expr, env), error = function(e) expr)
  }
  if (!is.null(expr)) {
    col <- .column_name(expr, data, "truth")
    truth <- data[[col]]
    if (col %in% c(d$columns, d$ps_spec$variables) || !is.numeric(truth) ||
        !is.null(dim(truth)) || any(!is.finite(truth))) {
      stop("Use a separate finite numeric column for `truth`.", call. = FALSE)
    }
    data[[col]] <- NULL
  } else if (is.null(ps) && is.null(ps_covariates)) {
    stop("Scoring observed outcomes requires `ps` or `ps_covariates`.", call. = FALSE)
  }
  d$ps_method <- "logistic"
  d$ps_trim <- c(0.01, 0.99)
  common <- c(list(covariates = covariates, ps = d$ps, ps_covariates = ps_covariates), dots)
  models <- .validation_models(models, common, d)
  if (is.matrix(foldid) && is.null(call[["repeats"]])) repeats <- ncol(foldid)

  # Generate the same inner seeds whether the outer folds are supplied or drawn.
  .with_seed(seed, {
    partition_seed <- sample.int(.Machine$integer.max, 1L)
    folds <- .with_seed(partition_seed, .validation_folds(d, outer_folds, repeats, foldid))
    seeds <- matrix(sample.int(.Machine$integer.max, max(folds) * repeats, replace = TRUE),
                    ncol = repeats)
    .validation_loop(data, d, truth, models, folds, seeds)
  })
}

.validation_loop <- function(data, d, truth, models, folds, seeds) {
  ids <- as.character(unique(d$id))
  nr <- ncol(folds)
  nm <- length(models)
  dims <- list(NULL, names(models), NULL)
  predictions <- array(NA_real_, c(nrow(data), nm, nr), dims)
  dims[[1L]] <- ids
  losses <- array(NA_real_, c(length(ids), nm, nr), dims)
  scores <- if (is.null(truth)) matrix(NA_real_, nrow(data), nr)
  results <- vector("list", nr)
  info <- vector("list", length(seeds) * nm)
  predictors <- setdiff(names(data), d$columns[c("treatment", "outcome")])
  j <- 0L
  for (r in seq_len(nr)) {
    pred <- matrix(NA_real_, nrow(data), nm, dimnames = list(NULL, names(models)))
    for (k in seq_len(nrow(seeds))) {
      test <- folds[, r] == k
      training <- data[!test, , drop = FALSE]
      newdata <- data[test, predictors, drop = FALSE]
      n_test <- length(unique(d$id[test]))
      label <- sprintf("repetition %d, outer fold %d", r, k)
      if (is.null(truth)) {
        ps <- d$ps
        if (is.null(ps)) ps <- tryCatch(.baseline_ps(d, !test)$scores,
          error = function(e) stop(sprintf("Scoring propensity model (%s): %s", label,
                                           conditionMessage(e)), call. = FALSE))
        scores[test, r] <- ps[test]
      }
      for (key in names(models)) {
        args <- models[[key]]
        seed <- seeds[k, r]
        result <- tryCatch(.with_seed(seed, .validation_fit(args, d, !test, training,
                                                              newdata, seed)),
          error = function(e) stop(sprintf("Model '%s' (%s): %s", key, label,
                                           conditionMessage(e)), call. = FALSE))
        pred[test, key] <- result$predictions
        result$predictions <- NULL
        j <- j + 1L
        info[[j]] <- data.frame(repetition = r, fold = k, model = key, method = "alrd",
                                n_train = length(ids) - n_test, n_test = n_test,
                                inner_seed = seed, result)
      }
    }
    predictions[, , r] <- pred
    scored <- .validation_scores(pred, d, truth, if (!is.null(scores)) scores[, r], r)
    losses[, , r] <- scored$subject_loss
    results[[r]] <- scored$by_repeat
  }
  by_repeat <- do.call(rbind, results)
  means <- rowsum(by_repeat[, -(1:2), drop = FALSE], by_repeat$model, reorder = FALSE) / nr
  summary <- data.frame(model = names(models), means, row.names = NULL)
  structure(list(criterion = if (is.null(truth)) "IPW" else "PE", summary = summary,
                 by_repeat = by_repeat, predictions = predictions, subject_loss = losses,
                 foldid = folds, propensity_scores = scores, fold_info = do.call(rbind, info)),
            class = "alrd_validation")
}
