#' Assign reproducible cross-validation folds to whole subjects
#'
#' Randomly allocate subjects within each treatment arm. Use the returned
#' fold IDs to compare models on identical splits of the same row order.
#' @param data Data frame with one baseline assignment per subject.
#' @param id,treatment Bare names or strings identifying the subject and
#'   treatment columns. Treatment may be binary or signed.
#' @param nfolds Integer of at least two, capped at the number of subjects.
#' @param seed Optional integer seed. A supplied seed preserves the caller's
#'   random-number state.
#' @return Integer vector in input-row order. For a reusable named vector,
#'   keep the first value for each ID and name it with that ID.
#' @examples
#' data("alrd_study", package = "ALRD")
#' fold <- make_subject_folds(data = alrd_study, id = id,
#'                            treatment = treatment, nfolds = 3, seed = 17)
#' fit <- fit_alrd(
#'   data = alrd_study, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ month * baseline,
#'   main_covariates = ~ month * (age + baseline + prior),
#'   ps_covariates = ~ age + baseline + prior,
#'   penalty = "ridge", foldid = fold
#' )
#' fit$lambda
#' @seealso [fit_alrd()]
#' @export
make_subject_folds <- function(data, id, treatment, nfolds = 5L, seed = NULL) {
  ie <- substitute(id)
  te <- substitute(treatment)
  i <- .column_name(ie, data, "id", .column_value(ie, parent.frame()))
  a <- .column_name(te, data, "treatment", .column_value(te, parent.frame()))
  .validate_complete_data(data, c(i, a))
  .check_id(data[[i]])
  trt <- .signed_treatment(data[[a]])
  if (!all(trt == trt[match(data[[i]], data[[i]])])) {
    stop("Treatment must be constant within subject.", call. = FALSE)
  }
  .cluster_fold_id(data[[i]], trt, nfolds, seed)
}

.check_id <- function(id) {
  if (!length(id) || !is.atomic(id) || !is.null(dim(id)) || anyNA(id) ||
      (is.numeric(id) && any(!is.finite(id))) ||
      anyNA(as.character(id)) || any(!nzchar(trimws(as.character(id)))) ||
      anyDuplicated(as.character(unique(id)))) {
    stop("Use finite, nonempty subject IDs with distinct character representations.",
         call. = FALSE)
  }
}

# A named subject vector is matched by ID, so unsorted and unbalanced data
# need no positional assumptions. Other long vectors follow input-row order.
.subject_values <- function(values, id, arg, scalar = TRUE) {
  keys <- as.character(unique(id))
  if (!is.numeric(values) || !is.null(dim(values)) || any(!is.finite(values))) {
    stop(sprintf("`%s` must be a finite numeric vector.", arg), call. = FALSE)
  }
  if (scalar && length(values) == 1L) return(rep(unname(values), length(id)))
  if (!is.null(names(values)) && length(values) == length(keys)) {
    if (anyDuplicated(names(values)) || !setequal(names(values), keys)) {
      stop(sprintf("Name each subject exactly once in `%s`.", arg), call. = FALSE)
    }
    return(unname(values[as.character(id)]))
  }
  if (length(values) != length(id) || !all(values == values[match(id, id)])) {
    stop(sprintf("Supply `%s` by subject name or as one value per row, constant within subject.",
                 arg), call. = FALSE)
  }
  unname(values)
}

.check_folds <- function(foldid, id, treatment) {
  fold <- .subject_values(foldid, id, "foldid", scalar = FALSE)
  k <- length(unique(fold))
  if (k < 2L || !setequal(fold, seq_len(k))) {
    stop("`foldid` must use consecutive integers from 1 to at least 2.", call. = FALSE)
  }
  if (any(vapply(c(-1, 1), function(a) length(unique(fold[treatment == a])) < 2L,
                 logical(1)))) {
    stop("Each training split must retain both treatment arms.", call. = FALSE)
  }
  as.integer(fold)
}

.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(force(expr))
  if (!is.numeric(seed) || !is.null(dim(seed)) || length(seed) != 1L || !is.finite(seed) ||
      abs(seed) > .Machine$integer.max || seed != trunc(seed)) {
    stop("`seed` must be a single integer.", call. = FALSE)
  }
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(old)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", old, envir = .GlobalEnv)
    }
  })
  set.seed(seed)
  force(expr)
}
