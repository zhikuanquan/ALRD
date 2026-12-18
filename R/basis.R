# Only allow transforms whose out-of-sample behavior is well defined.
# model.frame() records training parameters for a top-level scale, poly,
# ns or bs term. Nested calls such as I(scale(z)^2) would refit on newdata.
.check_basis_term <- function(term, top = TRUE, fixed_vector = FALSE) {
  if (is.symbol(term) || is.atomic(term)) return(invisible(NULL))
  fn <- deparse1(term[[1L]])
  pointwise <- c("(", "I", "+", "-", "*", "/", "^", "%%", "%/%", "c",
                 "<", "<=", ">", ">=", "==", "!=", "ifelse", "pmax", "pmin",
                 "abs", "sign", "sqrt", "exp", "log", "log2", "log10", "log1p",
                 "round", "sin", "cos", "tan", "tanh")
  fitted <- c("factor", "as.factor", "ordered", "scale", "poly", "stats::poly",
              "splines::ns", "splines::bs")
  if (!(fn %in% pointwise || (top && fn %in% fitted))) {
    stop(sprintf("Unsupported formula call '%s'. Use top-level basis terms or precompute the column.",
                 fn), call. = FALSE)
  }
  if (fn %in% fitted && (length(term) < 2L || length(all.vars(term[-2L])))) {
    stop("Supply fixed transformation arguments after the predictor.", call. = FALSE)
  }
  if (fn %in% c("poly", "stats::poly") && "simple" %in% names(term)) {
    stop("Omit 'simple' so poly() retains its training coefficients.", call. = FALSE)
  }
  if (fn %in% c("factor", "ordered") && length(term) > 2L && !"levels" %in% names(term)) {
    stop("Specify 'levels' explicitly when customizing factor labels.", call. = FALSE)
  }
  if (fn == "c" && !fixed_vector) {
    stop("Use c() only for fixed basis arguments such as spline knots.", call. = FALSE)
  }
  for (i in seq_along(term)[-1L]) {
    .check_basis_term(term[[i]], FALSE, fixed_vector = fn %in% fitted && i > 2L)
  }
}

# makepredictcall() writes the training values to named center and scale
# arguments. Any positional or abbreviated options left in the call would
# then be matched a second time when a held-out row is evaluated.
.normalize_scale_calls <- function(term) {
  if (!is.call(term)) return(term)
  if (identical(term[[1L]], quote(scale))) {
    matched <- match.call(base::scale.default, term)
    if (!"x" %in% names(matched)) {
      stop("Supply a predictor to scale().", call. = FALSE)
    }
    # Retain existing column labels, even when scale precedes center.
    nm <- names(term)
    if (length(term) == length(matched) && !is.null(nm) &&
        nm[2L] %in% c("", "x") && all(nm[-c(1L, 2L)] %in% c("center", "scale"))) {
      return(term)
    }
    if (!"x" %in% names(term)) names(matched)[2L] <- ""
    return(matched)
  }
  for (i in seq_along(term)[-1L]) {
    if (is.call(term[[i]])) term[[i]] <- .normalize_scale_calls(term[[i]])
  }
  term
}

.basis_spec <- function(x, data, arg) {
  if (is.null(x) || is.character(x)) {
    if (anyNA(x) || any(!nzchar(x))) {
      stop(sprintf("Use nonempty column names in `%s`.", arg), call. = FALSE)
    }
    # Turn names into symbols, never parse column names as R expressions.
    rhs <- if (length(x)) Reduce(function(a, b) call("+", a, b),
                                 lapply(unique(x), as.name)) else 1
    x <- stats::as.formula(call("~", rhs))
  }
  if (!inherits(x, "formula") || length(x) != 2L || "." %in% all.vars(x)) {
    stop(sprintf("Use column names or a one-sided formula with explicit predictors in `%s`.",
                 arg), call. = FALSE)
  }
  # A small, stable environment allows serialized fits to make predictions
  # without retaining a caller's local data or evaluating external variables.
  rhs <- .normalize_scale_calls(x[[2L]])
  x <- stats::as.formula(call("~", rhs), env = asNamespace("stats"))
  vars <- all.vars(x)
  missing <- setdiff(vars, names(data))
  if (length(missing)) {
    stop(sprintf("Columns missing from `data` for `%s`: %s.",
                 arg, paste(missing, collapse = ", ")), call. = FALSE)
  }
  terms <- stats::terms(x)
  if (!attr(terms, "intercept") || length(attr(terms, "offset"))) {
    stop("Use a formula with an intercept and no offset.", call. = FALSE)
  }
  for (term in as.list(attr(terms, "variables"))[-1L]) .check_basis_term(term)
  list(variables = vars, formula = x)
}

.basis_input <- function(data, variables) {
  .validate_complete_data(data, variables)
  as.data.frame(data)[, variables, drop = FALSE]
}

.basis_matrix <- function(terms, frame, contrasts = NULL) {
  x <- stats::model.matrix(terms, frame, contrasts.arg = contrasts)
  if (nrow(x) != nrow(frame) || any(!is.finite(x))) {
    stop("The model basis must have one finite row per observation.", call. = FALSE)
  }
  if (anyDuplicated(colnames(x))) {
    stop("Duplicate design column names. Rename conflicting predictors or levels.", call. = FALSE)
  }
  x
}

.train_basis <- function(spec, data, train) {
  # Subset before model.frame: its own subset argument evaluates nonlinear
  # terms on the entire data set before removing the validation subjects.
  input <- .basis_input(data, spec$variables)[train, , drop = FALSE]
  frame <- stats::model.frame(spec$formula, input, na.action = stats::na.fail,
                              drop.unused.levels = TRUE)
  terms <- attr(frame, "terms")
  xlevels <- stats::.getXlevels(terms, frame)
  if (any(lengths(xlevels) < 2L)) {
    stop("Each categorical predictor needs at least two observed training levels.",
         call. = FALSE)
  }
  x <- .basis_matrix(terms, frame)
  recipe <- list(variables = spec$variables, terms = terms, xlevels = xlevels,
                 contrasts = attr(x, "contrasts"), columns = colnames(x))
  recipe$matrix <- if (all(train)) x else .predict_basis(recipe, data)
  recipe
}

.predict_basis <- function(recipe, newdata) {
  if (!is.data.frame(newdata) || !nrow(newdata) || anyDuplicated(names(newdata))) {
    stop("Supply nonempty `newdata` with unique column names.", call. = FALSE)
  }
  missing <- setdiff(recipe$variables, names(newdata))
  if (length(missing)) {
    stop(sprintf("`newdata` is missing covariates: %s.", paste(missing, collapse = ", ")),
         call. = FALSE)
  }
  raw <- .basis_input(newdata, recipe$variables)
  frame <- stats::model.frame(recipe$terms, raw, na.action = stats::na.fail)
  classes <- attr(recipe$terms, "dataClasses")
  for (name in names(recipe$xlevels)) {
    values <- frame[[name]]
    levels <- recipe$xlevels[[name]]
    novel <- setdiff(as.character(values), levels)
    if (length(novel)) {
      stop(sprintf("Predictor '%s' has new levels: %s.", name, paste(novel, collapse = ", ")),
           call. = FALSE)
    }
    frame[[name]] <- factor(as.character(values), levels = levels,
                            ordered = classes[[name]] == "ordered")
  }
  stats::.checkMFClasses(classes, frame)
  x <- .basis_matrix(recipe$terms, frame, recipe$contrasts)
  if (!identical(colnames(x), recipe$columns) || nrow(x) != nrow(newdata)) {
    stop("Prediction design differs from the fitted basis. Check predictor types and levels.",
         call. = FALSE)
  }
  x
}
