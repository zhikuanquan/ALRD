#' Estimate treated-arm propensity scores
#'
#' Estimate the conditional probability of receiving treatment and clip
#' fitted probabilities to prespecified limits.
#'
#' @param data Complete data frame. For baseline treatment assignment, use
#'   one row per subject with baseline confounders.
#' @param treatment Treatment column name or bare column. Accepts numeric 0/1
#'   or -1/1, logical, two-level factor (second level treated), or character
#'   (alphabetically second value treated). Prefer explicit numeric coding.
#' @param covariates Baseline column names or a one-sided formula with an intercept.
#'   Use character(0) for an intercept-only model.
#'   An intercept is automatically included.
#' @param trim Numeric length-two vector of lower and upper clipping bounds,
#'   satisfying 0 < lower < upper < 1, default c(0.01, 0.99).
#' @param ps_method Use `"logistic"` for a binomial generalized linear model,
#'   [ridge_ps()] for penalized logistic regression, or a function accepting
#'   `x`, `y` and `newx` and returning one treated-arm probability per row of
#'   `newx`. Both design matrices include an intercept. The training response
#'   `y` is coded 0 for control and 1 for treatment.
#'
#' @details
#' This function uses one observation per input row. Applying it directly
#' to repeated data overweights subjects with more visits. Use baseline
#' covariates observed before assignment. In a randomized study with known
#' treatment probability, supply it directly in `ps`.
#'
#' To refit the propensity model within each validation split,
#' pass `ps_method` and `ps_covariates` directly to [fit_alrd()]
#' with `ps = NULL`. The fitter uses one row per subject for assignment estimation.
#'
#' Clipping changes probabilities without removing observations. Inspect
#' unclipped scores by treatment for limited overlap before fitting the contrast.
#' Failure of logistic regression to converge stops estimation. Check for
#' separation, combine sparse levels where justified or consider [ridge_ps()]. The returned probabilities are in-sample estimates.
#'
#' @return A list with `model` (binomial glm for `"logistic"`, otherwise NULL),
#'   `scores` (one clipped probability per input row), `treatment` (column
#'   name), `covariates` (column names), `trim` (the clipping bounds) and
#'   `raw_scores` (unclipped probabilities). For [ridge_ps()], `learner`
#'   contains details of the penalized fit.
#' @seealso [fit_alrd()], [ridge_ps()], [plot_overlap()], [balance_alrd()]
#' @examples
#' data("alrd_study", package = "ALRD")
#' people <- alrd_study[!duplicated(alrd_study$id), ]
#' ps_fit <- estimate_ps(data = people, treatment = treatment,
#'                       covariates = ~ age + baseline + prior)
#' p <- ps_fit$scores[match(alrd_study$id, people$id)]
#' range(ps_fit$raw_scores)
#' fit <- fit_alrd(
#'   data = alrd_study, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ month * baseline,
#'   main_covariates = ~ month * (age + baseline + prior),
#'   ps = p,
#'   covariance = "exchangeable"
#' )
#' head(predict_ite(object = fit))
#' @export
estimate_ps <- function(data, treatment, covariates, trim = c(0.01, 0.99),
                        ps_method = "logistic") {
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) {
    stop("Supply a nonempty data frame with unique column names.", call. = FALSE)
  }
  data <- as.data.frame(data)
  treatment_expr <- substitute(treatment)
  treatment_name <- .column_name(
    treatment_expr,
    data,
    "treatment",
    .column_value(treatment_expr, parent.frame())
  )
  spec <- .basis_spec(covariates, data, "covariates")
  if (treatment_name %in% spec$variables) {
    stop("Treatment cannot predict its own assignment.", call. = FALSE)
  }
  if (!is.function(ps_method)) ps_method <- match.arg(ps_method, "logistic")
  .check_trim(trim)
  .validate_complete_data(data, c(treatment_name, spec$variables))
  .fit_ps_split(data, treatment_name, spec, trim, ps_method, rep(TRUE, nrow(data)))$model
}

.check_trim <- function(trim) {
  if (!is.numeric(trim) || !is.null(dim(trim)) || length(trim) != 2L ||
      any(!is.finite(trim)) || trim[1L] <= 0 || trim[2L] >= 1 || trim[1L] >= trim[2L]) {
    stop("Propensity trim bounds must satisfy 0 < lower < upper < 1.", call. = FALSE)
  }
}

# A held-out row must obey the linear restrictions of a singular training
# design. Some versions of predict.glm() return arbitrary probabilities for
# violations, with only a warning.
.predict_logistic <- function(model, newdata) {
  beta <- stats::coef(model)
  if (!anyNA(beta)) return(stats::predict(model, newdata, type = "response"))
  terms <- stats::delete.response(stats::terms(model))
  frame <- stats::model.frame(terms, newdata, na.action = stats::na.fail,
                              xlev = model$xlevels)
  x <- .basis_matrix(terms, frame, model$contrasts)
  .check_estimable(list(estimability = .estimability(model$qr)), x, "propensity")
  beta[is.na(beta)] <- 0
  model$family$linkinv(as.numeric(x %*% beta))
}

# Baseline data contain one row per subject. Held-out predictors enter only
# when calculating predictions for those subjects.
.fit_ps_split <- function(data, treatment_name, spec, trim, ps_method, inside) {
  train <- data[inside, c(treatment_name, spec$variables), drop = FALSE]
  if (!is.null(dim(train[[treatment_name]]))) {
    stop("Supply a vector of binary treatment assignments.", call. = FALSE)
  }
  y <- .binary_treatment(train[[treatment_name]])
  if (length(unique(y)) < 2L) {
    stop("Propensity estimation requires both treatment arms.", call. = FALSE)
  }
  model <- learner <- NULL
  if (is.function(ps_method)) {
    x <- .train_basis(spec, data, inside)$matrix
    fit <- .run_learner(ps_method, "ps_method", x = x[inside, , drop = FALSE],
                        y = as.numeric(y), newx = x, label = "Custom ps_method")
    raw <- fit$predictions
    learner <- fit$learner
  } else {
    train[[treatment_name]] <- y
    formula <- stats::as.formula(call("~", as.name(treatment_name), spec$formula[[2L]]),
                                 env = asNamespace("stats"))
    model <- stats::glm(formula, data = train, family = stats::binomial(),
                        na.action = stats::na.fail)
    if (!isTRUE(model$converged)) {
      stop("Logistic propensity fit did not converge. Check for separation and ",
           "sparse categories, simplify the model or use ridge_ps().", call. = FALSE)
    }
    raw <- numeric(nrow(data))
    raw[inside] <- stats::fitted(model)
    if (!all(inside)) {
      newdata <- data[!inside, spec$variables, drop = FALSE]
      raw[!inside] <- .predict_logistic(model, newdata)
    }
    .learner_predictions(raw, nrow(data), "Logistic propensity model", TRUE)
  }
  scores <- pmin(pmax(raw, trim[1L]), trim[2L])
  out <- list(model = model, scores = scores[inside], raw_scores = raw[inside],
              treatment = treatment_name, covariates = spec$variables, trim = trim)
  out$learner <- learner
  list(model = out, scores = scores)
}
