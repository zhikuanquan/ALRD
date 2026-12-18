#' Predict individualized treatment-effect contrasts
#'
#' Evaluate the treated-minus-control mean contrast at each supplied visit or
#' average it over each subject's supplied visits.
#'
#' @param object A model returned by [fit_alrd()].
#' @param newdata Data frame containing the raw ITE predictors. Supply the
#'   original identifier column for subject averages. NULL uses training rows.
#' @param type "ite" returns one contrast per row. "average" gives the
#'   arithmetic mean of the supplied contrasts within each subject.
#' @param ... Passed to the fitted model's `predict()` method by `predict_ite()`.
#'   Additional arguments other than `type` are unsupported.
#'
#' @details
#' `predict_ite(fit, newdata)` and `predict(fit, newdata)` evaluate the same
#' contrast. Predictions preserve training factor coding and fitted formula
#' transformations, including spline knots. Direct formula terms such as
#' `scale(x)`, `poly(x, 2)` and `splines::ns(x, df = 3)` retain their fitted
#' parameters when predicting a single visit. Supply precomputed columns using
#' the original definitions. Missing values, nonfinite predictors and unseen
#' categorical levels cause an error. After rank-deficient least squares, new
#' rows must lie in the fitted design's row space so predictions do not
#' depend on which redundant columns were dropped. Treatment, outcome and first-stage-only
#' covariates are unnecessary.
#'
#' To average over a planned schedule with missing visits, supply a prediction
#' grid covering that schedule. By default only observed visits are available.
#' Positive contrasts favor treatment when larger outcomes are preferred.
#' Time-varying contrasts under baseline assignment do not justify switching
#' treatment between visits.
#'
#' @return Numeric contrasts in input-row order. For `type = "average"`,
#'   a named numeric vector in order of first subject appearance.
#' @seealso [fit_alrd()]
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
#' predict_ite(object = fit, newdata = profiles)
#' predict_ite(object = fit, newdata = profiles, type = "average")
#' @importFrom stats predict
#' @export
predict_ite <- function(object, newdata = NULL, ...) {
  UseMethod("predict_ite")
}

#' @export
predict_ite.lrd_fit <- function(object, newdata = NULL, ...) {
  stats::predict(object, newdata, ...)
}

#' @export
predict_ite.alrd_fit <- function(object, newdata = NULL, ...) {
  stats::predict(object, newdata, ...)
}

#' @rdname predict_ite
#' @export
predict.alrd_fit <- function(object, newdata = NULL, type = c("ite", "average"), ...) {
  .predict_contrast(object, newdata, match.arg(type), ...)
}

#' @rdname predict_ite
#' @export
predict.lrd_fit <- function(object, newdata = NULL, type = c("ite", "average"), ...) {
  .predict_contrast(object, newdata, match.arg(type), ...)
}

.predict_contrast <- function(object, newdata, type, ...) {
  if (...length()) stop("Unused prediction arguments.", call. = FALSE)
  if (is.null(newdata)) newdata <- object$model_frame
  recipe <- object$basis_recipe
  if (is.null(recipe)) {
    # Earlier releases kept raw training columns but no prediction recipe.
    spec <- .basis_spec(object$covariates, object$model_frame, "covariates")
    recipe <- .train_basis(spec, object$model_frame, rep(TRUE, nrow(object$model_frame)))
  }
  x <- .predict_basis(recipe, newdata)
  cols <- paste0("ite_", colnames(x))
  .check_estimable(object, x, "contrast")
  if (!is.null(object$refit_model)) {
    .check_estimable(object$refit_model, x[, cols %in% object$selected_terms, drop = FALSE],
                     "refitted contrast")
  }
  beta <- object$coefficients[cols]
  ite <- as.numeric(x %*% beta)
  if (any(!is.finite(ite))) {
    stop("Nonfinite prediction. Check fitted coefficients and predictor magnitudes.",
         call. = FALSE)
  }
  if (type == "ite") return(ite)

  id <- newdata[[object$id]]
  if (is.null(id) || anyNA(id)) {
    stop(sprintf("Subject averages require a complete '%s' identifier column.", object$id),
         call. = FALSE)
  }
  .check_id(id)
  # Keep constant predictions tied even across unequal numbers of visits.
  keys <- unique(id)
  value <- vapply(split(ite, match(id, keys)), mean, numeric(1))
  stats::setNames(value, as.character(keys))
}
