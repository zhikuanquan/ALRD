#' Fit augmented longitudinal robust direct learning
#'
#' Fit separate treatment-specific marginal mean trajectories, then estimate
#' a treated-minus-control contrast with the first-stage estimates held fixed.
#'
#' @param data Long data frame with one row per subject and visit. Use complete
#'   data, finite numeric outcomes, unique subject-time pairs,
#'   and one baseline treatment per subject. Both arms must be represented.
#' @param id Subject identifier, as a bare column name or a single string.
#' @param time Numeric measurement-time column, as a bare name or string.
#'   For AR(1), the numeric time difference determines the correlation.
#' @param treatment Binary treatment column, as a bare name or string.
#'   Numeric -1/1 or 0/1 and logical values are accepted. For factors the second
#'   level is treated; for character values the alphabetically second value is
#'   treated. Explicit numeric coding is recommended.
#' @param outcome Continuous numeric outcome column, as a bare name or string.
#' @param covariates ITE column names or an explicit one-sided formula such as
#'   `~ time * (z1 + z2)`. NULL gives an intercept-only contrast. Keep the
#'   intercept. Do not include ID, assignment, outcome, offsets or a dot.
#'   Factors, interactions, simple arithmetic and top-level `scale()`, `poly()`,
#'   `splines::ns()` and `splines::bs()` terms are supported. Precompute
#'   unsupported transformations using prespecified parameters.
#' @param ps Known or externally estimated treatment probability, strictly
#'   between 0 and 1. Supply a scalar, a vector named by subject ID, or one
#'   value per row constant within subject. Supply the allocation probability
#'   for a trial. NULL estimates scores from the baseline predictors.
#' @param penalty ITE regularization. Choose "none" for least squares,
#'   "ridge" for L2 shrinkage, "lasso" for L1 selection, "elastic_net" for a
#'   mixture or "spline" for a specified roughness penalty. Lasso and
#'   elastic net use the optional glmnet package.
#' @param refit Refit the selected lasso or elastic-net columns by unpenalized
#'   least squares using the same nuisance estimates. NULL defaults to TRUE
#'   for lasso and FALSE otherwise.
#' @param nfolds Number of subject folds (at least two), capped at the
#'   number of subjects. Each training split must contain both arms. Tuning
#'   arm lasso models requires two or more subjects per arm in that split.
#' @param lambda ITE penalty on the per-subject loss scale. A scalar fixes
#'   the value. A grid of nonnegative values requests cross-validation.
#'   NULL uses an automatic path except for "spline", which requires a value or grid.
#' @param seed Optional seed for fold assignment, preserving the caller's RNG.
#' @param standardize Scale slopes by training standard deviations for ridge,
#'   lasso and elastic net. Returned coefficients use the original scale.
#' @param covariance "independence", "exchangeable" or "ar1". Alternatively,
#'   supply a fixed positive-definite covariance matrix for a common visit
#'   count, a list named by subject ID, or a function taking sorted visit
#'   times and returning a matrix. Blocks use increasing time order and
#'   include the variance. Omit `rho` and `sigma2` with custom blocks.
#'   See [working_covariance()], [random_slope_covariance()] and [covariance_blocks()].
#' @param rho Supplied working correlation, fixed by default. When estimating
#'   correlation, this is a fallback if no residual pairs or usable residual
#'   variation are available. The fallback and fixed default are 0.3 for
#'   correlated structures. Independence always uses zero.
#' @param estimate_rho Estimate a common correlation once in stage one.
#'   Defaults to TRUE for correlated structures when `rho` is omitted.
#' @param rho_max_iter,rho_tol Legacy arguments retained for compatibility.
#'   There is no iterative correlation update.
#' @param weights Optional positive finite subject weights. Supply a scalar,
#'   a vector named by subject ID or one value per input row constant within
#'   subject. Weights multiply the ITE loss only.
#' @param main_covariates Column names or one-sided formula for both arm
#'   regressions. Defaults to `covariates`. Use NULL for intercept-only means.
#' @param ps_covariates Baseline column names or one-sided formula. Predictors
#'   must be constant within subject. By default, invariant source columns in
#'   the ITE model, excluding time, enter additively. Specify baseline confounders
#'   explicitly. Use character(0) for an intercept only. Omit when supplying `ps`.
#' @param main_penalty Legacy "none" or "lasso" setting. Omit with `main_method`.
#' @param main_method Arm-specific "lm", "lasso", "random_intercept" (REML
#'   via nlme), [gam_learner()] or a function of `x, y, id, time, newx` returning numeric mean
#'   predictions. Defaults to lasso for a lasso contrast and lm otherwise.
#' @param ps_method "logistic", [ridge_ps()] or a function of `x, y, newx` returning treated
#'   probabilities between zero and one inclusive for one row per subject. Use only when estimating scores.
#' @param ps_trim Lower and upper clipping limits strictly inside (0, 1) for
#'   internally fitted scores. Supplied probabilities are unchanged.
#' @param alpha L1 fraction for elastic net, strictly between zero and one.
#'   Defaults to 0.5. Use the named penalties for pure ridge and lasso.
#' @param foldid Optional consecutive fold numbers starting at one, named by
#'   subject ID or repeated across visits. Overrides `nfolds` for ITE tuning
#'   only. Each training set must contain both arms. See [make_subject_folds()].
#' @param lambda_rule Choose the minimum validation loss ("min") or the
#'   largest penalty within one standard error of that minimum ("1se").
#' @param glmnet_thresh Optional positive convergence threshold below 1
#'   for glmnet coordinate descent in the contrast and any arm lasso models.
#'   NULL uses 1e-10 for lasso and 1e-13 for elastic net. A smaller value
#'   may improve numerical accuracy at considerable computational cost.
#'   This is a relative convergence criterion, not a bound on coefficient error.
#'   It does not change the statistical penalty. Omit for other solvers.
#' @param sigma2 Optional common positive working variance. When estimating
#'   correlation, the default is the pooled mean squared observed-arm residual.
#'   A fixed correlation, independence or negligible residual variance defaults
#'   to unit variance. Supply both `rho` and `sigma2` to reuse a fitted covariance.
#' @param S For "spline", a symmetric positive semidefinite roughness matrix
#'   in ITE model-matrix order, with zero first row and column for the intercept.
#'
#' @details
#' The first stage estimates the main effect by averaging arm-specific means
#' at the same covariate values (Quan, Iosif and Chen, 2026). The augmentation is
#' \eqn{\widehat m=(\widehat\mu_1+\widehat\mu_{-1})/2}{m = (mu1 + mu_minus1) / 2}.
#' Arm fits omit propensity weights. Linear and lasso arm regressions use
#' working independence. Random-intercept fits use only fixed effects for
#' the marginal means, retaining between-subject variation in residuals.
#' The residuals for covariance estimation are
#' \eqn{e_i=Y_i-\widehat\mu_{T_i}(X_i)}{e_i = Y_i - mu_received(X_i)}.
#' Pooling these residuals gives the common variance and standardized
#' within-subject pair products. Exchangeable correlation uses their mean.
#' AR(1) fits the correlation to those products by elapsed time. Estimated
#' correlations are restricted to the interval from -0.95 to 0.95 and to valid values for the
#' visit schedules. Built-in working matrices have the form
#' \eqn{\widehat V_i=\widehat\sigma^2 R_i}{V_i = sigma2 * R_i}.
#'
#' Stage two uses the signed treatment, the ITE basis \eqn{D_i}{D_i}, and
#' \eqn{r_i=Y_i-g_i-T_iD_i\beta/2}{r_i = Y_i - g_i - T_i * D_i * beta / 2}.
#' ALRD takes \eqn{g_i=\widehat m(X_i)}{g_i = estimated main effect}. With
#' \eqn{a_i}{a_i} the optional subject weight, the empirical loss is
#' \deqn{L_n(\beta)=\frac{1}{n}\sum_i
#' \frac{a_i r_i^\top \widehat V_i^{-1}r_i}{\widehat\pi_{T_i,i}}.}{
#' L_n = sum_i a_i * r_i' * solve(V_i) * r_i / pi_received_i / n.}
#' Each subject contributes the full quadratic form. The normalization
#' counts subjects. Ridge, lasso and elastic net add
#' \eqn{\lambda[\alpha\sum_j |b_j| + (1-\alpha)\sum_j b_j^2/2]}{lambda * (alpha * sum(abs(b)) + (1 - alpha) * sum(b^2) / 2)}
#' for slope coefficients on the chosen scale. Ridge uses zero L1 fraction
#' and lasso uses one.
#' The spline penalty is \eqn{\lambda\beta^\top S\beta}{lambda * beta' * S * beta}.
#' The unpenalized intercept is the transformed signed treatment column.
#' A rank-deficient least-squares fit sets aliased coefficients to zero.
#' Predictions outside the row space of a rank-deficient least-squares design
#' are rejected. Inspect ranks for the planned designs with [check_alrd_data()].
#'
#' @section Custom learners:
#' The package calls each learner with named arguments. Training design
#' matrices `x` and prediction matrices `newx` include the intercept. Each
#' learner must return a finite numeric vector in `newx` order, one value
#' per row. Use only training data to learn transformations and parameters.
#' The main learner receives the outcome, subject ID and time for one arm
#' and predicts all visits. The propensity learner receives a zero-one
#' treatment indicator and predicts all subjects. Covariance functions
#' should depend only on visit times and prespecified parameters.
#'
#' @section Tuning:
#' Each validation split learns formula transformations, the internal
#' propensity model, arm fits and estimated covariance from training subjects.
#' Those estimates stay fixed over all candidate penalties. External scores,
#' precomputed predictors and custom covariance blocks are treated as fixed.
#' Avoid estimating them on validation outcomes. Automatic paths compare
#' relative penalties defined within each training sample. The final fit
#' uses the corresponding full-sample penalty. Arm lasso models share a
#' penalty selected by inner subject folds using squared outcome errors.
#' Validation scores the penalized contrast before any optional refit.
#'
#' @return An `alrd_fit` list with components including
#'   \describe{
#'     \item{\code{coefficients}, \code{fitted.values}, \code{residuals}}{ITE coefficients, fitted
#'       treatment contribution and response minus augmentation and contribution.}
#'     \item{\code{main_model}, \code{main_effect}}{Arm fits (`treated`, `control`), their
#'       average coefficients when available, both mean predictions (`mu1`, `mu_minus1`),
#'       observed-arm residuals and optional main lambda in `main_model`.
#'       The separate `main_effect` vector is the augmentation used.}
#'     \item{\code{ps_model}, \code{propensity_scores}, \code{propensity_for_received}}{Subject-level
#'       [estimate_ps()] fit or NULL, and row-aligned treated and received
#'       probabilities.}
#'     \item{\code{covariance}, \code{rho}, \code{sigma2}, \code{rho_estimation}}{Working structure,
#'       correlation, variance and first-stage diagnostics. Inspect
#'       `rho_estimation$estimated` and `rho_estimation$converged` together.
#'       A fixed correlation needs no estimation. A fallback issues a warning,
#'       sets `converged` to FALSE and records `reason`. The number of
#'       correlation updates is zero or one.}
#'     \item{\code{subject_loss}, \code{empirical_loss}}{Named subject losses and their
#'       average at the final coefficients, excluding the penalty.}
#'     \item{\code{selected_terms}, \code{selected_covariates}}{ITE design names with and
#'       without the ite_ prefix. The intercept is always included.}
#'     \item{\code{lambda}, \code{lambda_1se}, \code{cv_model}}{Selected penalty, one-standard-error
#'       alternative and validation results (row fold IDs, fold rho and sigma2,
#'       fold-specific penalties, held-out subject losses, mean losses and
#'       standard errors). Inspect `cv_model$rho_fallback` for folds
#'       that used a fallback. A fixed penalty skips ITE tuning.}
#'     \item{\code{glmnet_thresh}}{Thresholds for any arm or contrast coordinate
#'       descent solvers. NULL for other solvers.}
#'     \item{\code{penalized_coefficients}, \code{refit_model}}{Coefficients before any
#'       optional unpenalized refit. Lasso also retains `lasso_coefficients`.}
#'     \item{\code{treatment_levels}}{Original control and treated values, in that order.}
#'     \item{\code{model_frame}, \code{basis_terms}, \code{basis_formula}}{Training and prediction
#'       metadata. Use [predict_ite()] for full contrasts.}
#'   }
#' @references Quan Z, Iosif A-M, Chen S (2026).
#'   Doubly Robust Estimation of Individualized Treatment Effects in
#'   Longitudinal Data. Manuscript, University of California, Davis.
#' @seealso [predict_ite()], [estimate_ps()], [alrd_diagnostics()],
#'   [working_covariance()], [make_subject_folds()], [compare_alrd()], [recommend_treatment()], [balance_alrd()]
#' @examples
#' data("alrd_study", package = "ALRD")
#' d <- transform(alrd_study, u = (month - 3) / 9,
#'                a = (age - 50) / 10, b = (baseline - 50) / 10)
#' fit <- fit_alrd(
#'   data = d, id = id, time = month,
#'   treatment = treatment, outcome = score, covariates = ~ u * b,
#'   main_covariates = ~ u * (a + b + prior),
#'   ps_covariates = ~ age + baseline + prior,
#'   covariance = "exchangeable"
#' )
#' coef(fit)
#' fit$rho_estimation$converged
#' head(predict_ite(object = fit))
#' if (requireNamespace("glmnet", quietly = TRUE)) {
#'   sparse <- fit_alrd(
#'     data = d, id = id, time = month,
#'     treatment = treatment, outcome = score,
#'     covariates = ~ u * (a + b + prior),
#'     main_covariates = ~ u * (a + b + prior),
#'     ps_covariates = ~ age + baseline + prior, covariance = "exchangeable",
#'     main_method = "lm", penalty = "lasso", lambda_rule = "1se",
#'     refit = FALSE, nfolds = 5, seed = 123
#'   )
#'   print(sparse$selected_terms)
#'   print(round(coef(sparse), 3))
#' }
#' @export
fit_alrd <- function(data, id, time, treatment, outcome, covariates,
                     ps = NULL,
                     penalty = c("none", "lasso", "spline", "ridge", "elastic_net"),
                     refit = NULL,
                     nfolds = 5L,
                     lambda = NULL,
                     seed = NULL,
                     standardize = TRUE,
                     covariance = c("independence", "exchangeable", "ar1"),
                     rho = NULL, estimate_rho = NULL, rho_max_iter = 5L,
                     rho_tol = 1e-3, weights = NULL,
                     main_covariates = covariates, ps_covariates = NULL,
                     main_penalty = NULL, sigma2 = NULL, S = NULL,
                     main_method = NULL, ps_method = "logistic",
                     ps_trim = c(0.01, 0.99), alpha = NULL, foldid = NULL,
                     lambda_rule = c("min", "1se"), glmnet_thresh = NULL) {
  if (is.character(covariance)) covariance <- match.arg(covariance)
  .fit_direct(match.call(), parent.frame(), data, TRUE, covariates, ps,
              match.arg(penalty), refit, nfolds, lambda, seed, standardize,
              covariance, rho, estimate_rho, rho_max_iter, rho_tol,
              weights, main_covariates, ps_covariates, main_penalty, sigma2, S,
              main_method, ps_method, ps_trim, alpha, foldid, match.arg(lambda_rule),
              glmnet_thresh)
}

#' Print a longitudinal treatment-effect fit
#'
#' Report covariance parameters, penalty, coefficient count and empirical loss.
#' @param x An object returned by [fit_alrd()].
#' @param ... Reserved for future extensions.
#' @return The fitted object, invisibly.
#' @name print.alrd_fit
#' @seealso [predict_ite()]
#' @export
print.alrd_fit <- function(x, ...) {
  cat("Augmented longitudinal robust direct learning fit\n")
  .print_direct(x)
}

.print_direct <- function(x) {
  cat("  Working covariance:", x$covariance, "\n")
  if (!identical(x$covariance, "custom")) {
    cat("  Rho:", x$rho, if (isTRUE(x$rho_estimation$estimated)) "(stage one)" else
        if (isTRUE(x$rho_estimation$fallback)) "(fallback)" else "(fixed)", "\n")
    if (!is.null(x$sigma2)) cat("  Working variance:", x$sigma2, "\n")
  }
  if (!is.null(x$penalty)) cat("  Penalty:", x$penalty, "\n")
  if (!is.null(x$lambda)) cat("  Lambda:", signif(x$lambda, 4), "\n")
  if (x$penalty %in% c("lasso", "elastic_net")) {
    cat("  Selected ITE terms:", length(x$selected_terms), "\n")
  }
  cat("  Coefficients:", length(x$coefficients), "\n")
  if (!is.null(x$empirical_loss)) cat("  Empirical loss:", x$empirical_loss, "\n")
  invisible(x)
}
