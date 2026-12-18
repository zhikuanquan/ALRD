#' ALRD: longitudinal treatment-effect estimation
#'
#' Tools for continuous repeated outcomes with binary baseline treatment.
#' Start with the example data [alrd_study], fit with [fit_alrd()],
#' then evaluate contrasts with [predict_ite()]. [estimate_ps()] supplies
#' assignment scores. [covariance_blocks()] recovers the working
#' matrices used to fit the contrast.
#'
#' @details Read `vignette("alrd-introduction", package = "ALRD")` for a
#'   complete workflow. Use one baseline assignment per subject. Fit
#'   treatment-specific marginal means to estimate the augmentation and
#'   common working covariance, then hold all nuisance estimates fixed while
#'   estimating the ITE. Each validation split repeats internal estimation.
#'   Reuse subject splits with [make_subject_folds()] and check overlap,
#'   weight concentration and rank with [alrd_diagnostics()].
#' @section Choosing a function:
#'   [fit_alrd()] uses the average of the two
#'   arm predictions. It supports formula designs, least squares, ridge,
#'   lasso, elastic net and quadratic roughness penalties. [predict_ite()] evaluates
#'   the full treated-minus-control contrast. Pass known design probabilities
#'   explicitly in randomized studies. In observational studies specify
#'   baseline confounders via `ps_covariates`. [check_alrd_data()] inspects
#'   the design. [gam_learner()] and [ridge_ps()] configure nuisance models.
#'   [validate_alrd()] and [compare_alrd()] evaluate entire procedures.
#'   [plot_ite()] and [plot_overlap()] show profiles and treatment overlap.
#'   [recommend_treatment()] and [summarize_subgroups()] describe rules on
#'   a specified visit grid.
#' @seealso [fit_alrd()], [predict_ite()], [estimate_ps()],
#'   [working_covariance()], [balance_alrd()]
#' @keywords package
"_PACKAGE"
