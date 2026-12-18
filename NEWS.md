# ALRD 0.1.0

## Getting started

- The new `alrd_study` data set follows 300 people at four visits after
  a baseline treatment choice. See `?alrd_study` for the variables and
  simulation model. The tutorial uses the observed columns to estimate
  propensity scores, fit ALRD and predict contrasts for new profiles.
- The tutorial illustrates how to inspect propensity score overlap and
  identify large inverse probability weights with `plot_overlap()` and
  `alrd_diagnostics()`.

- The optional `balance_alrd()` diagnostic compares baseline means and
  standardized differences before and after inverse probability weighting.
  Each subject contributes once, regardless of their visit count.

## Migrating from development builds

- Use `fit_alrd()` for all new fits. The public functions `fit_lrd()`
  and `simulate_alrd_data()` have been removed. Existing saved LRD fits
  retain their print, summary and prediction methods.
- Remove `method` from `validate_alrd()` and from each model specification
  in `compare_alrd()`. Both functions now evaluate ALRD specifications.
  The `main_method` and `ps_method` arguments still select the outcome
  and propensity models.

## Data and fitting checks

- Fitting now identifies the affected columns or rows for common errors,
  including invalid visits, changing baseline treatment and missing inputs.
  A logistic model that fails to converge stops before fitting the contrast.
  The ridge, additive model and regularization solvers also report failures.

## Working correlation

- ALRD estimates the working correlation once from first-stage residuals.
  If there are no repeated visits or residual variation is negligible, the
  fit warns and uses the fallback `rho` (0.3 by default). Increasing
  `rho_max_iter` has no effect.
- Check `fit$rho_estimation` for `estimated`, `converged`, `fallback`
  and `reason`. A fallback sets `converged` to `FALSE`. A fixed correlation
  requires no update. During tuning, `fit$cv_model$rho_fallback` identifies
  splits that used the fallback.

## Analysis workflows

- ALRD supports fixed first-stage nuisance estimates, whole-subject penalty
  tuning, user-supplied covariance blocks and prediction recipes for
  longitudinal treatment contrasts.

- Check treatment coding, visit counts, visit schedules and numerical design
  ranks before fitting with `check_alrd_data()`.
- Fit an arm-specific Gaussian additive model with `gam_learner()` or a
  penalized logistic assignment model with `ridge_ps()`. The default
  propensity fit remains unpenalized logistic regression.
- Set a fixed random intercept and slope working covariance with
  `random_slope_covariance()`. Its parameters are supplied by the user.
- Compare full procedures with `compare_alrd()` or evaluate one with
  `validate_alrd()`. All visits of a subject stay together. With known
  simulation truth, report contrast prediction error, sign agreement and
  rank correlation. Otherwise use a common weighted outcome score.
- Examine score overlap and trajectories with `plot_overlap()` and
  `plot_ite()`. Summarize a model-defined rule on a common schedule with
  `recommend_treatment()` and `summarize_subgroups()`. These descriptive
  routines do not measure a rule's clinical value.

## Fitting and compatibility

- The stage-one propensity, augmentation and working covariance remain fixed
  for a given training set throughout the contrast fit, tuning path and refit.
  Each validation training set obtains its own internal nuisance estimates.
- AR(1) moment estimation now handles short time units more accurately.
  Grouped lag calculations avoid repeating work on regular schedules.
- Use `glmnet_thresh` to adjust convergence precision for lasso and elastic
  net. The default preserves each solver's existing threshold.
- Explicit zero penalties use least squares. Fitting and prediction detect
  nonestimable rows after rank-deficient least squares. Redundant predictors
  remain usable when their training relationships hold in new data.
- Positional arguments to `scale()` are retained correctly during validation
  and prediction. Subject averages preserve ties for constant predictions.
- Non-vector treatments, asymmetric covariance
  blocks, indefinite roughness matrices and incompatible penalty options
  trigger errors. Do not supply `lambda` for an unpenalized contrast or ask
  for a selection refit outside lasso or elastic net.
- The fitted object stores the original control and treated labels.
  Predictions from older objects cannot gain rank diagnostics retrospectively.
  Refit old analyses to use all new checks.

## Scope

The package estimates conditional mean contrasts for repeated continuous
outcomes under a single binary baseline treatment. It does not implement
automated inference after selection, missingness adjustment, or sequential
treatment decisions. See the worked vignette for assumptions and diagnostics.
