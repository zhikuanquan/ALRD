# ALRD

*Zhikuan Quan, Steven Michael Rollins, Ana-Maria Iosif, Shuai Chen*

Augmented longitudinal robust direct learning (ALRD) estimates how the
mean difference between two treatments changes over time for people with
a given baseline profile. It works with one binary treatment assigned at
baseline and a continuous outcome measured repeatedly.

## Install ALRD 0.1.0

Use R 4.1 or later. From the directory containing the source archive, run

```r
install.packages("ALRD_0.1.0.tar.gz", repos = NULL, type = "source")
```

The example below uses only the package and standard R libraries. For
lasso or elastic net, also install `glmnet`. The optional additive and
random-intercept models use `mgcv` and `nlme`, respectively.

## Fit a model

Suppose you want to know whether the benefit of a program depends on
initial function. In `alrd_study`, 300 people chose the program (1) or
usual care (−1). Each row records one person's function score at one
visit. Higher scores indicate better function. We use only the observed
columns of this simulated study.

```r
library(ALRD)
data("alrd_study", package = "ALRD")
d <- alrd_study[, c("id", "month", "treatment", "age",
                    "baseline", "prior", "score")]
d <- transform(d,
               u = (month - 3) / 9,
               b = (baseline - 50) / 10,
               a = (age - 50) / 10)
```

Here `u` runs from 0 at month 3 to 1 at month 12. The variables `b`
and `a` count tens of score points and years above 50. In `covariates`,
`u * b` lets the program difference change with time, baseline score and
their interaction. The outcome models in `main_covariates` also use age
and previous therapy (`prior`) to predict scores in each arm.

```r
fit <- fit_alrd(
  data = d, id = id, time = month, treatment = treatment, outcome = score,
  covariates = ~ u * b,
  main_covariates = ~ u * (a + b + prior),
  ps_covariates = ~ age + baseline + prior,
  covariance = "exchangeable"
)
coef(fit)
fit$rho_estimation$converged
```

Because participants chose their treatment, `ps_covariates` specifies
baseline predictors for estimating the probability of choosing the
program. In a randomized study with equal allocation, replace that
argument with `ps = 0.5`. The exchangeable model estimates one working
correlation for all pairs of visits within a person.

## Check overlap, weights and covariate balance

```r
plot_overlap(object = fit)
by_arm <- alrd_diagnostics(object = fit)$by_arm
by_arm[, c("arm", "subjects", "min_received", "max_weight")]
```

Look for ranges of treatment probability with few participants in one
arm. A small probability of receiving the treatment a person actually
received (`min_received`) can lead to a large inverse probability weight
(`max_weight`). Check influential observations and consider whether the
data support a comparison for the profiles of interest.

For observational studies, also check whether weighting brings the
baseline means closer. The diagnostic counts each person once and
compares the groups before and after weighting.

```r
bal <- balance_alrd(object = fit, data = d,
                    covariates = ~ age + baseline + prior)
bal[, c("covariate", "smd_before", "smd_after")]
```

For prior therapy, the absolute standardized mean difference falls
from 0.583 to 0.072. Similar means can coexist with limited overlap,
and unmeasured confounding may remain.

## Predict the difference at each visit

For a new profile with a baseline score of 50, supply the predictors
used by the contrast model on the same scales as in the fit.

```r
profile <- data.frame(month = c(3, 6, 9, 12), baseline = 50)
profile <- transform(profile, u = (month - 3) / 9, b = (baseline - 50) / 10)
profile$ite <- predict_ite(object = fit, newdata = profile, type = "ite")
profile[c("month", "ite")]
```

At month 3 both `u` and `b` are zero, so the fitted intercept is the
estimated program minus usual-care difference of 2.87 points. By month
12 it is 5.77 points. Both differences favor the program for this
profile. These estimates compare group means conditional on the profile.

See the [step-by-step tutorial](docs/package_usage_guide.md) or run
`vignette("alrd-introduction", package = "ALRD")` for guidance on your
own data. Use `?alrd_study` for variable definitions, `?fit_alrd` for
model options and `?validate_alrd` for evaluation on held-out subjects.
