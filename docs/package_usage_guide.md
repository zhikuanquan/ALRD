# ALRD package usage guide

*Zhikuan Quan, Steven Michael Rollins, Ana-Maria Iosif, Shuai Chen*

Run the plotting examples in R or view the figures in the installed tutorial
with `vignette("alrd-introduction", package = "ALRD")`.

Would a program improve a person's function score more than usual care?
Does the answer depend on the starting score or on when we measure the
outcome? We will estimate the **program minus usual-care difference in
mean score** at four follow-up visits. This individualized treatment
effect (ITE) describes people with a given profile. A positive value
favors the program because a higher score means better function.

## 1. Arrange one row per person and visit

Start with the fictional observational study supplied with ALRD.
The first seven columns are the measurements we would have in a real study.
See `?alrd_study` for the complete data description and how the study was generated.

```r
library(ALRD)
data("alrd_study", package = "ALRD")
d <- alrd_study[, c("id", "month", "treatment", "age",
                    "baseline", "prior", "score")]
head(d, 4)
#>   id month treatment age baseline prior score
#> 1  1     3        -1  65       43     0 54.21
#> 2  1     6        -1  65       43     0 52.19
#> 3  1     9        -1  65       43     0 49.43
#> 4  1    12        -1  65       43     0 52.92
```

Each of 300 people chose the program (`1`) or usual care (`-1`) once.
The four rows above belong to one person. Age in years, the starting
function score (`baseline`) and previous therapy (`prior`, 1 for yes)
were recorded before assignment. We observe `score` at months 3, 6, 9
and 12.

**Using your own data.** Replace the lines that create `d` with an import
such as `d <- read.csv("visits.csv")`. Substitute your column names in
the examples. Use a unique ID, a numeric visit time, a continuous outcome
and the same binary assignment at every visit. You can also code usual care
as 0 and the program as 1. People may have different schedules. Resolve
missing inputs and duplicate visits with reference to the original records.
The fitter checks the columns it uses.

We want the model intercept to describe month 3 and a starting score of
50. We also want a one-unit change in time to cover the entire follow-up
from month 3 to month 12. The following variables make these comparisons
easy to read from the coefficients.

```r
d$u <- (d$month - 3) / 9
d$b <- (d$baseline - 50) / 10
d$a <- (d$age - 50) / 10
```

Thus `u` goes from 0 to 1. A one-unit increase in `b` means ten more
score points and a one-unit increase in `a` means ten more years of age.
Choose reference values meaningful for your study and keep them for prediction.

## 2. Decide how to obtain treatment probabilities

**Randomized study.** Use the protocol probability of receiving the
program. For equal allocation, skip to step 3 and replace `ps = d$p_program`
with `ps = 0.5`. For a 2-to-1 allocation favoring the program, use
`ps = 2/3`. If probabilities vary by stratum, supply each participant's
design probability at every visit. The observed percentage treated can
differ from the protocol probability.

**Observational study.** In our example, treatment choice may depend on
age, starting function and prior therapy. These factors can also predict
subsequent scores. We use them to estimate each person's probability of
receiving the program, called the propensity score.

### Estimate one probability per person

The same baseline information appears on every row for a person.
Keep one row or use your separate baseline file. Counting all visits
would give people with longer follow-up extra influence on a decision
made only once.

```r
people <- d[!duplicated(d$id), c("id", "treatment", "age",
                                 "baseline", "prior")]
```

There are 129 people in usual care and 171 in the program.
In `estimate_ps()`, `treatment` identifies the assignment column and
`covariates` lists the baseline predictors for a logistic regression.
We inspect the original probabilities within each group before using them.

```r
prop <- estimate_ps(
  data = people, treatment = treatment,
  covariates = ~ age + baseline + prior
)
by_group <- split(prop$raw_scores, people$treatment)
sapply(by_group, range)
#>          -1      1
#> [1,] 0.1565 0.1615
#> [2,] 0.9228 0.9415
```

The two rows give the minimum and maximum in each group. Both
ranges lie inside the default limits of 0.01 and 0.99, so the scores
are unchanged.
Clipping an extreme probability cannot supply missing comparison subjects.

### Match the probabilities back to visits

Use the ID to match each visit to a row in `people`. This works even
when people have different numbers of visits or the rows change order.

```r
d$p_program <- prop$scores[match(d$id, people$id)]
head(d[, c("id", "month", "p_program")], 4)
#>   id month p_program
#> 1  1     3    0.6639
#> 2  1     6    0.6639
#> 3  1     9    0.6639
#> 4  1    12    0.6639
```

Pass the program probability for **both** groups. ALRD takes its complement
for usual care. Exclude post-treatment variables such as early follow-up
scores from the assignment model, even if they repeat on every row.

## 3. Fit the treatment contrast

Choose the two formulas to answer different questions. Which variables
might change the program's benefit? For `covariates` we use `~ u * b`.
This allows the difference between groups to vary with time, baseline
score and their interaction. Which variables help predict function in each
group? For `main_covariates` we also include age and prior therapy, allowing
their associations with function to change over time.

The first five arguments identify the data and the four columns that define
the study. The `time` column gives the actual visit month. The variable
`u` in the formulas sets the scale for interpreting changes. We supply
the probabilities from step 2 and initially assume a common correlation
between any two visits to the same person.

```r
fit <- fit_alrd(
  data = d, id = id, time = month,
  treatment = treatment, outcome = score,
  covariates = ~ u * b,
  main_covariates = ~ u * (a + b + prior),
  ps = d$p_program,
  covariance = "exchangeable"
)
```

ALRD fits an outcome regression in each group and averages their predictions
at the same covariate values. It uses residuals from the group each person
actually received to estimate the working covariance. It holds these
estimates fixed while fitting the treatment contrast.

### Choose and inspect the working covariance

Use `"exchangeable"` when residual measurements on the same person may
remain similarly correlated across follow-up. Omitting `rho` estimates
it from the data. To fix a prespecified correlation, add `rho = 0.5`
to the call. Inspect the result directly.

```r
round(fit$rho, 3)
#> [1] 0.657
fit$rho_estimation$estimated
#> [1] TRUE
fit$rho_estimation$converged
#> [1] TRUE
```

Here the estimated correlation is about 0.66. Both flags are true.
A fixed value can also have `converged = TRUE`, with `estimated = FALSE`.
If the data supply no visit pairs or essentially no residual variation,
the function warns and uses a fallback correlation (0.3 by default).
Read `fit$rho_estimation$reason` and examine the visits and outcome models.
There is one first-stage estimate, so increasing an iteration limit will
not resolve a fallback.

Use `covariance = "independence"` to work without within-person correlation.
Use `"ar1"` when closer visits should be more strongly correlated. With
time in months, visits at months 3 and 6 have correlation `rho^3`. If
`rho` describes one three-month interval, express `time` in those units.
See `?working_covariance` for custom structures.

## 4. Check overlap, weights and covariate balance

### Are both groups represented?

The graph uses the program probabilities supplied to `fit`. At each
probability, the height of a curve is the fraction of that group with
a score at or below that value. Look for ranges with few people in
one group. Estimates for those profiles may rely on very few comparisons.

```r
plot_overlap(object = fit, xlab = "Probability of receiving the program")
```

The ranges overlap, but some people in usual care had a high probability
of choosing the program. Use `alrd_diagnostics()` to inspect the largest
inverse probability weight in each group.

```r
by_arm <- alrd_diagnostics(object = fit)$by_arm
by_arm[, c("arm", "subjects", "min_received", "max_weight")]
#>       arm subjects min_received max_weight
#> 1 overall      300      0.07724     12.947
#> 2 control      129      0.07724     12.947
#> 3 treated      171      0.16153      6.191
```

One person's estimated probability of receiving usual care was only
0.077. Its reciprocal gives a weight of 12.95. Check influential
observations and the assignment model before interpreting the fit.

### Did weighting bring the groups closer at baseline?

Use `balance_alrd()` to compare pretreatment measurements. It matches
people by ID in `data` and counts each person once. A standardized mean
difference (SMD) closer to zero indicates more similar group means.

```r
bal <- balance_alrd(object = fit, data = d,
                    covariates = ~ age + baseline + prior)
data.frame(variable = bal$covariate,
           before = round(bal$smd_before, 3),
           after = round(bal$smd_after, 3))
#>   variable before  after
#> 1      age  0.427 -0.090
#> 2 baseline -0.484  0.014
#> 3    prior  0.583 -0.072
```

For prior therapy, the SMD changes from 0.583 to -0.072. The small
negative value means prior therapy is now slightly less common in the
weighted program group. If an important difference persists, revisit
the assignment model. Similar means cannot rule out unmeasured confounding.

## 5. Interpret the fit and predict at follow-up visits

Read the coefficients as differences in expected program benefit.
The intercept applies when both `u` and `b` are zero.

```r
round(coef(fit), 3)
#> ite_(Intercept)           ite_u           ite_b         ite_u:b
#>           2.874           2.901          -3.644          -1.927
```

At a starting score of 50, the estimated program advantage is 2.87 points
at month 3. It grows by 2.90 points to 5.77 at month 12. At month 3,
each ten-point increase in the starting score reduces the estimated
advantage by 3.64 points. The interaction (`ite_u:b`) says that the
change in benefit from month 3 to 12 is also 1.93 points smaller per
ten-point increase in starting score.

To attach the estimated ITE to each observed visit, pass the fitted
`object` to `predict_ite()`. With no `newdata`, the results follow the
training rows in order.

```r
d$effect <- predict_ite(object = fit, type = "ite")
head(d[, c("id", "month", "baseline", "effect")], 4)
#>   id month baseline effect
#> 1  1     3       43  5.425
#> 2  1     6       43  6.841
#> 3  1     9       43  8.258
#> 4  1    12       43  9.675
```

The effect column gives a fitted difference in means. A person contributes
an observed outcome under only one treatment, so the actual individual
difference is unobserved.

### Predict for new profiles

Suppose we want to compare people starting at scores of 40 and 65 on
the same visit schedule. Give each profile an ID. Recreate `u` and `b`
exactly as in training. We need only the contrast predictors to estimate
the visit effects. The ID and month also let us summarize and plot them.

```r
grid <- expand.grid(month = c(3, 6, 9, 12),
                    id = c("Baseline 40", "Baseline 65"))
grid$baseline <- ifelse(grid$id == "Baseline 40", 40, 65)
grid$b <- (grid$baseline - 50) / 10
grid$u <- (grid$month - 3) / 9
grid$effect <- predict_ite(object = fit, newdata = grid, type = "ite")
grid[, c("id", "month", "effect")]
#>            id month effect
#> 1 Baseline 40     3  6.518
#> 2 Baseline 40     6  8.127
#> 3 Baseline 40     9  9.737
#> 4 Baseline 40    12 11.346
#> 5 Baseline 65     3 -2.592
#> 6 Baseline 65     6 -2.589
#> 7 Baseline 65     9 -2.586
#> 8 Baseline 65    12 -2.582
```

At month 12, the estimated difference is 11.35 points for the first
profile and -2.58 points for the second. The negative value favors
usual care on this outcome scale. Use profiles supported by the data
in both groups.

### Compare trajectories and visit averages

A final-visit comparison can hide when a benefit emerged. Plot the
visit predictions together, then use `type = "average"` to give every
scheduled visit equal weight within each profile.

```r
plot_ite(object = fit, newdata = grid, xlab = "Month",
         ylab = "Program minus usual care (points)",
         main = "Program benefit by starting score")
```

```r
round(predict_ite(object = fit, newdata = grid, type = "average"), 2)
#> Baseline 40 Baseline 65
#>        8.93       -2.59
```

The average advantages across the four visits are 8.93 and -2.59 points.
A comparison of averages is easiest to interpret on the same schedule.
If someone missed visits, an average over their observed rows answers a
different question. Predicting on a common grid does not correct bias
from informative dropout.

## 6. Adapt the analysis to your study

Choose baseline confounders from what was known at assignment. Choose
candidate effect modifiers and the prediction schedule from your
scientific question. You can have ALRD estimate the scores internally
by replacing `ps = d$p_program` with
`ps_covariates = ~ age + baseline + prior`. This also lets the package
re-estimate the assignment model within training folds when tuning.

A causal interpretation requires well-defined treatments, consistency,
no interference, sufficient overlap and no unmeasured confounding given
the adjustment variables. The fitted curves are point estimates. They
do not quantify uncertainty or justify changing treatments at each visit.
For a prespecified small contrast, the model in step 3 may be all you need.

## Optional. Select among many effect modifiers with LASSO

Suppose age and prior therapy could also modify the program's effect.
We can let LASSO shrink less predictive contrast coefficients to zero.
This example uses the optional `glmnet` package. Install it first with
`install.packages("glmnet")` if necessary.

Keep the same centering when adding candidate interactions. Changing the
reference values can change which terms LASSO selects. We keep ordinary linear models for the outcomes
with `main_method = "lm"` so the selection applies only to the contrast.
The assignment model still includes all three baseline variables,
regardless of which modifiers LASSO retains. In a randomized trial, replace
`ps_covariates` with the protocol probability in `ps` here too.

```r
if (requireNamespace("glmnet", quietly = TRUE)) {
  sparse <- fit_alrd(
    data = d, id = id, time = month,
    treatment = treatment, outcome = score,
    covariates = ~ u * (a + b + prior),
    main_covariates = ~ u * (a + b + prior),
    main_method = "lm",
    ps_covariates = ~ age + baseline + prior,
    covariance = "exchangeable",
    penalty = "lasso", nfolds = 5, seed = 123,
    lambda_rule = "1se", refit = FALSE
  )
  print(sparse$lambda)
  print(sparse$selected_terms)
  print(round(coef(sparse), 3))
}
#> [1] 0.196
#> [1] "ite_(Intercept)" "ite_u"           "ite_b"
#> [4] "ite_u:b"
#> ite_(Intercept)           ite_u           ite_a           ite_b
#>           3.910           1.817           0.000          -0.563
#>       ite_prior         ite_u:a         ite_u:b     ite_u:prior
#>           0.000           0.000          -1.723           0.000
```

Five-fold cross-validation keeps each person's visits together. The seed
makes the split reproducible. The `"1se"` rule selects the largest penalty
whose average loss is within one standard error of the minimum. Use
`"min"` to select the penalty with the lowest average loss.

In this run, LASSO retains time, baseline score and their interaction,
plus the intercept. Age and prior therapy have zero contrast coefficients.
Selection alone cannot establish that a modifier has no effect.
With `refit = FALSE`, `coef(sparse)` reports the shrunken values used
for prediction. For example, the intercept is about 3.91 points at
month 3 and a starting score of 50. Setting `refit = TRUE` instead
re-estimates the selected coefficients without the penalty.

**Evaluating performance.** Internal cross-validation chooses a penalty.
It does not independently validate the entire two-stage procedure.
For a separate assessment, hold out people before fitting or use
`?validate_alrd` for an outer subject-level split. Supply baseline
predictors for score estimation inside the split, or the known trial
probabilities.

*Examples run with R 4.4.2 and ALRD 0.1.0.
See `?fit_alrd` and `?predict_ite` for all options.*
