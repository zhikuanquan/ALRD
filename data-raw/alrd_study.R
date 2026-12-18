# Recreate the public synthetic example from the ALRD source directory.
# Rscript --vanilla data-raw/alrd_study.R
set.seed(20261217L, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
alrd_study <- local({
  n <- 300L
  age <- sample(30:70, n, replace = TRUE)
  baseline <- sample(30:70, n, replace = TRUE)
  prior <- rbinom(n, 1L, 0.4)
  a <- (age - 50) / 10
  b <- (baseline - 50) / 10
  p <- plogis(-0.2 + 0.35 * a - 0.55 * b + 0.7 * prior)
  treatment <- 2L * rbinom(n, 1L, p) - 1L

  visits <- c(3L, 6L, 9L, 12L)
  id <- rep(seq_len(n), each = length(visits))
  month <- rep(visits, n)
  u <- (month - 3) / 9
  m <- 55 + 6 * u + 7 * b[id] - 2 * a[id] + 2 * prior[id]
  delta <- 2 + 3 * u - 4 * b[id] - 2 * u * b[id]
  intercept <- rnorm(n, sd = 4)
  noise <- rnorm(length(id), sd = 3)
  score <- m + treatment[id] * delta / 2 + intercept[id] + noise

  data.frame(id, month, treatment = treatment[id], age = age[id],
             baseline = baseline[id], prior = prior[id], score,
             truth_ps = p[id], truth_main = m, truth_ite = delta)
})
dir.create("data", showWarnings = FALSE)
save(alrd_study, file = "data/alrd_study.rda", version = 2, compress = "xz")
