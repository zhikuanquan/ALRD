#' Repeated function scores in a simulated observational study
#'
#' A fictional study follows 300 people for a year after they choose a
#' program or usual care. Each person has one baseline score and four
#' follow-up scores. Higher scores indicate better function. The score is
#' illustrative and has no clinical scale or prescribed bounds.
#'
#' @format A data frame with 1,200 rows and 10 columns, ordered by person
#'   and visit. The first seven columns represent observed data.
#'   \describe{
#'     \item{\code{id}}{Integer identifier, unique to each person.}
#'     \item{\code{month}}{Months since assignment, 3, 6, 9 or 12.}
#'     \item{\code{treatment}}{Baseline assignment, 1 for the program
#'       and -1 for usual care.}
#'     \item{\code{age}}{Age in years at baseline.}
#'     \item{\code{baseline}}{Function score in points before assignment.}
#'     \item{\code{prior}}{Previous therapy, 1 for yes and 0 for no.}
#'     \item{\code{score}}{Observed function score in points at this visit.}
#'     \item{\code{truth_ps}}{Probability of receiving the program.}
#'     \item{\code{truth_main}}{Arithmetic mean of the two potential
#'       outcome means at this visit, in points.}
#'     \item{\code{truth_ite}}{Program minus usual-care difference
#'       between the two potential outcome means at this visit, in points.}
#'   }
#'
#' @details
#' Use the first seven columns for an analysis. The last three are known
#' only because the data are simulated. Leave them out of the model
#' predictors. Each person has one assignment and the same baseline
#' measurements at all visits.
#'
#' Age and baseline score are independent discrete uniform draws from the
#' integers 30 through 70. Previous therapy is an independent Bernoulli
#' draw with probability 0.4. Write
#' \eqn{a=(\mathrm{age}-50)/10}{a = (age - 50) / 10},
#' \eqn{b=(\mathrm{baseline}-50)/10}{b = (baseline - 50) / 10},
#' \eqn{h=\mathrm{prior}}{h = prior} and
#' \eqn{u=(\mathrm{month}-3)/9}{u = (month - 3) / 9}.
#' Each person receives the program with probability \eqn{p} given by
#' \deqn{\log[p/(1-p)]=-0.2+0.35a-0.55b+0.7h.}{
#' log(p / (1 - p)) = -0.2 + 0.35 a - 0.55 b + 0.7 h.}
#'
#' The main effect \eqn{m} and contrast \eqn{\delta}{delta} are
#' \deqn{m=55+6u+7b-2a+2h,}{m = 55 + 6 u + 7 b - 2 a + 2 h,}
#' \deqn{\delta=2+3u-4b-2ub.}{delta = 2 + 3 u - 4 b - 2 u b.}
#' At a baseline score of 50 the true contrast increases from 2 points
#' at month 3 to 5 points at month 12. At a baseline score of 65 it is
#' -4 points at both visits. A positive contrast favors the program.
#'
#' For signed treatment \eqn{T}, the observed score is
#' \eqn{m + T\delta/2 + B + E}{m + T * delta / 2 + B + E}.
#' The person-specific intercept \eqn{B} and visit-specific error \eqn{E}
#' are independent centered Gaussian draws with standard deviations 4 and
#' 3 points, respectively. Both are independent of baseline variables and
#' assignment. People are independent and visit errors are independent
#' across visits. The conditional residual variance is 25 and the
#' within-person correlation is 16/25 = 0.64.
#'
#' @source Generated in R with seed 20261217. The generation script is
#'   `data-raw/alrd_study.R` in the source repository.
#' @seealso [estimate_ps()], [fit_alrd()], [predict_ite()]
#' @examples
#' data(alrd_study)
#' head(alrd_study[, 1:7])
#' people <- alrd_study[!duplicated(alrd_study$id), ]
#' table(people$treatment)
"alrd_study"
