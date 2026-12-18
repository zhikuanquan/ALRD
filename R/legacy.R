# Print models saved by earlier development builds. Fitting is now exposed only through fit_alrd().
#' @export
print.lrd_fit <- function(x, ...) {
  cat("Longitudinal robust direct learning fit\n")
  .print_direct(x)
}
