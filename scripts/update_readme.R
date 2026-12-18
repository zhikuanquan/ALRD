# Refresh the Markdown pages from the package root using the local code.
# Keep printed results in the walkthrough. The installed vignette and
# build_help.R include the figures, without storing plot files in the repo.
pkgload::load_all(quiet = TRUE, export_all = FALSE)
write_source <- function(path, target, preface = NULL) {
  x <- readLines(path, encoding = "UTF-8")
  header <- which(x == "---")
  stopifnot(length(header) >= 2L, header[1L] == 1L)
  x <- x[-seq_len(header[2L])]
  x <- x[trimws(x) != "\\newpage"]
  knitr::opts_chunk$set(error = FALSE, fig.keep = "none", fig.path = paste0(tempdir(), "/"))
  result <- knitr::knit(text = x, quiet = TRUE, envir = new.env(parent = globalenv()))

  lines <- strsplit(trimws(result), "\n", fixed = TRUE)[[1L]]
  lines <- sub("^``` r$", "```r", trimws(lines, which = "right"))
  keep <- nzchar(lines) | c(TRUE, nzchar(head(lines, -1L)))
  writeLines(c(preface, lines[keep]), target, useBytes = TRUE)
}

write_source("README.Rmd", "README.md")
guide <- rmarkdown::yaml_front_matter("vignettes/alrd-introduction.Rmd")
write_source("vignettes/alrd-introduction.Rmd", "docs/package_usage_guide.md", c(
  "# ALRD package usage guide", "",
  paste0("*", guide$author, "*"), "",
  "Run the plotting examples in R or view the figures in the installed tutorial",
  "with `vignette(\"alrd-introduction\", package = \"ALRD\")`.", ""
))
