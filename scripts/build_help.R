# Run from the package root after regenerating man/ and README.md.
# Supply ALRD_HELP_DIR to choose an alternative output directory.
pkgload::load_all(quiet = TRUE, export_all = FALSE)
version <- read.dcf("DESCRIPTION")[1, "Version"]
destination <- Sys.getenv("ALRD_HELP_DIR", file.path("output", paste0("help-", version)))
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
destination <- normalizePath(destination, mustWork = TRUE)

# Put the package and example data first, then list the reference by topic.
paths <- list.files("man", pattern = "[.]Rd$", full.names = TRUE)
paths <- unique(c(file.path("man", c("ALRD-package.Rd", "alrd_study.Rd")), paths))
topics <- tools::file_path_sans_ext(basename(paths))
pages <- paste0(topics, ".html")
index <- lapply(paths, tools::parse_Rd)
fields <- function(rd, tag) {
  keep <- vapply(rd, function(x) identical(attr(x, "Rd_tag"), tag), logical(1))
  vapply(rd[keep], function(x) paste(unlist(x), collapse = ""), character(1))
}
# A page can document several exported functions. Use aliases both for
# internal Rd links and to list the public functions on shared pages.
aliases <- lapply(index, fields, tag = "\\alias")
links <- setNames(rep(pages, lengths(aliases)), unlist(aliases))
exports <- getNamespaceExports("ALRD")
stopifnot(length(paths) > 0L, all(exports %in% names(links)), !anyDuplicated(names(links)))
titles <- vapply(index, fields, tag = "\\title", FUN.VALUE = character(1))
labels <- vapply(seq_along(topics), function(i) {
  paste(unique(c(topics[i], intersect(aliases[[i]], exports))), collapse = ", ")
}, character(1))

# Use R's local CSS and KaTeX distribution so help works offline.
assets <- file.path(R.home("doc"), "html", c("R.css", "katex"))
stopifnot(file.copy(assets, destination, recursive = TRUE, overwrite = TRUE))
for (i in seq_along(topics)) {
  page <- file.path(destination, pages[i])
  tools::Rd2HTML(index[[i]], out = page, package = "ALRD", Links = links,
                 stylesheet = "R.css", texmath = "katex")
  html <- readLines(page, warn = FALSE, encoding = "UTF-8")
  html <- gsub("https://cdn[.]jsdelivr[.]net/npm/katex@[^/]+/dist/katex[.]min[.]",
               "katex/katex.", html)
  writeLines(html, page)
}

# Execute the full tutorial against the local package and provide a shorter
# README with its relative tutorial link resolved within the same directory.
rmarkdown::render("vignettes/alrd-introduction.Rmd",
                  output_file = "alrd-user-guide.html", output_dir = destination,
                  envir = new.env(parent = globalenv()), quiet = TRUE)
readme <- file.path(destination, "README.html")
rmarkdown::pandoc_convert(normalizePath("README.md"), from = "markdown+tex_math_dollars",
                          to = "html5", output = readme, options = c(
                            "--standalone", "--mathml", "--css=R.css",
                            "--metadata=pagetitle:ALRD", "--metadata=lang:en"))
html <- readLines(readme, warn = FALSE, encoding = "UTF-8")
html <- sub("<body>", '<body class="container"><nav><a href="index.html">ALRD documentation</a></nav>',
            html, fixed = TRUE)
html <- gsub('href="docs/package_usage_guide.md"', 'href="alrd-user-guide.html"',
             html, fixed = TRUE)
writeLines(html, readme)

items <- sprintf('<li><a href="%s"><code>%s</code></a><br>%s</li>',
                 pages, labels, htmltools::htmlEscape(titles))
writeLines(c(
  '<!doctype html><html lang="en"><head><meta charset="utf-8">',
  '<meta name="viewport" content="width=device-width, initial-scale=1">',
  '<title>ALRD documentation</title><link rel="stylesheet" href="R.css">',
  '<style>li {margin-bottom: .75em} code {overflow-wrap: anywhere}</style>',
  '</head><body><div class="container"><main>',
  sprintf('<h1>ALRD %s</h1>', version),
  '<p>Estimate treatment contrasts for repeated continuous outcomes after a binary baseline assignment.</p>',
  '<h2>Getting started</h2><ul>',
  '<li><a href="README.html">Install ALRD and fit a first model</a></li>',
  '<li><a href="alrd-user-guide.html">Work through the tutorial with a simulated observational study</a></li></ul>',
  '<h2>Package, data and function reference</h2><ul>', items, '</ul>',
  '</main></div></body></html>'
), file.path(destination, "index.html"))
stopifnot(file.copy(file.path(destination, "index.html"),
                    file.path(destination, "00Index.html"), overwrite = TRUE))
cat("Documentation generated at", file.path(destination, "index.html"), "\n")
