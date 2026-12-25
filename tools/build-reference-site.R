# Run from the package root with the current package installed.
# Use Rscript tools/build-reference-site.R --repair after a regular pkgdown build.
options(browser = function(...) invisible(NULL), viewer = function(...) invisible(NULL),
  shiny.launch.browser = FALSE)
Sys.setenv(BROWSER = "false", R_BROWSER = "false", R_PDFVIEWER = "false")
destination <- Sys.getenv("SCIDATA_SITE_DIR")
settings <- if (nzchar(destination)) list(destination = destination) else list()
pkg <- pkgdown::as_pkgdown(".", override = settings)
case_sensitive <- !file.exists("namespace")
if (!case_sensitive) {
  # A redirect from plotForestFromTable.html can replace PlotForestFromTable.html.
  # Keep the aliases in R and omit only colliding redirects in local builds.
  canonical <- pkg$topics$name
  pkg$topics$alias <- lapply(pkg$topics$alias, function(aliases) {
    aliases[aliases %in% canonical | !tolower(aliases) %in% tolower(canonical)]
  })
}
if (!"--repair" %in% commandArgs(TRUE)) {
  pkgdown::build_site(pkg, preview = FALSE, install = FALSE, new_process = FALSE)
}
ref <- file.path(pkg$dst_path, "reference")
Redirect <- function(file) {
  if (tools::file_ext(file) != "html" || !file.exists(file)) return(FALSE)
  any(grepl('http-equiv="refresh"', readLines(file, warn = FALSE, n = 12L), fixed = TRUE))
}
files <- file.path(ref, pkg$topics$file_out)
broken <- pkg$topics$name[!file.exists(files) | vapply(files, Redirect, logical(1))]
topics <- unique(c(broken, setdiff(commandArgs(TRUE), "--repair")))
if (length(topics)) {
  stopifnot(all(topics %in% pkg$topics$name))
  # Render to a separate directory first. pkgdown skips a redirect in place.
  stage <- tempfile("reference-")
  temp_pkg <- pkgdown::as_pkgdown(".", override = list(destination = stage))
  temp_pkg$topics <- pkg$topics
  stopifnot(temp_pkg$dst_path != pkg$dst_path)
  pkgdown::build_reference(temp_pkg, topics = topics, devel = FALSE, preview = FALSE)
  for (topic in topics) {
    source <- file.path(temp_pkg$dst_path, "reference")
    pages <- list.files(source, full.names = TRUE)
    pages <- pages[basename(pages) == paste0(topic, ".html") |
      startsWith(basename(pages), paste0(topic, "-"))]
    stopifnot(length(pages) > 0L, !any(vapply(pages, Redirect, logical(1))),
      all(file.copy(pages, ref, overwrite = TRUE)))
  }
  pkgdown::build_llm_docs(pkg)
  pkgdown::build_search(pkg)
}
stopifnot(all(file.exists(files)), !any(vapply(files, Redirect, logical(1))))
message("Checked ", length(files), " reference pages for redirect collisions.")
