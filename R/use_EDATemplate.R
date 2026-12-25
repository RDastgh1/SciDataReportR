#' Create a Quarto report for exploratory data analysis
#'
#' Start with a CSV or Excel file in Data/Raw and an edited codebook in
#' Data/Clean. Set `codebook: null` in the YAML for manual recoding.
#' Set `id` to exclude participant IDs, `group` to compare groups, and
#' `run_pca: true` after choosing the continuous measures.
#' Missing folders are created. Existing files are never overwritten.
#' @param filename The name to save the Quarto file as (default:
#'   "Reports/EDA_Report.qmd").
#' @return Invisibly returns `filename` after copying the template. Called
#'   for its side effect of creating the report file.
#' @export
#' @seealso [CreateProjectFolders()],
#'   [use_GetStartedScript()]
#' @examples
#' \donttest{
#' use_EDATemplate(filename = tempfile(fileext = ".qmd"))
#' }
use_EDATemplate <- function(filename = "Reports/EDA_Report.qmd") {
  template_path <- system.file("rmarkdown/templates/quarto/skeleton/EDATemplate.qmd", package = "SciDataReportR")
  .CopyStudyTemplate(template_path, filename)
}

.CopyStudyTemplate <- function(template_path, filename) {
  if (!nzchar(template_path)) stop("Template not found. Please reinstall the package.", call. = FALSE)
  if (!is.character(filename) || length(filename) != 1L || is.na(filename) || !nzchar(filename)) {
    stop("Supply a single filename.", call. = FALSE)
  }
  if (file.exists(filename)) stop("File already exists: ", filename, call. = FALSE)
  folder <- dirname(filename)
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) {
    stop("Could not create folder: ", folder, call. = FALSE)
  }
  if (!file.copy(template_path, filename, overwrite = FALSE)) {
    stop("Could not copy the template to ", filename, call. = FALSE)
  }
  message("Template copied to ", filename)
  if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    rstudioapi::navigateToFile(filename)
  }
  invisible(filename)
}
