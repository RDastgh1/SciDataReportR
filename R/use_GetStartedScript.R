#' Use the Get Started Script Template
#'
#' Copy the R script for setting up a project and creating a codebook.
#' Run the copied script from the project root. Put StudyData.csv in
#' Data/Raw. Review VariableTypesUnedited.csv and save the edited copy as
#' Data/Clean/VariableTypes.csv. The script also creates Reports/EDA_Report.qmd.
#' Missing folders are created. Existing files are never overwritten.
#' @param filename The name to save the R script as (default:
#'   "Scripts/script_GetStarted.R").
#' @return Invisibly returns `filename` after copying the template. Called
#'   for its side effect of creating the script file.
#' @export
#' @seealso [CreateProjectFolders()],
#'   [use_EDATemplate()],
#'   [KeepEnv()]
#' @examples
#' \donttest{
#' use_GetStartedScript(filename = tempfile(fileext = ".R"))
#' }
use_GetStartedScript <- function(filename = "Scripts/script_GetStarted.R") {
  template_path <- system.file("templates/script_GetStarted.R", package = "SciDataReportR")
  .CopyStudyTemplate(template_path, filename)
}
