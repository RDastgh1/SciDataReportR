
#' Update an existing codebook based on a given data frame
#'
#' Compare the columns in `data` with the entries in `codebook`. Check
#' `NewVariables`, `NotExistingVariables` and `MismatchedLabels` before using
#' `UpdatedCodebook`.
#'
#' @param data Data frame to check against the codebook.
#' @param codebook One row per variable. The only required column is `Variable`.
#'   Names must be unique and nonblank.
#' @param RemoveMissing Defaults to `TRUE`. Set `RemoveMissing = FALSE` when
#'   checking a subset of a larger dataset so the returned codebook retains
#'   variables outside the subset.
#' @param ReplaceLabels Set to `TRUE` to replace codebook labels with different
#'   labels attached to `data`. Unlabelled variables keep their codebook labels.
#'   Other columns are retained.
#'
#' @return A list with the updated codebook (`UpdatedCodebook`), variables added
#' (`NewVariables`), variables absent from `data` (`NotExistingVariables`) and
#' label differences before replacement (`MismatchedLabels`).
#'

#' @param Dataframe \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Codebook \strong{Deprecated} (since 19.15.0). Use \code{codebook} instead.
#' @examples
#' library(dplyr)
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' df_Subset <- df_All %>% dplyr::select(age, AXL)
#' review <- Codebook_Update(
#'   data = df_Subset, codebook = SampleVariableTypes,
#'   RemoveMissing = FALSE, ReplaceLabels = FALSE
#' )
#' review$NewVariables
#' head(review$NotExistingVariables)
#' review$MismatchedLabels
#'
#' @export
#' @seealso [Codebook_AddVariable()],
#'   [Codebook_CreateTemplate()],
#'   [VariableSelection()]
Codebook_Update <- function(data,
    codebook,
    RemoveMissing = TRUE,
    ReplaceLabels = FALSE,
    Dataframe = lifecycle::deprecated(),
    Codebook = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Dataframe)) {
    lifecycle::deprecate_warn("19.15.0", "Codebook_Update(Dataframe)", "Codebook_Update(data)")
    data <- Dataframe
  }
  if (!missing(data)) Dataframe <- data
  if (lifecycle::is_present(Codebook)) {
    lifecycle::deprecate_warn("19.15.0", "Codebook_Update(Codebook)", "Codebook_Update(codebook)")
    codebook <- Codebook
  }
  if (!missing(codebook)) Codebook <- codebook


  if (!is.data.frame(Dataframe) || !is.data.frame(Codebook) || !"Variable" %in% names(Codebook)) {
    stop("Supply a data frame and a codebook with a Variable column.")
  }
  Codebook$Variable <- as.character(Codebook$Variable)
  for (keys in list(names(Dataframe), Codebook$Variable)) {
    if (anyNA(keys) || any(!nzchar(trimws(keys))) || anyDuplicated(keys)) {
      stop("Data column names and codebook Variable entries must be unique and nonblank.")
    }
  }

  vars_MissingFromCodebook <- setdiff(names(Dataframe), Codebook$Variable)
  vars_MissingFromDataFrame <- setdiff(Codebook$Variable, names(Dataframe))
  if (RemoveMissing) {
    Codebook <- Codebook[Codebook$Variable %in% names(Dataframe), , drop = FALSE]
  }
  if (!"Label" %in% names(Codebook)) Codebook$Label <- Codebook$Variable
  Codebook$Label <- as.character(Codebook$Label)
  df_Template <- if (ncol(Dataframe)) Codebook_CreateTemplate(Dataframe) else {
    data.frame(Variable = character(), Label = character())
  }

  # Only attached labels can replace codebook labels.
  proposed <- df_Template$Label[match(Codebook$Variable, df_Template$Variable)]
  changed <- !is.na(proposed) & nzchar(trimws(proposed)) & proposed != Codebook$Variable &
    (is.na(Codebook$Label) | proposed != Codebook$Label)
  mismatched_labels <- data.frame(Variable = Codebook$Variable[changed],
                                  Label_old = Codebook$Label[changed],
                                  Label_new = proposed[changed])
  if (ReplaceLabels) Codebook$Label[changed] <- proposed[changed]

  if (length(vars_MissingFromCodebook)) {
    df_New <- df_Template[df_Template$Variable %in% vars_MissingFromCodebook, , drop = FALSE]
    # Keep existing column types when the template supplies only placeholders.
    for (field in intersect(names(Codebook), names(df_New))) {
      if (all(is.na(df_New[[field]]) | df_New[[field]] == "")) df_New[[field]] <- NULL
    }
    Codebook <- dplyr::bind_rows(Codebook, df_New)
  }

  # Return a list containing the updated codebook and relevant metadata
  list(
    UpdatedCodebook = Codebook,
    NewVariables = vars_MissingFromCodebook,
    NotExistingVariables = vars_MissingFromDataFrame,
    MismatchedLabels = mismatched_labels
  )
}
