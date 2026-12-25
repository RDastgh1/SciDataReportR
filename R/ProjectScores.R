#' Apply reference medians and median absolute deviations to new observations
#'
#' Use the same reference scale at each visit. A change from baseline can
#' disappear if each visit is centered on its own median.
#'
#' @param data Data frame containing the original measurement columns.
#' @param parameters A fitted [MScore_CreateObject()] result. The original
#'   centering, scaling and ordered level ranks are reused.
#' @param ReturnCombinedData Append the score columns to the original data.
#'   Set to FALSE to return just the scores and their settings.
#' @return An MScoreObj with Scores, MScores, ScoreNames, Parameters and the
#'   fitted settings. CombinedData and DataWithM preserve input rows and are
#'   NULL if not requested. Parameters describes the reference sample.
#'   A zero or missing reference MAD gives missing scores when scaling.
#' @examples
#' df_Baseline <- data.frame(Ab_42 = c(10, 11, 12, 13, 14))
#' df_FollowUp <- data.frame(Ab_42 = c(9, 10, 11, 12, 13))
#' reference <- MScore_CreateObject(df_Baseline, "Ab_42")
#' follow_up <- MScore_Project(df_FollowUp, parameters = reference)
#' # A value of 12 is at the baseline median at either visit.
#' follow_up$CombinedData
#' @seealso [ZScore_Project()]
#' @export
MScore_Project <- function(data, parameters, ReturnCombinedData = TRUE) {
  .ValidateCombinedData(ReturnCombinedData)
  if (!inherits(parameters, "MScoreObj") || !is.data.frame(parameters$Parameters) ||
      !all(c("Variable", "Median", "MAD") %in% names(parameters$Parameters))) {
    stop("Supply the fitted MScore_CreateObject() result as parameters.", call. = FALSE)
  }
  vars_Input <- parameters$Parameters$Variable
  if (!is.data.frame(data) || anyDuplicated(names(data)) || !length(vars_Input) ||
      anyDuplicated(vars_Input) || !all(vars_Input %in% names(data))) {
    stop("Supply all reference measurements with distinct column names.", call. = FALSE)
  }
  maps <- parameters$OrdinalScores
  df_Values <- .ApplyOrdinalMaps(data, maps)
  if (!all(vapply(df_Values[vars_Input], is.numeric, logical(1)))) {
    stop("Use numeric measurements or ordered categories recorded in the reference fit.",
         call. = FALSE)
  }
  .ApplyMScores(data, df_Values, parameters$Parameters, parameters$NamesPrefix,
                parameters$Center, parameters$Scale, parameters$Constant,
                !identical(parameters$RetainLabels, FALSE),
                !identical(parameters$RenameLabels, FALSE),
                ReturnCombinedData, maps, preferred = parameters$ScoreNames)
}

#' Project new observations onto fitted MCA dimensions
#'
#' Use the category coordinates from [MCA_CreateObject()] to compare visits
#' on the same axes. Calls the predict method for MCA from FactoMineR.
#' Reordering factor levels in the new data does not change the coordinates.
#'
#' @param data Data frame containing the original categorical variables.
#' @param MCAInput Fitted [MCA_CreateObject()] result with a CategoryMap.
#'   Recreate older objects that lack the map.
#' @param ReturnCombinedData Append coordinates to the new data, preserving
#'   input rows and existing columns. Set to FALSE to omit CombinedData.
#' @details A missing value uses the fitted missing category if available.
#'   Otherwise the row retains missing coordinates and a warning reports
#'   the number of affected rows. No imputation model is fitted to the new
#'   data. An observed category absent from the reference fit stops projection.
#' @return A list with Scores (coord and cos2 matrices), ScoreNames,
#'   CombinedData, VarsUsed and ExcludedRows (input row positions).
#' @examples
#' df_Baseline <- data.frame(
#'   Fatigue = c("Yes", "No", "Yes", "No", "Yes", "No"),
#'   Dizziness = c("Yes", "No", "No", "Yes", "Yes", "No")
#' )
#' reference <- MCA_CreateObject(df_Baseline, c("Fatigue", "Dizziness"))
#' df_FollowUp <- data.frame(Fatigue = c("Yes", "No"), Dizziness = c("No", "Yes"))
#' follow_up <- MCA_Project(df_FollowUp, MCAInput = reference)
#' follow_up$CombinedData
#' @export
MCA_Project <- function(data, MCAInput, ReturnCombinedData = TRUE) {
  .ValidateCombinedData(ReturnCombinedData)
  if (!is.list(MCAInput) || !inherits(MCAInput$mcaresults, "MCA") ||
      !length(MCAInput$CategoryMap)) {
    stop("Supply a fitted MCA_CreateObject() result with a CategoryMap.", call. = FALSE)
  }
  if (!requireNamespace("FactoMineR", quietly = TRUE)) stop("Install FactoMineR for MCA projection.")
  model <- MCAInput$mcaresults
  vars_Input <- names(MCAInput$CategoryMap)
  if (!is.data.frame(data) || anyDuplicated(names(data)) ||
      !all(vars_Input %in% names(data))) {
    stop("Supply all fitted MCA variables with distinct column names.", call. = FALSE)
  }
  df_Values <- as.data.frame(data[vars_Input])
  for (v in vars_Input) {
    df_Map <- MCAInput$CategoryMap[[v]]
    value <- as.character(df_Values[[v]])
    index <- match(value, df_Map$Value)
    unknown <- unique(value[is.na(index) & !is.na(value)])
    if (length(unknown)) {
      stop("Unknown category in ", v, " (", paste(unknown, collapse = ", "), ").",
           call. = FALSE)
    }
    df_Values[[v]] <- factor(df_Map$Fitted[index], levels = levels(model$call$X[[v]]))
  }
  keep <- stats::complete.cases(df_Values)
  if (any(!keep)) {
    warning(sum(!keep), " rows have missing values without a fitted category. Scores set to NA.",
            call. = FALSE)
  }
  coord <- cos2 <- matrix(NA_real_, nrow(data), length(MCAInput$ScoreNames),
                          dimnames = list(rownames(data), MCAInput$ScoreNames))
  if (any(keep)) {
    prediction <- stats::predict(model, newdata = df_Values[keep, , drop = FALSE])
    coord[keep, ] <- prediction$coord
    cos2[keep, ] <- prediction$cos2
  }
  output <- .ScoreOutput(data, coord, ReturnCombinedData)
  colnames(cos2) <- output$ScoreNames
  output$Scores <- list(coord = output$Scores, cos2 = cos2)
  output$VarsUsed <- vars_Input
  output$ExcludedRows <- which(!keep)
  output
}
