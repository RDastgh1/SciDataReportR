#' Calculate z-scores and save the mean and SD for each variable
#'
#' By default, subtract the sample mean and divide by the sample SD.
#' Missing values are excluded separately for each variable.
#'
#' @details
#' \deqn{z_i = \frac{x_i - \bar{x}}{s}}{z = (x - mean) / sd}
#'
#' Set `center = FALSE` to skip centering or `scale = FALSE` to skip scaling.
#' To express follow-up measurements relative to baseline, calculate the
#' parameters at baseline and pass the result to [ZScore_Project()].
#' Standardizing each visit separately centers each visit at zero.
#'
#' @seealso [ZScore_Project()] to apply stored parameters to new data, and
#'   [NormativeTScore_CreateModel()] when the reference values should also be
#'   adjusted for covariates such as age or education.
#'
#' @param data Data frame with variables to standardize.
#' @param variables Character vector of variable names. If NULL, uses
#'   SciDataReportR::GetNumVars(df).
#'   Ordered factors selected here use level ranks (1, 2, 3, ...).
#' @param ReturnCombinedData Set to `FALSE` to omit the original data and
#'   return only the scores and their settings. The default is `TRUE`.
#' @param names_prefix Prefix to prepend to variable names (default "Z_").
#' @param RetainLabels Logical; if TRUE and Hmisc is available, copy labels.
#' @param RenameLabels Logical; if TRUE, apply the same prefix to labels.
#' @param center Logical; if TRUE, subtract the mean.
#' @param scale Logical; if TRUE, divide by the SD.
#'
#' @return An object of class "ZScoreObj", a list with:
#'   - `Scores` and `ZScores` contain the calculated scores.
#'   - `ScoreNames` gives the column names in variable order. If a name is
#'     already in use, a suffix such as `_2` or `_3` is added.
#'   - `CombinedData` and `DataWithZ` contain the original data with the scores
#'     appended. Both are `NULL` when `ReturnCombinedData = FALSE`.
#'   - `NamesPrefix` records the prefix used for the scores.
#'   - Parameters: data frame with Variable, N, Mean, SD
#'   - Center: logical flag used
#'   - Scale: logical flag used
#'
#' @examples
#' df_Visit <- data.frame(CRP = c(2, 4, 6, NA), Z_CRP = 1:4)
#' scores <- ZScore_CreateObject(df_Visit, "CRP")
#' scores$ScoreNames
#' scores$CombinedData
#'
#' \donttest{
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' df_Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Biomarkers <- c("AXL", "Adiponectin", "Ferritin", "MMP7", "tau", "p_tau")
#'
#' z_obj <- ZScore_CreateObject(df_Labelled, variables = vars_Biomarkers)
#'
#' # The stored centering and scaling constants
#' FreezeTableHeader(z_obj$Parameters, full_width = TRUE)
#'
#' # Before standardizing: each biomarker has its own measurement scale.
#' PlotContinuousDistributions(
#'   df_Labelled, variables = vars_Biomarkers, ncol = 3
#' )
#'
#' # After standardizing: every variable shares the same SD scale.
#' PlotContinuousDistributions(
#'   z_obj$ZScores, variables = names(z_obj$ZScores), ncol = 3
#' )
#'
#' # Split the cohort and score the second half two different ways
#' set.seed(11)
#' rows_Train <- sample(nrow(df_Labelled), floor(nrow(df_Labelled) / 2))
#' df_Train <- df_Labelled[rows_Train, ]
#' df_New <- df_Labelled[-rows_Train, ]
#'
#' z_Train <- ZScore_CreateObject(df_Train, variables = vars_Biomarkers)
#'
#' # Right: apply the frozen training parameters
#' z_Projected <- ZScore_Project(
#'   df_New,
#'   variables = vars_Biomarkers,
#'   parameters = z_Train,
#'   ParameterInputType = "ZScoreObj"
#' )
#'
#' # Wrong: re-standardize the new data against itself
#' z_Restandardized <- ZScore_CreateObject(df_New, variables = vars_Biomarkers)
#'
#' df_Compare <- data.frame(
#'   Variable = vars_Biomarkers,
#'   TrainingMean = round(z_Train$Parameters$Mean, 3),
#'   TrainingSD = round(z_Train$Parameters$SD, 3),
#'   Projected = round(vapply(
#'     z_Projected$ZScores, function(x) mean(as.numeric(x), na.rm = TRUE),
#'     numeric(1)
#'   ), 3),
#'   Restandardized = round(vapply(
#'     z_Restandardized$ZScores, function(x) mean(as.numeric(x), na.rm = TRUE),
#'     numeric(1)
#'   ), 3),
#'   row.names = NULL
#' )
#'
#' # Every `Restandardized` mean is 0 by construction
#' FreezeTableHeader(df_Compare, full_width = TRUE)
#' }
#'
#' @param df \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @export
ZScore_CreateObject <- function(data,
    variables = NULL,
    names_prefix = "Z_",
    RetainLabels = TRUE,
    RenameLabels = TRUE,
    center = TRUE,
    scale = TRUE,
    df = lifecycle::deprecated(),
    ReturnCombinedData = TRUE) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(df)) {
    lifecycle::deprecate_warn("19.15.0", "ZScore_CreateObject(df)", "ZScore_CreateObject(data)")
    data <- df
  }
  if (!missing(data)) df <- data
  .ValidateCombinedData(ReturnCombinedData)
  if (anyDuplicated(names(data))) stop("Each input column must have a unique name.")
  if (anyDuplicated(variables)) stop("Select each variable only once.")
  if (!is.character(names_prefix) || length(names_prefix) != 1L || is.na(names_prefix)) {
    stop("names_prefix must be a single character string.")
  }

  # 1. Determine variables -------------------------------------------------
  if (is.null(variables)) {
    if (!requireNamespace("SciDataReportR", quietly = TRUE)) {
      stop("SciDataReportR is required to auto-detect numeric variables via GetNumVars().")
    }
    variables <- SciDataReportR::GetNumVars(df, Ordinal = FALSE)
  }

  missing_vars <- setdiff(variables, names(df))
  if (length(missing_vars) > 0) {
    stop("The following variables are not in df: ",
         paste(missing_vars, collapse = ", "))
  }

  maps <- .OrdinalMaps(df, variables)
  df <- .ApplyOrdinalMaps(df, maps)
  is_num <- vapply(df[variables], is.numeric, logical(1))
  if (!all(is_num)) {
    warning("Dropping non-numeric variables from standardization: ",
            paste(variables[!is_num], collapse = ", "))
    variables <- variables[is_num]
  }

  if (length(variables) == 0) {
    stop("No numeric variables available to standardize.")
  }

  # 2. Compute parameters --------------------------------------------------
  means <- vapply(df[variables], function(x) mean(x, na.rm = TRUE), numeric(1))
  sds   <- vapply(df[variables], function(x) stats::sd(x, na.rm = TRUE), numeric(1))
  ns    <- vapply(df[variables], function(x) sum(!is.na(x)), integer(1))

  params <- data.frame(
    Variable = variables,
    N        = ns,
    Mean     = means,
    SD       = sds,
    stringsAsFactors = FALSE
  )

  # 3. Compute standardized scores ----------------------------------------
  transform_fun <- function(x, m, s) {
    # protect against 0/NA SD
    if (is.na(s) || s == 0) s <- NA_real_

    # start from raw x
    out <- x

    if (center) {
      out <- out - m
    }
    if (scale) {
      # if s is NA after protection, result is NA
      if (is.na(s)) {
        out[] <- NA_real_
      } else {
        out <- out / s
      }
    }
    out
  }

  z_list <- mapply(
    FUN = transform_fun,
    df[variables],
    means,
    sds,
    SIMPLIFY = FALSE
  )

  z_df <- as.data.frame(z_list, stringsAsFactors = FALSE)
  names(z_df) <- paste0(names_prefix, variables)

  # 4. Handle labels -------------------------------------------------------
  if (RetainLabels && requireNamespace("Hmisc", quietly = TRUE)) {
    for (v in variables) {
      original_label <- Hmisc::label(df[[v]])
      if (!is.null(original_label) && nzchar(original_label)) {
        new_name <- paste0(names_prefix, v)
        if (RenameLabels) {
          Hmisc::label(z_df[[new_name]]) <- paste0(names_prefix, original_label)
        } else {
          Hmisc::label(z_df[[new_name]]) <- original_label
        }
      }
    }
  }

  # 5. Combine and return --------------------------------------------------
  output <- .ScoreOutput(data, z_df, ReturnCombinedData)
  if (!identical(output$ScoreNames, paste0("Z_", variables)) || names_prefix != "Z_") {
    attr(params, "ScoreNames") <- stats::setNames(output$ScoreNames, variables)
    attr(params, "NamesPrefix") <- names_prefix
  }
  if (length(maps)) attr(params, "OrdinalScores") <- maps

  out <- list(
    ZScores = output$Scores,
    DataWithZ = output$CombinedData,
    Parameters = params,
    Center     = center,
    Scale      = scale
  )
  out <- c(out, output, list(NamesPrefix = names_prefix))
  class(out) <- c("ZScoreObj", class(out))
  out
}

#' @noRd
#' @export
CalcZScore <- function(...) {
  lifecycle::deprecate_soft("22.0.0", "CalcZScore()", "ZScore_CreateObject()")
  ZScore_CreateObject(...)
}
