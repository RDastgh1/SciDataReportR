#' Calculate robust M-scores for numeric variables
#'
#' Calculate median/MAD-based M-scores for selected numeric variables and return
#' both the transformed data and the parameters needed to review or reuse the
#' transformation.
#'
#' @param data A data frame.
#' @param variables Character vector of numeric variables to transform. If
#'   `NULL`, numeric variables are detected with [GetNumVars()].
#'   Ordered factors selected here use level ranks (1, 2, 3, ...).
#' @param ReturnCombinedData Set to `FALSE` to omit the original data and
#'   return only the scores and their settings. The default is `TRUE`.
#' @param names_prefix Prefix for generated M-score columns.
#' @param RetainLabels Logical; keep variable labels when possible.
#' @param RenameLabels Logical; rename generated labels when labels are retained.
#' @param center Logical; subtract the median before scaling.
#' @param scale Logical; divide by the median absolute deviation.
#' @param constant Scaling constant passed to \ifelse{latex}{\code{stats::mad()}}{\code{\link[stats:mad]{stats::mad()}}}.
#'
#' @return An object of class `"MScoreObj"`, a list with:
#'   - `Scores` and `MScores` contain the calculated scores.
#'   - `ScoreNames` gives the column names in variable order. If a name is
#'     already in use, a suffix such as `_2` or `_3` is added.
#'   - `CombinedData` and `DataWithM` contain the original data with the scores
#'     appended. Both are `NULL` when `ReturnCombinedData = FALSE`.
#'   - `NamesPrefix` records the prefix used for the scores.
#'   - `Parameters`: data frame with `Variable`, `N`, `Median`, and `MAD`
#'   - `Center`: logical flag used
#'   - `Scale`: logical flag used
#'   - `Constant`: MAD scaling constant used
#'
#' @param df \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @examples
#' df_Visit <- data.frame(CRP = c(2, 4, 6, NA), M_CRP = 1:4)
#' scores <- MScore_CreateObject(df_Visit, "CRP")
#' scores$ScoreNames
#' scores$CombinedData
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Biomarkers <- c("AXL", "Adiponectin", "Apolipoprotein_A1")
#'
#' scores <- MScore_CreateObject(df_All, variables = vars_Biomarkers)
#' head(scores$MScores)

#' @export
#' @seealso [MScore_Project()], [ZScore_CreateObject()],
#'   [PlotZScore()]
MScore_CreateObject <- function(data,
    variables = NULL,
    names_prefix = "M_",
    RetainLabels = TRUE,
    RenameLabels = TRUE,
    center = TRUE,
    scale = TRUE,
    constant = 1.4826,
    df = lifecycle::deprecated(),
    ReturnCombinedData = TRUE) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(df)) {
    lifecycle::deprecate_warn("19.15.0", "MScore_CreateObject(df)", "MScore_CreateObject(data)")
    data <- df
  }
  if (!missing(data)) df <- data
  .ValidateCombinedData(ReturnCombinedData)
  if (anyDuplicated(names(data))) stop("Each input column must have a unique name.")
  if (anyDuplicated(variables)) stop("Select each variable only once.")


  # Validate inputs

  if (!is.data.frame(df)) {
    stop("df must be a data frame.")
  }

  if (is.null(variables)) {
    if (!requireNamespace("SciDataReportR", quietly = TRUE)) {
      stop("SciDataReportR is required to auto-detect numeric variables via GetNumVars().")
    }

    variables <- SciDataReportR::GetNumVars(df, Ordinal = FALSE)
  }

  if (!is.character(variables)) {
    stop("variables must be a character vector of variable names.")
  }

  missing_vars <- setdiff(variables, names(df))

  if (length(missing_vars) > 0) {
    stop(
      "The following variables are not in df: ",
      paste(missing_vars, collapse = ", ")
    )
  }

  ordinal_maps <- .OrdinalMaps(df, variables)
  df <- .ApplyOrdinalMaps(df, ordinal_maps)
  is_num <- vapply(df[variables], is.numeric, logical(1))

  if (!all(is_num)) {
    warning(
      "Dropping non-numeric variables from M-score calculation: ",
      paste(variables[!is_num], collapse = ", ")
    )

    variables <- variables[is_num]
  }

  if (length(variables) == 0) {
    stop("No numeric variables available to calculate M-scores.")
  }

  if (!is.character(names_prefix) || length(names_prefix) != 1 || is.na(names_prefix)) {
    stop("names_prefix must be a single character string.")
  }

  if (!is.logical(RetainLabels) || length(RetainLabels) != 1 || is.na(RetainLabels)) {
    stop("RetainLabels must be TRUE or FALSE.")
  }

  if (!is.logical(RenameLabels) || length(RenameLabels) != 1 || is.na(RenameLabels)) {
    stop("RenameLabels must be TRUE or FALSE.")
  }

  if (!is.logical(center) || length(center) != 1 || is.na(center)) {
    stop("center must be TRUE or FALSE.")
  }

  if (!is.logical(scale) || length(scale) != 1 || is.na(scale)) {
    stop("scale must be TRUE or FALSE.")
  }

  if (!is.numeric(constant) || length(constant) != 1 || !is.finite(constant) || constant <= 0) {
    stop("constant must be a single positive numeric value.")
  }

  # Compute parameters

  medians <- vapply(
    df[variables],
    function(x) stats::median(x, na.rm = TRUE),
    numeric(1)
  )

  mads <- vapply(
    df[variables],
    function(x) {
      med <- stats::median(x, na.rm = TRUE)

      stats::mad(
        x,
        center = med,
        constant = constant,
        na.rm = TRUE
      )
    },
    numeric(1)
  )

  ns <- vapply(
    df[variables],
    function(x) sum(!is.na(x)),
    integer(1)
  )

  params <- data.frame(
    Variable = variables,
    N = ns,
    Median = medians,
    MAD = mads,
    stringsAsFactors = FALSE
  )

  .ApplyMScores(data, df, params, names_prefix, center, scale, constant,
                RetainLabels, RenameLabels, ReturnCombinedData, ordinal_maps)
}

.ApplyMScores <- function(data, df, params, names_prefix, center, scale, constant,
                          RetainLabels, RenameLabels, ReturnCombinedData, ordinal_maps,
                          preferred = NULL) {
  variables <- as.character(params$Variable)
  medians <- params$Median
  mads <- params$MAD
  # Compute M-scores

  transform_fun <- function(x, med, mad_value) {
    if (is.na(mad_value) || mad_value == 0) {
      mad_value <- NA_real_
    }

    out <- x

    if (center) {
      out <- out - med
    }

    if (scale) {
      if (is.na(mad_value)) {
        out[] <- NA_real_
      } else {
        out <- out / mad_value
      }
    }

    out
  }

  mscore_list <- mapply(
    FUN = transform_fun,
    df[variables],
    medians,
    mads,
    SIMPLIFY = FALSE
  )

  mscore_df <- as.data.frame(mscore_list, stringsAsFactors = FALSE)
  names(mscore_df) <- paste0(names_prefix, variables)

  # Handle labels

  if (RetainLabels && requireNamespace("Hmisc", quietly = TRUE)) {
    for (v in variables) {
      original_label <- Hmisc::label(df[[v]])

      if (!is.null(original_label) && nzchar(original_label)) {
        new_name <- paste0(names_prefix, v)

        if (RenameLabels) {
          Hmisc::label(mscore_df[[new_name]]) <- paste0(names_prefix, original_label)
        } else {
          Hmisc::label(mscore_df[[new_name]]) <- original_label
        }
      }
    }
  }

  # Return result

  output <- .ScoreOutput(data, mscore_df, ReturnCombinedData, preferred)

  out <- list(
    MScores = output$Scores,
    DataWithM = output$CombinedData,
    Parameters = params,
    Center = center,
    Scale = scale,
    Constant = constant
  )

  out <- c(out, output, list(NamesPrefix = names_prefix, OrdinalScores = ordinal_maps,
                              RetainLabels = RetainLabels, RenameLabels = RenameLabels))
  class(out) <- c("MScoreObj", class(out))

  out
}

#' @noRd
#' @export
CalcMScore <- function(...) {
  lifecycle::deprecate_soft("22.0.0", "CalcMScore()", "MScore_CreateObject()")
  MScore_CreateObject(...)
}
