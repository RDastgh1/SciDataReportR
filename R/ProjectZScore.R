#' Project standardized scores onto new data using external parameters
#'
#' Express new measurements relative to a reference sample. For example, fit
#' `ZScore_CreateObject()` in controls and apply those parameters to participants
#' with impairment. A score of 1 is one reference SD above the reference mean when
#' centering and scaling are enabled.
#'
#' @param data Data frame on which to project scores.
#' @param variables Character vector; if NULL, project onto all variables
#'   for which parameters exist and that are present in df.
#' @param parameters Source of parameters, interpreted by ParameterInputType:
#'   - "df_parameter": a data frame with cols Variable, N, Mean, SD
#'   - "ZScoreObj": output object from ZScore_CreateObject()
#'   - "ExternalDataframe": a raw reference data frame; parameters are
#'       estimated via ZScore_CreateObject() on that frame.
#' @param ParameterInputType Use `"ZScoreObj"` for the complete output of
#'   `ZScore_CreateObject()`, `"df_parameter"` for a parameter table or
#'   `"ExternalDataframe"` to estimate parameters from a separate dataset.
#' @param ReturnCombinedData Set to `FALSE` to omit the original data and
#'   return only the scores and their settings. The default is `TRUE`.
#' @param names_prefix Supply a prefix to rename the projected scores.
#'   Otherwise, use the fitted score names when available, or `"Z_"`.
#' @param RetainLabels Logical; if TRUE and Hmisc available, copy labels
#'   from df to new variables.
#' @param RenameLabels Logical; if TRUE, prefix labels the same way as names.
#' @param center Logical; used when ParameterInputType is "df_parameter"
#'   or "ExternalDataframe". Ignored for "ZScoreObj" (it uses stored flags).
#' @param scale Logical; same logic as `center`.
#'
#' @return List with same structure as ZScore_CreateObject():
#'   - `Scores` and `ZScores` contain the calculated scores.
#'   - `ScoreNames` gives the column names in variable order. If a name is
#'     already in use, a suffix such as `_2` or `_3` is added.
#'   - `CombinedData` and `DataWithZ` contain the original data with the scores
#'     appended. Both are `NULL` when `ReturnCombinedData = FALSE`.
#'   - `NamesPrefix` records the prefix used for the scores.
#'   - Parameters: parameter data frame actually used for projection
#'   - Center, Scale: flags used
#' @param df \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @examples
#' df_Visit <- data.frame(CRP = c(2, 4, 6, NA), Z_CRP = 1:4)
#' reference <- ZScore_CreateObject(df_Visit, "CRP")
#' scores <- ZScore_Project(data.frame(CRP = c(4, 8)), parameters = reference,
#'   ParameterInputType = "ZScoreObj")
#' scores$ScoreNames
#' scores$CombinedData
#'
#' library(dplyr)
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' vars_Biomarkers <- c("AXL", "Adiponectin")
#' reference <- ZScore_CreateObject(
#'   data = df_All %>% dplyr::filter(Diagnosis == "Control"),
#'   variables = vars_Biomarkers
#' )
#' projected <- ZScore_Project(
#'   data = df_All %>% dplyr::filter(Diagnosis == "Impaired"),
#'   parameters = reference, ParameterInputType = "ZScoreObj"
#' )
#' projected$Parameters
#' head(projected$ZScores)
#'
#' @export
#' @seealso [ZScore_CreateObject()],
#'   [PlotZScore()]
ZScore_Project <- function(data,
    variables = NULL,
    parameters,
    ParameterInputType = c("df_parameter", "ZScoreObj", "ExternalDataframe"),
    names_prefix = "Z_",
    RetainLabels = TRUE,
    RenameLabels = TRUE,
    center = TRUE,
    scale = TRUE,
    df = lifecycle::deprecated(),
    ReturnCombinedData = TRUE) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(df)) {
    lifecycle::deprecate_warn("19.15.0", "ZScore_Project(df)", "ZScore_Project(data)")
    data <- df
  }
  if (!missing(data)) df <- data
  .ValidateCombinedData(ReturnCombinedData)
  if (anyDuplicated(names(data))) stop("Each input column must have a unique name.")
  if (anyDuplicated(variables)) stop("Select each variable only once.")
  if (!is.character(names_prefix) || length(names_prefix) != 1L || is.na(names_prefix)) {
    stop("names_prefix must be a single character string.")
  }


  ParameterInputType <- match.arg(ParameterInputType)
  fitted_names <- NULL
  use_fitted_names <- missing(names_prefix)

  # 1. Resolve parameter data frame and center/scale flags -----------------

  if (ParameterInputType == "df_parameter") {

    if (!is.data.frame(parameters)) {
      stop("For ParameterInputType = 'df_parameter', `parameters` must be a data frame.")
    }
    param_df <- parameters
    param_center <- center
    param_scale  <- scale

  } else if (ParameterInputType == "ZScoreObj") {

    if (!is.list(parameters) || is.null(parameters$Parameters)) {
      stop("For ParameterInputType = 'ZScoreObj', `parameters` must be a ZScore_CreateObject() output.")
    }
    param_df <- parameters$Parameters
    if (use_fitted_names) {
      fitted_names <- parameters$ScoreNames
      if (is.null(fitted_names)) fitted_names <- names(parameters$ZScores)
      if (!is.null(parameters$NamesPrefix)) names_prefix <- parameters$NamesPrefix
    }
    param_center <- isTRUE(parameters$Center)
    param_scale  <- isTRUE(parameters$Scale)

    # if user passes conflicting center/scale, warn
    if (center != param_center || scale != param_scale) {
      warning("center/scale arguments differ from those used in the ZScoreObj; ",
              "using the flags stored in the ZScoreObj (Center = ",
              param_center, ", Scale = ", param_scale, ").")
    }

  } else if (ParameterInputType == "ExternalDataframe") {

    ref_df <- parameters
    cs <- ZScore_CreateObject(
      data            = ref_df,
      variables     = variables,
      names_prefix  = names_prefix,
      RetainLabels  = FALSE,
      RenameLabels  = FALSE,
      center        = center,
      scale         = scale,
      ReturnCombinedData = FALSE
    )
    param_df     <- cs$Parameters
    if (use_fitted_names) fitted_names <- cs$ScoreNames
    param_center <- cs$Center
    param_scale  <- cs$Scale

  } else {
    stop("Unknown ParameterInputType.")
  }

  required_cols <- c("Variable", "N", "Mean", "SD")
  missing_cols <- setdiff(required_cols, names(param_df))
  if (length(missing_cols) > 0) {
    stop("Parameter data frame must contain columns: ",
         paste(required_cols, collapse = ", "),
         ". Missing: ",
         paste(missing_cols, collapse = ", "))
  }

  if (anyDuplicated(param_df$Variable)) stop("Supply one parameter row per variable.")
  if (use_fitted_names && is.null(fitted_names)) {
    fitted_names <- attr(param_df, "ScoreNames", exact = TRUE)
    prefix <- attr(param_df, "NamesPrefix", exact = TRUE)
    if (!is.null(prefix)) names_prefix <- prefix
  }
  if (!is.null(names(fitted_names))) {
    fitted_names <- unname(fitted_names[as.character(param_df$Variable)])
  }
  if (!is.null(fitted_names) && length(fitted_names) != nrow(param_df)) {
    stop("The number of fitted score names must match the parameter rows.")
  }

  # 2. Determine variables to project -------------------------------------

  if (is.null(variables)) {
    variables <- intersect(param_df$Variable, names(df))
    if (length(variables) == 0) {
      stop("No overlap between parameter variables and df columns.")
    }
  } else {
    missing_in_df <- setdiff(variables, names(df))
    if (length(missing_in_df) > 0) {
      stop("The following variables are not in df: ",
           paste(missing_in_df, collapse = ", "))
    }
    missing_in_params <- setdiff(variables, param_df$Variable)
    if (length(missing_in_params) > 0) {
      stop("The following variables have no parameters: ",
           paste(missing_in_params, collapse = ", "))
    }
  }

  maps <- attr(param_df, "OrdinalScores", exact = TRUE)
  df <- .ApplyOrdinalMaps(df, maps)
  is_num <- vapply(df[variables], is.numeric, logical(1))
  if (!all(is_num)) {
    warning("Dropping non-numeric variables from projection: ",
            paste(variables[!is_num], collapse = ", "))
    variables <- variables[is_num]
  }
  if (length(variables) == 0) {
    stop("No numeric variables available to project scores.")
  }

  # Align params to variable order
  param_df_sub <- param_df[match(variables, param_df$Variable), ]
  means <- param_df_sub$Mean
  sds   <- param_df_sub$SD

  # 3. Compute projected scores -------------------------------------------

  transform_fun <- function(x, m, s, center_flag, scale_flag) {
    out <- x
    if (center_flag) {
      out <- out - m
    }
    if (scale_flag) {
      if (is.na(s) || s == 0) {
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
    MoreArgs = list(center_flag = param_center, scale_flag = param_scale),
    SIMPLIFY = FALSE
  )

  z_df <- as.data.frame(z_list, stringsAsFactors = FALSE)
  names(z_df) <- paste0(names_prefix, variables)

  # 4. Handle labels from df ----------------------------------------------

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

  preferred <- if (is.null(fitted_names)) names(z_df) else fitted_names[match(variables, param_df$Variable)]
  output <- .ScoreOutput(data, z_df, ReturnCombinedData, preferred)
  if (!identical(output$ScoreNames, paste0("Z_", variables)) || names_prefix != "Z_") {
    attr(param_df_sub, "ScoreNames") <- stats::setNames(output$ScoreNames, variables)
    attr(param_df_sub, "NamesPrefix") <- names_prefix
  } else {
    attr(param_df_sub, "ScoreNames") <- NULL
    attr(param_df_sub, "NamesPrefix") <- NULL
  }
  if (length(maps)) attr(param_df_sub, "OrdinalScores") <- maps

  out <- list(
    ZScores = output$Scores,
    DataWithZ = output$CombinedData,
    Parameters = param_df_sub,
    Center     = param_center,
    Scale      = param_scale
  )
  out <- c(out, output, list(NamesPrefix = names_prefix))
  class(out) <- c("ZScoreObj", class(out))
  out
}

#' @noRd
#' @export
Project_ZScore <- function(...) {
  lifecycle::deprecate_soft("22.0.0", "Project_ZScore()", "ZScore_Project()")
  ZScore_Project(...)
}
