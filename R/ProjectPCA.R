#' Project PCA scores onto new data
#'
#' Apply a fitted PCA solution to new observations. Use the full
#' `PCA_CreateObject()` result to reuse the training means, scales and scoring
#' weights. Set `require_all_vars = TRUE` when every fitted feature must be
#' present.
#'
#' @param data Data frame on which to project PCA scores. Fitted objects retain the
#'   training ranks for ordered levels. With a loading table, supply ordered factors
#'   with the same levels in the same order as the training data.
#' @param VarsToReduce Deprecated. Use `variables`.
#' @param variables Optional character vector of variable names to use.
#'   If NULL, uses all variables that appear in both Data and the PCA solution.
#' @param PCAInput Either:
#'   - the full object returned by PCA_CreateObject (when InputType = "PCAObj"), or
#'   - a loading table like PCA_CreateObject()$LoadingTable (when InputType = "LoadingTable").
#' @param InputType `"PCAObj"` uses the stored scoring information.
#'   `"LoadingTable"` uses loadings and calculates any requested centering and
#'   scaling from the new data. Scores from the two paths can differ.
#' @param center Logical; only used when InputType is "LoadingTable".
#'   For "PCAObj", the centering choice is taken from PCAInput$ScaleParams$center
#'   and this argument is ignored (with a warning if it conflicts).
#' @param require_all_vars If `TRUE`, require every fitted PCA variable for
#'   projection and reject nonnumeric variables. The default `FALSE` retains
#'   the historical partial-variable behavior.
#' @param scale Logical; only used when InputType is "LoadingTable".
#'   For "PCAObj", the scaling choice is taken from PCAInput$ScaleParams$scale
#'   and this argument is ignored (with a warning if it conflicts).
#'
#' @return A list with:
#'   \item{Scores}{Data frame of projected PCA scores.}
#'   \item{CombinedData}{Original Data with scores appended as new columns.}
#'   \item{LoadingsUsed}{Matrix of loadings used for projection.}
#'   \item{PCAObj}{PCA object used (if InputType is "PCAObj"), otherwise NULL.}
#'   \item{VarsUsed}{Variables used from Data for projection.}
#'   \item{Center}{Logical flag indicating whether centering was applied for projection.}
#'   \item{Scale}{Logical flag indicating whether scaling was applied for projection.}
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Lipids <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
#' PCA <- PCA_CreateObject(df_All, variables = vars_Lipids, rotate = "varimax")
#'
#' # Before scoring a follow-up visit, check that projecting the original
#' # measurements reproduces each participant's baseline scores.
#' projected <- PCA_Project(df_All, PCAInput = PCA, require_all_vars = TRUE)
#' all.equal(PCA$CombinedData[PCA$ScoreNames],
#'           projected$CombinedData[projected$ScoreNames], tolerance = 1e-8)
#'
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Projections use the fitted score names. Excluded rows retain NA scores.
#'   If a column already exists, the score gets a suffix such as `_2`. See `ScoreNames`.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#' @seealso [PCA_CreateObject()],
#'   [PCA_Plot()],
#'   [PCA_ExtractComponentSummary()]
PCA_Project <- function(data,
    variables = NULL,
    PCAInput,
    InputType = c("PCAObj", "LoadingTable"),
    center = TRUE,
    scale = TRUE,
    Data = lifecycle::deprecated(),
    require_all_vars = FALSE, ReturnCombinedData = TRUE,
    VarsToReduce = lifecycle::deprecated()) {
  if (lifecycle::is_present(VarsToReduce)) {
    if (!missing(variables)) stop("Supply only one of variables and VarsToReduce.")
    lifecycle::deprecate_warn("23.0.0", "PCA_Project(VarsToReduce)", "PCA_Project(variables)")
    variables <- VarsToReduce
  }
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PCA_Project(Data)", "PCA_Project(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data


  InputType <- match.arg(InputType)
  if (!is.logical(require_all_vars) || length(require_all_vars) != 1L || is.na(require_all_vars)) stop("require_all_vars must be TRUE or FALSE.")

  # 1. Resolve loadings/weights, variable names, and scale parameters ---------
  if (InputType == "PCAObj") {

    if (!is.list(PCAInput) || is.null(PCAInput$pcaresults)) {
      stop("For InputType = 'PCAObj', PCAInput must be the output of PCA_CreateObject().")
    }

    Data <- .ApplyOrdinalMaps(Data, PCAInput$Preprocessing$OrdinalScores)
    fit <- PCAInput$pcaresults

    if (is.null(fit$loadings)) {
      stop("PCA object does not contain loadings.")
    }

    loading_mat  <- as.matrix(unclass(fit$loadings))
    all_pca_vars <- rownames(loading_mat)

    # Use weights for scoring (matches psych::principal)
    if (is.null(fit$weights)) {
      stop("PCA object does not contain weights; cannot project consistently with psych::principal().")
    }
    weight_mat <- as.matrix(fit$weights)

    if (is.null(PCAInput$ScaleParams)) {
      stop("PCAInput is missing ScaleParams. Re run PCA_CreateObject with the updated version.")
    }

    scale_means   <- PCAInput$ScaleParams$means
    scale_sds     <- PCAInput$ScaleParams$sds
    train_center  <- isTRUE(PCAInput$ScaleParams$center)
    train_scale   <- isTRUE(PCAInput$ScaleParams$scale)

    # If user passes different center/scale, warn and override
    if (center != train_center || scale != train_scale) {
      warning(
        "center/scale arguments to PCA_Project() are ignored for InputType = 'PCAObj'. ",
        "Using Center = ", train_center, ", Scale = ", train_scale, " from PCAInput$ScaleParams."
      )
    }

  } else {

    LT <- PCAInput
    if (!is.data.frame(LT)) {
      stop("For InputType = 'LoadingTable', PCAInput must be a data frame of loadings.")
    }

    num_cols <- vapply(LT, is.numeric, logical(1))
    if (!any(num_cols)) {
      stop("LoadingTable does not contain numeric loading columns.")
    }

    loading_mat <- as.matrix(LT[, num_cols, drop = FALSE])

    if (!"Variable" %in% names(LT)) {
      stop("LoadingTable must contain a 'Variable' column with variable names.")
    }
    rownames(loading_mat) <- LT$Variable
    all_pca_vars <- LT$Variable
    Data <- .ScoreOrdinals(Data, all_pca_vars)

    # No weights / no stored scaling; rely on arguments
    weight_mat   <- NULL
    scale_means  <- NULL
    scale_sds    <- NULL
    train_center <- center
    train_scale  <- scale
  }

  # 2. Determine which variables to use --------------------------------------

  if (require_all_vars) {
    if (!is.null(variables) && !setequal(variables, all_pca_vars)) stop("require_all_vars requires all fitted PCA variables.")
    missing_vars <- setdiff(all_pca_vars, names(Data))
    if (length(missing_vars)) stop("Missing fitted PCA variables: ", paste(missing_vars, collapse = ", "))
    if (!all(vapply(Data[all_pca_vars], is.numeric, logical(1)))) stop("All fitted PCA variables must be numeric.")
    variables <- all_pca_vars
  }

  if (is.null(variables)) {
    variables <- intersect(all_pca_vars, names(Data))
    if (length(variables) == 0) {
      stop("No overlap between PCA variables and columns in Data.")
    }
  } else {
    missing_in_data <- setdiff(variables, names(Data))
    if (length(missing_in_data) > 0) {
      stop(
        "The following variables are not in Data: ",
        paste(missing_in_data, collapse = ", ")
      )
    }
    missing_in_pca <- setdiff(variables, all_pca_vars)
    if (length(missing_in_pca) > 0) {
      stop(
        "The following variables are not in the PCA solution: ",
        paste(missing_in_pca, collapse = ", ")
      )
    }
  }

  DataSubset <- Data[variables]

  is_num <- vapply(DataSubset, is.numeric, logical(1))
  if (!all(is_num)) {
    warning(
      "Dropping non numeric variables from projection: ",
      paste(variables[!is_num], collapse = ", ")
    )
    variables <- variables[is_num]
    DataSubset   <- DataSubset[variables]
  }

  if (length(variables) == 0) {
    stop("No numeric variables available for projection.")
  }

  if (!all(variables %in% all_pca_vars)) {
    missing_in_loadings <- setdiff(variables, all_pca_vars)
    stop(
      "The following variables do not have loadings/weights: ",
      paste(missing_in_loadings, collapse = ", ")
    )
  }

  # Align loadings/weights rows to variables
  if (InputType == "PCAObj") {
    loading_mat_use <- loading_mat[variables, , drop = FALSE]
    weight_mat_use  <- weight_mat[variables, , drop = FALSE]
  } else {
    loading_mat_use <- loading_mat[variables, , drop = FALSE]
    weight_mat_use  <- NULL
  }

  # 3. Prepare X matrix and apply training scaling if available --------------

  X <- as.matrix(DataSubset)

  if (InputType == "PCAObj") {

    if (train_center || train_scale) {
      if (!all(variables %in% names(scale_means)) ||
          !all(variables %in% names(scale_sds))) {
        stop("ScaleParams do not cover all variables. Check PCAInput$ScaleParams.")
      }
      mu  <- scale_means[variables]
      sig <- scale_sds[variables]

      if (train_center) {
        X <- sweep(X, 2, mu, FUN = "-")
      }
      if (train_scale) {
        sig[sig == 0 | is.na(sig)] <- 1
        X <- sweep(X, 2, sig, FUN = "/")
      }
    }

  } else {

    if (train_center || train_scale) {
      X <- scale(X, center = train_center, scale = train_scale)
    }
  }

  # 4. Compute scores --------------------------------------------------------

  if (InputType == "PCAObj") {
    # Use regression weights to match psych::principal scores
    Scores <- X %*% weight_mat_use
    colnames(Scores) <- colnames(weight_mat_use)
  } else {
    # Use loadings when only a loading table is available
    Scores <- X %*% loading_mat_use
    if (is.null(colnames(Scores))) {
      colnames(Scores) <- paste0("PC", seq_len(ncol(Scores)))
    }
  }

  Scores <- as.data.frame(Scores)
  Scores[!is.finite(as.matrix(Scores))] <- NA_real_
  preferred <- if (InputType == "PCAObj") PCAInput$ScoreNames
  output <- .ScoreOutput(data, Scores, ReturnCombinedData, preferred)
  colnames(loading_mat_use) <- output$ScoreNames

  out <- list(
    Scores       = output$Scores,
    ScoreNames   = output$ScoreNames,
    CombinedData = output$CombinedData,
    Diagnostics = output$Diagnostics,
    LoadingsUsed = loading_mat_use,
    PCAObj       = if (InputType == "PCAObj") fit else NULL,
    VarsUsed     = variables,
    Center       = train_center,
    Scale        = train_scale
  )
  class(out) <- c("ProjectPCAObj", class(out))
  out
}
