#' Create a reusable PCA object and visualizations
#'
#' Perform principal component analysis (PCA) on specified variables and return
#' reusable PCA results, scores, loading tables, combined data, and plots.
#'
#' @section Choosing a PCA method:
#' The default uses William Revelle's `psych::principal()`. It keeps enough
#' components to account for at least 85% of the variance before rotation.
#' Varimax redistributes this variance across orthogonal axes. This can make
#' it easier to see which measurements load together. Use `rotate = "none"`
#' to keep the axes in decreasing order of variance.
#'
#' Compare `LoadingHeatmap` and `Lollipop` to see the same loadings by
#' variable and component. The heatmap works well for larger panels.
#' `CombinedData` includes the original columns and the scores identified
#' by `ScoreNames`. Use [PCA_Project()] to score another cohort.
#'
#' @details
#' Missing data are not imputed by default. With the default
#' `MissingDataStrategy = "complete_cases"`, PCA is fit using only rows that
#' are complete across the final PCA variables, and rows with missing PCA inputs
#' receive `NA` component scores in `Scores` and `CombinedData`. To impute
#' missing values, set `MissingDataStrategy = "impute"` explicitly and choose
#' an imputation method with `ImputeMethod`.
#'
#' The function uses raw variable names internally, but by default uses variable
#' labels in human-facing outputs when labels are available. Variables with
#' zero or undefined standard deviation after preprocessing are dropped
#' automatically with a warning so PCA can continue without manual preprocessing.
#'
#' @param SuppressWarnings Deprecated. Use `suppress_warnings`.
#' @param data A data frame containing the variables for PCA.
#' @param VarsToReduce Deprecated. Use `variables`.
#' @param variables Character vector of raw variable names to include in PCA.
#' @param VariableCategories Optional vector used to color variables in the
#'   lollipop plot and mark rows in the loading heatmap. If supplied, it should be the same length and order
#'   as `variables`.
#' @param Relabel Logical. If `TRUE`, variable labels are used in output tables
#'   and plots when available. If `FALSE`, raw variable names are used. Default
#'   is `TRUE`.
#' @param variance_threshold Numeric threshold for cumulative variance used to select the
#'   number of components when `n_components = NULL`. Default is `0.85`.
#' @param scale Logical. If `TRUE`, variables are scaled by their standard
#'   deviation before PCA. Default is `TRUE`.
#' @param center Logical. If `TRUE`, variables are centered before PCA. Default
#'   is `TRUE`.
#' @param Ordinal Set to TRUE to include ordered factors or FALSE to exclude them.
#' @param TreatOrdinalAs Use ordered level ranks. The fitted object stores these scores for [PCA_Project()].
#'   Options are `"Continuous"`, `"Exclude"`. Supply only one ordinal option.
#' @param n_components Optional integer number of components to retain. If
#'   `NULL`, the number is selected using `variance_threshold`.
#' @param Mode Character. Either `"classic"` or `"omics"`. `"classic"` preserves
#'   the original `psych::principal()` behavior. `"omics"` uses capped PCA logic
#'   for higher-dimensional data.
#' @param backend Character. PCA backend to use. Options are `"psych"`,
#'   `"prcomp"`, and `"irlba"`. Default is `"psych"` for compatibility.
#' @param rotate Character. Rotation method. Options are `"varimax"` and
#'   `"none"`. Default is `"varimax"`.
#' @param maxComponents Integer. Maximum number of final components to retain in
#'   `"omics"` mode when `n_components = NULL`. Default is `20`.
#' @param maxScreeComponents Integer. Maximum number of components used to
#'   estimate and plot the scree curve in `"omics"` mode. Default is `20`.
#' @param VarianceFilter Optional numeric value for variance filtering before
#'   PCA in `"omics"` mode. If `VarianceFilterMethod = "top_n"`, keeps the top
#'   `VarianceFilter` measurements with the largest variances. If
#'   `VarianceFilterMethod = "variance_quantile"`, keeps variables with
#'   variance at or above the specified quantile.
#' @param VarianceFilterMethod Character. Either `"top_n"` or
#'   `"variance_quantile"`. Default is `"top_n"`.
#' @param MissingnessWarningThreshold Numeric threshold for warning about
#'   variable-level missingness. Default is `0.20`.
#' @param ParticipantMissingnessWarningThreshold Numeric threshold for warning
#'   about participant-level missingness. Default is `0.20`.
#' @param MissingDataStrategy Character. Missing-data handling strategy. Options
#'   are `"complete_cases"`, `"impute"`, and `"stop"`. Default is
#'   `"complete_cases"`, which fits PCA only on rows complete across the final
#'   PCA variables and returns `NA` PCA scores for incomplete rows.
#' @param ImputeMethod Character. Missing-data imputation method used only when
#'   `MissingDataStrategy = "impute"`. Options are `"missRanger"` and
#'   `"median"`. Default is `"missRanger"`.
#' @param MaxMissingForImputation Numeric value between 0 and 1. When
#'   `MissingDataStrategy = "impute"`, rows with missingness greater than this
#'   value across the final PCA variables are excluded from PCA scoring and
#'   receive `NA` component scores. Default is `0.20`, meaning rows can be
#'   imputed if at least 80 percent of PCA variables are observed.
#' @param ImputeRowsWithAllMissing Logical. If `FALSE`, rows with 100 percent
#'   missingness across PCA variables are not imputed even if
#'   `MaxMissingForImputation = 1`. Default is `FALSE`.
#' @param imputeMethod \strong{Deprecated} (since 19.15.0). Use `ImputeMethod`
#'   instead. If supplied, it sets `ImputeMethod` and uses
#'   `MissingDataStrategy = "impute"` unless `MissingDataStrategy` was
#'   explicitly set.
#' @param suppress_warnings Logical. If `TRUE`, suppresses PCA-specific warning
#'   messages from this function. Default is `FALSE`.
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{p_scree}{A ggplot scree and cumulative variance plot.}
#'   \item{pcaresults}{The PCA result object. In `"classic"` mode this is a
#'   `psych::principal()` result after `psych::fa.sort()`. In `"omics"` mode
#'   with `"prcomp"` or `"irlba"`, this is a harmonized list containing loadings,
#'   scores, scoring weights (matching PCA_Project), variance information,
#'   backend, mode, and rotation.}
#'   \item{LoadingTable}{A data frame of component loadings with raw variable
#'   names, labels, and duplicate-safe plot labels.}
#'   \item{Scores}{A data frame of component scores aligned to the original row
#'   order of `Data`. Rows not used for PCA scoring receive `NA` scores.}
#'   \item{CombinedData}{The original input data with component scores appended.}
#'   \item{LoadingHeatmap}{A ggplot of all retained loadings. Color indicates
#'   direction and magnitude. Optional dots show variable categories.}
#'   \item{Lollipop}{A ggplot lollipop loading plot.}
#'   \item{ScaleParams}{A list containing centering and scaling parameters.}
#'   \item{VarsUsed}{Character vector of variables actually used in PCA after
#'   preprocessing.}
#'   \item{VarianceTable}{A variance table used for optional omics variance
#'   filtering, or `NULL`.}
#'   \item{Preprocessing}{A list documenting variables dropped during
#'   preprocessing, missingness summaries, rows used for PCA, rows excluded from
#'   PCA, and rows imputed.}
#'   \item{Mode}{The PCA mode used.}
#'   \item{Backend}{The PCA backend used.}
#'   \item{Center}{Logical flag indicating whether centering was used.}
#'   \item{Scale}{Logical flag indicating whether scaling was used.}
#' }
#'
#' @references
#' PCA uses `psych::principal()`, `stats::prcomp()` or
#' `irlba::prcomp_irlba()`, depending on the selected backend. Random forest
#' imputation uses `missRanger`.
#'
#' Revelle W (2026). psych: Procedures for Psychological, Psychometric, and
#' Personality Research. Northwestern University, Evanston, Illinois. R
#' package version 2.6.4. \doi{10.32614/CRAN.package.psych}
#'
#' Baglama J, Reichel L, Lewis B (2026). irlba: Fast Truncated Singular
#' Value Decomposition and Principal Components Analysis for Large Dense and
#' Sparse Matrices. R package version 2.3.7.
#' \doi{10.32614/CRAN.package.irlba}
#'
#' Mayer M (2024). missRanger: Fast Imputation of Missing Values. R package
#' version 2.6.1. \doi{10.32614/CRAN.package.missRanger}
#'
#' R Core Team (2026). R: A Language and Environment for Statistical
#' Computing. R Foundation for Statistical Computing, Vienna, Austria.
#'
#' @examples
#' # Do the ten lipoproteins all vary together?
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Lipids <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
#' PCA <- PCA_CreateObject(df_All, variables = vars_Lipids, rotate = "varimax")
#'
#' # Read across each row. Which lipoproteins have a large loading on RC1?
#' # Compare apolipoprotein E with apolipoprotein A-1.
#' PCA$p_scree
#' PCA$LoadingHeatmap
#' PCA$Lollipop
#' PCA$LoadingTable[c("Labels", PCA$ScoreNames)]
#'
#' # Each row still represents the same participant.
#' head(PCA$CombinedData[c("Diagnosis", PCA$ScoreNames)])
#'
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param seed Random seed for imputation, default 23492L.
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Excluded rows retain NA scores. Existing columns are preserved. New names
#'   receive suffixes such as `_2` on conflict. See `ScoreNames` for the final names.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#' @seealso [FeatureSet_AnnotateSignatures()],
#'   [FeatureSet_AnalyzeORA()],
#'   [MCA_CreateObject()],
#'   [CreateClusterModel_MCA_MClust()]
#' @param minThresh Deprecated. Use `variance_threshold`.
#' @param numComponents Deprecated. Use `n_components`.
PCA_CreateObject <- function(data,
    variables,
    VariableCategories = NULL,
    Relabel = TRUE,
    variance_threshold = 0.85,
    scale = TRUE,
    center = TRUE,
    Ordinal = NULL,
    n_components = NULL,
    Mode = c("classic", "omics"),
    backend = c("psych", "prcomp", "irlba"),
    rotate = c("varimax", "none"),
    maxComponents = 20,
    maxScreeComponents = 20,
    VarianceFilter = NULL,
    VarianceFilterMethod = c("top_n", "variance_quantile"),
    MissingnessWarningThreshold = 0.2,
    ParticipantMissingnessWarningThreshold = 0.2,
    MissingDataStrategy = c("complete_cases", "impute", "stop"),
    ImputeMethod = c("missRanger", "median"),
    MaxMissingForImputation = 0.2,
    ImputeRowsWithAllMissing = FALSE,
    suppress_warnings = FALSE,
    imputeMethod = lifecycle::deprecated(),
    seed = 23492L,
    Data = lifecycle::deprecated(), ReturnCombinedData = TRUE,
    VarsToReduce = lifecycle::deprecated(),
    minThresh = lifecycle::deprecated(),
    numComponents = lifecycle::deprecated(),
    TreatOrdinalAs = "Continuous",
    SuppressWarnings = lifecycle::deprecated()) {
  if (lifecycle::is_present(SuppressWarnings)) {
    if (!missing(suppress_warnings)) stop("Supply only one of SuppressWarnings and suppress_warnings.")
    lifecycle::deprecate_warn("23.0.0", "PCA_CreateObject(SuppressWarnings)", "PCA_CreateObject(suppress_warnings)")
    suppress_warnings <- SuppressWarnings
  }
  SuppressWarnings <- suppress_warnings
  if (!missing(minThresh)) {
    if (!missing(variance_threshold)) stop("Supply only one of variance_threshold and minThresh.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "PCA_CreateObject(minThresh)", "PCA_CreateObject(variance_threshold)")
    variance_threshold <- minThresh
  }
  .ValidateProportion(variance_threshold, "variance_threshold", allow_zero = FALSE)
  if (!missing(numComponents)) {
    if (!missing(n_components)) stop("Supply only one of n_components and numComponents.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "PCA_CreateObject(numComponents)", "PCA_CreateObject(n_components)")
    n_components <- numComponents
  }
  .ValidateComponentCount(n_components)

  if (lifecycle::is_present(VarsToReduce)) {
    if (!missing(variables)) stop("Supply only one of variables and VarsToReduce.")
    lifecycle::deprecate_warn("23.0.0", "PCA_CreateObject(VarsToReduce)", "PCA_CreateObject(variables)")
    variables <- VarsToReduce
  }
  ordinal_mode <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
    c("Continuous", "Exclude"))
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PCA_CreateObject(Data)", "PCA_CreateObject(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data


  missing_data_strategy_missing <- missing(MissingDataStrategy)

  Mode <- match.arg(Mode)
  backend <- match.arg(backend)
  if (Mode == "classic" && backend != "psych") {
    if (!SuppressWarnings) warning("Classic PCA uses psych. Set Mode = 'omics' to use ", backend, ".")
    backend <- "psych"
  }
  rotate <- match.arg(rotate)
  VarianceFilterMethod <- match.arg(VarianceFilterMethod)
  MissingDataStrategy <- match.arg(MissingDataStrategy)

  if (lifecycle::is_present(imputeMethod)) {
    lifecycle::deprecate_warn(
      "19.15.0", "PCA_CreateObject(imputeMethod)", "PCA_CreateObject(ImputeMethod)",
      details = paste0(
        "Because imputeMethod was supplied, MissingDataStrategy is set to ",
        "'impute' unless MissingDataStrategy was explicitly provided."
      )
    )
    if (!is.null(imputeMethod)) {
      if (!is.character(imputeMethod) || length(imputeMethod) != 1) {
        stop("imputeMethod must be NULL or a single character value.")
      }

      ImputeMethod <- imputeMethod

      if (missing_data_strategy_missing) {
        MissingDataStrategy <- "impute"
      }
    }
  }

  ImputeMethod <- match.arg(ImputeMethod)

  if (Mode == "omics" && backend == "psych" && !SuppressWarnings) {
    warning(
      "Mode = 'omics' works best with backend = 'irlba' or backend = 'prcomp'. ",
      "backend = 'psych' is allowed for compatibility, but may be slow with high-dimensional omics data."
    )
  }

  if (!is.data.frame(Data)) {
    stop("Data must be a data frame.")
  }

  if (!is.character(variables) || length(variables) == 0) {
    stop("variables must be a non-empty character vector of variable names.")
  }

  if (!is.logical(Relabel) || length(Relabel) != 1) {
    stop("Relabel must be a single logical value: TRUE or FALSE.")
  }

  if (!is.logical(SuppressWarnings) || length(SuppressWarnings) != 1) {
    stop("SuppressWarnings must be a single logical value: TRUE or FALSE.")
  }

  if (!is.logical(ImputeRowsWithAllMissing) || length(ImputeRowsWithAllMissing) != 1) {
    stop("ImputeRowsWithAllMissing must be a single logical value: TRUE or FALSE.")
  }

  if (!is.numeric(MaxMissingForImputation) ||
      length(MaxMissingForImputation) != 1 ||
      is.na(MaxMissingForImputation) ||
      MaxMissingForImputation < 0 ||
      MaxMissingForImputation > 1) {
    stop("MaxMissingForImputation must be a single numeric value between 0 and 1.")
  }

  # Validate inputs

  missing_vars <- setdiff(variables, colnames(Data))

  if (length(missing_vars) > 0) {
    stop(
      "Some variables are missing from Data: ",
      paste(missing_vars, collapse = ", ")
    )
  }

  if (!is.null(VariableCategories) && length(VariableCategories) != length(variables)) {
    stop(
      "VariableCategories must be NULL or the same length as variables. ",
      "Received ", length(VariableCategories), " categories for ",
      length(variables), " variables."
    )
  }

  # Prepare labels

  Data <- ReplaceMissingLabels(Data)

  lbls <- sjlabelled::get_label(Data)

  if (is.null(lbls)) {
    lbls <- rep("", ncol(Data))
    names(lbls) <- colnames(Data)
  }

  lbls[is.na(lbls)] <- ""
  lbls[lbls == ""] <- colnames(Data)[lbls == ""]

  LabelCodebook <- data.frame(
    Variable = colnames(Data),
    Labels = as.character(lbls),
    stringsAsFactors = FALSE
  )

  if (!Relabel) {
    LabelCodebook$Labels <- LabelCodebook$Variable
  }

  # Prepare data

  VarsOriginal <- variables
  VariableCategoryTable <- NULL

  if (!is.null(VariableCategories)) {
    VariableCategoryTable <- data.frame(
      Variable = variables,
      Category = as.character(VariableCategories),
      stringsAsFactors = FALSE
    )
  }

  ordinal_maps <- .OrdinalMaps(Data, variables)
  if (ordinal_mode == "Exclude" && length(ordinal_maps)) {
    keep <- !variables %in% names(ordinal_maps)
    variables <- variables[keep]
    if (!length(variables)) stop("No variables remain after excluding ordered factors.")
    if (!is.null(VariableCategories)) VariableCategories <- VariableCategories[keep]
  }
  DataSubset <- .ApplyOrdinalMaps(Data[variables], ordinal_maps)

  is_num <- vapply(DataSubset, is.numeric, logical(1))
  dropped_non_numeric <- variables[!is_num]

  if (length(dropped_non_numeric) > 0) {
    if (!SuppressWarnings) {
      warning(
        "Dropping non-numeric PCA variables: ",
        paste(dropped_non_numeric, collapse = ", ")
      )
    }

    variables <- variables[is_num]
    DataSubset <- DataSubset[variables]
  }

  if (length(variables) < 2) {
    stop("At least 2 numeric variables are required for PCA.")
  }

  if (Mode == "classic" &&
      length(variables) > nrow(DataSubset) &&
      !SuppressWarnings) {
    warning(
      "Detected high-dimensional PCA setting: ",
      length(variables), " variables and ", nrow(DataSubset), " rows. ",
      "Classic mode preserves the original psych::principal() behavior, but ",
      "Mode = 'omics' may be much faster and more stable."
    )
  }

  variable_missingness <- colMeans(is.na(DataSubset))
  participant_missingness <- rowMeans(is.na(DataSubset))

  high_missing_vars <- names(variable_missingness)[
    variable_missingness > MissingnessWarningThreshold
  ]

  high_missing_participants <- which(
    participant_missingness > ParticipantMissingnessWarningThreshold
  )

  if (length(high_missing_vars) > 0 && !SuppressWarnings) {
    warning(
      length(high_missing_vars),
      " PCA variables have missingness above ",
      MissingnessWarningThreshold,
      ": ",
      paste(high_missing_vars, collapse = ", "),
      ". Consider filtering before PCA."
    )
  }

  if (length(high_missing_participants) > 0 && !SuppressWarnings) {
    warning(
      length(high_missing_participants),
      " rows have missingness above ",
      ParticipantMissingnessWarningThreshold,
      ". MissingDataStrategy controls whether these rows are excluded, imputed, or trigger an error."
    )
  }

  # Optional variance filtering

  VarianceTable <- NULL
  dropped_by_variance_filter <- character(0)

  if (Mode == "omics" && !is.null(VarianceFilter)) {
    variable_variance <- vapply(
      DataSubset,
      stats::var,
      numeric(1),
      na.rm = TRUE
    )

    VarianceTable <- data.frame(
      Variable = names(variable_variance),
      Variance = as.numeric(variable_variance),
      stringsAsFactors = FALSE
    ) %>%
      dplyr::arrange(dplyr::desc(Variance))

    if (VarianceFilterMethod == "top_n") {
      if (!is.numeric(VarianceFilter) ||
          length(VarianceFilter) != 1 ||
          VarianceFilter < 1) {
        stop("When VarianceFilterMethod = 'top_n', VarianceFilter must be a single positive number.")
      }

      VarsKeep <- VarianceTable %>%
        dplyr::slice_head(n = as.integer(VarianceFilter)) %>%
        dplyr::pull(Variable)
    }

    if (VarianceFilterMethod == "variance_quantile") {
      if (!is.numeric(VarianceFilter) ||
          length(VarianceFilter) != 1 ||
          VarianceFilter < 0 ||
          VarianceFilter > 1) {
        stop(
          "When VarianceFilterMethod = 'variance_quantile', ",
          "VarianceFilter must be a single numeric value between 0 and 1."
        )
      }

      variance_cutoff <- stats::quantile(
        variable_variance,
        probs = VarianceFilter,
        na.rm = TRUE
      )

      VarsKeep <- VarianceTable %>%
        dplyr::filter(Variance >= variance_cutoff) %>%
        dplyr::pull(Variable)
    }

    dropped_by_variance_filter <- setdiff(variables, VarsKeep)

    DataSubset <- DataSubset[VarsKeep]
    variables <- VarsKeep
  }

  if (length(variables) < 2) {
    stop("Fewer than 2 PCA variables remain after variance filtering.")
  }

  participant_missingness_final_vars <- rowMeans(is.na(DataSubset))
  complete_case_rows <- which(stats::complete.cases(DataSubset))
  incomplete_case_rows <- which(!stats::complete.cases(DataSubset))

  rows_imputed <- integer(0)
  rows_excluded_missing <- integer(0)
  rows_too_missing_to_impute <- integer(0)
  rows_all_missing <- which(participant_missingness_final_vars == 1)

  # Handle missing data

  if (MissingDataStrategy == "stop" && anyNA(DataSubset)) {
    stop(
      "MissingDataStrategy = 'stop' but missing values were found in PCA variables. ",
      "Use MissingDataStrategy = 'complete_cases' to score only complete rows, ",
      "or MissingDataStrategy = 'impute' to impute eligible rows."
    )
  }

  if (MissingDataStrategy == "complete_cases") {
    rows_used_for_pca <- complete_case_rows
    rows_excluded_missing <- incomplete_case_rows

    if (length(rows_excluded_missing) > 0 && !SuppressWarnings) {
      warning(
        length(rows_excluded_missing),
        " rows have missing values in PCA variables and will receive NA PCA scores. ",
        "Set MissingDataStrategy = 'impute' to impute eligible rows."
      )
    }

    DataForPCA <- DataSubset[rows_used_for_pca, , drop = FALSE]
  }

  if (MissingDataStrategy == "stop") {
    rows_used_for_pca <- seq_len(nrow(DataSubset))
    DataForPCA <- DataSubset
  }

  if (MissingDataStrategy == "impute") {
    rows_eligible_for_imputation <- which(
      participant_missingness_final_vars <= MaxMissingForImputation
    )

    if (!ImputeRowsWithAllMissing) {
      rows_eligible_for_imputation <- setdiff(
        rows_eligible_for_imputation,
        rows_all_missing
      )
    }

    rows_used_for_pca <- rows_eligible_for_imputation
    rows_excluded_missing <- setdiff(seq_len(nrow(DataSubset)), rows_used_for_pca)
    rows_too_missing_to_impute <- which(
      participant_missingness_final_vars > MaxMissingForImputation
    )

    if (!ImputeRowsWithAllMissing) {
      rows_too_missing_to_impute <- union(
        rows_too_missing_to_impute,
        rows_all_missing
      )
    }

    rows_too_missing_to_impute <- sort(unique(rows_too_missing_to_impute))

    DataForPCA <- DataSubset[rows_used_for_pca, , drop = FALSE]

    rows_imputed <- rows_used_for_pca[
      !stats::complete.cases(DataSubset[rows_used_for_pca, , drop = FALSE])
    ]

    if (length(rows_excluded_missing) > 0 && !SuppressWarnings) {
      warning(
        length(rows_excluded_missing),
        " rows exceeded the allowed missingness threshold for imputation and will receive NA PCA scores. ",
        "Current MaxMissingForImputation = ",
        MaxMissingForImputation,
        "."
      )
    }

    if (anyNA(DataForPCA)) {
      if (ImputeMethod == "missRanger") {
        if (!requireNamespace("missRanger", quietly = TRUE)) {
          stop(
            "The missRanger package is required when ImputeMethod = 'missRanger'. ",
            "Install it with install.packages('missRanger') or use ImputeMethod = 'median'."
          )
        }

        set.seed(seed)

        original_names <- colnames(DataForPCA)
        safe_names <- make.names(original_names, unique = TRUE)

        colnames(DataForPCA) <- safe_names

        DataForPCA <- missRanger::missRanger(
          data = DataForPCA,
          num.trees = 100
        )

        colnames(DataForPCA) <- original_names
      }

      if (ImputeMethod == "median") {
        DataForPCA <- DataForPCA %>%
          dplyr::mutate(
            dplyr::across(
              dplyr::everything(),
              ~ {
                med <- stats::median(.x, na.rm = TRUE)

                if (is.na(med)) {
                  return(.x)
                }

                dplyr::if_else(is.na(.x), med, .x)
              }
            )
          )
      }
    }
  }

  if (nrow(DataForPCA) < 2) {
    stop(
      "Fewer than 2 rows are available for PCA after missing-data handling. ",
      "Consider using MissingDataStrategy = 'impute', increasing MaxMissingForImputation, ",
      "or reducing variables."
    )
  }

  if (anyNA(DataForPCA)) {
    vars_still_missing <- names(which(colSums(is.na(DataForPCA)) > 0))

    stop(
      "Missing values remain after missing-data handling in these PCA variables: ",
      paste(vars_still_missing, collapse = ", "),
      ". PCA cannot proceed with missing values."
    )
  }

  # Drop zero or undefined variance variables after missing-data handling

  raw_sds <- vapply(
    DataForPCA,
    stats::sd,
    numeric(1),
    na.rm = TRUE
  )

  zero_sd_vars <- names(raw_sds)[raw_sds == 0 | is.na(raw_sds)]

  if (length(zero_sd_vars) > 0) {
    if (!SuppressWarnings) {
      warning(
        "Dropping PCA variables with zero or undefined standard deviation after preprocessing: ",
        paste(zero_sd_vars, collapse = ", ")
      )
    }

    variables <- setdiff(variables, zero_sd_vars)
    DataSubset <- DataSubset[, variables, drop = FALSE]
    DataForPCA <- DataForPCA[, variables, drop = FALSE]
  }

  if (length(variables) < 2) {
    stop("Fewer than 2 valid PCA variables remain after preprocessing.")
  }

  # Center and scale once

  if (center || scale) {
    DataSubset_scaled <- scale(
      DataForPCA,
      center = center,
      scale = scale
    )

    scale_means <- attr(DataSubset_scaled, "scaled:center")
    scale_sds <- attr(DataSubset_scaled, "scaled:scale")

    if (is.null(scale_means)) {
      scale_means <- rep(0, length(variables))
      names(scale_means) <- variables
    }

    if (is.null(scale_sds)) {
      scale_sds <- rep(1, length(variables))
      names(scale_sds) <- variables
    }
  } else {
    DataSubset_scaled <- as.matrix(DataForPCA)

    scale_means <- rep(0, length(variables))
    scale_sds <- rep(1, length(variables))
    names(scale_means) <- variables
    names(scale_sds) <- variables
  }

  post_scale_bad_vars <- names(scale_sds)[scale_sds == 0 | is.na(scale_sds)]

  if (length(post_scale_bad_vars) > 0) {
    stop(
      "Internal PCA preprocessing error. These variables still have zero or undefined SD after filtering: ",
      paste(post_scale_bad_vars, collapse = ", ")
    )
  }

  DataSubset_scaled <- as.matrix(DataSubset_scaled)

  n_vars <- length(variables)

  # Run PCA

  if (Mode == "classic") {
    fit1 <- psych::principal(
      r = DataSubset_scaled,
      nfactors = n_vars,
      rotate = "none",
      scores = FALSE
    )

    Vaccounted <- as.data.frame(t(fit1$Vaccounted))

    if (is.null(n_components)) {
      nc_candidates <- which(Vaccounted[["Cumulative Var"]] >= variance_threshold)

      if (length(nc_candidates) == 0) {
        nc <- nrow(Vaccounted)
      } else {
        nc <- min(nc_candidates)
      }
    } else {
      nc <- min(n_components, n_vars)
    }

    Vaccounted$Component <- factor(
      rownames(Vaccounted),
      levels = rownames(Vaccounted)
    )

    p_scree <- ggplot2::ggplot(
      Vaccounted,
      ggplot2::aes(x = Component)
    ) +
      ggplot2::geom_line(
        ggplot2::aes(y = `Cumulative Var`, group = 1)
      ) +
      ggplot2::geom_point(
        ggplot2::aes(y = `Cumulative Var`)
      ) +
      ggplot2::geom_col(
        ggplot2::aes(y = `Proportion Var`)
      ) +
      ggplot2::geom_hline(
        ggplot2::aes(yintercept = variance_threshold),
        linetype = "dashed"
      ) +
      ggplot2::theme_bw()

    fit <- psych::principal(
      r = DataSubset_scaled,
      nfactors = nc,
      rotate = rotate,
      scores = TRUE
    )

    fit <- psych::fa.sort(fit)

    LoadingTable <- as.data.frame(
      xtable::xtable(unclass(fit$loadings))
    )

    LoadingTable$Variable <- rownames(LoadingTable)

    scores <- fit$scores
  }

  if (Mode == "omics") {
    max_possible_components <- min(
      nrow(DataSubset_scaled) - 1,
      ncol(DataSubset_scaled)
    )

    if (backend == "irlba") max_possible_components <- min(max_possible_components, n_vars - 1L)
    scree_n <- min(
      maxScreeComponents,
      max_possible_components
    )

    if (scree_n < 1) {
      stop("Not enough rows or variables to compute PCA.")
    }

    if (backend == "irlba") {
      if (!requireNamespace("irlba", quietly = TRUE)) {
        stop(
          "The irlba package is required when backend = 'irlba'. ",
          "Install it with install.packages('irlba') or use backend = 'prcomp'."
        )
      }

      fit_scree <- irlba::prcomp_irlba(
        DataSubset_scaled,
        n = scree_n,
        center = FALSE,
        scale. = FALSE
      )
    }

    if (backend == "prcomp") {
      fit_scree <- stats::prcomp(
        DataSubset_scaled,
        center = FALSE,
        scale. = FALSE,
        rank. = scree_n
      )
    }

    if (backend == "psych") {
      fit_scree <- psych::principal(
        r = DataSubset_scaled,
        nfactors = scree_n,
        rotate = "none",
        scores = FALSE
      )
    }

    if (backend %in% c("irlba", "prcomp")) {
      # Truncated fits omit the remaining singular values.
      total_variance <- sum(DataSubset_scaled^2) / (nrow(DataSubset_scaled) - 1)
      eigen_values <- fit_scree$sdev[seq_len(scree_n)]^2
      proportion_var <- eigen_values / total_variance
      cumulative_var <- cumsum(proportion_var)

      Vaccounted <- data.frame(
        `SS loadings` = eigen_values,
        `Proportion Var` = proportion_var,
        `Cumulative Var` = cumulative_var,
        `Proportion Explained` = proportion_var,
        `Cumulative Proportion` = cumulative_var,
        check.names = FALSE
      )

      rownames(Vaccounted) <- paste0("PC", seq_len(nrow(Vaccounted)))
    }

    if (backend == "psych") {
      Vaccounted <- as.data.frame(t(fit_scree$Vaccounted))
    }

    Vaccounted$Component <- factor(
      rownames(Vaccounted),
      levels = rownames(Vaccounted)
    )

    p_scree <- ggplot2::ggplot(
      Vaccounted,
      ggplot2::aes(x = Component)
    ) +
      ggplot2::geom_line(
        ggplot2::aes(y = `Cumulative Var`, group = 1)
      ) +
      ggplot2::geom_point(
        ggplot2::aes(y = `Cumulative Var`)
      ) +
      ggplot2::geom_col(
        ggplot2::aes(y = `Proportion Var`)
      ) +
      ggplot2::geom_hline(
        ggplot2::aes(yintercept = variance_threshold),
        linetype = "dashed"
      ) +
      ggplot2::theme_bw()

    if (is.null(n_components)) {
      nc_candidates <- which(Vaccounted[["Cumulative Var"]] >= variance_threshold)

      if (length(nc_candidates) == 0) {
        nc_from_thresh <- min(maxComponents, scree_n)
      } else {
        nc_from_thresh <- min(nc_candidates)
      }

      nc <- min(nc_from_thresh, maxComponents, scree_n)
    } else {
      nc <- min(n_components, scree_n)
    }

    if (backend == "irlba") {
      fit_raw <- irlba::prcomp_irlba(
        DataSubset_scaled,
        n = nc,
        center = FALSE,
        scale. = FALSE
      )
    }

    if (backend == "prcomp") {
      fit_raw <- stats::prcomp(
        DataSubset_scaled,
        center = FALSE,
        scale. = FALSE,
        rank. = nc
      )
    }

    if (backend == "psych") {
      fit <- psych::principal(
        r = DataSubset_scaled,
        nfactors = nc,
        rotate = rotate,
        scores = TRUE
      )

      fit <- psych::fa.sort(fit)

      LoadingTable <- as.data.frame(
        xtable::xtable(unclass(fit$loadings))
      )

      LoadingTable$Variable <- rownames(LoadingTable)

      scores <- fit$scores
    }

    if (backend %in% c("irlba", "prcomp")) {
      loadings_raw <- sweep(
        fit_raw$rotation,
        2,
        fit_raw$sdev[seq_len(ncol(fit_raw$rotation))],
        FUN = "*"
      )

      colnames(loadings_raw) <- paste0("RC", seq_len(ncol(loadings_raw)))
      rownames(loadings_raw) <- variables

      scores_raw <- fit_raw$x
      colnames(scores_raw) <- paste0("RC", seq_len(ncol(scores_raw)))

      # A single component has no second axis to rotate.
      if (nc == 1L) rotate <- "none"
      if (rotate == "varimax") {
        rotated <- stats::varimax(loadings_raw)

        loadings_final <- as.matrix(rotated$loadings)
        scores_final <- scores_raw %*% rotated$rotmat
      } else {
        loadings_final <- loadings_raw
        scores_final <- scores_raw
      }

      sort_index <- apply(abs(loadings_final), 2, max)
      component_order <- if (rotate == "none") seq_len(nc) else order(sort_index, decreasing = TRUE)

      loadings_final <- loadings_final[, component_order, drop = FALSE]
      scores_final <- scores_final[, component_order, drop = FALSE]

      colnames(loadings_final) <- paste0("RC", seq_len(ncol(loadings_final)))
      colnames(scores_final) <- paste0("RC", seq_len(ncol(scores_final)))

      row_order <- apply(abs(loadings_final), 1, which.max)
      row_max <- apply(abs(loadings_final), 1, max)
      loading_row_order <- order(row_order, -row_max)

      loadings_final <- loadings_final[loading_row_order, , drop = FALSE]

      class(loadings_final) <- "loadings"

      LoadingTable <- as.data.frame(
        xtable::xtable(unclass(loadings_final))
      )

      LoadingTable$Variable <- rownames(LoadingTable)

      scores <- scores_final

      rotated_ss <- colSums(unclass(loadings_final)^2)
      rotated_prop <- rotated_ss / total_variance
      retained_prop <- rotated_ss / sum(rotated_ss)

      fit <- list(
        values = fit_raw$sdev^2,
        weights = structure(fit_raw$rotation[loading_row_order, component_order, drop = FALSE],
          dimnames = dimnames(loadings_final)),
        loadings = loadings_final,
        scores = scores,
        Vaccounted = rbind(
          `SS loadings` = rotated_ss,
          `Proportion Var` = rotated_prop,
          `Cumulative Var` = cumsum(rotated_prop),
          `Proportion Explained` = retained_prop,
          `Cumulative Proportion` = cumsum(retained_prop)
        ),
        rotation = rotate,
        backend = backend,
        mode = Mode,
        call = match.call()
      )

      if (rotate == "varimax") fit$weights <- structure((fit_raw$rotation %*% rotated$rotmat)[loading_row_order, component_order, drop = FALSE],
        dimnames = dimnames(loadings_final))
      class(fit) <- c("SciDataReportR_pca", "list")
    }
  }

  # Apply labels

  LoadingTable <- dplyr::left_join(
    LoadingTable,
    LabelCodebook,
    by = "Variable",
    multiple = "first"
  )

  LoadingTable <- LoadingTable %>%
    dplyr::mutate(
      Labels = dplyr::if_else(
        is.na(.data$Labels) | .data$Labels == "",
        .data$Variable,
        .data$Labels
      ),
      PlotLabel = make.unique(as.character(.data$Labels))
    )

  if (!Relabel) {
    LoadingTable <- LoadingTable %>%
      dplyr::mutate(
        Labels = .data$Variable,
        PlotLabel = .data$Variable
      )
  }

  # Build outputs

  ScoresUsedRows <- as.data.frame(scores)

  rc_score_cols <- colnames(ScoresUsedRows)

  Scores <- as.data.frame(
    matrix(
      NA_real_,
      nrow = nrow(Data),
      ncol = length(rc_score_cols)
    )
  )

  colnames(Scores) <- rc_score_cols

  Scores[rows_used_for_pca, rc_score_cols] <- ScoresUsedRows

  output <- .ScoreOutput(data, Scores, ReturnCombinedData)
  Scores <- output$Scores

  # psych names unrotated components PC1, PC2, ... and rotated components
  # RC1, RC2, .... Both are valid PCA loading columns.
  rc_cols <- names(LoadingTable)[grepl("^(PC|RC)[0-9]+$", names(LoadingTable))]
  if (setequal(rc_score_cols, rc_cols)) {
    names(LoadingTable)[match(rc_score_cols, names(LoadingTable))] <- output$ScoreNames
    rc_cols <- output$ScoreNames
  }
  if (!length(rc_cols)) {
    stop("PCA loading table contains no component-loading columns.")
  }

  meltedLoading <- LoadingTable %>%
    tidyr::pivot_longer(cols = dplyr::all_of(rc_cols))

  meltedLoading$name <- factor(
    meltedLoading$name,
    levels = rc_cols
  )

  meltedLoading <- meltedLoading %>%
    dplyr::group_by(.data$Variable) %>%
    dplyr::arrange(.data$value, .by_group = TRUE) %>%
    dplyr::mutate(
      TopContributor = abs(.data$value) > 0.4
    ) %>%
    dplyr::ungroup()

  if (is.null(VariableCategoryTable)) {
    meltedLoading$color <- "black"
  } else {
    meltedLoading <- meltedLoading %>%
      dplyr::left_join(
        VariableCategoryTable,
        by = "Variable"
      ) %>%
      dplyr::mutate(
        color = .data$Category
      )
  }

  meltedLoading$PlotLabel <- factor(
    meltedLoading$PlotLabel,
    levels = rev(unique(LoadingTable$PlotLabel))
  )

  if (is.null(VariableCategoryTable)) {
    p <- ggplot2::ggplot(
      meltedLoading,
      ggplot2::aes(
        x = PlotLabel,
        y = value,
        alpha = as.numeric(TopContributor),
        color = color
      )
    ) +
      ggplot2::coord_flip() +
      ggplot2::geom_segment(
        linewidth = 2,
        ggplot2::aes(
          x = PlotLabel,
          xend = PlotLabel,
          y = 0,
          yend = value
        )
      ) +
      ggplot2::facet_wrap(
        ggplot2::vars(name),
        nrow = 1
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        legend.position = "none",
        strip.text.y = ggplot2::element_text(angle = 45),
        axis.title.x = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank()
      ) +
      ggplot2::geom_point() +
      ggplot2::scale_alpha_continuous(range = c(0.4, 1), guide = "none") +
      ggplot2::scale_color_manual(values = c("black"))
  } else {
    p <- ggplot2::ggplot(
      meltedLoading,
      ggplot2::aes(
        x = PlotLabel,
        y = value,
        alpha = as.numeric(TopContributor),
        color = color
      )
    ) +
      ggplot2::coord_flip() +
      ggplot2::geom_segment(
        linewidth = 2,
        ggplot2::aes(
          x = PlotLabel,
          xend = PlotLabel,
          y = 0,
          yend = value
        )
      ) +
      ggplot2::facet_wrap(
        ggplot2::vars(name),
        nrow = 1
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        legend.position = "none",
        strip.text.y = ggplot2::element_text(angle = 45),
        axis.title.x = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank()
      ) +
      ggplot2::geom_point() +
      ggplot2::scale_alpha_continuous(range = c(0.4, 1), guide = "none") +
      .SciDataColourScale()
  }

  # Keep the same labels, row order and component order in both views.
  loading_heatmap <- ggplot2::ggplot(
    meltedLoading, ggplot2::aes(x = .data$name, y = .data$PlotLabel)
  ) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$value)) +
    ggplot2::scale_fill_gradient2(
      name = "Loading", limits = c(-1, 1), oob = scales::squish,
      low = SciDataPalette()[["Navy"]], mid = "white", high = SciDataPalette()[["Orange"]]
    ) +
    ggplot2::scale_x_discrete(position = "top", expand = ggplot2::expansion(add = c(1.6, 0.5))) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 0),
      legend.position = "bottom", legend.box = "vertical"
    )
  if (!is.null(VariableCategoryTable)) {
    loading_heatmap <- loading_heatmap +
      ggplot2::geom_point(
        data = meltedLoading[!duplicated(meltedLoading$Variable), ],
        ggplot2::aes(color = .data$Category), x = 0, size = 2.5
      ) +
      .SciDataColourScale(name = NULL)
  }

  ScaleParams <- list(
    means = scale_means,
    sds = scale_sds,
    center = center,
    scale = scale
  )

  Preprocessing <- list(
    OrdinalScores = ordinal_maps[intersect(names(ordinal_maps), variables)],
    OriginalVariables = VarsOriginal,
    DroppedNonNumeric = dropped_non_numeric,
    DroppedByVarianceFilter = dropped_by_variance_filter,
    DroppedZeroVariance = zero_sd_vars,
    FinalVariablesUsed = variables,
    NumOriginalVariables = length(VarsOriginal),
    NumFinalVariables = length(variables),
    VariableMissingness = variable_missingness,
    ParticipantMissingness = participant_missingness,
    ParticipantMissingnessFinalVars = participant_missingness_final_vars,
    HighMissingVariables = high_missing_vars,
    HighMissingParticipants = high_missing_participants,
    MissingDataStrategy = MissingDataStrategy,
    ImputeMethod = ifelse(MissingDataStrategy == "impute", ImputeMethod, NA_character_),
    MaxMissingForImputation = ifelse(
      MissingDataStrategy == "impute",
      MaxMissingForImputation,
      NA_real_
    ),
    ImputeRowsWithAllMissing = ImputeRowsWithAllMissing,
    CompleteCaseRows = complete_case_rows,
    IncompleteCaseRows = incomplete_case_rows,
    RowsUsedForPCA = rows_used_for_pca,
    RowsExcludedFromPCA = rows_excluded_missing,
    RowsImputed = rows_imputed,
    RowsTooMissingToImpute = rows_too_missing_to_impute,
    RowsAllMissing = rows_all_missing,
    NumRowsUsedForPCA = length(rows_used_for_pca),
    NumRowsExcludedFromPCA = length(rows_excluded_missing),
    NumRowsImputed = length(rows_imputed)
  )

  # Return result

  return(list(
    p_scree = p_scree,
    pcaresults = fit,
    LoadingTable = LoadingTable,
    Scores = Scores,
    ScoreNames = output$ScoreNames,
    CombinedData = output$CombinedData,
    Diagnostics = .ScoreDiagnostics(Scores, Preprocessing),
    Lollipop = p,
    ScaleParams = ScaleParams,
    VarsUsed = variables,
    VarianceTable = VarianceTable,
    Preprocessing = Preprocessing,
    Mode = Mode,
    Backend = backend,
    Center = center,
    Scale = scale,
    LoadingHeatmap = loading_heatmap
  ))
}

#' @noRd
#' @export
CreatePCATable <- function(...) {
  lifecycle::deprecate_soft("22.0.0", "CreatePCATable()", "PCA_CreateObject()")
  PCA_CreateObject(...)
}
