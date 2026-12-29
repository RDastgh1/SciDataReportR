#' Screen biomarker performance across outcomes
#'
#' Applies [Biomarker_EvaluatePerformance()] across many candidate biomarkers and
#' one or more binary or continuous outcomes. The function returns comparison tables and screening plots,
#' including an interactive-ready heatmap whose cells contain hover text.
#'
#' @param PositiveLevel Deprecated. Use `positive_level`.
#' @param OutcomeType Deprecated. Use `outcome_type`.
#' @param TreatOrdinalAs Compare ordered biomarkers as groups or use `"Continuous"` for their level ranks.
#'   Use `outcome_type = "continuous"` to analyze an ordered outcome by rank.
#' @param data A data frame.
#' @param AnalysisSample By default, `"per_biomarker"` uses all complete
#'   observations for each biomarker, outcome and covariates. Use `"common"`
#'   to compare biomarkers in the same participants. For each outcome, include
#'   rows with observed values for that outcome, every requested biomarker and
#'   all covariates. Exclude nonfinite numeric values. Missing measurements for
#'   other outcomes do not affect this comparison. Check the original row
#'   numbers in each evaluation's `Predictions$Row` and `Metadata$ExcludedRows`.
#' @param outcome_vars Character vector of outcome variable names.
#' @param biomarker_vars Character vector of biomarker variable names.
#' @param covariates Optional character vector of covariate variable names.
#' @param positive_level Optional positive level. Supply one value for all binary
#'   outcomes or a named character vector with names matching `outcome_vars`.
#' @param outcome_type One of `"auto"`, `"binary"`, or `"continuous"`, applied
#'   to all outcomes unless auto-detection is used.
#' @param Validation One of `"none"`, `"bootstrap"`, or
#'   `"cross_validation"`.
#' @param BootstrapR Number of bootstrap resamples for internal validation.
#' @param id_var Optional participant ID column. Visits from a participant
#'   stay together during validation and bootstrap resampling. See
#'   [Biomarker_EvaluatePerformance()] for how intervals are calculated.
#' @param CVFolds Number of cross-validation folds.
#' @param CIBootstrapR Number of bootstrap resamples for performance confidence
#'   intervals.
#' @param CILevel Confidence level. Default is `0.95`.
#' @param HeatmapMetric For binary outcomes, `"AdjustedAUC"` shows the AUC of the
#'   adjusted model from `$PerformanceTable`. “Adjusted” refers to covariates. For
#'   validation estimates, inspect the individual objects in `$Evaluations`.
#' @param seed Random seed used for resampling.
#' @param Relabel Logical indicating whether labels should be used when available.
#' @param codebook Optional data frame with columns `Variable` and `Label`.
#' @param cluster_rows,cluster_columns Logical; cluster heatmap rows and columns.
#'
#' @return `Validation` combines the validation metrics across pairs. For fold
#'   or bootstrap details, see `ValidationDetails` within each entry of `Evaluations`.
#'   Check `$FailureTable` and the sample size for each biomarker–outcome
#' pair before comparing performance. Use `$PerformanceTable` for model metrics,
#' `$Plots$Heatmap` for the overview and `$Evaluations` for individual fits. The
#' result also includes `$RegressionTable`, `$ThresholdTable`, `$AxisOrder`,
#' `$Results` and `$Metadata`.
#'
#' @references
#' The ROC analysis for each biomarker uses `pROC`.
#'
#' Robin X, Turck N, Hainard A, Tiberti N, Lisacek F, Sanchez J, Müller M
#' (2011). pROC: an open-source package for R and S+ to analyze and compare
#' ROC curves. BMC Bioinformatics, 12, 77. \doi{10.1186/1471-2105-12-77}
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' screen <- Biomarker_ScreenPerformance(
#'   df_All, outcome_vars = "Diagnosis", biomarker_vars = c("Ab_42", "tau"),
#'   covariates = "age", positive_level = "Impaired", AnalysisSample = "common",
#'   codebook = SampleVariableTypes
#' )
#' screen$PerformanceTable[c("BiomarkerLabel", "N", "AdjustedAUC", "DeltaAUC")]
#' screen$Plots$IncrementalAUC
#' @section Interactive visualization:
#' For a single returned ggplot named `p`, use `SciDataReportR::MakeInteractive(p)`
#' to inspect biomarker performance and sample size.
#' Supported tile maps use ggiraph to keep cell labels aligned.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [See full example](https://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.html)
#' @seealso [Biomarker_EvaluatePerformance()],
#'   [DiagnosticLR_CreateTable()]
Biomarker_ScreenPerformance <- function(
    data,
    outcome_vars,
    biomarker_vars,
    covariates = NULL,
    positive_level = NULL,
    outcome_type = c("auto", "binary", "continuous"),
    Validation = c("none", "bootstrap", "cross_validation"),
    BootstrapR = 500,
    CVFolds = 10,
    CIBootstrapR = 200,
    CILevel = 0.95,
    HeatmapMetric = "AdjustedAUC",
    seed = 23492L,
    Relabel = TRUE,
    codebook = NULL,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    Pthresh = 0.05,
    PVar = "PValue",
    TreatOrdinalAs = "Categorical",
    PositiveLevel = lifecycle::deprecated(),
    OutcomeType = lifecycle::deprecated(), id_var = NULL,
    AnalysisSample = c("per_biomarker", "common")) {
  AnalysisSample <- match.arg(AnalysisSample)
  if (lifecycle::is_present(PositiveLevel)) {
    if (!missing(positive_level)) stop("Supply only one of PositiveLevel and positive_level.")
    lifecycle::deprecate_warn("23.0.0", "Biomarker_ScreenPerformance(PositiveLevel)", "Biomarker_ScreenPerformance(positive_level)")
    positive_level <- PositiveLevel
  }
  PositiveLevel <- positive_level
  if (lifecycle::is_present(OutcomeType)) {
    if (!missing(outcome_type)) stop("Supply only one of OutcomeType and outcome_type.")
    lifecycle::deprecate_warn("23.0.0", "Biomarker_ScreenPerformance(OutcomeType)", "Biomarker_ScreenPerformance(outcome_type)")
    outcome_type <- OutcomeType
  }
  OutcomeType <- outcome_type
  TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous"))
  .scidr_inference <- ScidrStartInference("Biomarker_ScreenPerformance", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)


  OutcomeType <- match.arg(outcome_type)
  Validation <- match.arg(Validation)
  if (!is.logical(cluster_rows) || length(cluster_rows) != 1 || is.na(cluster_rows)) {
    stop("cluster_rows must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(cluster_columns) || length(cluster_columns) != 1 || is.na(cluster_columns)) {
    stop("cluster_columns must be TRUE or FALSE.", call. = FALSE)
  }

  # Validate inputs

  if (!is.data.frame(data)) {
    stop("data must be a data frame.", call. = FALSE)
  }

  if (!is.character(outcome_vars) || length(outcome_vars) == 0) {
    stop("outcome_vars must be a non-empty character vector.", call. = FALSE)
  }

  if (!is.character(biomarker_vars) || length(biomarker_vars) == 0) {
    stop("biomarker_vars must be a non-empty character vector.", call. = FALSE)
  }

  missing_outcomes <- setdiff(outcome_vars, names(data))
  missing_biomarkers <- setdiff(biomarker_vars, names(data))
  missing_covars <- setdiff(covariates, names(data))

  if (length(missing_outcomes) > 0) {
    stop(
      "The following outcome_vars were not found in data: ",
      paste(missing_outcomes, collapse = ", "),
      call. = FALSE
    )
  }

  if (length(missing_covars) > 0) {
    stop(
      "The following covariates were not found in data: ",
      paste(missing_covars, collapse = ", "),
      call. = FALSE
    )
  }

  if (length(missing_biomarkers) > 0) {
    warning(
      "The following biomarker_vars were not found in data and were removed: ",
      paste(missing_biomarkers, collapse = ", "),
      call. = FALSE
    )
    biomarker_vars <- intersect(biomarker_vars, names(data))
  }

  if (length(biomarker_vars) == 0) {
    stop("No valid biomarker_vars remain.", call. = FALSE)
  }

  .ResamplingIDs(data, id_var)
  if (length(intersect(id_var, c(outcome_vars, biomarker_vars, covariates)))) {
    stop("Use a separate ID column for resampling.")
  }
  ScidrCheckPositiveLevels(PositiveLevel, outcome_vars)
  positive_for_outcome <- function(outcome) {
    if (is.null(PositiveLevel)) return(NULL)
    if (length(PositiveLevel) == 1 && is.null(names(PositiveLevel))) {
      return(as.character(PositiveLevel))
    }
    if (!is.null(names(PositiveLevel)) && outcome %in% names(PositiveLevel)) {
      return(as.character(PositiveLevel[[outcome]]))
    }
    NULL
  }

  # Run evaluations

  evaluation_list <- list()
  performance_rows <- list()
  regression_rows <- list()
  threshold_rows <- list()
  inferred_positive <- list()
  failure_rows <- list()

  for (outcome in outcome_vars) {
    df_Outcome <- data
    if (AnalysisSample == "common") {
      # Mask the outcome locally to keep input row numbers and validation IDs.
      vars_Required <- unique(c(outcome, biomarker_vars, covariates))
      df_Required <- data[, vars_Required, drop = FALSE]
      keep <- stats::complete.cases(df_Required)
      for (column in df_Required) if (is.numeric(column)) keep <- keep & is.finite(column)
      df_Outcome[[outcome]][!keep] <- NA
    }
    for (biomarker in biomarker_vars) {
      key <- paste(outcome, biomarker, sep = " :: ")

      evaluation <- tryCatch(
        Biomarker_EvaluatePerformance(
          data = df_Outcome,
          id_var = id_var,
          outcome_var = outcome,
          biomarker_var = biomarker,
          covariates = covariates,
          positive_level = positive_for_outcome(outcome),
          outcome_type = OutcomeType,
          TreatOrdinalAs = TreatOrdinalAs,
          Validation = Validation,
          BootstrapR = BootstrapR,
          CVFolds = CVFolds,
          CIBootstrapR = CIBootstrapR,
          CILevel = CILevel,
          seed = seed,
          Relabel = Relabel,
          codebook = codebook,
          verbose = FALSE
        ),
        error = function(e) {
          failure_rows[[length(failure_rows) + 1]] <<- tibble::tibble(
            Outcome = outcome,
            Biomarker = biomarker,
            Status = "failed",
            Note = conditionMessage(e)
          )
          NULL
        }
      )

      if (is.null(evaluation)) next
      if (!nrow(evaluation$PerformanceTable)) {
        evaluation_list[[key]] <- evaluation
        failure_rows[[length(failure_rows) + 1L]] <- tibble::tibble(Outcome = outcome, Biomarker = biomarker,
          Status = "failed", Note = paste(evaluation$Metadata$Failed$Reason, collapse = "; "))
        next
      }
      evaluation_list[[key]] <- evaluation

      metadata <- evaluation$Metadata
      inferred_positive[[outcome]] <- metadata$PositiveLevel

      perf <- evaluation$PerformanceTable

      if (metadata$OutcomeType == "binary") {
        adjusted_row <- perf %>% dplyr::filter(.data$Model == "Adjusted")

        screen_row <- tibble::tibble(
          Outcome = outcome,
          OutcomeLabel = metadata$OutcomeLabel,
          OutcomeType = metadata$OutcomeType,
          PositiveLevel = metadata$PositiveLevel,
          Biomarker = biomarker,
          BiomarkerLabel = metadata$BiomarkerLabel,
          BiomarkerType = metadata$BiomarkerType,
          N = adjusted_row$N[1],
          NPositive = adjusted_row$NPositive[1],
          NNegative = adjusted_row$NNegative[1],
          NMissing = adjusted_row$NMissing[1],
          Prevalence = adjusted_row$Prevalence[1],
          AUC = perf$AUC[perf$Model == "Biomarker"][1],
          AUC_Lower = perf$AUC_Lower[perf$Model == "Biomarker"][1],
          AUC_Upper = perf$AUC_Upper[perf$Model == "Biomarker"][1],
          CovariateAUC = perf$AUC[perf$Model == "Covariates"][1],
          AdjustedAUC = perf$AUC[perf$Model == "Adjusted"][1],
          AdjustedAUC_Lower = perf$AUC_Lower[perf$Model == "Adjusted"][1],
          AdjustedAUC_Upper = perf$AUC_Upper[perf$Model == "Adjusted"][1],
          DeltaAUC = adjusted_row$DeltaAUC_vs_Covariates[1],
          Brier = adjusted_row$Brier[1],
          Brier_Lower = adjusted_row$Brier_Lower[1],
          Brier_Upper = adjusted_row$Brier_Upper[1],
          CalibrationIntercept = adjusted_row$CalibrationIntercept[1],
          CalibrationSlope = adjusted_row$CalibrationSlope[1],
          ObservedExpectedRatio = adjusted_row$ObservedExpectedRatio[1]
        )
      } else {
        adjusted_row <- perf %>% dplyr::filter(.data$Model == "Adjusted")

        screen_row <- tibble::tibble(
          Outcome = outcome,
          OutcomeLabel = metadata$OutcomeLabel,
          OutcomeType = metadata$OutcomeType,
          PositiveLevel = NA_character_,
          Biomarker = biomarker,
          BiomarkerLabel = metadata$BiomarkerLabel,
          BiomarkerType = metadata$BiomarkerType,
          N = adjusted_row$N[1],
          NPositive = NA_integer_,
          NNegative = NA_integer_,
          NMissing = adjusted_row$NMissing[1],
          Prevalence = NA_real_,
          R2 = perf$R2[perf$Model == "Biomarker"][1],
          R2_Lower = perf$R2_Lower[perf$Model == "Biomarker"][1],
          R2_Upper = perf$R2_Upper[perf$Model == "Biomarker"][1],
          CovariateR2 = perf$R2[perf$Model == "Covariates"][1],
          AdjustedR2 = perf$R2[perf$Model == "Adjusted"][1],
          AdjustedR2_Lower = perf$R2_Lower[perf$Model == "Adjusted"][1],
          AdjustedR2_Upper = perf$R2_Upper[perf$Model == "Adjusted"][1],
          DeltaR2 = adjusted_row$DeltaR2_vs_Covariates[1],
          RMSE = adjusted_row$RMSE[1],
          RMSE_Lower = adjusted_row$RMSE_Lower[1],
          RMSE_Upper = adjusted_row$RMSE_Upper[1],
          MAE = adjusted_row$MAE[1],
          MAE_Lower = adjusted_row$MAE_Lower[1],
          MAE_Upper = adjusted_row$MAE_Upper[1]
        )
      }

      screen_row$NParticipants <- metadata$NParticipants
      screen_row$ModelStatus <- adjusted_row$Status[1]
      if (adjusted_row$Status[1] != "ok") {
        failure_rows[[length(failure_rows) + 1L]] <- tibble::tibble(
          Outcome = outcome, Biomarker = biomarker, Status = adjusted_row$Status[1],
          Note = adjusted_row$Note[1])
      }
      performance_rows[[length(performance_rows) + 1]] <- screen_row

      if (nrow(evaluation$RegressionTable) > 0) {
        regression_rows[[length(regression_rows) + 1]] <- evaluation$RegressionTable %>%
          dplyr::mutate(
            Outcome = outcome,
            OutcomeLabel = metadata$OutcomeLabel,
            .before = 1
          )
      }

      if (nrow(evaluation$ThresholdTable) > 0) {
        threshold_rows[[length(threshold_rows) + 1]] <- evaluation$ThresholdTable %>%
          dplyr::mutate(
            Outcome = outcome,
            OutcomeLabel = metadata$OutcomeLabel,
            Biomarker = biomarker,
            BiomarkerLabel = metadata$BiomarkerLabel,
            .before = 1
          )
      }
    }
  }

  if (length(performance_rows) == 0) {
    out <- ScidrEmptyLegacyInference("Biomarker_ScreenPerformance")
    out$FailureTable <- dplyr::bind_rows(failure_rows)
    out$Evaluations <- evaluation_list
    out$Metadata$AnalysisSample <- AnalysisSample
    out$Metadata$PairwiseCompleteCases <- AnalysisSample == "per_biomarker"
    return(out)
  }

  PerformanceTable <- dplyr::bind_rows(performance_rows)
  RegressionTable <- dplyr::bind_rows(regression_rows)
  ThresholdTable <- dplyr::bind_rows(threshold_rows)
  FailureTable <- dplyr::bind_rows(failure_rows)

  if (nrow(FailureTable) > 0) {
    message(
      nrow(FailureTable),
      " biomarker-outcome analysis", if (nrow(FailureTable) == 1) " was" else "es were",
      " unavailable; see $FailureTable."
    )
  }

  binary_outcomes <- unique(PerformanceTable$Outcome[PerformanceTable$OutcomeType == "binary"])
  if (length(binary_outcomes) > 0) {
    positive_messages <- vapply(binary_outcomes, function(outcome) {
      level <- inferred_positive[[outcome]]
      if (is.null(level)) return(NA_character_)
      paste0(outcome, ': treating "', level, '" as the positive outcome level.')
    }, character(1))
    positive_messages <- unique(stats::na.omit(positive_messages))
    if (length(positive_messages) > 0) message(paste(positive_messages, collapse = "\n"))
  }

  # Build screening plots

  # Keep a stable screening schema so binary-only and continuous-only screens
  # can use the same plotting code without depending on absent columns.
  stable_numeric_columns <- c(
    "AUC", "AUC_Lower", "AUC_Upper", "CovariateAUC", "AdjustedAUC",
    "AdjustedAUC_Lower", "AdjustedAUC_Upper", "DeltaAUC", "Brier",
    "Brier_Lower", "Brier_Upper", "CalibrationIntercept",
    "CalibrationSlope", "ObservedExpectedRatio", "R2", "R2_Lower",
    "R2_Upper", "CovariateR2", "AdjustedR2", "AdjustedR2_Lower",
    "AdjustedR2_Upper", "DeltaR2", "RMSE", "RMSE_Lower", "RMSE_Upper",
    "MAE", "MAE_Lower", "MAE_Upper"
  )

  for (nm in stable_numeric_columns) {
    if (!nm %in% names(PerformanceTable)) PerformanceTable[[nm]] <- NA_real_
  }

  if (identical(HeatmapMetric, "AdjustedAUC") &&
      all(PerformanceTable$OutcomeType == "continuous")) {
    HeatmapMetric <- "AdjustedR2"
    message("All screened outcomes are continuous; using AdjustedR2 for the heatmap.")
  }

  Heatmap <- NULL
  AUCPlot <- NULL
  IncrementalAUCPlot <- NULL
  R2Plot <- NULL
  IncrementalR2Plot <- NULL
  BiomarkerPanels <- NULL
  ROCFacets <- NULL

  metric_column <- switch(
    HeatmapMetric,
    AdjustedAUC = "AdjustedAUC",
    AUC = "AUC",
    DeltaAUC = "DeltaAUC",
    AdjustedR2 = "AdjustedR2",
    R2 = "R2",
    DeltaR2 = "DeltaR2",
    HeatmapMetric
  )

  if (!metric_column %in% names(PerformanceTable)) {
    stop(
      "HeatmapMetric was not found in the screening results. Requested: ",
      HeatmapMetric,
      ". Available numeric metrics include: ",
      paste(names(PerformanceTable)[vapply(PerformanceTable, is.numeric, logical(1))], collapse = ", "),
      call. = FALSE
    )
  }

  heatmap_data <- PerformanceTable %>%
    dplyr::mutate(
      HeatmapValue = .data[[metric_column]],
      Tooltip = dplyr::case_when(
        .data$OutcomeType == "binary" ~ paste0(
          "<b>", ScidrHoverEscape(.data$BiomarkerLabel), "</b><br>",
          ScidrHoverEscape(.data$OutcomeLabel), "<br>",
          ifelse(is.na(.data$AdjustedAUC), "", paste0("Adjusted AUC: ", sprintf("%.3f", .data$AdjustedAUC), "<br>")),
          ifelse(is.finite(.data$AdjustedAUC_Lower) & is.finite(.data$AdjustedAUC_Upper),
                 paste0(format(100 * CILevel, trim = TRUE), "% CI: ",
                        sprintf("%.3f", .data$AdjustedAUC_Lower), " to ",
                        sprintf("%.3f", .data$AdjustedAUC_Upper), "<br>"), ""),
          ifelse(is.na(.data$AUC), "", paste0("Biomarker AUC: ", sprintf("%.3f", .data$AUC), "<br>")),
          ifelse(is.na(.data$CovariateAUC), "", paste0("Covariate AUC: ", sprintf("%.3f", .data$CovariateAUC), "<br>")),
          ifelse(is.na(.data$DeltaAUC), "", paste0("Delta AUC: ", sprintf("%+.3f", .data$DeltaAUC), "<br>")),
          ifelse(is.na(.data$Brier), "", paste0("Brier: ", sprintf("%.3f", .data$Brier), "<br>")),
          "N: ", .data$N
        ),
        TRUE ~ paste0(
          "<b>", ScidrHoverEscape(.data$BiomarkerLabel), "</b><br>",
          ScidrHoverEscape(.data$OutcomeLabel), "<br>",
          ifelse(is.na(.data$AdjustedR2), "", paste0("Adjusted R2: ", sprintf("%.3f", .data$AdjustedR2), "<br>")),
          ifelse(is.na(.data$R2), "", paste0("Biomarker R2: ", sprintf("%.3f", .data$R2), "<br>")),
          ifelse(is.na(.data$CovariateR2), "", paste0("Covariate R2: ", sprintf("%.3f", .data$CovariateR2), "<br>")),
          ifelse(is.na(.data$DeltaR2), "", paste0("Delta R2: ", sprintf("%+.3f", .data$DeltaR2), "<br>")),
          ifelse(is.na(.data$RMSE), "", paste0("RMSE: ", sprintf("%.3f", .data$RMSE), "<br>")),
          ifelse(is.na(.data$MAE), "", paste0("MAE: ", sprintf("%.3f", .data$MAE), "<br>")),
          "N: ", .data$N
        )
      )
    )

  AxisOrder <- .OrderHeatmapAxes(
    heatmap_data, row_id = "Biomarker", column_id = "Outcome",
    value = "HeatmapValue", row_order = biomarker_vars,
    column_order = outcome_vars, cluster_rows = cluster_rows,
    cluster_columns = cluster_columns
  )
  x_axis_labels <- stats::setNames(
    heatmap_data$OutcomeLabel[match(AxisOrder$columns, heatmap_data$Outcome)],
    AxisOrder$columns
  )
  y_axis_labels <- stats::setNames(
    heatmap_data$BiomarkerLabel[match(AxisOrder$rows, heatmap_data$Biomarker)],
    AxisOrder$rows
  )
  heatmap_data$OutcomeOrder <- factor(heatmap_data$Outcome, levels = AxisOrder$columns)
  heatmap_data$BiomarkerOrder <- factor(heatmap_data$Biomarker, levels = rev(AxisOrder$rows))

  Heatmap <- ggplot2::ggplot(
    heatmap_data,
    ggplot2::aes(
      x = .data$OutcomeOrder,
      y = .data$BiomarkerOrder,
      fill = .data$HeatmapValue,
      text = .data$Tooltip
    )
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(na.value = "grey90") +
    ggplot2::scale_x_discrete(labels = x_axis_labels) +
    ggplot2::scale_y_discrete(labels = y_axis_labels) +
    ggplot2::labs(
      x = NULL,
      y = NULL,
      fill = HeatmapMetric,
      title = "Biomarker performance heatmap"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )

  binary_data <- PerformanceTable %>% dplyr::filter(.data$OutcomeType == "binary")
  if (nrow(binary_data) > 0) {
    AUCPlot <- ggplot2::ggplot(
      binary_data,
      ggplot2::aes(
        x = .data$AdjustedAUC,
        y = stats::reorder(.data$BiomarkerLabel, .data$AdjustedAUC),
        xmin = .data$AdjustedAUC_Lower,
        xmax = .data$AdjustedAUC_Upper
      )
    ) +
      ggplot2::geom_vline(xintercept = 0.5, linetype = 2) +
      ggplot2::geom_errorbar(height = 0.15, orientation = "y") +
      ggplot2::geom_point(size = 2.5) +
      ggplot2::facet_wrap(~OutcomeLabel, scales = "free_y") +
      ggplot2::labs(x = "Adjusted AUC", y = NULL, title = "Adjusted biomarker discrimination") +
      ggplot2::theme_minimal()

    IncrementalAUCPlot <- ggplot2::ggplot(
      binary_data,
      ggplot2::aes(
        x = .data$DeltaAUC,
        y = stats::reorder(.data$BiomarkerLabel, .data$DeltaAUC)
      )
    ) +
      ggplot2::geom_vline(xintercept = 0, linetype = 2) +
      ggplot2::geom_segment(
        ggplot2::aes(x = 0, xend = .data$DeltaAUC, yend = .data$BiomarkerLabel),
        linewidth = 0.6
      ) +
      ggplot2::geom_point(size = 2.5) +
      ggplot2::facet_wrap(~OutcomeLabel, scales = "free_y") +
      ggplot2::labs(
        x = "Delta AUC after adding biomarker to covariates",
        y = NULL,
        title = "Incremental biomarker discrimination"
      ) +
      ggplot2::theme_minimal()
  }

  continuous_data <- PerformanceTable %>% dplyr::filter(.data$OutcomeType == "continuous")
  if (nrow(continuous_data) > 0) {
    R2Plot <- ggplot2::ggplot(
      continuous_data,
      ggplot2::aes(
        x = .data$AdjustedR2,
        y = stats::reorder(.data$BiomarkerLabel, .data$AdjustedR2),
        xmin = .data$AdjustedR2_Lower,
        xmax = .data$AdjustedR2_Upper
      )
    ) +
      ggplot2::geom_errorbar(height = 0.15, orientation = "y") +
      ggplot2::geom_point(size = 2.5) +
      ggplot2::facet_wrap(~OutcomeLabel, scales = "free_y") +
      ggplot2::labs(x = "Adjusted model R2", y = NULL, title = "Adjusted biomarker model fit") +
      ggplot2::theme_minimal()

    IncrementalR2Plot <- ggplot2::ggplot(
      continuous_data,
      ggplot2::aes(
        x = .data$DeltaR2,
        y = stats::reorder(.data$BiomarkerLabel, .data$DeltaR2)
      )
    ) +
      ggplot2::geom_vline(xintercept = 0, linetype = 2) +
      ggplot2::geom_segment(
        ggplot2::aes(x = 0, xend = .data$DeltaR2, yend = .data$BiomarkerLabel),
        linewidth = 0.6
      ) +
      ggplot2::geom_point(size = 2.5) +
      ggplot2::facet_wrap(~OutcomeLabel, scales = "free_y") +
      ggplot2::labs(
        x = "Delta R2 after adding biomarker to covariates",
        y = NULL,
        title = "Incremental biomarker explanatory value"
      ) +
      ggplot2::theme_minimal()
  }

  # Visual QC for continuous biomarkers screened against binary outcomes.
  # These panels deliberately use each evaluation's own complete-case cohort.
  panel_rows <- list()
  roc_facet_rows <- list()

  for (key in names(evaluation_list)) {
    evaluation <- evaluation_list[[key]]
    metadata <- evaluation$Metadata

    if (!nrow(evaluation$PerformanceTable) || metadata$OutcomeType != "binary" ||
        metadata$BiomarkerType != "continuous") {
      next
    }

    adjusted_row <- evaluation$PerformanceTable %>%
      dplyr::filter(.data$Model == "Adjusted")

    if (nrow(adjusted_row) != 1 || adjusted_row$Status[1] != "ok" || nrow(evaluation$Predictions) == 0) {
      next
    }

    panel_rows[[length(panel_rows) + 1]] <- evaluation$Predictions %>%
      dplyr::transmute(
        OutcomeLabel = metadata$OutcomeLabel,
        BiomarkerLabel = metadata$BiomarkerLabel,
        OutcomeLevel = .data$ObservedLevel,
        BiomarkerValue = .data$Biomarker,
        AUC = adjusted_row$AUC,
        AUC_Lower = adjusted_row$AUC_Lower,
        AUC_Upper = adjusted_row$AUC_Upper,
        N = adjusted_row$N
      )

    if (nrow(evaluation$ROCData) > 0) {
      roc_facet_rows[[length(roc_facet_rows) + 1]] <- evaluation$ROCData %>%
        dplyr::filter(.data$Model == "Adjusted") %>%
        dplyr::mutate(
          OutcomeLabel = metadata$OutcomeLabel,
          BiomarkerLabel = metadata$BiomarkerLabel,
          AUC = adjusted_row$AUC,
          AUC_Lower = adjusted_row$AUC_Lower,
          AUC_Upper = adjusted_row$AUC_Upper,
          N = adjusted_row$N
        )
    }
  }

  if (length(panel_rows) > 0) {
    panel_data <- dplyr::bind_rows(panel_rows)
    panel_labels <- panel_data %>%
      dplyr::distinct(
        .data$OutcomeLabel, .data$BiomarkerLabel, .data$AUC,
        .data$AUC_Lower, .data$AUC_Upper, .data$N
      ) %>%
      dplyr::mutate(
        MetricLabel = paste0(
          "Adjusted AUC = ", sprintf("%.2f", .data$AUC),
          " (", sprintf("%.2f", .data$AUC_Lower),
          "\u2013", sprintf("%.2f", .data$AUC_Upper), ")\n",
          "N = ", .data$N
        )
      )

    BiomarkerPanels <- ggplot2::ggplot(
      panel_data,
      ggplot2::aes(x = .data$OutcomeLevel, y = .data$BiomarkerValue)
    ) +
      ggplot2::geom_violin(trim = FALSE, alpha = 0.25) +
      ggplot2::geom_boxplot(width = 0.2, outlier.shape = NA) +
      ggplot2::geom_text(
        data = panel_labels,
        ggplot2::aes(x = Inf, y = Inf, label = .data$MetricLabel),
        inherit.aes = FALSE,
        hjust = 1.05,
        vjust = 1.15,
        size = 3
      ) +
      ggplot2::facet_grid(
        rows = ggplot2::vars(.data$OutcomeLabel),
        cols = ggplot2::vars(.data$BiomarkerLabel),
        scales = "free_y"
      ) +
      ggplot2::labs(
        x = NULL,
        y = NULL,
        title = "Continuous biomarker distributions by outcome"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  }

  if (length(roc_facet_rows) > 0) {
    roc_facet_data <- dplyr::bind_rows(roc_facet_rows)
    roc_labels <- roc_facet_data %>%
      dplyr::distinct(
        .data$OutcomeLabel, .data$BiomarkerLabel, .data$AUC,
        .data$AUC_Lower, .data$AUC_Upper, .data$N
      ) %>%
      dplyr::mutate(
        FalsePositiveRate = 0.98,
        Sensitivity = 0.02,
        MetricLabel = paste0(
          "AUC = ", sprintf("%.2f", .data$AUC),
          " (", sprintf("%.2f", .data$AUC_Lower),
          "\u2013", sprintf("%.2f", .data$AUC_Upper), ")\n",
          "N = ", .data$N
        )
      )

    ROCFacets <- ggplot2::ggplot(
      roc_facet_data,
      ggplot2::aes(x = .data$FalsePositiveRate, y = .data$Sensitivity)
    ) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2) +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::geom_text(
        data = roc_labels,
        ggplot2::aes(
          x = .data$FalsePositiveRate,
          y = .data$Sensitivity,
          label = .data$MetricLabel
        ),
        inherit.aes = FALSE,
        hjust = 1,
        vjust = 0,
        size = 3
      ) +
      ggplot2::facet_grid(
        rows = ggplot2::vars(.data$OutcomeLabel),
        cols = ggplot2::vars(.data$BiomarkerLabel)
      ) +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(
        x = "1 - Specificity",
        y = "Sensitivity",
        title = "Adjusted ROC curves by biomarker"
      ) +
      ggplot2::theme_minimal()
  }

  list(
    PerformanceTable = PerformanceTable,
    RegressionTable = RegressionTable,
    ThresholdTable = ThresholdTable,
    FailureTable = FailureTable,
    Validation = dplyr::bind_rows(lapply(evaluation_list, function(x) {
      if (!nrow(x$Validation)) return(NULL)
      dplyr::mutate(x$Validation, Outcome = x$Metadata$OutcomeVariable,
        Biomarker = x$Metadata$BiomarkerVariable, .before = 1)
    })),
    AxisOrder = AxisOrder,
    Evaluations = evaluation_list,
    Plots = list(
      Heatmap = Heatmap,
      AUC = AUCPlot,
      IncrementalAUC = IncrementalAUCPlot,
      R2 = R2Plot,
      IncrementalR2 = IncrementalR2Plot,
      BiomarkerPanels = BiomarkerPanels,
      ROCFacets = ROCFacets
    ),
    Metadata = list(
      InputRows = nrow(data), IDVariable = id_var,
      ExcludedRows = setdiff(seq_len(nrow(data)), unlist(lapply(evaluation_list, function(x) x$Predictions$Row))),
      Participants = if (is.null(id_var)) NA_integer_ else length(unique(data[[id_var]])),
      OutcomeVariables = outcome_vars,
      BiomarkerVariables = biomarker_vars,
      Covariates = covariates,
      ValidationMethod = Validation,
      HeatmapMetric = HeatmapMetric,
      CILevel = CILevel,
      Relabeled = Relabel,
      AnalysisSample = AnalysisSample,
      PairwiseCompleteCases = AnalysisSample == "per_biomarker"
    )
  )
}
