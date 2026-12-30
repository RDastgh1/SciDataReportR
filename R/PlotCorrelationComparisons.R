#' Compare correlations between two independent groups
#'
#' Compare the same correlation in two independent groups. `DeltaR` is the
#' comparison group correlation minus the reference group correlation. A positive
#' value means the correlation is more positive in the comparison group. Check
#' `TestAvailable` and `ComparisonStatus` before reporting a p-value. Optional outlines or stripes mark
#' a change of sign.
#'
#' @details
#' The orange-charcoal-cyan palette distinguishes differences in correlations
#' from the individual correlations shown by [PlotCorrelationsHeatmap()].
#' Orange means a more negative correlation in the comparison group and
#' cyan means a more positive one. Near-black marks zero difference. Gray
#' diagonal cells mark self-comparisons and light gray marks missing estimates.
#' White stars indicate significance for the difference between groups.
#'
#' Both `Unadjusted$plot` and `FDRCorrected$plot` are ggplots. Set
#' `low_color`, `mid_color`, and `high_color` for a custom three-color gradient
#' or replace the tile fill scale on either plot with
#' [ggplot2::scale_fill_gradient2()] or [ggplot2::scale_fill_gradientn()].
#' Keep zero at the midpoint and use common limits when comparing figures.
#' Replacing a ggplot scale leaves the results and existing widgets unchanged.
#'
#' Pearson correlations without covariates use the usual independent-samples
#' Fisher-z comparison. Spearman and residualized partial-correlation
#' comparisons use an approximate Fisher-z calculation; inspect
#' `Results$InferenceStatus` or `Metadata$InferenceStatus` before interpreting
#' those p-values. Perfect correlations retain the descriptive difference
#' but the Fisher test is unavailable. Inspect `Diagnostics` for failures.
#'
#' When `comparison_group` and `reference_group` are both omitted for a
#' two-level factor, the first factor level is used as the reference group and
#' the second factor level as the comparison group. For non-factor grouping
#' variables, observed order is used. When more than two groups are present,
#' both groups must be specified explicitly.
#'
#' @param data A data frame.
#' @param predictor_vars Character vector of predictor variables. If `NULL`,
#'   variable selection is inherited from [PlotCorrelationsHeatmap()].
#' @param outcome_vars Optional character vector of outcome variables. If
#'   `NULL`, the same variables are used on both axes.
#' @param group_var Character string naming the grouping variable.
#' @param comparison_group Optional level of `group_var` used as the comparison
#'   group. Positive DeltaR values indicate a more positive correlation in this
#'   group relative to the reference group.
#' @param reference_group Optional level of `group_var` used as the reference
#'   group.
#' @param covariates Optional character vector of covariates used to calculate
#'   partial correlations within each group.
#' @param method Correlation method. Either `"pearson"` or `"spearman"`.
#' @param Relabel Logical indicating whether variable labels should be used
#'   when available.
#' @param TreatOrdinalAs Passed to [PlotCorrelationsHeatmap()].
#' @param min_n Minimum number of complete observations required for an
#'   individual correlation.
#' @param eps Variance tolerance passed to [PlotCorrelationsHeatmap()].
#' @param fdr_scope Scope for FDR correction of correlation-comparison tests.
#'   One of `"matrix"`, `"per_outcome"`, or `"per_predictor"`.
#' @param reversal_style How correlations with opposite signs should be shown.
#'   One of `"none"` (default), `"outline"`, or `"stripe"`. Stripes are a
#'   static-only display option and require `ggpattern`. Widgets use outlines for stripes.
#' @param interactive Optional interactive output. One of `"none"` (default),
#'   `"plotly"`, `"girafe"`, or `"both"`. Static ggplots are always retained
#'   in `Unadjusted$plot` and `FDRCorrected$plot`; requested widgets are added
#'   under `Interactive`.
#' @param low_color Color representing negative DeltaR values.
#' @param mid_color Color representing DeltaR = 0.
#' @param high_color Color representing positive DeltaR values.
#' @param color_limits Optional limits within -2 to 2. By default the scale
#'   spans -0.6 to 0.6 and expands symmetrically to include larger differences.
#'   Values outside explicit limits use the nearest endpoint color.
#' @param triangle Display "full" (default), "upper", or "lower" half of a
#'   symmetric comparison matrix. This affects plots only; returned matrices
#'   and Results remain complete.
#'
#' @return A list containing:
#' \describe{
#'   \item{Correlations}{The original [PlotCorrelationsHeatmap()] objects for
#'     the comparison and reference groups.}
#'   \item{Unadjusted}{Matrices and heatmap using raw comparison p-values.}
#'   \item{FDRCorrected}{Matrices and heatmap using FDR-adjusted comparison
#'     p-values.}
#'   \item{Results}{A tibble with one row per correlation pair.}
#'   \item{DirectionReversal}{Logical matrix indicating opposite correlation
#'     signs between groups.}
#'   \item{Metadata}{Comparison settings, group information, and the
#'     inferential approximation used.}
#'   \item{Interactive}{Optional Plotly and/or ggiraph widgets.}
#' }
#'
#' @references
#' Patterned tiles use `ggpattern`. Interactive plots use `ggiraph` or
#' `plotly`.
#'
#' Mike FC, Davis T, ggplot2 authors (2026). ggpattern: 'ggplot2' Pattern
#' Geoms. R package version 1.3.1. \doi{10.32614/CRAN.package.ggpattern}
#'
#' Gohel D, Skintzos P (2026). ggiraph: Make 'ggplot2' Graphics Interactive.
#' R package version 0.9.6. \doi{10.32614/CRAN.package.ggiraph}
#'
#' Sievert C (2020). Interactive Web-Based Data Visualization with R,
#' plotly, and shiny. Chapman and Hall/CRC. ISBN 9781138331457.
#' \doi{10.1201/9780429447273}
#'
#' @examples
#' library(dplyr)
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' vars_Biomarkers <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
#'                      "Adiponectin", "Leptin", "Fibrinogen", "MMP7")
#' fit <- PlotCorrelationComparisons(
#'   data = df_All, predictor_vars = vars_Biomarkers,
#'   outcome_vars = vars_Biomarkers, group_var = "Diagnosis",
#'   triangle = "upper",
#'   reference_group = "Control", comparison_group = "Impaired"
#' )
#' fit$FDRCorrected$plot
#' fit$FDRCorrected$plot + ggplot2::scale_fill_gradient2(
#'   name = "Delta r (Impaired - Control)", low = "#9E4381", mid = "#101014",
#'   high = "#27BDA5", midpoint = 0, limits = c(-2, 2), na.value = "grey90"
#' )
#' fit$Results %>%
#'   dplyr::select(Predictor, Outcome, DeltaR, PValue, TestAvailable, ComparisonStatus) %>%
#'   head()
#'
#' data(SampleData)
#'
#' # If sex is a factor with levels c("Male", "Female"),
#' # Male is automatically the reference and Female the comparison.
#' #
#' # res <- PlotCorrelationComparisons(
#' #   data = df_All,
#' #   predictor_vars = c("age", "AXL", "Ferritin", "IL_6"),
#' #   outcome_vars = c("Cortisol", "Insulin"),
#' #   group_var = "sex",
#' #   covariates = "Diagnosis",
#' #   method = "spearman",
#' #   triangle = "full"
#' # )
#' #
#' # res$FDRCorrected$plot
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#' @param cluster_rows,cluster_columns Logical; cluster heatmap rows and columns.
#' @details
#' Categorical input safeguards apply to `group_var`.
#' Numeric columns are converted locally to factors, with a warning, only when
#' all observed values are finite whole-number codes and there are at most 10
#' distinct non-missing values. Other numeric inputs error: explicitly convert
#' the column to a factor first if categorical treatment is intended (for
#' example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values alone
#' do not establish categorical meaning. Factors, character columns, and logical
#' columns are accepted; more than 10 observed categories warn and continue.
#' Entirely missing columns produce unavailable statistical requests; unsupported types error. Caller data are unchanged,
#' and existing restrictions on the required number of groups still apply.
#' @section Interactive visualization:
#' For a single returned ggplot named `p`, use `SciDataReportR::MakeInteractive(p)`
#' to inspect group correlations, paired counts, differences and inference status.
#' Supported tile maps use ggiraph to keep cell labels aligned.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#'
#' @section Reading the plot:
#' * **Rows** show predictors.
#' * **Columns** show outcomes.
#' * **Color** shows the comparison group correlation minus the reference group
#'   correlation.
#' * **Shape and size** are fixed for the tiles. Symbols refer to the difference
#'   between correlations.
#' * **Missing cells**. Check `ComparisonStatus` when either group has too few
#'   observations or a constant variable.
#' @seealso [PlotCorrelationsHeatmap()],
#'   [PlotSplitCorrelationHeatmap()],
#'   [PlotSigCorrelations()]
PlotCorrelationComparisons <- function(
    data,
    predictor_vars = NULL,
    outcome_vars = NULL,
    group_var,
    comparison_group = NULL,
    reference_group = NULL,
    covariates = NULL,
    method = "pearson",
    Relabel = TRUE,
    TreatOrdinalAs = "Categorical",
    min_n = 4,
    eps = 1e-12,
    fdr_scope = c("matrix", "per_outcome", "per_predictor"),
    reversal_style = c("none", "outline", "stripe"),
    interactive = c("none", "plotly", "girafe", "both"),
    low_color = "#FF9500",
    mid_color = "#101014",
    high_color = "#00DFFF",
    color_limits = NULL,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    triangle = c("full", "upper", "lower"),
    IncludeTrendSymbol = FALSE,
    Pthresh = 0.05,
    PVar = "PValue") {
  .scidr_inference <- ScidrStartInference("PlotCorrelationComparisons", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)


  # Validate inputs

  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  if (!is.logical(cluster_rows) || length(cluster_rows) != 1 || is.na(cluster_rows)) {
    stop("cluster_rows must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(cluster_columns) || length(cluster_columns) != 1 || is.na(cluster_columns)) {
    stop("cluster_columns must be TRUE or FALSE.", call. = FALSE)
  }

  if (
    length(group_var) != 1 ||
    !is.character(group_var) ||
    !group_var %in% names(data)
  ) {
    stop(
      "`group_var` must be the name of one column in `data`.",
      call. = FALSE
    )
  }

  data <- ScidrPrepareCategorical(data, group_var, "group_var")

  method <- match.arg(
    tolower(method),
    c("pearson", "spearman")
  )

  fdr_scope <- match.arg(fdr_scope)
  reversal_style <- match.arg(reversal_style)
  interactive <- match.arg(interactive)
  triangle <- match.arg(triangle)

  auto_limits <- is.null(color_limits)
  if (auto_limits) color_limits <- c(-0.6, 0.6)
  if (
    length(color_limits) != 2 ||
    !all(is.finite(color_limits)) ||
    color_limits[1] >= 0 ||
    color_limits[2] <= 0
  ) {
    stop(
      "`color_limits` must contain one negative and one positive value.",
      call. = FALSE
    )
  }

  if (color_limits[1] < -2 || color_limits[2] > 2) {
    stop(
      "`color_limits` cannot extend beyond the theoretical DeltaR range of -2 to 2.",
      call. = FALSE
    )
  }

  ScidrValidateVariables(
    data,
    group_var,
    "group_var"
  )

  ScidrValidateVariables(
    data,
    predictor_vars,
    "predictor_vars"
  )

  ScidrValidateVariables(
    data,
    outcome_vars,
    "outcome_vars"
  )

  ScidrValidateVariables(
    data,
    covariates,
    "covariates"
  )

  # Determine groups

  group_values <- data[[group_var]]

  if (is.factor(group_values)) {

    available_groups <- levels(
      droplevels(group_values)
    )

  } else {

    available_groups <- unique(
      as.character(
        group_values[!is.na(group_values)]
      )
    )
  }

  if (!length(available_groups)) return(ScidrFailRequestedInference("PlotCorrelationComparisons",
    "Grouping variable has no observed non-missing levels.", group_var))
  if (length(available_groups) < 2) {
    stop(
      sprintf(
        "`group_var` '%s' must contain at least two observed groups.",
        group_var
      ),
      call. = FALSE
    )
  }

  if (
    is.null(comparison_group) &&
    is.null(reference_group)
  ) {

    if (length(available_groups) != 2) {
      stop(
        paste0(
          "`group_var` '",
          group_var,
          "' contains ",
          length(available_groups),
          " observed groups: ",
          paste(available_groups, collapse = ", "),
          ". Specify `comparison_group` and `reference_group` explicitly ",
          "when more than two groups are present."
        ),
        call. = FALSE
      )
    }

    reference_group <- available_groups[1]
    comparison_group <- available_groups[2]
  }

  if (
    is.null(comparison_group) &&
    !is.null(reference_group)
  ) {

    if (!as.character(reference_group) %in% available_groups) {
      stop(
        sprintf(
          "`reference_group` '%s' was not found in `%s`. Available groups: %s.",
          reference_group,
          group_var,
          paste(available_groups, collapse = ", ")
        ),
        call. = FALSE
      )
    }

    remaining_groups <- setdiff(
      available_groups,
      as.character(reference_group)
    )

    if (length(remaining_groups) != 1) {
      stop(
        paste0(
          "Could not uniquely determine `comparison_group` because `",
          group_var,
          "` contains more than two groups. Specify both groups explicitly."
        ),
        call. = FALSE
      )
    }

    comparison_group <- remaining_groups
  }

  if (
    !is.null(comparison_group) &&
    is.null(reference_group)
  ) {

    if (!as.character(comparison_group) %in% available_groups) {
      stop(
        sprintf(
          "`comparison_group` '%s' was not found in `%s`. Available groups: %s.",
          comparison_group,
          group_var,
          paste(available_groups, collapse = ", ")
        ),
        call. = FALSE
      )
    }

    remaining_groups <- setdiff(
      available_groups,
      as.character(comparison_group)
    )

    if (length(remaining_groups) != 1) {
      stop(
        paste0(
          "Could not uniquely determine `reference_group` because `",
          group_var,
          "` contains more than two groups. Specify both groups explicitly."
        ),
        call. = FALSE
      )
    }

    reference_group <- remaining_groups
  }

  comparison_group <- as.character(comparison_group)
  reference_group <- as.character(reference_group)

  if (!comparison_group %in% available_groups) {
    stop(
      sprintf(
        "`comparison_group` '%s' was not found in `%s`. Available groups: %s.",
        comparison_group,
        group_var,
        paste(available_groups, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  if (!reference_group %in% available_groups) {
    stop(
      sprintf(
        "`reference_group` '%s' was not found in `%s`. Available groups: %s.",
        reference_group,
        group_var,
        paste(available_groups, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  if (identical(comparison_group, reference_group)) {
    stop(
      "`comparison_group` and `reference_group` must be different.",
      call. = FALSE
    )
  }

  message(
    "Comparing ",
    comparison_group,
    " to ",
    reference_group,
    ": DeltaR = r(",
    comparison_group,
    ") - r(",
    reference_group,
    ")."
  )

  # Prepare data

  comparison_data <- data %>%
    dplyr::filter(
      as.character(.data[[group_var]]) == comparison_group
    )

  reference_data <- data %>%
    dplyr::filter(
      as.character(.data[[group_var]]) == reference_group
    )

  if (nrow(comparison_data) < min_n) {
    stop(
      sprintf(
        "Comparison group '%s' contains only %s observations; at least %s are required.",
        comparison_group,
        nrow(comparison_data),
        min_n
      ),
      call. = FALSE
    )
  }

  if (nrow(reference_data) < min_n) {
    stop(
      sprintf(
        "Reference group '%s' contains only %s observations; at least %s are required.",
        reference_group,
        nrow(reference_data),
        min_n
      ),
      call. = FALSE
    )
  }

  # Calculate group-specific correlations

  comparison_correlations <- PlotCorrelationsHeatmap(
    data = comparison_data,
    predictor_vars = predictor_vars,
    outcome_vars = outcome_vars,
    covariates = covariates,
    method = method,
    Relabel = Relabel,
    TreatOrdinalAs = TreatOrdinalAs,
    min_n = min_n,
    eps = eps,
    fdr_scope = fdr_scope
  )

  reference_correlations <- PlotCorrelationsHeatmap(
    data = reference_data,
    predictor_vars = predictor_vars,
    outcome_vars = outcome_vars,
    covariates = covariates,
    method = method,
    Relabel = Relabel,
    TreatOrdinalAs = TreatOrdinalAs,
    min_n = min_n,
    eps = eps,
    fdr_scope = fdr_scope
  )

  r_comparison <- comparison_correlations$Unadjusted$r
  r_reference <- reference_correlations$Unadjusted$r

  n_comparison <- comparison_correlations$Unadjusted$npairs
  n_reference <- reference_correlations$Unadjusted$npairs

  if (
    !identical(dim(r_comparison), dim(r_reference)) ||
    !identical(dimnames(r_comparison), dimnames(r_reference))
  ) {
    stop(
      paste(
        "The two group-specific correlation matrices do not have matching",
        "dimensions and variable names."
      ),
      call. = FALSE
    )
  }

  predictor_names <- rownames(r_comparison)
  outcome_names <- colnames(r_comparison)

  # Determine effective covariate dimensions

  k_comparison <- comparison_correlations$CovariateDf
  k_reference <- reference_correlations$CovariateDf
  delta_r <- r_comparison - r_reference
  Fisher <- function(r) {
    r[abs(r) >= 1 - 4 * .Machine$double.eps] <- NA_real_
    atanh(r)
  }
  fisher_comparison <- Fisher(r_comparison)
  fisher_reference <- Fisher(r_reference)
  cohens_q <- fisher_comparison -
    fisher_reference

  denominator_comparison <-
    n_comparison - k_comparison - 3

  denominator_reference <-
    n_reference - k_reference - 3

  variance_multiplier <- if (method == "spearman") {
    1.06
  } else {
    1
  }

  valid_test <-
    is.finite(cohens_q) &
    is.finite(denominator_comparison) &
    is.finite(denominator_reference) &
    denominator_comparison > 0 &
    denominator_reference > 0

  standard_error <- matrix(
    NA_real_,
    nrow = nrow(r_comparison),
    ncol = ncol(r_comparison),
    dimnames = dimnames(r_comparison)
  )

  standard_error[valid_test] <- sqrt(
    variance_multiplier /
      denominator_comparison[valid_test] +
      variance_multiplier /
      denominator_reference[valid_test]
  )

  fisher_z <- cohens_q /
    standard_error

  p_value <- 2 * stats::pnorm(
    -abs(fisher_z)
  )

  p_value[!valid_test] <- NA_real_

  direction_reversal <-
    sign(r_comparison) != sign(r_reference)

  direction_reversal[
    is.na(r_comparison) |
      is.na(r_reference) |
      r_comparison == 0 |
      r_reference == 0
  ] <- FALSE

  p_adjusted <- CorrelationAdjust(p_value, fdr_scope)

  # Apply labels

  # Reuse the display labels already prepared by PlotCorrelationsHeatmap().
  plot_data_labels <- comparison_correlations$Unadjusted$plot$data
  predictor_labels <- stats::setNames(
    as.character(plot_data_labels$XLabel),
    plot_data_labels$XVar
  )
  predictor_labels <- predictor_labels[!duplicated(names(predictor_labels))]
  predictor_labels <- predictor_labels[predictor_names]
  outcome_labels <- stats::setNames(
    as.character(plot_data_labels$YLabel),
    plot_data_labels$YVar
  )
  outcome_labels <- outcome_labels[!duplicated(names(outcome_labels))]
  outcome_labels <- outcome_labels[outcome_names]

  inference_status <- if (method == "pearson" && length(covariates) == 0) {
    "Fisher-z test for independent Pearson correlations"
  } else if (method == "spearman" && length(covariates) == 0) {
    "Approximate Fisher-z test for independent Spearman correlations"
  } else if (method == "pearson") {
    "Approximate Fisher-z test for residualized partial correlations"
  } else {
    "Approximate Fisher-z test for partial rank correlations"
  }

  # Build tidy results

  results <- tidyr::expand_grid(
    Predictor = predictor_names,
    Outcome = outcome_names
  ) %>%
    dplyr::mutate(
      PredictorIndex = match(
        Predictor,
        predictor_names
      ),
      OutcomeIndex = match(
        Outcome,
        outcome_names
      ),
      RComparison = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ r_comparison[.x, .y]
      ),
      RReference = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ r_reference[.x, .y]
      ),
      DeltaR = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ delta_r[.x, .y]
      ),
      CohensQ = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ cohens_q[.x, .y]
      ),
      FisherZ = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ fisher_z[.x, .y]
      ),
      PValue = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ p_value[.x, .y]
      ),
      PAdjusted = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ p_adjusted[.x, .y]
      ),
      NComparison = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ n_comparison[.x, .y]
      ),
      NReference = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ n_reference[.x, .y]
      ),
      CovariateDfComparison = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ k_comparison[.x, .y]
      ),
      CovariateDfReference = purrr::map2_dbl(
        PredictorIndex,
        OutcomeIndex,
        ~ k_reference[.x, .y]
      ),
      DirectionReversal = purrr::map2_lgl(
        PredictorIndex,
        OutcomeIndex,
        ~ direction_reversal[.x, .y]
      ),
      TestAvailable = purrr::map2_lgl(
        PredictorIndex,
        OutcomeIndex,
        ~ valid_test[.x, .y]
      ),
      PredictorLabel = unname(
        predictor_labels[Predictor]
      ),
      OutcomeLabel = unname(
        outcome_labels[Outcome]
      ),
      Direction = dplyr::case_when(
        DirectionReversal ~ "Opposite signs",
        RComparison > 0 & RReference > 0 ~ "Both positive",
        RComparison < 0 & RReference < 0 ~ "Both negative",
        TRUE ~ "No reversal"
      ),
      InferenceStatus = inference_status,
      CellId = paste(Predictor, Outcome, sep = "__")
    ) %>%
    dplyr::select(
      Predictor,
      Outcome,
      PredictorLabel,
      OutcomeLabel,
      RComparison,
      RReference,
      DeltaR,
      CohensQ,
      FisherZ,
      PValue,
      PAdjusted,
      NComparison,
      NReference,
      CovariateDfComparison,
      CovariateDfReference,
      DirectionReversal,
      Direction,
      InferenceStatus,
      TestAvailable,
      CellId
    )

  results <- results %>% dplyr::filter(Predictor != Outcome)

  results <- results %>%
    dplyr::mutate(
      HoverText = paste0(
        "<b>", ScidrHoverEscape(PredictorLabel), " \u00d7 ", ScidrHoverEscape(OutcomeLabel), "</b>",
        ScidrHoverField("Method", method),
        ScidrHoverField(paste(comparison_group, "correlation"), RComparison),
        ScidrHoverField(paste(comparison_group, "paired N"), NComparison),
        ScidrHoverField(paste(reference_group, "correlation"), RReference),
        ScidrHoverField(paste(reference_group, "paired N"), NReference),
        ScidrHoverField(paste0("Delta r (", comparison_group, " - ", reference_group, ")"), DeltaR),
        ScidrHoverField("Cohen's q", CohensQ),
        ScidrHoverField("Z", FisherZ),
        ScidrHoverField("p", PValue, TRUE),
        ScidrHoverField("FDR p", PAdjusted, TRUE),
        ScidrHoverField("Direction", Direction),
        ScidrHoverField("Inference", InferenceStatus)
      ),
      ComparisonStatus = dplyr::case_when(
        TestAvailable ~ "Testable",
        !is.finite(RComparison) ~ paste("Unavailable correlation in", comparison_group),
        !is.finite(RReference) ~ paste("Unavailable correlation in", reference_group),
        !is.finite(CohensQ) ~ "Unavailable Fisher test at a perfect correlation",
        !is.finite(RComparison) | !is.finite(RReference) ~
          "Unavailable: correlation could not be estimated in one or both groups",
        TRUE ~
          "Unavailable: insufficient pairwise observations after covariate adjustment"
      ),
      Status = ifelse(TestAvailable, "ok", "failed"),
      Reason = ifelse(TestAvailable, NA_character_, .data$ComparisonStatus),
      InferenceApproximate = method == "spearman" || length(covariates) > 0,
      stars = CorrelationStars(ScidrInferenceP(PValue, PAdjusted), threshold = Pthresh, IncludeTrendSymbol = IncludeTrendSymbol),
      stars_FDR = CorrelationStars(PAdjusted, threshold = Pthresh, IncludeTrendSymbol = IncludeTrendSymbol),
      ReversalPattern = dplyr::if_else(
        DirectionReversal,
        "Opposite signs",
        "Same sign"
      ),
      PredictorLabel = factor(
        PredictorLabel,
        levels = rev(unname(predictor_labels))
      ),
      OutcomeLabel = factor(
        OutcomeLabel,
        levels = unname(outcome_labels)
      )
    )

  triangle_display <- .ResolveHeatmapTriangle(
    data = results, row_id = "Predictor", column_id = "Outcome", value = "DeltaR",
    row_order = predictor_names, column_order = outcome_names,
    cluster_rows = cluster_rows, cluster_columns = cluster_columns,
    triangle = triangle
  )
  AxisOrder <- triangle_display$AxisOrder
  results_display <- triangle_display$PlotData
  predictor_axis_labels <- stats::setNames(
    as.character(predictor_labels[AxisOrder$rows]), AxisOrder$rows
  )
  outcome_axis_labels <- stats::setNames(
    as.character(outcome_labels[AxisOrder$columns]), AxisOrder$columns
  )
  results$PredictorOrder <- factor(results$Predictor, levels = rev(AxisOrder$rows))
  results$OutcomeOrder <- factor(results$Outcome, levels = AxisOrder$columns)
  results_display$PredictorOrder <- factor(results_display$Predictor, levels = rev(AxisOrder$rows))
  results_display$OutcomeOrder <- factor(results_display$Outcome, levels = AxisOrder$columns)

  # Build plots
  if (auto_limits) {
    color_limits <- c(-1, 1) * max(0.6, abs(results$DeltaR), na.rm = TRUE)
  }
  palette_colors <- c(low_color, mid_color, high_color)
  stops <- c(color_limits[1], 0, color_limits[2])
  if (identical(palette_colors, c("#FF9500", "#101014", "#00DFFF"))) {
    palette_colors <- c(low_color, "#B74905", mid_color, "#007996", high_color)
    stops <- sort(c(stops, color_limits / 2))
  }

  # Match self-comparisons by variable, even when axes are reordered.
  if (AxisOrder$is_symmetric) {
    df_Diagonal <- data.frame(
      OutcomeOrder = factor(AxisOrder$rows, levels = AxisOrder$columns),
      PredictorOrder = factor(AxisOrder$rows, levels = rev(AxisOrder$rows))
    )
  }
  border_color <- "#45454B"


  build_comparison_heatmap <- function(
      plot_data,
      star_column,
      backend = c("static", "plotly", "girafe"),
      style = reversal_style) {

    backend <- match.arg(backend)
    style <- match.arg(style, c("outline", "stripe", "none"))
    if (backend != "static" && style == "stripe") style <- "outline"
    if (style == "stripe" && !requireNamespace("ggpattern", quietly = TRUE)) {
      warning("Package 'ggpattern' is not installed; using reversal outlines.", call. = FALSE)
      style <- "outline"
    }

    p <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = OutcomeOrder, y = PredictorOrder, fill = DeltaR)
    )

    if (backend == "static") p$mapping$text <- ggplot2::aes(text = .data$HoverText)$text
    if (backend == "girafe") {
      p <- p +
        ggiraph::geom_tile_interactive(
          ggplot2::aes(tooltip = HoverText, data_id = CellId),
          colour = border_color,
          linewidth = 0.32
        )
    } else if (style == "stripe") {
      p <- p +
        ggpattern::geom_tile_pattern(
          ggplot2::aes(pattern = ReversalPattern),
          pattern_fill = NA,
          pattern_colour = "white",
          pattern_density = 0.08,
          pattern_spacing = 0.04,
          pattern_angle = 45,
          colour = border_color,
          linewidth = 0.32
        ) +
        ggpattern::scale_pattern_manual(
          values = c("Same sign" = "none", "Opposite signs" = "stripe"),
          name = "Direction reversal"
        )
    } else if (backend == "plotly") {
      p <- p +
        suppressWarnings(
          ggplot2::geom_tile(
            ggplot2::aes(text = HoverText),
            colour = border_color,
            linewidth = 0.32
          )
        )
    } else {
      p <- p + ggplot2::geom_tile(colour = border_color, linewidth = 0.32)
    }

    if (AxisOrder$is_symmetric) {
      p <- p + ggplot2::geom_tile(
        data = df_Diagonal, inherit.aes = FALSE,
        ggplot2::aes(x = OutcomeOrder, y = PredictorOrder),
        fill = "#35353B", colour = border_color, linewidth = 0.32
      )
    }

    if (style == "outline" && any(plot_data$DirectionReversal, na.rm = TRUE)) {
      p <- p +
        ggplot2::geom_tile(
          data = plot_data %>% dplyr::filter(DirectionReversal),
          colour = "white",
          fill = NA,
          linewidth = 0.7
        )
    }

    # A thin dark edge keeps white stars legible on bright tiles.
    df_Stars <- plot_data[!is.na(plot_data[[star_column]]) & plot_data[[star_column]] != "", ]
    StarLayer <- function(color, dx = 0, dy = 0) {
      ggplot2::geom_text(
        data = df_Stars, ggplot2::aes(label = .data[[star_column]]),
        size = 6, fontface = "bold", colour = color,
        nudge_x = dx, nudge_y = dy - 0.058, na.rm = TRUE
      )
    }
    if (nrow(df_Stars) > 0) {
      for (angle in (0:7) * pi / 4) {
        p <- p + StarLayer("#172131", 0.012 * cos(angle), 0.012 * sin(angle))
      }
      p <- p + StarLayer("white")
    }

    p +
      ggplot2::scale_fill_gradientn(
        colours = palette_colors,
        values = scales::rescale(stops, from = color_limits),
        limits = color_limits, oob = scales::squish, na.value = "grey90",
        name = paste0("Delta r\n", comparison_group, " - ", reference_group)
      ) +
      ggplot2::scale_x_discrete(limits = AxisOrder$columns, labels = outcome_axis_labels, expand = c(0, 0.5)) +
      ggplot2::scale_y_discrete(limits = rev(AxisOrder$rows), labels = predictor_axis_labels, expand = c(0, 0.5)) +
      ggplot2::labs(x = NULL, y = NULL,
        subtitle = if (star_column == "stars" && .scidr_inference$PVar != "PValueFDR") "Significance: raw p-values (no multiple-comparison correction)" else ScidrAdjustedSignificanceSubtitle(fdr_scope)) +
      ggplot2::coord_fixed() +
      ScidrMatrixTheme()
  }

  raw_plot <- build_comparison_heatmap(results_display, "stars")
  fdr_plot <- build_comparison_heatmap(results_display, "stars_FDR")

  # Return result

  out <- list(
    Correlations = list(
      Comparison = comparison_correlations,
      Reference = reference_correlations
    ),
    Unadjusted = list(
      delta_r = delta_r,
      cohens_q = cohens_q,
      z = fisher_z,
      p = p_value,
      r_comparison = r_comparison,
      r_reference = r_reference,
      n_comparison = n_comparison,
      n_reference = n_reference,
      plot = raw_plot
    ),
    FDRCorrected = list(
      delta_r = delta_r,
      cohens_q = cohens_q,
      z = fisher_z,
      p = p_adjusted,
      r_comparison = r_comparison,
      r_reference = r_reference,
      n_comparison = n_comparison,
      n_reference = n_reference,
      plot = fdr_plot
    ),
    Results = results,
    AxisOrder = AxisOrder,
    DirectionReversal = direction_reversal,
    Metadata = list(
      GroupVariable = group_var,
      StarThreshold = Pthresh,
      ComparisonGroup = comparison_group,
      ReferenceGroup = reference_group,
      DeltaRDefinition = paste0(
        "r(",
        comparison_group,
        ") - r(",
        reference_group,
        ")"
      ),
      CorrelationMethod = method,
      Covariates = covariates,
      FDRScope = fdr_scope,
      InferenceStatus = inference_status,
      SpearmanVarianceMultiplier = if (method == "spearman") {
        1.06
      } else {
        NA_real_
      },
      ColorLimits = color_limits,
      ReversalStyle = reversal_style,
      Triangle = triangle,
      TriangleApplied = AxisOrder$triangle_applied
    )
  )

  if (interactive %in% c("plotly", "both")) {
    if (!requireNamespace("plotly", quietly = TRUE)) {
      stop("Package 'plotly' is required for interactive = 'plotly' or 'both'.", call. = FALSE)
    }
    out$Interactive$Plotly <- list(
      Unadjusted = MakeInteractive(
        build_comparison_heatmap(results_display, "stars", backend = "plotly"),
        engine = "plotly"
      ),
      FDRCorrected = MakeInteractive(
        build_comparison_heatmap(results_display, "stars_FDR", backend = "plotly"),
        engine = "plotly"
      )
    )
  }

  if (interactive %in% c("girafe", "both")) {
    if (!requireNamespace("ggiraph", quietly = TRUE)) {
      stop("Package 'ggiraph' is required for interactive = 'girafe' or 'both'.", call. = FALSE)
    }
    out$Interactive$Girafe <- list(
      Unadjusted = MakeInteractive(
        build_comparison_heatmap(results_display, "stars", backend = "girafe"),
        engine = "girafe"
      ),
      FDRCorrected = MakeInteractive(
        build_comparison_heatmap(results_display, "stars_FDR", backend = "girafe"),
        engine = "girafe"
      )
    )
  }

  out$p <- out$Unadjusted
  out$p_fdr <- out$FDRCorrected

  out
}

#' @rdname PlotAnnotations
#' @order 2
#' @export
add_delta_r_and_stars <- function(
    res,
    star_from = c("fdr", "raw"),
    delta_digits = 2,
    delta_size = 3,
    star_size = 5,
    delta_color = "white",
    star_color = "white",
    delta_nudge_y = -0.18,
    star_nudge_y = 0.20,
    remove_existing_stars = TRUE,
    IncludeTrendSymbol = FALSE) {

  star_from <- match.arg(star_from)

  if (
    is.null(res$Results) ||
    is.null(res$Unadjusted$plot) ||
    is.null(res$FDRCorrected$plot)
  ) {
    stop(
      paste(
        "`res` must be an object returned by",
        "`PlotCorrelationComparisons()`."
      ),
      call. = FALSE
    )
  }

  if (star_from == "fdr") {
    p <- res$FDRCorrected$plot
    p_column <- "PAdjusted"
  } else {
    p <- res$Unadjusted$plot
    p_column <- "PValue"
  }

  d <- p$data

  if (!all(c("DeltaR", p_column) %in% names(d))) {
    stop(
      "The selected comparison plot does not contain DeltaR and p-values.",
      call. = FALSE
    )
  }

  d <- d %>%
    dplyr::mutate(
      DeltaLabel = dplyr::if_else(
        is.na(DeltaR),
        "",
        sprintf(
          paste0("%+.", delta_digits, "f"),
          DeltaR
        )
      ),
      StarLabel = CorrelationStars(
        .data[[p_column]],
        threshold = if (is.null(res$Metadata$StarThreshold)) 0.05 else res$Metadata$StarThreshold,
        IncludeTrendSymbol = IncludeTrendSymbol
      )
    )

  if (remove_existing_stars && length(p$layers) > 0) {

    keep_layer <- vapply(
      p$layers,
      function(layer) {

        if (!inherits(layer$geom, "GeomText")) {
          return(TRUE)
        }

        if (is.null(layer$mapping$label)) {
          return(TRUE)
        }

        label_expression <- paste(
          deparse(layer$mapping$label),
          collapse = ""
        )

        !grepl(
          "star",
          label_expression,
          ignore.case = TRUE
        )
      },
      logical(1)
    )

    p$layers <- p$layers[keep_layer]
  }

  p +
    ggplot2::geom_text(
      data = d,
      ggplot2::aes(
        label = DeltaLabel
      ),
      inherit.aes = TRUE,
      colour = delta_color,
      size = delta_size,
      position = ggplot2::position_nudge(
        y = delta_nudge_y
      ),
      na.rm = TRUE
    ) +
    ggplot2::geom_text(
      data = d,
      ggplot2::aes(
        label = StarLabel
      ),
      inherit.aes = TRUE,
      colour = star_color,
      size = star_size,
      position = ggplot2::position_nudge(
        y = star_nudge_y
      ),
      na.rm = TRUE
    )
}
