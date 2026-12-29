#' Plot non-directional mixed-type pairwise mining matrices
#'
#' Screen continuous and categorical variables against a referent group. Color
#' shows magnitude. The continuous panel uses absolute differences on the referent
#' scale. The categorical panel uses Cramér’s V. Covariates apply only to
#' continuous comparisons. For these models, `N` counts all observations used
#' in the fit. `NGroup` and `NReferent` count the two groups in each contrast
#' after excluding missing outcomes and covariates.
#'
#' @param CatMethod Use `"auto"` to select Fisher's test if any expected count
#'   is below five and Pearson's chi-squared test otherwise. Use `"fisher"`
#'   or `"chisq"` to choose the test. Fisher's test is exact for two-by-two
#'   tables and uses 10,000 simulations for larger tables.
#' @param fisher_seed Local seed for simulated Fisher tests. Use `NULL` to use
#'   the current random number stream.
#' @param continuity_correction Apply Yates' correction to two-by-two
#'   chi-squared p-values (default `TRUE`). This does not affect Cramer's V
#'   or Fisher's exact test. Use the same setting when comparing functions.
#' @param data A data frame with labelled variables.
#' @param group_var Character scalar naming the grouping variable.
#' @param variables Character vector of continuous or categorical variables.
#' @param Referent Character scalar naming the referent level of `group_var`.
#' @param covariates Optional character vector of covariates. Continuous
#'   contrasts use these covariates; Cramer's V screening remains unadjusted.
#' @param adjust_scope Multiple-comparison correction scope: `"per_group"`,
#'   `"per_variable"`, `"matrix"`, or `"none"`.
#' @param adjust_method Method passed to \ifelse{latex}{\code{stats::p.adjust()}}{\code{\link[stats:p.adjust]{stats::p.adjust()}}}.
#' @param star_p Defaults to `"raw"` even though the default adjustment method is
#'   `"fdr"`. Choose `"adjusted"` for corrected stars or `"none"` to hide stars.
#'   Omit `PVar` when hiding stars because an explicit `PVar` overrides `star_p`
#'   here.
#' @param adjusted_outline Logical; outline cells significant after adjustment.
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#' @param adjusted_significance_threshold Threshold for adjusted-significant
#'   outlines.
#' @param adjusted_outline_color,adjusted_outline_linewidth Appearance of the
#'   adjusted-significant outline.
#' @param variable_metadata Optional data frame with `Variable` and optional
#'   `AnchorN`, `AlignedN`, `FilledPrior`, `FilledFuture`, and `TimeExtended`.
#' @param max_levels Maximum categorical levels allowed for one variable.
#' @param continuous_fill_limits,categorical_fill_limits Optional non-negative
#'   plotting limits for the continuous and categorical magnitude matrices.
#' @param x_axis_text_angle Numeric angle for phenotype labels.
#' @param row_label_width Approximate character width used to wrap row labels.
#' @param PVar Choose `"PValue"` for raw values, `"PValueFDR"` for BH, or
#'   `"AdjustedPValue"` for the method selected by `adjust_method`. Without an
#'   explicit `PVar`, `star_p` selects the source.
#'
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' For supported tile layers, ggiraph keeps labels aligned with cells. Other layouts use Plotly.
#'
#' @return An object of class `"SciDataReportRPairwiseMiningMatrix"` with
#'   `Plots`, `Results`, `ContinuousAudit`, `CategoryLevelResults`, `Settings`,
#'   `Models`, and `Warnings`. `Plots$Continuous` displays absolute
#'   referent-SD mean differences and `Plots$Categorical` displays pairwise
#'   Cramer's V. Both use an independent pale-gray-to-navy magnitude scale.
#'
#' @details
#' The required Referent determines the phenotype comparison columns.
#' Continuous cells are absolute `Group - Referent` contrasts in reference-SD
#' units. Categorical cells are pairwise Cramer's V values from contingency
#' tables, one row per variable. Check `Test` and `MinExpected` in `Results`
#' for each comparison. Cramer's V uses the uncorrected Pearson
#' statistic. For a two-by-two chi-squared test, the p-value uses Yates' continuity
#' correction by default. Each panel has its own legend because the units differ.
#'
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
#'
#' @references
#' Model contrasts use `emmeans::contrast()`.
#'
#' Lenth R, Piaskowski J (2026). emmeans: Estimated Marginal Means, aka
#' Least-Squares Means. R package version 2.0.3.
#' \doi{10.32614/CRAN.package.emmeans}
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' table(df_All$Genotype)
#' # Only two participants have E2E2.
#' df_Genotypes <- dplyr::filter(df_All, Genotype != "E2E2")
#' vars_Biomarkers <- c("Apolipoprotein_E", "Ab_42", "tau", "p_tau")
#' screen <- PlotPairwiseMiningMatrix(
#'   df_Genotypes, group_var = "Genotype", variables = c(vars_Biomarkers, "sex"),
#'   Referent = "E3E3", adjust_scope = "matrix", star_p = "adjusted"
#' )
#' screen$Plots$Continuous
#' screen$Plots$Categorical
#' # Check the counts before interpreting chi-square tests for small groups.
#' table(df_Genotypes$Genotype, df_Genotypes$sex)
#'
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#'
#' @section Reading the plot:
#' * **Rows** show measurements or individual category levels.
#' * **Columns** show groups compared with `Referent`.
#' * **Color** shows effect magnitude. The same color can represent differences in
#'   either direction.
#' * **Shape and size** are fixed for the tiles. Stars and optional outlines indicate
#'   significance.
#' * **Missing cells**. Check group counts and missing values when a contrast cannot
#'   be estimated.
#' @seealso [MakePairwiseHeatmap()],
#'   [PlotMiningMatrix()]
#' @param p_adjust_method Deprecated. Use `adjust_method`.
#' @param TreatOrdinalAs Use ordered groups by default or `"Continuous"` to analyze level ranks.
PlotPairwiseMiningMatrix <- function(data,
                                     group_var,
                                     variables,
                                     Referent,
                                     covariates = NULL,
                                     adjust_scope = c("per_group", "per_variable", "matrix", "none"),
                                     adjust_method = c("fdr", "bonferroni", "holm", "none"),
                                     star_p = c("raw", "adjusted", "none"),
                                     adjusted_outline = FALSE,
                                     adjusted_significance_threshold = 0.05,
                                     adjusted_outline_color = "black",
                                     adjusted_outline_linewidth = 1.0,
                                     variable_metadata = NULL,
                                     max_levels = 30,
                                     continuous_fill_limits = NULL,
                                     categorical_fill_limits = NULL,
                                     x_axis_text_angle = 0,
                                     row_label_width = 58,
                                     IncludeTrendSymbol = FALSE,
    Pthresh = 0.05,
    PVar = "PValue",
    TreatOrdinalAs = "Categorical",
    p_adjust_method = lifecycle::deprecated(),
    continuity_correction = TRUE,
    CatMethod = c("auto", "chisq", "fisher"), fisher_seed = 1L) {
  CatMethod <- match.arg(CatMethod)
  if (!is.null(fisher_seed)) withr::local_seed(fisher_seed)
  if (!is.logical(continuity_correction) || length(continuity_correction) != 1L || is.na(continuity_correction)) {
    stop("continuity_correction must be TRUE or FALSE.")
  }
  if (!missing(p_adjust_method)) {
    if (!missing(adjust_method)) stop("Supply only one of adjust_method and p_adjust_method.")
    lifecycle::deprecate_warn("23.0.0", "PlotPairwiseMiningMatrix(p_adjust_method)", "PlotPairwiseMiningMatrix(adjust_method)")
    adjust_method <- p_adjust_method
  }
  .scidr_inference <- ScidrStartInference("PlotPairwiseMiningMatrix", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  adjust_scope <- match.arg(adjust_scope)
  adjust_method <- match.arg(adjust_method)
  star_p <- match.arg(star_p)
  if ("PVar" %in% names(.scidr_inference$Call) || !is.null(.scidr_inference$Parent)) star_p <- if (PVar == "PValue") "raw" else "adjusted"
  if (!"PVar" %in% names(.scidr_inference$Call) && is.null(.scidr_inference$Parent) && star_p == "adjusted") .scidr_inference$PVar <- "AdjustedPValue"
  if (!is.logical(adjusted_outline) || length(adjusted_outline) != 1 || is.na(adjusted_outline)) stop("adjusted_outline must be TRUE or FALSE.")
  if (!is.numeric(adjusted_significance_threshold) || length(adjusted_significance_threshold) != 1 || is.na(adjusted_significance_threshold) || adjusted_significance_threshold <= 0 || adjusted_significance_threshold >= 1) stop("adjusted_significance_threshold must be a single number between 0 and 1.")
  if (!is.numeric(adjusted_outline_linewidth) || length(adjusted_outline_linewidth) != 1 || is.na(adjusted_outline_linewidth) || adjusted_outline_linewidth <= 0) stop("adjusted_outline_linewidth must be a positive number.")
  if (!is.data.frame(data)) stop("data must be a data frame.")
  if (!is.character(group_var) || length(group_var) != 1 || !group_var %in% names(data)) stop("group_var must name one column in data.")
  if (!is.character(variables) || !length(variables) || !all(variables %in% names(data))) stop("variables must be a non-empty character vector of columns in data.")
  if (!is.character(Referent) || length(Referent) != 1) stop("Referent must be supplied as a single character level name.")
  if (!is.null(covariates) && !all(covariates %in% names(data))) stop("Covariate(s) not found: ", paste(setdiff(covariates, names(data)), collapse = ", "))
  if (!is.null(variable_metadata) && (!is.data.frame(variable_metadata) || !"Variable" %in% names(variable_metadata))) stop("variable_metadata must be NULL or a data frame containing Variable.")

  data <- ScidrPrepareCategorical(data, group_var, "group_var")
  variables <- unique(variables)
  TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous"))
  if (TreatOrdinalAs == "Continuous") data <- .ScoreOrdinals(data, variables)
  df_Data <- data
  df_Data$.PMM_Group <- if (is.factor(df_Data[[group_var]])) droplevels(df_Data[[group_var]]) else factor(df_Data[[group_var]])
  if (!length(stats::na.omit(df_Data$.PMM_Group))) return(ScidrFailRequestedInference("PlotPairwiseMiningMatrix",
    "Grouping variable has no observed non-missing levels.", group_var))
  if (!Referent %in% levels(df_Data$.PMM_Group)) stop("Referent level not found: ", Referent)
  group_levels <- setdiff(levels(df_Data$.PMM_Group), Referent)
  if (!length(group_levels)) stop("At least one non-referent group is required.")

  MakeContrast <- function(level, observed) {
    contrast <- stats::setNames(rep(0, length(observed)), observed)
    contrast[Referent] <- -1
    contrast[level] <- 1
    stats::setNames(list(contrast), level)
  }
  AddStars <- function(p) ScidrPValueStars(
    p, tiers = ScidrStarTiersThree, ns_label = "", na_label = "",
    IncludeTrendSymbol = IncludeTrendSymbol
  )
  AdjustP <- function(df_Results) {
    if (!nrow(df_Results)) {
      df_Results$AdjustedPValue <- numeric(0)
      return(df_Results)
    }
    if (adjust_method == "none" || adjust_scope == "none") {
      df_Results$AdjustedPValue <- df_Results$PValue
      return(df_Results)
    }
    df_Results$AdjustedPValue <- NA_real_
    split_key <- switch(adjust_scope, matrix = rep("Matrix", nrow(df_Results)), per_group = df_Results$Group, per_variable = df_Results$Variable)
    for (idx in split(seq_len(nrow(df_Results)), split_key)) df_Results$AdjustedPValue[idx] <- stats::p.adjust(df_Results$PValue[idx], method = adjust_method)
    df_Results
  }
  AddMetadata <- function(df_Results) {
    if (!nrow(df_Results)) return(df_Results)
    if (!is.null(variable_metadata)) df_Results <- dplyr::left_join(df_Results, variable_metadata, by = "Variable")
    if (!"TimeExtended" %in% names(df_Results)) df_Results$TimeExtended <- FALSE
    df_Results <- df_Results %>% dplyr::mutate(TimeExtended = dplyr::coalesce(.data$TimeExtended, FALSE), DisplayRowLabel = paste0(.data$RowLabel, if_else(.data$TimeExtended, "\u2020", "")))
    df_Results$DisplayRowLabel <- stringr::str_wrap(df_Results$DisplayRowLabel, width = row_label_width)
    df_Results
  }
  MakeMatrixPlot <- function(df_Results, limits, scale_name) {
    if (!nrow(df_Results)) return(ggplot2::ggplot() + ggplot2::theme_void())
    row_labels <- unique(df_Results$DisplayRowLabel)
    df_Results$DisplayRowLabel <- factor(df_Results$DisplayRowLabel, levels = rev(row_labels))
    df_Results$ColumnLabel <- factor(df_Results$Group, levels = group_levels)
    if (is.null(limits)) {
      max_value <- max(df_Results$EffectMagnitude, na.rm = TRUE)
      limits <- c(0, if (is.finite(max_value) && max_value > 0) max_value else 1)
    }
    if (length(limits) != 2 || limits[1] < 0 || limits[2] <= limits[1]) stop("Magnitude plotting limits must be two increasing non-negative values.")
    plot <- ggplot2::ggplot(df_Results, ggplot2::aes(x = .data$ColumnLabel, y = .data$DisplayRowLabel, fill = .data$EffectMagnitude,
      text = FormatPlotTooltip(Variable = .data$DisplayRowLabel,
        Group = .data$ColumnLabel,
        Magnitude = .data$EffectMagnitude,
        p = .data$PValue,
        `Adjusted p` = .data$AdjustedPValue))) +
      ggplot2::geom_tile(color = "white", linewidth = 0.25) +
      ggplot2::scale_fill_gradient(low = "#F1F5F9", high = "#2166AC", limits = limits, oob = scales::squish, name = scale_name) +
      ggplot2::labs(subtitle = switch(star_p,
        none = "Significance stars hidden",
        raw = "Significance: raw p-values (no multiple-comparison correction)",
        adjusted = if (.scidr_inference$PVar != "AdjustedPValue") ScidrAdjustedSignificanceSubtitle(if (adjust_scope == "none") "matrix" else adjust_scope) else
          if (adjust_scope == "none" || adjust_method == "none") "Significance: raw p-values (no multiple-comparison correction)" else
          if (adjust_method == "fdr") ScidrAdjustedSignificanceSubtitle(adjust_scope) else
          ScidrAdjustedSignificanceSubtitle(adjust_scope, method = adjust_method))) +
      ggplot2::theme_bw() +
      ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.title = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = x_axis_text_angle, hjust = if (x_axis_text_angle == 0) 0.5 else 1))
    .AddHeatmapSignificanceLayers(
      plot = plot,
      data = df_Results,
      x_col = "ColumnLabel",
      y_col = "DisplayRowLabel",
      label_col = "SignificanceLabel",
      outline_col = "IsAdjustedSignificant",
      adjusted_outline = adjusted_outline,
      adjusted_outline_color = adjusted_outline_color,
      adjusted_outline_linewidth = adjusted_outline_linewidth,
      star_color = "black",
      star_size = 3
    )
  }

  df_ContinuousResults <- tibble::tibble()
  df_CategoricalResults <- tibble::tibble()
  df_CategoryLevelResults <- tibble::tibble()
  models <- list()
  warnings <- character()

  for (v in variables) {
    label <- .SdrLabelOrName(df_Data, v)
    values <- df_Data[[v]]
    if (is.numeric(values)) {
      ref_values <- values[df_Data$.PMM_Group == Referent]
      ref_mean <- mean(ref_values, na.rm = TRUE)
      ref_sd <- stats::sd(ref_values, na.rm = TRUE)
      if (!is.finite(ref_sd) || ref_sd == 0) {
        warnings <- c(warnings, paste0(v, ": excluded because the referent SD is zero or missing."))
        next
      }
      scaled_name <- paste0(".PMM_", v)
      df_Model <- df_Data %>% dplyr::mutate("{scaled_name}" := (.data[[v]] - ref_mean) / ref_sd)
      formula <- ScidrRegressionFormula(c(".PMM_Group", covariates), outcome = scaled_name)
      fit <- tryCatch(ScidrObserveInference(stats::lm(formula, data = df_Model)), error = function(e) e)
      if (inherits(fit, "error")) {
        warnings <- c(warnings, paste0(v, ": ", conditionMessage(fit)))
        next
      }
      df_Fitted <- stats::model.frame(fit)
      model_group <- df_Fitted$.PMM_Group
      if (!Referent %in% model_group) {
        warnings <- c(warnings, paste0(v, ": no complete observations in the referent group."))
        next
      }
      models[[v]] <- fit
      # Reuse the fitted rows so emmeans need not reparse unusual column names.
      emm <- emmeans::emmeans(fit, specs = ".PMM_Group", data = df_Fitted)
      contrast_df <- as.data.frame(summary(ScidrObserveInference(emmeans::contrast(emm, method = unlist(lapply(setdiff(levels(model_group), Referent),
        MakeContrast, observed = levels(model_group)), recursive = FALSE), adjust = "none")), infer = c(TRUE, TRUE)))
      # Inside tibble(), Referent becomes a column with one row per contrast.
      n_referent <- sum(model_group == Referent)
      df_ContinuousResults <- dplyr::bind_rows(df_ContinuousResults, tibble::tibble(
        Variable = v, VariableLabel = label, Level = NA_character_, RowLabel = label, Type = "Continuous", Group = contrast_df$contrast, Referent = Referent,
        N = stats::nobs(fit),
        NGroup = vapply(contrast_df$contrast, function(g) sum(model_group == g), numeric(1), USE.NAMES = FALSE),
        NReferent = n_referent, Missing = sum(is.na(values)),
        SignedEstimatedMeanDifference = contrast_df$estimate, EstimatedMeanDifference = contrast_df$estimate, PercentagePointDifference = NA_real_, CramersV = NA_real_, EffectMagnitude = abs(contrast_df$estimate), PValue = contrast_df$p.value,
        Test = "Linear model + emmeans referent contrast", ModelFormula = paste(deparse(formula), collapse = " ")
      ))
    } else {
      factor_values <- if (is.logical(values)) factor(values, levels = c(FALSE, TRUE)) else droplevels(factor(values))
      levels_values <- levels(factor_values)
      if (length(levels_values) < 2 || length(levels_values) > max_levels) {
        warnings <- c(warnings, paste0(v, ": excluded because it has ", length(levels_values), " observed categorical levels."))
        next
      }
      if (!is.null(covariates)) warnings <- c(warnings, paste0(v, ": Cramer's V screening is unadjusted; covariates are not applicable to contingency-table magnitude."))
      for (g in group_levels) {
        include <- df_Data$.PMM_Group %in% c(Referent, g) & !is.na(factor_values)
        pair_groups <- droplevels(factor(df_Data$.PMM_Group[include], levels = c(Referent, g)))
        pair_values <- droplevels(factor(factor_values[include]))
        table_values <- table(pair_groups, pair_values)
        test <- ScidrCategoricalTest(table_values, CatMethod, continuity_correction)
        cramers_v <- .CramersV(table_values)
        if (!is.finite(cramers_v)) {
          warnings <- c(warnings, paste0(v, " / ", g, ": pairwise Cramer's V unavailable."))
          next
        }
        df_CategoricalResults <- dplyr::bind_rows(df_CategoricalResults, tibble::tibble(
          Variable = v, VariableLabel = label, Level = NA_character_, RowLabel = label, Type = "Categorical", Group = g, Referent = Referent, N = sum(table_values), NGroup = sum(pair_groups == g), NReferent = sum(pair_groups == Referent), Missing = sum(is.na(values)),
          SignedEstimatedMeanDifference = NA_real_, EstimatedMeanDifference = NA_real_, PercentagePointDifference = NA_real_, CramersV = cramers_v, EffectMagnitude = cramers_v, PValue = test$p,
          MinExpected = test$MinExpected, Test = test$label,
          Status = if (is.finite(test$p)) "ok" else "failed",
          Reason = if (is.finite(test$p)) NA_character_ else test$label, ModelFormula = "Unadjusted Referent-versus-group contingency table"
        ))
        for (level in levels_values) {
          prevalence <- tapply(pair_values == level, pair_groups, mean)
          df_CategoryLevelResults <- dplyr::bind_rows(df_CategoryLevelResults, tibble::tibble(
            Variable = v, VariableLabel = label, Level = level, RowLabel = paste0(label, ": ", level), Type = "Categorical level", Group = g, Referent = Referent, N = length(pair_values), NGroup = sum(pair_groups == g), NReferent = sum(pair_groups == Referent), Missing = sum(is.na(values)),
            PercentagePointDifference = 100 * (prevalence[[g]] - prevalence[[Referent]]), PValue = NA_real_, Test = "Observed pairwise prevalence difference", ModelFormula = "Unadjusted Referent-versus-group prevalence"
          ))
        }
      }
    }
  }

  results <- dplyr::bind_rows(df_ContinuousResults, df_CategoricalResults) %>% AdjustP() %>% AddMetadata()
  results <- ScidrPairwiseDisplay(results, adjust_scope, star_p, IncludeTrendSymbol)
  if (nrow(results)) results$IsAdjustedSignificant <- is.finite(results$AdjustedPValue) & results$AdjustedPValue <= adjusted_significance_threshold
  df_CategoryLevelResults <- df_CategoryLevelResults %>% AdjustP() %>% AddMetadata()
  df_CategoryLevelResults <- ScidrPairwiseDisplay(df_CategoryLevelResults, adjust_scope, star_p, IncludeTrendSymbol)
  if (!"Type" %in% names(results)) results$Type <- character(nrow(results))
  continuous_results <- dplyr::filter(results, .data$Type == "Continuous")
  categorical_results <- dplyr::filter(results, .data$Type == "Categorical")

  out <- list(
    Plots = list(Continuous = MakeMatrixPlot(continuous_results, continuous_fill_limits, "Absolute Referent-scaled difference"), Categorical = MakeMatrixPlot(categorical_results, categorical_fill_limits, "Pairwise Cramer's V")),
    Results = results, ContinuousAudit = continuous_results, CategoryLevelResults = df_CategoryLevelResults,
    Settings = list(CatMethod = CatMethod, continuity_correction = continuity_correction, fisher_seed = fisher_seed, group_var = group_var, variables = variables, Referent = Referent, covariates = covariates, adjust_scope = adjust_scope, p_adjust_method = adjust_method, star_p = star_p, adjusted_outline = adjusted_outline, adjusted_significance_threshold = adjusted_significance_threshold, adjusted_outline_color = adjusted_outline_color, adjusted_outline_linewidth = adjusted_outline_linewidth, continuous_fill_limits = continuous_fill_limits, categorical_fill_limits = categorical_fill_limits, colors = c(low = "#F1F5F9", high = "#2166AC"), row_label_width = row_label_width),
    Models = models, Warnings = unique(warnings)
  )
  class(out) <- c("SciDataReportRPairwiseMiningMatrix", class(out))
  out
}
