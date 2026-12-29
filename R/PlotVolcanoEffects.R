#' Plot volcano-style association effects
#'
#' Screen a set of predictor variables against one outcome and visualize the
#' association results as volcano plots. The function supports continuous
#' outcomes using standardized beta values, and two-group categorical outcomes
#' using either Cohen-style standardized effects or log2 fold change effects.
#' Optional covariates are included in the model for each predictor.
#'
#' Missingness is handled pairwise by model, so each predictor is analyzed using
#' all complete observations available for that predictor, the outcome, and any
#' covariates. Invalid predictor variables are removed with a warning.
#'
#' @param OutcomeType Deprecated. Use `outcome_type`.
#' @param ColorBy Deprecated. Use `color_by`.
#' @param TreatOrdinalAs Use ordered levels as groups for the outcome by default.
#'   Use `"Continuous"` to analyze their ranks (1, 2, 3, ...). Numeric predictors use ranks.
#' @param data A data frame.
#' @param predictor_vars Character vector of predictor variable names to screen.
#' @param outcome_var Character string naming the outcome variable.
#' @param covariates Optional character vector of covariate variable names.
#' @param outcome_type Outcome type. One of `"auto"`, `"continuous"`, or
#'   `"categorical"`. If `"auto"`, numeric outcomes are treated as continuous
#'   and nonnumeric two-level outcomes are treated as categorical.
#' @param EffectMetric Effect metric. One of `"auto"`, `"cohens_d"`, or
#'   `"log2fc"`. Used for two-group categorical outcomes. For continuous
#'   outcomes the default scales both variables. For two groups, `"cohens_d"`
#'   scales the biomarker by the overall SD of the complete model observations.
#'   With no covariates, the effect is the second group mean minus the first,
#'   divided by that SD. Factors follow their observed levels in factor order.
#'   Other values follow their natural sort order. Check `Group2Level` and `Group1Level`
#'   in `ResultsTable` to see which group is subtracted from which.
#' @param Standardization Scale both, predictor only, or neither for continuous outcomes.
#' @param standardization_sample Complete model rows (existing) or each observed column.
#' @param adjust_method Multiple-comparison correction method passed to
#'   `stats::p.adjust()` for `AdjustedPValue`. `FDR` and `PValueFDR` always use BH.
#' @param Alpha Significance threshold for raw and adjusted p-values. Default is
#'   `0.05`.
#' @param Format Color format. One of `"tiered"`, `"classic"`, `"fdr_only"`,
#'   `"directional"`, `"effect_gradient"`, `"minimal"`, or `"neon"`.
#' @param LabelMode Labeling mode. One of `"none"`, `"top_n"`,
#'   `"raw"`, `"significant"`, `"fdr"`, or `"extreme"`. `"raw"` labels
#'   variables with `PValue < Alpha`; `"significant"` is retained as an alias
#'   for `"raw"`. `"fdr"` labels variables with `FDR < Alpha`. The default is
#'   `"none"`.
#' @param top_n Number of variables to label when `LabelMode` is `"top_n"` or
#'   `"extreme"`. Default is `10`.
#' @param Relabel Logical. If `TRUE`, variable labels are used when available.
#'   Labels are pulled first from `Codebook` if supplied, then from variable
#'   label attributes. Default is `TRUE`.
#' @param codebook Optional codebook data frame with columns `Variable` and
#'   `Label`.
#' @param InteractiveLabels Logical. If `TRUE`, a `text` aesthetic is added for
#'   compatibility with `plotly::ggplotly(tooltip = "text")`. Default is `TRUE`.
#' @param color_by Optional category mapping used to color points in both
#'   `RawPPlot` and `FDRPlot`. Supply either a data frame with `Variable` and
#'   `Category` columns or a named atomic vector whose names are predictor
#'   variable names and whose values are categories. Tested predictors without
#'   a mapping are shown as `"Unmapped"` in grey. When `NULL` (the default),
#'   the existing significance-based `Format` colors are used unchanged.
#' @param TooltipData Optional one-row-per-variable data frame joined into the
#'   result table before plots are built.
#' @param TooltipFields Columns from `TooltipData` appended to interactive
#'   point tooltips. Defaults to every supplied annotation column.
#' @param PVar Select `"PValue"` for raw p-values, `"PValueFDR"` for BH or
#'   `"AdjustedPValue"` for the method specified by `adjust_method`. With
#'   `adjust_method = "none"`, `AdjustedPValue` equals `PValue`. The BH column is
#'   still calculated.
#'
#' @return `$RawPPlot` uses raw p-values on the vertical axis. `$FDRPlot` uses BH
#' values. `$ResultsTable` contains the plotted effects, `RawSignificant`,
#' `FDRSignificant` and the selected `Significant` flag. Use `$Results` for
#' standardized result columns and `$Metadata` to review the model and effect
#' scaling.
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' # Attach labels and factor levels for readable point labels
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' predictors <- c(
#'   "ACE_CD143_Angiotensin_Converti", "ACTH_Adrenocorticotropic_Hormon",
#'   "Adiponectin", "Alpha_1_Antichymotrypsin", "Alpha_1_Antitrypsin",
#'   "Alpha_2_Macroglobulin", "Apolipoprotein_A1", "Apolipoprotein_B",
#'   "B_Lymphocyte_Chemoattractant_BL", "C_Reactive_Protein", "Cortisol",
#'   "Eotaxin_3", "Ferritin", "Fibrinogen", "GRO_alpha", "IGF_BP_2", "MIF",
#'   "MMP10", "MMP7", "NT_proBNP", "PAI_1", "Resistin", "TRAIL_R3", "VEGF",
#'   "Ab_42", "p_tau", "tau"
#' )
#'
#' # Continuous outcome, adjusted for age
#' cont <- PlotVolcanoEffects(
#'   data = df_All,
#'   predictor_vars = predictors,
#'   outcome_var = "AXL",
#'   covariates = "age",
#'   outcome_type = "continuous",
#'   LabelMode = "top_n",
#'   top_n = 3
#' )
#' # Raw and FDR-adjusted continuous-outcome volcano plots
#' cont$RawPPlot
#' cont$FDRPlot
#'
#' # Categorical outcome (Diagnosis), Cohen's d effect metric
#' cat_res <- PlotVolcanoEffects(
#'   data = df_All,
#'   predictor_vars = predictors,
#'   outcome_var = "Diagnosis",
#'   outcome_type = "categorical",
#'   EffectMetric = "cohens_d",
#'   LabelMode = "top_n",
#'   top_n = 3
#' )
#' # Raw and FDR-adjusted categorical-outcome volcano plots
#' cat_res$RawPPlot
#' cat_res$FDRPlot
#'
#' # Color analytes by categories supplied in a data frame
#' category_df <- data.frame(
#'   Variable = predictors,
#'   Category = rep(c("Inflammatory", "Metabolic"), length.out = length(predictors))
#' )
#' PlotVolcanoEffects(
#'   df_All, predictors, "AXL",
#'   color_by = category_df,
#'   LabelMode = "raw"
#' )$RawPPlot
#'
#' # A named vector is also accepted; use FDR-adjusted labels
#' category_vector <- stats::setNames(category_df$Category, category_df$Variable)
#' PlotVolcanoEffects(
#'   df_All, predictors, "AXL",
#'   color_by = category_vector,
#'   LabelMode = "fdr"
#' )$FDRPlot
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param xVars \strong{Deprecated} (since 19.15.0). Use \code{predictor_vars} instead.
#' @param yVar \strong{Deprecated} (since 19.15.0). Use \code{outcome_var} instead.
#' @param Covariates \strong{Deprecated} (since 19.15.0). Use \code{covariates} instead.
#' @param Codebook \strong{Deprecated} (since 19.15.0). Use \code{codebook} instead.
#' @param label_top_n Optional non-negative integer. Label every FDR-significant
#'   feature, then add features in ascending nominal p-value order until at least
#'   this many are labeled. FDR-significant labels are never capped by this value,
#'   including when it is zero. Uses codebook labels and requires `ggrepel`.
#'   NULL preserves the existing `LabelMode`/`top_n` behavior.
#' @param max_labels Optional non-negative integer cap. Overrides `label_top_n`
#'   and legacy label modes: select FDR-significant features first by nominal
#'   p-value, then fill with nominally significant features (p < `Alpha`). Never
#'   exceeds the cap; zero disables point labels. NULL preserves existing behavior.
#' @param label_strip Optional regex removed from displayed point labels only.
#'   All matches are removed; ResultsTable (including PlotLabel), codebook labels,
#'   tooltips, and statistics are unchanged by this argument.
#' @param outline_fdr Add black rings around points with FDR below `Alpha`.
#' @param color_values Optional named vector of colors for annotation categories
#'   or significance groups. Names define the legend order; absent categories
#'   remain in the legend to support common legends across panels.
#' @param xlim,ylim Optional finite increasing numeric pairs, applied as coordinate
#'   zooms to both plots. `ylim` uses the displayed negative log10 scale. When
#'   report controls are requested, zero p-values are displayed at
#'   `-log10(.Machine$double.xmin)` without changing the stored statistics.
#' @section Interactive visualization:
#' For a single returned ggplot named `p`, use `SciDataReportR::MakeInteractive(p)`
#' to inspect effect size, significance and sample size.
#' Plotly supports zooming and inspection of individual marks.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @details Continuous models use the original standardized fit. A positive linear conversion of the estimate, SE and interval preserves the p-value. Metadata contains the fitting audit and EffectScaling records the displayed units, with zero center and unit SD for unscaled columns.
#' @examples
#' screen <- PlotVolcanoEffects(mtcars, c("wt", "hp"), "mpg", Standardization = "predictor")
#' PlotForestFromTable(screen, top_n = 1)
#' @seealso For a continuous outcome, [PlotForestFromTable()] displays
#'   confidence intervals from the fitted models. [PlotBetaProfile()] fits
#'   separate standardized models and groups predictors by category.
#'   See also [DifferentialAbundance_Analyze()].
#' @param AdjustMethod Deprecated. Use `adjust_method`.
#' @param TopN Deprecated. Use `top_n`.
PlotVolcanoEffects <- function(data,
    predictor_vars,
    outcome_var,
    covariates = NULL,
    outcome_type = c("auto", "continuous", "categorical"),
    EffectMetric = c("auto", "cohens_d", "log2fc"),
    adjust_method = "fdr",
    Alpha = 0.05,
    Format = c("tiered", "classic", "fdr_only", "directional", "effect_gradient", "minimal", "neon"),
    LabelMode = c("none", "top_n", "raw", "significant", "fdr", "extreme"),
    top_n = 10,
    Relabel = TRUE,
    codebook = NULL,
    InteractiveLabels = TRUE,
    color_by = NULL,
    TooltipData = NULL,
    TooltipFields = NULL,
    Data = lifecycle::deprecated(),
    xVars = lifecycle::deprecated(),
    yVar = lifecycle::deprecated(),
    Covariates = lifecycle::deprecated(),
    Codebook = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue", label_top_n = NULL, outline_fdr = FALSE,
    color_values = NULL, xlim = NULL, ylim = NULL, max_labels = NULL, label_strip = NULL,
    Standardization = c("both", "predictor", "none"),
    standardization_sample = c("model_complete", "feature_observed", "existing"),
    AdjustMethod = lifecycle::deprecated(),
    TopN = lifecycle::deprecated(),
    TreatOrdinalAs = "Categorical",
    OutcomeType = lifecycle::deprecated(),
    ColorBy = lifecycle::deprecated()) {
  if (lifecycle::is_present(OutcomeType)) {
    if (!missing(outcome_type)) stop("Supply only one of OutcomeType and outcome_type.")
    lifecycle::deprecate_warn("23.0.0", "PlotVolcanoEffects(OutcomeType)", "PlotVolcanoEffects(outcome_type)")
    outcome_type <- OutcomeType
  }
  OutcomeType <- outcome_type
  if (lifecycle::is_present(ColorBy)) {
    if (!missing(color_by)) stop("Supply only one of ColorBy and color_by.")
    lifecycle::deprecate_warn("23.0.0", "PlotVolcanoEffects(ColorBy)", "PlotVolcanoEffects(color_by)")
    color_by <- ColorBy
  }
  ColorBy <- color_by
  if (!missing(AdjustMethod)) {
    if (!missing(adjust_method)) stop("Supply only one of adjust_method and AdjustMethod.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "PlotVolcanoEffects(AdjustMethod)", "PlotVolcanoEffects(adjust_method)")
    adjust_method <- AdjustMethod
  }
  if (!missing(TopN)) {
    if (!missing(top_n)) stop("Supply only one of top_n and TopN.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "PlotVolcanoEffects(TopN)", "PlotVolcanoEffects(top_n)")
    top_n <- TopN
  }

  Standardization <- match.arg(Standardization)
  standardization_sample <- match.arg(standardization_sample)
  ValidateVolcanoControls(label_top_n, outline_fdr, color_values, xlim, ylim, max_labels, label_strip)
  .scidr_inference <- ScidrStartInference("PlotVolcanoEffects", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      output <- ScidrFinishInference(returnValue(), .scidr_inference, environment())
      if ("EffectScale" %in% names(output$ResultsTable)) {
        vars_scale <- c("Variable", "Outcome", "EffectScale", "Standardization", "ScalingSample",
                        "PredictorCenter", "PredictorSD", "OutcomeCenter", "OutcomeSD")
        output$Metadata$EffectScaling <- output$ResultsTable[, intersect(vars_scale, names(output$ResultsTable)), drop = FALSE]
      }
      return(output)
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotVolcanoEffects(Data)", "PlotVolcanoEffects(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(xVars)) {
    lifecycle::deprecate_warn("19.15.0", "PlotVolcanoEffects(xVars)", "PlotVolcanoEffects(predictor_vars)")
    predictor_vars <- xVars
  }
  if (!missing(predictor_vars)) xVars <- predictor_vars
  if (lifecycle::is_present(yVar)) {
    lifecycle::deprecate_warn("19.15.0", "PlotVolcanoEffects(yVar)", "PlotVolcanoEffects(outcome_var)")
    outcome_var <- yVar
  }
  if (!missing(outcome_var)) yVar <- outcome_var
  if (lifecycle::is_present(Covariates)) {
    lifecycle::deprecate_warn("19.15.0", "PlotVolcanoEffects(Covariates)", "PlotVolcanoEffects(covariates)")
    covariates <- Covariates
  }
  Covariates <- covariates
  if (lifecycle::is_present(Codebook)) {
    lifecycle::deprecate_warn("19.15.0", "PlotVolcanoEffects(Codebook)", "PlotVolcanoEffects(codebook)")
    codebook <- Codebook
  }
  Codebook <- codebook


  OutcomeType <- match.arg(outcome_type)
  EffectMetric <- match.arg(EffectMetric)
  Format <- match.arg(Format)
  LabelMode <- match.arg(LabelMode)

  Alpha <- Pthresh
  adjust_method <- match.arg(adjust_method, stats::p.adjust.methods)
  selected_label <- switch(PVar,
    PValue = "Raw p significant",
    PValueFDR = "FDR significant",
    AdjustedPValue = if (adjust_method == "none") "Raw p significant" else if (adjust_method %in% c("BH", "fdr")) "FDR significant" else "Adjusted significant"
  )

  # Validate inputs

  if (!is.data.frame(Data)) {
    stop("Data must be a data frame.")
  }

  if (!is.character(xVars) || length(xVars) == 0) {
    stop("xVars must be a non-empty character vector of predictor variable names.")
  }

  if (!is.character(yVar) || length(yVar) != 1) {
    stop("yVar must be a single character string naming the outcome variable.")
  }

  if (!yVar %in% names(Data)) {
    stop(
      "yVar was not found in Data. Expected: ",
      yVar,
      ". Available columns include: ",
      paste(utils::head(names(Data), 20), collapse = ", ")
    )
  }

  if (!is.null(Covariates)) {
    missing_covars <- setdiff(Covariates, names(Data))

    if (length(missing_covars) > 0) {
      stop(
        "The following Covariates were not found in Data: ",
        paste(missing_covars, collapse = ", ")
      )
    }
  }

  missing_xvars <- setdiff(xVars, names(Data))

  if (length(missing_xvars) > 0) {
    warning(
      "The following xVars were not found in Data and were removed: ",
      paste(missing_xvars, collapse = ", "),
      call. = FALSE
    )
  }

  xVars <- intersect(xVars, names(Data))

  if (length(xVars) == 0) {
    stop("No valid xVars remain after checking against Data.")
  }

  if (!is.null(Codebook)) {
    if (!is.data.frame(Codebook)) {
      stop("Codebook must be a data frame when supplied.")
    }

    required_codebook_cols <- c("Variable", "Label")
    missing_codebook_cols <- setdiff(required_codebook_cols, names(Codebook))

    if (length(missing_codebook_cols) > 0) {
      stop(
        "Codebook must contain columns Variable and Label. Missing: ",
        paste(missing_codebook_cols, collapse = ", ")
      )
    }
  }

  color_lookup <- NULL

  if (!is.null(ColorBy)) {
    if (is.data.frame(ColorBy)) {
      required_color_cols <- c("Variable", "Category")
      missing_color_cols <- setdiff(required_color_cols, names(ColorBy))

      if (length(missing_color_cols) > 0) {
        stop(
          "ColorBy data frames must contain columns Variable and Category. Missing: ",
          paste(missing_color_cols, collapse = ", ")
        )
      }

      df_color_mapping <- ColorBy %>%
        dplyr::transmute(
          Variable = as.character(.data$Variable),
          Category = as.character(.data$Category)
        )
    } else if (is.atomic(ColorBy) && !is.null(names(ColorBy))) {
      df_color_mapping <- tibble::tibble(
        Variable = names(ColorBy),
        Category = as.character(ColorBy)
      )
    } else {
      stop(
        "ColorBy must be a data frame with Variable and Category columns or ",
        "a named atomic vector."
      )
    }

    if (nrow(df_color_mapping) == 0) {
      stop("ColorBy must contain at least one variable-to-category mapping.")
    }

    invalid_color_vars <- is.na(df_color_mapping$Variable) |
      trimws(df_color_mapping$Variable) == ""

    if (any(invalid_color_vars)) {
      stop("ColorBy variable names must be non-missing and non-empty.")
    }

    conflicting_color_vars <- df_color_mapping %>%
      dplyr::mutate(
        Category = dplyr::if_else(
          is.na(.data$Category) | trimws(.data$Category) == "",
          "Unmapped",
          .data$Category
        )
      ) %>%
      dplyr::group_by(.data$Variable) %>%
      dplyr::summarise(NCategories = dplyr::n_distinct(.data$Category), .groups = "drop") %>%
      dplyr::filter(.data$NCategories > 1) %>%
      dplyr::pull(.data$Variable)

    if (length(conflicting_color_vars) > 0) {
      stop(
        "ColorBy contains conflicting category mappings for: ",
        paste(conflicting_color_vars, collapse = ", ")
      )
    }

    df_color_mapping <- df_color_mapping %>%
      dplyr::mutate(
        Category = dplyr::if_else(
          is.na(.data$Category) | trimws(.data$Category) == "",
          "Unmapped",
          .data$Category
        )
      ) %>%
      dplyr::distinct(.data$Variable, .keep_all = TRUE)

    color_lookup <- stats::setNames(
      df_color_mapping$Category,
      df_color_mapping$Variable
    )
  }

  # Prepare outcome

  TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous"))
  if (TreatOrdinalAs == "Continuous" || OutcomeType == "continuous") Data <- .ScoreOrdinals(Data, yVar)
  Data <- .ScoreOrdinals(Data, xVars)
  outcome_vector <- Data[[yVar]]

  if (OutcomeType == "auto") {
    if (is.numeric(outcome_vector)) {
      OutcomeType <- "continuous"
    } else {
      OutcomeType <- "categorical"
    }
  }

  if (OutcomeType == "continuous" && !is.numeric(outcome_vector)) {
    stop("OutcomeType is continuous, but yVar is not numeric.")
  }

  if (OutcomeType == "categorical") {
    outcome_levels <- ScidrDiagnosticObservedLevels(outcome_vector)

    if (length(outcome_levels) != 2) {
      stop(
        "Categorical outcomes must have exactly two non-missing levels. ",
        "Received ",
        length(outcome_levels),
        " levels: ",
        paste(outcome_levels, collapse = ", ")
      )
    }

  } else {
    outcome_levels <- NULL
  }

  if (OutcomeType == "continuous") {
    EffectMetric <- "standardized_beta"
  } else if (EffectMetric == "auto") {
    EffectMetric <- "cohens_d"
  }

  # Prepare labels

  label_lookup <- stats::setNames(xVars, xVars)

  if (Relabel) {
    if (!is.null(Codebook)) {
      codebook_labels <- Codebook %>%
        dplyr::filter(.data$Variable %in% xVars) %>%
        dplyr::mutate(
          Label = dplyr::if_else(
            is.na(.data$Label) | .data$Label == "",
            .data$Variable,
            as.character(.data$Label)
          )
        ) %>%
        dplyr::select("Variable", "Label")

      label_lookup[codebook_labels$Variable] <- codebook_labels$Label
    }

    for (this_var in xVars) {
      if (label_lookup[[this_var]] == this_var) {
        attr_label <- attr(Data[[this_var]], "label", exact = TRUE)

        if (!is.null(attr_label) && !is.na(attr_label) && attr_label != "") {
          label_lookup[[this_var]] <- as.character(attr_label)
        }
      }
    }
  }

  # Remove invalid predictors

  numeric_xvars <- xVars[vapply(Data[xVars], is.numeric, logical(1))]
  invalid_xvars <- setdiff(xVars, numeric_xvars)

  if (length(invalid_xvars) > 0) {
    warning(
      "The following xVars were removed because they are not numeric: ",
      paste(invalid_xvars, collapse = ", "),
      call. = FALSE
    )
  }

  xVars <- numeric_xvars

  if (length(xVars) == 0) {
    stop("No numeric xVars remain after removing invalid predictors.")
  }

  if (OutcomeType != "continuous" && Standardization != "both") stop("Scaling requires a continuous outcome.")
  outcome_label <- FeatureDisplayLabel(yVar, Data, codebook)
  axis_label <- RegressionScaleLabel(yVar, Data, codebook, Standardization)
  # Fit one model per predictor

  results <- purrr::map_dfr(xVars, function(this_var) {

    model_vars <- c(this_var, yVar, Covariates)

    model_data <- Data %>%
      dplyr::select(dplyr::all_of(model_vars)) %>%
      dplyr::filter(stats::complete.cases(.))

    final_n <- nrow(model_data)

    if (final_n < 3) {
      return(
        tibble::tibble(
          Variable = this_var,
          Label = unname(label_lookup[[this_var]]),
          Outcome = yVar,
          OutcomeType = OutcomeType,
          Effect = NA_real_,
          EffectType = ifelse(
            OutcomeType == "continuous",
            "Standardized beta",
            ifelse(EffectMetric == "log2fc", "Log2 fold change", "Cohen-style d")
          ),
          PValue = NA_real_,
          N = final_n,
          Note = "Too few complete observations"
        )
      )
    }

    if (OutcomeType == "continuous") {
      continuous_result <- CalculateContinuousScreeningEffects(
        data = Data,
        predictor_vars = this_var,
        outcome_var = yVar,
        covariates = Covariates,
        label_lookup = label_lookup
      )

      # A linear change of units leaves inference and partial correlations intact.
      df_scale <- if (standardization_sample == "feature_observed") Data else model_data
      sx <- if (Standardization == "none") 1 else stats::sd(df_scale[[this_var]], na.rm = TRUE)
      sy <- if (Standardization == "both") stats::sd(df_scale[[yVar]], na.rm = TRUE) else 1
      multiplier <- if (Standardization == "both" && standardization_sample != "feature_observed") 1 else sx / stats::sd(model_data[[this_var]]) * stats::sd(model_data[[yVar]]) / sy
      return(continuous_result %>%
        dplyr::transmute(
          Variable = .data$Variable,
          Label = .data$Label,
          Outcome = yVar,
          OutcomeType = OutcomeType,
          Effect = .data$Beta * multiplier,
          StdError = .data$SE * multiplier,
          ConfLow = .data$CILow * multiplier, ConfHigh = .data$CIHigh * multiplier,
          PredictorSD = sx, OutcomeSD = sy,
          PredictorCenter = if (Standardization == "none") 0 else mean(df_scale[[this_var]], na.rm = TRUE),
          OutcomeCenter = if (Standardization == "both") mean(df_scale[[yVar]], na.rm = TRUE) else 0,
          EffectType = "Standardized beta",
          PValue = .data$PValue,
          N = .data$N,
          R = .data$R,
          AdjustedR = .data$AdjustedR,
          Note = .data$Note
        ))
    }

    model_data <- model_data %>%
      dplyr::mutate(
        .volcano_group = factor(as.character(.data[[yVar]]), levels = outcome_levels)
      )

    group_counts <- table(model_data$.volcano_group)

    if (length(group_counts) != 2 || any(group_counts < 2)) {
      return(
        tibble::tibble(
          Variable = this_var,
          Label = unname(label_lookup[[this_var]]),
          Outcome = yVar,
          OutcomeType = OutcomeType,
          Effect = NA_real_,
          EffectType = ifelse(
            EffectMetric == "log2fc",
            ifelse(!is.null(Covariates), "Adjusted log2 fold change", "Log2 fold change"),
            ifelse(!is.null(Covariates), "Adjusted Cohen-style d", "Cohen-style d")
          ),
          PValue = NA_real_,
          N = final_n,
          Note = "Too few observations in one or both outcome groups"
        )
      )
    }

    if (EffectMetric == "log2fc") {
      if (any(model_data[[this_var]] <= 0, na.rm = TRUE)) {
        return(
          tibble::tibble(
            Variable = this_var,
            Label = unname(label_lookup[[this_var]]),
            Outcome = yVar,
            OutcomeType = OutcomeType,
            Effect = NA_real_,
            EffectType = ifelse(!is.null(Covariates), "Adjusted log2 fold change", "Log2 fold change"),
            PValue = NA_real_,
            N = final_n,
            Note = "Log2 fold change requires strictly positive predictor values"
          )
        )
      }

      model_data <- model_data %>%
        dplyr::mutate(.volcano_x_effect = log2(.data[[this_var]]))
    } else {
      model_data <- model_data %>%
        dplyr::mutate(.volcano_x_effect = as.numeric(ScidrObserveInference(scale(.data[[this_var]]))))
    }

    if (
      all(is.na(model_data$.volcano_x_effect)) ||
      stats::sd(model_data$.volcano_x_effect, na.rm = TRUE) == 0
    ) {
      return(
        tibble::tibble(
          Variable = this_var,
          Label = unname(label_lookup[[this_var]]),
          Outcome = yVar,
          OutcomeType = OutcomeType,
          Effect = NA_real_,
          EffectType = ifelse(
            EffectMetric == "log2fc",
            ifelse(!is.null(Covariates), "Adjusted log2 fold change", "Log2 fold change"),
            ifelse(!is.null(Covariates), "Adjusted Cohen-style d", "Cohen-style d")
          ),
          PValue = NA_real_,
          N = final_n,
          Note = "Zero variance in predictor"
        )
      )
    }

    model_formula <- ScidrRegressionFormula(
      c(".volcano_group", Covariates), outcome = ".volcano_x_effect")

    model_fit <- tryCatch(
      ScidrObserveInference(stats::lm(model_formula, data = model_data,
        contrasts = list(.volcano_group = "contr.treatment"))),
      error = function(e) NULL
    )

    if (is.null(model_fit)) {
      return(
        tibble::tibble(
          Variable = this_var,
          Label = unname(label_lookup[[this_var]]),
          Outcome = yVar,
          OutcomeType = OutcomeType,
          Effect = NA_real_,
          EffectType = ifelse(
            EffectMetric == "log2fc",
            ifelse(!is.null(Covariates), "Adjusted log2 fold change", "Log2 fold change"),
            ifelse(!is.null(Covariates), "Adjusted Cohen-style d", "Cohen-style d")
          ),
          PValue = NA_real_,
          N = final_n,
          Note = "Model failed"
        )
      )
    }

    coefficient_table <- summary(model_fit)$coefficients
    # A duplicate covariate can be dropped by lm while the group coefficient
    # remains in the output. The group must add one independent column.
    design <- stats::model.matrix(model_fit)
    group_index <- which(attr(design, "assign") == 1L)
    group_coef <- colnames(design)[group_index]
    if (length(group_index) != 1L || !group_coef %in% rownames(coefficient_table) ||
        model_fit$df.residual < 1L ||
        qr(design[, -group_index, drop = FALSE])$rank == model_fit$rank) {
      return(
        tibble::tibble(
          Variable = this_var,
          Label = unname(label_lookup[[this_var]]),
          Outcome = yVar,
          OutcomeType = OutcomeType,
          Effect = NA_real_,
          EffectType = ifelse(
            EffectMetric == "log2fc",
            ifelse(!is.null(Covariates), "Adjusted log2 fold change", "Log2 fold change"),
            ifelse(!is.null(Covariates), "Adjusted Cohen-style d", "Cohen-style d")
          ),
          PValue = NA_real_,
          N = final_n,
          Note = "Group coefficient not estimable"
        )
      )
    }

    effect <- unname(coefficient_table[group_coef, "Estimate"])
    p_value <- unname(coefficient_table[group_coef, "Pr(>|t|)"])

    # Group means of the raw predictor within each outcome level. outcome_levels
    # follows the requested comparison order, so Group1 is the first level and Group2 the second.
    group_means <- tapply(
      model_data[[this_var]],
      model_data$.volcano_group,
      mean,
      na.rm = TRUE
    )

    tibble::tibble(
      Variable = this_var,
      Label = unname(label_lookup[[this_var]]),
      Outcome = yVar,
      OutcomeType = OutcomeType,
      Effect = effect,
      EffectType = ifelse(
        EffectMetric == "log2fc",
        ifelse(!is.null(Covariates), "Adjusted log2 fold change", "Log2 fold change"),
        ifelse(!is.null(Covariates), "Adjusted Cohen-style d", "Cohen-style d")
      ),
      PValue = p_value,
      N = final_n,
      Group1Level = outcome_levels[1],
      Group2Level = outcome_levels[2],
      Group1Mean = unname(group_means[[outcome_levels[1]]]),
      Group2Mean = unname(group_means[[outcome_levels[2]]]),
      Note = NA_character_
    )
  })

  # Build outputs

  # Guarantee the metric columns exist even when every model of a given type
  # failed (purrr::map_dfr only creates a column when at least one row supplies
  # it). Continuous runs carry R/AdjustedR; categorical runs carry group means.
  ensure_col <- function(df, col, default) {
    if (!col %in% names(df)) df[[col]] <- default
    df
  }
  results <- results %>%
    ensure_col("R", NA_real_) %>%
    ensure_col("AdjustedR", NA_real_) %>%
    ensure_col("Group1Level", if (length(outcome_levels)) outcome_levels[1] else NA_character_) %>%
    ensure_col("Group2Level", if (length(outcome_levels)) outcome_levels[2] else NA_character_) %>%
    ensure_col("Group1Mean", NA_real_) %>%
    ensure_col("Group2Mean", NA_real_)

  if (OutcomeType == "continuous") {
    results <- results %>% ensure_col("ConfLow", NA_real_) %>% ensure_col("ConfHigh", NA_real_) %>% ensure_col("StdError", NA_real_)
    results$EffectScale <- axis_label
    results$Standardization <- Standardization
    results$ScalingSample <- standardization_sample
    if (Standardization != "both") results$EffectType <- axis_label
  }
  # Extra tooltip lines depend on the outcome type, which is constant for the
  # whole call: correlations for continuous outcomes, group means for
  # categorical ones.
  if (OutcomeType == "continuous") {
    tooltip_extra <- paste0(
      "<br>r: ", ifelse(is.na(results$R), "NA", signif(results$R, 3)),
      ifelse(
        is.na(results$AdjustedR),
        "",
        paste0("<br>Adjusted r: ", signif(results$AdjustedR, 3))
      )
    )
  } else {
    tooltip_extra <- paste0(
      "<br>", results$Group1Level, " mean: ", signif(results$Group1Mean, 3),
      "<br>", results$Group2Level, " mean: ", signif(results$Group2Mean, 3)
    )
  }

  if (!is.null(color_lookup)) {
    mapped_categories <- unname(color_lookup[results$Variable])
    mapped_categories[is.na(mapped_categories) | mapped_categories == ""] <- "Unmapped"
    results$ColorCategory <- mapped_categories
  }

  if (!is.null(TooltipData)) {
    if (!is.data.frame(TooltipData) || !"Variable" %in% names(TooltipData)) {
      stop("`TooltipData` must be a data frame containing `Variable`.", call. = FALSE)
    }
    if (anyDuplicated(TooltipData$Variable)) {
      stop("`TooltipData$Variable` must be unique so each point has one tooltip record.", call. = FALSE)
    }
    tooltip_fields <- if (is.null(TooltipFields)) setdiff(names(TooltipData), "Variable") else TooltipFields
    if (length(setdiff(tooltip_fields, names(TooltipData))) > 0) stop("Requested `TooltipFields` are absent from `TooltipData`.", call. = FALSE)
    results <- dplyr::left_join(results, TooltipData[, c("Variable", tooltip_fields), drop = FALSE], by = "Variable")
    tooltip_suffix <- vapply(seq_len(nrow(results)), function(i) {
      fields <- tooltip_fields[!is.na(results[i, tooltip_fields, drop = TRUE]) & results[i, tooltip_fields, drop = TRUE] != ""]
      paste0(vapply(fields, function(field) paste0("<br>", field, ": ", results[[field]][[i]]), character(1)), collapse = "")
    }, character(1))
  } else {
    tooltip_suffix <- rep("", nrow(results))
  }

  results <- results %>%
    dplyr::mutate(
      FDR = ComparisonAdjust(.data$PValue, "BH"),
      PValueFDR = .data$FDR,
      AdjustedPValue = ComparisonAdjust(.data$PValue, adjust_method),
      AdjustmentMethod = adjust_method,
      NegLog10P = -log10(.data$PValue),
      NegLog10FDR = -log10(.data$FDR),
      RawSignificant = is.finite(.data$PValue) & .data$PValue < Alpha,
      Significant = is.finite(.data[[PVar]]) & .data[[PVar]] < Pthresh,
      FDRSignificant = !is.na(.data$FDR) & .data$FDR < Alpha,
      Direction = dplyr::case_when(
        is.na(.data$Effect) ~ "Missing",
        .data$Effect > 0 ~ "Positive",
        .data$Effect < 0 ~ "Negative",
        TRUE ~ "Zero"
      ),
      SignificanceTier = ifelse(.data$Significant, selected_label, "Not significant"),
      Tooltip = paste0(
        "<b>", ScidrHoverEscape(.data$Label), "</b>",
        ScidrHoverField("Outcome", outcome_label),
        "<br>Effect type: ", .data$EffectType,
        "<br>Effect: ", round(.data$Effect, 3),
        tooltip_extra,
        ScidrHoverField("p", .data$PValue, TRUE),
        ScidrHoverField("FDR (BH)", .data$FDR, TRUE),
        if (!adjust_method %in% c("BH", "fdr", "none")) {
          ScidrHoverField(paste0("Adjusted p (", adjust_method, ")"), .data$AdjustedPValue, TRUE)
        } else "",
        "<br>N: ", .data$N,
        tooltip_suffix
      )
    )

  label_vars <- character(0)

  if (LabelMode == "top_n") {
    label_vars <- results %>%
      dplyr::filter(!is.na(.data$PValue)) %>%
      dplyr::arrange(.data$PValue) %>%
      dplyr::slice_head(n = top_n) %>%
      dplyr::pull(.data$Variable)
  }

  if (LabelMode %in% c("raw", "significant")) {
    label_vars <- results %>%
      dplyr::filter(.data$RawSignificant) %>%
      dplyr::pull(.data$Variable)
  }

  if (LabelMode == "fdr") {
    label_vars <- results %>%
      dplyr::filter(.data$FDRSignificant) %>%
      dplyr::pull(.data$Variable)
  }

  if (LabelMode == "extreme") {
    top_p <- results %>%
      dplyr::filter(!is.na(.data$PValue)) %>%
      dplyr::arrange(.data$PValue) %>%
      dplyr::slice_head(n = ceiling(top_n / 2)) %>%
      dplyr::pull(.data$Variable)

    top_effect <- results %>%
      dplyr::filter(!is.na(.data$Effect)) %>%
      dplyr::arrange(dplyr::desc(abs(.data$Effect))) %>%
      dplyr::slice_head(n = floor(top_n / 2)) %>%
      dplyr::pull(.data$Variable)

    label_vars <- unique(c(top_p, top_effect))
  }

  results <- results %>%
    dplyr::mutate(
      PlotLabel = dplyr::if_else(
        .data$Variable %in% label_vars,
        .data$Label,
        NA_character_
      )
    )

  x_axis_label <- unique(results$EffectType)
  x_axis_label <- x_axis_label[!is.na(x_axis_label)]

  if (length(x_axis_label) != 1) {
    x_axis_label <- "Effect"
  }

  make_plot <- function(plot_data, y_col, y_label, plot_title) {

    if (y_col == "NegLog10FDR") {
      plot_data$Significant <- plot_data$FDRSignificant
      plot_data$SignificanceTier <- ifelse(plot_data$Significant, "FDR significant", "Not significant")
    }
    plot_data <- plot_data %>%
      dplyr::mutate(
        PlotY = .data[[y_col]],
        PlotY = dplyr::if_else(is.infinite(.data$PlotY), NA_real_, .data$PlotY)
      )

    # Point layer. When InteractiveLabels is TRUE, a `text` aesthetic is added
    # for plotly::ggplotly(tooltip = "text") compatibility. `text` is not a
    # standard ggplot2 aesthetic, so it is added via ggplot2::layer() with
    # check.aes = FALSE to suppress the "Ignoring unknown aesthetics: text"
    # warning at build time. inherit.aes = TRUE keeps the plot-level x/y/color.
    volcano_point_layer <- if (InteractiveLabels) {
      ggplot2::layer(
        geom = "point",
        stat = "identity",
        position = "identity",
        mapping = ggplot2::aes(text = .data$Tooltip),
        params = list(na.rm = FALSE, alpha = 0.85, size = 2.4),
        inherit.aes = TRUE,
        check.aes = FALSE,
        show.legend = NA
      )
    } else {
      ggplot2::geom_point(alpha = 0.85, size = 2.4)
    }

    if (!is.null(color_lookup)) {
      category_levels <- unique(plot_data$ColorCategory)
      mapped_levels <- setdiff(category_levels, "Unmapped")
      category_colors <- character(0)

      if (length(mapped_levels) > 0) {
        category_colors <- stats::setNames(
          .SciDataColorValues(length(mapped_levels)),
          mapped_levels
        )
      }

      if ("Unmapped" %in% category_levels) {
        category_colors <- c(category_colors, "Unmapped" = "grey70")
      }

      p <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(
          x = .data$Effect,
          y = .data$PlotY,
          color = .data$ColorCategory
        )
      ) +
        volcano_point_layer +
        ggplot2::scale_color_manual(
          values = category_colors,
          breaks = category_levels,
          na.value = "grey70"
        )
    } else if (Format == "effect_gradient") {
      p <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(
          x = .data$Effect,
          y = .data$PlotY,
          color = .data$Effect
        )
      ) +
        volcano_point_layer +
        ggplot2::scale_color_gradient2(
          low = "#3B4CC0",
          mid = "grey80",
          high = "#B40426",
          midpoint = 0,
          na.value = "grey80"
        )
    } else {
      color_var <- dplyr::case_when(
        Format %in% c("tiered", "classic", "neon") ~ plot_data$SignificanceTier,
        Format == "fdr_only" & plot_data$FDRSignificant ~ "FDR significant",
        Format == "fdr_only" ~ "Not significant",
        Format == "directional" & plot_data$FDRSignificant & plot_data$Effect > 0 ~ "FDR positive",
        Format == "directional" & plot_data$FDRSignificant & plot_data$Effect < 0 ~ "FDR negative",
        Format == "directional" & plot_data$Significant & plot_data$Effect > 0 ~ "Raw positive",
        Format == "directional" & plot_data$Significant & plot_data$Effect < 0 ~ "Raw negative",
        Format == "directional" ~ "Not significant",
        Format == "minimal" & plot_data$FDRSignificant ~ "FDR significant",
        Format == "minimal" & plot_data$Significant ~ "Raw p significant",
        Format == "minimal" ~ "Not significant",
        TRUE ~ plot_data$SignificanceTier
      )

      if (selected_label == "Adjusted significant" && y_col == "NegLog10P") {
        color_var <- sub("^Raw p significant$", "Adjusted significant", color_var)
        color_var <- sub("^Raw ", "Adjusted ", color_var)
      }
      plot_data <- plot_data %>%
        dplyr::mutate(PlotColor = color_var)

      p <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(
          x = .data$Effect,
          y = .data$PlotY,
          color = .data$PlotColor
        )
      ) +
        volcano_point_layer

      if (Format == "tiered") {
        p <- p +
          ggplot2::scale_color_manual(
            values = c(
              "Not significant" = "grey75",
              "Adjusted significant" = "#7B3294",
              "Raw p significant" = "#F9C74F",
              "FDR significant" = "#D62828"
            ),
            na.value = "grey75"
          )
      }

      if (Format == "classic") {
        p <- p +
          ggplot2::scale_color_manual(
            values = c(
              "Not significant" = "grey70",
              "Adjusted significant" = "#7B3294",
              "Raw p significant" = "#FDB515",
              "FDR significant" = "#B00020"
            ),
            na.value = "grey70"
          )
      }

      if (Format == "fdr_only") {
        p <- p +
          ggplot2::scale_color_manual(
            values = c(
              "Not significant" = "grey78",
              "FDR significant" = "#D62828"
            ),
            na.value = "grey78"
          )
      }

      if (Format == "directional") {
        p <- p +
          ggplot2::scale_color_manual(
            values = c(
              "Not significant" = "grey78",
              "Adjusted positive" = "#7B3294",
              "Adjusted negative" = "#008837",
              "Raw positive" = "#F9C74F",
              "Raw negative" = "#90BE6D",
              "FDR positive" = "#D62828",
              "FDR negative" = "#277DA1"
            ),
            na.value = "grey78"
          )
      }

      if (Format == "minimal") {
        p <- p +
          ggplot2::scale_color_manual(
            values = c(
              "Not significant" = "grey55",
              "Adjusted significant" = "#7B3294",
              "Raw p significant" = "grey20",
              "FDR significant" = "black"
            ),
            na.value = "grey70"
          )
      }

      if (Format == "neon") {
        p <- p +
          ggplot2::scale_color_manual(
            values = c(
              "Not significant" = "grey25",
              "Adjusted significant" = "#7B3294",
              "Raw p significant" = "#F9F871",
              "FDR significant" = "#FF00A8"
            ),
            na.value = "grey40"
          )
      }
    }

    p <- p +
      ggplot2::geom_hline(
        yintercept = -log10(Alpha),
        linetype = "dashed",
        linewidth = 0.4,
        color = "grey45"
      ) +
      ggplot2::geom_vline(
        xintercept = 0,
        linetype = "solid",
        linewidth = 0.35,
        color = "grey70"
      ) +
      ggplot2::labs(
        title = plot_title,
        x = if (OutcomeType == "continuous") axis_label else x_axis_label,
        y = y_label,
        color = NULL
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        legend.position = "right",
        panel.grid.minor = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold")
      )

    label_data <- plot_data %>%
      dplyr::filter(!is.na(.data$PlotLabel), !is.na(.data$Effect), !is.na(.data$PlotY))

    if (nrow(label_data) > 0) {
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p +
          ggrepel::geom_text_repel(
            data = label_data,
            ggplot2::aes(label = .data$PlotLabel),
            size = 3.3,
            max.overlaps = Inf,
            show.legend = FALSE
          )
      } else {
        p <- p +
          ggplot2::geom_text(
            data = label_data,
            ggplot2::aes(label = .data$PlotLabel),
            size = 3,
            check_overlap = TRUE,
            vjust = -0.5,
            show.legend = FALSE
          )
      }
    }

    p
  }

  raw_p_plot <- make_plot(
    plot_data = results,
    y_col = "NegLog10P",
    y_label = expression(-log[10](italic(p))),
    plot_title = paste0("Volcano plot using raw p-values: ", outcome_label)
  )

  fdr_plot <- make_plot(
    plot_data = results,
    y_col = "NegLog10FDR",
    y_label = expression(-log[10]("FDR")),
    plot_title = paste0("Volcano plot using FDR-adjusted p-values: ", outcome_label)
  )

  # Return result

  volcano <- list(
    RawPPlot = raw_p_plot,
    FDRPlot = fdr_plot,
    ResultsTable = results
  )
  report_controls <- !is.null(label_top_n) || !is.null(max_labels) || outline_fdr ||
    !is.null(color_values) || !is.null(xlim) || !is.null(ylim)
  if (!report_controls && is.null(label_strip)) {
    return(volcano)
  }
  df_results <- volcano$ResultsTable
  vars_labels <- character()
  custom_labels <- !is.null(label_top_n) || !is.null(max_labels)
  if (custom_labels) {
    df_candidates <- df_results %>%
      dplyr::filter(is.finite(.data$Effect), is.finite(.data$PValue)) %>%
      dplyr::arrange(.data$PValue, .data$Variable)
    vars_fdr <- df_candidates$Variable[df_candidates$FDRSignificant %in% TRUE]
    if (is.null(max_labels)) {
      vars_extra <- utils::head(setdiff(df_candidates$Variable, vars_fdr), max(0, label_top_n - length(vars_fdr)))
      vars_labels <- c(vars_fdr, vars_extra)
    } else {
      vars_nominal <- df_candidates$Variable[df_candidates$RawSignificant %in% TRUE]
      vars_labels <- utils::head(c(vars_fdr, setdiff(vars_nominal, vars_fdr)), max_labels)
    }
    df_results$PlotLabel <- ifelse(df_results$Variable %in% vars_labels, as.character(df_results$Label), NA_character_)
    volcano$ResultsTable <- df_results
  }
  for (plot_name in c("RawPPlot", "FDRPlot")) {
    plot <- volcano[[plot_name]]
    df_plot <- plot$data
    # Zero p-values remain visible when report controls are requested.
    if (report_controls) {
      metric <- if (plot_name == "RawPPlot") df_plot$PValue else df_plot$FDR
      zero <- !is.na(metric) & metric == 0
      df_plot$PlotY[zero] <- -log10(.Machine$double.xmin)
    }
    plot$data <- df_plot
    fdr_points <- df_results$FDRSignificant[match(df_plot$Variable, df_results$Variable)] %in% TRUE
    if (!is.null(color_values)) {
      if (!is.null(plot$scales$get_scales("colour")) &&
          !plot$scales$get_scales("colour")$is_discrete()) {
        stop("`color_values` requires discrete annotation or significance colors, not an effect gradient.", call. = FALSE)
      }
      # Replace the existing color scale without emitting ggplot's replacement message.
      plot$scales$scales <- Filter(function(scale) !"colour" %in% scale$aesthetics, plot$scales$scales)
      plot <- plot + ggplot2::scale_color_manual(values = color_values, limits = names(color_values),
        drop = FALSE, na.value = "grey70")
    }
    if (outline_fdr) {
      df_outline <- df_plot[fdr_points & is.finite(df_plot$Effect) & is.finite(df_plot$PlotY), , drop = FALSE]
      plot <- plot + ggplot2::geom_point(data = df_outline,
        mapping = ggplot2::aes(x = .data$Effect, y = .data$PlotY),
        inherit.aes = FALSE, shape = 21, fill = NA, color = "black", size = 3.1,
        stroke = 0.8, show.legend = FALSE)
    }
    if (custom_labels) {
      # Replace upstream text layers so LabelMode cannot leave duplicate labels.
      plot$layers <- Filter(function(layer) {
        !inherits(layer$geom, c("GeomText", "GeomTextRepel", "GeomLabel", "GeomLabelRepel"))
      }, plot$layers)
      df_plot$PlotLabel <- df_results$PlotLabel[match(df_plot$Variable, df_results$Variable)]
      plot$data <- df_plot
      df_labels <- df_plot[df_plot$Variable %in% vars_labels & is.finite(df_plot$Effect) & is.finite(df_plot$PlotY), , drop = FALSE]
      if (!is.null(max_labels)) df_labels <- df_labels[order(match(df_labels$Variable, vars_labels)), , drop = FALSE]
      if (nrow(df_labels)) {
        plot <- plot + ggrepel::geom_text_repel(data = df_labels,
          mapping = ggplot2::aes(label = .data$PlotLabel), size = 3.3,
          max.overlaps = Inf, show.legend = FALSE)
      }
    }
    if (!is.null(label_strip)) {
      for (i in seq_along(plot$layers)) {
        layer <- plot$layers[[i]]
        if (inherits(layer$geom, c("GeomText", "GeomTextRepel", "GeomLabel", "GeomLabelRepel")) &&
            is.data.frame(layer$data) && "PlotLabel" %in% names(layer$data)) {
          # Keep canonical labels and tooltip data intact; only the text aesthetic changes.
          df_labels <- layer$data
          df_labels$DisplayPlotLabel <- gsub(label_strip, "", df_labels$PlotLabel)
          layer$data <- df_labels
          layer$mapping$label <- ggplot2::aes(label = .data$DisplayPlotLabel)$label
          plot$layers[[i]] <- layer
        }
      }
    }
    if (!is.null(xlim) || !is.null(ylim)) plot <- plot + ggplot2::coord_cartesian(xlim = xlim, ylim = ylim)
    volcano[[plot_name]] <- plot
  }
  volcano
}

ValidateVolcanoControls <- function(label_top_n, outline_fdr, color_values, xlim, ylim,
                                           max_labels = NULL, label_strip = NULL) {
  if (!is.null(max_labels) && (!is.numeric(max_labels) || length(max_labels) != 1 ||
      !is.finite(max_labels) || max_labels < 0 || max_labels != floor(max_labels))) {
    stop("`max_labels` must be NULL or one non-negative integer.", call. = FALSE)
  }
  if (!is.null(label_strip)) {
    if (!is.character(label_strip) || length(label_strip) != 1 || is.na(label_strip)) {
      stop("`label_strip` must be NULL or one regex string.", call. = FALSE)
    }
    tryCatch(gsub(label_strip, "", ""),
      warning = function(e) stop("Invalid `label_strip` regex.", call. = FALSE),
      error = function(e) stop("Invalid `label_strip` regex.", call. = FALSE))
  }
  if (!is.null(label_top_n) && (!is.numeric(label_top_n) || length(label_top_n) != 1 ||
      !is.finite(label_top_n) || label_top_n < 0 || label_top_n != floor(label_top_n))) {
    stop("`label_top_n` must be NULL or one non-negative integer.", call. = FALSE)
  }
  if (!is.logical(outline_fdr) || length(outline_fdr) != 1 || is.na(outline_fdr)) {
    stop("`outline_fdr` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(color_values)) {
    if (!is.character(color_values) || !length(color_values) || is.null(names(color_values)) ||
        anyNA(color_values) || anyNA(names(color_values)) || any(!nzchar(names(color_values))) || anyDuplicated(names(color_values))) {
      stop("`color_values` must be a non-empty named color vector with unique names.", call. = FALSE)
    }
    tryCatch(grDevices::col2rgb(color_values), error = function(e) {
      stop("`color_values` contains an invalid color.", call. = FALSE)
    })
  }
  for (limit in list(xlim = xlim, ylim = ylim)) {
    if (!is.null(limit) && (!is.numeric(limit) || length(limit) != 2 || any(!is.finite(limit)) || limit[[1]] >= limit[[2]])) {
      stop("`xlim` and `ylim` must be NULL or two increasing finite numbers.", call. = FALSE)
    }
  }
  needs_repel <- if (is.null(max_labels)) !is.null(label_top_n) else max_labels > 0
  if (needs_repel && !requireNamespace("ggrepel", quietly = TRUE)) {
    stop("`label_top_n` and positive `max_labels` require optional package `ggrepel`; install.packages('ggrepel').", call. = FALSE)
  }
  invisible(NULL)
}
