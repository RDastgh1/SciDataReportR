#' Plot the association between two variables
#'
#' `PlotAssociations()` is a wrapper for three functions in the
#' `ggstatsplot` package. It chooses the plot and statistical test based
#' on the types of variables you select.
#'
#' @details
#' * **Two continuous variables**. \ifelse{latex}{\code{ggstatsplot::ggscatterstats()}}{\code{\link[ggstatsplot:ggscatterstats]{ggstatsplot::ggscatterstats()}}} plots
#'   `Var1` on the x-axis and `Var2` on the y-axis. The subtitle reports
#'   the Pearson correlation.
#' * **Two categorical variables**. \ifelse{latex}{\code{ggstatsplot::ggbarstats()}}{\code{\link[ggstatsplot:ggbarstats]{ggstatsplot::ggbarstats()}}} shows
#'   the distribution of `Var1` within each level of `Var2`. Each bar
#'   adds up to 100%. The subtitle tests whether the two variables are
#'   associated. For example, it compares diagnosis across all genotypes.
#'   Optional tests above the bars compare proportions within each genotype
#'   with equal proportions. These answer a different question.
#' * **One categorical and one continuous variable**.
#'   \ifelse{latex}{\code{ggstatsplot::ggbetweenstats()}}{\code{\link[ggstatsplot:ggbetweenstats]{ggstatsplot::ggbetweenstats()}}} plots the individual observations,
#'   boxplots and distributions by group. The categorical variable is
#'   always on the x-axis. The subtitle reports Welch's t-test for two
#'   groups or Welch's ANOVA for more than two groups.
#'
#' Use [RevalueData()] to attach codebook labels and convert numeric
#' group codes to factors. Without a label, the plot uses the column name.
#' For two categorical variables, missing values are included as a separate
#' level when present. The continuous and mixed plots use complete pairs.
#'
#' @param data A data frame with one row per observation.
#' @param CatMethod Use `"auto"` to select Fisher's test if any expected count
#'   is below five and Pearson's chi-squared test otherwise. Use `"fisher"`
#'   or `"chisq"` to choose the test. Fisher's test is exact for two-by-two
#'   tables and uses 10,000 simulations for larger tables.
#' @param fisher_seed Local seed for simulated Fisher tests. Use `NULL` to use
#'   the current random number stream.
#' @param ShowBarTests Show tests of equal proportions within each bar.
#' @param Var1,Var2 Column names supplied as strings.
#' @param Ordinal Older option for ordered factors. `TRUE` treats them as
#'   groups. `FALSE` excludes them and cannot be used if either variable is ordered.
#' @param TreatOrdinalAs Use `"Categorical"` for ordered groups (default) or
#'   `"Continuous"` for their level ranks. Supply only one ordinal option.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A ggplot. Use `plot$Results` to extract the statistical result
#'   and `plot$Metadata` to review the analysis settings. For two categorical
#'   variables, `Test` identifies the overall test, `MinExpected` is the smallest
#'   expected count and `Estimate` is Cramer's V. The chi-squared test uses
#'   no continuity correction.
#' @import ggplot2 dplyr
#' @importFrom ggstatsplot ggbarstats ggbetweenstats ggscatterstats
#'
#' @references
#' Patil I (2021). Visualizations with statistical details: The
#' 'ggstatsplot' approach. Journal of Open Source Software, 6(61), 3167.
#' \doi{10.21105/joss.03167}
#'
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' # Percentage of participants in each diagnostic group by APOE genotype
#' PlotAssociations(df_All, "Diagnosis", "Genotype")
#'
#' # Two continuous variables (scatter plot with correlation)
#' association <- PlotAssociations(df_All, "age", "AXL")
#' association
#' association$Results
#'
#' # One continuous and one categorical variable (box/violin plot)
#' PlotAssociations(df_All, "Diagnosis", "AXL")
#' @param IncludeTrendSymbol Add a plus sign when the overall p-value is above 0.05 and at most 0.10.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [PlotSigAssociations()],
#'   [PlotPartialRegressionScatter()],
#'   [PlotBlandAltman()],
#'   [PlotCorrelationsHeatmap()]
PlotAssociations <- function(data,
    Var1,
    Var2,
    Ordinal = NULL,
    IncludeTrendSymbol = FALSE,
    DataFrame = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue",
    TreatOrdinalAs = "Categorical",
    CatMethod = c("auto", "chisq", "fisher"), fisher_seed = 1L,
    ShowBarTests = FALSE) {
  CatMethod <- match.arg(CatMethod)
  if (!is.logical(ShowBarTests) || length(ShowBarTests) != 1L || is.na(ShowBarTests)) {
    stop("ShowBarTests must be TRUE or FALSE.")
  }
  ordinal_mode <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
    c("Categorical", "Continuous"))
  .scidr_inference <- ScidrStartInference("PlotAssociations", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "PlotAssociations(DataFrame)", "PlotAssociations(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data

  labels <- ScidrDisplayLabels(DataFrame, c(Var1, Var2))
  if (ordinal_mode == "Exclude" && any(vapply(DataFrame[c(Var1, Var2)], .IsOrdinal, logical(1))))
    stop("Both variables are required. Choose a treatment for ordered factors.")
  if (ordinal_mode == "Continuous") DataFrame <- .ScoreOrdinals(DataFrame, c(Var1, Var2))
  TestFrame <- na.omit(DataFrame[c(Var1, Var2)])
  if (nrow(TestFrame) == 0) {
    return(ggplot(DataFrame, aes(x = .data[[Var1]], y = .data[[Var2]])))
  }
  T1 <- if (is.numeric(DataFrame[[Var1]])) "numeric" else "factor"
  T2 <- if (is.numeric(DataFrame[[Var2]])) "numeric" else "factor"
  if (T1 == "numeric" && T2 == "numeric") {
    type <- "NumNum"
  } else if (T1 == "factor" && T2 == "factor") {
    type <- "CatCat"
  }else {
    type <- "NumCat"
    if (T1 == "numeric") {
      NumVar <- Var1
      CatVar <- Var2
    } else {
      NumVar <- Var2
      CatVar <- Var1
    }
  }
  if (type == "NumNum") {
    p <- ScidrTryInference(ScidrAssociationScatter(
      DataFrame, Var1, Var2, xlab = labels[[Var1]], ylab = labels[[Var2]],
      bf.message = FALSE
    ))
  } else if (type == "CatCat") {
    DataFrame[[Var1]] <- addNA(DataFrame[[Var1]], ifany = TRUE)
    DataFrame[[Var2]] <- addNA(DataFrame[[Var2]], ifany = TRUE)
    counts <- table(DataFrame[[Var1]], DataFrame[[Var2]], useNA = "ifany")
    if (!is.null(fisher_seed)) withr::local_seed(fisher_seed)
    test <- ScidrCategoricalTest(counts, CatMethod)
    df_Results <- tibble::tibble(
      PValue = test$p, N = sum(counts), Test = test$label, MinExpected = test$MinExpected,
      Estimate = .CramersV(counts), EffectType = "Cramer's V",
      Status = if (is.finite(test$p)) "ok" else "failed",
      Reason = if (is.finite(test$p)) NA_character_ else test$label
    )
    subtitle <- if (is.finite(test$p)) {
      paste0(test$label, ", p ", if (test$p < .001) "< 0.001" else sprintf("= %.3f", test$p),
        sprintf(", Cramer's V = %.2f, N = %d", df_Results$Estimate, df_Results$N))
    } else test$label
    p <- ScidrTryInference(ggstatsplot::ggbarstats(
      data = DataFrame, x = !!Var1, y = !!Var2,
      xlab = labels[[Var2]], legend.title = labels[[Var1]],
      bf.message = FALSE, label = "both", results.subtitle = FALSE,
      proportion.test = ShowBarTests,
      label.args = list(size = 3, fill = "white", colour = "grey15", linewidth = 0),
      sample.size.label.args = list(size = 3.2),
      ggtheme = ScidrAssociationTheme()
    ))
    if (is.null(p)) p <- ggplot2::ggplot() + ggplot2::theme_void()
    else p <- ScidrAssociationPalette(p)
    p <- p + ggplot2::labs(subtitle = subtitle)
  } else {
    DataFrame <- DataFrame[!is.na(DataFrame[[NumVar]]), , drop = FALSE]
    DataFrame[[CatVar]] <- as.factor(DataFrame[[CatVar]])
    p <- ScidrTryInference(ScidrAssociationGroups(
      DataFrame, CatVar, NumVar, xlab = labels[[CatVar]], ylab = labels[[NumVar]],
      bf.message = FALSE
    ))
  }
  if (is.null(p)) p <- ggplot2::ggplot() + ggplot2::theme_void()
  if (type != "CatCat" && all(c(Var1, Var2) %in% names(p$data))) {
    for (i in seq_along(p$layers)) {
      layer <- p$layers[[i]]
      if (inherits(layer$geom, "GeomPoint") && inherits(layer$stat, "StatIdentity") &&
          inherits(layer$data, "waiver")) {
        layer$mapping$text <- ggplot2::aes(text = FormatPlotTooltip(
          Variable = !!labels[[Var1]], Value = .data[[Var1]],
          Comparison = !!labels[[Var2]], Measurement = .data[[Var2]]))$text
      }
    }
  }
  if (isTRUE(IncludeTrendSymbol)) {
    trend_p <- if (type == "CatCat") test$p else tryCatch(
      ggstatsplot::extract_stats(p)$subtitle_data$p.value[[1]],
      error = function(e) NA_real_
    )
    if (is.finite(trend_p) && trend_p > 0.05 && trend_p <= 0.10) {
      existing_subtitle <- p$labels$subtitle
      trend_label <- "+ trend (0.05 < p <= 0.10)"
      p <- p + ggplot2::labs(
        subtitle = paste(c(existing_subtitle, trend_label)[!is.na(c(existing_subtitle, trend_label))], collapse = " ")
      )
    }
  }
  return(p)
}

ScidrAssociationTheme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey91", linewidth = 0.35),
      axis.text = ggplot2::element_text(colour = "grey20"),
      plot.subtitle = ggplot2::element_text(size = 10, margin = ggplot2::margin(b = 8)),
      legend.position = "bottom"
    )
}

ScidrAssociationPalette <- function(plot) {
  # Preserve the discrete scales and guides supplied by ggstatsplot.
  for (aesthetic in c("fill", "colour")) {
    scale <- plot$scales$get_scales(aesthetic)
    if (!is.null(scale) && scale$is_discrete()) scale$palette <- .SciDataColorValues
  }
  plot
}

ScidrAssociationScatter <- function(data, x_var, y_var, ...) {
  colors <- .SciDataColorValues(2)
  histogram <- list(fill = colors[1], colour = "white", alpha = 0.7, na.rm = TRUE)
  ggstatsplot::ggscatterstats(
    data = data, x = !!x_var, y = !!y_var,
    point.args = list(size = 2, alpha = 0.55, colour = colors[1], stroke = 0),
    smooth.line.args = list(linewidth = 1, colour = colors[2], method = "lm", formula = y ~ x),
    xsidehistogram.args = histogram, ysidehistogram.args = histogram,
    ggtheme = ScidrAssociationTheme(), ...
  )
}

ScidrAssociationGroups <- function(data, group_var, measurement, ...) {
  navy <- .SciDataColorValues(1)
  plot <- ggstatsplot::ggbetweenstats(
    data = data, x = !!group_var, y = !!measurement,
    point.args = list(position = ggplot2::position_jitterdodge(dodge.width = 0.6),
                      alpha = 0.45, size = 2, stroke = 0, na.rm = TRUE),
    boxplot.args = list(width = 0.24, alpha = 0.3, colour = navy, na.rm = TRUE),
    violin.args = list(width = 0.65, alpha = 0.12, colour = navy, na.rm = TRUE),
    centrality.point.args = list(shape = 23, size = 3, colour = navy, fill = "white"),
    ggtheme = ScidrAssociationTheme(), ...
  )
  ScidrAssociationPalette(plot)
}
