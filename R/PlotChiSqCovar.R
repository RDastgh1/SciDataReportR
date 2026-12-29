#' Compare categorical variables using chi-squared tests
#'
#' Test whether the distribution of one categorical variable differs across
#' levels of another. The plot shows Cramer's V for each pair.
#'
#' For example, to compare diagnosis by sex, each participant contributes
#' to one cell of the diagnosis by sex table. If you include study site in
#' `covariates`, participants missing site are excluded. The test still
#' pools the sites. Use a regression model to adjust for study site.
#'
#' @param continuity_correction Apply Yates' correction to two-by-two
#'   chi-squared p-values (default `TRUE`). This does not affect Cramer's V
#'   or Fisher's exact test. Use the same setting when comparing functions.
#' @param data A data.frame containing the dataset.
#' @param predictor_vars Character vector of x-axis categorical variables.
#' @param outcome_vars Names of categorical variables on the y-axis. Pass `NULL`
#'   explicitly to reuse `predictor_vars`.
#' @param covariates Optional categorical columns required to be nonmissing.
#'   These columns restrict the sample. They do not stratify or adjust the test.
#' @param Relabel Logical; whether to use variable labels (sjlabelled) in the plot.
#' @param Ordinal Set to TRUE to include ordered factors or FALSE to exclude them.
#' @param TreatOrdinalAs Compare counts across levels. The chi-squared test does not test for an ordered trend.
#'   Options are `"Categorical"`, `"Exclude"`. Supply only one ordinal option.
#' @param min_n Minimum number of complete observations required for a tested association.
#'
#' @return A list with:
#' \item{p}{ggplot for unadjusted p-values}
#' \item{pvaltable}{wide table of unadjusted p-values}
#' \item{p_FDR}{ggplot for FDR-adjusted p-values}
#' \item{pvaltable_FDR}{wide table of FDR-adjusted p-values}
#' \item{Results}{One row per requested pair with the sample size, p-value,
#'   Cramer's V and the smallest expected cell count (`MinExpected`) for tested pairs.}
#' @param fdr_scope Use `"matrix"` across all tests, `"per_outcome"` across
#'   predictors for each y-axis outcome, or `"per_predictor"` across outcomes for
#'   each x-axis predictor.
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param xVars \strong{Deprecated} (since 19.15.0). Use \code{predictor_vars} instead.
#' @param yVars \strong{Deprecated} (since 19.15.0). Use \code{outcome_vars} instead.
#' @param covars \strong{Deprecated} (since 19.15.0). Use \code{covariates} instead.
#' @examples
#' # Compare recorded symptoms across sites and treatment groups
#' set.seed(12)
#' df_Study <- data.frame(
#'   Site = factor(rep(c("East", "West", "North"), each = 120)),
#'   Treatment = factor(rep(c("Active", "Placebo"), 180))
#' )
#' df_Study$Fatigue <- factor(rbinom(360, 1, 0.4))
#' df_Study$Headache <- factor(rbinom(360, 1, 0.25))
#' df_Study$Nausea <- factor(rbinom(360, 1, ifelse(df_Study$Treatment == "Active", 0.5, 0.2)))
#' fit <- PlotChiSqCovar(
#'   data = df_Study, predictor_vars = c("Site", "Treatment"),
#'   outcome_vars = c("Fatigue", "Headache", "Nausea")
#' )
#' fit$p_FDR
#' fit$pvaltable
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#' @details
#' Categorical input safeguards apply to categorical `predictor_vars`, `outcome_vars`, and `covariates`.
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
#' to inspect variable labels, Cramer's V and p-values.
#' Plotly supports zooming and inspection of individual marks.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#'
#' @section Interpreting the test:
#' P-values use \ifelse{latex}{\code{stats::chisq.test()}}{\code{\link[stats:chisq.test]{stats::chisq.test()}}} with the selected continuity correction
#' for two-by-two tables. Cramer's V uses the uncorrected Pearson statistic
#' for the same complete observations. If expected counts are small, the
#' chi-squared approximation may be inaccurate. Review `Results$MinExpected`
#' and consider Fisher's exact test for sparse tables.
#'
#' @section Reading the plot:
#' * **Rows** show categorical outcomes.
#' * **Columns** show categorical predictors.
#' * **Color** shows Cramer's V, the strength of association.
#' * **Shape and size** indicate the significance category. Size increases with minus
#'   log10 of the p-value up to 5.
#' * **Missing cells**. Self-comparisons are omitted. Check the contingency table if
#'   a test is unavailable.
#' @seealso [PlotAnovaRelationshipsMatrix()],
#'   [PlotMiningMatrix()]
PlotChiSqCovar <- function(data,
    predictor_vars,
    outcome_vars,
    covariates = NULL,
    Relabel = TRUE,
    Ordinal = NULL,
    min_n = 4,
    Data = lifecycle::deprecated(),
    xVars = lifecycle::deprecated(),
    yVars = lifecycle::deprecated(),
    fdr_scope = c("matrix", "per_outcome", "per_predictor"),
    IncludeTrendSymbol = FALSE,
    covars = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue",
    TreatOrdinalAs = "Categorical",
    continuity_correction = TRUE) {
  if (!is.logical(continuity_correction) || length(continuity_correction) != 1L || is.na(continuity_correction)) {
    stop("continuity_correction must be TRUE or FALSE.")
  }
  ordinal_mode <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
    c("Categorical", "Exclude"))
  .scidr_inference <- ScidrStartInference("PlotChiSqCovar", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotChiSqCovar(Data)", "PlotChiSqCovar(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(xVars)) {
    lifecycle::deprecate_warn("19.15.0", "PlotChiSqCovar(xVars)", "PlotChiSqCovar(predictor_vars)")
    predictor_vars <- xVars
  }
  if (!missing(predictor_vars)) xVars <- predictor_vars
  if (lifecycle::is_present(yVars)) {
    lifecycle::deprecate_warn("19.15.0", "PlotChiSqCovar(yVars)", "PlotChiSqCovar(outcome_vars)")
    outcome_vars <- yVars
  }
  if (!missing(outcome_vars)) yVars <- outcome_vars
  if (lifecycle::is_present(covars)) {
    lifecycle::deprecate_warn("19.15.0", "PlotChiSqCovar(covars)", "PlotChiSqCovar(covariates)")
    covariates <- covars
  }
  covars <- covariates
  fdr_scope <- match.arg(fdr_scope)


  if (is.null(yVars)) yVars <- xVars

  # Supplied names must exist. Intersecting them away silently shrank the matrix
  # and, for covariates, produced unadjusted tests reported as adjusted.
  xVars <- ScidrValidateVariables(Data, xVars, "predictor_vars")
  yVars <- ScidrValidateVariables(Data, yVars, "outcome_vars")
  covars <- ScidrValidateVariables(Data, covars, "covariates")

  if (ordinal_mode == "Exclude") {
    xVars <- xVars[!vapply(Data[xVars], .IsOrdinal, logical(1))]
    yVars <- yVars[!vapply(Data[yVars], .IsOrdinal, logical(1))]
  }
  Data <- ScidrPrepareCategorical(Data, xVars, "predictor_vars")
  Data <- ScidrPrepareCategorical(Data, yVars, "outcome_vars")
  Data <- ScidrPrepareCategorical(Data, covars, "covariates")

  empty_return <- function() {
    empty <- data.frame()
    p0 <- ggplot2::ggplot(data.frame(x = 1, y = 1), ggplot2::aes(x, y)) +
      ggplot2::geom_blank() + ggplot2::theme_void()
    list(p = p0, pvaltable = empty, p_FDR = p0, pvaltable_FDR = empty,
         p_fdr = p0, pvaltable_fdr = empty)
  }

  if (length(xVars) == 0 || length(yVars) == 0) return(empty_return())

  keep_cat <- function(v) {
    z <- Data[[v]]
    z <- z[!is.na(z)]
    length(unique(z)) >= 2
  }

  xVars <- xVars[vapply(xVars, keep_cat, logical(1))]
  yVars <- yVars[vapply(yVars, keep_cat, logical(1))]

  if (length(xVars) == 0 || length(yVars) == 0) return(empty_return())

  df0 <- Data %>%
    dplyr::select(dplyr::all_of(unique(c(xVars, yVars, covars)))) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(.rowID = dplyr::row_number()) %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(unique(c(xVars, yVars))),
        function(x) if (is.factor(x)) factor(as.character(x), levels = levels(x)) else factor(x)
      )
    )

  cov_df <- if (length(covars) > 0) {
    df0 %>% dplyr::select(.rowID, dplyr::all_of(covars))
  } else {
    df0 %>% dplyr::select(.rowID)
  }

  mX <- df0 %>%
    tidyr::pivot_longer(cols = dplyr::all_of(xVars), names_to = "XVar", values_to = "XVal") %>%
    dplyr::select(.rowID, XVar, XVal)

  mY <- df0 %>%
    tidyr::pivot_longer(cols = dplyr::all_of(yVars), names_to = "YVar", values_to = "YVal") %>%
    dplyr::select(.rowID, YVar, YVal)

  mData <- mX %>%
    # Each participant contributes once to each predictor-outcome pair.
    dplyr::inner_join(mY, by = ".rowID", relationship = "many-to-many") %>%
    dplyr::left_join(cov_df, by = ".rowID", relationship = "many-to-one") %>%
    tidyr::drop_na(XVal, YVal)

  if (length(covars) > 0) {
    mData <- mData %>% tidyr::drop_na(dplyr::all_of(covars))
  }

  mData <- mData %>%
    # A variable is trivially associated with itself (Cramer's V = 1). Keeping
    # those cells saturates the colour scale and hides the real off-diagonal
    # associations, so self-pairs are dropped.
    dplyr::filter(.data$XVar != .data$YVar) %>%
    dplyr::group_by(XVar, YVar) %>%
    dplyr::filter(
      dplyr::n() >= min_n,
      dplyr::n_distinct(XVal) > 1,
      dplyr::n_distinct(YVal) > 1
    ) %>%
    dplyr::ungroup()

  if (nrow(mData) == 0) return(empty_return())

  stat.test <- mData %>%
    dplyr::group_by(XVar, YVar) %>%
    dplyr::summarise(
      test = list(tryCatch(ScidrObserveInference(stats::chisq.test(XVal, YVal, correct = .env$continuity_correction)),
        error = function(e) NULL)),
      N = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      pval = if (!is.null(test)) test$p.value else NA_real_,
      MinExpected = if (!is.null(test)) min(test$expected) else NA_real_,
      cramers_v = if (!is.null(test)) .CramersV(test$observed) else NA_real_
    ) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(pval)) %>%
    # Outcomes are the y-axis variables (outcome_vars / YVar) for "per_outcome".
    dplyr::mutate(pval.adj = ApplyFDRCorrection(
      .data$pval,
      fdr_scope = fdr_scope,
      outcome_ids = .data$YVar, predictor_ids = .data$XVar
    )) %>%
    dplyr::mutate(
      pval.signif = ScidrPValueStars(ScidrInferenceP(.data$pval, .data$pval.adj), IncludeTrendSymbol = IncludeTrendSymbol),
      pval.adj.signif = ScidrPValueStars(.data$pval.adj, IncludeTrendSymbol = IncludeTrendSymbol),
      Test = "Chi Squared",
      logp = -log10(pval),
      logp_FDR = -log10(pval.adj),
      `p<.05` = pval.signif,
      pval.adj.signif = pval.adj.signif
    )

  significance_levels <- if (IncludeTrendSymbol) {
    c("ns", "+", "*", "**", "***", "****")
  } else {
    c("ns", "*", "**", "***", "****")
  }
  stat.test$`p<.05` <- factor(stat.test$`p<.05`, levels = significance_levels)
  stat.test$pval.adj.signif <- factor(stat.test$pval.adj.signif, levels = significance_levels)

  if (nrow(stat.test) == 0) return(empty_return())

  if (Relabel) {

    Data <- ReplaceMissingLabels(Data)

    xlab <- sjlabelled::get_label(Data[as.character(stat.test$XVar)], def.value = stat.test$XVar) %>%
      as.data.frame() %>%
      tibble::rownames_to_column()
    colnames(xlab) <- c("Variable", "label")

    ylab <- sjlabelled::get_label(Data[as.character(stat.test$YVar)], def.value = stat.test$YVar) %>%
      as.data.frame() %>%
      tibble::rownames_to_column()
    colnames(ylab) <- c("Variable", "label")

    stat.test$XLabel <- xlab$label
    stat.test$YLabel <- ylab$label

  } else {

    stat.test$XLabel <- stat.test$XVar
    stat.test$YLabel <- stat.test$YVar
  }

  stat.test$PlotText <- ScidrPairHover(
    stat.test$XLabel, stat.test$YLabel, stat.test$pval, stat.test$pval.adj,
    "Cramer's V", stat.test$cramers_v
  )

  # `drop = TRUE` keeps absent significance bands out of the guide: with
  # `drop = FALSE` ggplot cannot resolve size/colour for a level that has no
  # data and draws an empty key. `override.aes` then pins the key glyphs to a
  # fixed size and colour so every band that is shown is legible.
  significance_guide <- ggplot2::guides(
    size = "none",
    shape = ggplot2::guide_legend(
      override.aes = list(size = 3, colour = "grey25"))
  )

  p_g <- ggplot2::ggplot(stat.test, ggplot2::aes(y = YLabel, x = XLabel, shape = `p<.05`, text = PlotText)) +
    ggplot2::geom_point(ggplot2::aes(size = pmin(logp, 5), colour = cramers_v)) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank()
    ) +
    ggplot2::scale_shape_manual(values = c(7, 16, 17, 15, 18), drop = TRUE) +
    significance_guide +
    ggplot2::labs(subtitle = "Significance: raw p-values (no multiple-comparison correction)",
                  shape = "Significance", colour = "Cramer's V")

  p_g_FDR <- ggplot2::ggplot(stat.test, ggplot2::aes(y = YLabel, x = XLabel, shape = pval.adj.signif, text = PlotText)) +
    ggplot2::geom_point(ggplot2::aes(size = pmin(logp_FDR, 5), colour = cramers_v)) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank()
    ) +
    ggplot2::scale_shape_manual(values = c(7, 16, 17, 15, 18), drop = TRUE) +
    significance_guide +
    ggplot2::labs(subtitle = ScidrAdjustedSignificanceSubtitle(fdr_scope),
                  shape = "Significance", colour = "Cramer's V")

  pvaltable <- stat.test %>%
    dplyr::select(YVar, XVar, pval) %>%
    tidyr::pivot_wider(names_from = YVar, values_from = pval)

  pvaltable_FDR <- stat.test %>%
    dplyr::select(YVar, XVar, pval.adj) %>%
    tidyr::pivot_wider(names_from = YVar, values_from = pval.adj)

  # Standardized p-value element aliases (old names kept)
  list(p = p_g, pvaltable = pvaltable, p_FDR = p_g_FDR, pvaltable_FDR = pvaltable_FDR,
       p_fdr = p_g_FDR, pvaltable_fdr = pvaltable_FDR)
}
