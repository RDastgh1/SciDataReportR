#' Plot ANOVA Relationships Matrix
#'
#' Compare each continuous outcome across levels of each categorical variable. Use
#' ANOVA by default, ANCOVA for covariate-adjusted comparisons, or `Parametric =
#' FALSE` for unadjusted Kruskal–Wallis tests.
#'
#' @param data The data frame containing the variables of interest.
#' @param CatVars Character vector of categorical variable names.
#' @param ContVars Character vector of continuous variable names.
#' @param covariates Optional character vector of covariate names for ANCOVA analysis.
#' @param Relabel Logical indicating whether to relabel variables with their labels (default is TRUE).
#' @param Ordinal Set to TRUE to include ordered factors or FALSE to exclude them.
#' @param TreatOrdinalAs Keep groups in `CatVars` and use ordered level ranks in `ContVars`.
#'   Options are `"ByRole"`, `"Exclude"`. Supply only one ordinal option.
#' @param Parametric Logical indicating whether to use parametric (ANOVA) or non-parametric (Kruskal-Wallis) tests (default is TRUE).
#' @param min_n Minimum number of complete observations required for a tested relationship.
#' @param eps Skip comparisons with an outcome SD at or below this tolerance.
#'   Parametric fits also require a finite residual sum of squares above the
#'   tolerance.
#'
#' @return `fit$Unadjusted` and `fit$FDRCorrected` each contain `$plot` and
#' `$PvalTable`. Use `fit$FDRCorrected$plot` for BH-adjusted results. `fit$p` and
#' `fit$p_fdr` are aliases for the two lists. Use `fit$Results` for numerical
#' results and `fit$Metadata` for analysis settings.
#'
#' @import dplyr
#' @importFrom ggplot2 aes geom_point labs scale_shape_manual scale_colour_gradient guides theme
#' @importFrom sjlabelled get_label
#' @importFrom tidyr pivot_longer
#' @importFrom rstatix anova_test kruskal_test get_summary_stats add_significance adjust_pvalue
#' @importFrom stats na.omit var
#' @param fdr_scope Use `"matrix"` for all displayed group effects, `"per_outcome"`
#'   across `CatVars` within one continuous outcome, or `"per_predictor"` across
#'   `ContVars` within one categorical variable. Covariate terms are excluded.
#'
#' @details
#' ANOVA compares group means and assumes independent observations,
#' approximately normal residuals and similar residual variances across groups.
#' Kruskal-Wallis compares ranks. Differences in spread or shape can affect
#' the test. Interpret it as a location shift only when the distributions
#' have similar shapes.
#'
#' For Kruskal-Wallis, `eta2_H` is `(H - k + 1) / (n - k)` using complete
#' observations for each pair. Covariate adjustment requires `Parametric = TRUE`.
#'
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Covariates \strong{Deprecated} (since 19.15.0). Use \code{covariates} instead.
#'
#' @references
#' Group comparisons use `rstatix::anova_test()` or
#' `rstatix::kruskal_test()`.
#'
#' Kassambara A (2026). rstatix: Pipe-Friendly Framework for Basic
#' Statistical Tests. R package version 1.1.0.
#' \doi{10.32614/CRAN.package.rstatix}
#'
#' @examples
#' library(dplyr)
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' fit <- PlotAnovaRelationshipsMatrix(
#'   data = df_All, CatVars = c("Diagnosis", "sex"),
#'   ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
#'                     "Adiponectin", "Leptin", "Fibrinogen", "MMP7"), covariates = "age",
#'   fdr_scope = "per_outcome"
#' )
#' fit$FDRCorrected$plot
#' fit$Results %>% dplyr::select(Outcome, Predictor, PValue, PValueFDR)
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#' @details
#' Categorical input safeguards apply to `CatVars`.
#' Numeric columns are converted locally to factors, with a warning, only when
#' all observed values are finite whole-number codes and there are at most 10
#' distinct non-missing values. Other numeric inputs error: explicitly convert
#' the column to a factor first if categorical treatment is intended (for
#' example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values alone
#' do not establish categorical meaning. Factors, character columns, and logical
#' columns are accepted; more than 10 observed categories warn and continue.
#' Entirely missing columns produce unavailable statistical requests; unsupported types error. Caller data are unchanged,
#' and existing restrictions on the required number of groups still apply.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#'
#' @section Reading the plot:
#' * **Rows** show continuous outcomes.
#' * **Columns** show categorical grouping variables.
#' * **Color** shows the effect size when available, otherwise the p-value.
#' * **Shape and size** indicate the significance category. Check the subtitle for
#'   the adjustment used.
#' * **Missing cells**. A comparison can be skipped if too few complete observations
#'   remain, only one group remains or the outcome has no variation.
#' @seealso [PlotChiSqCovar()],
#'   [PlotMiningMatrix()]
PlotAnovaRelationshipsMatrix <- function(data,
    CatVars,
    ContVars,
    covariates = NULL,
    Relabel = TRUE,
    Parametric = TRUE,
    Ordinal = NULL,
    min_n = 4,
    eps = 1e-08,
    Data = lifecycle::deprecated(),
    fdr_scope = c("matrix", "per_outcome", "per_predictor"),
    IncludeTrendSymbol = FALSE,
    Covariates = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue",
    TreatOrdinalAs = "ByRole") {
  ordinal_mode <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
    c("ByRole", "Exclude"))
  .scidr_inference <- ScidrStartInference("PlotAnovaRelationshipsMatrix", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotAnovaRelationshipsMatrix(Data)", "PlotAnovaRelationshipsMatrix(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(Covariates)) {
    lifecycle::deprecate_warn("19.15.0", "PlotAnovaRelationshipsMatrix(Covariates)", "PlotAnovaRelationshipsMatrix(covariates)")
    covariates <- Covariates
  }
  Covariates <- covariates
  fdr_scope <- match.arg(fdr_scope)


  method <- if (isTRUE(Parametric)) "Anova" else "Kruskal"

  # Supplied names must exist. Intersecting them away silently shrank the matrix
  # and, for covariates, produced unadjusted tests reported as adjusted.
  CatVars <- ScidrValidateVariables(Data, CatVars, "CatVars")
  ContVars <- ScidrValidateVariables(Data, ContVars, "ContVars")
  if (ordinal_mode == "Exclude") {
    CatVars <- CatVars[!vapply(Data[CatVars], .IsOrdinal, logical(1))]
    ContVars <- ContVars[!vapply(Data[ContVars], .IsOrdinal, logical(1))]
  } else {
    Data <- .ScoreOrdinals(Data, ContVars)
  }
  Covariates <- ScidrValidateVariables(Data, Covariates, "covariates")

  Data <- ScidrPrepareCategorical(Data, CatVars, "CatVars")

  empty_return <- function() {
    empty <- data.frame()
    p0 <- ggplot2::ggplot(data.frame(x = 1, y = 1), ggplot2::aes(x, y)) +
      ggplot2::geom_blank() + ggplot2::theme_void()
    out <- list(
      Unadjusted = list(PvalTable = empty, plot = p0),
      FDRCorrected = list(PvalTable = empty, plot = p0),
      method = method, Relabel = Relabel, Covariates = Covariates
    )
    out$p <- out$Unadjusted
    out$p_fdr <- out$FDRCorrected
    out
  }

  if (length(CatVars) == 0 || length(ContVars) == 0) return(empty_return())

  # drop categorical vars with < 2 observed levels
  CatVars <- CatVars[vapply(CatVars, function(v) {
    x <- Data[[v]]
    x <- x[!is.na(x)]
    length(unique(x)) >= 2
  }, logical(1))]
  if (length(CatVars) == 0) return(empty_return())

  # continuous vars: must be numeric or coercible with enough non-NA + variance
  ContVars <- ContVars[vapply(ContVars, function(v) {
    x <- Data[[v]]
    if (!(is.numeric(x) || is.integer(x))) x <- suppressWarnings(as.numeric(as.character(x)))
    x <- x[is.finite(x)]
    if (length(x) < min_n) return(FALSE)
    vv <- stats::var(x, na.rm = TRUE)
    is.finite(vv) && vv > eps
  }, logical(1))]
  if (length(ContVars) == 0) return(empty_return())

  # covars: keep only non-constant and usable
  if (length(Covariates) > 0) {
    Covariates <- Covariates[vapply(Covariates, function(v) {
      z <- Data[[v]]
      z <- z[!is.na(z)]
      if (length(z) < min_n) return(FALSE)
      if (is.factor(z) || is.character(z)) return(length(unique(z)) >= 2)
      z2 <- suppressWarnings(as.numeric(as.character(z)))
      z2 <- z2[is.finite(z2)]
      if (length(z2) < min_n) return(FALSE)
      vv <- stats::var(z2, na.rm = TRUE)
      is.finite(vv) && vv > eps
    }, logical(1))]
  }

  vars_keep <- unique(c(CatVars, ContVars, Covariates))

  df0 <- Data %>%
    dplyr::select(dplyr::all_of(vars_keep)) %>%
    dplyr::mutate(.rowID = dplyr::row_number()) %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(CatVars),
        function(x) if (is.factor(x)) factor(as.character(x), levels = levels(x)) else factor(x)
      )
    )

  # Keep covars attached by rowID (avoid pivot mixing types)
  cov_df <- if (length(Covariates) > 0) {
    df0 %>% dplyr::select(.rowID, dplyr::all_of(Covariates))
  } else {
    df0 %>% dplyr::select(.rowID)
  }

  mData <- df0 %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(CatVars),
      names_to = "CategoricalVariable",
      values_to = "CategoricalValue"
    ) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(ContVars),
      names_to = "ContinuousVariable",
      values_to = "ContinuousValue"
    ) %>%
    dplyr::select(-dplyr::any_of(Covariates)) %>%
    dplyr::left_join(cov_df, by = ".rowID") %>%
    dplyr::mutate(
      CategoricalValue = as.factor(CategoricalValue),
      ContinuousVariable = as.factor(ContinuousVariable),
      ContinuousValue = if (is.numeric(ContinuousValue)) as.numeric(ContinuousValue) else
        suppressWarnings(as.numeric(as.character(ContinuousValue)))
    ) %>%
    tidyr::drop_na(CategoricalValue, ContinuousValue)

  if (length(Covariates) > 0) {
    mData <- tidyr::drop_na(mData, dplyr::all_of(Covariates))
  }

  if (nrow(mData) == 0) return(empty_return())

  # pair-level guards
  mData <- mData %>%
    dplyr::group_by(ContinuousVariable, CategoricalVariable) %>%
    dplyr::filter(
      dplyr::n() >= min_n,
      dplyr::n_distinct(CategoricalValue) > 1,
      dplyr::n_distinct(ContinuousValue) > 1,
      stats::sd(ContinuousValue, na.rm = TRUE) > eps
    ) %>%
    dplyr::ungroup()

  if (nrow(mData) == 0) return(empty_return())

  # In this additive model, entering the group last tests it after all covariates.
  fml <- ScidrRegressionFormula(c(Covariates, "CategoricalValue"), outcome = "ContinuousValue")

  safe_test_df <- function(df, keys) {
    WarnTest <- function(e) {
      warning("ANOVA branch failed for ", paste(unlist(keys), collapse = " vs "),
              ": ", conditionMessage(e), call. = FALSE)
      NULL
    }
    if (isTRUE(Parametric)) {
      fit <- tryCatch(ScidrObserveInference(stats::lm(fml, data = df)), error = WarnTest)
      if (is.null(fit)) return(NULL)
      rss <- sum(stats::resid(fit)^2)
      if (!is.finite(rss) || rss <= eps) return(NULL)
    }

    out <- tryCatch({
      if (isTRUE(Parametric)) {
        # rstatix rounds F and p. Keep its effect size, but use the fitted
        # model for inference before applying thresholds or FDR correction.
        df_Anova <- ScidrObserveInference(stats::anova(fit))
        if (!"CategoricalValue" %in% rownames(df_Anova)) return(NULL)
        df_Group <- ScidrObserveInference(rstatix::anova_test(df, fml))
        df_Group <- as.data.frame(df_Group)
        df_Group <- df_Group[df_Group$Effect == "CategoricalValue", , drop = FALSE]
        if (!nrow(df_Group)) return(NULL)
        df_Group$F <- df_Anova["CategoricalValue", "F value"]
        df_Group$p <- df_Anova["CategoricalValue", "Pr(>F)"]
        df_Group
      } else {
        ScidrObserveInference(rstatix::kruskal_test(df, fml))
      }
    }, error = WarnTest)

    if (is.null(out)) return(NULL)
    if (!isTRUE(Parametric)) {
      k <- dplyr::n_distinct(df$CategoricalValue)
      out$eta2_H <- (out$statistic - k + 1) / (nrow(df) - k)
    }
    as.data.frame(out)  # strip classes
  }

  stat.test <- mData %>%
    dplyr::group_by(ContinuousVariable, CategoricalVariable) %>%
    dplyr::group_modify(~{
      res <- safe_test_df(.x, .y)
      if (is.null(res)) return(tibble::tibble())
      tibble::as_tibble(res)
    }) %>%
    dplyr::ungroup()

  if (nrow(stat.test) == 0) return(empty_return())

  if (!("p" %in% names(stat.test)) && ("p.value" %in% names(stat.test))) {
    stat.test <- dplyr::rename(stat.test, p = p.value)
  }

  raw_stars <- ScidrPValueStars(
    stat.test$p, ns_label = "ns", IncludeTrendSymbol = IncludeTrendSymbol, Pthresh = Pthresh
  )
  # Outcomes are the continuous variables (ContVars) for "per_outcome".
  stat.test$p.adj <- ApplyFDRCorrection(
    stat.test$p,
    fdr_scope = fdr_scope,
    outcome_ids = stat.test$ContinuousVariable,
    predictor_ids = stat.test$CategoricalVariable
  )
  stat.test$p.adj.signif <- ScidrPValueStars(
    stat.test$p.adj, ns_label = "ns", IncludeTrendSymbol = IncludeTrendSymbol, Pthresh = Pthresh
  )

  stat.test$p.signif <- ScidrPValueStars(ScidrInferenceP(stat.test$p, stat.test$p.adj),
    ns_label = "ns", IncludeTrendSymbol = IncludeTrendSymbol, Pthresh = Pthresh)
  stat.test$SelectedPValue <- ScidrInferenceP(stat.test$p, stat.test$p.adj)
  stat.test$logp <- -log10(stat.test$SelectedPValue)
  stat.test$logp_FDR <- -log10(stat.test$p.adj)
  significance_levels <- if (IncludeTrendSymbol) {
    c("ns", "+", "*", "**", "***", "****")
  } else {
    c("ns", "*", "**", "***", "****")
  }
  stat.test$`p<.05` <- factor(stat.test$p.signif, levels = significance_levels)
  stat.test$p.adj.signif <- factor(stat.test$p.adj.signif, levels = significance_levels)

  # labels
  if (isTRUE(Relabel)) {
    Data <- ReplaceMissingLabels(Data)

    xlabels <- sjlabelled::get_label(Data[as.character(stat.test$CategoricalVariable)],
                                     def.value = stat.test$CategoricalVariable) %>%
      as.data.frame() %>%
      tibble::rownames_to_column()
    colnames(xlabels) <- c("Variable", "label")

    ylabels <- sjlabelled::get_label(Data[as.character(stat.test$ContinuousVariable)],
                                     def.value = stat.test$ContinuousVariable) %>%
      as.data.frame() %>%
      tibble::rownames_to_column()
    colnames(ylabels) <- c("Variable", "label")

    stat.test$XLabel <- xlabels$label
    stat.test$YLabel <- ylabels$label
  } else {
    stat.test$XLabel <- stat.test$CategoricalVariable
    stat.test$YLabel <- stat.test$ContinuousVariable
  }

  # ordering
  if (isTRUE(Relabel)) {
    stat.test$XLabel <- factor(stat.test$XLabel,
                               levels = sjlabelled::get_label(Data[as.character(CatVars)], def.value = CatVars))
    stat.test$YLabel <- factor(stat.test$YLabel,
                               levels = sjlabelled::get_label(Data[as.character(ContVars)], def.value = ContVars))
  } else {
    stat.test$XLabel <- factor(stat.test$XLabel, levels = CatVars)
    stat.test$YLabel <- factor(stat.test$YLabel, levels = ContVars)
  }

  stat.test$PlotText <- paste(
    "</br>Cat Var Label:", stat.test$XLabel,
    "</br>Cat Var:", stat.test$CategoricalVariable,
    "</br>Cont Var Label:", stat.test$YLabel,
    "</br>Cont Var:", stat.test$ContinuousVariable,
    "</br>P-Value:", stat.test$p, raw_stars,
    "</br>FDR P:", stat.test$p.adj, stat.test$p.adj.signif,
    if ("ges" %in% names(stat.test)) paste0("</br>GES:", stat.test$ges) else ""
  )

  stat.test <- stat.test %>%
    dplyr::mutate(Test = method) %>%
    as.data.frame()

  has_effect_size <- "ges" %in% names(stat.test)

  p <- ggplot2::ggplot(
    stat.test,
    ggplot2::aes(y = YLabel, x = XLabel, shape = `p<.05`, text = PlotText)
  ) +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.text.x = ggplot2::element_text(angle = 90),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank()
    ) +
    ggplot2::scale_shape_manual(values = c("ns" = 7, "+" = 3, "*" = 16, "**" = 17, "***" = 15, "****" = 18), drop = FALSE) +
    ggplot2::guides(size = "none") +
    ggplot2::labs(shape = "Significance", subtitle = if (PVar == "PValueFDR") ScidrAdjustedSignificanceSubtitle(fdr_scope) else "Significance: raw p-values (no multiple-comparison correction)") +
    ggplot2::xlab("") +
    ggplot2::ylab("")

  if (has_effect_size) {
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(size = as.numeric(`p<.05`), colour = .data[["ges"]])
      ) +
      ggplot2::scale_colour_gradient(
      low = "#c6dbef",   # light blue
      high = "#08306b",  # dark blue
      name = "Effect Size"
    )
  } else {
    selected_col <- if (PVar == "PValueFDR") "p.adj" else "p"
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(size = as.numeric(`p<.05`), colour = .data[[selected_col]])
      ) +
      scale_color_pvalue(name = if (PVar == "PValueFDR") "FDR-adjusted P-value" else "P-value")
  }

  p_FDR <- ggplot2::ggplot(
    stat.test,
    ggplot2::aes(y = YLabel, x = XLabel, shape = p.adj.signif, text = PlotText)
  ) +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.text.x = ggplot2::element_text(angle = 90),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank()
    ) +
    ggplot2::scale_shape_manual(values = c("ns" = 7, "+" = 3, "*" = 16, "**" = 17, "***" = 15, "****" = 18), drop = FALSE) +
    ggplot2::guides(size = "none") +
    ggplot2::labs(subtitle = ScidrAdjustedSignificanceSubtitle(fdr_scope)) +
    ggplot2::scale_size_ordinal(guide = "none") +
    ggplot2::xlab("") +
    ggplot2::ylab("")

  if (has_effect_size) {
    p_FDR <- p_FDR +
      ggplot2::geom_point(
        ggplot2::aes(size = p.adj.signif, colour = .data[["ges"]])
      ) +
      ggplot2::scale_colour_gradient(
      low = "#c6dbef",   # light blue
      high = "#08306b",  # dark blue
      name = "Effect Size"
    )
  } else {
    p_FDR <- p_FDR +
      ggplot2::geom_point(
        ggplot2::aes(size = p.adj.signif, colour = .data[["p.adj"]])
      ) +
      scale_color_pvalue(name = "FDR-adjusted P-value")
  }

  out <- list(
    Unadjusted = list(PvalTable = stat.test, plot = p),
    FDRCorrected = list(PvalTable = stat.test, plot = p_FDR),
    method = method, Relabel = Relabel, Covariates = Covariates
  )
  # Standardized p-value element aliases (old names kept)
  out$p <- out$Unadjusted
  out$p_fdr <- out$FDRCorrected
  out
}
