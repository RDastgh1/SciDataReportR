#' Compare two groups across several variables
#'
#' Plot p-values or effect sizes from [MakeComparisonTable()]. On a signed axis,
#' positive values indicate higher values or ranks in the second group. Shape shows the
#' selected p-value category. Color shows the variable category if supplied, or the
#' BH-adjusted p-value category. Set `PVar = "PValueFDR"` for BH-adjusted log axes, shapes and labels.
#'
#' The default x-axis shows signed -log10(p). Use `x_axis = "logp"`
#' to include categorical tests. For an overall comparison across three
#' or more groups, use [PlotPValueComparisons()].
#'
#' @param continuity_correction Apply Yates' correction to two-by-two
#'   chi-squared p-values (default `FALSE`). This does not affect Cramer's V
#'   or Fisher's exact test. Use the same setting when comparing functions.
#' @param TreatOrdinalAs Use ordered levels as groups for outcomes by default.
#'   Use `"Continuous"` to analyze their ranks (1, 2, 3, ...), or `"Both"`
#'   to return separate categorical and rank results.
#' @param data A data frame or a saved two-group [MakeComparisonTable()]
#'   result. A saved comparison supplies the group order, tests, effect sizes
#'   and adjusted p-values. Use `variables` to plot a subset.
#' @param variables character vector of variables to analyze
#' @param VariableCategories A codebook with a `Variable` column, a vector named
#'   by variable, or a vector in the same order as the requested variables.
#' @param CategoryColumn Column in the codebook used to color the points.
#'   Defaults to `"Category"`. Use `"Subcategory"` for the biomarker examples.
#' @param impClust,normalClust Select the two groups in raw data. Factors keep
#'   their level order. For character groups the order is `normalClust`, then
#'   `impClust`. Omit both arguments when plotting a saved comparison.
#' @param group_var column name in `Data` holding the group labels
#' @param max_missing drop vars with > this fraction missing (default 0.80)
#' @param max_levels drop factors with > this many levels (default 10)
#' @param label_q Deprecated. Use `Pthresh` and choose the p-value column with `PVar`.
#' @param x_axis one of c("signed_logp","signed_effect","effect","logp")
#' @param sort_by one of c("q","p","effect","signed_logp","signed_effect","none")
#' @param mct_args Additional arguments for [MakeComparisonTable()] with raw
#'   data, such as `list(covariates = "age")`. Include the covariates in
#'   `data`. Only list the outcomes in `variables`.
#' @param palette Optional paletteer palette string for category colors. When
#'   `NULL` (the default), the SciDataReportR palette is used. Passing a
#'   paletteer string such as `"pals::alphabet"` still works as before.
#' @param point_size numeric constant for point size (default 3.5)
#'
#' @section Missing results:
#' The plot omits rows without a finite value for the selected axis or
#' p-value. Look in `Results` and `Metadata$Failed` for unavailable tests.
#' `Metadata$Adjustment` gives the original correction and family sizes.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A list with the plot, table, pvaltable, data_used, Results and
#'   Metadata. For saved comparisons `data_used` is NULL. Use `$Results` for
#'   the original estimates and p-values. Outcomes without a direction are
#'   omitted from signed axes. Use `x_axis = "logp"` to include them.
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#' @param GroupVar \strong{Deprecated} (since 19.15.0). Use \code{group_var} instead.
#'
#' @references
#' Group comparisons use `MakeComparisonTable()`, which builds its summary
#' table with `gtsummary`.
#'
#' Sjoberg D, Whiting K, Curry M, Lavery J, Larmarange J (2021).
#' Reproducible Summary Tables with the gtsummary Package. The R Journal,
#' 13(1), 570-580. \doi{10.32614/RJ-2021-053}
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Biomarkers <- c("Ferritin", "Leptin", "Insulin", "IL_6", "IL_8", "MMP7")
#' comparison <- MakeComparisonTable(df_All, "Diagnosis", vars_Biomarkers)
#' result <- Plot2GroupStats(
#'   comparison, x_axis = "signed_effect", PVar = "PValueFDR",
#'   VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory"
#' )
#' result$plot
#' result$pvaltable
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
#' @export
#' @import dplyr ggplot2 gtsummary
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [PlotPValueComparisons()],
#'   [MakeComparisonTable()]
#' @param missing_threshold Deprecated. Use `max_missing`.
Plot2GroupStats <- function(data,
    variables = NULL,
    VariableCategories = NULL,
    impClust,
    normalClust,
    group_var,
    max_missing = 0.8,
    max_levels = 10,
    label_q = lifecycle::deprecated(),
    x_axis = c("signed_logp", "signed_effect", "effect", "logp"),
    sort_by = c("q", "p", "effect", "signed_logp", "signed_effect", "none"),
    mct_args = list(),
    palette = NULL,
    point_size = 3.5,
    Data = lifecycle::deprecated(),
    Variables = lifecycle::deprecated(),
    GroupVar = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue",
    missing_threshold = lifecycle::deprecated(),
    TreatOrdinalAs = "Categorical",
    continuity_correction = FALSE,
    CategoryColumn = "Category") {
  if (!is.logical(continuity_correction) || length(continuity_correction) != 1L || is.na(continuity_correction)) {
    stop("continuity_correction must be TRUE or FALSE.")
  }
  if (!missing(missing_threshold)) {
    if (!missing(max_missing)) stop("Supply only one of max_missing and missing_threshold.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "Plot2GroupStats(missing_threshold)", "Plot2GroupStats(max_missing)")
    max_missing <- missing_threshold
  }
  .ValidateProportion(max_missing, "max_missing", allow_zero = TRUE)


  if (lifecycle::is_present(label_q)) {
    if (!missing(Pthresh)) stop("Supply only one of Pthresh and label_q.")
    lifecycle::deprecate_warn("23.0.0", "Plot2GroupStats(label_q)", "Plot2GroupStats(Pthresh)")
    Pthresh <- label_q
  }
  .scidr_inference <- ScidrStartInference("Plot2GroupStats", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "Plot2GroupStats(Data)", "Plot2GroupStats(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "Plot2GroupStats(Variables)", "Plot2GroupStats(variables)")
    variables <- Variables
  }
  if (!missing(variables)) Variables <- variables
  if (lifecycle::is_present(GroupVar)) {
    lifecycle::deprecate_warn("19.15.0", "Plot2GroupStats(GroupVar)", "Plot2GroupStats(group_var)")
    group_var <- GroupVar
  }
  if (!missing(group_var)) GroupVar <- group_var

  x_axis  <- match.arg(x_axis)
  sort_by <- match.arg(sort_by)

  # ---- checks ---------------------------------------------------------------
  saved <- inherits(Data, "gtsummary")
  if (saved) {
    if (length(mct_args) || any(c("max_missing", "max_levels", "missing_threshold", "TreatOrdinalAs", "continuity_correction") %in%
        names(.scidr_inference$Call))) stop("Supply raw data to change the analysis or filters.")
    MCT <- Data
    tData <- NULL
    if (!missing(group_var) && !identical(group_var, MCT$Metadata$Arguments$group_var)) {
      stop("group_var differs from the saved comparison.")
    }
  } else {
    stopifnot(is.data.frame(Data), is.character(Variables), length(Variables) >= 1)
    if (!GroupVar %in% names(Data)) stop("`GroupVar` not found in `Data`.")
    miss <- setdiff(Variables, names(Data))
    if (length(miss)) stop("Variables not in `Data`: ", paste(miss, collapse = ", "))

    # ---- working data ---------------------------------------------------------
    Data <- ScidrPrepareCategorical(Data, GroupVar, "group_var")
    if (!length(stats::na.omit(Data[[GroupVar]]))) return(ScidrFailRequestedInference("Plot2GroupStats",
      "Grouping variable has no observed non-missing levels.", GroupVar))

    if (missing(normalClust) || missing(impClust) || identical(impClust, normalClust)) {
      stop("For raw data, specify two different groups with normalClust and impClust.")
    }
    if (!is.null(mct_args$TreatOrdinalAs)) {
      if (!missing(TreatOrdinalAs) && !identical(mct_args$TreatOrdinalAs, TreatOrdinalAs)) {
        stop("Supply only one value of TreatOrdinalAs.")
      }
      TreatOrdinalAs <- mct_args$TreatOrdinalAs
    }
    TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous", "Both"))
    covariates <- unique(c(mct_args[["covariates"]], mct_args[["Covariates"]]))
    vars_Extras <- unique(c(covariates, mct_args$id_var))
    if (any(c("data", "variables", "group_var", "DataFrame", "Variables", "CompVariable") %in% names(mct_args))) {
      stop("Supply data, variables and group_var directly, outside mct_args.")
    }
    tData <- Data
    if (TreatOrdinalAs == "Continuous") tData <- .ScoreOrdinals(tData, Variables)
    if (GroupVar %in% c(Variables, vars_Extras)) stop("Exclude the group column from outcomes and covariates.")
    selected <- c(normalClust, impClust)
    tData <- tData[tData[[GroupVar]] %in% selected, unique(c(GroupVar, Variables, vars_Extras)), drop = FALSE]
    if (!all(selected %in% tData[[GroupVar]])) {
      stop("After filtering, one of the groups is missing. Check impClust and normalClust.")
    }
    group <- tData[[GroupVar]]
    tData[[GroupVar]] <- if (is.factor(group)) droplevels(group) else factor(group, levels = selected)
    tData <- tData %>% dplyr::mutate(dplyr::across(dplyr::where(is.character), factor))
    tData <- .RestoreComparisonLabels(tData, data)

    # ---- pruning --------------------------------------------------------------
    miss_prop <- colMeans(is.na(tData))
    drop_missing <- setdiff(names(miss_prop[miss_prop > max_missing]), c(GroupVar, vars_Extras))
    if (length(drop_missing)) tData <- dplyr::select(tData, -dplyr::all_of(drop_missing))

    fac_levels <- vapply(tData, function(x) if (is.factor(x)) nlevels(x) else NA_integer_, 1L)
    drop_low  <- names(fac_levels[!is.na(fac_levels) & fac_levels < 2])
    drop_high <- names(fac_levels[!is.na(fac_levels) & fac_levels > max_levels])
    tData <- dplyr::select(tData, -dplyr::all_of(setdiff(c(drop_low, drop_high), c(GroupVar, vars_Extras))))

    num_sd <- vapply(tData, function(x) if (is.numeric(x)) stats::sd(x, na.rm = TRUE) else NA_real_, 1.0)
    # Only numeric variables have a meaningful SD check. Keeping factors here is
    # necessary both for categorical predictors and for categorical covariates
    # passed through to MakeComparisonTable().
    drop_nzv <- names(num_sd[!is.na(num_sd) & num_sd == 0])
    tData <- dplyr::select(tData, -dplyr::all_of(setdiff(drop_nzv, c(GroupVar, vars_Extras))))

    vars_in <- setdiff(names(tData), c(GroupVar, vars_Extras))
    for (var in setdiff(Variables, vars_in)) {
      reason <- if (var %in% drop_missing) "Too much missing data" else if (var %in% drop_high) "Too many levels" else "No variation"
      ScidrRecordInferenceFailure(var, GroupVar, reason, sum(!is.na(Data[[var]]) & Data[[GroupVar]] %in% selected), "filtering")
    }
    if (length(vars_in) == 0) return(ScidrEmptyLegacyInference("Plot2GroupStats"))

    # ---- MakeComparisonTable --------------------------------------------------
    mct_defaults <- list(
      data      = tData,
      variables = vars_in,
      group_var = GroupVar,
      TreatOrdinalAs = TreatOrdinalAs,
      value_digits = 2,
      p_digits  = 3
    )
    if (!missing(continuity_correction) && "continuity_correction" %in% names(mct_args)) {
      stop("Supply continuity_correction only once.")
    }
    mct_defaults$continuity_correction <- continuity_correction
    mct_defaults$AddEffectSize <- TRUE
    mct_defaults$suppress_warnings <- TRUE
    mct_call <- utils::modifyList(mct_defaults, mct_args, keep.null = TRUE)
    MCT <- do.call(MakeComparisonTable, mct_call)
    # Preserve the historical data_used column name when it is available.
    if (!"GroupVar" %in% names(tData)) names(tData)[names(tData) == GroupVar] <- "GroupVar"
  }

  display_source <- .ComparisonPlotData(MCT, if (saved) variables,
    signed = startsWith(x_axis, "signed"), effect = grepl("effect", x_axis), two_groups = TRUE)
  if (saved && ((!missing(impClust) && impClust != display_source$Groups[2]) ||
                (!missing(normalClust) && normalClust != display_source$Groups[1]))) {
    stop("Group labels must follow the saved factor order.")
  }
  group_one <- display_source$Groups[1]
  group_two <- display_source$Groups[2]
  df_Main <- display_source$Results
  if (is.null(variables)) Variables <- df_Main$Outcome
  pvaltable <- tibble::tibble(
    variable = df_Main$Outcome, label = df_Main$OutcomeLabel, p.value = df_Main$PValue,
    q.value = df_Main$PValueFDR, effect_size = df_Main$effect_size, es_method = df_Main$ES_Method,
    effect_abs = df_Main$effect_size, effect_sign = sign(df_Main$signed_effect_size),
    signed_es = df_Main$signed_effect_size)
  pvaltable$SelectedP <- df_Main[[PVar]]
  pvaltable$logp <- -log10(pmax(pvaltable$SelectedP, .Machine$double.xmin))
  pvaltable$signed_logp <- pvaltable$logp * pvaltable$effect_sign

  # `right = TRUE` makes each break an inclusive upper bound, so the labels read
  # "<=" to match the cut points actually applied (package-wide star convention).
  brks_p <- c(-Inf, 0.001, 0.01, 0.05, Inf); labs_p <- c("p<=0.001","p<=0.01","p<=0.05","ns")
  pvaltable$SigP <- cut(pvaltable$SelectedP, breaks = brks_p, labels = labs_p, right = TRUE)

  brks_q <- c(-Inf, 0.001, 0.01, 0.05, Inf); labs_q <- c("q<=0.001","q<=0.01","q<=0.05","ns")
  pvaltable$SigQ <- cut(pvaltable$q.value, breaks = brks_q, labels = labs_q, right = TRUE)

  vars_present <- as.character(pvaltable$variable)
  cat_vec <- ScidrVariableCategories(VariableCategories, CategoryColumn, Variables, vars_present)
  pvaltable$Category <- unname(cat_vec)

  pvaltable$display_label <- make.unique(pvaltable$label, sep = " ")
  if (startsWith(x_axis, "signed")) {
    pvaltable <- pvaltable[!is.na(pvaltable$signed_es), , drop = FALSE]
  }

  order_key <- switch(
    sort_by,
    q             = pvaltable$q.value,
    p             = pvaltable$p.value,
    effect        = -pvaltable$effect_abs,
    signed_logp   = -pvaltable$signed_logp,
    signed_effect = -pvaltable$signed_es,
    none          = seq_len(nrow(pvaltable))
  )
  ord <- order(order_key, na.last = TRUE)
  pvaltable <- pvaltable[ord, , drop = FALSE]
  pvaltable$display_label <- factor(
    pvaltable$display_label, levels = rev(unique(pvaltable$display_label)))

  x_map <- switch(
    x_axis,
    signed_logp   = list(var = "signed_logp",  lab = "Signed -log10(p)", signed = TRUE),
    signed_effect = list(var = "signed_es",    lab = "Signed effect size", signed = TRUE),
    effect        = list(var = "effect_abs",   lab = "absolute effect size",                                      signed = FALSE),
    logp          = list(var = "logp",         lab = "-log10(p)",                                                 signed = FALSE)
  )
  if (PVar != "PValue") x_map$lab <- sub("log10(p)", "log10(BH-adjusted p)", x_map$lab, fixed = TRUE)
  pvaltable$xvar <- pvaltable[[x_map$var]]
  pvaltable <- pvaltable[is.finite(pvaltable$xvar) & is.finite(pvaltable$SelectedP), , drop = FALSE]

  label_p <- if (PVar == "PValue") pvaltable$p.value else pvaltable$q.value
  label_df <- pvaltable[!is.na(label_p) & label_p < Pthresh, , drop = FALSE]

  # ---- plot (stable point size; silent) ------------------------------------
  use_categories <- any(!is.na(pvaltable$Category))
  aes_color <- if (use_categories) ggplot2::aes(color = Category) else ggplot2::aes(color = SigQ)

  p <- ggplot2::ggplot(
    pvaltable,
    ggplot2::aes(x = .data$xvar, y = .data$display_label, shape = .data$SigP,
      text = FormatPlotTooltip(Variable = .data$display_label,
        Contrast = paste(group_two, "minus", group_one),
        Effect = .data$signed_es,
        p = .data$p.value,
        q = .data$q.value))
  ) +
    aes_color +
    { if (isTRUE(x_map$signed)) ggplot2::annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf, alpha = 0.08) else NULL } +
    { if (isTRUE(x_map$signed)) ggplot2::geom_vline(xintercept = 0) else NULL } +
    ggplot2::geom_point(size = point_size) +
    ggplot2::scale_y_discrete(drop = FALSE) +
    ggplot2::scale_shape_manual(
      name   = if (PVar == "PValue") "Significance (p)" else "BH-adjusted p",
      values = c("p<=0.001" = 17, "p<=0.01" = 15, "p<=0.05" = 16, "ns" = 1)
    ) +
    ggplot2::xlab(if (x_map$signed) paste0(x_map$lab, " (", group_two, " minus ", group_one, ")") else x_map$lab) +
    ggplot2::ylab(NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 1))

  # Dynamic category palette via paletteer (default pals::alphabet); robust fallback
  if (use_categories) {
    ucat <- sort(unique(pvaltable$Category), na.last = NA)
    n_cat <- length(ucat)
    cols <- NULL

    if (!is.null(palette) && requireNamespace("paletteer", quietly = TRUE)) {
      cols <- tryCatch(
        as.character(paletteer::paletteer_d(palette, n = n_cat)),
        error = function(e) NULL
      )
    }
    if (is.null(cols) || length(cols) < n_cat) {
      cols <- ScidrCategoryColors(ucat, VariableCategories, CategoryColumn)
    }
    names(cols) <- ucat
    p <- p + ggplot2::scale_color_manual(name = "Category", values = cols, drop = FALSE)
  }

  if (nrow(label_df) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        data = label_df, ggplot2::aes(label = .data$display_label),
        max.overlaps = 30, min.segment.length = 0
      )
    } else {
      p <- p + ggplot2::geom_text(
        data = label_df, ggplot2::aes(label = .data$display_label),
        hjust = -0.05, size = 3
      )
    }
  }

  list(
    plot      = p,
    table     = MCT,
    pvaltable = pvaltable,
    data_used = if (!saved) dplyr::as_tibble(tData)
  )
}
