ScidrKaplanMeier <- function(data, time_var, event_vars, group_var, log_rank,
                             return_models, Relabel, call) {
  if (!requireNamespace("survival", quietly = TRUE) || !requireNamespace("gt", quietly = TRUE)) {
    stop("Kaplan-Meier analysis requires the survival and gt packages.")
  }
  ScidrCoxValidateFlag(return_models, "return_models")
  if (!is.data.frame(data)) stop("data must be a data frame.")
  vars_Fields <- c(time_var, event_vars, group_var)
  IsName <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!IsName(time_var) || !IsName(event_vars) || (!is.null(group_var) && !IsName(group_var)) ||
      anyDuplicated(vars_Fields) || !all(vars_Fields %in% names(data))) {
    stop("Supply one time variable, one event and optionally one group, using distinct column names.")
  }
  labels <- ScidrDisplayLabels(data, vars_Fields, Relabel)
  time <- data[[time_var]]
  if (!is.numeric(time) || any(!is.na(time) & (!is.finite(time) | time < 0))) {
    stop("Follow-up time must be numeric, finite and non-negative.")
  }
  event <- ScidrCoxPrepareEvent(data[[event_vars]], event_vars)
  grouped <- !is.null(group_var)
  group <- if (grouped) data[[group_var]] else rep("Overall", nrow(data))
  if (!is.factor(group) && !is.character(group) && !is.logical(group)) {
    stop("Use a factor, character or logical group_var. Convert numeric group codes to labelled factors first.")
  }
  df_Model <- data.frame(Time = time, Event = event$Value, Group = as.factor(group))
  included <- stats::complete.cases(df_Model)
  df_Model <- droplevels(df_Model[included, , drop = FALSE])
  if (!nrow(df_Model)) stop("No complete observations for Kaplan-Meier estimation.")
  groups <- levels(df_Model$Group)
  if (log_rank && length(groups) < 2L) stop("The log-rank test requires at least two observed groups.")
  formula <- if (length(groups) > 1L) {
    survival::Surv(Time, Event) ~ Group
  } else {
    survival::Surv(Time, Event) ~ 1
  }
  fit <- survival::survfit(formula, data = df_Model, conf.type = "log")
  df_Test <- NULL
  if (log_rank) {
    if (!any(df_Model$Event == 1)) stop("The log-rank test requires observed events.")
    test <- tryCatch(survival::survdiff(formula, data = df_Model, rho = 0),
      error = function(e) stop("Log-rank test unavailable. Check group overlap and events. ", conditionMessage(e)))
    df <- sum(test$exp > 0) - 1L
    if (df != length(groups) - 1L || !is.finite(test$chisq)) stop("Insufficient overlapping follow-up for a log-rank test.")
    df_Test <- data.frame(Test = "Log-rank", ChiSquare = unname(test$chisq),
      DF = df, PValue = stats::pchisq(test$chisq, df, lower.tail = FALSE))
  }
  counts <- if (is.null(fit$strata)) length(fit$time) else unname(fit$strata)
  df_Results <- tibble::tibble(
    Group = factor(rep(groups, counts), levels = groups), Time = fit$time,
    AtRisk = fit$n.risk, Events = fit$n.event, Censored = fit$n.censor,
    Estimate = fit$surv, ConfLow = fit$lower, ConfHigh = fit$upper
  )
  estimates <- summary(fit)$table
  if (is.null(dim(estimates))) estimates <- rbind(estimates)
  records <- unname(estimates[, "records"])
  events <- unname(estimates[, "events"])
  df_Summary <- tibble::tibble(Group = groups, N = records,
    Events = events, Censored = records - events,
    Median = unname(estimates[, "median"]), ConfLow = unname(estimates[, "0.95LCL"]),
    ConfHigh = unname(estimates[, "0.95UCL"]))
  group_label <- if (grouped) labels[[group_var]] else "Group"
  table <- gt::gt(df_Summary) %>%
    gt::cols_label(Group = group_label, Median = "Median", ConfLow = "Lower 95% CI",
      ConfHigh = "Upper 95% CI") %>%
    gt::tab_spanner(label = labels[[time_var]], columns = c("Median", "ConfLow", "ConfHigh")) %>%
    gt::sub_missing(missing_text = "Not reached")
  metadata <- list(Function = "Survival_Analyze", Call = call,
    PackageVersion = as.character(utils::packageVersion("SciDataReportR")),
    InputRows = nrow(data), ExcludedRows = which(!included),
    AnalysisSettings = list(Method = "kaplan_meier", TimeVar = time_var, EventVars = event_vars,
      GroupVar = group_var, LogRank = log_rank, ReturnModels = return_models),
    TimeLabel = labels[[time_var]], GroupLabel = group_label,
    Outcomes = data.frame(Outcome = event_vars, OutcomeLabel = labels[[event_vars]],
      ReferenceLevel = event$ReferenceLevel, EventLevel = event$EventLevel, Method = "survfit"))
  list(FormattedTable = table, Summary = df_Summary, Results = df_Results, LogRank = df_Test,
    ModelSummaries = if (return_models) fit else NULL, Metadata = metadata,
    Diagnostics = .DiagnosticTable(df_Summary[, c("Group", "N", "Events", "Censored")],
      input_rows = nrow(data), excluded = which(!included), tests = df_Test))
}

#' Plot survival curves or hazard ratios
#'
#' Plot a fitted [Survival_Analyze()] result without refitting. Each step
#' down represents an event. A tick marks a time with one or more censored
#' observations. Check `fit$Results$AtRisk` before interpreting a late drop.
#' A Cox forest plot shows the hazard ratio and its 95% confidence interval.
#'
#' @param fit Result of [Survival_Analyze()].
#' @param conf_int Show pointwise 95% confidence bands for Kaplan-Meier curves.
#' @param censor Show censoring marks on the curves.
#' @param show_log_rank Display the previously calculated log-rank p-value.
#' @param ... Additional arguments for [PlotForestFromTable()] for Cox models.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A ggplot object. The time axis and group legend use the labels
#'   attached to the data when the model was fit.
#' @examples
#' df_Lung <- survival::lung
#' df_Lung$event <- df_Lung$status == 2
#' df_Lung$sex <- factor(df_Lung$sex, levels = 1:2, labels = c("Male", "Female"))
#' attr(df_Lung$time, "label") <- "Follow-up (days)"
#' attr(df_Lung$sex, "label") <- "Sex"
#' km <- Survival_Analyze(df_Lung, "time", "event", method = "kaplan_meier",
#'   group_var = "sex", log_rank = TRUE)
#' Survival_Plot(km, show_log_rank = TRUE)
#' @seealso [Survival_Analyze()], [PlotForestFromTable()]
#' @export
Survival_Plot <- function(fit, conf_int = TRUE, censor = TRUE, show_log_rank = FALSE, ...) {
  if (!is.list(fit) || !is.data.frame(fit$Results) || is.null(fit$Metadata$AnalysisSettings)) {
    stop("Pass the result of Survival_Analyze().")
  }
  if (!identical(fit$Metadata$AnalysisSettings$Method, "kaplan_meier")) {
    if (!identical(fit$Metadata$Function, "Survival_Analyze") &&
        !identical(fit$Metadata$Function, "MakeCoxRegressionTable")) {
      stop("Pass the result of Survival_Analyze().")
    }
    if (!missing(conf_int) || !missing(censor) || !missing(show_log_rank)) {
      stop("conf_int, censor and show_log_rank apply to Kaplan-Meier curves.")
    }
    return(PlotForestFromTable(fit$Results, ...))
  }
  if (...length()) stop("Additional forest plot arguments apply only to Cox models.")
  ScidrCoxValidateFlag(conf_int, "conf_int")
  ScidrCoxValidateFlag(censor, "censor")
  ScidrCoxValidateFlag(show_log_rank, "show_log_rank")
  if (show_log_rank && is.null(fit$LogRank)) stop("Fit with log_rank = TRUE to display the test.")
  df_Curves <- fit$Results
  df_Start <- df_Curves[!duplicated(df_Curves$Group), , drop = FALSE]
  df_Start$Time <- 0
  df_Start$Estimate <- df_Start$ConfLow <- df_Start$ConfHigh <- 1
  df_Start$Censored <- df_Start$Events <- 0
  df_Curves <- dplyr::bind_rows(df_Start, df_Curves)
  df_Curves <- df_Curves[order(df_Curves$Group, df_Curves$Time), ]
  colors <- stats::setNames(SciDataPalette(nrow(df_Start)), as.character(df_Start$Group))
  p <- ggplot2::ggplot(df_Curves, ggplot2::aes(x = .data$Time, y = .data$Estimate,
    colour = .data$Group, group = .data$Group,
      text = FormatPlotTooltip(Group = .data$Group,
        Time = .data$Time,
        Estimate = .data$Estimate,
        Lower = .data$ConfLow,
        Upper = .data$ConfHigh,
        Censored = .data$Censored)))
  if (conf_int) {
    # Carry each interval to the next observation in the same group.
    df_Band <- dplyr::bind_rows(lapply(split(df_Curves, df_Curves$Group), function(df_Group) {
      i <- seq_len(nrow(df_Group))
      df_Steps <- df_Group[rep(i, each = 2L), ]
      df_Steps$Time <- as.vector(rbind(df_Group$Time, dplyr::lead(df_Group$Time,
        default = max(df_Group$Time))))
      df_Steps
    }))
    p <- p + ggplot2::geom_ribbon(data = df_Band, ggplot2::aes(
      ymin = .data$ConfLow, ymax = .data$ConfHigh, fill = .data$Group),
      colour = NA, alpha = 0.13, na.rm = TRUE, show.legend = FALSE) +
      ggplot2::scale_fill_manual(values = colors)
  }
  p <- p + ggplot2::geom_step(linewidth = 0.85)
  if (censor) {
    p <- p + ggplot2::geom_point(data = df_Curves[df_Curves$Censored > 0, ],
      shape = 3, size = 1.9, show.legend = FALSE)
  }
  if (show_log_rank) {
    p <- p + ggplot2::annotate("text", x = 0, y = 0.04, hjust = 0,
      label = if (fit$LogRank$PValue < 0.001) "Log-rank p < 0.001" else
        sprintf("Log-rank p = %.3f", fit$LogRank$PValue))
  }
  p + ggplot2::scale_colour_manual(values = colors) +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = scales::label_percent()) +
    ggplot2::labs(x = fit$Metadata$TimeLabel, y = "Event-free probability",
      colour = fit$Metadata$GroupLabel) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = if (is.null(fit$Metadata$AnalysisSettings$GroupVar)) "none" else "top")
}
