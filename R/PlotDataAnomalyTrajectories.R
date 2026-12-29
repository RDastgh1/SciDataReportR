#' Plot retained histories for longitudinal anomaly review
#'
#' Create ordinary ggplot objects without Plotly or a browser runtime. Highlighted
#' records are review candidates, not confirmed incorrect values. Full retained
#' histories are shown, with separate lines for strata.
#' @param AnomalyObj A result from [Anomaly_DetectLongitudinal()].
#' @param participants Optional vector of participant IDs. NULL selects participants
#'   represented by the top-ranked evaluated records (native flags first).
#' @param variables Optional character vector of retained model variable names.
#'   NULL uses all model variables.
#' @param top_n Positive integer limiting automatic selection to the first top_n
#'   unique candidate records, not the number of visits in each plotted history.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A named list of ggplot objects, one per participant and variable. No
#'   plots are saved. Names use participant IDs and codebook-derived labels.
#' @family data anomalies
#' @seealso [Anomaly_DetectLongitudinal()]
#' @export
#' @examples
#' \donttest{
#' df_Visits <- expand.grid(ID = 1:12, Visit = 0:3)
#' df_Visits$Pulse <- rep(65:76, 4) + c(
#'   rep(0, 12),
#'    1, -3,  4, 0, 2, -2, 3, 2, -3, 1,  0, -1,
#'   -1,  0,  3, 1, 0, -1, 4, 1,  0, 2, -2, -1,
#'    2,  0, -1, 3, 1,  2, 1, 3, -4, 2,  3,  2
#' )
#' df_Visits$Pulse[df_Visits$ID == 2 & df_Visits$Visit == 2] <- 150
#' fit <- Anomaly_DetectLongitudinal(df_Visits, "Pulse", "ID", "Visit",
#'   methods = "change")
#' subset(fit$Results, Flag)
#' Anomaly_PlotTrajectories(fit, participants = 2, top_n = sum(fit$Results$Flag))[[1]]
#' }
#' @param TopN Deprecated. Use `top_n`.
Anomaly_PlotTrajectories <- function(AnomalyObj, participants = NULL,
    variables = NULL, top_n = 10,
    TopN = lifecycle::deprecated()) {
  if (!missing(TopN)) {
    if (!missing(top_n)) stop("Supply only one of top_n and TopN.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "Anomaly_PlotTrajectories(TopN)", "Anomaly_PlotTrajectories(top_n)")
    top_n <- TopN
  }

  if (!inherits(AnomalyObj, "LongitudinalAnomalyResult")) stop("Provide a longitudinal anomaly result.")
  if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) || top_n < 1 || top_n != floor(top_n)) stop("top_n must be a positive integer.")
  if (is.null(variables)) variables <- AnomalyObj$Metadata$Variables
  if (!is.character(variables) || !length(variables) || anyNA(variables) || anyDuplicated(variables) || any(!variables %in% AnomalyObj$Metadata$Variables)) stop("variables must select retained model variables.")
  df_Data <- AnomalyObj$ReviewData
  id_var <- AnomalyObj$Metadata$IDVariable
  time_var <- AnomalyObj$Metadata$TimeVariable
  df_Results <- AnomalyObj$Results
  df_Results <- df_Results[df_Results$Status == "evaluated", , drop = FALSE]
  df_Results <- df_Results[order(!df_Results$Flag, df_Results$Rank, na.last = TRUE), , drop = FALSE]
  candidate_rows <- head(unique(df_Results$.Row), top_n)
  if (is.null(participants)) participants <- unique(df_Data[[id_var]][match(candidate_rows, df_Data$.Row)])
  if (anyNA(participants) || any(!participants %in% df_Data[[id_var]])) stop("participants must identify retained participants.")
  plots <- list()
  for (participant in unique(participants)) {
    df_History <- df_Data[!is.na(df_Data[[id_var]]) & df_Data[[id_var]] == participant & !is.na(df_Data[[time_var]]), , drop = FALSE]
    df_History <- df_History[order(df_History[[time_var]]), , drop = FALSE]
    vars_Strata <- AnomalyObj$Metadata$StrataVariables
    df_History$.Series <- if (length(vars_Strata)) as.character(interaction(df_History[vars_Strata], drop = TRUE)) else "History"
    df_History$.Review <- ifelse(df_History$.Row %in% candidate_rows, "Review record", "Other visit")
    for (variable in variables) {
      p <- ggplot2::ggplot(df_History, ggplot2::aes(x = .data[[time_var]], y = .data[[variable]], group = .data$.Series,
        text = FormatPlotTooltip(Measure = !!AnomalyObj$Metadata$Labels[[variable]],
          Participant = .data[[id_var]], Time = .data[[time_var]], Value = .data[[variable]],
          Status = .data$.Review))) +
        ggplot2::geom_line(na.rm = TRUE, color = "grey60") +
        ggplot2::geom_point(ggplot2::aes(color = .data$.Review), size = 2.5, na.rm = TRUE) +
        ggplot2::scale_color_manual(values = c("Review record" = "#D55E00", "Other visit" = "#0072B2"), name = NULL) +
        ggplot2::labs(x = unname(AnomalyObj$Metadata$Labels[time_var]),
          y = unname(AnomalyObj$Metadata$Labels[variable])) + ggplot2::theme_bw()
      plots[[paste(participant, AnomalyObj$Metadata$Labels[[variable]], sep = ": ")]] <- p
    }
  }
  plots
}
