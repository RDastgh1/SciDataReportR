#' Detect outliers using the Tukey IQR rule and visualize results
#'
#' Identify potential outliers in a numeric variable using the
#' Tukey interquartile range (IQR) rule (Tukey, 1977). It returns a tibble of the
#' detected outlier rows and a ggplot visualization showing the variable across
#' groups with outlier points highlighted.
#'
#' The outlier rule is defined as:
#'   \deqn{value < Q1 - 1.5 * IQR  \; \textrm{or} \;  value > Q3 + 1.5 * IQR}
#'
#' Outliers are visually highlighted using jittered points colored red, while the
#' boxplot remains uncolored to prevent creation of a separate outlier-only box.
#'
#' @param data A data frame or tibble containing the variable to evaluate.
#' @param Variable A string specifying the name of the numeric variable to test.
#'   Ordered measurements use level ranks (1, 2, 3, ...).
#' @param id_var Optional ID column. IDs appear in the outlier table and in
#'   point labels on hover when you use `plotly::ggplotly()`.
#' @param group Optional grouping column. Draw one boxplot per group.
#' @param iqr_scope Use `"overall"` to flag observations against the full sample,
#'   even when the plot is grouped. Use `"within_group"` to calculate separate
#'   limits for each group. Rows with a missing group are excluded in this mode.
#'
#' @return A list with two elements:
#'   \itemize{
#'     \item \code{outlierdf}: a tibble containing only rows flagged as outliers,
#'       including the ID (when requested), variable, group (when requested), and outlier flag.
#'     \item \code{p}: a ggplot2 object showing a boxplot and jittered points
#'       colored by outlier status.
#'   }
#'
#' @details
#' Red points fall outside the selected limits. The box and whiskers always
#' describe the observations in each group. A point beyond a whisker can be
#' inside the overall limits. Missing measurements are ignored. When the IQR
#' is zero, values different from the common quartile are flagged.
#'
#' @references
#' Tukey, J. W. (1977). \emph{Exploratory Data Analysis}. Addison-Wesley.
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' # Assign example IDs before filtering or sorting.
#' df_All$ParticipantID <- sprintf("P%03d", seq_len(nrow(df_All)))
#' Outliers <- IQROutliers(df_All, "Ferritin", id_var = "ParticipantID")
#' Outliers$outlierdf
#' Outliers$p
#' if (interactive() && requireNamespace("plotly", quietly = TRUE)) {
#'   plotly::ggplotly(Outliers$p, tooltip = "text")
#' }
#'
#' @param df \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param id \strong{Deprecated} (since 19.15.0). Use \code{id_var} instead.
#' @section Interactive visualization:
#' For a single returned ggplot named `p`, use `SciDataReportR::MakeInteractive(p)`
#' to inspect observed value, group and outlier flag.
#' Plotly supports zooming and inspection of individual marks.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export
#' @seealso [Winsorize()],
#'   [PlotContinuousDistributions()]
IQROutliers <- function(data,
    Variable,
    id_var = NULL,
    group = NULL,
    df = lifecycle::deprecated(),
    id = lifecycle::deprecated(),
    iqr_scope = c("overall", "within_group")) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(df)) {
    lifecycle::deprecate_warn("19.15.0", "IQROutliers(df)", "IQROutliers(data)")
    data <- df
  }
  if (!missing(data)) df <- data
  if (lifecycle::is_present(id)) {
    lifecycle::deprecate_warn("19.15.0", "IQROutliers(id)", "IQROutliers(id_var)")
    id_var <- id
  }
  id <- id_var


  if (!Variable %in% names(df)) stop("Variable not found in dataframe.")
  if (!is.null(id) && !id %in% names(df)) stop("ID column not found in dataframe.")
  if (!is.null(group) && !group %in% names(df)) stop("Group column not found in dataframe.")

  df <- .ScoreOrdinals(df, Variable)
  if (!is.numeric(df[[Variable]])) stop("Variable must be numeric.")

  iqr_scope <- match.arg(iqr_scope)
  within_group <- iqr_scope == "within_group"
  if (within_group && is.null(group)) stop("Supply group for within_group limits.")
  df <- dplyr::ungroup(df)
  if (within_group) df <- df[!is.na(df[[group]]), , drop = FALSE]
  df$.group_for_plot <- if (is.null(group)) factor(rep("All", nrow(df))) else factor(df[[group]])

  FlagOutliers <- function(values) {
    limits <- stats::quantile(values, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    margin <- 1.5 * diff(limits)
    values < limits[1] - margin | values > limits[2] + margin
  }
  if (within_group) {
    df <- df %>%
      dplyr::group_by(.data$.group_for_plot, .drop = TRUE) %>%
      dplyr::mutate(.iqr_outlier = FlagOutliers(.data[[Variable]])) %>%
      dplyr::ungroup()
  } else {
    df$.iqr_outlier <- FlagOutliers(df[[Variable]])
  }

  labels <- ScidrDisplayLabels(df, c(Variable, group))
  Escape <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  df$.iqr_text <- paste0(
    if (!is.null(id)) paste0("ID: ", Escape(df[[id]]), "<br>"),
    "<b>", Escape(labels[[Variable]]), ":</b> ", df[[Variable]],
    if (!is.null(group)) ScidrHoverField("Group", df$.group_for_plot) else "",
    "<br>Outlier: ", ifelse(df$.iqr_outlier, "Yes", "No")
  )
  scope_label <- if (within_group) "Outlier (within group)" else "Outlier (overall)"

  p_outlier <- ggplot2::ggplot(df, ggplot2::aes(
    y = .data[[Variable]], x = .data$.group_for_plot
  )) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.5) +
    ggplot2::geom_jitter(
      width = 0.1, height = 0, size = 2, alpha = 0.7,
      ggplot2::aes(color = .data$.iqr_outlier)
    ) +
    ggplot2::scale_color_manual(
      values = c("FALSE" = "black", "TRUE" = "red")
    ) +
    ggplot2::labs(
      y = labels[[Variable]],
      x = if (is.null(group)) "" else labels[[group]],
      color = scope_label
    ) +
    ggplot2::theme_minimal()
  # Map text only on the points. A per-row ID must not split the boxplots.
  p_outlier$layers[[2]]$mapping$text <- ggplot2::aes(text = .data$.iqr_text)$text

  out_df <- df %>%
    dplyr::filter(.data$.iqr_outlier) %>%
    dplyr::select(dplyr::all_of(c(id, Variable, group, ".iqr_outlier"))) %>%
    dplyr::rename(outlier = ".iqr_outlier")

  list(
    outlierdf = out_df,
    p = p_outlier
  )
}
