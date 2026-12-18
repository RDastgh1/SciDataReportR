
#' Create Summary Table
#'
#' Generate a descriptive summary table for specified variables in a dataset.
#'
#' @param data The dataset containing the variables of interest.
#' @param variables A character vector specifying the variables for which summary statistics will be calculated.
#' @param digits Number of decimal places to round the summary statistics.
#' @param Relabel Logical, indicating whether to use variable labels as column headers.
#' @param TreatOrdinalAs How ordinal variables are handled. This numeric
#' descriptive table accepts `"Continuous"` or `"Exclude"`.
#' @param Ordinal Deprecated logical compatibility option; use
#' `TreatOrdinalAs` instead.
#' @param ScrollBoxHeight Height of the scroll box for displaying the table.
#' @param Output Return a formatted HTML table (`"html"`) or a plain data frame (`"data"`).
#' @param SkewnessThreshold,KurtosisThreshold Absolute values above these thresholds are flagged.
#'   Kurtosis is excess kurtosis from `summarytools::descr()`, with 0 as the normal reference.
#' @param MissingThreshold Valid percentages below this value are flagged.
#' @return A formatted HTML table, or a base data frame with one row per variable,
#'   rounded statistics, display labels, and logical diagnostic flags.
#' @importFrom magrittr %>%
#' @importFrom dplyr select mutate if_else
#' @importFrom tibble rownames_to_column
#' @importFrom sjlabelled get_label set_label
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#' @param numdecimals \strong{Deprecated} (since 19.15.0). Use \code{digits} instead.
#' @examples
#' \donttest{
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' df_Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' # Distribution diagnostics for six biomarkers
#' summary_table <- CreateSummaryTable(
#'   data = df_Labelled,
#'   variables = c("AXL", "Adiponectin", "Ferritin", "MMP7", "tau", "p_tau"),
#'   digits = 2,
#'   ScrollBoxHeight = "320px"
#' )
#'
#' df_Summary <- CreateSummaryTable(
#'   data = df_Labelled, variables = c("AXL", "Ferritin"), Output = "data"
#' )
#'
#' # `browsable()` is what renders the HTML on this page; printing suffices
#' # in Quarto or R Markdown
#' htmltools::browsable(htmltools::HTML(as.character(summary_table)))
#' }
#' @export


CreateSummaryTable <- function(data,
    variables = NULL,
    digits = 2,
    Relabel = TRUE,
    Ordinal = lifecycle::deprecated(),
    TreatOrdinalAs = "Categorical",
    ScrollBoxHeight = "700px",
    Data = lifecycle::deprecated(),
    Variables = lifecycle::deprecated(),
    numdecimals = lifecycle::deprecated(),
    Output = c("html", "data"),
    SkewnessThreshold = 10,
    KurtosisThreshold = 10,
    MissingThreshold = 70) {
  Output <- match.arg(Output)
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "CreateSummaryTable(Data)", "CreateSummaryTable(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(Variables)) {
    lifecycle::deprecate_warn("19.15.0", "CreateSummaryTable(Variables)", "CreateSummaryTable(variables)")
    variables <- Variables
  }
  Variables <- variables
  if (lifecycle::is_present(numdecimals)) {
    lifecycle::deprecate_warn("19.15.0", "CreateSummaryTable(numdecimals)", "CreateSummaryTable(digits)")
    digits <- numdecimals
  }
  numdecimals <- digits

  if (lifecycle::is_present(Ordinal)) {
    lifecycle::deprecate_warn("20.20.0", "CreateSummaryTable(Ordinal)", "CreateSummaryTable(TreatOrdinalAs)")
    TreatOrdinalAs <- if (isTRUE(Ordinal)) "Continuous" else "Exclude"
  }
  TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous", "Both", "Exclude"))
  if (is.null(Variables)) Variables <- names(Data)
  ordinal <- ConvertOrdinalToNumeric(
    Data, Variables, TreatOrdinalAs = TreatOrdinalAs,
    Relabel = Relabel, ReturnMetadata = TRUE
  )
  if (length(ordinal$ordinal_variables) && TreatOrdinalAs %in% c("Categorical", "Both")) {
    stop("CreateSummaryTable() is numeric-only; use TreatOrdinalAs = 'Continuous' or 'Exclude'. Use MakeTable1() for categorical or both ordinal summaries.", call. = FALSE)
  }

  for (pkg in c("summarytools", if (Output == "html") "kableExtra")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(
        "Package '", pkg, "' is required by CreateSummaryTable(). ",
        "Install it with install.packages('", pkg, "')."
      )
    }
  }

  suppressWarnings({
    Data <- dplyr::select(ordinal$data, dplyr::all_of(ordinal$variables))
    Variables <- ordinal$variables

    # Only statistics are needed. Parsing the caller can re-evaluate the pipe.
    d <- summarytools::descr(Data, skip_parse = TRUE)
    statVars <- c("Mean", "Std.Dev", "Median", "IQR", "Min", "Max", "Skewness", "Kurtosis", "N.Valid", "Pct.Valid")
    d2 <- as.data.frame(t(as.data.frame(d)))
    d2 <- dplyr::select(d2, dplyr::all_of(statVars))
    d2 <- d2[Variables, ]
    d2[statVars] <- lapply(d2[statVars], round, numdecimals)

    if (Output == "data") {
      df_Summary <- data.frame(
        Variable = Variables,
        Label = if (Relabel) unname(ScidrDisplayLabels(Data, Variables, TRUE)) else Variables,
        N = d2$N.Valid, PctValid = d2$Pct.Valid,
        Mean = d2$Mean, SD = d2$Std.Dev, Median = d2$Median,
        IQR = d2$IQR, Min = d2$Min, Max = d2$Max,
        Skewness = d2$Skewness, Kurtosis = d2$Kurtosis,
        FlagSkewness = abs(d2$Skewness) > SkewnessThreshold,
        FlagKurtosis = abs(d2$Kurtosis) > KurtosisThreshold,
        FlagIQR = abs(d2$IQR / d2$Std.Dev / 1.34 - 1) > 0.5,
        FlagMissing = d2$Pct.Valid < MissingThreshold,
        row.names = NULL
      )
      return(df_Summary)
    }

    if (Relabel) {
      labels <- ScidrDisplayLabels(Data, Variables, Relabel) %>%
        as.data.frame() %>% tibble::rownames_to_column()
      colnames(labels) <- c("Variable", "label")
      d2$label <- labels$label
      d2 <- dplyr::select(d2, label, dplyr::all_of(statVars))
    }

    SummaryTable <- d2 %>%
      tibble::rownames_to_column("Variable") %>%
      dplyr::mutate(
        Skewness = kableExtra::cell_spec(
          round(Skewness, numdecimals), "html",
          background = dplyr::if_else(abs(Skewness) > SkewnessThreshold, "yellow", "", missing = "grey")
        ),
        Kurtosis = kableExtra::cell_spec(
          round(Kurtosis, numdecimals), "html",
          background = dplyr::if_else(abs(Kurtosis) > KurtosisThreshold, "yellow", "", missing = "grey")
        ),
        IQR = kableExtra::cell_spec(
          round(IQR, numdecimals), "html",
          background = dplyr::if_else(abs((IQR/Std.Dev/1.34) - 1) > 0.5, "yellow", "", missing = "grey")
        ),
        Pct.Valid = kableExtra::cell_spec(
          round(Pct.Valid, numdecimals), "html",
          background = dplyr::if_else(Pct.Valid < MissingThreshold, "red", "", missing = "grey")
        )
      ) %>%
      kableExtra::kable(
        format = "html", escape = FALSE, digits = numdecimals,
        row.names = TRUE,
        caption = if (SkewnessThreshold == 10 && KurtosisThreshold == 10) {
          paste0("Descriptive Summary Table. IQR, Skewness, and Kurtosis are highlighted in yellow if they are indicative of a non-normal distribution. Pct.Valid is highlighted in red if over ", 100 - MissingThreshold, "% of data is missing")
        } else {
          paste0("Descriptive Summary Table. IQR is highlighted in yellow if |IQR/SD/1.34 - 1| > 0.5; Skewness and Kurtosis are highlighted if their absolute values exceed ", SkewnessThreshold, " and ", KurtosisThreshold, ", respectively. Pct.Valid is highlighted in red if over ", 100 - MissingThreshold, "% of data is missing")
        }
      ) %>%
      kableExtra::kable_styling(
        bootstrap_options = c("striped", "hover", "condensed", "responsive")
      ) %>%
      kableExtra::scroll_box(width = "100%", height = ScrollBoxHeight)
  })

  return(SummaryTable)
}
