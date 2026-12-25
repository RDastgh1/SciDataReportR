
#' Create Summary Table
#'
#' Summarize numeric variables and flag potential problems with missingness or
#' distribution shape. Use the default HTML table in a report or set `Output =
#' "data"` to filter the statistics and flags in R.
#'
#' @param data The dataset containing the variables of interest.
#' @param variables A character vector specifying the variables for which summary statistics will be calculated.
#' @param digits Number of decimal places to round the summary statistics.
#' @param Relabel Logical, indicating whether to use variable labels as column headers.
#' @param TreatOrdinalAs How ordinal variables are handled. This numeric
#' descriptive table accepts `"Continuous"` or `"Exclude"`.
#' @param Ordinal TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered factors.
#' @param ScrollBoxHeight Height of the scroll box for displaying the table.
#' @param Output Return a formatted HTML table (`"html"`) or a plain data frame (`"data"`).
#' @param SkewnessThreshold,KurtosisThreshold Absolute values above these thresholds are flagged.
#'   Kurtosis is excess kurtosis from `summarytools::descr()`, with 0 as the normal reference.
#' @param max_missing Flag a variable when the proportion missing exceeds this value.
#'   For example, 0.30 flags more than 30% missing. Rounding does not affect the flag.
#'
#' @return A formatted HTML table, or a base data frame with one row per variable,
#'   rounded statistics, display labels, and logical diagnostic flags.
#' @importFrom magrittr %>%
#' @importFrom dplyr select mutate if_else
#' @importFrom tibble rownames_to_column
#' @importFrom sjlabelled get_label set_label
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param Variables \strong{Deprecated} (since 19.15.0). Use \code{variables} instead.
#' @param numdecimals \strong{Deprecated} (since 19.15.0). Use \code{digits} instead.
#'
#' @references
#' `summarytools::descr()` calculates the descriptive statistics.
#' `kableExtra` formats the HTML table.
#'
#' Comtois D (2026). summarytools: Tools to Quickly and Neatly Summarize
#' Data. R package version 1.1.5. \doi{10.32614/CRAN.package.summarytools}
#'
#' Zhu H (2024). kableExtra: Construct Complex Table with 'kable' and Pipe
#' Syntax. R package version 1.4.0. \doi{10.32614/CRAN.package.kableExtra}
#'
#' @examples
#' library(dplyr)
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' df_Summary <- CreateSummaryTable(
#'   data = df_All, variables = c("AXL", "Adiponectin", "tau"),
#'   Output = "data"
#' )
#' df_Summary %>% dplyr::select(Variable, N, PctValid, FlagMissing)
#'
#' @export
#' @seealso [CreateStatisticsTable()],
#'   [MakeTable1()],
#'   [MakeComparisonTable()],
#'   [PlotCategoricalDistributions()]


#' @param MissingThreshold Deprecated. Use `max_missing` (proportion missing). The old value is the percentage valid.
CreateSummaryTable <- function(data,
    variables = NULL,
    digits = 2,
    Relabel = TRUE,
    Ordinal = NULL,
    TreatOrdinalAs = "Continuous",
    ScrollBoxHeight = "700px",
    Data = lifecycle::deprecated(),
    Variables = lifecycle::deprecated(),
    numdecimals = lifecycle::deprecated(),
    Output = c("html", "data"),
    SkewnessThreshold = 10,
    KurtosisThreshold = 10,
    MissingThreshold = lifecycle::deprecated(),
    max_missing = 0.30) {
  if (!missing(MissingThreshold)) {
    if (!missing(max_missing)) stop("Supply only one of max_missing and MissingThreshold.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "CreateSummaryTable(MissingThreshold)", "CreateSummaryTable(max_missing)",
      details = "Use max_missing = (100 - MissingThreshold) / 100.")
    max_missing <- (100 - MissingThreshold) / 100
  }
  .ValidateProportion(max_missing, "max_missing", allow_zero = TRUE)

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

  if (!is.null(Ordinal)) {
    TreatOrdinalAs <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
      c("Continuous", "Exclude"))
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
    flag_missing <- unname(colMeans(is.na(Data)) > max_missing)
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
        FlagMissing = flag_missing,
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
          background = dplyr::if_else(flag_missing, "red", "", missing = "grey")
        )
      ) %>%
      kableExtra::kable(
        format = "html", escape = FALSE, digits = numdecimals,
        row.names = TRUE,
        caption = if (SkewnessThreshold == 10 && KurtosisThreshold == 10) {
          paste0("Descriptive Summary Table. IQR, Skewness, and Kurtosis are highlighted in yellow if they are indicative of a non-normal distribution. Pct.Valid is highlighted in red if over ", 100 * max_missing, "% of data is missing")
        } else {
          paste0("Descriptive Summary Table. IQR is highlighted in yellow if |IQR/SD/1.34 - 1| > 0.5; Skewness and Kurtosis are highlighted if their absolute values exceed ", SkewnessThreshold, " and ", KurtosisThreshold, ", respectively. Pct.Valid is highlighted in red if over ", 100 * max_missing, "% of data is missing")
        }
      ) %>%
      kableExtra::kable_styling(
        bootstrap_options = c("striped", "hover", "condensed", "responsive")
      ) %>%
      kableExtra::scroll_box(width = "100%", height = ScrollBoxHeight)
  })

  return(SummaryTable)
}
