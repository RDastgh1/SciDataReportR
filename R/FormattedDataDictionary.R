#' Create a formatted data dictionary table
#'
#' Display a data dictionary for the columns in `data`. Pass the recoded dataset so
#' the table can use its attached labels. Select columns first to show only the
#' variables used in a particular analysis.
#'
#' @param data The data frame for which the data dictionary is to be created.
#' @param digits Number of decimals to display for numeric variables (default: 2).
#'
#' @return A `gt` table for display. To update a codebook, review the changes
#' separately with `Codebook_Update()`.
#'
#' @details
#' Requires `gt` and `codebook`. For a wide table in Quarto, set the chunk
#' option `#| column: screen`.
#'
#' @references
#' `gt` formats the data dictionary.
#'
#' Iannone R, Cheng J, Schloerke B, Haughton S, Hughes E, Lauer A, François
#' R, Seo J, Brevoort K, Roy O (2026). gt: Easily Create Presentation-Ready
#' Display Tables. R package version 1.4.0. \doi{10.32614/CRAN.package.gt}
#'
#' @examples
#' library(dplyr)
#'
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' df_All %>%
#'   dplyr::select(Diagnosis, age, AXL, Adiponectin) %>%
#'   Codebook_FormattedDictionary()
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param numdecimals \strong{Deprecated} (since 19.15.0). Use \code{digits} instead.
#' @details Temporal declarations use Type = clock or duration, with optional
#'   TimeUnit (numeric input units) and TimeFormat (HMS, HM or MS for text).
#'   These fields document temporal meaning; displaying this dictionary does not
#'   convert data. Use RevalueData() for intake or Anomaly_Detect() for local
#'   temporal modeling. Calendar dates/timestamps remain distinct from clock times.
#' @export
#' @seealso [Codebook_MakeDictionary()],
#'   [Codebook_CreateTemplate()]
Codebook_FormattedDictionary <- function(data,
    digits = 2,
    DataFrame = lifecycle::deprecated(),
    numdecimals = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "Codebook_FormattedDictionary(DataFrame)", "Codebook_FormattedDictionary(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data
  if (lifecycle::is_present(numdecimals)) {
    lifecycle::deprecate_warn("19.15.0", "Codebook_FormattedDictionary(numdecimals)", "Codebook_FormattedDictionary(digits)")
    digits <- numdecimals
  }
  numdecimals <- digits

  # Ensure `gt` is installed
  if (!ScidrPackageAvailable("gt")) {
    stop("The 'gt' package is required but not installed. Please install it using install.packages('gt').")
  }
  if (!ScidrPackageAvailable("codebook")) {
    stop("The 'codebook' package is required but not installed. Please install it using install.packages('codebook').")
  }

  # Generate the initial data dictionary
  CB <- Codebook_MakeDictionary(DataFrame, numdecimals)

  # Create the gt object
  g <- gt::gt(CB) %>%
    # Apply styles based on variable types
    gt::tab_style(style = gt::cell_fill(color = '#d2dfe6'), locations = gt::cells_body(rows = Type == "factor")) %>%
    gt::tab_style(style = gt::cell_fill(color = '#92b4c4'), locations = gt::cells_body(rows = Type == "factor" & `Ordered Factor` == TRUE)) %>%
    gt::tab_style(style = gt::cell_fill(color = '#c4929b'), locations = gt::cells_body(rows = Type == "character")) %>%
    gt::tab_style(style = gt::cell_fill(color = '#c4a292'), locations = gt::cells_body(rows = Type == "Date")) %>%

    # Apply style to column headers
    gt::tab_style(
      locations = gt::cells_column_labels(columns = gt::everything()),
      style = list(
        gt::cell_borders(sides = "bottom", weight = gt::px(3)),
        gt::cell_text(weight = "bold")
      )) %>%

    # Apply border style to cells
    gt::tab_style(
      style = gt::cell_borders(
        side = "left",
        color = "grey",
        weight = gt::px(0.1),
        style = "dashed"
      ),
      locations = list(
        gt::cells_body(gt::everything()),
        gt::cells_column_labels(gt::everything())
      )) %>%

    # Add footnotes with proper location
    gt::tab_footnote(
      footnote = paste("Data Frame has", nrow(DataFrame), "rows and", ncol(DataFrame), "columns"),
      locations = gt::cells_column_labels(columns = 1)
    ) %>%
    gt::tab_footnote(
      footnote = "Color indicates type of variable",
      locations = gt::cells_column_labels(columns = 1)
    )

  return(g)
}

ScidrPackageAvailable <- function(package) {
  requireNamespace(package, quietly = TRUE)
}
