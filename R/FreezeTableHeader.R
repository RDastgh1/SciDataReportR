#' Freeze the header row of a long table when scrolling
#'
#' Render a table with a "sticky" header row that stays visible while the reader
#' scrolls, so the column meanings are never lost in a long table. This is handy
#' for the tall tables produced by [MakeComparisonTable()] and other
#' `gtsummary` helpers when they are knit into HTML Quarto or R Markdown
#' documents.
#'
#' @details
#' The table is rendered through \pkg{kableExtra} with
#' `kable_styling(fixed_thead = ...)`, which pins the header row using CSS
#' `position: sticky`. Two scrolling modes are supported:
#'
#' * With `height = NULL` (the default) the header sticks to the top of the
#'   viewport as the whole page scrolls past the table.
#' * With a `height` (for example `"400px"`) the table is placed in its own
#'   scroll box of that height and the header stays frozen at the top of the box.
#'
#' Sticky headers only take effect in HTML output. In PDF or Word output the
#' table renders normally without a frozen header.
#'
#' @param x A `gtsummary` object (such as the output of [MakeComparisonTable()]),
#'   a data frame or tibble, or an existing \pkg{kableExtra} / `knitr_kable`
#'   object.
#' @param height Optional CSS height for a scroll box, for example `"400px"` or
#'   `"60vh"`. When supplied, the table scrolls within a box of this height with
#'   the header frozen. When `NULL` (default), the header sticks during
#'   page-level scrolling instead.
#' @param width Optional CSS width for the scroll box, for example `"100%"`.
#'   Only used when `height` is supplied.
#' @param header_background Background color for the frozen header row. Defaults
#'   to `"white"` so the header cleanly covers rows scrolling underneath it.
#' @param bootstrap_options Character vector of \pkg{kableExtra} bootstrap
#'   styling options passed to `kableExtra::kable_styling()`. Defaults to
#'   `c("striped", "hover", "condensed")`.
#' @param full_width Logical; passed to `kableExtra::kable_styling()`. Default
#'   `FALSE`.
#' @param font_size Optional numeric font size passed to
#'   `kableExtra::kable_styling()`.
#' @param filters NULL preserves static output. For HTML data frames use TRUE
#' for all columns or supply column names. Numeric ranges are inclusive,
#' factors and logicals have selectors, and text and collapsed list columns
#' support literal searches. Convert categorical strings to factors first.
#' Filters combine locally and leave statistics unchanged. Interactive tables
#' use DT with no pagination, default width 100 percent and height 60vh.
#' Static styling options apply only to static tables.
#' @param digits Optional number of decimal places for interactive numeric
#' display. Sorting and filtering use the underlying numbers.
#' @param ... Additional arguments passed to `kableExtra::kable_styling()`.
#'
#' @return A \pkg{kableExtra} HTML table object with a frozen header, suitable
#'   for printing in a Quarto or R Markdown chunk, or a DT widget when filters are requested.
#'
#' @seealso [MakeComparisonTable()]
#'
#' @examples
#' if (requireNamespace("DT", quietly = TRUE)) {
#'   FreezeTableHeader(iris, filters = c("Species", "Sepal.Length"), digits = 2)
#' }
#' \donttest{
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' # Repeat the full comparison table to make scrolling and the frozen header
#' # obvious on the reference page.
#' tbl_Base <- MakeComparisonTable(
#'   data = Labelled,
#'   group_var = "Diagnosis",
#'   variables = setdiff(names(Labelled), "Diagnosis")
#' )
#'
#' tbl_All <- dplyr::bind_rows(rep(list(tbl_Base$table_body), 8))
#'
#' # Inside a fixed-height vertical scroll box
#' htmltools::browsable(htmltools::HTML(as.character(
#'   FreezeTableHeader(tbl_All, height = "450px", width = "100%")
#' )))
#' }
#'
#' @export
FreezeTableHeader <- function(x,
    height = NULL,
    width = NULL,
    header_background = "white",
    bootstrap_options = c("striped", "hover", "condensed"),
    full_width = FALSE,
    font_size = NULL,
    ..., filters = NULL, digits = NULL) {
  if (!is.null(filters)) return(FilteredTable(x, filters, digits, height, width))

  if (!requireNamespace("kableExtra", quietly = TRUE)) {
    stop(
      "FreezeTableHeader() requires the 'kableExtra' package. ",
      "Install it with install.packages('kableExtra')."
    )
  }

  # Convert the supported input types into a knitr_kable / kableExtra object.
  if (inherits(x, "kableExtra") || inherits(x, "knitr_kable")) {
    kbl <- x
  } else if (inherits(x, "gtsummary")) {
    if (!requireNamespace("gtsummary", quietly = TRUE)) {
      stop("FreezeTableHeader() requires the 'gtsummary' package for gtsummary input.")
    }
    kbl <- gtsummary::as_kable_extra(x)
  } else if (inherits(x, "gt_tbl")) {
    stop(
      "FreezeTableHeader() cannot freeze 'gt' objects directly. ",
      "Pass the gtsummary object (before as_gt()), a data frame, or a ",
      "kableExtra object instead."
    )
  } else if (is.data.frame(x)) {
    kbl <- knitr::kable(x, format = "html")
  } else {
    stop(
      "x must be a gtsummary object, a data frame, or a kableExtra/knitr_kable ",
      "object. Received an object of class: ",
      paste(class(x), collapse = ", ")
    )
  }

  styled <- kableExtra::kable_styling(
    kbl,
    bootstrap_options = bootstrap_options,
    full_width = full_width,
    font_size = font_size,
    fixed_thead = list(enabled = TRUE, background = header_background),
    ...
  )

  if (!is.null(height) || !is.null(width)) {
    styled <- kableExtra::scroll_box(styled, height = height, width = width)
  }

  styled
}

FilteredTable <- function(x, filters, digits, height, width) {
  if (!requireNamespace("DT", quietly = TRUE)) stop("Install DT for interactive filtering.")
  if (!is.data.frame(x) || !ncol(x) || anyDuplicated(names(x))) stop("Supply a data frame with unique columns.")
  if (isTRUE(filters)) filters <- names(x)
  if (!is.character(filters) || !length(filters) || !all(filters %in% names(x))) {
    stop("filters must be TRUE or existing column names.")
  }
  df_display <- as.data.frame(x)
  for (key in names(df_display)) {
    if (is.list(df_display[[key]])) {
      df_display[[key]] <- vapply(df_display[[key]], paste, character(1), collapse = ", ")
    }
  }
  types <- vapply(df_display, function(column) {
    if (is.numeric(column)) return("number")
    if (is.logical(column) || is.factor(column)) return("select")
    "text"
  }, character(1))
  types[!names(types) %in% filters] <- ""
  script <- readLines(system.file("js", "table-filters.js", package = "SciDataReportR", mustWork = TRUE))
  callback <- DT::JS(paste0("const filterTypes = ['", paste(types, collapse = "','"), "'];"),
    paste(script, collapse = "\n"))
  widget <- DT::datatable(df_display, rownames = FALSE, width = if (is.null(width)) "100%" else width,
    selection = "none", callback = callback, options = list(
      dom = "ti", paging = FALSE, order = list(), scrollX = TRUE,
      scrollY = if (is.null(height)) "60vh" else height, scrollCollapse = TRUE
    ))
  vars_numeric <- names(df_display)[vapply(df_display, is.numeric, logical(1))]
  if (!is.null(digits) && length(vars_numeric)) widget <- DT::formatRound(widget, vars_numeric, digits)
  widget
}
