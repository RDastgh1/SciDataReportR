#' Create a data dictionary for a data frame
#'
#' Generate a stable data dictionary for a data frame using
#' `codebook::skim_codebook()`. It is designed to work even when skim output
#' omits type-specific summary columns, such as numeric summaries for data
#' frames without numeric variables.
#'
#' @param data A data frame.
#' @param digits Number of decimals to display for numeric variables.
#'
#' @return A data frame with one row per variable and stable summary columns.
#'
#' @references
#' Arslan RC (2019). How to automatically document data with the codebook
#' package to facilitate data re-use. Advances in Methods and Practices in
#' Psychological Science, 2(2), 169-187. \doi{10.1177/2515245919838783}
#'
#' @examples
#' df <- tibble::tibble(
#'   group = factor(c("A", "B", "A")),
#'   status = c("yes", "no", "yes")
#' )
#' if (requireNamespace("codebook", quietly = TRUE)) {
#'   Codebook_MakeDictionary(df)
#' }
#' @param DataFrame \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param numdecimals \strong{Deprecated} (since 19.15.0). Use \code{digits} instead.
#' @export
#' @seealso [Codebook_FormattedDictionary()],
#'   [Codebook_CreateTemplate()]
Codebook_MakeDictionary <- function(data,
    digits = 2,
    DataFrame = lifecycle::deprecated(),
    numdecimals = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "Codebook_MakeDictionary(DataFrame)", "Codebook_MakeDictionary(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data
  if (lifecycle::is_present(numdecimals)) {
    lifecycle::deprecate_warn("19.15.0", "Codebook_MakeDictionary(numdecimals)", "Codebook_MakeDictionary(digits)")
    digits <- numdecimals
  }
  numdecimals <- digits


  # Validate inputs

  if (!is.data.frame(DataFrame)) {
    stop("`DataFrame` must be a data frame.")
  }

  if (!is.numeric(numdecimals) || length(numdecimals) != 1 || is.na(numdecimals)) {
    stop("`numdecimals` must be a single numeric value.")
  }

  # Prepare data

  expected_skim_cols <- c(
    "skim_variable",
    "skim_type",
    "factor.ordered",
    "n_missing",
    "complete_rate",
    "factor.n_unique",
    "character.n_unique",
    "factor.top_counts",
    "numeric.mean",
    "numeric.median",
    "numeric.sd",
    "numeric.min",
    "numeric.max",
    "numeric.hist"
  )

  df_var <- sjlabelled::get_label(DataFrame)

  c_skim <- codebook::skim_codebook(DataFrame) %>%
    tibble::as_tibble()

  missing_cols <- setdiff(expected_skim_cols, colnames(c_skim))
  if (length(missing_cols) > 0) {
    c_skim[missing_cols] <- NA
  }

  c_skim <- c_skim %>%
    dplyr::rename(Variable = skim_variable) %>%
    dplyr::mutate(
      n_unique = dplyr::coalesce(factor.n_unique, character.n_unique)
    )

  CB <- tibble::tibble(
    Variable = colnames(DataFrame),
    Label = df_var
  ) %>%
    dplyr::left_join(
      c_skim %>%
        dplyr::select(
          dplyr::any_of(c(
            "Variable",
            "skim_type",
            "factor.ordered",
            "n_missing",
            "complete_rate",
            "n_unique",
            "factor.top_counts",
            "numeric.mean",
            "numeric.median",
            "numeric.sd",
            "numeric.min",
            "numeric.max",
            "numeric.hist"
          ))
        ),
      by = "Variable"
    )

  numeric_vars <- names(DataFrame)[vapply(DataFrame, is.numeric, logical(1))]

  if (length(numeric_vars) > 0) {
    for (var in numeric_vars) {
      CB$n_unique[CB$Variable == var] <- dplyr::n_distinct(DataFrame[[var]], na.rm = FALSE)
    }
  }

  # Build outputs

  is_num <- vapply(CB, is.numeric, logical(1))
  CB[is_num] <- lapply(CB[is_num], round, digits = numdecimals)

  CB <- CB %>%
    dplyr::rename(
      Type = skim_type,
      `Ordered Factor` = factor.ordered,
      `Top Counts` = factor.top_counts,
      Mean = numeric.mean,
      Median = numeric.median,
      SD = numeric.sd,
      Min = numeric.min,
      Max = numeric.max,
      Histogram = numeric.hist
    ) %>%
    dplyr::mutate(dplyr::across(dplyr::everything(), as.character)) %>%
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ tidyr::replace_na(.x, " ")))

  # Return result

  CB
}

#' @noRd
#' @export
Make_DataDictionary <- function(...) {
  lifecycle::deprecate_soft("22.0.0", "Make_DataDictionary()", "Codebook_MakeDictionary()")
  Codebook_MakeDictionary(...)
}
