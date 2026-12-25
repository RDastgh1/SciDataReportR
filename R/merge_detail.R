#' Print a plain-text detail report for one Merge_SafeMerge result
#'
#' Print static `knitr::kable()` tables (no plots, no htmlwidgets) for the key
#' diagnostic sections of a [Merge_SafeMerge()] result: the validation checks,
#' unmatched key combinations on each side, overlapping non-key variables, and
#' suspicious duplicate-variable conflicts. Sections with nothing to show are
#' skipped entirely.
#'
#' In R Markdown or Quarto, use a chunk with `results = "asis"` so the kable
#' markdown renders as tables.
#'
#' @param m A list returned by [Merge_SafeMerge()] (must contain a `validation`
#'   element from [Merge_Validate()] and a `log` tibble).
#' @param top_n Integer. Maximum number of rows shown for the left-only and
#'   right-only unmatched-key previews. Default is `10`.
#'
#' @return `m`, invisibly. Called for its printed output.
#'
#' @seealso [Merge_SafeMerge()], [Merge_SummaryTable()], [Merge_ExploreValidation()]
#'
#' @examples
#' baseline <- data.frame(id = 1:4, age = c(50, 61, 45, 58))
#' labs <- data.frame(id = c(1, 2, 4), glucose = c(90, 110, 100))
#' m <- Merge_SafeMerge(baseline, labs, by = "id", name = "Baseline + labs")
#' Merge_Detail(m)
#'
#' @export
#' @param TopN Deprecated. Use `top_n`.
Merge_Detail <- function(m, top_n = 10,
    TopN = lifecycle::deprecated()) {
  if (!missing(TopN)) {
    if (!missing(top_n)) stop("Supply only one of top_n and TopN.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "Merge_Detail(TopN)", "Merge_Detail(top_n)")
    top_n <- TopN
  }


  if (!is.list(m) || !all(c("validation", "log") %in% names(m))) {
    stop("m must be a list returned by Merge_SafeMerge(), with validation and log elements.")
  }

  if (!is.numeric(top_n) || length(top_n) != 1 || top_n < 1) {
    stop("top_n must be a single positive number.")
  }

  top_n <- as.integer(top_n)
  v <- m$validation
  merge_name <- as.character(m$log$Merge[1])

  print_section <- function(df, caption) {
    print(knitr::kable(df, caption = caption))
    cat("\n")
  }

  print_section(
    v$Checks,
    paste0(merge_name, ": validation checks")
  )

  if (nrow(v$IDCoverage$LeftOnly) > 0) {
    print_section(
      utils::head(v$IDCoverage$LeftOnly, top_n),
      paste0(
        merge_name, ": keys only in left data (showing up to ", top_n,
        " of ", nrow(v$IDCoverage$LeftOnly), ")"
      )
    )
  }

  if (nrow(v$IDCoverage$RightOnly) > 0) {
    print_section(
      utils::head(v$IDCoverage$RightOnly, top_n),
      paste0(
        merge_name, ": keys only in right data (showing up to ", top_n,
        " of ", nrow(v$IDCoverage$RightOnly), ")"
      )
    )
  }

  if (nrow(v$OverlappingVariables) > 0) {
    print_section(
      v$OverlappingVariables,
      paste0(merge_name, ": overlapping non-key variables")
    )
  }

  if (nrow(v$SuspiciousConflicts) > 0) {
    print_section(
      v$SuspiciousConflicts,
      paste0(merge_name, ": suspicious duplicate-variable conflicts")
    )
  }

  invisible(m)
}
