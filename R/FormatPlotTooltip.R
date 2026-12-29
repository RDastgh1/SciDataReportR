#' Format existing values for interactive plots
#'
#' @param ... Named vectors of values to display. Supply only fields intended
#'   for display. The first available field is bold. Missing fields are omitted.
#'   Names such as p, p-value, FDR and adjusted p use probability formatting.
#' @return One HTML string per mark, with escaped labels and values.
#' @examples
#' FormatPlotTooltip(Feature = c("A & B", "C"), Estimate = c(0.25, 0.8),
#'                   FDR = c(0.0002, NA))
#' @export
FormatPlotTooltip <- function(...) {
  fields <- list(...)
  fields <- fields[lengths(fields) > 0L]
  if (!length(fields)) return(character())
  if (is.null(names(fields)) || any(!nzchar(names(fields)))) {
    stop("Name each tooltip field.", call. = FALSE)
  }
  n <- max(lengths(fields))
  if (any(!lengths(fields) %in% c(1L, n))) {
    stop("Tooltip fields must be scalar or have one value per mark.", call. = FALSE)
  }
  out <- rep("", n)
  for (i in seq_along(fields)) {
    value <- fields[[i]]
    label <- names(fields)[i]
    probability <- tolower(label) %in% c("p", "p-value", "adjusted p", "holm-adjusted p", "fdr", "q", "q-value")
    if (is.numeric(value) && !is.integer(value) && !is.object(value) && !probability) {
      value[!is.finite(value)] <- NA
      value <- as.character(signif(value, 5))
    }
    line <- rep_len(ScidrHoverField(label, value, probability), n)
    first <- !nzchar(out) & nzchar(line)
    line[first] <- paste0("<b>", substring(line[first], 5L), "</b>")
    out <- paste0(out, line)
  }
  out
}
