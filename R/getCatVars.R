#' @rdname VariableSelection
#' @order 2
#' @importFrom dplyr select where
#' @importFrom magrittr "%>%"
#' @export
GetCatVars <- function(data,
    Ordinal = TRUE,
    DataFrame = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DataFrame)) {
    lifecycle::deprecate_warn("19.15.0", "GetCatVars(DataFrame)", "GetCatVars(data)")
    data <- DataFrame
  }
  if (!missing(data)) DataFrame <- data

  if (Ordinal) {
    CatVars <- DataFrame %>%
      dplyr::select(dplyr::where(is.factor)) %>%
      names()
  } else {
    CatVars <- DataFrame %>%
      dplyr::select(dplyr::where(is.factor) & !dplyr::where(is.ordered)) %>%
      names()
  }
  return(CatVars)
}
