#To do: add warnings if the strings were not in the original

#' @rdname GeneralUtilities
#' @order 2
#' @export
RemoveString <- function(Orig, Remove) {
  leftovers <- Orig[Orig %in% Remove == FALSE]
  return(leftovers)
}
