#' Per-variable misfit to the SOM map
#'
#' NoveltyP asks how far a person is from their best-matching node overall. A
#' person can be close overall yet badly fitted on one test (typical on five
#' tests, extreme on one). This splits each person's misfit by variable: the
#' absolute residual (z-score minus the node prototype) divided by that
#' variable's cross-fitted training root-mean-square residual, so 1 is a typical
#' misfit on that test for a person the map was not trained on.
#'
#' @param object A finalized SOM pipeline fit (training people, cross-fitted
#'   residuals) or a \code{ProjectCluster()} result of one (projected people).
#' @param cutoff Flag a person when any scaled residual exceeds this
#'   (default 3).
#' @return Tibble, one row per person with residuals: \code{.row_id},
#'   \code{Resid_<variable>} (scaled), \code{MaxResidual}, \code{WorstVariable}
#'   and \code{Flag_VariableMisfit}.
#' @examples
#' \dontrun{
#' CheckSOMResiduals(ObjClust)
#' CheckSOMResiduals(ObjProjectedClust)
#' }
#' @export
CheckSOMResiduals <- function(object, cutoff = 3) {
  reference <- object$ModelInfo_SOM$ProjectionReference$crossfit$residuals
  if (is.null(reference)) {
    stop("CheckSOMResiduals() needs a finalized SOM pipeline fit with cross-fitted residuals (crossfit_folds), or a projection of one.", call. = FALSE)
  }
  people <- if (!is.null(object$ProjectionFit$residuals)) object$ProjectionFit$residuals else reference
  columns <- grep("^Resid_", names(reference), value = TRUE)
  scale_res <- sqrt(colMeans(as.matrix(reference[columns])^2, na.rm = TRUE))
  res <- sweep(abs(as.matrix(people[columns])), 2, scale_res, "/")
  vars <- sub("^Resid_", "", columns)
  max_res <- apply(res, 1, function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE))
  worst <- apply(res, 1, function(r) if (all(is.na(r))) NA_character_ else vars[which.max(r)])
  dplyr::bind_cols(people[setdiff(names(people), columns)], dplyr::as_tibble(res),
    dplyr::tibble(MaxResidual = max_res, WorstVariable = worst,
      Flag_VariableMisfit = max_res > cutoff))
}
