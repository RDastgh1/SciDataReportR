#' Review SOM map support before fitting a SOM + Mclust model
#'
#' @description `r lifecycle::badge("superseded")`
#'
#'   Calculates the competing SOM-node support and participant
#'   diagnostics for a planned SOM + Mclust search. Mclust is fit to
#'   SOM node prototypes, so its effective sample size is the number of nodes;
#'   participant counts are descriptive and no longer impose an occupancy cap.
#'
#'   This k- and model-informed sizing is no longer used by
#'   [CreateClusterModel_SOM_MClust()], which now chooses the grid from the map
#'   alone with [ScreenSOMGrid()]. Parameter support is still reported in the
#'   fit table, where candidates with fewer nodes than parameters are marked
#'   ineligible.
#'
#' @param n Number of complete training participants.
#' @param p Number of post-preprocessing clustering variables entering Mclust.
#' @param k_range Requested profile counts.
#' @param models TidyLPA Mclust model IDs (1, 2, 3, or 6).
#' @param model_min_nodes_per_parameter Target SOM nodes per estimated mixture
#'   parameter. Default `3`.
#'
#' @return A tibble with one row per model/k candidate and common map-sizing
#'   diagnostics. `SupportStatus` is `"supported"`, `"under-supported"`, or
#'   `"over-parameterized"` at the recommended automatic map size.
#' @examples
#' SOMMapSupport(n = 4330, p = 11, k_range = 2:8, models = 1:3)
#' @export
SOMMapSupport <- function(n, p, k_range, models,
    model_min_nodes_per_parameter = 3) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1) {
    stop("n must be one positive finite number.")
  }
  if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p < 1) {
    stop("p must be one positive finite number.")
  }
  if (!is.numeric(k_range) || !length(k_range) || anyNA(k_range) ||
      any(k_range < 2) || any(k_range != as.integer(k_range))) {
    stop("k_range must contain whole-number profile counts of at least 2.")
  }
  models <- .ResolveMclustModels(models)
  if (!is.numeric(model_min_nodes_per_parameter) || length(model_min_nodes_per_parameter) != 1L ||
      !is.finite(model_min_nodes_per_parameter) || model_min_nodes_per_parameter <= 0) {
    stop("model_min_nodes_per_parameter must be one positive finite number.")
  }

  df_Support <- tidyr::expand_grid(Model = as.integer(models), Classes =
    sort(unique(as.integer(k_range)))) %>%
    dplyr::mutate(
      MixtureParameters = mapply(.SOMMclustParameterCount,
        .data$Model, as.integer(p), .data$Classes),
      ParameterFloorSide = ceiling(sqrt(model_min_nodes_per_parameter *
        .data$MixtureParameters)))
  base_side <- ceiling(sqrt(20 * max(df_Support$Classes)))
  floor_side <- max(df_Support$ParameterFloorSide)
  requested_side <- max(base_side, floor_side)
  recommended_side <- max(2L, requested_side)
  binding <- if (floor_side > base_side) "parameter_floor" else "k_informed"
  .SOMSupportAtSide(df_Support, n = n, side = recommended_side,
    model_min_nodes_per_parameter = model_min_nodes_per_parameter) %>%
    dplyr::mutate(
      BaseSide = as.integer(base_side),
      FloorSide = as.integer(floor_side),
      RecommendedSide = as.integer(recommended_side),
      BindingConstraint = binding,
      ModelMinNodesPerParameter = model_min_nodes_per_parameter)
}

.SOMSupportAtSide <- function(df_Support, n, side,
    model_min_nodes_per_parameter) {
  .SOMSupportAtNodes(df_Support, n = n, nodes = as.integer(side)^2,
    model_min_nodes_per_parameter = model_min_nodes_per_parameter) %>%
    dplyr::mutate(SOMSide = as.integer(side))
}

.SOMSupportAtNodes <- function(df_Support, n, nodes,
    model_min_nodes_per_parameter) {
  df_Support %>%
    dplyr::mutate(
      MixtureNodes = as.integer(nodes),
      ParticipantsPerNode = n / nodes,
      NodesPerParameter = .data$MixtureNodes / .data$MixtureParameters,
      Overparameterized = .data$NodesPerParameter < 1,
      SupportStatus = dplyr::case_when(
        .data$Overparameterized ~ "over-parameterized",
        .data$NodesPerParameter < model_min_nodes_per_parameter ~ "under-supported",
        TRUE ~ "supported"))
}
