#' Fit UMAP or t-SNE to a wide feature matrix
#'
#' Only the selected measurements determine inclusion. Excluded rows retain
#' missing coordinates. Use [UMAP_Project()] only with a fitted UMAP model.
#' For persistent UMAP models follow uwot's save_uwot/load_uwot instructions.
#' t-SNE is exploratory and does not provide independent projection.
#' @param data Wide data frame.
#' @param VarsToReduce Deprecated. Use `variables`.
#' @param variables Numeric feature names.
#'   Ordered factors selected here use level ranks (1, 2, 3, ...).
#' @param n_neighbors,min_dist UMAP neighborhood size and minimum distance.
#' @param perplexity t-SNE perplexity. Defaults to at most 30, adapted to sample size.
#' @param scale Standardize measurements before fitting.
#' @param seed Integer random seed.
#' @param MissingDataStrategy Exclude incomplete measurements or stop.
#' @return Scores, CombinedData, Plot, Model, VarsUsed, ScaleParams and Preprocessing.
#'
#' @references
#' `UMAP_CreateObject()` uses `uwot::umap()`. `TSNE_CreateObject()` uses
#' `Rtsne::Rtsne()`.
#'
#' Melville J (2025). uwot: The Uniform Manifold Approximation and
#' Projection (UMAP) Method for Dimensionality Reduction. R package version
#' 0.2.4. \doi{10.32614/CRAN.package.uwot}
#'
#' Krijthe JH (2015). Rtsne: T-Distributed Stochastic Neighbor Embedding
#' using Barnes-Hut Implementation. R package version 0.17.
#' \doi{10.32614/CRAN.package.Rtsne}
#'
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Excluded rows retain NA scores. Existing columns are preserved. New names
#'   receive suffixes such as `_2` on conflict. See `ScoreNames` for the final names.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#' @seealso [UMAP_Project()],
#'   [PlotEmbedding()]
#' @examples
#' \donttest{
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Panel <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
#' fit <- UMAP_CreateObject(df_All, variables = vars_Panel)
#' head(fit$Scores)
#' PlotEmbedding(fit, group_var = "Diagnosis")
#' # t-SNE requires distinct measurement profiles
#' df_Unique <- df_All[!duplicated(df_All[vars_Panel]), ]
#' fit_tsne <- TSNE_CreateObject(df_Unique, variables = vars_Panel)
#' PlotEmbedding(fit_tsne, group_var = "Diagnosis")
#' }
UMAP_CreateObject <- function(data, variables, n_neighbors = 15L, min_dist = 0.1,
                          scale = TRUE, seed = 1L, MissingDataStrategy = c("complete_cases", "stop"), ReturnCombinedData = TRUE,
    VarsToReduce = lifecycle::deprecated()) {
  if (lifecycle::is_present(VarsToReduce)) {
    if (!missing(variables)) stop("Supply only one of variables and VarsToReduce.")
    lifecycle::deprecate_warn("23.0.0", "UMAP_CreateObject(VarsToReduce)", "UMAP_CreateObject(variables)")
    variables <- VarsToReduce
  }
  if (!requireNamespace("uwot", quietly = TRUE)) stop("Install uwot to fit UMAP.")
  input <- PrepareEmbedding(data, variables, scale, match.arg(MissingDataStrategy))
  if (nrow(input$X) < 3L) stop("UMAP requires at least three complete rows.")
  if (!is.numeric(n_neighbors) || length(n_neighbors) != 1L || !is.finite(n_neighbors) ||
      n_neighbors < 2 || n_neighbors != floor(n_neighbors)) stop("Invalid n_neighbors.")
  n_neighbors <- min(n_neighbors, nrow(input$X) - 1L)
  model <- withr::with_seed(seed, uwot::umap(input$X, n_neighbors = n_neighbors,
    min_dist = min_dist, init = "random", ret_model = TRUE, n_threads = 1, n_sgd_threads = 1))
  AssembleEmbedding(data, input, model$embedding, model, "UMAP", seed, ReturnCombinedData)
}

#' @rdname UMAP_CreateObject
#' @export
TSNE_CreateObject <- function(data, variables, perplexity = NULL, scale = TRUE,
                          seed = 1L, MissingDataStrategy = c("complete_cases", "stop"), ReturnCombinedData = TRUE,
    VarsToReduce = lifecycle::deprecated()) {
  if (lifecycle::is_present(VarsToReduce)) {
    if (!missing(variables)) stop("Supply only one of variables and VarsToReduce.")
    lifecycle::deprecate_warn("23.0.0", "TSNE_CreateObject(VarsToReduce)", "TSNE_CreateObject(variables)")
    variables <- VarsToReduce
  }
  if (!requireNamespace("Rtsne", quietly = TRUE)) stop("Install Rtsne to fit t-SNE.")
  input <- PrepareEmbedding(data, variables, scale, match.arg(MissingDataStrategy))
  if (is.null(perplexity)) perplexity <- min(30, floor((nrow(input$X) - 1) / 3))
  if (!is.numeric(perplexity) || length(perplexity) != 1L || !is.finite(perplexity) ||
      perplexity <= 0 || 3 * perplexity > nrow(input$X) - 1L) stop("Invalid perplexity for the complete sample size.")
  model <- withr::with_seed(seed, Rtsne::Rtsne(input$X, perplexity = perplexity, pca = FALSE))
  AssembleEmbedding(data, input, model$Y, model, "TSNE", seed, ReturnCombinedData)
}

#' Project observations into a fitted UMAP embedding
#'
#' @description Place new observations on a previously fitted UMAP. Use the same
#' measurements and units as in the training data.
#' @param data New wide data frame containing all fitted measurements.
#' @param UMAPInput Fitted [UMAP_CreateObject()] result.
#' @return Aligned scores, plot, preprocessing and original model.
#'
#' @references
#' `uwot::umap_transform()` projects new observations onto the fitted
#' embedding.
#'
#' Melville J (2025). uwot: The Uniform Manifold Approximation and
#' Projection (UMAP) Method for Dimensionality Reduction. R package version
#' 0.2.4. \doi{10.32614/CRAN.package.uwot}
#'
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Projections use the fitted score names. Excluded rows retain NA scores.
#'   If a column already exists, the score gets a suffix such as `_2`. See `ScoreNames`.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#' @seealso [UMAP_CreateObject()],
#'   [PlotEmbedding()]
#' @examples
#' \donttest{
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Panel <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
#' fit <- UMAP_CreateObject(df_All[-(1:10), ], variables = vars_Panel)
#' projected <- UMAP_Project(df_All[1:10, ], fit)
#' projected$Scores
#' }
UMAP_Project <- function(data, UMAPInput, ReturnCombinedData = TRUE) {
  if (!inherits(UMAPInput, "UMAPObj")) stop("Supply a fitted UMAPObj.")
  if (!requireNamespace("uwot", quietly = TRUE)) stop("Install uwot to project UMAP.")
  input <- PrepareEmbedding(data, UMAPInput$VarsUsed, FALSE,
    UMAPInput$Preprocessing$MissingDataStrategy, UMAPInput$ScaleParams)
  scores <- withr::with_seed(UMAPInput$Seed, uwot::umap_transform(input$X,
    UMAPInput$Model, n_threads = 1, n_sgd_threads = 1))
  out <- AssembleEmbedding(data, input, scores, UMAPInput$Model, "UMAP", UMAPInput$Seed,
    ReturnCombinedData, UMAPInput$ScoreNames)
  class(out) <- c("ProjectUMAPObj", "list")
  out
}

PrepareEmbedding <- function(data, variables, scale, strategy, params = NULL) {
  if (!length(variables)) stop("Select feature columns.")
  maps <- if (is.null(params)) .OrdinalMaps(data, variables) else params$OrdinalScores
  data <- .ApplyOrdinalMaps(data, maps)
  variables <- ValidateFeatureMatrix(data, variables)
  x <- as.matrix(data[variables])
  keep <- rowSums(!is.finite(x)) == 0
  if (!any(keep) || (strategy == "stop" && !all(keep))) stop("Incomplete measurement rows.")
  x <- x[keep, , drop = FALSE]
  if (is.null(params)) {
    spread <- apply(x, 2, stats::sd)
    if (any(!is.finite(spread) | spread == 0)) stop("Remove constant features or supply more complete observations.")
    if (!scale) spread[] <- 1
    params <- list(Center = colMeans(x), Scale = spread, OrdinalScores = maps)
  }
  list(X = base::scale(x, params$Center, params$Scale), ScaleParams = params,
       Preprocessing = list(MissingDataStrategy = strategy, IncludedRows = which(keep),
                            ExcludedRows = which(!keep), N = sum(keep)))
}

AssembleEmbedding <- function(data, input, coordinates, model, method, seed, ReturnCombinedData, preferred = NULL) {
  vars_scores <- paste0(method, 1:2)

  scores <- matrix(NA_real_, nrow(data), 2L, dimnames = list(NULL, vars_scores))
  scores[input$Preprocessing$IncludedRows, ] <- coordinates
  out <- c(.ScoreOutput(data, as.data.frame(scores), ReturnCombinedData, preferred), list(
              VarsUsed = colnames(input$X), ScaleParams = input$ScaleParams,
              Model = model, Seed = seed, Preprocessing = input$Preprocessing))
  out$Plot <- PlotEmbedding(out)
  class(out) <- c(paste0(method, "Obj"), "list")
  out
}

#' Plot two components of an embedding
#'
#' @description Plot two score columns from a fitted PCA, PEER, UMAP or t-SNE object. Use
#' a grouping variable to color participants without refitting the model.
#' @details The first selected score is on the x-axis and the second is on
#' the y-axis. For a custom scatterplot, the same coordinates are in
#' `object$Scores`. This function also looks up the grouping variable in
#' `object$CombinedData` and uses its label for the legend. Categorical groups
#' use [SciDataPalette()]. Numeric measurements use a continuous color scale.
#' Convert numeric group codes to factors before fitting the embedding.
#' The UMAP and t-SNE helpers return two coordinates. For an interactive
#' plot of three fitted PCA components, see [PCA_Plot()].
#' @param object PCA, PEER, UMAP or t-SNE result with Scores. Grouping requires CombinedData.
#' @param group_var Optional numeric or categorical color column.
#' @param component_indices Two distinct score names or positions.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A ggplot. Missing group values never alter the fitted embedding.
#' @export
#' @seealso [PEER_CreateObject()],
#'   [PEER_Project()],
#'   [UMAP_CreateObject()],
#'   [UMAP_Project()]
#' @examples
#' \donttest{
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Panel <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
#' fit <- UMAP_CreateObject(df_All, variables = vars_Panel)
#' PlotEmbedding(fit, group_var = "Diagnosis")
#' }
#' @param Components Deprecated. Use `component_indices`.
PlotEmbedding <- function(object, group_var = NULL, component_indices = 1:2,
    Components = lifecycle::deprecated()) {
  if (!missing(Components)) {
    if (!missing(component_indices)) stop("Supply only one of component_indices and Components.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "PlotEmbedding(Components)", "PlotEmbedding(component_indices)")
    component_indices <- Components
  }

  df_scores <- as.data.frame(object$Scores)
  if (is.numeric(component_indices)) {
    if (any(!is.finite(component_indices)) || any(component_indices != floor(component_indices)) ||
        any(component_indices < 1 | component_indices > ncol(df_scores))) stop("Select valid score positions.")
    component_indices <- names(df_scores)[component_indices]
  }
  if (length(component_indices) != 2 || anyDuplicated(component_indices) ||
      !all(component_indices %in% names(df_scores))) stop("Choose two distinct score columns.")
  df_plot <- data.frame(X = df_scores[[component_indices[1]]], Y = df_scores[[component_indices[2]]])
  p <- ggplot2::ggplot(df_plot, ggplot2::aes(.data$X, .data$Y))
  if (!is.null(group_var)) {
    if (is.null(object$CombinedData)) stop("For grouping, rerun with ReturnCombinedData = TRUE.")
    if (length(group_var) != 1L || !group_var %in% names(object$CombinedData)) stop("Unknown group_var.")
    p$data$Group <- object$CombinedData[[group_var]]
    p <- p + ggplot2::aes(colour = .data$Group) +
      ggplot2::labs(colour = FeatureDisplayLabel(group_var, object$CombinedData))
    if (is.factor(p$data$Group) || is.character(p$data$Group) || is.logical(p$data$Group)) {
      p <- p + .SciDataColourScale()
    }
  }
  p$data$HoverText <- paste0(
    "<b>", ScidrHoverEscape(component_indices[1]), ": ", signif(p$data$X, 5), "</b>",
    ScidrHoverField(component_indices[2], p$data$Y),
    if (!is.null(group_var)) ScidrHoverField(FeatureDisplayLabel(group_var, object$CombinedData), p$data$Group) else ""
  )
  p + ggplot2::aes(text = .data$HoverText) + ggplot2::geom_point(na.rm = TRUE) + ggplot2::theme_bw() +
    ggplot2::labs(x = component_indices[1], y = component_indices[2])
}

FeatureDisplayLabel <- function(variable, data, codebook = NULL) {
  value <- if (is.null(codebook)) attr(data[[variable]], "label", exact = TRUE) else
    as.character(codebook$Label[match(variable, codebook$Variable)])
  if (length(value) == 1L && !is.na(value) && nzchar(value)) value else variable
}
