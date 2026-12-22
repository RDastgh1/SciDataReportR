#' Fit UMAP or t-SNE to a wide feature matrix
#'
#' Only the selected measurements determine inclusion. Excluded rows retain
#' missing coordinates. Use [ProjectUMAP()] only with a fitted UMAP model.
#' For persistent UMAP models follow uwot's save_uwot/load_uwot instructions.
#' t-SNE is exploratory and does not provide independent projection.
#' @param data Wide data frame.
#' @param VarsToReduce Numeric feature names.
#' @param n_neighbors,min_dist UMAP neighborhood size and minimum distance.
#' @param perplexity t-SNE perplexity. Defaults to at most 30, adapted to sample size.
#' @param scale Standardize measurements before fitting.
#' @param seed Integer random seed.
#' @param MissingDataStrategy Exclude incomplete measurements or stop.
#' @return Scores, CombinedData, Plot, Model, VarsUsed, ScaleParams and Preprocessing.
#' @export
CreateUMAPObj <- function(data, VarsToReduce, n_neighbors = 15L, min_dist = 0.1,
                          scale = TRUE, seed = 1L, MissingDataStrategy = c("complete_cases", "stop")) {
  if (!requireNamespace("uwot", quietly = TRUE)) stop("Install uwot to fit UMAP.")
  input <- PrepareEmbedding(data, VarsToReduce, scale, match.arg(MissingDataStrategy))
  if (nrow(input$X) < 3L) stop("UMAP requires at least three complete rows.")
  if (!is.numeric(n_neighbors) || length(n_neighbors) != 1L || !is.finite(n_neighbors) ||
      n_neighbors < 2 || n_neighbors != floor(n_neighbors)) stop("Invalid n_neighbors.")
  n_neighbors <- min(n_neighbors, nrow(input$X) - 1L)
  model <- withr::with_seed(seed, uwot::umap(input$X, n_neighbors = n_neighbors,
    min_dist = min_dist, init = "random", ret_model = TRUE, n_threads = 1, n_sgd_threads = 1))
  AssembleEmbedding(data, input, model$embedding, model, "UMAP", seed)
}

#' @rdname CreateUMAPObj
#' @export
CreateTSNEObj <- function(data, VarsToReduce, perplexity = NULL, scale = TRUE,
                          seed = 1L, MissingDataStrategy = c("complete_cases", "stop")) {
  if (!requireNamespace("Rtsne", quietly = TRUE)) stop("Install Rtsne to fit t-SNE.")
  input <- PrepareEmbedding(data, VarsToReduce, scale, match.arg(MissingDataStrategy))
  if (is.null(perplexity)) perplexity <- min(30, floor((nrow(input$X) - 1) / 3))
  if (!is.numeric(perplexity) || length(perplexity) != 1L || !is.finite(perplexity) ||
      perplexity <= 0 || 3 * perplexity > nrow(input$X) - 1L) stop("Invalid perplexity for the complete sample size.")
  model <- withr::with_seed(seed, Rtsne::Rtsne(input$X, perplexity = perplexity, pca = FALSE))
  AssembleEmbedding(data, input, model$Y, model, "TSNE", seed)
}

#' Project observations into a fitted UMAP embedding
#' @param data New wide data frame containing all fitted measurements.
#' @param UMAPInput Fitted [CreateUMAPObj()] result.
#' @return Aligned scores, plot, preprocessing and original model.
#' @export
ProjectUMAP <- function(data, UMAPInput) {
  if (!inherits(UMAPInput, "UMAPObj")) stop("Supply a fitted UMAPObj.")
  if (!requireNamespace("uwot", quietly = TRUE)) stop("Install uwot to project UMAP.")
  input <- PrepareEmbedding(data, UMAPInput$VarsUsed, FALSE,
    UMAPInput$Preprocessing$MissingDataStrategy, UMAPInput$ScaleParams)
  scores <- withr::with_seed(UMAPInput$Seed, uwot::umap_transform(input$X,
    UMAPInput$Model, n_threads = 1, n_sgd_threads = 1))
  out <- AssembleEmbedding(data, input, scores, UMAPInput$Model, "UMAP", UMAPInput$Seed)
  class(out) <- c("ProjectUMAPObj", "list")
  out
}

PrepareEmbedding <- function(data, variables, scale, strategy, params = NULL) {
  if (!length(variables)) stop("Select feature columns.")
  variables <- ValidateFeatureMatrix(data, variables)
  x <- as.matrix(data[variables])
  keep <- rowSums(!is.finite(x)) == 0
  if (!any(keep) || (strategy == "stop" && !all(keep))) stop("Incomplete measurement rows.")
  x <- x[keep, , drop = FALSE]
  if (is.null(params)) {
    spread <- apply(x, 2, stats::sd)
    if (any(!is.finite(spread) | spread == 0)) stop("Remove constant features or supply more complete observations.")
    if (!scale) spread[] <- 1
    params <- list(Center = colMeans(x), Scale = spread)
  }
  list(X = base::scale(x, params$Center, params$Scale), ScaleParams = params,
       Preprocessing = list(MissingDataStrategy = strategy, IncludedRows = which(keep),
                            ExcludedRows = which(!keep), N = sum(keep)))
}

AssembleEmbedding <- function(data, input, coordinates, model, method, seed) {
  vars_scores <- paste0(method, 1:2)
  if (any(vars_scores %in% names(data))) stop("Score columns already exist in data.")
  scores <- matrix(NA_real_, nrow(data), 2L, dimnames = list(NULL, vars_scores))
  scores[input$Preprocessing$IncludedRows, ] <- coordinates
  out <- list(Scores = as.data.frame(scores), CombinedData = cbind(data, scores),
              VarsUsed = colnames(input$X), ScaleParams = input$ScaleParams,
              Model = model, Seed = seed, Preprocessing = input$Preprocessing)
  out$Plot <- PlotEmbedding(out)
  class(out) <- c(paste0(method, "Obj"), "list")
  out
}

#' Plot two components of an embedding
#' @param object PCA, PEER, UMAP or t-SNE result with Scores and CombinedData.
#' @param group_var Optional numeric or categorical color column.
#' @param Components Two distinct score names or positions.
#' @return A ggplot. Missing group values never alter the fitted embedding.
#' @export
PlotEmbedding <- function(object, group_var = NULL, Components = 1:2) {
  df_scores <- as.data.frame(object$Scores)
  if (is.numeric(Components)) Components <- names(df_scores)[Components]
  if (length(Components) != 2 || anyDuplicated(Components) ||
      !all(Components %in% names(df_scores))) stop("Choose two distinct score columns.")
  df_plot <- data.frame(X = df_scores[[Components[1]]], Y = df_scores[[Components[2]]])
  p <- ggplot2::ggplot(df_plot, ggplot2::aes(.data$X, .data$Y))
  if (!is.null(group_var)) {
    if (length(group_var) != 1L || !group_var %in% names(object$CombinedData)) stop("Unknown group_var.")
    p$data$Group <- object$CombinedData[[group_var]]
    p <- p + ggplot2::aes(colour = .data$Group) +
      ggplot2::labs(colour = FeatureDisplayLabel(group_var, object$CombinedData))
  }
  p + ggplot2::geom_point(na.rm = TRUE) + ggplot2::theme_bw() +
    ggplot2::labs(x = Components[1], y = Components[2])
}

FeatureDisplayLabel <- function(variable, data, codebook = NULL) {
  value <- if (is.null(codebook)) attr(data[[variable]], "label", exact = TRUE) else
    as.character(codebook$Label[match(variable, codebook$Variable)])
  if (length(value) == 1L && !is.na(value) && nzchar(value)) value else variable
}
