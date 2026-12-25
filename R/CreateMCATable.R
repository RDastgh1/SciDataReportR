#' Create a reusable MCA object and visualizations
#'
#' Use multiple correspondence analysis (MCA) to summarize patterns across
#' categorical variables. Each participant receives a score on each retained
#' dimension. Categories are treated as nominal, even for ordered factors.
#'
#' @details
#' With the default settings, FactoMineR treats missing values as a separate
#' category. Use `ImputeMissing = TRUE` to impute values with missRanger
#' before fitting the model. Original values are preserved in `CombinedData`.
#' Use `variance_threshold = 0.75` to retain at least 75% of the inertia.
#'
#' @param data A data frame containing the data to be analyzed.
#' @param VarsToReduce Deprecated. Use `variables`.
#' @param variables A vector of column names in `data` to be included in the MCA.
#' @param VariableCategories An optional vector to assign specific categories to the variables in `variables`. These will be used to color the loadings plot.
#' @param variance_threshold A numeric value representing the minimum cumulative variance threshold to determine the number of components. Use 0.75 for 75%.
#' @param scale Deprecated. This argument has no effect.
#' @param center Deprecated. This argument has no effect.
#' @param Relabel Use variable labels in the category plot when available.
#' @param Ordinal Set to TRUE to include ordered factors or FALSE to exclude them.
#' @param TreatOrdinalAs Use the levels as categories. MCA does not use the distance between levels.
#'   Options are `"Categorical"`, `"Exclude"`. Supply only one ordinal option.
#' @param n_components An optional integer specifying the number of components to retain. If NULL, the number of components will be determined based on `variance_threshold`.
#' @param ImputeMissing Logical, if TRUE, missing values will be imputed using `missRanger`. Default is FALSE.
#' @importFrom sjlabelled get_label
#' @importFrom tidyr pivot_longer
#' @importFrom dplyr select group_by arrange mutate
#' @importFrom tibble rownames_to_column
#' @return A list with the following elements:
#' \item{p_scree}{A `ggplot` object representing the scree plot, showing the cumulative and percentage of variance explained by each component.}
#' \item{mcaresults}{The fitted FactoMineR model.}
#' \item{LoadingTable}{Category coordinates for each dimension.}
#' \item{CategoryMap}{Observed values and their fitted category names for [MCA_Project()].}
#' \item{Scores}{Individual results. Use `Scores$coord` for participant coordinates.}
#' \item{ScoreNames}{Names of the coordinates appended to the original data.}
#' \item{CombinedData}{The original data combined with the MCA scores.}
#' \item{Lollipop}{A `ggplot` object showing a lollipop plot of category coordinates across components.}
#'
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#'
#' @references
#' Lê S, Josse J, Husson F (2008). FactoMineR: A Package for Multivariate
#' Analysis. Journal of Statistical Software, 25(1), 1-18.
#' \doi{10.18637/jss.v025.i01}
#'
#' Mayer M (2024). missRanger: Fast Imputation of Missing Values. R package
#' version 2.6.1. \doi{10.32614/CRAN.package.missRanger}
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#'
#' mca <- MCA_CreateObject(
#'   df_All,
#'   variables = c("Diagnosis", "Genotype")
#' )
#'
#' # Variance explained by MCA dimensions
#' mca$p_scree
#'
#' head(mca$Scores$coord)
#' head(mca$CombinedData[mca$ScoreNames])
#' # Category coordinates across MCA dimensions
#' mca$Lollipop
#' @param seed Random seed for imputation, default 23492L.
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Excluded rows retain NA scores. Existing columns are preserved. New names
#'   receive suffixes such as `_2` on conflict. See `ScoreNames` for the final names.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#'
#' @seealso [MCA_Project()], [CreateClusterModel_MCA_MClust()],
#'   [PCA_CreateObject()]
#' @param minThresh Deprecated. Use `variance_threshold` as a proportion. The old value is a percentage.
#' @param numComponents Deprecated. Use `n_components`.
MCA_CreateObject <- function(data,
    variables,
    VariableCategories = NULL,
    minThresh = lifecycle::deprecated(),
    scale = lifecycle::deprecated(),
    center = lifecycle::deprecated(),
    Relabel = TRUE,
    Ordinal = NULL,
    n_components = NULL,
    ImputeMissing = FALSE,
    seed = 23492L,
    Data = lifecycle::deprecated(), ReturnCombinedData = TRUE,
    VarsToReduce = lifecycle::deprecated(),
    variance_threshold = 0.75,
    numComponents = lifecycle::deprecated(),
    TreatOrdinalAs = "Categorical") {
  if (!missing(minThresh)) {
    if (!missing(variance_threshold)) stop("Supply only one of variance_threshold and minThresh.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "MCA_CreateObject(minThresh)", "MCA_CreateObject(variance_threshold)",
      details = "Use variance_threshold = minThresh / 100.")
    variance_threshold <- minThresh / 100
  }
  .ValidateProportion(variance_threshold, "variance_threshold", allow_zero = FALSE)
  minThresh <- 100 * variance_threshold
  if (!missing(numComponents)) {
    if (!missing(n_components)) stop("Supply only one of n_components and numComponents.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "MCA_CreateObject(numComponents)", "MCA_CreateObject(n_components)")
    n_components <- numComponents
  }
  .ValidateComponentCount(n_components)

  if (lifecycle::is_present(VarsToReduce)) {
    if (!missing(variables)) stop("Supply only one of variables and VarsToReduce.")
    lifecycle::deprecate_warn("23.0.0", "MCA_CreateObject(VarsToReduce)", "MCA_CreateObject(variables)")
    variables <- VarsToReduce
  }
  ordinal_mode <- .OrdinalMode(Ordinal, if (!missing(TreatOrdinalAs)) TreatOrdinalAs,
    c("Categorical", "Exclude"))
  if (lifecycle::is_present(center)) lifecycle::deprecate_warn("23.0.0", "MCA_CreateObject(center)",
    details = "This argument has no effect.")
  if (lifecycle::is_present(scale)) lifecycle::deprecate_warn("23.0.0", "MCA_CreateObject(scale)",
    details = "This argument has no effect.")
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "MCA_CreateObject(Data)", "MCA_CreateObject(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data

  if (!is.character(variables) || !length(variables) || anyDuplicated(variables) ||
      !all(variables %in% names(Data))) {
    stop("Supply distinct column names in variables.")
  }
  if (!is.null(VariableCategories) && length(VariableCategories) != length(variables)) {
    stop("Supply one entry in VariableCategories per variable.")
  }
  ordinal_maps <- .OrdinalMaps(Data, variables)
  if (ordinal_mode == "Exclude" && length(ordinal_maps)) {
    keep <- !variables %in% names(ordinal_maps)
    variables <- variables[keep]
    if (!length(variables)) stop("No variables remain after excluding ordered factors.")
    if (!is.null(VariableCategories)) VariableCategories <- VariableCategories[keep]
  }
  vars_labels <- if (Relabel) ScidrDisplayLabels(Data, variables) else variables

  # Subset the data to the selected variables for reduction
  DataSubset <- Data[variables]
  DataSubset[] <- lapply(DataSubset, function(x) factor(x, ordered = FALSE))  # Ensure all variables are factors

  # Handle missing data using missRanger for imputation if necessary
  if (ImputeMissing && sum(is.na(DataSubset)) > 0) {
    requireNamespace("missRanger", quietly = TRUE)
    set.seed(seed)
    colnames(DataSubset) <- make.names(variables)  # Ensure valid column names
    DataSubset <- missRanger::missRanger(DataSubset, num.trees = 100)
    colnames(DataSubset) <- variables  # Restore original column names
  }

  # Perform MCA with all components, select appropriate number of components
  n <- length(variables)
  mca_result <- FactoMineR::MCA(DataSubset %>% dplyr::select(dplyr::all_of(variables)),
                    ncp = n, graph = FALSE)

  # Determine number of components if not provided
  if (is.null(n_components)) {
    nc_candidates <- which(mca_result$eig[, 3] >= minThresh)
    nc <- if (length(nc_candidates) == 0) nrow(mca_result$eig) else min(nc_candidates)
  } else {
    nc <- n_components
  }

  # Create a scree plot showing the percentage of variance explained by each component
  Vaccounted <- as.data.frame(mca_result$eig)
  Vaccounted$Dimension <- factor(rownames(Vaccounted), levels = rownames(Vaccounted))

  p_scree <- ggplot2::ggplot(Vaccounted, ggplot2::aes(x = Dimension)) +
    ggplot2::geom_line(ggplot2::aes(y = `cumulative percentage of variance`, group = 1)) +
    ggplot2::geom_point(ggplot2::aes(y = `cumulative percentage of variance`)) +
    ggplot2::geom_col(ggplot2::aes(y = `percentage of variance`)) +
    ggplot2::geom_hline(ggplot2::aes(yintercept = minThresh), linetype = "dashed") +
    ggplot2::theme_bw() +
    ggplot2::scale_x_discrete(guide = ggplot2::guide_axis(angle = 90))

  # Perform MCA with selected number of components
  mca_result <- FactoMineR::MCA(DataSubset %>% dplyr::select(dplyr::all_of(variables)),
                    ncp = nc, graph = FALSE)

  # Extract contributions and individual participant values from the MCA result
  # FactoMineR can omit the dimension name when only one component is retained.
  if (ncol(mca_result$ind$coord) == 1L) {
    if (is.null(colnames(mca_result$ind$coord))) colnames(mca_result$ind$coord) <- "Dim 1"
    if (is.null(colnames(mca_result$var$coord))) colnames(mca_result$var$coord) <- "Dim 1"
  }
  MCAvar <- mca_result$var
  MCAind <- mca_result$ind

  # FactoMineR adds variable names to repeated levels and creates missing categories.
  fitted_levels <- lapply(mca_result$call$X, levels)
  level_names <- colnames(mca_result$call$Xtot)
  level_index <- rep(seq_along(variables), lengths(fitted_levels))
  LoadingTable <- as.data.frame(MCAvar$coord)
  level_index <- level_index[match(rownames(LoadingTable), level_names)]
  if (anyNA(level_index)) stop("Could not match MCA coordinates to fitted categories.")
  df_Plot <- LoadingTable %>%
    tibble::rownames_to_column("Level") %>%
    tidyr::pivot_longer(cols = dplyr::all_of(names(LoadingTable)),
                        names_to = "Dimension", values_to = "Coordinate")
  index <- level_index[match(df_Plot$Level, rownames(LoadingTable))]
  df_Plot$Display <- paste(vars_labels[index], df_Plot$Level, sep = " - ")
  p <- ggplot2::ggplot(df_Plot, ggplot2::aes(x = .data$Display, y = .data$Coordinate)) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$Display, y = 0, yend = .data$Coordinate)) +
    ggplot2::facet_wrap(~Dimension, nrow = 1) +
    ggplot2::coord_flip() +
    ggplot2::geom_hline(yintercept = 0) +
    ggplot2::labs(x = NULL, y = "Category coordinate") +
    ggplot2::theme_bw()
  if (is.null(VariableCategories)) {
    p <- p + ggplot2::geom_point()
  } else {
    df_Plot$Category <- VariableCategories[index]
    p <- p + ggplot2::geom_point(data = df_Plot, ggplot2::aes(colour = .data$Category))
  }

  # Map the original values by observation. FactoMineR may qualify category
  # names shared by several variables and give missing values their own level.
  category_map <- lapply(variables, function(v) {
    df_Map <- unique(data.frame(Value = as.character(DataSubset[[v]]),
                                Fitted = as.character(mca_result$call$X[[v]]),
                                stringsAsFactors = FALSE))
    if (anyDuplicated(df_Map$Value) || anyDuplicated(df_Map$Fitted)) {
      stop("Ambiguous MCA categories in ", v, ". Check the labels before fitting.")
    }
    df_Map
  })
  names(category_map) <- variables
  output <- .ScoreOutput(data, MCAind$coord, ReturnCombinedData)
  MCAind$coord <- output$Scores
  MCAind$cos2 <- as.matrix(MCAind$cos2)
  dimnames(MCAind$cos2) <- dimnames(MCAind$coord)

  return(list(p_scree = p_scree,
              mcaresults = mca_result,
              LoadingTable = LoadingTable,
              Scores = MCAind,
              ScoreNames = output$ScoreNames,
              CombinedData = output$CombinedData,
              Diagnostics = output$Diagnostics,
              Lollipop = p,
              CategoryMap = category_map))
}

#' @noRd
#' @export
CreateMCATable <- function(...) {
  lifecycle::deprecate_soft("22.0.0", "CreateMCATable()", "MCA_CreateObject()")
  MCA_CreateObject(...)
}
