#' Fit participant feature-set scores
#'
#' @description Calculate a score for each participant and feature set. Save the fitted
#' object to score another cohort using the same features and training
#' parameters.
#'
#' @param data Training measurements in participant rows.
#' @param feature_sets Named character lists, long FeatureSet and Variable columns,
#' mapped FeatureSets, GSEA leading edges, ORA contributors, signature Groups or WGCNA modules.
#' For outcome-selected scores, supply the original variables panel and validate on independent data.
#' @param method_strategies Optional named overrides for methods, using available, complete or impute.
#' @param exploratory Flag outcome-selected sets in metadata. Automatically enabled for enrichment inputs.
#' @param id_var Optional unique participant key.
#' @param methods One or more of mean_z, pca and ssgsea.
#' @param min_features Minimum eligible count.
#' @param min_coverage,min_observed,max_missing Minimum eligible/reference,
#'   minimum observed/eligible and maximum training feature missing fraction.
#' @param MissingDataStrategy Available means average observed z scores. PCA
#'   needs complete set rows and ssGSEA needs complete panel rows unless imputed.
#'   Complete also restricts mean scoring and scaling to complete set rows.
#' @param ImputeMethod Training median or mean before standardization.
#' @param codebook Optional Variable and Label columns for features and sets.
#' @param reference Named complete memberships or named sizes for coverage only.
#' @param variables Eligible candidate panel including ssGSEA background.
#'   Defaults to the union of requested members. Never include clinical metadata.
#'   Ordered factors selected here use level ranks (1, 2, 3, ...).
#' @param alpha,normalize GSVA rank exponent and range normalization. Ranks use
#'   supplied measurements (including any prior transformation), without z scaling.
#'   GSVA averages ties. A targeted panel changes the rank background. Range
#'   normalization depends on the cohort and sets and prevents independent projection.
#' @param plot_sets Sets for detailed plots (first ten by default).
#' @return A fitted list with Scores, CombinedData, Codebook, Membership, Coverage,
#'   ParticipantCoverage, exclusions, PCA summaries, MethodAgreement, Preprocessing,
#'   Metadata and Plots. PCA points toward positive summed loadings. Near cancellation
#'   uses the largest absolute loading as positive. Mixed signs merit inspection.
#'
#' @references
#' The ssGSEA option uses `GSVA::ssgseaParam()` and `GSVA::gsva()`.
#'
#' Hänzelmann S, Castelo R, Guinney J (2013). GSVA: gene set variation
#' analysis for microarray and RNA-Seq data. BMC Bioinformatics, 14, 7.
#' \doi{10.1186/1471-2105-14-7}
#'
#' @examples
#' fit <- FeatureSet_CreateScoreObject(iris, list(Flower = names(iris)[1:4]),
#'   methods = c("mean_z", "pca"))
#' FeatureSet_ProjectScores(fit, iris[1:3, ])
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Excluded rows retain NA scores. Existing columns are preserved. New names
#'   receive suffixes such as `_2` on conflict. See `ScoreNames` for the final names.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#' @param batch_size Optional positive integer limiting sets per fit. All batches share the panel. Normalized ssGSEA requires a single batch.
#' @seealso [FeatureSet_AnalyzeOutcomes()],
#'   [FeatureSet_ProjectScores()]
FeatureSet_CreateScoreObject <- function(
  data, feature_sets, id_var = NULL, methods = "mean_z",
  min_features = 2L, min_coverage = 0, min_observed = .8, max_missing = 1,
  MissingDataStrategy = c("available", "complete", "impute"), ImputeMethod = c("median", "mean"),
  codebook = NULL, reference = NULL, variables = NULL, alpha = .25, normalize = FALSE,
  plot_sets = NULL, batch_size = NULL, method_strategies = NULL, exploratory = FALSE, ReturnCombinedData = TRUE
) {
  methods <- unique(match.arg(methods, c("mean_z", "pca", "ssgsea"), several.ok = TRUE))
  strategy <- match.arg(MissingDataStrategy)
  impute <- match.arg(ImputeMethod)
  strategies <- stats::setNames(rep(strategy,length(methods)),methods)
  if (!is.null(method_strategies)) {
    if (is.null(names(method_strategies)) || anyDuplicated(names(method_strategies)) ||
        !all(names(method_strategies) %in% methods) || !all(method_strategies %in% c("available","complete","impute"))) stop("Invalid method_strategies.")
    strategies[names(method_strategies)] <- method_strategies
  }
  if (inherits(feature_sets,"feature_enrichment")) {
    exploratory <- TRUE
    if (!is.null(feature_sets$LeadingEdgeSets)) {
      if (is.null(variables)) variables <- names(feature_sets$Ranking)
      feature_sets <- feature_sets$LeadingEdgeSets
    } else {
      if (is.null(variables)) variables <- feature_sets$Background
      df_results <- feature_sets$Results
      feature_sets <- stats::setNames(df_results$Drivers,paste(df_results$Group,df_results$Key,sep="__"))
    }
  } else if (is.list(feature_sets) && !is.data.frame(feature_sets)) {
    if (is.list(feature_sets[["FeatureSets"]]) && !is.null(feature_sets[["FeatureSets"]])) {
      if (is.null(variables)) variables <- feature_sets$Panel
      feature_sets <- feature_sets$FeatureSets
    } else if (is.list(feature_sets[["Groups"]]) && !is.null(feature_sets[["Groups"]])) {
      if (is.null(variables)) variables <- unique(feature_sets$AllLoadings$Variable)
      feature_sets <- feature_sets$Groups
    } else if (is.data.frame(feature_sets[["modules"]])) {
      df_modules <- feature_sets$modules
      if (is.null(variables)) variables <- df_modules$Variable
      feature_sets <- split(df_modules$Variable,df_modules$Module)
      feature_sets[["grey"]] <- NULL
    }
  }
  CheckScoreData(data, id_var)
  limits <- c(min_coverage, min_observed, max_missing)
  if (any(!is.finite(limits) | limits < 0 | limits > 1) || min_features < 1 || min_features != floor(min_features)) stop("Invalid scoring thresholds.")
  if (is.data.frame(feature_sets)) {
    stopifnot(all(c("FeatureSet", "Variable") %in% names(feature_sets)), !anyNA(feature_sets$FeatureSet))
    feature_sets <- split(as.character(feature_sets$Variable), feature_sets$FeatureSet)
  }
  keys <- names(feature_sets)
  if (!is.list(feature_sets) || !length(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys) || !all(vapply(feature_sets, is.character, logical(1)))) stop("Supply uniquely named character sets.")
  vars_all <- unique(unlist(feature_sets, use.names = FALSE))
  if (anyNA(vars_all) || any(!nzchar(vars_all))) stop("Missing feature identifier.")
  if (is.null(variables)) variables <- vars_all
  if (anyDuplicated(variables) || anyNA(variables)) stop("Panel identifiers must be unique and complete.")
  variables <- setdiff(variables, id_var)
  if (!is.null(batch_size)) {
    if (length(batch_size) != 1 || !is.numeric(batch_size) || !is.finite(batch_size) ||
        batch_size < 1 || batch_size != floor(batch_size)) stop("Invalid batch_size.")
    if (length(keys) > batch_size) {
      if ("ssgsea" %in% methods && normalize) stop("Normalized ssGSEA requires one batch.")
      chunks <- split(keys, ceiling(seq_along(keys) / batch_size))
      batches <- unname(lapply(chunks, function(k) {
        part <- FeatureSet_CreateScoreObject(data, feature_sets[k], id_var, methods,
          min_features, min_coverage, min_observed, max_missing, strategy, impute,
          codebook, reference, variables, alpha, normalize, plot_sets = character(), method_strategies = strategies, exploratory = exploratory, ReturnCombinedData = FALSE)
        part$CombinedData <- part$Plots <- NULL
        part
      }))
      used <- names(data)
      for (i in seq_along(batches)) {
        part <- batches[[i]]
        resolved <- .ResolveScoreNames(part$ScoreNames, used)
        batches[[i]] <- .RenameFeatureScores(part, resolved)
        used <- c(used, resolved)
      }
      obj <- batches[[1]]
      obj$Metadata$feature_sets <- feature_sets
      obj$Metadata$plot_sets <- if (is.null(plot_sets)) utils::head(keys, 10) else plot_sets
      obj$Metadata$batch_size <- batch_size
      obj$Preprocessing <- do.call(c, lapply(batches, "[[", "Preprocessing"))
      if (anyDuplicated(names(obj$Preprocessing))) stop("Score name collision across batches.")
      for (field in c("Membership","Coverage","ExcludedSets","ExcludedFeatures","Loadings",
                      "ExplainedVariance","Codebook","ParticipantCoverage","MethodAgreement")) {
        parts <- lapply(batches, "[[", field)
        if (!all(vapply(parts, is.null, logical(1)))) obj[[field]] <- dplyr::bind_rows(parts)
      }
      extra <- lapply(batches, function(b) b$Scores[, setdiff(names(b$Scores), id_var), drop = FALSE])
      df_values <- do.call(cbind, extra)
      obj$Scores <- if (is.null(id_var)) df_values else cbind(data[id_var], df_values)
      output <- .ScoreOutput(data, df_values, ReturnCombinedData)
      obj$ScoreNames <- output$ScoreNames
      obj$Diagnostics <- output$Diagnostics
      obj["CombinedData"] <- list(output$CombinedData)
      obj$Plots <- FeatureScorePlots(obj)
      return(obj)
    }
  }
  df_original <- data
  maps <- .OrdinalMaps(data, variables)
  data <- .ApplyOrdinalMaps(data, maps)
  Reason <- function(v) {
    if (!v %in% names(data)) {
      return("Unavailable")
    }
    if (!v %in% variables) {
      return("Outside panel")
    }
    x <- data[[v]]
    if (!is.numeric(x) || any(is.infinite(x))) {
      return("Invalid measurement")
    }
    if (all(is.na(x))) {
      return("All missing")
    }
    if (mean(is.na(x)) > max_missing) {
      return("Missingness")
    }
    if (length(unique(x[!is.na(x)])) < 2) {
      return("Constant")
    }
    NA_character_
  }
  panel <- variables[is.na(vapply(variables, Reason, character(1)))]
  Label <- function(v) FeatureDisplayLabel(v, data, codebook)
  obj <- list(
    Metadata = list(
      id_var = id_var, methods = methods, strategy = strategy, impute = impute, strategies = strategies, exploratory = exploratory,
      min_observed = min_observed, min_features = min_features, min_coverage = min_coverage, max_missing = max_missing,
      panel = panel, alpha = alpha, normalize = normalize, reference = reference, feature_sets = feature_sets,
      plot_sets = if (is.null(plot_sets)) utils::head(keys, 10) else plot_sets
    ),
    Preprocessing = list(), Membership = NULL, Coverage = NULL, ExcludedSets = NULL, Loadings = NULL, ExplainedVariance = NULL, Codebook = NULL
  )
  if (any(strategies == "impute")) obj$Fill <- vapply(data[panel], if (impute == "median") stats::median else mean, numeric(1), na.rm = TRUE)
  panel_complete <- if ("ssgsea" %in% methods && strategies[["ssgsea"]] != "impute" && length(panel)) {
    stats::complete.cases(data[, panel, drop = FALSE])
  } else rep(TRUE, nrow(data))
  for (k in keys) {
    v <- feature_sets[[k]]
    reason <- vapply(v, Reason, character(1))
    reason[duplicated(v)] <- "Duplicate"
    obj$Membership <- dplyr::bind_rows(obj$Membership, tibble::tibble(FeatureSet = k, Variable = v, Reason = unname(reason)))
    ref <- unique(v)
    if (!is.null(reference)) {
      if (!k %in% names(reference)) stop("Missing reference for ", k)
      ref <- reference[[k]]
      if (!is.numeric(ref) && !all(v %in% ref)) stop("Reference omits requested members.")
    }
    size <- if (is.numeric(ref)) ref else length(unique(ref))
    if (length(size) != 1 || !is.finite(size) || size < length(unique(v)) || size != floor(size)) stop("Invalid reference size.")
    vars_set <- v[is.na(reason)]
    n <- length(vars_set)
    coverage <- if (size) n / size else 0
    obj$Coverage <- dplyr::bind_rows(obj$Coverage, data.frame(
      FeatureSet = k, Label = Label(k), Reference = size,
      Measured = length(intersect(v, names(data))), Eligible = n, Coverage = coverage
    ))
    for (m in methods) {
      strategy <- strategies[[m]]
      name <- make.names(paste(k, m, sep = "_"))
      name <- .ResolveScoreNames(name, c(names(data), names(obj$Preprocessing)))
      failure <- NULL
      if (n < min_features) {
        failure <- "Too few eligible features"
      } else if (coverage < min_coverage) {
        failure <- "Low coverage"
      } else if (m == "ssgsea") {
        if (n == length(panel)) failure <- "No background"
        if (!any(panel_complete)) failure <- "No complete participants"
      } else {
        x <- ScoreMatrix(data, vars_set, if (strategy == "impute") obj$Fill)
        if (strategy == "complete" || m == "pca") x <- x[stats::complete.cases(x), , drop = FALSE]
        if (nrow(x) < 2) {
          failure <- "Insufficient complete participants"
        } else {
          transform <- ZScore_CreateObject(as.data.frame(x, optional = TRUE), vars_set, RetainLabels = FALSE)
          if (any(!is.finite(transform$Parameters$SD) | transform$Parameters$SD <= 0)) failure <- "Insufficient variation"
        }
      }
      if (!is.null(failure)) {
        obj$ExcludedSets <- dplyr::bind_rows(obj$ExcludedSets, data.frame(FeatureSet = k, Method = m, Reason = failure))
        next
      }
      # Store only the numerical transform needed per set, avoiding full PCA reports.
      fit <- list(set = k, method = m, variables = vars_set)
      if (m != "ssgsea") {
        fit$parameters <- transform$Parameters
        z <- as.matrix(transform$ZScores)
        colnames(z) <- vars_set
      }
      if (m == "pca") {
        pc <- stats::prcomp(z, center = FALSE, scale. = FALSE, rank. = 1)
        w <- pc$rotation[, 1]
        ambiguous <- abs(sum(w)) < 1e-6
        fit$orientation <- if (ambiguous) "Largest absolute loading" else "Sum"
        fit$weights <- w * sign(if (ambiguous) w[which.max(abs(w))] else sum(w))
        obj$Loadings <- dplyr::bind_rows(obj$Loadings, data.frame(FeatureSet = k, Variable = vars_set, Label = vapply(vars_set, Label, character(1)), Loading = unname(fit$weights)))
        obj$ExplainedVariance <- dplyr::bind_rows(obj$ExplainedVariance, data.frame(FeatureSet = k, Variance = pc$sdev[1]^2 / sum(pc$sdev^2), Orientation = fit$orientation, Ambiguous = ambiguous, Mixed = any(fit$weights < 0)))
      }
      obj$Preprocessing[[name]] <- fit
      obj$Codebook <- dplyr::bind_rows(obj$Codebook, data.frame(Variable = name, Label = paste(Label(k), switch(m,
        mean_z = "mean Z",
        pca = "PC1",
        ssgsea = "ssGSEA"
      )), Category = k, Type = "Double", Method = m))
    }
  }
  obj$ExcludedFeatures <- obj$Membership[!is.na(obj$Membership$Reason), ]
  class(obj) <- "feature_set_score_obj"
  obj$OrdinalScores <- maps
  ApplyFeatureScores(obj, df_original, ReturnCombinedData)
}

CheckScoreData <- function(data, id) {
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) || (!is.null(id) && (!id %in% names(data) || anyNA(data[[id]]) || anyDuplicated(data[[id]]) || any(!nzchar(trimws(data[[id]])))))) stop("Require unique columns and complete unique IDs.")
}
ScoreMatrix <- function(data, vars_fit, fill) {
  x <- as.matrix(data[, vars_fit, drop = FALSE])
  if (length(vars_fit) && (!is.numeric(x) || any(is.infinite(x)))) stop("Invalid projection measurements.")
  if (!is.null(fill) && anyNA(x)) x[is.na(x)] <- fill[vars_fit][col(x)[is.na(x)]]
  x
}

#' Apply fitted feature-set transformations without refitting
#'
#' @description Apply the feature sets and scoring parameters from
#' [FeatureSet_CreateScoreObject()] to a new cohort. Check coverage before
#' comparing scores across cohorts.
#' @param object Object from [FeatureSet_CreateScoreObject()].
#' @param data New participant rows with training feature names.
#' @return Updated scoring object with new scores and coverage.
#'
#' @references
#' For ssGSEA, `GSVA::gsva()` calculates scores for the new samples.
#'
#' Hänzelmann S, Castelo R, Guinney J (2013). GSVA: gene set variation
#' analysis for microarray and RNA-Seq data. BMC Bioinformatics, 14, 7.
#' \doi{10.1186/1471-2105-14-7}
#'
#' @examples
#' fit <- FeatureSet_CreateScoreObject(iris,list(Flower=names(iris)[1:4]))
#' FeatureSet_ProjectScores(fit,iris[1,])
#' @param ReturnCombinedData If TRUE, append scores to the original data in input order.
#'   Projections use the fitted score names. Excluded rows retain NA scores.
#'   If a column already exists, the score gets a suffix such as `_2`. See `ScoreNames`.
#'   FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
#' @export
#' @seealso [FeatureSet_AnalyzeOutcomes()],
#'   [FeatureSet_CreateScoreObject()]
FeatureSet_ProjectScores <- function(object, data, ReturnCombinedData = TRUE) {
  meta <- object$Metadata
  CheckScoreData(data, meta$id_var)
  if (meta$normalize && "ssgsea" %in% meta$methods) stop("Cohort-normalized ssGSEA cannot be projected.")
  resolved <- .ResolveScoreNames(names(object$Preprocessing), names(data))
  object <- .RenameFeatureScores(object, resolved)
  ApplyFeatureScores(object, data, ReturnCombinedData)
}

.RenameFeatureScores <- function(obj, resolved) {
  old <- names(obj$Preprocessing)
  if (!length(old) || identical(old, resolved)) return(obj)
  Rename <- function(values) resolved[match(values, old)]
  names(obj$Preprocessing) <- resolved
  obj$Codebook$Variable <- Rename(obj$Codebook$Variable)
  if (!is.null(obj$Scores)) names(obj$Scores)[match(old, names(obj$Scores))] <- resolved
  if (nrow(obj$ParticipantCoverage) > 0L) obj$ParticipantCoverage$Variable <- Rename(obj$ParticipantCoverage$Variable)
  if (nrow(obj$MethodAgreement) > 0L) {
    obj$MethodAgreement$First <- Rename(obj$MethodAgreement$First)
    obj$MethodAgreement$Second <- Rename(obj$MethodAgreement$Second)
  }
  obj$ScoreNames <- resolved
  obj
}

ApplyFeatureScores <- function(obj, data, ReturnCombinedData) {
  df_original <- data
  data <- .ApplyOrdinalMaps(data, obj$OrdinalScores)
  meta <- obj$Metadata
  fits <- obj$Preprocessing
  Strategy <- function(m) if (is.null(meta$strategies)) meta$strategy else meta$strategies[[m]]
  df_scores <- data[, as.character(meta$id_var), drop = FALSE]
  obj$ParticipantCoverage <- obj$MethodAgreement <- NULL
  ss <- Filter(function(f) f$method == "ssgsea", fits)
  if (length(ss)) {
    if (!requireNamespace("GSVA", quietly = TRUE)) stop("Install Bioconductor GSVA >= 1.50 for ssGSEA.")
    x <- ScoreMatrix(data, meta$panel, if (Strategy("ssgsea") == "impute") obj$Fill)
    ok <- stats::complete.cases(x)
    if (any(ok)) {
      param <- GSVA::ssgseaParam(t(x[ok, , drop = FALSE]), lapply(ss, function(f) f$variables), alpha = meta$alpha, normalize = meta$normalize)
      enrichment <- GSVA::gsva(param, verbose = FALSE)
    }
  }
  coverage_rows <- list()
  for (name in names(fits)) {
    fit <- fits[[name]]
    v <- fit$variables
    observed <- rowSums(!is.na(data[, v, drop = FALSE]))
    prop <- observed / length(v)
    if (fit$method == "ssgsea") {
      score <- rep(NA_real_, nrow(data))
      if (any(ok)) score[ok] <- enrichment[name, ]
    } else {
      df_x <- as.data.frame(ScoreMatrix(data, v, if (Strategy(fit$method) == "impute") obj$Fill), optional = TRUE)
      z <- as.matrix(ZScore_Project(df_x, v, fit$parameters, RetainLabels = FALSE)$ZScores)
      score <- if (fit$method == "pca") drop(z %*% fit$weights) else rowMeans(z, na.rm = Strategy(fit$method) == "available")
    }
    score[prop < meta$min_observed | !is.finite(score)] <- NA_real_
    df_scores[[name]] <- as.numeric(score)
    coverage_rows[[name]] <- data.frame(
      ID = if (is.null(meta$id_var)) seq_len(nrow(data)) else data[[meta$id_var]],
      FeatureSet = fit$set, Variable = name, Observed = observed, Proportion = prop,
      Imputed = if (Strategy(fit$method) == "impute") length(v) - observed else 0, Scored = !is.na(score)
    )
  }
  obj$ParticipantCoverage <- dplyr::bind_rows(coverage_rows)
  obj$Scores <- df_scores
  output <- .ScoreOutput(df_original, df_scores[, as.character(names(fits)), drop = FALSE], ReturnCombinedData)
  obj$ScoreNames <- output$ScoreNames
  obj$Diagnostics <- output$Diagnostics
  obj["CombinedData"] <- list(output$CombinedData)
  obj$MethodAgreement <- dplyr::bind_rows(lapply(unique(obj$Codebook$Category), function(k) {
    vars_scores <- obj$Codebook$Variable[obj$Codebook$Category == k]
    if (length(vars_scores) < 2) {
      return(NULL)
    }
    dplyr::bind_rows(utils::combn(vars_scores, 2, function(pair) {
      x <- df_scores[[pair[1]]]
      y <- df_scores[[pair[2]]]
      ok <- stats::complete.cases(x, y)
      data.frame(FeatureSet = k, First = pair[1], Second = pair[2], N = sum(ok), Correlation = if (sum(ok) > 1) suppressWarnings(stats::cor(x[ok], y[ok])) else NA_real_)
    }, simplify = FALSE))
  }))
  obj$Plots <- FeatureScorePlots(obj)
  obj
}

FeatureScorePlots <- function(obj) {
  sets <- obj$Metadata$plot_sets
  cb <- obj$Codebook
  plots <- list(Coverage = ggplot2::ggplot(obj$Coverage, ggplot2::aes(.data$Coverage, .data$Label,
    text = FormatPlotTooltip(Set = .data$Label, Coverage = .data$Coverage))) +
    ggplot2::geom_col() +
    ggplot2::theme_bw())
  if (!nrow(obj$Scores) || !length(obj$Preprocessing)) {
    return(plots)
  }
  cb <- cb[cb$Category %in% sets, , drop = FALSE]
  if (!nrow(cb)) {
    return(plots)
  }
  df_x <- obj$Scores[, cb$Variable, drop = FALSE]
  names(df_x) <- make.unique(cb$Label)
  df_long <- utils::stack(df_x)
  plots$Completeness <- ggplot2::ggplot(data.frame(Label = names(df_x), Fraction = colMeans(!is.na(df_x))), ggplot2::aes(.data$Fraction, .data$Label,
    text = FormatPlotTooltip(Feature = .data$Label, Completeness = .data$Fraction))) +
    ggplot2::geom_col() +
    ggplot2::theme_bw()
  plots$Distributions <- ggplot2::ggplot(df_long, ggplot2::aes(.data$values, .data$ind)) +
    ggplot2::geom_boxplot(na.rm = TRUE) +
    ggplot2::labs(x = "Score", y = NULL) +
    ggplot2::theme_bw()
  df_cor <- as.data.frame(as.table(suppressWarnings(stats::cor(df_x, use = "pairwise.complete.obs"))))
  names(df_cor) <- c("First", "Second", "Correlation")
  plots$Correlation <- ggplot2::ggplot(df_cor, ggplot2::aes(.data$First, .data$Second, fill = .data$Correlation,
    text = FormatPlotTooltip(Row = .data$First, Column = .data$Second, Correlation = .data$Correlation))) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(limits = c(-1, 1)) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90))
  i <- as.integer(df_cor$First)
  j <- as.integer(df_cor$Second)
  df_pairs <- df_cor[i < j & cb$Category[i] == cb$Category[j], ]
  plots$Agreement <- ggplot2::ggplot(df_pairs, ggplot2::aes(.data$Correlation, interaction(.data$First, .data$Second, sep = " / "))) +
    ggplot2::geom_point() +
    ggplot2::labs(y = NULL) +
    ggplot2::theme_bw()
  if (!is.null(obj$ExplainedVariance)) {
    for (key in c("Loadings", "ExplainedVariance")) obj[[key]]$FeatureSet <- obj$Coverage$Label[match(obj[[key]]$FeatureSet, obj$Coverage$FeatureSet)]
    sets <- obj$Coverage$Label[match(sets, obj$Coverage$FeatureSet)]
    plots$ExplainedVariance <- ggplot2::ggplot(obj$ExplainedVariance, ggplot2::aes(.data$Variance, .data$FeatureSet,
      text = FormatPlotTooltip(Set = .data$FeatureSet, Variance = .data$Variance))) +
      ggplot2::geom_col() +
      ggplot2::theme_bw()
    plots$Loadings <- ggplot2::ggplot(obj$Loadings[obj$Loadings$FeatureSet %in% sets, ], ggplot2::aes(.data$Loading, .data$Label, colour = .data$FeatureSet,
      text = FormatPlotTooltip(Set = .data$FeatureSet, Feature = .data$Label, Loading = .data$Loading))) +
      ggplot2::geom_point() +
      ggplot2::theme_bw()
  }
  plots
}
