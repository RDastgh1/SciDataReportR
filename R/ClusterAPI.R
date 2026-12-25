#' Resolve supplied public arguments in their original promise environments
#' @param call Public call matched with expand.dots = FALSE.
#' @param frame Public function frame containing the argument promises.
#' @return Named supplied arguments, including expanded dots, without inventing
#'   omitted arguments or losing their original environments.
#' @noRd
.ClusterArguments <- function(call, frame) {
  supplied <- setdiff(names(as.list(call)[-1L]), "...")
  args <- stats::setNames(lapply(supplied, get, envir = frame, inherits = FALSE), supplied)
  if ("..." %in% names(call)) args <- c(args, eval(quote(list(...)), envir = frame))
  args
}

#' Derive reproducible independent cluster seeds
#' @param seed One finite integer seed.
#' @param som Whether to derive the SOM fitting streams.
#' @return Named internal seeds, preserving the historical default streams.
#' @noRd
.ClusterSeeds <- function(seed, som = FALSE) {
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != floor(seed) ||
      abs(seed) > .Machine$integer.max) stop("seed must be one finite integer.", call. = FALSE)
  Shift <- function(offset) as.integer((as.double(seed) + offset) %% .Machine$integer.max)
  if (som) list(seed_som = Shift(0), seed_mixture = Shift(-841100),
    seed_crossfit = Shift(2), seed_stability = Shift(1)) else
    list(seed = as.integer(seed), seed_stability = Shift(1))
}

#' Resolve mixture fitting controls
#' @param control Named list of engine controls.
#' @return Validated names with all defaults filled in; value validation is
#'   performed by the fitting worker before training.
#' @noRd
.ClusterMixtureControl <- function(control = list()) {
  defaults <- list(mixture_progress = FALSE, mixture_em_itmax = 1000L,
    mixture_em_tol = 1e-05, mixture_weighted_starts = 10L, mixture_bootstrap_n = 0L,
    mixture_timeout_seconds = 120, mixture_drop_zero_sd = TRUE,
    mixture_zero_sd_tol = 1e-08, skip_model_after_n_failures = 2L,
    slow_fit_seconds = 120)
  if (!is.list(control) || (length(control) && (is.null(names(control)) ||
      any(!nzchar(names(control))) || anyDuplicated(names(control))))) {
    stop("mixture_control must be a named list with unique names.", call. = FALSE)
  }
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown)) stop("Unknown mixture_control names: ", paste(unknown, collapse = ", "), call. = FALSE)
  defaults[names(control)] <- control
  defaults
}

#' Assemble the canonical model output
#' @param object Fitted model with row-aligned assignment results.
#' @param input_columns Original input names for native person-table ordering.
#' @return Model with DataWithClusters as its assignment table, one Stability,
#'   plots$fit_plot, and configuration recorded in Specification.
#' @noRd
.ClusterCompactModel <- function(object, input_columns = character()) {
  individual <- object$ModelFit$individual
  if (!is.null(individual)) {
    index <- if (".row_id" %in% names(individual) && ".row_id" %in% names(object$DataWithClusters))
      match(object$DataWithClusters$.row_id, individual$.row_id) else seq_len(nrow(object$DataWithClusters))
    for (column in setdiff(names(individual), names(object$DataWithClusters))) {
      object$DataWithClusters[[column]] <- individual[[column]][index]
    }
  }
  object$ModelFit$individual <- NULL
  if (!is.null(object$fit_plot)) object$plots$fit_plot <- object$fit_plot
  object$fit_plot <- NULL
  if (is.null(object$Specification)) object$Specification <- list()
  if (!is.null(object$Preprocessing)) object$Specification$preprocessing <- utils::modifyList(
    object$Preprocessing, object$Specification$preprocessing %||% list(), keep.null = TRUE)
  object$Preprocessing <- NULL
  object$ZScoreType <- NULL
  for (name in grep("^ModelInfo", names(object), value = TRUE)) {
    if (is.null(object$Stability)) object$Stability <- object[[name]]$Stability
    object[[name]]$Stability <- NULL
    if (!is.null(object[[name]]$settings)) {
      object$Specification$model_settings[[name]] <- object[[name]]$settings
      object[[name]]$settings <- NULL
    }
  }
  if (!is.null(object$ModelInfo_SOM)) {
    if (!is.null(object$ModelInfo_SOM$training)) object$Specification$preprocessing$SOMTraining <- object$ModelInfo_SOM$training
    if (!is.null(object$ModelInfo_SOM$som_grid_info)) object$Specification$preprocessing$SOM <- object$ModelInfo_SOM$som_grid_info
    object$ModelInfo_SOM$training <- object$ModelInfo_SOM$som_grid_info <- NULL
    object$ModelInfo_SOM$SOMFit$table <- NULL
    crossfit <- object$ModelInfo_SOM$ProjectionReference$crossfit
    if (!is.null(crossfit)) {
      if (!is.null(crossfit$folds)) object$Specification$crossfit <- list(crossfit_folds = crossfit$folds)
      if (!is.null(crossfit$seed)) object$Specification$seeds$seed_crossfit <- crossfit$seed
      object$ModelInfo_SOM$ProjectionReference$crossfit$folds <- NULL
      object$ModelInfo_SOM$ProjectionReference$crossfit$seed <- NULL
    }
    object$ModelInfo_MClust$node_weighting <- NULL
    if (!is.null(object$ModelInfo_MClust$diagnostics$lpa_preprocess)) {
      config <- c(names(.ClusterMixtureControl()), "model_min_nodes_per_cluster", "model_min_nodes_per_variable", "node_weighting")
      object$ModelInfo_MClust$diagnostics$lpa_preprocess[config] <- NULL
    }
    for (column in c("Flag_Outlier", "Flag_Unusual", "Flag_BeyondTraining")) object$DataWithClusters[[column]] <- NULL
    people <- object$DataWithClusters
    boundary <- if (is.null(people$Flag_BoundaryParticipant)) rep(FALSE, nrow(people)) else
      people$Flag_BoundaryParticipant %in% TRUE
    object$DataWithClusters$FitClass <- .ClusterFitClass(ifelse(is.na(people$SOM_Node),
      "Not mapped (incomplete data)", ifelse(boundary,
        "Uncertain membership", "Good fit")))
  }
  if (!is.null(object$Stability$settings)) {
    object$Specification$stability <- object$Stability$settings
    object$Stability$settings <- NULL
  }
  object$Specification$candidate_grid <- NULL
  if (!is.null(object$ModelInfo_SOM)) {
    if (is.null(object$Specification$variable_labels)) object$Specification$variable_labels <-
      stats::setNames(vapply(object$vars_used, function(variable)
        .ClusterVariableLabel(object$DataWithClusters, variable), character(1)), object$vars_used)
    policy <- .SOMDistancePolicy(sum(is.finite(object$DataWithClusters$SOM_Distance_CrossFit)), training = TRUE)
    object$Specification$distance_fit <- policy
    object$DataWithClusters <- .SOMPersonFit(object$DataWithClusters, policy,
      .SOMAssessesMembership(object), training = TRUE)
    object$DataWithClusters <- .ClusterPersonLabels(object$DataWithClusters, object$Specification$variable_labels)
    if (!is.null(object$ModelInfo_MClust)) {
      object$ModelInfo_MClust$fit_table <- .ClusterMixtureTable(object$ModelInfo_MClust$fit_table)
      object$ModelInfo_MClust$AHP$ahp_best_row <- .ClusterMixtureTable(object$ModelInfo_MClust$AHP$ahp_best_row)
    }
  }
  object <- .ClusterNativeModel(object, input_columns)
  object <- .ClusterIntegerCounts(object, c(object$vars_used, object$id_var))
  object$DataWithClusters <- .ClusterPersonLabels(object$DataWithClusters, object$Specification$variable_labels)
  if (!is.null(object$ModelInfo_SOM)) object$DataWithClusters$SOM_Distance <- NULL
  if (!is.null(object$id_var)) object$DataWithClusters$.row_id <- NULL
  if (!is.null(object$Specification$preprocessing$SOMTraining))
    object$Specification$preprocessing$SOMTraining$seed <- NULL
  if (!is.null(object$Specification$seeds$seed)) object$Specification$seeds$seed <- NULL
  if (!is.null(object$Specification$stability)) {
    object$Specification$stability[c("seed", "seed_stability")] <- NULL
    if (!is.null(object$Specification$stability$som_training))
      object$Specification$stability$som_training$initialization_seed <- NULL
  }
  object$plots <- .ClusterCleanPlotLabels(object$plots)
  if (!is.null(object$ModelFit)) object$ModelFit$plots <- .ClusterCleanPlotLabels(object$ModelFit$plots)
  if (!is.null(object$Stability)) object$Stability$plots <- .ClusterCleanPlotLabels(object$Stability$plots)
  object
}

#' Assemble the canonical projection output
#' @param object Projection with a ProjectionFit contract.
#' @param training Training person table for cluster shares.
#' @param id_var Optional user identifier; suppresses the visible internal row key.
#' @return Projection retaining summary, with probabilities and groups under
#'   ProjectionFit and no top-level ModelFit or NoveltyGroups.
#' @noRd
.ClusterCompactProjection <- function(object, training = NULL, id_var = NULL) {
  object$id_var <- id_var
  if (!is.null(object$Preprocessing)) object$Specification$preprocessing <- object$Preprocessing
  object$Preprocessing <- NULL
  # Input rows and covariates remain canonical; merge row-aligned diagnostics.
  for (individual in list(object$ProjectionFit$individual, object$ModelFit$individual)) {
    if (is.null(individual)) next
    index <- if (".row_id" %in% names(individual) && ".row_id" %in% names(object$DataWithClusters))
      match(object$DataWithClusters$.row_id, individual$.row_id) else seq_len(nrow(object$DataWithClusters))
    for (column in setdiff(names(individual), names(object$DataWithClusters)))
      object$DataWithClusters[[column]] <- individual[[column]][index]
  }
  object$ProjectionFit$individual <- object$ModelFit$individual <- NULL
  if (!is.null(object$ModelFit$plots)) object$ProjectionFit$plots <- utils::modifyList(
    object$ProjectionFit$plots %||% list(), object$ModelFit$plots, keep.null = TRUE)
  for (name in setdiff(names(object$ModelFit), "plots")) object$ProjectionFit[[name]] <- object$ModelFit[[name]]
  if (!is.null(object$NoveltyGroups)) object$ProjectionFit$groups <- object$NoveltyGroups
  object$ModelFit <- object$NoveltyGroups <- NULL
  if (!is.null(object$Specification$projection$seed_novelty)) {
    object$Specification$seeds <- object$Specification$projection[c("seed_novelty", "seed_benchmark")]
    object$Specification$projection[c("seed_novelty", "seed_benchmark")] <- NULL
  }
  object$Specification$candidate_grid <- NULL
  if (!is.null(object$ModelInfo_SOM)) {
    settings <- object$Specification$projection
    policy <- .SOMDistancePolicy(sum(is.finite(training$SOM_Distance_CrossFit)),
      settings$unusual_alpha %||% .01, settings$outlier_alpha %||% .001, inform = FALSE)
    object$Specification$projection$distance_fit <- policy
    object$DataWithClusters <- .SOMPersonFit(object$DataWithClusters, policy, .SOMAssessesMembership(object))
    object$ProjectionFit$fit_table <- .ClusterPersonFitTable(object$DataWithClusters)
    object$ProjectionFit$plots$projection_fit_class_bar <- .ClusterFitClassPlot(object$DataWithClusters$FitClass)
  }
  object$ProjectionFit$summary <- .ClusterProjectionSnapshot(object, training)
  DiagnosticTables <- function(value) {
    if (is.data.frame(value)) return(.ClusterDiagnosticNames(value, c(id_var, object$vars_used, colnames(object$ModelInfo_SOM$som_codes))))
    if (!is.list(value) || inherits(value, c("ggplot", "ggplot2::ggplot", "plotly", "htmlwidget"))) return(value)
    # structure keeps Cluster_CompareStructure() names (P_Holm), which its plot/print methods use
    for (name in setdiff(names(value), c("plots", "policy", "structure"))) value[name] <- list(DiagnosticTables(value[[name]]))
    value
  }
  object$ProjectionFit <- DiagnosticTables(object$ProjectionFit)
  object <- .ClusterIntegerCounts(object, c(object$vars_used, id_var))
  object$DataWithClusters <- .ClusterPersonLabels(object$DataWithClusters, object$Specification$variable_labels)
  if (!is.null(id_var)) object$DataWithClusters$.row_id <- NULL
  if (!is.null(object$ModelInfo_SOM)) object$ProjectionFit$plots <-
    c(object$ProjectionFit$plots, .SOMMapStaticPlots(object))
  object
}

#' Summarize a projected cohort in a single table
#' @param object Canonical projection object.
#' @param training Training person table, used for cluster shares.
#' @return Tibble with plain Metric labels, character Value, integer N and OutOf.
#' @noRd
.ClusterProjectionSnapshot <- function(object, training = NULL) {
  people <- object$DataWithClusters
  n <- nrow(people)
  mapped <- if ("SOM_Node" %in% names(people)) !is.na(people[["SOM_Node"]]) else !is.na(people[["Cluster"]])
  m <- sum(mapped)
  rows <- list()
  Add <- function(label, value, count = NA_integer_, denominator = NA_integer_, note = NA_character_) {
    rows[[length(rows) + 1L]] <<- dplyr::tibble(Metric = label,
      Value = as.character(value), N = as.integer(count), OutOf = as.integer(denominator), Note = note)
  }
  Share <- function(count, denominator) if (!is.na(count) && denominator > 0)
    sprintf("%.1f%%", 100 * count / denominator) else NA_character_
  Add("People projected", n, n, n)
  Add("Mapped", m, m, n)
  Add("Not mapped (incomplete data)", n - m, n - m, n)
  for (column in c("DistanceFit", "Membership")) {
    if (!column %in% names(people)) next
    for (level in levels(people[[column]])) {
      count <- sum(people[[column]][mapped] == level, na.rm = TRUE)
      Add(paste0(column, ": ", level), Share(count, m), count, m)
    }
  }
  fit_class <- people[["FitClass"]] %||% people[["Projection_Fit_Class"]]
  for (level in intersect(c("Good fit", "Member of candidate new group", "Not mapped (incomplete data)"),
      unique(c(levels(fit_class), as.character(stats::na.omit(fit_class)))))) {
    count <- sum(as.character(fit_class) == level, na.rm = TRUE)
    Add(paste0("FitClass: ", level), Share(count, n), count, n)
  }
  flags <- c("Flag_Outlier", "Flag_Unusual", "Flag_BeyondTraining", "Flag_NewGroupMember")
  if ("DistanceFit" %in% names(people)) flags <- setdiff(flags, "Flag_Outlier")
  reference_scores <- training[["SOM_Distance_CrossFit"]]
  cutoff <- object$Specification$projection$distance_fit$outlier_cutoff
  finite_reference <- reference_scores[is.finite(reference_scores)]
  same_tail <- length(finite_reference) && length(cutoff) &&
    cutoff < (1 + sum(finite_reference == max(finite_reference))) / (length(finite_reference) + 1)
  if (same_tail) flags <- setdiff(flags, "Flag_BeyondTraining")
  for (flag in flags) {
    label <- c(Flag_BoundaryParticipant = "Boundary", Flag_Outlier = "Outliers",
      Flag_Unusual = "Unusual profiles", Flag_BeyondTraining = "Beyond training",
      Flag_NewGroupMember = "New-group members")[[flag]]
    count <- if (m && flag %in% names(people)) sum(people[[flag]][mapped] %in% TRUE) else NA_integer_
    if (flag == "Flag_Unusual" && (!is.null(object$ModelInfo_SOM) ||
        (isTRUE(object$ProjectionParameters$som) && !is.null(object$ProjectionFit$missingness)))) {
      alpha <- object$Specification$projection$group_screen_alpha %||% .05
      label <- paste0("New-group screen (NoveltyP \u2264 ", alpha, ")")
      Add(label, Share(count, m), count, m, paste0("Used only to search for new groups; about ", 100 * alpha, "% expected by chance (finite-reference resolution applies)."))
    } else Add(label, Share(count, m), count, m,
      if (flag == "Flag_BeyondTraining") "Strictly beyond every reference score; Outlier can also include other upper-tail scores." else NA_character_)
  }
  groups <- object$ProjectionFit$groups$groups
  count <- if (m && !is.null(groups[["Candidate"]])) sum(groups[["Candidate"]] %in% TRUE) else if (m && !is.null(groups)) 0L else NA_integer_
  Add("Candidate new groups", count, count)
  Median <- function(column) {
    values <- people[[column]]
    if (is.null(values) || !any(is.finite(values))) NA_real_ else stats::median(values[is.finite(values)])
  }
  Probability <- function(value) if (is.finite(value)) sprintf("%.3f", value) else NA_character_
  Add("Median NoveltyP", Probability(Median("NoveltyP")))
  Add("Median distance percentile", Probability(Median("SOMDist_percentile_train")))
  verdict <- object$ProjectionFit$cohort_verdict %||% NA_character_
  if (!is.na(verdict)) {
    # Split only before effects, preserving the prevalence caveats in full.
    effects <- strsplit(verdict, paste0("; (?=(?:Distance shift|Distance distribution|",
      "Excess share below group-screen alpha|Node occupancy|Cluster prevalence)(?: =|:))"), perl = TRUE)[[1L]]
    known <- unique(object$ProjectionFit$cohort_shift$Test)
    found <- sub(" =.*$|:.*$", "", effects) %in% known
    if (length(known) && !any(found)) {
      for (i in seq_along(known)) {
        label <- known[[i]]
        if (label %in% c("Node occupancy", "Cluster prevalence"))
          label <- object$ProjectionFit$cohort_shift$EffectName[[i]]
        Add(paste0("Cohort shift: ", label), NA_character_, note = verdict)
      }
    }
    for (effect in if (length(known) && !any(found)) character() else effects) {
      label <- sub(" =.*$|:.*$", "", effect)
      is_effect <- label %in% object$ProjectionFit$cohort_shift$Test
      effect_label <- label
      if (label %in% c("Node occupancy", "Cluster prevalence") &&
          "EffectName" %in% names(object$ProjectionFit$cohort_shift)) {
        effect_label <- object$ProjectionFit$cohort_shift$EffectName[
          match(label, object$ProjectionFit$cohort_shift$Test)]
      }
      text <- effect
      if (is_effect) {
        prefix <- paste0(label, " = ")
        if (!startsWith(text, prefix)) prefix <- paste0(label, ": ")
        text <- substring(text, nchar(prefix) + 1L)
      }
      note <- NA_character_
      if (is_effect && grepl("; ", text, fixed = TRUE)) {
        note <- sub("^[^;]*; ", "", text)
        text <- sub(";.*$", "", text)
      }
      Add(if (is_effect) paste0("Cohort shift: ", effect_label) else "Cohort verdict", text, note = note)
    }
  } else Add("Cohort verdict", NA_character_)
  drift <- object$ProjectionFit$variable_drift
  # Shared SOM projectors may already have passed the public schema boundary.
  for (pair in list(c("ShareOfExcess", "share_of_excess"), c("ExcessSqResidual", "excess_sq_residual"))) {
    if (pair[1] %in% names(drift) && !pair[2] %in% names(drift)) names(drift)[names(drift) == pair[1]] <- pair[2]
  }
  if (!is.null(drift[["share_of_excess"]])) drift <- drift[order(-drift[["share_of_excess"]], na.last = TRUE), , drop = FALSE]
  excess <- drift[["excess_sq_residual"]]
  no_excess <- !is.null(excess) && any(is.finite(excess)) &&
    sum(excess[is.finite(excess)]) <= 0
  if (no_excess) {
    Add("Excess residual contribution 1", "none")
    Add("Excess residual contribution 2", NA_character_)
    Add("Excess residual contribution 3", NA_character_)
  } else {
    for (i in 1:3) {
      available <- !is.null(drift[["share_of_excess"]]) && nrow(drift) >= i && is.finite(drift[["share_of_excess"]][[i]])
      Add(paste0("Excess residual contribution ", i), if (available)
        paste0(if ("Label" %in% names(drift) && !is.na(drift[["Label"]][[i]]))
          drift[["Label"]][[i]] else drift[["Variable"]][[i]], ": ",
          sprintf("%.1f%%", 100 * drift[["share_of_excess"]][[i]])) else NA_character_)
    }
  }
  probability_clusters <- sub("^(SoftProb_|NodeProb_|Prob_)", "",
    grep("^(SoftProb_|NodeProb_|Prob_)[0-9]+$", names(people), value = TRUE))
  clusters <- unique(stats::na.omit(c(as.character(people[["Cluster"]]), as.character(training[["Cluster"]]),
    as.character(object$ProjectionFit$node$Cluster), probability_clusters)))
  clusters <- if (all(grepl("^[0-9]+$", clusters))) clusters[order(as.integer(clusters))] else sort(clusters)
  training_n <- sum(!is.na(training[["Cluster"]]))
  for (cluster in clusters) {
    count <- if (m) sum(as.character(people[["Cluster"]][mapped]) == cluster, na.rm = TRUE) else NA_integer_
    Add(paste0("Cluster ", cluster, " share: projected"), Share(count, m), count, m)
    count <- if (training_n) sum(as.character(training[["Cluster"]]) == cluster, na.rm = TRUE) else NA_integer_
    Add(paste0("Cluster ", cluster, " share: training"), Share(count, training_n), count, training_n)
  }
  dplyr::bind_rows(rows)
}

#' Dispatch public constructor arguments to the private worker
#' @param call Matched public call.
#' @param worker Private fitting function.
#' @param frame Public call frame, preserving supplied versus default arguments.
#' @return Canonical fitted model.
#' @noRd
.ClusterRunModel <- function(call, worker, frame) {
  started <- proc.time()[["elapsed"]]
  args <- .ClusterArguments(call, frame)
  threshold <- intersect(c("pca_variance_threshold", "mca_variance_threshold"), names(formals(worker)))
  if (length(threshold)) {
    # do.call() may supply the public function itself as the call head.
    constructor <- sub("^[.]", "", as.character(substitute(worker)))
    percent <- threshold == "mca_variance_threshold"
    for (old in intersect(names(args), c("components", threshold))) {
      current <- if (old == "components") "n_components" else "variance_threshold"
      if (current %in% names(args)) stop("Supply only one of ", old, " and ", current, ".")
      lifecycle::deprecate_warn("23.0.0", paste0(constructor, "(", old, ")"),
        paste0(constructor, "(", current, ")"),
        details = if (old == "mca_variance_threshold") "Divide the old percentage by 100.")
    }
    if ("n_components" %in% names(args)) names(args)[names(args) == "n_components"] <- "components"
    .ValidateComponentCount(args$components)
    if ("variance_threshold" %in% names(args)) {
      .ValidateProportion(args$variance_threshold, "variance_threshold", FALSE)
      args[[threshold]] <- args$variance_threshold * if (percent) 100 else 1
      args$variance_threshold <- NULL
    }
  }
  ordinal_maps <- list()
  categorical <- identical(worker, .CreateClusterModel_Gower_PAM) ||
    identical(worker, .CreateClusterModel_MCA_MClust) || identical(worker, .CreateClusterModel_LatentClass)
  if (!categorical && is.character(args$variables)) {
    ordinal_maps <- .OrdinalMaps(args$data, args$variables)
    args$data <- .ApplyOrdinalMaps(args$data, ordinal_maps)
  }
  som <- identical(worker, .CreateClusterModel_SOM_MClust)
  shared_som <- !som && "seed_som" %in% names(formals(worker))
  if (shared_som) {
    forwarded <- names(formals(CreateClusterModel_SOM_MClust))
    known <- union(names(formals(worker)), forwarded)
    unknown <- setdiff(names(args), known)
    if (length(unknown)) stop("Unknown SOM fitting argument(s): ",
      paste(unknown, collapse = ", "), call. = FALSE)
    if (!is.null(args$map_from) && !identical(match.arg(get("method", frame), c("exploratory", "finalize")), "finalize")) {
      stop("map_from is used with method = 'finalize'.", call. = FALSE)
    }
    removed <- intersect(names(args), c(names(.ClusterMixtureControl()),
      "novelty_alpha", "group_screen_alpha", ".compute_crossfit", ".NodeClusterFn", ".CandidatePairs",
      "candidate_min_nodes_per_cluster", "min_nodes_per_parameter", "min_participants_per_node",
      "seed_som", "seed_kmeans", "seed_hdbscan", "seed_stability", "seed_crossfit"))
    if (length(removed)) stop("Unknown arguments: ", paste(removed, collapse = ", "), call. = FALSE)
    control <- .ClusterMixtureControl(args$mixture_control %||% list())
    args$mixture_control <- NULL
    # Node-clustering workflows do not fit a mixture. Keep resolved controls
    # in Specification without forwarding mixture-engine knobs into refits.
  }
  if (som) {
    seeds <- .ClusterSeeds(get("seed", frame), TRUE)
    control <- .ClusterMixtureControl(get("mixture_control", frame))
    args[c("seed", "mixture_control")] <- NULL
    args <- c(args, seeds, control)
  } else if (shared_som) {
    seeds <- .ClusterSeeds(get("seed", frame), TRUE)
    args$seed <- NULL
    if (identical(worker, .CreateClusterModel_SOM_HDBSCAN)) {
      seeds$seed_hdbscan <- seeds$seed_mixture
      seeds$seed_stability <- as.integer((as.double(seeds$seed_hdbscan) + 1) %% .Machine$integer.max)
    } else if (identical(worker, .CreateClusterModel_SOM_KMeans)) {
      seeds$seed_kmeans <- seeds$seed_mixture
    }
    seeds$seed_mixture <- NULL
    args <- c(args, seeds)
  } else if ("seed" %in% names(formals(worker))) {
    seeds <- .ClusterSeeds(get("seed", frame))
    args$seed <- NULL
    args <- c(args, seeds)
  } else if ("seed_stability" %in% names(formals(worker))) {
    seeds <- list(seed_stability = .ClusterSeeds(get("seed", frame))$seed_stability)
    args$seed <- NULL
    args <- c(args, seeds)
  } else seeds <- NULL
  native <- !som && !shared_som
  crossfit_folds <- if (native) get("crossfit_folds", frame) else NULL
  if (native) {
    args$crossfit_folds <- NULL
    selected_args <- c(k = "final_k", model = "final_model", minPts = "final_minPts",
      epsilon = "final_cluster_selection_epsilon")
    for (name in intersect(names(args), names(selected_args))) {
      value <- args[[name]]
      if (!is.null(value)) {
        if (!identical(match.arg(get("method", frame), c("exploratory", "finalize")), "finalize"))
          stop(name, " is a finalize setting.", call. = FALSE)
        target <- selected_args[[name]]
        if (!is.null(args[[target]])) stop("Supply only one of ", name, " and ", target, ".", call. = FALSE)
        args[[target]] <- value
      }
      args[[name]] <- NULL
    }
    boundary <- NULL
    if (exists("boundary_margin_threshold", frame, inherits = FALSE)) {
      boundary <- list(boundary_margin_threshold = get("boundary_margin_threshold", frame),
        boundary_entropy_threshold = get("boundary_entropy_threshold", frame))
      if (any(!vapply(boundary, function(x) is.numeric(x) && length(x) == 1L &&
          is.finite(x) && x >= 0 && x <= 1, logical(1))))
        stop("Boundary thresholds must be finite numbers between zero and one.", call. = FALSE)
      args[names(boundary)] <- NULL
    }
  }
  if (!is.null(args$map_from)) args$map_from <- .ClusterWorkingModel(args$map_from)
  out <- do.call(worker, args)
  if (som || shared_som) seeds$seed_som <- out$ModelInfo_SOM$training$seed %||%
    out$Specification$seeds$seed_som
  if (!is.null(seeds)) out$Specification$seeds <- seeds
  if (!is.null(seeds)) out$Specification$seed <- get("seed", frame)
  if (exists("control", inherits = FALSE)) out$Specification$mixture_control <- control
  if (native && !is.null(boundary)) out$Specification$projection <- boundary
  out <- .ClusterCompactModel(out, if (native) names(get("data", frame)) else character())
  if (inherits(out, "Pipeline_MCA_MClust") && identical(out$method, "finalize")) {
    people <- out$DataWithClusters
    distinct_n <- nrow(unique(people[!is.na(people$Cluster), out$vars_used, drop = FALSE]))
    k <- out$Specification$selected$k
    if (distinct_n < 10L * k) message("MCA + Mclust: ", distinct_n,
      " distinct response patterns (< 10 x k = ", 10L * k,
      "); repeated MCA coordinates can give near-1 conditional membership probabilities. These are not external certainty estimates.")
  }
  if (native && isTRUE(.NativeCalibrationState$enabled)) out <- .NativeCrossFit(out, worker, args,
    crossfit_folds, as.integer((as.double(get("seed", frame)) + 2) %% .Machine$integer.max))
  if (identical(out$method, "finalize") && isTRUE(.NativeCalibrationState$enabled))
    out <- .ClusterAttachSynthetic(out)
  if (length(ordinal_maps)) {
    out$Specification$OrdinalScores <- ordinal_maps
    out$DataWithClusters <- .RestoreOrdinalColumns(out$DataWithClusters, get("data", frame), ordinal_maps)
  }
  out$Specification$timing$fitting_seconds <- unname(proc.time()[["elapsed"]] - started)
  out
}

#' Dispatch projection arguments without changing random streams
#' @param call Matched public call.
#' @param worker Private projection method.
#' @param frame Public call frame.
#' @return Canonical projection object.
#' @noRd
.ClusterProjectionState <- new.env(parent = emptyenv())
.ClusterProjectionState$depth <- 0L

.ClusterParameterSeed <- function(source, mask, seed, code) {
  .ClusterSeeds(seed)
  # Native unmasked prediction retains the existing engines' random tie rule
  # and caller stream. Masked rules and SOM work retain isolated streams.
  if (!length(mask) && !isTRUE(source$ProjectionParameters$som)) return(force(code))
  .WithClusterSeed(seed, code)
}

.ClusterRunProjection <- function(call, worker, frame) {
  started <- proc.time()[["elapsed"]]
  Finish <- function(out) {
    out$DataWithClusters <- .ProjectionPersonFit(out$DataWithClusters)
    out$DataWithClusters <- .RestoreOrdinalColumns(out$DataWithClusters, original, ordinal_maps)
    out$Specification$timing$projection_seconds <- unname(proc.time()[["elapsed"]] - started)
    out
  }
  depth <- .ClusterProjectionState$depth
  .ClusterProjectionState$depth <- depth + 1L
  on.exit(.ClusterProjectionState$depth <- depth, add = TRUE)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()) else
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  source <- get("object", frame)
  df_New <- get("data", frame)
  if (!is.data.frame(df_New)) stop("data must be a data frame.", call. = FALSE)
  supplied <- names(as.list(call))
  if ("missing_variables" %in% supplied)
    message("missing_variables is deprecated in 21.38.0; absent columns are masked automatically.")
  mapping <- get("vars_cluster", frame)
  original <- df_New
  ordinal_maps <- source$Specification$OrdinalScores
  if (!is.null(source$Specification$OrdinalLevels)) {
    ordinal_maps <- lapply(source$Specification$OrdinalLevels, .OrdinalRanks)
  }
  vars_Input <- source$vars_used
  if (identical(source$Specification$preprocessing$ZScoreType, "PreZScored") ||
      identical(source$ProjectionParameters$scaling_type, "PreZScored")) {
    vars_Input <- source$ZScoreVars %||% source$ProjectionParameters$z_variables
    if (!is.null(names(mapping)) && all(names(mapping) %in% source$vars_used))
      names(mapping) <- vars_Input[match(names(mapping), source$vars_used)]
  }
  df_New <- .ClusterMapProjectionColumns(df_New, vars_Input, mapping)
  df_New <- .ApplyOrdinalMaps(df_New, ordinal_maps)
  invalid <- rep(FALSE, nrow(df_New))
  for (v in intersect(vars_Input, names(df_New))) if (is.numeric(df_New[[v]]))
    invalid <- invalid | is.infinite(df_New[[v]]) | is.nan(df_New[[v]])
  if (any(invalid)) df_New <- .SOMFiniteData(df_New, vars_Input)
  min_observed <- get("min_observed", frame)
  if (length(min_observed) != 1L || !is.numeric(min_observed) || !is.finite(min_observed) || min_observed < 0 || min_observed > 1)
    stop("min_observed must be a proportion between zero and one.", call. = FALSE)
  mask <- source$vars_used[!vars_Input %in% names(df_New)]
  mask <- .ClusterValidateMask(source$vars_used, mask)
  if (length(mask) || anyNA(df_New[, intersect(vars_Input, names(df_New)), drop = FALSE])) {
    out <- .ClusterPatternProjection(source, df_New,
      call, worker, frame, min_observed, original, invalid)
    if (!is.null(mapping)) out$Specification$projection$vars_cluster <- mapping
    return(Finish(out))
  }
  if (!is.null(source$ProjectionParameters)) {
    if (length(mask) && grepl("PCA_|MCA_", .ClusterProjectionParameters(source)$pipeline)) {
      warning("Masked PCA/MCA projection uses least-squares scores: this is the weakest case and works only if the remaining variables capture the components.", call. = FALSE)
      parameters <- .ClusterProjectionParameters(source)
      basis <- if (!is.null(parameters$pca)) parameters$pca$loadings[setdiff(source$vars_used, mask), , drop = FALSE] else
        parameters$mca$weights[parameters$mca$item %in% setdiff(source$vars_used, mask), , drop = FALSE]
      if (qr(basis)$rank < ncol(basis)) warning("Observed loadings are rank deficient; using minimum-norm least-squares scores.", call. = FALSE)
    }
    Optional <- function(name, default) if (exists(name, frame, inherits = FALSE)) get(name, frame) else default
    out <- .ClusterParameterSeed(source, mask, get("seed", frame), .ClusterParameterProjection(source, df_New, mask,
      get("mask_recovery_threshold", frame), Optional("unusual_alpha", .01), Optional("outlier_alpha", .001),
      get("seed", frame), Optional("structure_test", TRUE), Optional("structure_n_perm", 2000L),
      Optional("ClusterVariableName", source$ClusterVariableName), Optional("group_screen_alpha", .05),
      Optional("novel_group_min_n", 10L), Optional("novel_group_min_screens", 2L),
      Optional("novel_group_min_overlap", .5), Optional("benchmark_resamples", 500L),
      Optional("seed_benchmark", 23492L), Optional("seed_novelty", 23492L)))
    if (!is.null(mapping)) out$Specification$projection$vars_cluster <- mapping
    return(Finish(out))
  }
  is_som <- any(vapply(list(.ProjectCluster.Pipeline_SOM_MClust,
    .ProjectCluster.Pipeline_SOM_KMeans, .ProjectCluster.Pipeline_SOM_Hierarchical,
    .ProjectCluster.Pipeline_SOM_HDBSCAN), identical, logical(1), y = worker))
  if (is_som) {
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit({
      if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()) else
        if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
    }, add = TRUE)
  }
  args <- .ClusterArguments(call, frame)
  args[c("missing_variables", "mask_recovery_threshold", "vars_cluster", "min_observed")] <- NULL
  args$data <- df_New
  source_model <- get("object", frame)
  args$object <- .ClusterWorkingModel(source_model)
  seed <- get("seed", frame)
  .ClusterSeeds(seed)
  native_thresholds <- NULL
  if (!is_som) {
    native_thresholds <- list(unusual_alpha = get("unusual_alpha", frame), outlier_alpha = get("outlier_alpha", frame))
    .SOMDistancePolicy(0L, native_thresholds$unusual_alpha, native_thresholds$outlier_alpha, inform = FALSE)
    args[c("seed", "unusual_alpha", "outlier_alpha")] <- NULL
    if (isTRUE(.NativeCalibrationState$enabled)) .NativeRequireCrossFit(source_model)
  }
  if (is_som && !identical(worker, .ProjectCluster.Pipeline_SOM_MClust)) args$seed <- seed
  if (identical(worker, .ProjectCluster.Pipeline_SOM_MClust)) {
    retired <- intersect(names(args), c("seed_novelty", "seed_benchmark"))
    if (length(retired)) stop("Unknown arguments: ", paste(retired, collapse = ", "), "; use seed.", call. = FALSE)
    seed <- get("seed", frame)
    .ClusterSeeds(seed)
    args$seed <- NULL
    args$seed_novelty <- as.integer(seed)
    args$seed_benchmark <- as.integer((as.double(seed) + 934523) %% .Machine$integer.max)
  }
  empty_native <- !is_som && !any(stats::complete.cases(args$data[, source_model$vars_used, drop = FALSE]))
  out <- if (empty_native) .ClusterNativeEmpty(args$data, source_model,
    args$ClusterVariableName %||% source_model$ClusterVariableName) else do.call(worker, args)
  if (identical(worker, .ProjectCluster.Pipeline_SOM_MClust)) {
    out$Specification$seed <- seed
    out$Specification$seeds <- list(seed_novelty = args$seed_novelty, seed_benchmark = args$seed_benchmark)
  }
  if (!is_som) out$Specification$projection <- utils::modifyList(out$Specification$projection %||% list(), native_thresholds)
  out$Specification$seed <- seed
  out$Specification$variable_labels <- args$object$Specification$variable_labels
  if (is.null(out$Specification$variable_labels)) out$Specification$variable_labels <-
    stats::setNames(vapply(source_model$vars_used, function(v) .ClusterVariableLabel(source_model$DataWithClusters, v), character(1)), source_model$vars_used)
  out <- .ClusterCompactProjection(out, source_model$DataWithClusters, source_model$id_var)
  if (!is_som) out <- .ClusterNativeProjection(out, source_model, names(args$data))
  out$ProjectionFit$plots <- .ClusterCleanPlotLabels(out$ProjectionFit$plots)
  if (!is.null(mapping)) out$Specification$projection$vars_cluster <- mapping
  if (depth > 0L || (!is_som && !isTRUE(.NativeCalibrationState$enabled))) return(Finish(out))
  Finish(.ClusterTrainingFreeProjection(out, source_model))
}
