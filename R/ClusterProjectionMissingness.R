.ClusterMapProjectionColumns <- function(data, variables, mapping) {
  if (is.null(mapping)) return(data)
  if (!is.character(mapping) || anyNA(mapping) || any(!nzchar(mapping)) || anyDuplicated(unname(mapping)))
    stop("vars_cluster must contain unique nonempty data column names.", call. = FALSE)
  if (is.null(names(mapping))) {
    if (length(mapping) != length(variables)) stop("Unnamed vars_cluster must have one column per training variable, in training order.", call. = FALSE)
    names(mapping) <- variables
  } else if (any(!nzchar(names(mapping))) || anyDuplicated(names(mapping)) || any(!names(mapping) %in% variables))
    stop("Named vars_cluster must map unique model variables to data columns.", call. = FALSE)
  resolved <- stats::setNames(variables, variables)
  resolved[names(mapping)] <- unname(mapping)
  if (anyDuplicated(unname(resolved))) stop("vars_cluster must map model variables to distinct data columns, including identity mappings.", call. = FALSE)
  original <- data
  # Read from the original frame so swapped column mappings remain simultaneous.
  for (v in names(mapping)) {
    if (mapping[[v]] %in% names(original)) data[[v]] <- original[[mapping[[v]]]] else data[[v]] <- NULL
  }
  data
}

.ClusterValidateProjectionTypes <- function(parameters, data) {
  for (v in intersect(parameters$variables, names(data))) {
    if (all(is.na(data[[v]]))) next
    if (!is.null(parameters$lca) || !is.null(parameters$mca)) {
      allowed <- parameters$levels[[v]] %||% parameters$mca$levels[[v]]
      if (any(!is.na(data[[v]]) & !as.character(data[[v]]) %in% allowed))
        stop("Incompatible categories in ", v, ".", call. = FALSE)
    } else if (!is.null(parameters$gower)) {
      specification <- parameters$gower[[v]]
      if (specification$type == "interval" && !is.numeric(data[[v]]))
        stop("Projection variable ", v, " must be numeric.", call. = FALSE)
      if (specification$type %in% c("nominal", "ordinal") &&
          any(!is.na(data[[v]]) & !as.character(data[[v]]) %in% specification$levels))
        stop("Incompatible categories in ", v, ".", call. = FALSE)
      if (specification$type == "asymm" && !is.logical(data[[v]]))
        stop("Projection variable ", v, " must be logical.", call. = FALSE)
    } else if (!is.numeric(data[[v]]))
      stop("Projection variable ", v, " must be numeric.", call. = FALSE)
    if (is.numeric(data[[v]]) && any(!is.na(data[[v]]) & !is.finite(data[[v]])))
      stop("Projection variable ", v, " contains non-finite values.", call. = FALSE)
  }
}

.ClusterPatternProjection <- function(model, data, call, worker, frame, min_observed, original, invalid = rep(FALSE, nrow(data))) {
  if (is.null(.ClusterGetSynthetic(model)) && is.null(model$ProjectionParameters)) model <- .ClusterAttachSynthetic(model)
  parameters <- .ClusterProjectionParameters(model)
  vars_Used <- parameters$variables
  df_Input <- data
  if (parameters$som && identical(parameters$scaling_type, "PreZScored"))
    df_Input <- .ClusterMapProjectionColumns(data, vars_Used, parameters$z_variables)
  .ClusterValidateProjectionTypes(parameters, df_Input)
  absent <- setdiff(vars_Used, names(df_Input))
  missing <- matrix(TRUE, nrow(data), length(vars_Used), dimnames = list(NULL, vars_Used))
  for (v in intersect(vars_Used, names(df_Input))) missing[, v] <- is.na(df_Input[[v]])
  masks <- lapply(seq_len(nrow(data)), function(i) vars_Used[missing[i, ]])
  keys <- vapply(masks, .ClusterMaskKey, character(1))
  if (!nrow(data)) keys <- character()
  used <- as.integer(length(vars_Used) - rowSums(missing))
  minimum <- max(2L, ceiling(min_observed * length(vars_Used)))
  eligible <- used >= minimum & !invalid
  if (grepl("PCA_|MCA_", parameters$pipeline)) {
    warning("Masked PCA/MCA projection uses least-squares scores: this is the weakest case and requires remaining variables to capture the components.", call. = FALSE)
    for (mask in unique(masks)) {
      observed <- setdiff(vars_Used, mask)
      if (length(observed) < minimum) next
      basis <- if (!is.null(parameters$pca)) parameters$pca$loadings[observed, , drop = FALSE] else
        parameters$mca$weights[parameters$mca$item %in% observed, , drop = FALSE]
      if (qr(basis)$rank < ncol(basis)) warning("Observed loadings are rank deficient; using minimum-norm least-squares scores.", call. = FALSE)
    }
  }
  threshold <- get("mask_recovery_threshold", frame)
  Optional <- function(name, default) if (exists(name, frame, inherits = FALSE)) get(name, frame) else default
  ProjectPattern <- function(rows, mask) {
    Project <- function() .ClusterParameterProjection(model,
    data[rows, , drop = FALSE], mask, threshold, Optional("unusual_alpha", .01), Optional("outlier_alpha", .001),
    get("seed", frame), FALSE, Optional("structure_n_perm", 2000L),
    Optional("ClusterVariableName", model$ClusterVariableName), Optional("group_screen_alpha", .05),
    Optional("novel_group_min_n", 10L), Optional("novel_group_min_screens", 2L), Optional("novel_group_min_overlap", .5),
    Optional("benchmark_resamples", 500L), Optional("seed_benchmark", 23492L), Optional("seed_novelty", 23492L))
    if (length(mask)) .WithClusterSeed(get("seed", frame), Project()) else Project()
  }
  parts <- list(); checks <- list(); patterns <- list(); shifts <- list(); residuals <- list()
  template <- NULL
  groups <- list()
  separation <- NULL
  for (key in unique(keys)) {
    pattern_rows <- which(keys == key)
    rows <- pattern_rows
    mask <- masks[[rows[1L]]]
    can_score <- any(eligible[rows])
    source <- NA_character_; check <- NULL
    if (can_score) {
      rows <- rows[eligible[rows]]
      if (!length(mask) && is.null(model$ProjectionParameters)) {
        # Use the historical worker for complete people; isolate its public call
        # so nested-depth pruning does not retain a training model.
        args <- .ClusterArguments(call, frame)
        args[c("missing_variables", "vars_cluster", "min_observed")] <- NULL
        args$object <- model; args$data <- data[rows, , drop = FALSE]
        old_depth <- .ClusterProjectionState$depth
        .ClusterProjectionState$depth <- 0L
        piece <- tryCatch(do.call(Cluster_Project, args), finally = .ClusterProjectionState$depth <- old_depth)
      } else piece <- ProjectPattern(rows, mask)
      template <- template %||% piece
      separation <- separation %||% piece$ProjectionFit$plots$separation_map
      if (!is.null(piece$ProjectionFit$groups)) {
        group <- piece$ProjectionFit$groups
        for (table_name in names(group)) if (is.data.frame(group[[table_name]])) {
          for (column in intersect(c("Members", "RecurringMembers"), names(group[[table_name]])))
            group[[table_name]][[column]] <- lapply(group[[table_name]][[column]], function(members) rows[members])
        }
        groups[[key]] <- group
      }
      source <- if (length(mask)) piece$Specification$projection$calibration_source else "training_rows"
      check <- piece$ProjectionFit$mask_check
      if (length(mask)) {
        model$MaskedProjectionCache[[key]] <- piece$MaskedProjectionCache[[key]]
        checks[[key]] <- check
      }
      people <- piece$DataWithClusters
      people$MaskRecall <- if (is.null(check)) ifelse(is.na(people$Cluster), NA_real_, 1) else
        check$by_cluster$Recall[match(people$Cluster, check$by_cluster$Cluster)]
      people$Flag_UnreliableCluster <- ifelse(is.na(people$MaskRecall), NA, people$MaskRecall < threshold)
      parts[[key %||% "complete"]] <- list(rows = rows, people = people)
      shift <- piece$ProjectionFit$cohort_shift
      if (!is.null(shift)) { shift$Pattern <- key; shift$N <- as.integer(sum(!is.na(people$Cluster))); shifts[[key]] <- shift }
      if (!is.null(piece$ProjectionFit$residuals)) {
        residual <- piece$ProjectionFit$residuals
        residual$.PatternRow <- rows
        residuals[[key]] <- residual
      }
    }
    patterns[[length(patterns) + 1L]] <- tibble::tibble(Pattern = key,
      MissingVariables = paste(mask, collapse = ";"), N = as.integer(length(pattern_rows)),
      Percent = 100 * length(pattern_rows) / nrow(data), VariablesUsed = length(vars_Used) - length(mask),
      MeanARI = if (!is.null(check)) check$overall$MeanARI else if (can_score) 1 else NA_real_,
      UnreliableClusters = if (!is.null(check)) paste(check$by_cluster$Cluster[!check$by_cluster$Recovered], collapse = ";") else "",
      CalibrationSource = source, Eligible = can_score)
  }
  if (is.null(template)) {
    # Empty/unmappable cohorts need a schema, but not an all-variable calibration.
    schema_mask <- if (length(absent) < length(vars_Used)) absent else vars_Used[-1L]
    template <- ProjectPattern(integer(), schema_mask)
  }
  df_People <- dplyr::bind_rows(lapply(parts, function(x) { x$people$.PatternRow <- x$rows; x$people }))
  missing_rows <- setdiff(seq_len(nrow(data)), df_People[[".PatternRow"]])
  if (length(missing_rows)) {
    df_Unmapped <- template$DataWithClusters[rep(NA_integer_, length(missing_rows)), , drop = FALSE]
    for (v in names(data)) df_Unmapped[[v]] <- data[[v]][missing_rows]
    df_Unmapped$.PatternRow <- missing_rows
    df_Unmapped$Cluster <- NA_integer_
    df_Unmapped$FitClass <- .ClusterFitClass(rep("Not mapped (incomplete data)", length(missing_rows)))
    df_People <- dplyr::bind_rows(df_People, df_Unmapped)
  }
  if (nrow(df_People)) df_People <- df_People[order(df_People[[".PatternRow"]]), , drop = FALSE]
  if (!nrow(data)) df_People <- template$DataWithClusters
  df_People$.PatternRow <- NULL
  if (".row_id" %in% names(df_People)) df_People$.row_id <- seq_len(nrow(data))
  rownames(df_People) <- NULL
  for (v in intersect(names(data), names(df_People))) {
    label <- attr(data[[v]], "label", exact = TRUE)
    if (!is.null(label)) attr(df_People[[v]], "label") <- label
  }
  df_People$VariablesUsed <- used
  df_People$MissingVariables <- vapply(masks, paste, character(1), collapse = ";")
  if (is.null(df_People[["MaskRecall"]])) df_People$MaskRecall <- rep(NA_real_, nrow(data))
  if (is.null(df_People[["Flag_UnreliableCluster"]])) df_People$Flag_UnreliableCluster <- rep(NA, nrow(data))
  if (parameters$som) df_People$Flag_Unusual <- ifelse(is.finite(df_People$NoveltyP),
    df_People$NoveltyP <= Optional("group_screen_alpha", .05), NA)
  template$DataWithClusters <- df_People
  template$MaskedProjectionCache <- lapply(model$MaskedProjectionCache, function(x) { x$recovery_assignments <- NULL; x })
  table <- if (length(patterns)) dplyr::bind_rows(patterns) else tibble::tibble(
    Pattern = character(), MissingVariables = character(), N = integer(), Percent = numeric(),
    VariablesUsed = integer(), MeanARI = numeric(), UnreliableClusters = character(),
    CalibrationSource = character(), Eligible = logical())
  mean_ari <- if (nrow(table) && any(is.finite(table$MeanARI))) mean(table$MeanARI[is.finite(table$MeanARI)]) else NA_real_
  check <- if (length(checks) == 1L) checks[[1L]] else if (length(checks)) list(
    overall = tibble::tibble(MeanARI = mean_ari), threshold = threshold,
    by_cluster = dplyr::bind_rows(lapply(names(checks), function(k) { x <- checks[[k]]$by_cluster; x$Pattern <- k; x })),
    by_pattern = checks, calibration_source = stats::setNames(table$CalibrationSource, table$Pattern),
    verdict = paste0("Mean ARI ", sprintf("%.3f", mean_ari), " across equally weighted missingness patterns.")) else NULL
  if (!is.null(check)) {
    check$by_pattern <- checks
    if (nrow(table) > 1L) check$overall <- tibble::tibble(MeanARI = mean_ari)
  }
  fit <- template$ProjectionFit
  fit$mask_check <- check
  fit$missingness <- list(patterns = table, overall = tibble::tibble(N = nrow(data),
    MappedN = sum(!is.na(df_People$Cluster)), IncompleteN = sum(is.na(df_People$Cluster)), PatternN = nrow(table)),
    mean_ari = mean_ari, weighting = "Equal weight per distinct calibratable pattern.")
  fit$cohort_verdict <- paste0(sum(!is.na(df_People$Cluster)), "/", nrow(data), " people mapped across ", nrow(table),
    " missingness patterns; mean ARI ", sprintf("%.3f", mean_ari), ". Calibration source: ",
    paste(unique(stats::na.omit(table$CalibrationSource)), collapse = ", "), ". ", check$verdict %||% "")
  if (!any(!is.na(df_People$Cluster))) {
    message("No projected people meet the observed-variable requirements.")
    for (v in names(fit$cohort_shift)[vapply(fit$cohort_shift, is.numeric, logical(1))]) fit$cohort_shift[[v]][] <- NA_real_
    if (!is.null(fit$groups)) fit$groups$screen_sensitivity$CandidateN[] <- NA_integer_
  }
  fit$fit_table <- .ClusterPersonFitTable(df_People)
  if (length(shifts)) fit$cohort_shift <- dplyr::bind_rows(shifts)
  fit$groups_by_pattern <- groups
  if (length(groups)) {
    fit$groups <- groups[[1L]]
    for (table_name in names(fit$groups)) if (is.data.frame(fit$groups[[table_name]]))
      fit$groups[[table_name]] <- dplyr::bind_rows(lapply(names(groups), function(k) {
        table <- groups[[k]][[table_name]]
        if (is.data.frame(table)) table$Pattern <- rep(k, nrow(table))
        table
      }))
    fit$groups$verdict <- "Group screens are calibrated within missingness patterns; candidates are not merged across patterns."
  }
  if (parameters$som) fit$node <- parameters$nodes
  fit$by_cluster <- dplyr::bind_rows(lapply(sort(unique(stats::na.omit(df_People$Cluster))), function(k) {
    rows <- !is.na(df_People$Cluster) & df_People$Cluster == k
    table <- tibble::tibble(Cluster = as.integer(k), N = as.integer(sum(rows)),
      MeanProbability = if (any(is.finite(df_People$MembershipProbability[rows]))) mean(df_People$MembershipProbability[rows], na.rm = TRUE) else NA_real_,
      MedianNoveltyP = stats::median(df_People$NoveltyP[rows], na.rm = TRUE))
    if (parameters$som && parameters$probabilistic) table <- dplyr::bind_cols(table,
      tibble::as_tibble(as.list(.SOMBoundaryMetrics(df_People[rows, , drop = FALSE]))))
    table
  }))
  if (parameters$som && parameters$probabilistic) {
    boundary <- .SOMBoundaryTables(df_People, parameters$settings$boundary_margin_threshold %||% .2,
      parameters$settings$boundary_entropy_threshold %||% .6)
    fit$boundary_summary <- boundary$boundary_summary
    fit$boundary_threshold_grid <- boundary$boundary_threshold_grid
  }
  if (parameters$som) {
    combined <- dplyr::bind_rows(residuals)
    fit$residuals <- data.frame(.row_id = seq_len(nrow(data)))
    if (length(model$id_var)) fit$residuals[[model$id_var]] <- data[[model$id_var]]
    for (v in vars_Used) {
      values <- rep(NA_real_, nrow(data))
      column <- paste0("Resid_", v)
      if (column %in% names(combined)) values[combined$.PatternRow] <- combined[[column]]
      fit$residuals[[column]] <- values
    }
    fit$variable_drift <- dplyr::bind_rows(lapply(vars_Used, function(v) {
      values <- fit$residuals[[paste0("Resid_", v)]]
      values <- values[is.finite(values)]
      references <- list(); weights <- numeric()
      for (key in unique(keys)) {
        rows <- which(keys == key)
        if (!any(eligible[rows]) || v %in% masks[[rows[1L]]]) next
        cache <- if (length(masks[[rows[1L]]])) model$MaskedProjectionCache[[key]] else
          model$ProjectionReference %||% .ClusterBaseReference(model)
        if (!is.null(cache$residual_reference[[v]])) {
          references[[length(references) + 1L]] <- cache$residual_reference[[v]]
          weights <- c(weights, sum(is.finite(fit$residuals[[paste0("Resid_", v)]][rows])))
        }
      }
      train_mean <- if (length(references)) stats::weighted.mean(vapply(references, `[[`, numeric(1), "mean"), weights) else NA_real_
      train_median <- if (length(references)) stats::weighted.mean(vapply(references,
        function(x) x$values[which.min(abs(x$probabilities - .5))], numeric(1)), weights) else NA_real_
      proj_mean <- if (length(values)) mean(values^2) else NA_real_
      proj_median <- if (length(values)) stats::median(values^2) else NA_real_
      tibble::tibble(Variable = v, Label = unname(parameters$labels[v]), N = as.integer(length(values)),
        ProjMeanResidual = if (length(values)) mean(values) else NA_real_,
        ProjMeanSqResidual = proj_mean, ProjMedianSqResidual = proj_median,
        TrainMeanSqResidual = train_mean, TrainMedianSqResidual = train_median,
        SqResidualRatio = if (is.finite(train_mean) && train_mean > 0) proj_mean / train_mean else NA_real_,
        MedianSqResidualRatio = if (is.finite(train_median) && train_median > 0) proj_median / train_median else NA_real_,
        ExcessSqResidual = proj_mean - train_mean)
    }))
    excess <- pmax(fit$variable_drift$ExcessSqResidual, 0)
    fit$variable_drift$ShareOfExcess <- if (sum(excess, na.rm = TRUE) > 0) excess / sum(excess, na.rm = TRUE) else rep(0, length(excess))
  }
  observed <- vars_Used[if (nrow(data)) colMeans(!missing) >= min_observed & colSums(!missing) > 0 else rep(FALSE, length(vars_Used))]
  if (parameters$som && parameters$probabilistic && isTRUE(Optional("structure_test", TRUE)))
    fit$structure <- .ClusterMissingStructure(model, parameters, data, observed, df_People$Cluster,
      Optional("structure_n_perm", 2000L), get("seed", frame))
  if (!is.null(fit$structure)) {
    if ("Test" %in% names(fit$cohort_shift)) fit$cohort_shift <- fit$cohort_shift[fit$cohort_shift$Test != "Marker structure", , drop = FALSE]
    fit$cohort_shift <- dplyr::bind_rows(fit$cohort_shift, tibble::tibble(Test = "Marker structure", N = as.integer(nrow(data)), Note = fit$structure$verdict))
  }
  # Plot helpers receive only new-cohort/aggregate frames, so their quosures
  # cannot capture this frame's full training model.
  fit$plots <- list(projection_fit_class_bar = .ClusterFitClassPlot(df_People$FitClass))
  fit$plots$separation_map <- separation
  fit$plots$novelty_p_hist <- .SOMNoveltyPPlot(df_People$NoveltyP, Optional("outlier_alpha", .001))
  if (any(is.finite(df_People[["MembershipProbability"]]))) fit$plots$individual_ProbAssignedDensity <-
    .SOMAssignedProbabilityPlot(df_People[is.finite(df_People$MembershipProbability), , drop = FALSE])
  if (parameters$som) {
    fit$plots$som_grid_map <- .ClusterReferenceSOMMap(df_People, parameters$grid$pts)
    fit$plots$variable_drift <- .ClusterReferenceDrift(fit$variable_drift)
    distance_plot <- list(); qq_plot <- list()
    for (key in unique(keys)) {
      rows <- which(keys == key & eligible)
      if (!length(rows)) next
      mask <- masks[[rows[1L]]]
      cache <- if (length(mask)) model$MaskedProjectionCache[[key]] else model$ProjectionReference %||% .ClusterBaseReference(model)
      label <- if (length(mask)) paste("Without", paste(parameters$labels[mask], collapse = ", ")) else "All variables"
      values <- df_People$SOM_Distance[rows]
      values <- values[is.finite(values)]
      distance_plot[[key]] <- data.frame(Value = c(cache$reference$values, values),
        Cohort = c(rep("Reference", length(cache$reference$values)), rep("Projected", length(values))), Pattern = label)
      if (length(values)) qq_plot[[key]] <- data.frame(Reference = stats::quantile(cache$reference$values,
        seq(0, 1, length.out = length(values)), names = FALSE), Projected = sort(values), Pattern = label)
    }
    if (length(distance_plot)) fit$plots$training_vs_projected_distance_density <- .ClusterPatternDensity(dplyr::bind_rows(distance_plot))
    if (length(qq_plot)) fit$plots$training_vs_projected_distance_qq <- .ClusterPatternQQ(dplyr::bind_rows(qq_plot))
    ranges <- .ClusterProjectionRanges(model, parameters, data)
    fit$out_of_support <- ranges$table
    outside <- ranges$outside
    intact <- used == length(vars_Used) & !is.na(df_People[["Flag_OutsideTrainingRange"]])
    if (length(intact)) outside[intact] <- df_People$Flag_OutsideTrainingRange[intact]
    df_People$Flag_OutsideTrainingRange <- ifelse(is.na(df_People$Cluster), NA, outside)
    template$DataWithClusters <- df_People
    if (nrow(ranges$table)) warning("Values outside the reference range; see ProjectionFit$out_of_support.", call. = FALSE)
  }
  template$ProjectionFit <- fit
  template$Specification$projection$masked_variables <- absent
  template$Specification$projection$observed_variables <- setdiff(vars_Used, absent)
  template$Specification$projection$min_observed <- min_observed
  template$Specification$projection$group_screen_alpha <- Optional("group_screen_alpha", .05)
  template$Specification$projection$calibration_source <- if (nrow(table) == 1L) table$CalibrationSource else stats::setNames(table$CalibrationSource, table$Pattern)
  template <- .ClusterCompactProjection(template, id_var = model$id_var %||% parameters$id_var)
  template$ProjectionFit$summary <- .ClusterProjectionSnapshot(template)
  if (!parameters$som) {
    omit <- c("Outliers", "Unusual profiles", "Beyond training", "Candidate new groups", "New-group members", "Cohort verdict",
      paste0("Excess residual contribution ", 1:3))
    template$ProjectionFit$summary <- template$ProjectionFit$summary[!template$ProjectionFit$summary$Metric %in% omit, , drop = FALSE]
    if (is.null(model$ProjectionParameters) && !is.null(model$DataWithClusters)) {
      screen <- .NativeNoveltyScreen(model, df_People)
      template$DataWithClusters$NoveltyP_InSample <- screen$p
      template$ProjectionFit$summary <- dplyr::bind_rows(template$ProjectionFit$summary, screen$summary)
    } else {
      template$DataWithClusters$NoveltyP_InSample <- rep(NA_real_, nrow(template$DataWithClusters))
      template$ProjectionFit$summary <- dplyr::bind_rows(template$ProjectionFit$summary,
        tibble::tibble(Metric = c("Median NoveltyP (in-sample)", "Profiles with NoveltyP (in-sample) \u2264 0.01"),
          Value = "unavailable", N = NA_integer_, OutOf = 0L, Note = "In-sample screen unavailable without training rows."))
    }
  }
  if (length(absent)) {
    recovery <- check$by_cluster
    failed <- unique(recovery$Cluster[recovery$Recovered %in% FALSE])
    below <- if (length(failed)) paste(failed, collapse = ", ") else if (
      any(recovery$Recovered %in% TRUE)) "none" else "not assessed"
    warning("Missing training variables: ", paste0(absent, " (", parameters$labels[absent], ")", collapse = ", "),
      "; overall mean ARI ", if (is.finite(mean_ari)) sprintf("%.3f", mean_ari) else "unavailable",
      "; clusters below mask_recovery_threshold: ", below,
      if (is.null(check)) ". See ProjectionFit$missingness$patterns." else ". See ProjectionFit$mask_check.",
      call. = FALSE)
  }
  template
}

.ClusterMissingStructure <- function(model, parameters, data, observed, clusters, n_perm, seed) {
  unavailable <- function(reason) list(variables = observed, verdict = reason, policy = list(inference = "unavailable"))
  if (!is.null(model$ProjectionParameters) || is.null(model$DataWithClusters))
    return(.StructureTrainingUnavailable())
  if (length(observed) < 2L || nrow(data) < 4L) return(unavailable("Structure not assessable: insufficient observed variables or people."))
  x <- .ClusterObservedMatrix(parameters, data, observed)
  x <- x[rowSums(is.finite(x)) >= 2L, , drop = FALSE]
  pair_n <- crossprod(is.finite(x))
  if (nrow(x) < 2L * length(observed) + 2L || any(pair_n[upper.tri(pair_n)] < 3L)) {
    result <- unavailable("Structure inference unavailable: insufficient people or pairwise observations after missingness filtering.")
    result$pair_n <- pair_n
    result$N <- as.integer(nrow(x))
    return(result)
  }
  source <- "training_rows"
  z <- .ClusterObservedMatrix(parameters, model$DataWithClusters[!is.na(model$DataWithClusters$Cluster), , drop = FALSE], observed)
  reference <- .StructureReference(z, rep(1L, nrow(z)), list())
  result <- .StructureCompare(z, x, n_perm = n_perm, delta = reference$no_shift$delta %||% 0, seed = seed)
  result$variables <- observed
  result$pair_n <- crossprod(!is.na(x))
  result$N <- as.integer(nrow(x))
  result$calibration_source <- source
  result$verdict <- paste0("Structure uses pairwise-complete correlations on ", length(observed),
    " variables meeting cohort coverage; calibration source: ", source,
    if (length(observed) < length(parameters$variables)) "; variable selection changes the comparison." else ".")
  result$policy <- list(inference = paste("Permutation comparison against", source, "reference; observed missingness retained."), alpha = 0.05)
  result$no_shift <- reference$no_shift
  result$variable_labels <- parameters$labels[observed]
  class(result) <- c("ClusterStructureComparison", "list")
  .StructureAttachPlots(result, labels = c("Training", "Projection"))
}

.ClusterPatternDensity <- function(data) {
  groups <- interaction(data$Pattern, data$Cohort)
  eligible <- stats::ave(data$Value, groups, FUN = length) >= 2L
  ggplot2::ggplot(data, ggplot2::aes(x = .data$Value, colour = .data$Cohort)) +
    ggplot2::geom_density(data = data[eligible, , drop = FALSE], na.rm = TRUE) +
    ggplot2::geom_rug(data = data[data$Cohort == "Projected", , drop = FALSE], alpha = .2) +
    ggplot2::facet_wrap(~Pattern, scales = "free") + ggplot2::theme_bw() +
    ggplot2::labs(x = "Distance to frozen map", y = "Density", colour = NULL)
}

.ClusterPatternQQ <- function(data) {
  ggplot2::ggplot(data, ggplot2::aes(x = .data$Reference, y = .data$Projected)) +
    ggplot2::geom_point() + ggplot2::geom_abline(slope = 1, intercept = 0) +
    ggplot2::facet_wrap(~Pattern, scales = "free") + ggplot2::theme_bw() +
    ggplot2::labs(x = "Reference distance quantile", y = "Projected distance quantile")
}

.ClusterRanges <- function(parameters, data) {
  dplyr::bind_rows(lapply(parameters$variables, function(v) {
    values <- .ClusterObservedMatrix(parameters, data, v)[, 1L]
    values <- values[is.finite(values)]
    tibble::tibble(Variable = v, Label = unname(parameters$labels[v]), N = as.integer(length(values)),
      Minimum = if (length(values)) min(values) else NA_real_,
      Maximum = if (length(values)) max(values) else NA_real_)
  }))
}

.ClusterProjectionRanges <- function(model, parameters, data) {
  full <- is.null(model$ProjectionParameters) && !is.null(model$DataWithClusters)
  df_Ranges <- model$ProjectionReference$variable_ranges
  source <- "training_rows"
  if (is.null(df_Ranges)) {
    df_Reference <- if (full) model$DataWithClusters else .SimulateReference(model)$data
    df_Ranges <- .ClusterRanges(parameters, df_Reference)
    if (!full) source <- "synthetic"
  }
  outside <- rep(FALSE, nrow(data))
  df_Table <- dplyr::bind_rows(lapply(intersect(parameters$variables, names(data)), function(v) {
    reference <- df_Ranges[df_Ranges$Variable == v, , drop = FALSE]
    values <- .ClusterObservedMatrix(parameters, data, v)[, 1L]
    valid <- is.finite(values)
    if (!nrow(reference) || !is.finite(reference$Minimum) || !is.finite(reference$Maximum)) return(NULL)
    bad <- valid & (values < reference$Minimum | values > reference$Maximum)
    outside <<- outside | bad
    if (!any(bad)) return(NULL)
    tibble::tibble(Variable = v, Label = unname(parameters$labels[v]), N = as.integer(sum(valid)),
      OutsideN = as.integer(sum(bad)), OutsidePct = 100 * mean(bad[valid]),
      ReferenceMin = reference$Minimum, ReferenceMax = reference$Maximum,
      ReferenceN = reference$N, CalibrationSource = source)
  }))
  list(table = df_Table, outside = outside)
}
