# Export-only helpers. Training rows and support memberships stay local to export.
.ClusterExportTraining <- function(parameters, data) {
  if (parameters$som && identical(parameters$scaling_type, "PreZScored")) {
    for (v in setdiff(parameters$variables, names(data)))
      data[[v]] <- data[[parameters$z_variables[match(v, parameters$variables)]]]
  }
  vars_Numeric <- parameters$variables[vapply(data[, parameters$variables, drop = FALSE], is.numeric, logical(1))]
  raw <- as.matrix(data[, vars_Numeric, drop = FALSE])
  z <- if (length(vars_Numeric)) .ClusterObservedMatrix(parameters, data, vars_Numeric) else raw
  Dictionary <- function(values, owners) {
    valid <- is.finite(values)
    order <- order(values[valid])
    list(values = values[valid][order], owners = owners[valid][order])
  }
  owners <- rep(seq_len(nrow(data)), ncol(raw))
  by_variable <- lapply(vars_Numeric, function(v) lapply(list(raw[, v], z[, v]), function(values)
    Dictionary(values, seq_len(nrow(data)))))
  names(by_variable) <- vars_Numeric
  list(raw = raw, z = z, variables = vars_Numeric, n = nrow(data),
    dictionary = Dictionary(c(raw, z), rep(owners, 2L)), by_variable = by_variable)
}

.ClusterExportProfileMatch <- function(values, training, variables = names(values), scale = NULL) {
  if (!length(values)) return(FALSE)
  references <- if (is.null(scale)) training[c("raw", "z")] else training[scale]
  any(vapply(references, function(reference) {
    vars_Common <- intersect(variables, colnames(reference))
    if (!length(vars_Common)) return(FALSE)
    target <- values[match(vars_Common, variables)]
    matches <- abs(sweep(reference[, vars_Common, drop = FALSE], 2L, target, "-")) <= 1e-10
    any(rowSums(matches, na.rm = TRUE) >= min(2L, length(vars_Common)))
  }, logical(1)))
}

.ClusterExportRareMatch <- function(values, training, variable = NULL) {
  values <- values[is.finite(values) & abs(values) > 1e-10 & abs(values - 1) > 1e-10]
  if (!length(values)) return(FALSE)
  dictionaries <- if (!is.null(variable) && variable %in% training$variables)
    training$by_variable[[variable]] else list(training$dictionary)
  any(vapply(dictionaries, function(dictionary) {
    if (!length(dictionary$values)) return(FALSE)
    lower <- findInterval(values - 1e-10, dictionary$values, left.open = TRUE) + 1L
    upper <- findInterval(values + 1e-10, dictionary$values)
    eligible <- which(lower <= upper)
    if (!length(eligible)) return(FALSE)
    any(vapply(eligible, function(j) {
      owners <- dictionary$owners[seq.int(lower[j], upper[j])]
      min(owners) == max(owners)
    }, logical(1)))
  }, logical(1)))
}

.ClusterExportSafeMean <- function(x, candidates, training, scale = "z", minimum = 5L, allow_individual_values = FALSE) {
  if (length(candidates) < minimum) stop("Too few distinct training people for a pooled export summary.", call. = FALSE)
  if (allow_individual_values) return(list(value = colMeans(x[candidates[seq_len(minimum)], , drop = FALSE]), rows = candidates[seq_len(minimum)]))
  for (size in seq.int(minimum, length(candidates))) {
    rows <- candidates[seq_len(size)]
    value <- colMeans(x[rows, , drop = FALSE])
    rare <- any(vapply(seq_along(value), function(j)
      .ClusterExportRareMatch(value[j], training, names(value)[j]), logical(1)))
    if (!.ClusterExportProfileMatch(value, training, names(value), scale) && !rare)
      return(list(value = value, rows = rows))
  }
  stop("Cannot construct a pooled mean without an individual profile or unique-value match; training profiles may be degenerate.", call. = FALSE)
}

.ClusterExportGroups <- function(x, minimum, seed) {
  if (nrow(x) < minimum) return(list(seq_len(nrow(x))))
  k <- min(floor(nrow(x) / minimum), nrow(unique(as.data.frame(x))))
  group <- if (k <= 1L) rep(1L, nrow(x)) else .WithClusterSeed(seed,
    stats::kmeans(x, centers = k, nstart = 10L, iter.max = 100L)$cluster)
  groups <- unname(split(seq_len(nrow(x)), group))
  while (length(groups) > 1L && any(lengths(groups) < minimum)) {
    small <- which.min(lengths(groups))
    center <- colMeans(x[groups[[small]], , drop = FALSE])
    other <- setdiff(seq_along(groups), small)
    distances <- vapply(other, function(j) sum((colMeans(x[groups[[j]], , drop = FALSE]) - center)^2), numeric(1))
    target <- other[which.min(distances)]
    groups[[target]] <- c(groups[[target]], groups[[small]])
    groups <- groups[-small]
  }
  groups
}

.ClusterExportCoreLabels <- function(parameters, data) {
  x <- .ClusterObservedMatrix(parameters, data, parameters$variables)
  labels <- rep(0L, nrow(data))
  # Duplicate profiles still represent distinct people; match multiplicities.
  Key <- function(x) apply(x, 1L, function(row) paste(formatC(row, digits = 17L, format = "g"), collapse = "|"))
  keys <- Key(x)
  core_keys <- Key(parameters$cores)
  for (key in unique(core_keys)) {
    people <- which(keys == key)
    cores <- which(core_keys == key)
    if (length(people) < length(cores)) stop("Cannot align frozen HDBSCAN cores to distinct training people.", call. = FALSE)
    labels[people[seq_along(cores)]] <- parameters$core_clusters[cores]
  }
  labels
}

.ClusterExportPoolParameters <- function(parameters, data, minimum, seed, medoids = "pooled", allow_individual_values = FALSE) {
  training <- .ClusterExportTraining(parameters, data)
  groups <- NULL
  if (!is.null(parameters$cores)) {
    x <- .ClusterObservedMatrix(parameters, data, parameters$variables)
    labels <- .ClusterExportCoreLabels(parameters, data)
    groups <- list()
    group_labels <- integer()
    for (label in sort(unique(labels[labels > 0L]))) {
      own <- which(labels == label)
      local <- .ClusterExportGroups(x[own, , drop = FALSE], minimum, seed + label)
      BadGroup <- function(members) {
        value <- colMeans(x[own[members], , drop = FALSE])
        .ClusterExportProfileMatch(value, training, names(value), "z") ||
          any(vapply(seq_along(value), function(j) .ClusterExportRareMatch(value[j], training, names(value)[j]), logical(1)))
      }
      while (!allow_individual_values && length(local) > 1L && any(vapply(local, BadGroup, logical(1)))) {
        small <- which(vapply(local, BadGroup, logical(1)))[1L]
        other <- setdiff(seq_along(local), small)
        center <- colMeans(x[own[local[[small]]], , drop = FALSE])
        target <- other[which.min(vapply(other, function(j)
          sum((colMeans(x[own[local[[j]]], , drop = FALSE]) - center)^2), numeric(1)))]
        local[[target]] <- c(local[[target]], local[[small]])
        local <- local[-small]
      }
      for (members in local) {
        rows <- own[members]
        center <- colMeans(x[rows, , drop = FALSE])
        if (length(rows) < minimum) {
          donors <- which(labels > 0L & labels != label)
          if (length(c(rows, donors)) < minimum)
            stop("Native HDBSCAN cannot safely pool this small cluster; consider SOM_HDBSCAN for sharing.", call. = FALSE)
          donor_labels <- sort(unique(labels[donors]))
          nearest_label <- donor_labels[which.min(vapply(donor_labels, function(k)
            sum((colMeans(x[labels == k, , drop = FALSE]) - center)^2), numeric(1)))]
          donors <- c(donors[labels[donors] == nearest_label], donors[labels[donors] != nearest_label])
          warning("A small HDBSCAN cluster borrows distinct people from another cluster; its original label is retained.", call. = FALSE)
        } else donors <- integer()
        # Non-rare clusters remain a partition: profile repair merges whole
        # groups above. Only rare clusters borrow people across labels.
        remaining <- if (length(rows) < minimum) setdiff(which(labels > 0L), c(rows, donors)) else integer()
        candidates <- c(rows, donors, remaining)
        if (length(candidates) > length(rows)) {
          tail_rows <- setdiff(candidates, rows)
          tail_rows <- tail_rows[order(rowSums(sweep(x[tail_rows, , drop = FALSE], 2L, center, "-")^2))]
          candidates <- c(rows, tail_rows)
        }
        pooled <- .ClusterExportSafeMean(x, candidates, training, "z", max(minimum, length(rows)), allow_individual_values)
        groups[[length(groups) + 1L]] <- pooled$rows
        group_labels <- c(group_labels, label)
      }
    }
    if (!length(groups)) stop("Native HDBSCAN has no non-noise cluster to pool; consider SOM_HDBSCAN for sharing.", call. = FALSE)
    parameters$cores <- do.call(rbind, lapply(groups, function(rows) colMeans(x[rows, , drop = FALSE])))
    parameters$core_clusters <- as.integer(group_labels)
    parameters$exemplar_n <- as.integer(lengths(groups))
    finite <- rowSums(!is.finite(x)) == 0L
    core_distance <- rep(NA_real_, nrow(x))
    core_distance[finite] <- dbscan::kNNdist(x[finite, , drop = FALSE], k = min(parameters$minPts - 1L, sum(finite) - 1L))
    parameters$exemplar_core_distance <- vapply(groups, function(rows) mean(core_distance[rows]), numeric(1))
    parameters <- .ClusterExportSupport(parameters, data, parameters$variables, labels, groups, minimum)
  } else if (!is.null(parameters$medoids) && identical(medoids, "pooled")) {
    labels <- .WithClusterSeed(seed, .ClusterParameterScore(parameters, data))$cluster
    distances <- if (!is.null(parameters$gower)) .GowerToMedoids(data, parameters$medoids, parameters$variables, parameters$gower) else
      .HierarchicalMedoidDistances(.ClusterObservedMatrix(parameters, data, parameters$variables), parameters$medoids, parameters$distance)
    prototype <- parameters$medoids
    for (j in seq_len(nrow(prototype))) {
      own <- which(labels == j)
      own <- own[order(distances[own, j])]
      donors <- setdiff(which(is.finite(distances[, j]))[order(distances[is.finite(distances[, j]), j])], own)
      if (length(own) < minimum) warning("A small medoid cluster borrows distinct nearest people; its original label is retained.", call. = FALSE)
      candidates <- c(own, donors)
      candidates <- candidates[stats::complete.cases(data[candidates, parameters$variables, drop = FALSE])]
      if (length(candidates) < minimum) stop("Too few training people to pool medoids.", call. = FALSE)
      if (is.null(parameters$gower)) {
        x <- .ClusterObservedMatrix(parameters, data, parameters$variables)
        pooled <- .ClusterExportSafeMean(x, candidates, training, "z", minimum, allow_individual_values)
        prototype[j, ] <- pooled$value
      } else {
        numeric <- parameters$variables[vapply(parameters$gower, function(spec) identical(spec$type, "interval"), logical(1))]
        rows <- candidates[seq_len(minimum)]
        if (length(numeric)) {
          pooled <- .ClusterExportSafeMean(as.matrix(data[, numeric, drop = FALSE]), candidates, training, "raw", minimum, allow_individual_values)
          rows <- pooled$rows
          for (v in numeric) prototype[j, v] <- pooled$value[v]
        }
        for (v in setdiff(parameters$variables, numeric)) {
          counts <- table(factor(as.character(data[[v]][rows]), levels = if (is.logical(data[[v]])) c("FALSE", "TRUE") else parameters$gower[[v]]$levels))
          mode <- names(counts)[which.max(counts)]
          prototype[j, v] <- if (is.logical(data[[v]])) identical(mode, "TRUE") else mode
        }
        pooled <- list(rows = rows)
      }
      groups[[j]] <- pooled$rows
    }
    parameters$medoids <- prototype
    parameters$exemplar_n <- as.integer(lengths(groups))
  }
  list(parameters = parameters, groups = groups)
}

.ClusterExportSupport <- function(parameters, data, observed, labels, groups, minimum) {
  x <- .ClusterObservedMatrix(parameters, data, observed)
  dimensions <- match(observed, parameters$variables)
  for (label in unique(parameters$core_clusters)) {
    own <- which(labels == label & rowSums(!is.finite(x)) == 0L)
    if (length(own) < minimum) own <- unique(unlist(groups[parameters$core_clusters == label]))
    if (length(own) < minimum) stop("Insufficient pooled support for HDBSCAN calibration.", call. = FALSE)
    indices <- which(parameters$core_clusters == label)
    distances <- .HierarchicalMedoidDistances(x[own, , drop = FALSE], parameters$cores[indices, dimensions, drop = FALSE], "euclidean")
    # Each training person contributed to an exemplar. Leave that person out
    # of the contributing means when calibrating support for unseen people.
    for (j in seq_along(indices)) {
      members <- groups[[indices[j]]]
      included <- which(own %in% members)
      if (length(included) && length(members) > 1L) {
        center <- parameters$cores[indices[j], dimensions]
        adjusted <- (matrix(center, length(included), length(dimensions), byrow = TRUE) * length(members) -
          x[own[included], , drop = FALSE]) / (length(members) - 1L)
        distances[included, j] <- sqrt(rowSums((x[own[included], , drop = FALSE] - adjusted)^2))
      }
    }
    parameters$support_thresholds[as.character(label)] <- unname(stats::quantile(apply(distances, 1L, min), .95, type = 7L))
  }
  parameters
}

.ClusterExportRanges <- function(parameters, data, minimum, allow_individual_values = FALSE) {
  training <- .ClusterExportTraining(parameters, data)
  dplyr::bind_rows(lapply(parameters$variables, function(v) {
    x <- .ClusterObservedMatrix(parameters, data, v)
    rows <- which(is.finite(x[, 1L]))
    rows <- rows[order(x[rows, 1L])]
    if (length(rows) < minimum) stop("Too few people for pooled variable ranges: ", v, call. = FALSE)
    groups <- unname(split(rows, pmin(ceiling(seq_along(rows) / minimum), floor(length(rows) / minimum))))
    repeat {
      means <- vapply(groups, function(idx) mean(x[idx, 1L]), numeric(1))
      bad <- vapply(means, .ClusterExportRareMatch, logical(1), training = training, variable = v)
      if (allow_individual_values || !any(bad)) break
      if (length(groups) == 1L) stop("Cannot construct safe pooled variable ranges: ", v, call. = FALSE)
      small <- which(bad)[1L]
      target <- if (small == length(groups)) small - 1L else small + 1L
      groups[[target]] <- c(groups[[target]], groups[[small]])
      groups <- groups[-small]
    }
    tibble::tibble(Variable = v, Label = unname(parameters$labels[v]), N = length(rows),
      Minimum = min(means), Maximum = max(means), PoolMinN = min(lengths(groups)),
      Policy = "Envelope of means of sorted training groups; not individual extrema.")
  }))
}

.ClusterExportAudit <- function(object, model, allow_individual_values = FALSE, medoids = "pooled") {
  parameters <- .ClusterProjectionParameters(model)
  training <- .ClusterExportTraining(parameters, model$DataWithClusters)
  problems <- character()
  Add <- function(path, reason) problems <<- unique(c(problems, paste0(path, ": ", reason)))
  Structural <- function(path) {
    parameter <- "^export\\$(ProjectionParameters|ProjectionReference\\$parameters|MaskedProjectionCache\\$[^$]+\\$parameters)\\$"
    parameter_metadata <- paste0(parameter,
      "((seed|seeds|selected|settings|grid)(\\$|$)|(clusters|core_clusters|exemplar_n|z_variables)$|nodes\\$(NodeID|Cluster|NodeN)$|review_basis\\$order$|scaling\\$Parameters\\$N$)")
    synthetic_metadata <- "^export\\$ProjectionReference\\$synthetic\\$(version|n|training_n|min_cell_synthetic|cluster_proportions|node_proportions|units\\$[^$]+\\$(n|weight|cluster_weights|nodes))($|\\$)"
    specification_metadata <- "^export\\$Specification\\$(seed|seeds|selected|projection|sharing\\$(reference_quantiles|min_cell|sparse_min|seed_export|sparse_nodes|audit))($|\\$)"
    reference_prefix <- "^export\\$(ProjectionReference|MaskedProjectionCache\\$[^$]+)\\$"
    reference_metadata <- paste0(reference_prefix,
      "(reference|benchmark_reference|residual_reference\\$[^$]+)\\$(n|probabilities|less|at_most|policy)($|\\$)")
    summary_metadata <- paste0(reference_prefix,
      "(cluster_proportions|node_proportions|group_reference\\$(n|node_counts|node_unusual)|mask_check\\$(confusion|(overall|by_cluster)\\$(N|PairedN)))($|\\$)")
    range_metadata <- "^export\\$ProjectionReference\\$variable_ranges\\$(N|PoolMinN)$"
    sensitivity_metadata <- "^export\\$Specification\\$sharing\\$sensitivity\\$(training|synthetic)\\$(summary\\$N|by_node\\$(N|Node))$"
    grepl(parameter_metadata, path) || grepl(synthetic_metadata, path) ||
      grepl(specification_metadata, path) || grepl(reference_metadata, path) ||
      grepl(summary_metadata, path) || grepl(range_metadata, path) || grepl(sensitivity_metadata, path)
  }
  Profile <- function(value, path, variables = names(value), scale = NULL) {
    if (is.null(variables) || !any(variables %in% training$variables)) {
      if (length(value) == length(training$variables)) variables <- training$variables else {
        if (length(value) >= 2L) for (reference in training[c("raw", "z")]) {
          for (i in seq_len(nrow(reference))) {
            matches <- outer(value, reference[i, ], function(a, b) is.finite(a) & is.finite(b) & abs(a - b) <= 1e-10)
            if (sum(rowSums(matches) > 0L) >= 2L && sum(colSums(matches) > 0L) >= 2L) {
              Add(path, "possible individual profile match in an unnamed partial vector")
              return(invisible(NULL))
            }
          }
        }
        return(invisible(NULL))
      }
    }
    if (.ClusterExportProfileMatch(value, training, variables, scale)) Add(path, "individual profile match on at least two coordinates (all coordinates for a one-variable profile)")
  }
  CheckSize <- function(x, path) {
    if ((!is.null(dim(x)) && nrow(x) == training$n) || length(x) == training$n)
      Add(path, "object has training-sized nrow or length")
    if (is.list(x)) for (i in seq_along(x)) CheckSize(x[[i]], paste0(path, "[[", i, "]]"))
    invisible(NULL)
  }
  Walk <- function(x, path = "export", column = FALSE, metadata = FALSE) {
    if (is.null(x)) return(invisible(NULL))
    if ((!is.null(dim(x)) && nrow(x) == training$n) || length(x) == training$n)
      Add(path, "object has training-sized nrow or length")
    medoid_path <- "^export\\$(ProjectionParameters|ProjectionReference\\$parameters|MaskedProjectionCache\\$[^$]+\\$parameters)\\$medoids$"
    for (name in intersect(names(attributes(x)), c("names", "dim", "dimnames", "class", "row.names", "levels", "label")))
      CheckSize(attr(x, name), paste0(path, "@", name))
    if (identical(medoids, "keep") && grepl(medoid_path, path)) {
      for (name in setdiff(names(attributes(x)), c("names", "dim", "dimnames", "class", "row.names", "levels", "label")))
        Walk(attr(x, name), paste0(path, "@", name))
      if (is.data.frame(x)) for (name in setdiff(names(x), parameters$variables)) Walk(x[[name]], paste0(path, "$", name))
      return(invisible(NULL))
    }
    if (is.environment(x) || is.function(x) || is.language(x)) {
      Add(path, "uninspectable environment, function or call")
      return(invisible(NULL))
    }
    metadata <- metadata || Structural(path)
    if (is.data.frame(x)) {
      vars_Measured <- intersect(names(x), training$variables)
      if (!metadata && length(vars_Measured)) for (i in seq_len(nrow(x))) {
        vars_Numeric <- vars_Measured[vapply(x[, vars_Measured, drop = FALSE], is.numeric, logical(1))]
        if (length(vars_Numeric)) Profile(as.numeric(x[i, vars_Numeric, drop = TRUE]), paste0(path, "[", i, ",]"), vars_Numeric,
          if (grepl("\\$medoids$", path) && !is.null(parameters$gower)) "raw" else NULL)
      }
      numeric_columns <- names(x)[vapply(x, is.numeric, logical(1))]
      parameter_frame <- "^export\\$(ProjectionParameters|ProjectionReference\\$parameters|MaskedProjectionCache\\$[^$]+\\$parameters)\\$(nodes|scaling\\$Parameters)$"
      reference_frame <- "^export\\$(ProjectionReference|MaskedProjectionCache\\$[^$]+)\\$(variable_ranges|mask_check\\$(overall|by_cluster))$"
      known_frame <- grepl(parameter_frame, path) || grepl(reference_frame, path) ||
        grepl("^export\\$Specification\\$sharing\\$sensitivity\\$|^export\\$StructureReference(\\$|$)", path)
      if (!metadata && !length(vars_Measured) && length(numeric_columns) && !known_frame)
        for (i in seq_len(nrow(x))) Profile(as.numeric(x[i, numeric_columns, drop = TRUE]), paste0(path, "[", i, ",]"), NULL)
      if (!metadata && !length(vars_Measured) && !known_frame) for (name in numeric_columns)
        Profile(as.numeric(x[[name]]), paste0(path, "$", name), row.names(x))
      if (!metadata && "Variable" %in% names(x)) for (name in intersect(c("Minimum", "Maximum", "Mean"), names(x))) {
        if (is.numeric(x[[name]])) Profile(x[[name]], paste0(path, "$", name), as.character(x$Variable),
          if (name == "Mean") "raw" else "z")
      }
      for (name in names(x)) Walk(x[[name]], paste0(path, "$", name), column = TRUE, metadata = metadata)
    } else if (is.list(x)) {
      scalar_profile <- length(x) >= 2L && all(vapply(x, function(value) is.numeric(value) && length(value) == 1L, logical(1)))
      statistical_list <- grepl("^export\\$StructureReference(\\$|$)|^export\\$(ProjectionReference|MaskedProjectionCache\\$[^$]+)\\$(structure|moments)(\\$|$)", path)
      if (!metadata && scalar_profile && !statistical_list) Profile(unlist(x, use.names = FALSE), path, names(x))
      for (i in seq_along(x)) {
        name <- names(x)[i]
        if (is.null(name) || is.na(name) || !nzchar(name)) name <- paste0("[[", i, "]]")
        Walk(x[[i]], paste0(path, "$", name), metadata = metadata)
      }
    } else if (is.numeric(x) && !metadata) {
      vars_Named <- names(x)
      if (is.null(dim(x)) && length(vars_Named) == length(x) && all(vars_Named %in% training$variables)) {
        rare <- any(vapply(seq_along(x), function(j) .ClusterExportRareMatch(x[j], training, vars_Named[j]), logical(1)))
      } else rare <- .ClusterExportRareMatch(as.numeric(x), training,
        if (sub(".*\\$", "", path) %in% training$variables) sub(".*\\$", "", path) else NULL)
      if (rare) Add(path, "single value unique to one training person")
      leaf <- sub(".*\\$", "", path)
      parameter_prefix <- "^export\\$(ProjectionParameters|ProjectionReference\\$parameters|MaskedProjectionCache\\$[^$]+\\$parameters)\\$"
      statistics <- grepl(paste0(parameter_prefix,
        "(gaussian\\$(sigma|pro)|pca|mca|lca|gower|scaling|review_basis)(\\$|$)"), path) ||
        grepl("^export\\$(ProjectionReference|MaskedProjectionCache\\$[^$]+)\\$(reference|residual_reference|benchmark_reference|group_reference|structure)(\\$|$)", path) ||
        grepl("^export\\$StructureReference(\\$|$)|^export\\$Specification\\$sharing\\$sensitivity(\\$|$)", path) ||
        grepl("^export\\$ProjectionReference\\$synthetic\\$(overall|units\\$[^$]+)\\$covariance$", path) ||
        grepl(paste0(parameter_prefix, "(nodes\\$(NodeProb[^$]*|NodeUncertainty)|exemplar_core_distance|support_thresholds)$"), path)
      if (!statistics && !column) {
        known_mean <- grepl(paste0(parameter_prefix, "gaussian\\$mean$"), path)
        known_prototype <- grepl(paste0(parameter_prefix, "(cores|codes|centers|medoids)$"), path)
        if (is.matrix(x) && known_mean) {
          if (nrow(x) == length(training$variables)) for (j in seq_len(ncol(x)))
            Profile(x[, j], paste0(path, "[,", j, "]"), training$variables, "z")
        } else if (is.matrix(x) && known_prototype) {
          if (ncol(x) == length(training$variables)) for (i in seq_len(nrow(x)))
            Profile(x[i, ], paste0(path, "[", i, ",]"), colnames(x) %||% training$variables, "z")
        } else if (!is.null(dim(x))) {
          # Unknown arrays have no declared prototype orientation. Inspect
          # vectors along every axis, including column-oriented profiles.
          dimensions <- dim(x)
          for (axis in seq_along(dimensions)) {
            if (dimensions[axis] < min(2L, length(training$variables)) || !dimensions[axis]) next
            order <- c(axis, setdiff(seq_along(dimensions), axis))
            vectors <- matrix(as.numeric(aperm(x, order)), nrow = dimensions[axis])
            variables <- dimnames(x)[[axis]]
            for (j in seq_len(ncol(vectors))) Profile(vectors[, j],
              paste0(path, "[axis=", axis, ",vector=", j, "]"), variables)
          }
        } else if (is.null(dim(x))) Profile(x, path, names(x),
          if (leaf == "mean" || grepl("\\$cluster_profiles\\$", path)) "z" else NULL)
      }
    }
    attributes <- attributes(x)
    for (name in setdiff(names(attributes), c("names", "dim", "dimnames", "class", "row.names", "levels", "label")))
      Walk(attributes[[name]], paste0(path, "@", name))
    invisible(NULL)
  }
  Walk(object)
  if (length(problems)) {
    message <- paste0("Export privacy scan found ", length(problems), " issue(s):\n", paste(problems, collapse = "\n"))
    if (allow_individual_values) warning(message, call. = FALSE) else stop(message, call. = FALSE)
  }
  invisible(list(passed = !length(problems), issues = length(problems), tolerance = 1e-10,
    policy = "Two-coordinate same-person profiles; unique-person single values; structural metadata and categorical labels excepted."))
}

.ClusterExportNativeReference <- function(model, pooled, fold_pooled, mask, quantiles, minimum) {
  parameters <- pooled$parameters
  training <- model$DataWithClusters
  slot <- .ClusterNativeInfo(model)
  original <- model[[slot]]$ProjectionReference
  observed <- setdiff(parameters$variables, mask)
  fold <- original$crossfit$Fold
  if (!length(fold) || !length(fold_pooled)) stop("Frozen training folds are required to recalibrate pooled exports.", call. = FALSE)
  distance <- rep(NA_real_, nrow(training))
  for (j in seq_along(fold_pooled)) {
    train_rows <- which(!is.na(fold) & fold != j)
    held <- which(fold == j)
    current <- fold_pooled[[j]]$parameters
    if (!is.null(current$cores)) {
      labels <- .ClusterExportCoreLabels(original$fold_models[[j]], training[train_rows, , drop = FALSE])
      current <- .ClusterExportSupport(current, training[train_rows, , drop = FALSE], observed,
        labels, fold_pooled[[j]]$groups, minimum)
    }
    moments <- .ClusterMaskedMoments(.ClusterParameterScore(current, training[train_rows, , drop = FALSE], observed))
    distance[held] <- .ClusterMaskedScores(.ClusterParameterScore(current, training[held, , drop = FALSE], observed), moments)
  }
  if (!is.null(parameters$cores)) {
    labels <- .ClusterExportCoreLabels(.ClusterProjectionParameters(model), training)
    parameters <- .ClusterExportSupport(parameters, training, observed, labels, pooled$groups, minimum)
  }
  scored <- .ClusterParameterScore(parameters, training, observed)
  full <- .ClusterParameterScore(pooled$parameters, training)
  moments <- .ClusterMaskedMoments(scored)
  check <- .ClusterRecovery(full$cluster, scored$cluster, scored$boundary, full$boundary, mask, parameters$labels)
  check$calibration_source <- "prepared"
  list(mask = mask, observed = observed, parameters = parameters, moments = moments,
    reference = .ClusterQuantileReference(distance, quantiles,
      parameters$settings$unusual_alpha %||% .01, parameters$settings$outlier_alpha %||% .001),
    mask_check = check, calibration_source = "prepared", scoring_version = 2L,
    source_signature = digest::digest(pooled$parameters, algo = "xxhash64"),
    cluster_proportions = prop.table(table(scored$cluster)))
}

.ClusterExportRepairSOM <- function(out, model, minimum, allow_individual_values = FALSE) {
  if (allow_individual_values) return(out)
  parameters <- out$ProjectionParameters
  training <- .ClusterExportTraining(parameters, model$DataWithClusters)
  x <- .ClusterObservedMatrix(parameters, model$DataWithClusters, parameters$variables)
  Repair <- function(codes) {
    for (j in seq_len(nrow(codes))) {
      value <- codes[j, ]
      if (.ClusterExportProfileMatch(value, training, parameters$variables, "z") ||
          any(vapply(seq_along(value), function(i) .ClusterExportRareMatch(value[i], training, parameters$variables[i]), logical(1)))) {
        candidates <- order(rowSums(sweep(x, 2L, value, "-")^2))
        codes[j, ] <- .ClusterExportSafeMean(x, candidates, training, "z", minimum, allow_individual_values)$value
      }
    }
    codes
  }
  out$ProjectionParameters$codes <- Repair(out$ProjectionParameters$codes)
  out$FoldScorers <- lapply(out$FoldScorers, function(fold) list(codes = Repair(fold$codes)))
  out
}

.ClusterExportSynthetic <- function(model, minimum, allow_individual_values = FALSE) {
  synthetic <- .ClusterBuildSynthetic(model, min_cell_synthetic = max(5L, minimum))
  if (is.null(synthetic) || !length(synthetic$numeric) || allow_individual_values) return(synthetic)
  parameters <- .ClusterProjectionParameters(model)
  data <- model$DataWithClusters
  if (parameters$som && identical(parameters$scaling_type, "PreZScored"))
    for (j in seq_along(parameters$variables)) data[[parameters$variables[j]]] <- data[[parameters$z_variables[j]]]
  eligible <- !is.na(data$Cluster) & stats::complete.cases(data[, parameters$variables, drop = FALSE])
  data <- data[eligible, , drop = FALSE]
  x <- .ClusterObservedMatrix(parameters, data, synthetic$numeric)
  training <- .ClusterExportTraining(parameters, model$DataWithClusters)
  groups <- lapply(synthetic$units, function(unit) if (parameters$som)
    which(data$SOM_Node %in% unit$nodes) else which(data$Cluster %in% as.integer(names(unit$cluster_weights))))
  Bad <- function(rows) {
    value <- colMeans(x[rows, , drop = FALSE])
    .ClusterExportProfileMatch(value, training, names(value), "z") ||
      any(vapply(seq_along(value), function(j) .ClusterExportRareMatch(value[j], training, names(value)[j]), logical(1)))
  }
  while (length(groups) > 1L && any(vapply(groups, Bad, logical(1)))) {
    small <- which(vapply(groups, Bad, logical(1)))[1L]
    other <- setdiff(seq_along(groups), small)
    own_labels <- unique(data$Cluster[groups[[small]]])
    same <- other[vapply(other, function(j) any(data$Cluster[groups[[j]]] %in% own_labels), logical(1))]
    if (length(same)) other <- same
    center <- colMeans(x[groups[[small]], , drop = FALSE])
    target <- other[which.min(vapply(other, function(j) sum((colMeans(x[groups[[j]], , drop = FALSE]) - center)^2), numeric(1)))]
    groups[[target]] <- union(groups[[target]], groups[[small]])
    groups <- groups[-small]
  }
  if (any(vapply(groups, Bad, logical(1)))) stop("Cannot pool synthetic summaries away from individual profile matches.", call. = FALSE)
  synthetic$units <- lapply(groups, function(rows) {
    labels <- data$Cluster[rows]
    frequencies <- lapply(synthetic$categorical, function(v) as.numeric(prop.table(table(factor(as.character(data[[v]][rows]), levels = synthetic$levels[[v]])))))
    names(frequencies) <- synthetic$categorical
    list(n = as.integer(length(rows)), weight = length(rows) / nrow(data), cluster_weights = prop.table(table(labels)),
      nodes = if (parameters$som) sort(unique(data$SOM_Node[rows])) else NULL,
      mean = colMeans(x[rows, , drop = FALSE]), covariance = .ClusterSyntheticCovariance(x[rows, , drop = FALSE]),
      probabilities = frequencies)
  })
  if (parameters$som) synthetic$node_proportions <- stats::setNames(vapply(synthetic$units, `[[`, numeric(1), "weight"), seq_along(groups))
  synthetic
}
