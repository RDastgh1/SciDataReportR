.RCIColumns <- function(data, metadata) {
  vars <- metadata$VariablesUsed
  if (metadata$DataFormat == "long") {
    if (!all(vars %in% names(data))) stop("Missing outcome columns: ", paste(setdiff(vars, names(data)), collapse = ", "))
    return(stats::setNames(as.list(vars), vars))
  }
  mapping <- metadata$VisitMap
  if (!is.null(mapping)) {
    if (!is.list(mapping) || anyDuplicated(names(mapping)) || !setequal(names(mapping), vars)) {
      stop("visit_map must have one named entry per variable.")
    }
    baseline_name <- as.character(metadata$BaselineVisit)
    columns <- lapply(mapping[vars], function(x) {
      visits <- names(x)
      if (!is.character(x) || length(x) < 2L || !baseline_name %in% visits ||
          anyNA(visits) || any(!nzchar(trimws(visits))) || anyDuplicated(visits) ||
          !all(x %in% names(data))) stop("Check visit_map labels, baseline and column names.")
      x[c(baseline_name, setdiff(visits, baseline_name))]
    })
    if (anyDuplicated(unlist(columns, use.names = FALSE))) stop("Each visit_map column must be unique.")
    return(columns)
  }
  prefix <- metadata$SpecifierPosition == "prefix"
  baseline <- metadata$BaselineSpecifier
  followup <- metadata$FollowupSpecifier
  for (x in list(baseline, followup)) {
    if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
      stop("Specify BaselineSpecifier and FollowupSpecifier for wide data.")
    }
  }
  columns <- lapply(vars, function(var) {
    first <- if (prefix) paste0(baseline, var) else paste0(var, baseline)
    if (!first %in% names(data)) stop("Missing baseline column ", first)
    candidates <- setdiff(names(data), first)
    matches <- if (prefix) {
      startsWith(candidates, followup) & endsWith(candidates, var)
    } else {
      startsWith(candidates, paste0(var, followup))
    }
    rest <- if (prefix) {
      substr(candidates, nchar(followup) + 1L, nchar(candidates) - nchar(var))
    } else substring(candidates, nchar(var) + nchar(followup) + 1L)
    valid <- if (prefix) grepl("^([0-9]+_?)?$", rest) else grepl("^(_?[0-9]+)?$", rest)
    if (any(matches & !valid)) {
      warning("Excluded ambiguous follow-up columns for ", var, ": ",
        paste(candidates[matches & !valid], collapse = ", "), ". Use visit_map to include specific visits.", call. = FALSE)
    }
    later <- candidates[matches & valid]
    if (!length(later)) stop("No follow-up columns for ", var)
    visits <- if (prefix) sub("_$", "", substr(later, 1L, nchar(later) - nchar(var))) else
      sub("^_", "", substring(later, nchar(var) + 1L))
    stats::setNames(c(first, later), c(as.character(metadata$BaselineVisit), visits))
  })
  if (anyDuplicated(unlist(columns, use.names = FALSE))) stop("Ambiguous wide column names. Use long data.")
  stats::setNames(columns, vars)
}

.FitRCIPair <- function(df_Pairs) {
  if (nrow(df_Pairs) < 5L) return("Fewer than five complete pairs")
  model <- stats::lm(Followup ~ Baseline, data = df_Pairs)
  if (model$rank < 2L) return("Constant baseline")
  scale <- sqrt(mean(df_Pairs$Followup^2))
  see <- sqrt(sum(stats::residuals(model)^2) / stats::df.residual(model))
  if (!is.finite(see) || see <= 100 * .Machine$double.eps * scale) return("No residual variation")
  list(Model = model, SEE = see, N = nrow(df_Pairs), RSquared = summary(model)$r.squared)
}

.RunRCI <- function(data, metadata, Relabel, ReturnCombinedData, object = NULL) {
  .ValidateCombinedData(ReturnCombinedData)
  id <- metadata$IDColumn
  vars <- metadata$VariablesUsed
  wide <- metadata$DataFormat == "wide"
  first <- as.character(metadata$BaselineVisit)
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) ||
      length(id) != 1L || !id %in% names(data)) stop("Supply data with a valid id_var.")
  if (!is.character(vars) || !length(vars) || anyNA(vars) || any(!nzchar(vars)) ||
      anyDuplicated(vars)) stop("Provide unique variable names.")
  if (length(first) != 1L || is.na(first) || !nzchar(first)) stop("Specify BaselineVisit.")
  if (id %in% c("Visit","Variable","Label","OutsideReferenceRange","Baseline","Followup","Predicted","Residual","RCI","Classification")) {
    stop("Rename the ID column to avoid a reserved RCI output name.")
  }
  ids <- data[[id]]
  if (anyNA(ids) || any(!nzchar(trimws(as.character(ids))))) stop("Missing or blank participant ID.")
  metadata$Participants <- length(unique(ids))
  if (wide) {
    if (anyDuplicated(ids)) stop("Duplicate participant ID in wide data.")
  } else {
    if (length(metadata$VisitColumn) != 1L || !metadata$VisitColumn %in% names(data)) stop("Specify VisitColumn.")
    visit <- as.character(data[[metadata$VisitColumn]])
    if (anyNA(visit) || any(!nzchar(trimws(visit)))) stop("Missing visit labels.")
    if (anyDuplicated(data.frame(ids, visit))) stop("Duplicate participant and visit. Resolve repeated records first.")
    if (!first %in% visit) stop("BaselineVisit is absent from the data.")
  }
  columns <- .RCIColumns(data, metadata)
  if (!all(vapply(data[unlist(columns, use.names = FALSE)], is.numeric, logical(1)))) {
    stop("RCI outcomes must be numeric.")
  }
  labels <- vapply(vars, function(var) {
    label <- if (Relabel) attr(data[[columns[[var]][1]]], "label", exact = TRUE)
    if (!is.null(object)) label <- object$Variables$Label[match(var, object$Variables$Variable)]
    if (length(label) == 1L && !is.na(label) && nzchar(label)) as.character(label) else var
  }, character(1))
  models <- object$Models
  if (is.null(object)) models <- list()
  metadata$OutsideReferenceRows <- integer()
  metadata$BaselineRows <- if (wide) integer() else which(visit == first)
  scores <- generated <- results <- diagnostics <- list()
  plots <- list(Spaghetti = list(), Waterfall = list(), Quadrant = list())
  classes <- c("Reliable Decline", "Stable", "Reliable Increase")
  cutoff <- metadata$ZThreshold
  for (var in vars) {
    cols <- columns[[var]]
    visits <- if (wide) names(cols) else unique(visit)
    if (anyDuplicated(visits) || any(!nzchar(visits))) stop("Ambiguous visit labels for ", var)
    if (!is.null(metadata$VisitOrder)) {
      order <- as.character(metadata$VisitOrder)
      if (anyDuplicated(order) || !all(visits %in% order)) stop("VisitOrder must include each visit once.")
      visits <- order[order %in% visits]
    }
    later <- setdiff(visits, first)
    if (!length(later)) stop("No follow-up visits.")
    baseline_rows <- if (wide) seq_along(ids) else which(visit == first)
    fits <- df_Scored <- list()
    for (v in later) {
      rows <- if (wide) seq_along(ids) else which(visit == v)
      matched <- baseline_rows[match(ids[rows], ids[baseline_rows])]
      df_Pairs <- data.frame(Baseline = data[[cols[1]]][matched],
        Followup = data[[if (wide) cols[[v]] else var]][rows])
      valid <- is.finite(df_Pairs$Baseline) & is.finite(df_Pairs$Followup)
      df_Complete <- df_Pairs[valid, , drop = FALSE]
      if (is.null(object)) {
        fit <- .FitRCIPair(df_Complete)
        if (is.list(fit)) {
          fit$Threshold <- cutoff
          fits[[v]] <- fit
        }
      } else {
        saved <- models[[var]]
        fit <- if (is.null(saved$ByVisit)) saved else saved$ByVisit[[v]]
        if (is.null(fit)) fit <- "No reference model for visit"
      }
      if (is.list(fit) && (!is.finite(fit$SEE) || fit$SEE <= 0)) stop("Invalid reference residual SD.")
      status <- if (is.character(fit)) fit else if (!any(valid)) "No complete pairs" else "OK"
      diagnostics[[length(diagnostics) + 1L]] <- tibble::tibble(Variable = var, Visit = v,
        FollowupRows = length(rows), MissingBaseline = sum(!is.finite(df_Pairs$Baseline)),
        MissingFollowup = sum(!is.finite(df_Pairs$Followup)), BaselineOnly = sum(!ids[baseline_rows] %in% ids[rows]),
        CompletePairs = sum(valid), Scored = if (status == "OK") sum(valid) else 0L, Status = status)
      key <- if (wide) v else "all"
      if (wide || v == later[1]) {
        suffix <- if (wide) paste0("_", make.names(key)) else ""
        preferred <- paste0(var, c("_RCI", "_ChangeClassification"), suffix)
        saved_columns <- object$GeneratedVariables
        if (all(c("Source", "Visit", "Type") %in% names(saved_columns))) {
          include <- saved_columns$Source == var
          if (wide) include <- include & saved_columns$Visit %in% v
          if (sum(include) == 2L) preferred <- saved_columns$Variable[include]
        }
        vars_new <- .ResolveScoreNames(preferred, c(names(data), names(scores)))
        scores[[vars_new[1]]] <- rep(NA_real_, nrow(data))
        scores[[vars_new[2]]] <- factor(rep(NA_character_, nrow(data)), levels = classes)
        generated[[length(generated) + 1L]] <- tibble::tibble(Variable = vars_new,
          Label = paste0(labels[[var]], c(" RCI", " Change Classification"), if (wide) paste0(" ", v) else ""),
          Type = c("RCI", "Classification"), Source = var, Visit = if (wide) v else NA_character_)
      }
      if (status != "OK") next
      predicted <- as.numeric(stats::predict(fit$Model, newdata = df_Complete))
      residual <- df_Complete$Followup - predicted
      z <- residual / fit$SEE
      if (any(!is.finite(z))) stop("Nonfinite RCI for ", var, " at ", v)
      classification <- factor(classes[2L + (z >= cutoff) - (z <= -cutoff)], levels = classes)
      index <- rows[valid]
      scores[[vars_new[1]]][index] <- z
      scores[[vars_new[2]]][index] <- classification
      training <- fit$Model$model[["Baseline"]]
      outside <- rep(NA, length(index))
      if (length(training)) {
        outside <- df_Complete$Baseline < min(training) | df_Complete$Baseline > max(training)
        metadata$OutsideReferenceRows <- union(metadata$OutsideReferenceRows, index[which(outside)])
      }
      df_Scored[[v]] <- tibble::tibble(!!id := ids[index], Visit = v, Variable = var,
        OutsideReferenceRange = outside, Label = labels[[var]], Baseline = df_Complete$Baseline, Followup = df_Complete$Followup,
        Predicted = predicted, Residual = residual, RCI = z, Classification = classification)
    }
    if (!length(df_Scored)) next
    if (is.null(object)) {
      entry <- if (length(fits) == 1L) fits[[1L]] else list()
      entry$ByVisit <- fits
      models[[var]] <- entry
    }
    results[[var]] <- dplyr::bind_rows(df_Scored)
    figures <- .RCIPlots(results[[var]], labels[[var]], first, later, cutoff, classes)
    for (type in names(figures)) plots[[type]][[var]] <- figures[[type]]
  }
  df_Checks <- dplyr::bind_rows(diagnostics)
  issues <- unique(df_Checks$Status[df_Checks$Status != "OK"])
  if (!length(results)) stop("No valid RCI results. ", paste(issues, collapse = ". "))
  if (length(issues)) warning("Some RCI results unavailable. See Diagnostics. ", paste(issues, collapse = ". "), call. = FALSE)
  df_Generated <- dplyr::bind_rows(generated)
  for (i in seq_along(scores)) attr(scores[[i]], "label") <- df_Generated$Label[i]
  df_Scores <- tibble::as_tibble(scores)
  df_Combined <- NULL
  if (ReturnCombinedData) {
    df_Combined <- data
    df_Combined[names(scores)] <- df_Scores
  }
  excluded <- if (!is.null(metadata$BaselineRows) || identical(metadata$DataFormat, "wide")) {
    setdiff(which(rowSums(!is.na(df_Scores)) == 0L), metadata$BaselineRows)
  }
  df_Checks <- .DiagnosticTable(df_Checks, nrow(df_Scores), metadata$Participants, excluded,
    failures = df_Checks[df_Checks$Status != "OK", , drop = FALSE],
    OutsideReferenceRows = metadata$OutsideReferenceRows, BaselineRows = metadata$BaselineRows)
  structure(list(Metadata = metadata, Variables = tibble::tibble(Variable = vars, Label = unname(labels)),
    GeneratedVariables = df_Generated, Models = models, RCIValues = dplyr::bind_rows(results),
    Scores = df_Scores, ScoreNames = names(scores), CombinedData = df_Combined,
    Diagnostics = df_Checks, Plots = plots), class = "SciDataReportR_RCI")
}

.RCIPlots <- function(df_Values, label, first, later, cutoff, classes) {
  df_Values$Visit <- factor(df_Values$Visit, levels = later)
  df_Values$Index <- stats::ave(df_Values$RCI, df_Values$Visit, FUN = function(x) rank(x, ties.method = "first"))
  colors <- stats::setNames(c("#b35806", "grey70", "#1f4e79"), classes)
  base <- ggplot2::ggplot(df_Values, ggplot2::aes(color = .data$Classification,
    text = FormatPlotTooltip(Classification = .data$Classification,
      Baseline = .data$Baseline, Followup = .data$Followup, RCI = .data$RCI))) +
    ggplot2::scale_color_manual(values = colors) + ggplot2::theme_bw()
  if (length(later) > 1L) base <- base + ggplot2::facet_wrap(~ Visit, scales = "free_x")
  trajectory <- base +
    ggplot2::geom_segment(ggplot2::aes(x = 1, xend = 2, y = .data$Baseline, yend = .data$Followup)) +
    ggplot2::geom_point(ggplot2::aes(x = 1, y = .data$Baseline)) +
    ggplot2::geom_point(ggplot2::aes(x = 2, y = .data$Followup)) +
    ggplot2::scale_x_continuous(breaks = 1:2, labels = c(first, if (length(later) == 1L) later else "Follow-up")) +
    ggplot2::labs(x = NULL, y = label)
  base <- base + ggplot2::geom_hline(yintercept = c(-cutoff, cutoff), linetype = 2) +
    ggplot2::labs(y = paste(label, "RCI"))
  list(Spaghetti = trajectory,
    Waterfall = base + ggplot2::geom_col(ggplot2::aes(x = .data$Index, y = .data$RCI,
      fill = .data$Classification)) + ggplot2::scale_fill_manual(values = colors) +
      ggplot2::labs(x = "Participant rank"),
    Quadrant = base + ggplot2::geom_point(ggplot2::aes(x = .data$Baseline, y = .data$RCI)) +
      ggplot2::labs(x = paste("Baseline", label)))
}
