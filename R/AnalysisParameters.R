.ValidateProportion <- function(value, argument, allow_zero = TRUE) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value > 1 || value < 0 || (!allow_zero && value == 0)) {
    stop(argument, " must be a finite proportion in ",
         if (allow_zero) "[0, 1]." else "(0, 1].", call. = FALSE)
  }
}

.RestoreOrdinalColumns <- function(result, original, maps) {
  if (!length(maps) || !is.data.frame(result)) return(result)
  index <- if (".row_id" %in% names(result)) result$.row_id else seq_len(nrow(result))
  for (v in Reduce(intersect, list(names(result), names(original), names(maps)))) {
    result[[v]] <- original[[v]][index]
  }
  result
}

.ValidateComponentCount <- function(n_components) {
  if (!is.null(n_components) && (!is.numeric(n_components) || length(n_components) != 1L ||
      !is.finite(n_components) || n_components < 1 || n_components > .Machine$integer.max ||
      n_components != floor(n_components))) {
    stop("n_components must be NULL or a positive integer.", call. = FALSE)
  }
}

.OrdinalMode <- function(Ordinal, treatment, choices) {
  if (!is.null(Ordinal)) {
    if (!is.logical(Ordinal) || length(Ordinal) != 1L || is.na(Ordinal))
      stop("Ordinal must be TRUE or FALSE.", call. = FALSE)
    if (!is.null(treatment)) stop("Supply only one of Ordinal and TreatOrdinalAs.", call. = FALSE)
    return(if (Ordinal) choices[1L] else "Exclude")
  }
  if (is.null(treatment)) choices[1L] else match.arg(treatment, choices)
}

.IsOrdinal <- function(x) is.ordered(x) || identical(attr(x, "scidr_type"), "ordinal")

.OrdinalRanks <- function(categories) {
  scores <- stats::setNames(seq_along(categories), categories)
  attr(scores, "source") <- "rank"
  scores
}

.OrdinalMaps <- function(data, variables) {
  if (!is.data.frame(data) || !is.character(variables)) return(list())
  vars_selected <- intersect(variables, names(data))
  vars_ordered <- vars_selected[vapply(data[vars_selected], .IsOrdinal, logical(1))]
  lapply(as.list(data[vars_ordered]), function(x) {
    categories <- levels(x)
    if (is.null(categories)) categories <- names(attr(x, "scidr_ordinal_scores", exact = TRUE))
    if (is.null(categories)) stop("Supply ordered levels before scoring an ordinal variable.")
    .OrdinalRanks(categories)
  })
}

.ApplyOrdinalMaps <- function(data, maps) {
  for (v in intersect(names(maps), names(data))) {
    x <- data[[v]]
    scores <- maps[[v]]
    if (is.numeric(x) && !.IsOrdinal(x)) {
      if (any(!is.na(x) & !x %in% scores)) stop("Supply ordered levels or fitted ranks for ", v, ".")
      next
    }
    keys <- as.character(x)
    unknown <- setdiff(unique(keys[!is.na(x)]), names(scores))
    if (length(unknown)) stop("Unknown ordinal level in ", v, ": ", paste(unknown, collapse = ", "), call. = FALSE)
    values <- unname(scores[keys])
    attr(values, "label") <- attr(x, "label", exact = TRUE)
    attr(values, "scidr_ordinal_score_source") <- attr(scores, "source")
    data[[v]] <- values
  }
  data
}

.ScoreOrdinals <- function(data, variables) {
  .ApplyOrdinalMaps(data, .OrdinalMaps(data, variables))
}
