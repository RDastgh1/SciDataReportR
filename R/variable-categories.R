# Match categories before sorting. Ordinal analyses can create two rows from one input.
ScidrVariableCategories <- function(categories, column, requested, present = requested) {
  if (is.null(categories)) return(stats::setNames(rep(NA_character_, length(present)), present))
  if (is.data.frame(categories)) {
    if (!is.character(column) || length(column) != 1L || is.na(column) ||
        !nzchar(column) || !all(c("Variable", column) %in% names(categories))) {
      stop("VariableCategories must contain Variable and the selected CategoryColumn.", call. = FALSE)
    }
    keys <- as.character(categories$Variable)
    values <- as.character(categories[[column]])
  } else {
    if (!is.atomic(categories) || !is.null(dim(categories))) {
      stop("Supply a codebook or a vector for VariableCategories.", call. = FALSE)
    }
    keys <- names(categories)
    values <- as.character(categories)
    if (is.null(keys) || all(!nzchar(keys))) {
      if (length(values) == length(requested)) {
        keys <- requested
      } else if (length(values) == length(present)) {
        keys <- present
      } else {
        stop("Supply one category per requested variable.", call. = FALSE)
      }
    }
  }
  if (anyNA(keys) || any(!nzchar(trimws(keys)))) {
    stop("VariableCategories contains a missing or empty variable name.", call. = FALSE)
  }
  values[!nzchar(trimws(values))] <- NA_character_
  df_Map <- unique(data.frame(key = keys, value = values, stringsAsFactors = FALSE))
  conflicts <- unique(df_Map$key[duplicated(df_Map$key)])
  if (length(conflicts)) stop("VariableCategories contains conflicting mappings for: ",
    paste(conflicts, collapse = ", "), call. = FALSE)
  index <- match(present, keys)
  source <- sub("^\\.scidr_ordinal_(categorical|continuous)_", "", present)
  index[is.na(index)] <- match(source[is.na(index)], keys)
  result <- values[index]
  if (anyNA(result)) warning("Missing categories for: ",
    paste(unique(source[is.na(result)]), collapse = ", "), call. = FALSE)
  stats::setNames(result, present)
}

ScidrCategoryColors <- function(categories, source = NULL, column = "Category") {
  present <- sort(unique(as.character(categories)), na.last = NA)
  if (is.data.frame(source)) source <- source[[column]]
  values <- as.character(source)
  levels <- sort(unique(c(values[nzchar(trimws(values))], present)), na.last = NA)
  colors <- stats::setNames(.SciDataColorValues(length(levels)), levels)
  colors[present]
}
