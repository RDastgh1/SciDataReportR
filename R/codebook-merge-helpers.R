# RevalueData reads these mappings in the order in which they are written.
.MergeCodebookCodes <- function(values, location, ordered) {
  parts <- lapply(strsplit(values, ";", fixed = TRUE), function(x) {
    x <- trimws(x)
    x[nzchar(x)]
  })
  tokens <- unlist(parts, use.names = FALSE)
  if (!length(tokens) || any(!grepl("=>|=|:", tokens))) {
    if (length(values) == 1L) return(values)
    stop(location, ": incompatible Code entries.", call. = FALSE)
  }
  keys <- trimws(sub("(=>|=|:).*", "", tokens))
  labels <- trimws(sub("^.*?(=>|=|:)", "", tokens, perl = TRUE))
  if (any(!nzchar(keys) | !nzchar(labels))) stop(location, ": incomplete Code mapping.", call. = FALSE)
  ids <- keys
  if (all(grepl("^[-+]?[0-9]+([.][0-9]+)?$", keys))) ids <- as.numeric(keys)
  first <- match(ids, ids)
  bad <- which(labels != labels[first])
  if (length(bad)) stop(location, ": conflicting labels for code ", keys[bad[1]], ".", call. = FALSE)
  if (ordered) {
    order_index <- match(ids, unique(ids))
    by_row <- split(order_index, rep(seq_along(parts), lengths(parts)))
    if (any(vapply(by_row, is.unsorted, logical(1)))) {
      stop(location, ": conflicting ordinal level order.", call. = FALSE)
    }
  }
  paste(unique(paste0(keys[!duplicated(ids)], "=", labels[!duplicated(ids)])), collapse = ";")
}

.PrepareMergeCodebooks <- function(codebooks, VariableCol, auto_type_mapping = FALSE) {
  if (!is.list(codebooks) || !length(codebooks) || is.null(names(codebooks)) ||
      anyNA(names(codebooks)) || any(!nzchar(trimws(names(codebooks)))) || anyDuplicated(names(codebooks))) {
    stop("Supply a named list of codebooks with unique, nonblank names.")
  }
  purrr::imap(codebooks, function(df_Book, source) {
    if (!is.data.frame(df_Book) || !VariableCol %in% names(df_Book) || anyDuplicated(names(df_Book))) {
      stop(source, " must have unique column names including ", VariableCol, ".")
    }
    df_Book <- tibble::as_tibble(df_Book)
    df_Book[] <- lapply(df_Book, as.character)
    ids <- df_Book[[VariableCol]]
    invalid <- which(is.na(ids) | !nzchar(trimws(ids)))
    if (length(invalid)) stop(source, ": missing ", VariableCol, " in rows ", paste(invalid, collapse = ", "))
    if (auto_type_mapping && "Type" %in% names(df_Book)) {
      type <- trimws(df_Book$Type)
      type[tolower(type) %in% c("double", "numeric", "integer")] <- "Continuous"
      df_Book$Type <- type
    }
    groups <- split(seq_along(ids), match(ids, unique(ids)))
    for (rows in groups) {
      location <- paste0(source, ", ", ids[rows[1]], ", rows ", paste(rows, collapse = ", "))
      ordered <- "Type" %in% names(df_Book) &&
        any(tolower(trimws(df_Book$Type[rows])) %in% c("ordinal", "ordered"))
      columns <- if (length(rows) > 1L) setdiff(names(df_Book), VariableCol) else intersect("Code", names(df_Book))
      for (field in columns) {
        values <- unique(df_Book[[field]][rows])
        values <- values[!is.na(values) & nzchar(trimws(values))]
        if (!length(values)) next
        value <- if (field == "Code") {
          .MergeCodebookCodes(values, location, ordered)
        } else if (field %in% c("MissingCode", "Missing")) {
          paste(unique(trimws(unlist(strsplit(values, ",", fixed = TRUE)))), collapse = ",")
        } else if (length(values) > 1L) {
          stop(location, ": conflicting ", field, " values: ", paste(values, collapse = " / "), call. = FALSE)
        } else values
        df_Book[[field]][rows[1]] <- value
      }
    }
    df_Book[!duplicated(ids), , drop = FALSE]
  })
}
