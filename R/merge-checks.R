.MissingMergeKeys <- function(data, keys) {
  missing <- rep(FALSE, nrow(data))
  for (key in keys) {
    x <- data[[key]]
    missing <- missing | is.na(x) | !nzchar(trimws(as.character(x)))
  }
  missing
}

.MergeChecks <- function(left, right, output, keys, unmatched_left, unmatched_right) {
  DuplicateRows <- function(data) {
    if (!length(keys)) return(integer())
    df_Keys <- data[, keys, drop = FALSE]
    which(!.MissingMergeKeys(data, keys) & (duplicated(df_Keys) | duplicated(df_Keys, fromLast = TRUE)))
  }
  list(RowsBefore = nrow(left), RowsAfter = nrow(output), RowsAdded = nrow(output) - nrow(left),
    VariablesAdded = ncol(output) - ncol(left), MissingKeysLeft = which(.MissingMergeKeys(left, keys)),
    MissingKeysRight = which(.MissingMergeKeys(right, keys)), DuplicateKeysLeft = DuplicateRows(left),
    DuplicateKeysRight = DuplicateRows(right), UnmatchedLeft = unmatched_left, UnmatchedRight = unmatched_right)
}
