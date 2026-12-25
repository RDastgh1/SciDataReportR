#' Harmonize merge key columns before a safe merge
#'
#' Internal helper used by Merge_SafeMerge().
#'
#' @return A list with elements `left` and `right` (the input data frames with
#'   harmonized key columns) and `report` (a data frame describing the
#'   harmonization applied to each key).
#' @noRd
HarmonizeMergeKeys <- function(
  df_before,
  df_add,
  by,
  key_parser = NULL,
  stop_on_failed_numeric = TRUE,
  n_examples = 5
) {
  if (!is.data.frame(df_before)) {
    stop("df_before must be a data.frame.", call. = FALSE)
  }

  if (!is.data.frame(df_add)) {
    stop("df_add must be a data.frame.", call. = FALSE)
  }

  if (missing(by) || !is.character(by) || length(by) == 0) {
    stop("by must be a character vector of one or more merge keys.", call. = FALSE)
  }

  missing_before <- setdiff(by, names(df_before))
  missing_add <- setdiff(by, names(df_add))

  if (length(missing_before) > 0) {
    stop(
      "The following merge key(s) are missing from df_before: ",
      paste(missing_before, collapse = ", "),
      call. = FALSE
    )
  }

  if (length(missing_add) > 0) {
    stop(
      "The following merge key(s) are missing from df_add: ",
      paste(missing_add, collapse = ", "),
      call. = FALSE
    )
  }

  if (length(key_parser) && (!is.list(key_parser) || is.null(names(key_parser)) ||
      anyDuplicated(names(key_parser)) || !all(names(key_parser) %in% by))) {
    stop("Supply key_parser as a named list with one function per requested key.")
  }
  can_be_numeric <- function(x) {
    x_chr <- trimws(as.character(x))
    x_chr <- x_chr[!is.na(x_chr) & x_chr != ""]

    if (length(x_chr) == 0) {
      return(TRUE)
    }

    converted <- suppressWarnings(as.numeric(x_chr))
    all(!is.na(converted))
  }

  failed_numeric_values <- function(x, n = 5) {
    x_chr <- trimws(as.character(x))
    x_chr <- unique(x_chr[!is.na(x_chr) & x_chr != ""])
    converted <- suppressWarnings(as.numeric(x_chr))
    bad <- x_chr[is.na(converted)]

    head(bad, n)
  }

  apply_parser <- function(x, key) {
    if (!is.null(key_parser) && key %in% names(key_parser)) {
      parser_fun <- key_parser[[key]]

      if (!is.function(parser_fun)) {
        stop(
          "key_parser[['",
          key,
          "']] must be a function.",
          call. = FALSE
        )
      }

      parsed <- parser_fun(x)
      if (!is.atomic(parsed) || !is.null(dim(parsed)) || length(parsed) != length(x)) {
        stop("key_parser must return one value per row for ", key, call. = FALSE)
      }
      missing <- is.na(x) | !nzchar(trimws(as.character(x)))
      parsed[missing] <- NA
      if (any(!missing & (is.na(parsed) | !nzchar(trimws(as.character(parsed)))))) {
        stop("key_parser lost values for ", key, call. = FALSE)
      }
      pairs <- unique(data.frame(original = as.character(x[!missing]), parsed = parsed[!missing]))
      if (anyDuplicated(pairs$parsed)) stop("Key collision after parsing ", key, ". Distinct IDs would be combined.", call. = FALSE)
      return(parsed)
    }

    x
  }

  harmonized_left <- df_before
  harmonized_right <- df_add

  report <- tibble::tibble(
    Key = character(),
    LeftTypeBefore = character(),
    RightTypeBefore = character(),
    LeftTypeAfter = character(),
    RightTypeAfter = character(),
    ParserUsed = logical(),
    HarmonizedTo = character(),
    Action = character(),
    Status = character(),
    FailedLeftExamples = character(),
    FailedRightExamples = character()
  )

  for (key in by) {
    left_original <- harmonized_left[[key]]
    right_original <- harmonized_right[[key]]

    left_type_before <- paste(class(left_original), collapse = "/")
    right_type_before <- paste(class(right_original), collapse = "/")

    parser_used <- !is.null(key_parser) && key %in% names(key_parser)

    left_parsed <- apply_parser(left_original, key)
    right_parsed <- apply_parser(right_original, key)

    left_numeric <- can_be_numeric(left_parsed)
    right_numeric <- can_be_numeric(right_parsed)

    left_failed <- failed_numeric_values(left_parsed, n_examples)
    right_failed <- failed_numeric_values(right_parsed, n_examples)

    IsNumericKey <- function(x) is.numeric(x) && !is.object(x)
    if (IsNumericKey(left_parsed) && IsNumericKey(right_parsed)) {
      left_harmonized <- left_parsed
      right_harmonized <- right_parsed
      harmonized_to <- "numeric"
      action <- if (parser_used) "Applied the requested numeric parser." else "Kept numeric keys."
      status <- "PASS"
    } else {
      if (!(left_numeric && right_numeric) && isTRUE(stop_on_failed_numeric) &&
          (grepl("numeric|integer|double", left_type_before) ||
             grepl("numeric|integer|double", right_type_before))) {
        stop(
          "Merge key harmonization failed for key `",
          key,
          "`.\n\n",
          "One side is numeric-like, but the other side contains values that cannot be safely converted to numeric.\n\n",
          "Left type: ",
          left_type_before,
          "\n",
          "Right type: ",
          right_type_before,
          "\n\n",
          "Examples from df_before that cannot be numeric: ",
          ifelse(length(left_failed) == 0, "None", paste(left_failed, collapse = ", ")),
          "\n",
          "Examples from df_add that cannot be numeric: ",
          ifelse(length(right_failed) == 0, "None", paste(right_failed, collapse = ", ")),
          "\n\n",
          "Clean the key column before merging, or pass a key_parser to Merge_SafeMerge().\n",
          "Example:\n",
          "Merge_SafeMerge(..., key_parser = list(",
          key,
          " = function(x) stringr::str_remove(as.character(x), '^BRAIN_')))",
          call. = FALSE
        )
      }

      AsKey <- function(x) {
        key_text <- as.character(x)
        if (IsNumericKey(x) && any(x != suppressWarnings(as.numeric(key_text)), na.rm = TRUE)) {
          stop("Numeric precision would be lost for ", key, ". Import both keys as text.", call. = FALSE)
        }
        key_text
      }
      left_harmonized <- AsKey(left_parsed)
      right_harmonized <- AsKey(right_parsed)
      harmonized_to <- "character"
      action <- if (parser_used) "Applied the requested parser and retained text." else "Matched literal key text."
      status <- "PASS"
    }

    harmonized_left[[key]] <- left_harmonized
    harmonized_right[[key]] <- right_harmonized

    report <- dplyr::bind_rows(
      report,
      tibble::tibble(
        Key = key,
        LeftTypeBefore = left_type_before,
        RightTypeBefore = right_type_before,
        LeftTypeAfter = paste(class(left_harmonized), collapse = "/"),
        RightTypeAfter = paste(class(right_harmonized), collapse = "/"),
        ParserUsed = parser_used,
        HarmonizedTo = harmonized_to,
        Action = action,
        Status = status,
        FailedLeftExamples = ifelse(length(left_failed) == 0, "", paste(left_failed, collapse = ", ")),
        FailedRightExamples = ifelse(length(right_failed) == 0, "", paste(right_failed, collapse = ", "))
      )
    )
  }

  list(
    left = harmonized_left,
    right = harmonized_right,
    report = report
  )
}
