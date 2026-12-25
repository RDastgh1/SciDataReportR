#' Add a new variable to a codebook
#'
#' Adds one or more variable entries to a codebook while preserving its existing schema.
#' In addition to the standard codebook fields, named values supplied through
#' `...` populate user-defined columns. A new named `...` column is added to
#' the codebook (with `NA` for existing rows) and produces a warning.
#'
#' The function uses the supplied codebook as the source of truth for coded
#' metadata. For every supplied field except `Variable`, `Label`, and `Notes`, it warns when
#' a non-missing value has not previously appeared in that column or has a
#' different storage type. Set `WarnNewValues = FALSE` to suppress only the
#' unseen-value warnings. Warnings are advisory, and R may promote column types.
#' Metadata arguments and named `...` values must have length one or the length
#' of `VariableName`; length-one values are recycled.
#'
#' @param codebook A data frame representing the codebook. It must contain a
#'   `Variable` column.
#' @param VariableName One or more unique, non-missing, non-empty character names
#'   that do not already appear in `codebook$Variable`.
#' @param VariableLabel Labels; each `NA` defaults to its corresponding name.
#' @param VariableType Values for the `Type` column.
#' @param VariableCategory Values for the `Category` column.
#' @param VariableRecode Values for the `Recode` column.
#' @param VariableCode Values for the `Code` column.
#' @param VariableExclude Values for the `Exclude` column.
#' @param VariableNotes Values for the `Notes` column.
#' @param WarnNewValues Whether to warn about values not previously seen in an
#'   existing column. Type and class mismatch warnings remain enabled.
#' @param ... Named atomic values for user-defined codebook columns.
#'   Names matching existing columns populate them. New names create a column
#'   and warn. Standard fields (`Variable`, `Label`, `Type`, `Category`,
#'   `Recode`, `Code`, `Exclude`, and `Notes`) must be supplied through their
#'   corresponding formal arguments.
#'
#' @return A data frame representing the updated codebook with the new variable
#'   added.
#'
#' @examples
#' \donttest{
#' # An existing codebook, including the user-defined `Domain` column
#' codebook <- data.frame(
#'   Variable = c("sex", "visit", "bmi"),
#'   Label = c("Sex assigned at birth", "Study visit", "Body mass index (kg/m^2)"),
#'   Type = c("Categorical", "Categorical", "Double"),
#'   Category = c("Demographics", "Design", "Anthropometry"),
#'   Recode = c(1, 0, 0),
#'   Code = c("0 = Female; 1 = Male", "1 = Baseline; 2 = Follow-up", NA),
#'   Exclude = c(FALSE, FALSE, FALSE),
#'   Notes = NA_character_,
#'   Domain = c("Clinical", "Study", "Clinical")
#' )
#'
#' # Each call returns the updated codebook, so entries chain
#' codebook <- Codebook_AddVariable(
#'   codebook, "age", "Age at enrollment", "Double", "Demographics",
#'   Domain = "Clinical"
#' )
#'
#' spec <- tibble::tribble(
#'   ~Variable, ~Label, ~Type, ~Units,
#'   "sleep_hours", "Sleep duration", "Double", "hours",
#'   "sleep_latency", "Sleep latency", "Double", "minutes",
#'   "sleep_score", "Sleep score", "Double", "points"
#' )
#' codebook <- Codebook_AddVariable(
#'   codebook, spec$Variable, spec$Label, spec$Type, "Sleep",
#'   WarnNewValues = FALSE, Units = spec$Units
#' )
#'
#' # `Source` is a new column: created with a warning, back-filled with NA
#' codebook <- Codebook_AddVariable(
#'   codebook, "site", "Enrolling site", "Categorical", "Design",
#'   Source = "REDCap"
#' )
#'
#' # Kept, but warned about: they conflict with the established schema
#' codebook <- Codebook_AddVariable(
#'   codebook, "participant_id", "Participant identifier",
#'   VariableRecode = 4, VariableExclude = 3
#' )
#'
#' # Temporal meaning belongs in Type. Additional parsing fields use ...;
#' # the existing schema warnings still apply when these columns/values are new.
#' # codebook <- Codebook_AddVariable(codebook, "task_duration", "Task duration",
#' #   VariableType = "duration", TimeUnit = "secs")
#' # codebook <- Codebook_AddVariable(codebook, "assessment_clock", "Assessment clock",
#' #   VariableType = "clock", TimeFormat = "HMS")
#'
#' # The result as a formatted table
#' FreezeTableHeader(codebook, height = "320px", full_width = TRUE)
#' }
#'
#' @param CB \strong{Deprecated} (since 19.15.0). Use \code{codebook} instead.
#' @export
#' @seealso [Codebook_Update()],
#'   [Codebook_CreateTemplate()]
Codebook_AddVariable <- function(codebook,
    VariableName,
    VariableLabel = NA,
    VariableType = NA,
    VariableCategory = NA,
    VariableRecode = NA,
    VariableCode = NA,
    VariableExclude = NA,
    VariableNotes = NA,
    CB = lifecycle::deprecated(),
    WarnNewValues = TRUE,
    ...) {
  VariableTypeSupplied <- !missing(VariableType)
  VariableCategorySupplied <- !missing(VariableCategory)
  VariableRecodeSupplied <- !missing(VariableRecode)
  VariableCodeSupplied <- !missing(VariableCode)
  VariableExcludeSupplied <- !missing(VariableExclude)
  VariableNotesSupplied <- !missing(VariableNotes)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(CB)) {
    lifecycle::deprecate_warn("19.15.0", "Codebook_AddVariable(CB)", "Codebook_AddVariable(codebook)")
    codebook <- CB
  }

  if (missing(codebook)) {
    stop("`codebook` must be supplied.", call. = FALSE)
  }
  if (!is.data.frame(codebook)) {
    stop("`codebook` must be a data frame.", call. = FALSE)
  }
  if (!"Variable" %in% names(codebook)) {
    stop("`codebook` must contain a `Variable` column.", call. = FALSE)
  }

  if (!is.character(VariableName) || length(VariableName) == 0 ||
      anyNA(VariableName) || any(!nzchar(trimws(VariableName)))) {
    stop("`VariableName` must contain non-missing, non-empty character strings.", call. = FALSE)
  }
  duplicate_names <- unique(VariableName[duplicated(VariableName)])
  if (length(duplicate_names)) {
    stop(sprintf("`VariableName` contains duplicated names: %s", paste(duplicate_names, collapse = ", ")), call. = FALSE)
  }
  existing_names <- unique(VariableName[VariableName %in% as.character(codebook$Variable)])
  if (length(existing_names)) {
    stop(sprintf("`VariableName` already exists in `codebook$Variable`: %s", paste(existing_names, collapse = ", ")), call. = FALSE)
  }
  if (!is.logical(WarnNewValues) || length(WarnNewValues) != 1 || is.na(WarnNewValues)) {
    stop("`WarnNewValues` must be TRUE or FALSE.", call. = FALSE)
  }
  n_variables <- length(VariableName)
  ValidateCodebookValue <- function(value, argument) {
    if (is.null(value) || !is.atomic(value) || !length(value) %in% c(1L, n_variables)) {
      stop(sprintf("`%s` must be a single atomic value or an atomic vector of length %d.", argument, n_variables), call. = FALSE)
    }
  }

  legacy_values <- list(
    Variable = VariableName,
    Label = VariableLabel,
    Type = VariableType,
    Category = VariableCategory,
    Recode = VariableRecode,
    Code = VariableCode,
    Exclude = VariableExclude,
    Notes = VariableNotes
  )
  legacy_supplied <- c(
    Variable = TRUE,
    Label = TRUE,
    Type = VariableTypeSupplied,
    Category = VariableCategorySupplied,
    Recode = VariableRecodeSupplied,
    Code = VariableCodeSupplied,
    Exclude = VariableExcludeSupplied,
    Notes = VariableNotesSupplied
  )

  for (field in setdiff(names(legacy_values), "Variable")) {
    ValidateCodebookValue(legacy_values[[field]], paste0("Variable", field))
  }
  legacy_values <- lapply(legacy_values, rep, length.out = n_variables)
  missing_labels <- is.na(legacy_values$Label)
  legacy_values$Label[missing_labels] <- VariableName[missing_labels]

  custom_values <- list(...)
  custom_names <- names(custom_values)
  if (length(custom_values) > 0) {
    if (is.null(custom_names) || any(is.na(custom_names) | !nzchar(custom_names))) {
      stop("All `...` values must be named.", call. = FALSE)
    }
    if (anyDuplicated(custom_names)) {
      stop("`...` column names must be unique.", call. = FALSE)
    }
    standard_names <- names(legacy_values)
    duplicated_standard <- intersect(custom_names, standard_names)
    if (length(duplicated_standard) > 0) {
      stop(
        sprintf(
          "Supply standard field(s) through their formal argument(s), not `...`: %s",
          paste(duplicated_standard, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    for (field in custom_names) {
      ValidateCodebookValue(custom_values[[field]], field)
    }
    custom_values <- lapply(custom_values, rep, length.out = n_variables)
  }

  original_columns <- names(codebook)
  legacy_new_columns <- names(legacy_values)[legacy_supplied & !names(legacy_values) %in% original_columns]
  custom_new_columns <- setdiff(custom_names, original_columns)

  for (field in custom_new_columns) {
    warning(
      sprintf("`%s` is not an existing codebook column; adding it with NA for existing rows.", field),
      call. = FALSE
    )
  }

  # Add requested legacy fields and user-defined fields after all old columns.
  for (field in c(legacy_new_columns, custom_new_columns)) {
    codebook[[field]] <- NA
  }

  WarnIfSchemaMismatch <- function(field, value) {
    if (field %in% c("Variable", "Label", "Notes") || all(is.na(value)) || !field %in% original_columns) {
      return(invisible(NULL))
    }

    existing <- codebook[[field]][seq_len(nrow(codebook))]
    non_missing <- !is.na(existing)
    if (!any(non_missing)) {
      return(invisible(NULL))
    }
    existing <- existing[non_missing]

    non_missing_values <- value[!is.na(value)]
    value_seen <- vapply(seq_along(non_missing_values), function(j) {
      any(vapply(seq_along(existing), function(i) {
        identical(non_missing_values[j], existing[i])
      }, logical(1)))
    }, logical(1))
    type_matches <- identical(typeof(value), typeof(existing)) &&
      identical(class(value), class(existing))

    diagnostics <- character(0)
    if (WarnNewValues && any(!value_seen)) {
      new_values <- unique(as.character(non_missing_values[!value_seen]))
      description <- "has not previously appeared in this column"
      if (n_variables > 1) description <- paste0(description, ": ", paste(new_values, collapse = ", "))
      diagnostics <- c(diagnostics, description)
    }
    if (!type_matches) {
      diagnostics <- c(diagnostics, "has a different storage type or class from existing values")
    }
    if (length(diagnostics) > 0) {
      warning(
        sprintf("`%s` %s.", field, paste(diagnostics, collapse = " and ")),
        call. = FALSE
      )
    }
    invisible(NULL)
  }

  supplied_values <- legacy_values[legacy_supplied]
  supplied_values <- c(supplied_values, custom_values)
  for (field in names(supplied_values)) {
    WarnIfSchemaMismatch(field, supplied_values[[field]])
  }

  all_columns <- names(codebook)
  row_values <- stats::setNames(rep(list(rep(NA, n_variables)), length(all_columns)), all_columns)
  row_values[names(supplied_values)] <- supplied_values
  NewRow <- as.data.frame(row_values, stringsAsFactors = FALSE)

  plyr::rbind.fill(codebook, NewRow)
}
