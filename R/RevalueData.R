#' Revalue Data
#'
#' Apply the codebook’s missing-value codes, recodes, variable types and labels
#' before summarizing or modeling the data. Use `recoded$RevaluedData` for the
#' analysis.
#'
#' @param data A data.frame or tibble to be revalued.
#' @param codebook A data.frame with columns:
#'   Variable, Recode, Code, Type, Label, MissingCode, TimeUnit, TimeFormat. Only Variable is required.
#'   (Backward compatible: if MissingCode is absent/NA, will fall back to Missing.)
#' @param missingVal Fallback missing-value code, initially `-999`. The function
#'   checks `codebook$MissingCode` first, then the older `Missing` field, then
#'   `missingVal`.
#' @param splitchar Separator used in VarTypes$Code between pairs (default ";").
#' @param time_types Optional named character overrides: clock or duration.
#'   Resolve before codebook Type declarations, then attached scidr_type metadata.
#' @param time_units Named input-unit overrides for numeric temporal columns:
#'   secs, mins, hours, days, weeks (usual aliases accepted). Existing typed
#'   hms/difftime objects retain their own physical values and unit attributes.
#' @param time_formats Named text-format overrides: HMS, HM or MS. Text durations
#'   require an explicit format; clock text supports HMS or HM. Fractional seconds
#'   and signed/long durations are supported. No midnight rollover is inferred.
#' @details Codebook Type values clock and duration (case-insensitive) declare
#'   temporal meaning; TimeUnit and TimeFormat supply parsing information. Numeric
#'   values require units, text requires a format, and existing typed objects retain
#'   their classes/units. Clock values must be in [00:00, 24:00); durations may be
#'   negative or exceed one day. MissingCode is handled before validation. Temporal
#'   conversions are atomic per column under on_error, with failed columns unchanged
#'   in warn mode. Categorical value-code mappings conflict with temporal conversion.
#'   Converted columns carry scidr_type = clock/duration and provenance. TimeMetadata
#'   is appended to the result with declarations, units, formats, status and errors.
#'   Optional hms is needed only when constructing clock objects. Existing other
#'   Type behaviors are unchanged. No time semantics are inferred from names.
#' Numeric conversions use the displayed values of a factor. For example,
#' a factor with levels 0 and 1 uses the codes 0 and 1. Check for values
#' missing from the mapping and specify missing codes before recoding.
#' @param on_error Stop at the first conversion error (the default). With
#'   `"warn"`, keep the original column and record the error in `errors`
#'   and `warninglist`. A conversion that creates missing values beyond the
#'   declared missing codes counts as an error.
#'
#' @return `RevaluedData` contains the recoded data. Check `warninglist`, `errors`
#' and `recodedvars` to review the conversion. `not_in_data` lists codebook entries
#' absent from the data. Use `setdiff(names(df_All), SampleVariableTypes$Variable)`
#' to check the other direction. `TimeMetadata` records clock and duration
#' conversions.
#'
#' @examples
#' data(SampleData)
#' data(SampleVariableTypes)
#'
#' # Before: no labels, and sex is stored as 0/1
#' sjlabelled::get_label(SampleData$age)   # NULL
#' class(SampleData$sex)                    # "integer"
#'
#' # Revalue using the codebook
#' revalued <- RevalueData(SampleData, SampleVariableTypes)
#' df_All <- revalued$RevaluedData
#'
#' # After: labels attached, sex is a labelled factor
#' sjlabelled::get_label(df_All$age)     # "Age"
#' levels(df_All$sex)                     # "Female" "Male"
#'
#' # Recoded variables, and codebook entries not found in the data
#' revalued$recodedvars
#' revalued$not_in_data
#'
#' \donttest{
#' # A side-by-side view of what changed
#' vars_Show <- c("Diagnosis", "age", "sex", "Genotype", "AXL")
#'
#' df_Before <- utils::head(SampleData[, vars_Show], 6)
#' df_After <- utils::head(df_All[, vars_Show], 6)
#'
#' ShowTable <- function(x, caption) {
#'   kableExtra::kable_styling(
#'     knitr::kable(x, format = "html", caption = caption, row.names = FALSE),
#'     bootstrap_options = c("striped", "hover", "condensed"),
#'     full_width = FALSE
#'   )
#' }
#'
#' ShowTable(df_Before, "Before: raw codes as imported")
#' ShowTable(df_After, "After: recoded and labelled")
#'
#' # The labels the codebook attached
#' df_Labels <- data.frame(
#'   Variable = vars_Show,
#'   Label = vapply(
#'     vars_Show,
#'     function(v) {
#'       lab <- sjlabelled::get_label(df_All[[v]])
#'       if (is.null(lab) || is.na(lab)) v else lab
#'     },
#'     character(1)
#'   ),
#'   Class = vapply(vars_Show, function(v) class(df_All[[v]])[1], character(1)),
#'   Levels = vapply(
#'     vars_Show,
#'     function(v) {
#'       lv <- levels(df_All[[v]])
#'       if (is.null(lv)) "" else paste(lv, collapse = ", ")
#'     },
#'     character(1)
#'   ),
#'   row.names = NULL
#' )
#'
#' FreezeTableHeader(df_Labels, full_width = TRUE)
#'
#' # Anything the codebook could not act on
#' revalued$warninglist
#' }
#'
#' @section Checking the recodes:
#' In [SampleData], `sex` is coded 0/1. After recoding, check the factor
#' levels and counts, including missing values. Review `warninglist` for
#' variables with missing or invalid instructions.
#'
#' @param DatatoRevalue \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param VarTypes \strong{Deprecated} (since 19.15.0). Use \code{codebook} instead.
#' @export
#' @seealso [ConvertOrdinalToNumeric()],
#'   [CreateBinaryMapping()],
#'   [PrepSPSS()],
#'   [ReadSciData()]
RevalueData <- function(data,
    codebook,
    missingVal = -999,
    splitchar = ";",
    on_error = c("stop", "warn"),
    DatatoRevalue = lifecycle::deprecated(),
    VarTypes = lifecycle::deprecated(),
    time_types = NULL, time_units = NULL, time_formats = NULL) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DatatoRevalue)) {
    lifecycle::deprecate_warn("19.15.0", "RevalueData(DatatoRevalue)", "RevalueData(data)")
    data <- DatatoRevalue
  }
  if (!missing(data)) DatatoRevalue <- data
  if (lifecycle::is_present(VarTypes)) {
    lifecycle::deprecate_warn("19.15.0", "RevalueData(VarTypes)", "RevalueData(codebook)")
    codebook <- VarTypes
  }
  if (!missing(codebook)) VarTypes <- codebook
  on_error <- match.arg(on_error)

  if (!requireNamespace("sjlabelled", quietly = TRUE))
    stop("Package 'sjlabelled' is required.")

  ## --- Normalize VarTypes --------------------------------------------------
  if (is.null(VarTypes) || !NROW(VarTypes)) stop("VarTypes is empty.")

  norm_cols <- intersect(
    c("Variable","Recode","Code","Type","Label","MissingCode","Missing"),
    names(VarTypes)
  )
  for (cc in norm_cols) {
    VarTypes[[cc]] <- as.character(VarTypes[[cc]])
    VarTypes[[cc]] <- gsub("\u2018|\u2019", "'", VarTypes[[cc]], perl = TRUE)
    VarTypes[[cc]] <- gsub("\u201C|\u201D", "\"", VarTypes[[cc]], perl = TRUE)
    VarTypes[[cc]] <- trimws(VarTypes[[cc]])
  }

  if (!"Variable" %in% names(VarTypes))
    stop("VarTypes must have a 'Variable' column.")
  VarTypes$Variable <- trimws(as.character(VarTypes$Variable))
  VarTypes <- VarTypes[!is.na(VarTypes$Variable) & nzchar(VarTypes$Variable), , drop = FALSE]

  # Only Variable is required; absent optional columns are treated as blank.
  for (cc in c("Recode", "Code", "Type", "Label", "TimeUnit", "TimeFormat")) {
    if (!cc %in% names(VarTypes)) VarTypes[[cc]] <- NA_character_
  }

  # Back-compat: fill MissingCode from Missing when absent/blank
  if (!"MissingCode" %in% names(VarTypes)) VarTypes$MissingCode <- NA_character_
  if ("Missing" %in% names(VarTypes)) {
    use_missing <- is.na(VarTypes$MissingCode) | VarTypes$MissingCode == ""
    VarTypes$MissingCode[use_missing] <- VarTypes$Missing[use_missing]
  }

  # Collapse duplicate Variable rows
  if (any(duplicated(VarTypes$Variable))) {
    split_list <- split(VarTypes, VarTypes$Variable)
    for (variable in names(split_list)) {
      declared <- unique(tolower(trimws(split_list[[variable]]$Type)))
      declared <- declared[!is.na(declared) & nzchar(declared)]
      if (any(declared %in% c("clock", "duration")) && length(declared) > 1L) stop("Conflicting temporal Type declarations: ", variable)
    }
    VarTypes <- do.call(rbind, lapply(split_list, function(df) {
      data.frame(
        Variable    = df$Variable[1],
        Recode      = { v <- df$Recode; v <- v[nzchar(v)]; if (length(v)) v[1] else NA_character_ },
        Code        = { v <- df$Code; v <- v[nzchar(v)]; if (length(v)) paste(unique(v), collapse = splitchar) else NA_character_ },
        TimeUnit    = { v <- df$TimeUnit; v <- v[!is.na(v) & nzchar(v)]; if (length(unique(v)) > 1L) stop("Conflicting TimeUnit declarations."); if (length(v)) v[1] else NA_character_ },
        TimeFormat  = { v <- df$TimeFormat; v <- v[!is.na(v) & nzchar(v)]; if (length(unique(v)) > 1L) stop("Conflicting TimeFormat declarations."); if (length(v)) v[1] else NA_character_ },
        Type        = { v <- df$Type; v <- v[nzchar(v)]; if (length(v)) v[1] else NA_character_ },
        Label       = { v <- df$Label; v <- v[nzchar(v)]; if (length(v)) v[1] else NA_character_ },
        MissingCode = { v <- df$MissingCode; v <- v[nzchar(v)]; if (length(v)) paste(unique(v), collapse = ",") else NA_character_ },
        stringsAsFactors = FALSE
      )
    }))
    rownames(VarTypes) <- NULL
  }

  time_declarations <- ScidrTimeDeclarations(DatatoRevalue, VarTypes, time_types, time_units, time_formats)
  extra <- setdiff(time_declarations$Variable, VarTypes$Variable)
  if (length(extra)) {
    df_Extra <- VarTypes[rep(NA_integer_, length(extra)), , drop = FALSE]
    df_Extra$Variable <- extra
    VarTypes <- rbind(VarTypes, df_Extra)
  }
  time_metadata <- time_declarations
  time_metadata$OutputUnit <- rep(NA_character_, nrow(time_metadata))
  time_metadata$Status <- rep("Not processed", nrow(time_metadata))
  time_metadata$Reason <- rep(NA_character_, nrow(time_metadata))

  ## --- Variables present in data ------------------------------------------
  RevaluedData        <- DatatoRevalue
  VariablesinData     <- colnames(DatatoRevalue)
  VariablesinVarTypes <- unique(VarTypes$Variable)
  not_in_data         <- setdiff(VariablesinVarTypes, VariablesinData)
  vt_in               <- VarTypes[VarTypes$Variable %in% VariablesinData, , drop = FALSE]
  vars                <- vt_in$Variable

  warninglist <- character(0)
  recodedvars <- character(0)
  errorlist <- data.frame(
    Variable = character(0),
    Error = character(0),
    stringsAsFactors = FALSE
  )

  # treat these as numeric/double storage
  num_types <- c("double","numeric","numerical","integer","continuous")

  ## --- Main loop -----------------------------------------------------------
  for (i in seq_along(vars)) {
    var <- vars[i]
    idx <- which(vt_in$Variable == var)[1]
    tryCatch({
      x <- RevaluedData[[var]]

    ## MissingCode -> NA
    mchr <- vt_in$MissingCode[idx]
    if (is.na(mchr) || mchr == "") mchr <- as.character(missingVal)
    # Trim each token rather than deleting all whitespace, so text codes with
    # inner spaces ("Don't know") still match
    mtok <- trimws(unlist(strsplit(mchr, "[,;|]", perl = TRUE)))
    mtok <- mtok[nzchar(mtok)]

    if (is.numeric(x)) {
      suppressWarnings(mnum <- as.numeric(mtok))
      mnum <- mnum[!is.na(mnum)]
      if (length(mnum)) x[!is.na(x) & x %in% mnum] <- NA
    } else {
      x_chr <- trimws(as.character(x))
      if (length(mtok)) x[ x_chr %in% trimws(mtok) ] <- NA
    }
    temporal_index <- match(var, time_declarations$Variable)
    if (!is.na(temporal_index)) {
      # Work from the original column; commit only after the complete conversion succeeds.
      codestr <- vt_in$Code[idx]
      recode <- tolower(trimws(vt_in$Recode[idx]))
      if (!is.na(recode) && recode %in% c("yes", "y", "1", "true", "t") && !is.na(codestr) && nzchar(codestr))
        stop("Categorical value-code mappings conflict with a temporal declaration.")
      converted <- ScidrTimeRevalue(DatatoRevalue[[var]], time_declarations[temporal_index, ], mtok)
      label <- vt_in$Label[idx]
      if (!is.na(label) && nzchar(label)) converted <- sjlabelled::set_label(converted, label)
      RevaluedData[[var]] <- converted
      time_metadata$OutputUnit[temporal_index] <- attr(converted, "units")
      time_metadata$Status[temporal_index] <- "Converted"
      next
    }
    RevaluedData[[var]] <- x

    ## Recoding & labeling
    rc_flag <- tolower(trimws(vt_in$Recode[idx]))
    valid_recode_flags <- c("yes", "y", "1", "true", "t", "no", "n", "0", "false", "f")
    if (!is.na(rc_flag) && nzchar(rc_flag) && !rc_flag %in% valid_recode_flags) {
      warninglist <- c(
        warninglist,
        paste0(var, ": Unrecognized Recode value '", vt_in$Recode[idx], "'. Expected Yes or No; recoding was skipped.")
      )
    }
    do_reco <- isTRUE(rc_flag %in% c("yes","y","1","true","t"))
    mapped <- FALSE
    vartype <- tolower(trimws(vt_in$Type[idx]))

    if (do_reco) {
      codestr <- vt_in$Code[idx]
      if (is.na(codestr) || !nzchar(codestr)) {
        warninglist <- c(warninglist, paste0(var, ": Recode requested but Code is empty."))
      } else {
        parts <- strsplit(codestr, splitchar, fixed = TRUE)[[1]]
        parts <- parts[nzchar(trimws(parts))]

        from <- character(0); to <- character(0)
        for (p in parts) {
          p <- trimws(p)
          sep <- if (grepl("=>", p, fixed = TRUE)) "=>"
          else if (grepl("=", p,  fixed = TRUE)) "="
          else if (grepl(":", p,  fixed = TRUE)) ":"
          else NA_character_
          if (is.na(sep)) next
          ab <- strsplit(p, sep, fixed = TRUE)[[1]]
          ab <- trimws(ab)
          if (length(ab) >= 2 && nzchar(ab[1]) && nzchar(ab[2])) {
            from <- c(from, ab[1])
            to   <- c(to,   ab[2])
          }
        }

        if (!length(from)) {
          warninglist <- c(warninglist, paste0(var, ": Code parsing produced no valid key/value pairs."))
        } else {
          numeric_code <- all(grepl("^[-+]?[0-9]+(\\.[0-9]+)?$", from))
          if (numeric_code) {
            RevaluedData[[var]] <- NumericCodebookValues(x)
            labs_vec <- as.numeric(from)
          } else {
            labs_vec <- from
          }
          # A code repeated in two codebook rows must have the same meaning.
          if (any(to != to[match(labs_vec, labs_vec)])) {
            stop("The same code has more than one label.")
          }
          names(labs_vec) <- to
          labs_vec <- labs_vec[!duplicated(labs_vec)]

          tmp <- sjlabelled::set_labels(
            RevaluedData[[var]],
            labels = labs_vec,
            force.labels = TRUE,
            force.values = TRUE
          )

          if (vartype %in% c("categorical","factor","ordinal","ordered factor","ordered")) {
            RevaluedData[[var]] <- sjlabelled::as_label(tmp)
            # Levels follow the order written in Code, not the sorted raw values
            code_levels <- unique(names(labs_vec))
            RevaluedData[[var]] <- factor(as.character(RevaluedData[[var]]),
              levels = c(code_levels, setdiff(levels(RevaluedData[[var]]), code_levels)))
            if (vartype %in% c("ordinal","ordered factor","ordered"))
              RevaluedData[[var]] <- as.ordered(RevaluedData[[var]])
          } else if (vartype %in% num_types) {
            RevaluedData[[var]] <- tmp  # numeric with labels kept
          } else {
            RevaluedData[[var]] <- tmp
          }

          lost <- sum(!is.na(x) & is.na(RevaluedData[[var]]))
          if (lost) stop(lost, " observation(s) became missing. Check Code and MissingCode.")
          mapped <- TRUE
        }
      }
    } else {
      # No recode map; still coerce by Type if requested
      if (nzchar(vartype)) {
        if (vartype %in% c("categorical","factor")) {
          RevaluedData[[var]] <- sjlabelled::to_factor(RevaluedData[[var]])
        } else if (vartype %in% num_types) {
          RevaluedData[[var]] <- NumericCodebookValues(x)
        } else if (vartype %in% c("ordinal","ordered factor","ordered")) {
          RevaluedData[[var]] <- as.ordered(RevaluedData[[var]])
        }
      }
    }

    # Variable label
    vlab <- vt_in$Label[idx]
    if (length(vlab) > 0 && !is.na(vlab) && nzchar(vlab)) {
      RevaluedData[[var]] <- sjlabelled::set_label(RevaluedData[[var]], label = vlab)
    }

    # Preserve the measurement-level decision from the codebook. Ordered
    # factors remain the categorical representation; the score metadata lets
    # downstream functions create a continuous representation without trying
    # to recover the original codes from display labels.
    if (vartype %in% c("ordinal", "ordered factor", "ordered")) {
      x_ordinal <- RevaluedData[[var]]
      if (!is.ordered(x_ordinal)) x_ordinal <- as.ordered(x_ordinal)
      attr(x_ordinal, "scidr_type") <- "ordinal"

      ordinal_levels <- levels(x_ordinal)
      attr(x_ordinal, "scidr_ordinal_scores") <- stats::setNames(seq_along(ordinal_levels), ordinal_levels)
      attr(x_ordinal, "scidr_ordinal_score_source") <- "rank"
      RevaluedData[[var]] <- x_ordinal
    }
    if (mapped) recodedvars <- c(recodedvars, var)
    }, error = function(e) {
      RevaluedData[[var]] <<- DatatoRevalue[[var]]
      temporal_index <- match(var, time_declarations$Variable)
      if (!is.na(temporal_index)) {
        time_metadata$Status[temporal_index] <<- "Failed"
        time_metadata$Reason[temporal_index] <<- conditionMessage(e)
      }
      error_message <- paste0("Error revaluing variable '", var, "': ", conditionMessage(e))
      errorlist <<- rbind(
        errorlist,
        data.frame(Variable = var, Error = conditionMessage(e), stringsAsFactors = FALSE)
      )
      if (on_error == "stop") stop(error_message, call. = FALSE)
      warninglist <<- c(warninglist, error_message)
    })
  }

  if (length(not_in_data) > 0) {
    warninglist <- c(
      warninglist,
      paste0("Variables listed in VarTypes but not found in data (ignored): ",
             paste(not_in_data, collapse = ", "))
    )
  }

  list(
    RevaluedData = RevaluedData,
    warninglist  = unique(warninglist),
    recodedvars  = unique(recodedvars),
    not_in_data  = not_in_data,
    errors       = errorlist,
    TimeMetadata = time_metadata
  )
}

NumericCodebookValues <- function(x) {
  # as.numeric(factor(c("0", "1"))) would give the level positions 1 and 2.
  if (is.factor(x)) x <- as.character(x)
  values <- suppressWarnings(as.numeric(x))
  lost <- sum(!is.na(x) & is.na(values))
  if (lost) stop(lost, " observation(s) could not be converted to numbers. Check Type, Code and MissingCode.")
  values
}
