# Row subsetting can drop the label attribute on ordinary numeric vectors.
.RestoreComparisonLabels <- function(data, original) {
  for (variable in names(data)) {
    label <- attr(original[[variable]], "label", exact = TRUE)
    if (!is.null(label)) attr(data[[variable]], "label") <- label
  }
  data
}

# Read main tests only. The adjustment family was defined when the table was run.
.ComparisonPlotData <- function(comparison, variables, signed, effect, two_groups = FALSE) {
  df_Main <- comparison$Results
  if (!identical(comparison$Metadata$Function, "MakeComparisonTable") ||
      !is.data.frame(df_Main) || !all(c("Outcome", "PValue", "PValueFDR") %in% names(df_Main))) {
    stop("Supply a completed MakeComparisonTable() object with $Results.")
  }
  if ("TestRole" %in% names(df_Main)) {
    df_Main <- df_Main[!df_Main$TestRole %in% "Pairwise", , drop = FALSE]
  }
  if (!nrow(df_Main) || anyDuplicated(df_Main$Outcome)) stop("Expected one main test per outcome.")
  if (!is.null(variables)) {
    if (!is.character(variables) || !length(variables)) stop("Specify the outcome names in variables.")
    index <- match(unique(variables), df_Main$Outcome)
    if (anyNA(index)) stop("Unknown comparison outcomes: ", paste(setdiff(variables, df_Main$Outcome), collapse = ", "))
    df_Main <- df_Main[index, , drop = FALSE]
  }
  groups <- comparison$Metadata$GroupLevels
  if (is.null(groups) && is.data.frame(comparison$Diagnostics)) groups <- unique(comparison$Diagnostics$Group)
  if ((two_groups || signed) && length(groups) != 2L) {
    stop("Exactly two observed groups in known order are required. Check the saved comparison.")
  }
  if (!"effect_size" %in% names(df_Main)) {
    if (effect) stop("This comparison has no saved effects. Use logp or rerun MakeComparisonTable().")
    df_Main$effect_size <- NA_real_
  }
  if (!"signed_effect_size" %in% names(df_Main)) {
    if (signed) stop("No saved direction. Use logp or effect, or rerun MakeComparisonTable().")
    df_Main$signed_effect_size <- NA_real_
  }
  if (!"ES_Method" %in% names(df_Main)) df_Main$ES_Method <- NA_character_
  if (signed) {
    unavailable <- is.na(df_Main$signed_effect_size)
    if (all(unavailable)) stop("Signed axes require continuous outcomes with a defined direction. Use logp or effect.")
    if (any(unavailable)) warning("No direction for ", paste(df_Main$Outcome[unavailable], collapse = ", "),
      ". These rows remain in Results. Use logp or effect to display unsigned tests.", call. = FALSE)
  }
  if (effect && !any(is.finite(df_Main$effect_size))) stop("No finite effect sizes are available.")
  list(Results = df_Main, Groups = groups, Metadata = comparison$Metadata)
}

# Preserve the full analysis provenance and the original adjustment on subsets.
.FinishComparisonDisplay <- function(output, context, source) {
  df_Results <- source$Results
  metadata <- source$Metadata
  metadata$Source <- source$Metadata
  metadata$Function <- context$Function
  metadata$Call <- context$Call
  metadata$Arguments$PVar <- context$PVar
  metadata$Arguments$Pthresh <- context$Pthresh
  metadata$Arguments$outcome_vars <- df_Results$Outcome
  if (length(context$Failures)) {
    df_Failed <- ScidrNormalizeInference(dplyr::bind_rows(context$Failures), context, context$Frame)
    df_Results <- dplyr::bind_rows(df_Results, df_Failed)
    metadata$Failed <- dplyr::bind_rows(metadata$Failed, df_Failed)
    warning(paste(unique(df_Failed$Reason), collapse = " "), call. = FALSE)
  }
  p <- df_Results[[context$PVar]]
  if (is.null(p)) stop("The saved comparison does not contain ", context$PVar, ".")
  df_Results$Significant <- is.finite(p) & p < context$Pthresh
  ScidrAttachInference(output, df_Results, metadata)
}
