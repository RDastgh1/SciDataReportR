.ValidateCombinedData <- function(ReturnCombinedData) {
  if (!is.logical(ReturnCombinedData) || length(ReturnCombinedData) != 1L || is.na(ReturnCombinedData)) {
    stop("ReturnCombinedData must be TRUE or FALSE.", call. = FALSE)
  }
}

.ResolveScoreNames <- function(preferred, existing) {
  if (anyNA(preferred) || any(!nzchar(preferred))) stop("Each score needs a column name.")
  # Reserve other components' names before assigning suffixes.
  reserved <- c(existing, preferred)
  resolved <- as.character(preferred)
  for (i in which(preferred %in% existing | duplicated(preferred))) {
    suffix <- 2L
    candidate <- paste0(preferred[i], "_", suffix)
    while (candidate %in% reserved) {
      suffix <- suffix + 1L
      candidate <- paste0(preferred[i], "_", suffix)
    }
    resolved[i] <- candidate
    reserved <- c(reserved, candidate)
  }
  resolved
}

.ScoreOutput <- function(data, scores, ReturnCombinedData, preferred = NULL) {
  .ValidateCombinedData(ReturnCombinedData)
  if (nrow(data) != nrow(scores)) stop("Scores must have one row per input observation.")
  if (is.null(preferred)) preferred <- colnames(scores)
  if (length(preferred) != ncol(scores)) stop("Score names must match the fitted dimensions.")
  vars_scores <- .ResolveScoreNames(preferred, names(data))
  colnames(scores) <- vars_scores
  df_Combined <- NULL
  if (ReturnCombinedData) {
    df_Combined <- data
    if (length(vars_scores)) df_Combined[vars_scores] <- as.data.frame(scores, optional = TRUE)
  }
  list(Scores = scores, ScoreNames = vars_scores, CombinedData = df_Combined,
       Diagnostics = .ScoreDiagnostics(scores))
}
