#' Apply a normative T-score model to new data
#'
#' Calculate predicted scores, z-scores and T-scores using the model and
#' transformations saved by [NormativeTScore_CreateModel()].
#'
#' @details
#' The z-score is the observed minus predicted score on the model scale,
#' divided by the residual SD in the reference sample. The T-score is
#' `50 + 10 * z`. A T-score of 40 is one residual SD below the predicted score.
#'
#' In the Trail Making A example, the model adjusts for age, education, sex
#' and visit number. With `reverse_score = TRUE`, longer completion times
#' correspond to lower T-scores.
#'
#' @param data A data frame containing the test variable, count variable, and
#'   all predictors required by the normative model.
#' @param normative_obj A list returned by `NormativeTScore_CreateModel()`.
#' @param score_prefix A character string prefix used when naming output
#'   columns. Defaults to `"Norm"`.
#'
#' @return A tibble containing the original data plus scored columns, each
#'   named using the `score_prefix` string as a prefix:
#' \describe{
#'   \item{`{score_prefix}Raw`}{The raw input score.}
#'   \item{`{score_prefix}Scaled`}{The transformed analysis-scale score.}
#'   \item{`{score_prefix}Predicted`}{The predicted score from the normative model.}
#'   \item{`{score_prefix}Z`}{The z-score.}
#'   \item{`{score_prefix}T`}{The T-score.}
#' }
#'
#' Existing columns are preserved. Use `attr(result, "ScoreNames")` for the
#' generated names and `attr(result, "Diagnostics")` to identify extrapolation,
#' missing predictors or categories absent from the reference sample.
#' `attr(result, "Diagnostics")` also distinguishes missing measurements
#' from invalid transformations. `Scored` indicates whether the T-score is finite.
#' Predictions outside a numeric reference range are retained. Unseen categories
#' receive missing predictions and scores.
#'
#' @examples
#' # A reference group and a clinical group tested on Trail Making A
#' set.seed(206)
#' n_reference <- 220
#' n_clinical <- 80
#'
#' df_All <- tibble::tibble(
#'   Group = c(rep("Reference", n_reference), rep("Clinical", n_clinical)),
#'   Age = round(c(
#'     stats::rnorm(n_reference, 52, 12),
#'     stats::rnorm(n_clinical, 58, 12)
#'   )),
#'   Education = factor(sample(
#'     c("HighSchool", "College", "Graduate"), n_reference + n_clinical,
#'     replace = TRUE
#'   )),
#'   Sex = factor(sample(c("F", "M"), n_reference + n_clinical, replace = TRUE)),
#'   Visit = sample(1:3, n_reference + n_clinical, replace = TRUE)
#' )
#' df_All$TrailsA <- round(1000 * exp(stats::rnorm(
#'   nrow(df_All),
#'   mean = log(28) + 0.011 * (df_All$Age - 52) - 0.05 * (df_All$Visit - 1) +
#'     ifelse(df_All$Group == "Clinical", 0.35, 0),
#'   sd = 0.22
#' )))
#'
#' # Fit the norms on the reference group only
#' norm_obj <- NormativeTScore_CreateModel(
#'   data = df_All,
#'   test_var = "TrailsA",
#'   count_var = "Visit",
#'   covariates = c("Age", "Education", "Sex"),
#'   reference_var = "Group",
#'   reference_value = "Reference",
#'   include_practice_effect = TRUE,
#'   reverse_score = TRUE,
#'   convert_seconds = TRUE,
#'   log_transform = TRUE,
#'   return_plots = FALSE
#' )
#'
#' # Apply the reference model to both groups
#' df_Scored <- NormativeTScore_Apply(
#'   data = df_All,
#'   normative_obj = norm_obj
#' )
#'
#' # Completion times by group
#' attr(df_Scored$NormRaw, "label") <- "Trail Making A completion time (ms)"
#' PlotContinuousDistributions(
#'   df_Scored, variables = "NormRaw", Fill = "Group", ncol = 1
#' )
#'
#' # T-scores by group
#'
#' attr(df_Scored$NormT, "label") <- "Demographically adjusted Trail Making A T-score"
#' PlotContinuousDistributions(
#'   df_Scored, variables = "NormT", Fill = "Group", ncol = 1
#' )
#'
#' @param df \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @export
#' @seealso [NormativeTScore_CreateModel()],
#'   [ZScore_CreateObject()]
NormativeTScore_Apply <- function(data,
    normative_obj,
    score_prefix = "Norm",
    df = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(df)) {
    lifecycle::deprecate_warn("19.15.0", "NormativeTScore_Apply(df)", "NormativeTScore_Apply(data)")
    data <- df
  }
  if (!missing(data)) df <- data


  # Validate inputs

  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }

  if (!is.list(normative_obj)) {
    stop("`normative_obj` must be a list returned by `NormativeTScore_CreateModel()`.")
  }

  if (is.null(normative_obj$model) || !inherits(normative_obj$model, "lm")) {
    stop("`normative_obj$model` must be an `lm` object.")
  }

  if (is.null(normative_obj$settings) || !is.list(normative_obj$settings)) {
    stop("`normative_obj$settings` must be present and must be a list.")
  }

  if (!is.character(score_prefix) || length(score_prefix) != 1 || is.na(score_prefix) || nchar(score_prefix) == 0) {
    stop("`score_prefix` must be a single non-empty character string.")
  }

  settings <- normative_obj$settings
  model <- normative_obj$model


  required_settings <- c(
    "test_var",
    "count_var",
    "covariates",
    "include_practice_effect",
    "reverse_score",
    "convert_seconds",
    "seconds_divisor",
    "log_transform"
  )

  missing_settings <- setdiff(required_settings, names(settings))

  if (length(missing_settings) > 0) {
    stop(
      paste0(
        "`normative_obj$settings` is missing required elements: ",
        paste(missing_settings, collapse = ", ")
      )
    )
  }

  model_terms <- settings$covariates

  if (isTRUE(settings$include_practice_effect)) {
    model_terms <- c(model_terms, settings$count_var)
  }

  required_cols <- unique(c(settings$test_var, model_terms))
  missing_cols <- setdiff(required_cols, names(df))

  if (length(missing_cols) > 0) {
    stop(
      paste0(
        "Missing required columns in `df`: ",
        paste(missing_cols, collapse = ", ")
      )
    )
  }

  if (!is.numeric(df[[settings$test_var]])) stop("The test variable must be numeric.")
  fields <- c("Raw", "Scaled", "Predicted", "Z", "T")
  preferred <- paste0(score_prefix, fields)
  if (missing(score_prefix) && all(preferred %in% names(normative_obj$ScoreNames))) {
    preferred <- unname(normative_obj$ScoreNames[preferred])
  }
  vars_scores <- .ResolveScoreNames(preferred, names(df))
  raw_col <- vars_scores[1]
  scaled_col <- vars_scores[2]
  predicted_col <- vars_scores[3]
  z_col <- vars_scores[4]
  t_col <- vars_scores[5]

  # Prepare data

  df_scored <- df %>%
    dplyr::ungroup() %>%
    dplyr::as_tibble() %>%
    dplyr::mutate(
      !!raw_col := .data[[settings$test_var]]
    )

  if (isTRUE(settings$convert_seconds)) {
    df_scored <- df_scored %>%
      dplyr::mutate(
        !!scaled_col := .data[[raw_col]] / .env$settings$seconds_divisor
      )
  } else {
    df_scored <- df_scored %>%
      dplyr::mutate(
        !!scaled_col := .data[[raw_col]]
      )
  }

  if (isTRUE(settings$log_transform)) {
    non_positive_n <- sum(df_scored[[scaled_col]] <= 0, na.rm = TRUE)

    if (non_positive_n > 0) {
      warning(
        paste0(
          "Found ", non_positive_n,
          " values <= 0 in the analysis variable. ",
          "These values will become non-finite after log10 transformation ",
          "and will receive missing scored outputs."
        )
      )
    }

    df_scored <- df_scored %>%
      dplyr::mutate(
        !!scaled_col := log10(replace(.data[[scaled_col]], .data[[scaled_col]] <= 0, NA_real_))
      )
  }

  if (isTRUE(settings$reverse_score)) {
    df_scored <- df_scored %>%
      dplyr::mutate(
        !!scaled_col := -1 * .data[[scaled_col]]
      )
  }

  prediction <- .NormativePrediction(model, df_scored, model_terms)
  df_output <- df_scored %>%
    dplyr::mutate(
      !!predicted_col := .env$prediction$Values,
      !!z_col := dplyr::if_else(
        is.finite(.data[[scaled_col]]) & is.finite(.data[[predicted_col]]),
        (.data[[scaled_col]] - .data[[predicted_col]]) / .env$prediction$Sigma,
        NA_real_
      ),
      !!t_col := dplyr::if_else(
        is.finite(.data[[z_col]]),
        (.data[[z_col]] * 10) + 50,
        NA_real_
      )
    )
  attr(df_output, "ScoreNames") <- stats::setNames(vars_scores, fields)
  attr(df_output, "Diagnostics") <- .NormativeScoreCoverage(prediction$Diagnostics,
    df_output[[raw_col]], df_output[[scaled_col]], df_output[[t_col]])
  df_output
}

.NormativePrediction <- function(model, data, predictors) {
  df_Reference <- stats::model.frame(model)
  sigma <- stats::sigma(model)
  if (model$rank < length(stats::coef(model)) || !is.finite(sigma) ||
      sigma <= 100 * .Machine$double.eps * max(abs(df_Reference[[1]]))) {
    stop("The reference model needs full rank and positive residual variation.")
  }
  invalid <- unseen <- outside <- rep(FALSE, nrow(data))
  for (var in unique(predictors)) {
    x <- data[[var]]
    ref <- df_Reference[[var]]
    invalid <- invalid | is.na(x)
    if (is.numeric(ref)) {
      if (!is.numeric(x)) stop("Expected numeric predictor ", var)
      invalid <- invalid | !is.finite(x)
      outside <- outside | (is.finite(x) & (x < min(ref) | x > max(ref)))
    } else {
      unseen <- unseen | (!is.na(x) & !as.character(x) %in% as.character(ref))
      if (is.factor(ref) || is.character(ref)) {
        data[[var]] <- factor(as.character(x), levels = model$xlevels[[var]], ordered = is.ordered(ref))
      }
    }
  }
  if (any(unseen)) warning(sum(unseen), " rows have unseen reference categories. Scores are missing.", call. = FALSE)
  valid <- !(invalid | unseen)
  values <- rep(NA_real_, nrow(data))
  if (any(valid)) values[valid] <- stats::predict(model, newdata = data[valid, , drop = FALSE])
  list(Values = values, Sigma = sigma, Diagnostics = tibble::tibble(Row = seq_len(nrow(data)),
    MissingPredictor = invalid, UnseenLevel = unseen, OutsideReferenceRange = outside))
}

.NormativeScoreCoverage <- function(coverage, raw, scaled, score) {
  coverage$MissingMeasurement <- !is.finite(raw)
  coverage$InvalidTransform <- is.finite(raw) & !is.finite(scaled)
  coverage$Scored <- is.finite(score)
  .DiagnosticTable(coverage, nrow(coverage), excluded = which(!coverage$Scored),
    OutsideReferenceRows = coverage$Row[which(coverage$OutsideReferenceRange)])
}
