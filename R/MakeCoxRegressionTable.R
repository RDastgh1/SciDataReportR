#' Survival analysis with Cox regression or Kaplan-Meier curves
#'
#' Use Cox regression to estimate hazard ratios for one predictor at a time
#' with optional covariates. Use Kaplan-Meier to estimate the probability
#' of remaining event-free over time, overall or by group.
#'
#' @param method `"cox"` (default) or `"kaplan_meier"`.
#' @param group_var Optional categorical grouping variable for Kaplan-Meier.
#'   Supply one event and omit `predictor_vars` and `covariates` for this method.
#' @param log_rank Compare the groups with an unadjusted log-rank test.
#'   Requires at least two observed groups and events with overlapping follow-up.
#' @details
#' Supply one row per participant with follow-up to the event or last contact.
#' Kaplan-Meier uses `survival::survfit()` and optionally `survival::survdiff()`
#' with rho = 0. Each group contributes a curve up to its last observation.
#' A missing median means the curve never reached 0.5. Use [Survival_Plot()]
#' to display the curves or a forest plot of hazard ratios.
#'
#' Each Cox model has the form `Surv(time_var, event) ~ predictor + covariates`.
#' Without `design`, models are fit with \ifelse{latex}{\code{survival::coxph()}}{\code{\link[survival:coxph]{survival::coxph()}}}. When `design` is
#' a `survey.design`, the corresponding design variables are used and models
#' are fit with \ifelse{latex}{\code{survey::svycoxph()}}{\code{\link[survey:svycoxph]{survey::svycoxph()}}}. `N` and `Events` are unweighted analytic
#' row counts in both cases. Survey intervals use the design-based covariance.
#' A warning flags fewer than 30 effective events per fitted coefficient
#' using the Kish effective sample size of the event weights. This heuristic
#' does not assess clustering or guarantee small-sample coverage.
#'
#' Numeric events must be coded 0/1. Logical events use `TRUE` as the event.
#' For two-level factors, the second factor level is the event. Character event
#' variables are deliberately rejected so the event ordering is never implicit.
#'
#' @param Standardize Deprecated. Use `standardize`.
#' @param ReturnModels Deprecated. Use `return_models`.
#' @param data Data frame containing the time, event, predictor, and covariate
#'   variables. When `design` is supplied, `data` provides the variable-label
#'   contract and the design variables provide the modeling data.
#' @param time_var Character scalar naming the follow-up-time variable.
#' @param event_vars Character vector naming event indicators.
#' @param predictor_vars Character vector naming predictors.
#' @param covariates Optional character vector naming adjustment variables.
#' @param design Optional `survey.design` whose variables contain all model
#'   variables. Models are fit with \ifelse{latex}{\code{survey::svycoxph()}}{\code{\link[survey:svycoxph]{survey::svycoxph()}}} when supplied.
#' @param reference_levels Optional named list or named character vector giving
#'   the reference level for categorical predictors. Unspecified predictors
#'   retain their first factor level.
#' @param standardize Logical. If `TRUE`, standardize numeric predictors and
#'   covariates within each model's complete-case analysis set.
#' @param FDR Logical. If `TRUE`, add `FDR`, adjusted across all returned rows
#'   using [ApplyFDRCorrection()].
#' @param FDRAlpha Legacy significance-threshold alias, retained in metadata.
#'   An explicitly supplied `Pthresh` takes precedence; `PVar` selects the p-value source.
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#' @param CheckPH Logical. If `TRUE`, calculate the global \ifelse{latex}{\code{survival::cox.zph()}}{\code{\link[survival:cox.zph]{survival::cox.zph()}}}
#'   p-value for ordinary Cox models. Survey models return `NA`.
#' @param return_models Logical. If `TRUE`, retain fitted models in
#'   `ModelSummaries`.
#' @param Relabel Logical. If `TRUE`, use attached variable labels.
#' @param TreatOrdinalAs How ordered predictors and covariates are handled.
#'
#' @return For Kaplan-Meier, `Results` contains time, group, number at risk,
#'   events, censored observations, survival estimates and 95% confidence limits.
#'   `Summary` and `FormattedTable` report group sizes, events and median
#'   survival time. `LogRank` contains the requested
#'   test or NULL. `ModelSummaries` optionally retains the fitted curve.
#'   Both methods include `Diagnostics` for coverage and `Metadata` for settings.
#'   Cox regression returns the following components.
#' * `FormattedTable`: a report-facing `gt` table.
#' * `LargeTable`: a detailed `gt` table.
#' * `Results`: one row per predictor coefficient, with the tidy regression
#'   fields used by [MakeUnivariateRegressionTable()] plus `Events`,
#'   `Concordance`, `PH_PValue`, and (when requested) `FDR`.
#' * `ModelSummaries`: fitted models when `return_models = TRUE`, otherwise
#'   `NULL`.
#' * `Metadata`: event coding, modeling engine, and analysis settings.
#'
#' @references
#' Standard models use `survival::coxph()`. Survey models use
#' `survey::svycoxph()`.
#'
#' Therneau T (2026). A Package for Survival Analysis in R. R package
#' version 3.8-6. \doi{10.32614/CRAN.package.survival}
#'
#' Lumley T (2026). survey: analysis of complex survey samples. R package
#' version 4.5. \doi{10.32614/CRAN.package.survey}
#'
#' @examples
#' df_Lung <- survival::lung
#' df_Lung$event <- df_Lung$status == 2
#' df_Lung$sex <- factor(df_Lung$sex, levels = 1:2, labels = c("Male", "Female"))
#' attr(df_Lung$time, "label") <- "Follow-up (days)"
#' attr(df_Lung$sex, "label") <- "Sex"
#' attr(df_Lung$event, "label") <- "Death"
#'
#' # How long did it take for half of each group to experience the event?
#' km <- Survival_Analyze(df_Lung, "time", "event", method = "kaplan_meier",
#'   group_var = "sex", log_rank = TRUE)
#' km$FormattedTable
#' km$LogRank
#' Survival_Plot(km)
#'
#' # How does the hazard compare after accounting for age?
#' cox <- Survival_Analyze(df_Lung, "time", "event", predictor_vars = "sex",
#'   covariates = "age")
#' cox$FormattedTable
#' Survival_Plot(cox)
#'
#' @seealso [MakeUnivariateRegressionTable()], [PlotForestFromTable()],
#'   [ApplyFDRCorrection()]
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' For Cox models see [inference-results] for the columns in `Results` and the model settings in `Metadata`.
Survival_Analyze <- function(data,
    time_var,
    event_vars,
    predictor_vars = NULL,
    covariates = NULL,
    design = NULL,
    reference_levels = NULL,
    standardize = FALSE,
    FDR = TRUE,
    FDRAlpha = 0.05,
    IncludeTrendSymbol = FALSE,
    CheckPH = TRUE,
    return_models = FALSE,
    Relabel = TRUE,
    TreatOrdinalAs = "Categorical",
    Pthresh = 0.05,
    PVar = "PValue",
    Standardize = lifecycle::deprecated(),
    ReturnModels = lifecycle::deprecated(),
    method = c("cox", "kaplan_meier"),
    group_var = NULL,
    log_rank = FALSE) {
  method <- match.arg(method)
  ScidrCoxValidateFlag(log_rank, "log_rank")
  if (lifecycle::is_present(Standardize)) {
    if (!missing(standardize)) stop("Supply only one of Standardize and standardize.")
    lifecycle::deprecate_warn("23.0.0", "Survival_Analyze(Standardize)", "Survival_Analyze(standardize)")
    standardize <- Standardize
  }
  Standardize <- standardize
  if (lifecycle::is_present(ReturnModels)) {
    if (!missing(return_models)) stop("Supply only one of ReturnModels and return_models.")
    lifecycle::deprecate_warn("23.0.0", "Survival_Analyze(ReturnModels)", "Survival_Analyze(return_models)")
    return_models <- ReturnModels
  }
  ReturnModels <- return_models
  if (method == "kaplan_meier") {
    if (!is.null(predictor_vars) || !is.null(covariates) || !is.null(design) ||
        !is.null(reference_levels) || !identical(standardize, FALSE)) {
      stop("Kaplan-Meier is unadjusted. Use group_var for groups and method = 'cox' for predictors, covariates or survey designs.")
    }
    if (!missing(FDR) || !missing(FDRAlpha) || !missing(IncludeTrendSymbol) ||
        !missing(CheckPH) || !missing(TreatOrdinalAs) || !missing(Pthresh) || !missing(PVar)) {
      stop("Cox model settings do not apply to Kaplan-Meier. Use log_rank = TRUE to compare groups.")
    }
    return(ScidrKaplanMeier(data, time_var, event_vars, group_var, log_rank,
      return_models, Relabel, match.call()))
  }
  if (!is.null(group_var) || log_rank) {
    stop("group_var and log_rank require method = 'kaplan_meier'.")
  }
  .scidr_inference <- ScidrStartInference("Survival_Analyze", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  if (!is.data.frame(data)) {
    stop("data must be a data frame.", call. = FALSE)
  }
  if (!is.character(time_var) || length(time_var) != 1 || is.na(time_var) || !nzchar(time_var)) {
    stop("time_var must be a single variable name.", call. = FALSE)
  }
  if (!is.character(event_vars) || length(event_vars) == 0 || anyNA(event_vars)) {
    stop("event_vars must be a non-empty character vector.", call. = FALSE)
  }
  if (!is.character(predictor_vars) || length(predictor_vars) == 0 || anyNA(predictor_vars)) {
    stop("predictor_vars must be a non-empty character vector.", call. = FALSE)
  }
  if (!is.null(covariates) && (!is.character(covariates) || anyNA(covariates))) {
    stop("covariates must be NULL or a character vector.", call. = FALSE)
  }
  ScidrCoxValidateFlag(Standardize, "Standardize")
  ScidrCoxValidateFlag(FDR, "FDR")
  ScidrCoxValidateFlag(CheckPH, "CheckPH")
  ScidrCoxValidateFlag(ReturnModels, "ReturnModels")
  ScidrCoxValidateFlag(Relabel, "Relabel")
  if (!is.numeric(FDRAlpha) || length(FDRAlpha) != 1 || is.na(FDRAlpha) ||
      FDRAlpha <= 0 || FDRAlpha >= 1) {
    stop("FDRAlpha must be a single numeric value between 0 and 1.", call. = FALSE)
  }
  if (!is.null(design) && !inherits(design, "survey.design")) {
    stop("design must be NULL or a survey.design object.", call. = FALSE)
  }
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop(
      "Package 'survival' is required by Survival_Analyze(). ",
      "Install it with install.packages('survival').",
      call. = FALSE
    )
  }
  if (!is.null(design) && !requireNamespace("survey", quietly = TRUE)) {
    stop(
      "Package 'survey' is required when design is supplied. ",
      "Install it with install.packages('survey').",
      call. = FALSE
    )
  }
  if (!requireNamespace("gt", quietly = TRUE)) {
    stop(
      "Package 'gt' is required by Survival_Analyze(). ",
      "Install it with install.packages('gt').",
      call. = FALSE
    )
  }

  .CheckModelRoles(c(time_var, event_vars), predictor_vars, covariates)
  if (time_var %in% event_vars) stop("Use different columns for time and event.")
  all_model_vars <- unique(c(time_var, event_vars, predictor_vars, covariates))
  missing_vars <- setdiff(all_model_vars, names(data))
  if (length(missing_vars) > 0) {
    stop("The following variables were not found in data: ", paste(missing_vars, collapse = ", "), call. = FALSE)
  }
  if (!is.null(design)) {
    missing_design_vars <- setdiff(all_model_vars, names(design$variables))
    if (length(missing_design_vars) > 0) {
      stop(
        "The following variables were not found in design$variables: ",
        paste(missing_design_vars, collapse = ", "),
        call. = FALSE
      )
    }
  }
  if (!is.numeric(data[[time_var]])) {
    stop("time_var must name a numeric variable.", call. = FALSE)
  }
  if (!is.null(design) && !is.numeric(design$variables[[time_var]])) {
    stop("time_var must name a numeric variable in design$variables.", call. = FALSE)
  }

  TreatOrdinalAs <- match.arg(
    TreatOrdinalAs,
    c("Categorical", "Continuous", "Both", "Exclude")
  )
  if (TreatOrdinalAs == "Both") {
    stop("TreatOrdinalAs = 'Both' is not meaningful for Survival_Analyze().", call. = FALSE)
  }
  ordinal_vars <- unique(c(predictor_vars, covariates))
  ordinal_data <- if (is.null(design)) data else design$variables
  ordinal_reference <- ConvertOrdinalToNumeric(
    ordinal_data,
    ordinal_vars,
    TreatOrdinalAs = "Categorical",
    ReturnMetadata = TRUE
  )
  if (TreatOrdinalAs == "Exclude" && length(ordinal_reference$ordinal_variables)) {
    stop(
      "TreatOrdinalAs = 'Exclude' cannot be used when ordinal model variables are explicitly supplied.",
      call. = FALSE
    )
  }

  display_labels <- ScidrDisplayLabels(data, all_model_vars, Relabel)
  data <- ConvertOrdinalToNumeric(
    data,
    ordinal_vars,
    TreatOrdinalAs = TreatOrdinalAs,
    ReturnMetadata = TRUE
  )$data
  if (!is.null(design)) {
    design$variables <- ConvertOrdinalToNumeric(
      design$variables,
      ordinal_vars,
      TreatOrdinalAs = TreatOrdinalAs,
      ReturnMetadata = TRUE
    )$data
  }

  reference_levels <- ScidrCoxReferenceLevels(reference_levels, predictor_vars)
  for (predictor in names(reference_levels)) {
    data[[predictor]] <- ScidrCoxApplyReference(
      data[[predictor]],
      predictor,
      reference_levels[[predictor]]
    )
    if (!is.null(design)) {
      design$variables[[predictor]] <- ScidrCoxApplyReference(
        design$variables[[predictor]],
        predictor,
        reference_levels[[predictor]]
      )
    }
  }

  modeling_data <- if (is.null(design)) data else design$variables
  follow_up <- modeling_data[[time_var]]
  if (any(!is.na(follow_up) & (!is.finite(follow_up) | follow_up < 0))) {
    stop("Follow-up time must be finite and non-negative.")
  }
  event_info <- lapply(event_vars, function(event_var) {
    ScidrCoxPrepareEvent(modeling_data[[event_var]], event_var)
  })
  names(event_info) <- event_vars
  for (event_var in event_vars) {
    if (is.null(design)) {
      data[[event_var]] <- event_info[[event_var]]$Value
    } else {
      design$variables[[event_var]] <- event_info[[event_var]]$Value
    }
  }

  results_list <- list()
  input_rows <- if (is.null(design)) nrow(data) else nrow(design$variables)
  included <- rep(FALSE, input_rows)
  model_list <- list()
  engine <- if (is.null(design)) "coxph" else "svycoxph"

  for (event_var in event_vars) {
    event_models <- list()
    for (predictor in predictor_vars) {
      n_model <- NA_integer_
      model_vars <- unique(c(time_var, event_var, predictor, covariates))
      tryCatch(expr = {
        if (is.null(design)) {
          complete_rows <- stats::complete.cases(data[, model_vars, drop = FALSE])
          df_Model <- data[complete_rows, model_vars, drop = FALSE]
          df_Model <- ScidrCoxStandardizeData(
            df_Model,
            c(predictor, covariates),
            Standardize
          )
          n_model <- nrow(df_Model)
          events_model <- sum(df_Model[[event_var]])
          ScidrCoxValidateAnalysisSet(n_model, events_model)
          formula <- ScidrCoxFormula(time_var, event_var, c(predictor, covariates))
          model <- RegressionCoxFit(ScidrObserveInference(survival::coxph(
            formula = formula,
            data = df_Model,
            model = ReturnModels,
            x = ReturnModels
          )))
        } else {
          complete_rows <- stats::complete.cases(design$variables[, model_vars, drop = FALSE])
          design_model <- design[complete_rows, ]
          design_model$variables <- ScidrCoxStandardizeData(
            design_model$variables,
            c(predictor, covariates),
            Standardize
          )
          n_model <- nrow(design_model$variables)
          events_model <- sum(design_model$variables[[event_var]])
          ScidrCoxValidateAnalysisSet(n_model, events_model)
          formula <- ScidrCoxFormula(time_var, event_var, c(predictor, covariates))
          model <- RegressionCoxFit(ScidrObserveInference(survey::svycoxph(formula = formula, design = design_model)))
        }

        if (!is.null(design)) {
          w <- stats::weights(design_model, type = "sampling")[design_model$variables[[event_var]] == 1]
          effective_events <- sum(w)^2 / sum(w^2)
          if (effective_events < 30 * length(stats::coef(model))) {
            warning("Sparse weighted Cox fit for ", event_var, " and ", predictor,
                    ". Effective events = ", round(effective_events, 1),
                    ". Wald intervals and p-values may be unreliable.", call. = FALSE)
          }
        }
        included <- included | complete_rows
        # summary.svycoxph() prints the survey design; capture it so reports stay clean
        utils::capture.output(model_summary <- summary(model))
        coefficient_table <- as.data.frame(model_summary$coefficients)
        coefficient_table$Term <- rownames(coefficient_table)
        rownames(coefficient_table) <- NULL
        predictor_term <- ScidrQuoteFormulaNames(predictor)
        predictor_indices <- model$assign[[predictor_term]]
        if (is.null(predictor_indices)) {
          predictor_indices <- integer(0)
        }
        coefficient_table <- coefficient_table[predictor_indices, , drop = FALSE]
        if (nrow(coefficient_table) == 0) {
          stop("the fitted model did not estimate a coefficient for the predictor")
        }

        raw_estimate <- coefficient_table[["coef"]]
        std_error <- unname(sqrt(diag(stats::vcov(model)))[predictor_indices])
        estimate <- exp(raw_estimate)
        conf_low <- exp(raw_estimate - stats::qnorm(0.975) * std_error)
        conf_high <- exp(raw_estimate + stats::qnorm(0.975) * std_error)
        if (any(!is.finite(c(estimate, conf_low, conf_high))) || any(std_error <= 0)) {
          stop("Invalid Cox coefficient uncertainty")
        }
        p_value <- coefficient_table[["Pr(>|z|)"]]
        predictor_label <- display_labels[[predictor]]
        source_data <- if (is.null(design)) df_Model else design_model$variables
        categorical_predictor <- is.factor(source_data[[predictor]]) || is.character(source_data[[predictor]])
        level <- rep(NA_character_, nrow(coefficient_table))
        term_label <- rep(predictor_label, nrow(coefficient_table))
        if (categorical_predictor) {
          level <- substring(coefficient_table$Term, nchar(predictor_term) + 1L)
          level[level == coefficient_table$Term | level == ""] <- NA_character_
          term_label <- ifelse(
            is.na(level),
            predictor_label,
            paste0(predictor_label, " : ", level)
          )
        }

        concordance <- unname(model_summary$concordance[["C"]])
        ph_p_value <- NA_real_
        if (is.null(design) && CheckPH) {
          ph_table <- survival::cox.zph(model)$table
          ph_p_value <- unname(ph_table["GLOBAL", "p"])
        }

        results_list[[length(results_list) + 1L]] <- data.frame(
          Outcome = event_var,
          OutcomeLabel = display_labels[[event_var]],
          OutcomeFamily = "survival",
          EffectType = "HR",
          Predictor = predictor,
          PredictorLabel = predictor_label,
          Term = coefficient_table$Term,
          Level = level,
          TermLabel = term_label,
          N = n_model,
          Events = events_model,
          Estimate = estimate,
          StdError = std_error,
          ConfLow = conf_low,
          ConfHigh = conf_high,
          PValue = p_value,
          Significant = p_value < 0.05,
          ReferenceValue = 1,
          Concordance = concordance,
          PH_PValue = ph_p_value,
          stringsAsFactors = FALSE,
          row.names = NULL
        )
        if (ReturnModels) {
          event_models[[predictor]] <- model
        }
      }, error = function(e) {
        ScidrRecordInferenceFailure(event_var, predictor, conditionMessage(e), n_model)
        warning(
          "Error processing event '", event_var, "' and predictor '", predictor,
          "': ", conditionMessage(e),
          call. = FALSE
        )
      })
    }
    if (ReturnModels) {
      model_list[[event_var]] <- event_models
    }
  }

  results <- dplyr::bind_rows(results_list)
  if (!nrow(results)) results <- ScidrEmptyInferenceResults()
  if (FDR) {
    results$FDR <- ApplyFDRCorrection(results$PValue)
    results$Significant <- !is.na(results$PValue) & results$PValue < Pthresh
  }

  results$PValueFDR <- if ("FDR" %in% names(results)) results$FDR else stats::p.adjust(results$PValue, method = "BH")
  results$Significant <- results[[PVar]] < Pthresh

  outcomes_metadata <- dplyr::bind_rows(lapply(event_vars, function(event_var) {
    data.frame(
      Outcome = event_var,
      OutcomeLabel = display_labels[[event_var]],
      OutcomeFamily = "survival",
      ReferenceLevel = event_info[[event_var]]$ReferenceLevel,
      EventLevel = event_info[[event_var]]$EventLevel,
      Method = engine,
      stringsAsFactors = FALSE
    )
  }))
  metadata <- list(
    InputRows = input_rows, ExcludedRows = which(!included),
    Outcomes = outcomes_metadata,
    AnalysisSettings = list(
      Method = engine,
      TimeVar = time_var,
      EventVars = event_vars,
      PredictorVars = predictor_vars,
      Covars = covariates,
      ReferenceLevels = reference_levels,
      Standardize = Standardize,
      FDR = FDR,
      FDRAlpha = FDRAlpha,
      CheckPH = CheckPH,
      ReturnModels = ReturnModels,
      TreatOrdinalAs = TreatOrdinalAs
    )
  )

  list(
    FormattedTable = ScidrCoxGtTable(results, formatted = TRUE, IncludeTrendSymbol = IncludeTrendSymbol),
    LargeTable = ScidrCoxGtTable(results, formatted = FALSE),
    Results = results,
    ModelSummaries = if (ReturnModels) model_list else NULL,
    Metadata = metadata
  )
}

ScidrCoxValidateFlag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
}

ScidrCoxReferenceLevels <- function(reference_levels, predictor_vars) {
  if (is.null(reference_levels)) return(character(0))
  if (!is.list(reference_levels) && !is.character(reference_levels)) {
    stop("reference_levels must be NULL, a named list, or a named character vector.", call. = FALSE)
  }
  if (is.null(names(reference_levels)) || any(names(reference_levels) == "") || anyDuplicated(names(reference_levels))) {
    stop("reference_levels must have unique, non-empty predictor names.", call. = FALSE)
  }
  values <- unlist(reference_levels, recursive = FALSE, use.names = TRUE)
  if (length(values) != length(reference_levels) ||
      !is.character(values) || anyNA(values) || any(!nzchar(values))) {
    stop("Each reference_levels entry must contain one non-missing character level.", call. = FALSE)
  }
  unknown <- setdiff(names(values), predictor_vars)
  if (length(unknown) > 0) {
    stop("reference_levels names not found in predictor_vars: ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  values
}

ScidrCoxApplyReference <- function(x, predictor, reference) {
  if (is.character(x)) x <- factor(x)
  if (!is.factor(x)) {
    stop("reference_levels can only be set for categorical predictor '", predictor, "'.", call. = FALSE)
  }
  if (!reference %in% levels(x)) {
    stop(
      "Reference level '", reference, "' was not found for predictor '", predictor, "'.",
      call. = FALSE
    )
  }
  stats::relevel(x, ref = reference)
}

ScidrCoxPrepareEvent <- function(x, event_var) {
  non_missing <- x[!is.na(x)]
  if (is.numeric(x)) {
    if (length(non_missing) == 0 || any(!non_missing %in% c(0, 1))) {
      stop("Event variable '", event_var, "' must be coded only 0/1.", call. = FALSE)
    }
    return(list(Value = as.numeric(x), ReferenceLevel = "0", EventLevel = "1"))
  }
  if (is.logical(x)) {
    if (length(non_missing) == 0) {
      stop("Event variable '", event_var, "' contains no observed values.", call. = FALSE)
    }
    return(list(Value = as.integer(x), ReferenceLevel = "FALSE", EventLevel = "TRUE"))
  }
  if (is.factor(x)) {
    observed <- if (nlevels(x) == 2L && length(non_missing)) non_missing else droplevels(non_missing)
    if (nlevels(observed) != 2) {
      stop("Event variable '", event_var, "' must be a two-level factor.", call. = FALSE)
    }
    event_levels <- levels(observed)
    value <- rep(NA_real_, length(x))
    value[!is.na(x)] <- as.numeric(as.character(x[!is.na(x)]) == event_levels[[2]])
    return(list(
      Value = value,
      ReferenceLevel = event_levels[[1]],
      EventLevel = event_levels[[2]]
    ))
  }
  stop(
    "Event variable '", event_var, "' must be numeric 0/1, logical, or a two-level factor.",
    call. = FALSE
  )
}

ScidrCoxValidateAnalysisSet <- function(n_model, events_model) {
  if (n_model == 0) stop("no complete cases remain")
  if (events_model == 0) stop("no events remain after removing missing values")
}

ScidrCoxStandardizeData <- function(data, variables, Standardize) {
  if (!Standardize) return(data)
  numeric_variables <- variables[vapply(data[variables], is.numeric, logical(1))]
  for (variable in numeric_variables) {
    variable_sd <- stats::sd(data[[variable]])
    if (!is.finite(variable_sd) || variable_sd == 0) {
      stop("numeric model variable '", variable, "' cannot be standardized because it has zero variance")
    }
    data[[variable]] <- as.numeric(ScidrObserveInference(scale(data[[variable]])))
  }
  data
}

ScidrCoxFormula <- function(time_var, event_var, model_terms) {
  quote_name <- function(x) deparse1(as.name(x), backtick = TRUE)
  response <- paste0(
    "survival::Surv(", quote_name(time_var), ", ", quote_name(event_var), ")"
  )
  stats::reformulate(
    termlabels = vapply(model_terms, quote_name, character(1)),
    response = response,
    env = parent.frame()
  )
}

ScidrCoxGtTable <- function(results, formatted = TRUE, IncludeTrendSymbol = FALSE) {
  results <- results %>%
    dplyr::mutate(RowKey = paste(.data$Predictor, .data$Term, sep = "\r"))
  row_data <- results %>%
    dplyr::distinct(.data$RowKey, .data$TermLabel) %>%
    dplyr::rename(Variable = "TermLabel")
  outcome_order <- unique(results$Outcome)
  table_data <- row_data %>% dplyr::select(-tidyselect::all_of("RowKey"))
  column_labels <- list(Variable = "Variable")
  spanners <- list()
  numeric_columns <- character(0)
  significant_rows <- list()

  for (outcome_index in seq_along(outcome_order)) {
    outcome <- outcome_order[[outcome_index]]
    outcome_results <- results %>%
      dplyr::filter(.data$Outcome == outcome)
    outcome_results <- outcome_results[match(row_data$RowKey, outcome_results$RowKey), , drop = FALSE]
    column_prefix <- paste0("Outcome", outcome_index)
    outcome_label <- results$OutcomeLabel[match(outcome, results$Outcome)]

    if (formatted) {
      effect_column <- paste0(column_prefix, "_EffectCI")
      p_column <- paste0(column_prefix, "_P")
      table_data[[effect_column]] <- dplyr::case_when(
        is.na(outcome_results$Estimate) ~ NA_character_,
        TRUE ~ paste0(
          formatC(outcome_results$Estimate, digits = 3, format = "fg"),
          " (", formatC(outcome_results$ConfLow, digits = 3, format = "fg"),
          ", ", formatC(outcome_results$ConfHigh, digits = 3, format = "fg"), ")",
          ScidrPValueStars(
            ScidrInferenceP(outcome_results$PValue, outcome_results$PValueFDR),
            ns_label = "",
            IncludeTrendSymbol = IncludeTrendSymbol
          )
        )
      )
      table_data[[p_column]] <- dplyr::case_when(
        is.na(outcome_results$PValue) ~ NA_character_,
        outcome_results$PValue < 0.001 ~ "<0.001",
        TRUE ~ formatC(outcome_results$PValue, digits = 2, format = "fg")
      )
      outcome_columns <- c(effect_column, p_column)
      column_labels[[effect_column]] <- "HR (95% CI)"
      column_labels[[p_column]] <- "p-value"
      if ("FDR" %in% names(outcome_results)) {
        fdr_column <- paste0(column_prefix, "_FDR")
        table_data[[fdr_column]] <- outcome_results$FDR
        outcome_columns <- c(outcome_columns, fdr_column)
        column_labels[[fdr_column]] <- "FDR"
        numeric_columns <- c(numeric_columns, fdr_column)
        significant_rows[[fdr_column]] <- which(outcome_results$Significant)
      }
      significant_rows[[effect_column]] <- which(outcome_results$Significant)
      significant_rows[[p_column]] <- which(outcome_results$Significant)
    } else {
      large_columns <- c(
        "N", "Events", "Estimate", "StdError", "ConfLow", "ConfHigh",
        "PValue", if ("FDR" %in% names(outcome_results)) "FDR", "Concordance", "PH_PValue"
      )
      large_labels <- c(
        N = "N", Events = "Events", Estimate = "HR", StdError = "SE (log HR)",
        ConfLow = "95% CI Low", ConfHigh = "95% CI High", PValue = "p-value",
        FDR = "FDR", Concordance = "Concordance", PH_PValue = "Global PH p-value"
      )
      outcome_columns <- paste0(column_prefix, "_", large_columns)
      for (column_index in seq_along(large_columns)) {
        table_data[[outcome_columns[[column_index]]]] <- outcome_results[[large_columns[[column_index]]]]
      }
      column_labels <- c(
        column_labels,
        as.list(stats::setNames(large_labels[large_columns], outcome_columns))
      )
      numeric_columns <- c(numeric_columns, outcome_columns)
    }
    spanners[[column_prefix]] <- outcome_columns
    attr(spanners[[column_prefix]], "label") <- outcome_label
  }

  out <- gt::gt(table_data, rowname_col = "Variable") %>%
    gt::cols_label(.list = column_labels)
  for (spanner_id in names(spanners)) {
    out <- gt::tab_spanner(
      out,
      label = attr(spanners[[spanner_id]], "label"),
      columns = spanners[[spanner_id]],
      id = spanner_id
    )
  }
  if (length(numeric_columns) > 0) {
    out <- gt::fmt_number(out, columns = numeric_columns, decimals = 3)
  }
  if (formatted) {
    for (column_name in names(significant_rows)) {
      if (length(significant_rows[[column_name]]) > 0) {
        out <- gt::tab_style(
          out,
          style = gt::cell_text(weight = "bold"),
          locations = gt::cells_body(
            columns = column_name,
            rows = significant_rows[[column_name]]
          )
        )
      }
    }
  }
  out
}
