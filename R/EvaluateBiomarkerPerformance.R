.BiomarkerFormula <- function(response, terms) {
  ScidrRegressionFormula(terms, outcome = response)
}

.BiomarkerLabel <- function(data, variable, codebook, Relabel) {
  if (!Relabel) return(variable)
  if (!is.null(codebook)) {
    index <- match(variable, codebook$Variable)
    if (!is.na(index) && !is.na(codebook$Label[index]) && nzchar(codebook$Label[index])) return(as.character(codebook$Label[index]))
  }
  value <- tryCatch(sjlabelled::get_label(data[[variable]]), error = function(e) NULL)
  if (!is.null(value) && length(value) && !is.na(value[1]) && nzchar(value[1])) as.character(value[1]) else variable
}

.BiomarkerDiagnostic <- function(y, predicted, CILevel) {
  tp <- sum(y == 1 & predicted); fn <- sum(y == 1 & !predicted); fp <- sum(y == 0 & predicted); tn <- sum(y == 0 & !predicted)
  RatioCI <- function(a, b) if (!b) c(NA_real_, NA_real_) else stats::binom.test(a, b, conf.level = CILevel)$conf.int
  sensitivity <- if (tp + fn) tp / (tp + fn) else NA_real_; specificity <- if (tn + fp) tn / (tn + fp) else NA_real_; ppv <- if (tp + fp) tp / (tp + fp) else NA_real_; npv <- if (tn + fn) tn / (tn + fn) else NA_real_
  z <- stats::qnorm((1 + CILevel) / 2)
  pos <- ScidrDiagnosticLRFromCounts(tp, fp, tp + fn, tn + fp, z)
  neg <- ScidrDiagnosticLRFromCounts(fn, tn, tp + fn, tn + fp, z)
  lr_pos <- pos$LikelihoodRatio
  lr_neg <- neg$LikelihoodRatio
  lrp_ci <- c(pos$LRLowerCI, pos$LRUpperCI)
  lrn_ci <- c(neg$LRLowerCI, neg$LRUpperCI)
  sens_ci <- RatioCI(tp, tp + fn)
  spec_ci <- RatioCI(tn, tn + fp)
  ppv_ci <- RatioCI(tp, tp + fp)
  npv_ci <- RatioCI(tn, tn + fn)
  tibble::tibble(Sensitivity=sensitivity,Sensitivity_Lower=sens_ci[1],Sensitivity_Upper=sens_ci[2],Specificity=specificity,Specificity_Lower=spec_ci[1],Specificity_Upper=spec_ci[2],PPV=ppv,PPV_Lower=ppv_ci[1],PPV_Upper=ppv_ci[2],NPV=npv,NPV_Lower=npv_ci[1],NPV_Upper=npv_ci[2],LRPositive=lr_pos,LRPositive_Lower=lrp_ci[1],LRPositive_Upper=lrp_ci[2],LRNegative=lr_neg,LRNegative_Lower=lrn_ci[1],LRNegative_Upper=lrn_ci[2],TP=tp,FP=fp,TN=tn,FN=fn)
}

.BiomarkerThreshold <- function(y, score, method, value, CILevel, direction = "higher") {
  if (length(unique(score)) < 2L || length(unique(y)) != 2L) return(NULL)
  higher <- direction == "higher"
  if (method == "custom") {
    if (is.null(value)) return(NULL)
    threshold <- value
  } else {
    roc <- pROC::roc(y, score, levels = c(0, 1), direction = if (higher) "<" else ">", quiet = TRUE)
    sensitivity <- roc$sensitivities
    specificity <- roc$specificities
    if (method == "youden") {
      best <- which(sensitivity + specificity == max(sensitivity + specificity))
      best <- best[is.finite(roc$thresholds[best])]
      if (!length(best)) return(NULL)
      index <- best[1L]
    } else if (method == "sensitivity") {
      eligible <- which(sensitivity >= value)
      index <- eligible[which.max(specificity[eligible])]
    } else {
      eligible <- which(specificity >= value)
      index <- eligible[which.max(sensitivity[eligible])]
    }
    threshold <- roc$thresholds[index]
    if (!is.finite(threshold) && sensitivity[index] == 1) {
      threshold <- if (higher) min(score) else max(score)
    }
  }
  positive <- if (higher) score >= threshold else score <= threshold
  list(Threshold = threshold, Direction = if (higher) ">=" else "<=",
    Metrics = .BiomarkerDiagnostic(y, positive, CILevel))
}

#' Evaluate biomarker performance
#'
#' Evaluate one biomarker against a binary or continuous outcome. For a binary
#' outcome, specify which level is positive. Include covariates to compare the
#' biomarker model with a covariate-only model and a combined model.
#'
#' @param PositiveLevel Deprecated. Use `positive_level`.
#' @param OutcomeType Deprecated. Use `outcome_type`.
#' @param Verbose Deprecated. Use `verbose`.
#' @param TreatOrdinalAs Compare ordered biomarkers as groups or use `"Continuous"` for their level ranks.
#'   Use `outcome_type = "continuous"` to analyze an ordered outcome by rank.
#' @param data A data frame.
#' @param outcome_var One outcome variable name.
#' @param biomarker_var One biomarker variable name.
#' @param covariates Optional covariate variable names.
#' @param positive_level Positive binary outcome level, or `NULL` to use the second observed level.
#' @param outcome_type One of `"auto"`, `"binary"`, or `"continuous"`.
#' @param ThresholdMethod One of `"youden"`, `"sensitivity"`, `"specificity"`, or `"custom"`.
#' @param ThresholdValue Minimum sensitivity or specificity. The cutoff
#'   maximizes the other measure among observed ROC points meeting the target.
#'   An infinite cutoff indicates that no sample tested positive.
#' @param raw_direction For numeric biomarkers, classify values at or above
#'   the cutoff (`"higher"`) or at or below it (`"lower"`) as positive.
#'   Model probabilities always use the higher direction.
#' @param RawThresholdValue Custom raw-biomarker threshold.
#' @param ProbabilityThresholdValue Custom predicted-probability threshold.
#' @param Validation Defaults to `"none"`. Use `"cross_validation"` for out-of-fold
#'   predictions or `"bootstrap"` for optimism estimates. Inspect `$Validation`
#'   separately from `$PerformanceTable`.
#' @param BootstrapR Number of bootstrap optimism-correction resamples.
#' @param CVFolds Number of cross-validation folds.
#' @param CIBootstrapR Number of bootstrap confidence-interval resamples.
#' @param CILevel Confidence level.
#' @param CalibrationGroups Maximum number of calibration groups. Participants
#'   with the same predicted probability stay together, so groups may differ in size.
#' @param id_var Optional participant ID column. All visits from a participant
#'   stay together in a fold or bootstrap sample. IDs cannot be missing.
#'   If omitted, rows are sampled independently.
#' @section Repeated visits and validation:
#' For example, use `id_var = "PatientID"` if a participant provided samples
#' at baseline and follow-up. Both samples are held out together. Performance
#' still summarizes observations, so people with more visits contribute more rows.
#' With repeated IDs, AUC and other bootstrapped performance intervals resample
#' participants. Threshold intervals and model coefficients use the original
#' row-level calculations and do not account for within-person correlation.
#'
#' Check `ValidationDetails` for each fold or bootstrap sample. A participant
#' with a new factor level cannot be scored by that training model. Partial
#' cross-validation results use only available predictions. Bootstrap correction
#' requires at least 10 usable replicates per metric. An unreliable full model
#' receives no validated estimate.
#' @param seed Random seed.
#' @param Relabel Use codebook labels, then label attributes, for presentation.
#' @param codebook Optional data frame with `Variable` and `Label`.
#' @param verbose Print positive-level information.
#' @return Start with `$Metadata$ModelStatus` and `$PerformanceTable`.
#' `$Predictions` contains predictions from models fitted to the analysis sample.
#' Review `$Validation` and `$ValidationPredictions` for resampling output. For
#' binary outcomes, distinguish `$RawBiomarkerThreshold` in assay units from
#' probability cutoffs in `$ThresholdTable`. The object also includes `$Models`,
#' `$RegressionTable`, `$ROCData`, `$CalibrationData`, `$Plots` and `$Results`.
#'
#' @references
#' ROC curves, AUC estimates and their confidence intervals use `pROC`.
#'
#' Robin X, Turck N, Hainard A, Tiberti N, Lisacek F, Sanchez J, Müller M
#' (2011). pROC: an open-source package for R and S+ to analyze and compare
#' ROC curves. BMC Bioinformatics, 12, 77. \doi{10.1186/1471-2105-12-77}
#'
#' @examples
#' \dontrun{Biomarker_EvaluatePerformance(df, "DiseaseCohort", "NfL", c("Age", "Sex"))}
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#' @seealso [See full example](https://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.html)
#' @seealso [Biomarker_ScreenPerformance()],
#'   [DiagnosticLR_CreateTable()]
Biomarker_EvaluatePerformance <- function(data, outcome_var, biomarker_var, covariates = NULL, positive_level = NULL, outcome_type = c("auto","binary","continuous"), ThresholdMethod = c("youden","sensitivity","specificity","custom"), ThresholdValue = NULL, RawThresholdValue = NULL, ProbabilityThresholdValue = NULL, Validation = c("none","bootstrap","cross_validation"), BootstrapR = 500, CVFolds = 10, CIBootstrapR = 500, CILevel = .95, CalibrationGroups = 10, seed = 23492L, Relabel = TRUE, codebook = NULL, verbose = TRUE,
    Pthresh = 0.05,
    PVar = "PValue",
    TreatOrdinalAs = "Categorical", raw_direction = c("higher", "lower"),
    PositiveLevel = lifecycle::deprecated(),
    OutcomeType = lifecycle::deprecated(),
    Verbose = lifecycle::deprecated(), id_var = NULL) {
  if (lifecycle::is_present(PositiveLevel)) {
    if (!missing(positive_level)) stop("Supply only one of PositiveLevel and positive_level.")
    lifecycle::deprecate_warn("23.0.0", "Biomarker_EvaluatePerformance(PositiveLevel)", "Biomarker_EvaluatePerformance(positive_level)")
    positive_level <- PositiveLevel
  }
  PositiveLevel <- positive_level
  if (lifecycle::is_present(OutcomeType)) {
    if (!missing(outcome_type)) stop("Supply only one of OutcomeType and outcome_type.")
    lifecycle::deprecate_warn("23.0.0", "Biomarker_EvaluatePerformance(OutcomeType)", "Biomarker_EvaluatePerformance(outcome_type)")
    outcome_type <- OutcomeType
  }
  OutcomeType <- outcome_type
  if (lifecycle::is_present(Verbose)) {
    if (!missing(verbose)) stop("Supply only one of Verbose and verbose.")
    lifecycle::deprecate_warn("23.0.0", "Biomarker_EvaluatePerformance(Verbose)", "Biomarker_EvaluatePerformance(verbose)")
    verbose <- Verbose
  }
  Verbose <- verbose
  raw_direction <- match.arg(raw_direction)
  TreatOrdinalAs <- match.arg(TreatOrdinalAs, c("Categorical", "Continuous"))
  .scidr_inference <- ScidrStartInference("Biomarker_EvaluatePerformance", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  OutcomeType <- match.arg(outcome_type); ThresholdMethod <- match.arg(ThresholdMethod); Validation <- match.arg(Validation)
  if(!is.data.frame(data) || !is.character(outcome_var) || length(outcome_var)!=1 || !is.character(biomarker_var) || length(biomarker_var)!=1) stop("data must be a data frame and outcome_var and biomarker_var must each be one character string.",call.=FALSE)
  .CheckModelRoles(outcome_var, biomarker_var, covariates, id_var)
  ids <- .ResamplingIDs(data, id_var)
  if (any(c(outcome_var, biomarker_var, covariates) %in% c(".scidr_row", ".scidr_y"))) {
    stop("Rename model variables that use the internal names .scidr_row or .scidr_y.")
  }
  CheckCount <- function(value, label, minimum) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < minimum || value != floor(value) || value > .Machine$integer.max) {
      stop(label, " must be an integer of at least ", minimum, ".")
    }
  }
  CheckCount(CalibrationGroups, "CalibrationGroups", 1)
  CheckCount(CIBootstrapR, "CIBootstrapR", 0)
  if (Validation == "cross_validation") CheckCount(CVFolds, "CVFolds", 1)
  if (Validation == "bootstrap") CheckCount(BootstrapR, "BootstrapR", 1)
  vars_model <- unique(c(outcome_var,biomarker_var,covariates)); missing_vars <- setdiff(vars_model,names(data)); if(length(missing_vars))stop("Required variables not found in data: ",paste(missing_vars,collapse=", "),call.=FALSE)
  if(!is.null(codebook) && (!is.data.frame(codebook)||!all(c("Variable","Label")%in%names(codebook))))stop("codebook must be a data frame with Variable and Label columns.",call.=FALSE)
  if(!is.numeric(CILevel)||length(CILevel)!=1||CILevel<=0||CILevel>=1)stop("CILevel must be between 0 and 1.",call.=FALSE)
  if(ThresholdMethod%in%c("sensitivity","specificity")&&(length(ThresholdValue)!=1||!is.numeric(ThresholdValue)||!is.finite(ThresholdValue)||ThresholdValue<=0||ThresholdValue>=1))stop("ThresholdValue must be between 0 and 1 for sensitivity or specificity.",call.=FALSE)
  if (ThresholdMethod == "custom") {
    if (is.null(RawThresholdValue) && is.null(ProbabilityThresholdValue)) stop("Supply a custom raw or probability threshold.")
    for (value in list(RawThresholdValue, ProbabilityThresholdValue)) {
      if (!is.null(value) && (!is.numeric(value) || length(value) != 1L || !is.finite(value))) stop("Supply a finite threshold.")
    }
    if (!is.null(ProbabilityThresholdValue) && (ProbabilityThresholdValue < 0 || ProbabilityThresholdValue > 1)) stop("Probability thresholds must be between 0 and 1.")
  }
  if (ThresholdMethod %in% c("sensitivity", "specificity")) {
    ProbabilityThresholdValue <- RawThresholdValue <- ThresholdValue
  }
  ScidrCheckPositiveLevels(PositiveLevel, outcome_var)
  if (TreatOrdinalAs == "Continuous") data <- .ScoreOrdinals(data, biomarker_var)
  if (OutcomeType == "continuous") data <- .ScoreOrdinals(data, outcome_var)
  df_analysis <- data[, vars_model, drop = FALSE]
  complete <- stats::complete.cases(df_analysis)
  for (column in df_analysis) if (is.numeric(column)) complete <- complete & is.finite(column)
  df_analysis <- df_analysis[complete, , drop = FALSE]
  df_analysis$.scidr_row <- which(complete)
  ids <- ids[complete]
  units <- .ResamplingUnits(ids, nrow(df_analysis))
  if (nrow(df_analysis) < 5L) {
    ScidrRecordInferenceFailure(outcome_var, biomarker_var, "Too few pairwise complete observations (N < 5).", nrow(df_analysis))
    return(ScidrEmptyLegacyInference("Biomarker_EvaluatePerformance"))
  }
  for(name in c(biomarker_var,covariates)) if(is.character(df_analysis[[name]])||is.logical(df_analysis[[name]]))df_analysis[[name]]<-factor(df_analysis[[name]])
  y_original <- df_analysis[[outcome_var]]; if(OutcomeType=="auto")OutcomeType<-if(is.numeric(y_original)&&length(unique(y_original))>2)"continuous" else "binary"; if(OutcomeType=="continuous"&&!is.numeric(y_original))stop("OutcomeType is continuous but outcome_var is not numeric.",call.=FALSE)
  binary <- OutcomeType=="binary"; positive_level <- NULL; negative_level <- NULL
  if(binary){ levels_outcome <- ScidrDiagnosticObservedLevels(y_original); if(length(levels_outcome)<2) { ScidrRecordInferenceFailure(outcome_var, biomarker_var, "Outcome has fewer than two observed levels.", nrow(df_analysis)); return(ScidrEmptyLegacyInference("Biomarker_EvaluatePerformance")) }; if(length(levels_outcome)!=2)stop("Binary outcomes must have exactly two observed levels.",call.=FALSE); positive_level <- if(is.null(PositiveLevel))levels_outcome[2] else as.character(PositiveLevel); if(!positive_level%in%levels_outcome)stop("PositiveLevel was not found among observed outcome levels: ",paste(levels_outcome,collapse=", "),call.=FALSE); negative_level<-setdiff(levels_outcome,positive_level); df_analysis$.scidr_y<-as.integer(as.character(y_original)==positive_level);if(Verbose)message(outcome_var,': treating "',positive_level,'" as the positive outcome level.') }
  biomarker_type <- if(is.numeric(df_analysis[[biomarker_var]]))"continuous" else "categorical"; if(biomarker_type=="categorical")df_analysis[[biomarker_var]]<-droplevels(factor(df_analysis[[biomarker_var]]));if(length(unique(df_analysis[[biomarker_var]]))<2) { ScidrRecordInferenceFailure(outcome_var, biomarker_var, "Biomarker has fewer than two observed values.", nrow(df_analysis)); return(ScidrEmptyLegacyInference("Biomarker_EvaluatePerformance")) }
  outcome_label <- .BiomarkerLabel(data,outcome_var,codebook,Relabel);biomarker_label <- .BiomarkerLabel(data,biomarker_var,codebook,Relabel); response <- if(binary)".scidr_y" else outcome_var
  formulas <- list(Biomarker=.BiomarkerFormula(response,biomarker_var),Covariates=if(length(covariates)).BiomarkerFormula(response,covariates)else NULL,Adjusted=.BiomarkerFormula(response,c(biomarker_var,covariates))); fits <- lapply(formulas,function(formula)if(is.null(formula))list(Model=NULL,Status="not_applicable",Note="No covariates supplied.")else .BiomarkerFit(formula,df_analysis,binary));if(!length(covariates))fits$Adjusted<-fits$Biomarker;models<-lapply(fits,`[[`,"Model");y<-if(binary)df_analysis$.scidr_y else df_analysis[[outcome_var]]
  PerformanceTable <- tibble::tibble(Model=c("Biomarker","Covariates","Adjusted"),Status=vapply(fits,`[[`,character(1),"Status"),Note=vapply(fits,`[[`,character(1),"Note"),AUC=NA_real_,AUC_Lower=NA_real_,AUC_Upper=NA_real_,Brier=NA_real_,Brier_Lower=NA_real_,Brier_Upper=NA_real_,CalibrationIntercept=NA_real_,CalibrationSlope=NA_real_,ObservedExpectedRatio=NA_real_,R2=NA_real_,AdjustedR2=NA_real_,R2_Lower=NA_real_,R2_Upper=NA_real_,RMSE=NA_real_,RMSE_Lower=NA_real_,RMSE_Upper=NA_real_,MAE=NA_real_,MAE_Lower=NA_real_,MAE_Upper=NA_real_,DeltaAUC_vs_Covariates=NA_real_,DeltaR2_vs_Covariates=NA_real_,N=nrow(df_analysis),NPositive=if(binary)sum(y)else NA_integer_,NNegative=if(binary)sum(!y)else NA_integer_,NMissing=sum(!complete),Prevalence=if(binary)mean(y)else NA_real_)
  predictions <- apparent <- list()
  for (name in names(models)) {
    model <- models[[name]]
    predictions[[name]] <- rep(NA_real_, length(y))
    if (is.null(model) || fits[[name]]$Status != "ok") next
    pred <- predictions[[name]] <- as.numeric(stats::predict(model, type = "response"))
    metrics <- apparent[[name]] <- .BiomarkerMetrics(y, pred, binary)
    row <- PerformanceTable$Model == name
    for (metric in names(metrics)) {
      PerformanceTable[[metric]][row] <- metrics[[metric]]
      bounds <- if (metric == "AUC" && !anyDuplicated(ids)) {
        roc <- pROC::roc(y, pred, levels = c(0, 1), direction = "<", quiet = TRUE)
        tryCatch(as.numeric(pROC::ci.auc(roc, conf.level = CILevel))[c(1, 3)],
          error = function(e) c(NA_real_, NA_real_))
      } else {
        .BiomarkerCI(y, pred, function(a, b) .BiomarkerMetrics(a, b, binary)[[metric]],
          CIBootstrapR, CILevel, seed, binary, units)
      }
      PerformanceTable[[paste0(metric, "_Lower")]][row] <- bounds[1]
      PerformanceTable[[paste0(metric, "_Upper")]][row] <- bounds[2]
    }
    if (binary) {
      lp <- stats::qlogis(pmin(pmax(pred, 1e-6), 1 - 1e-6))
      PerformanceTable$CalibrationIntercept[row] <- tryCatch(
        stats::coef(stats::glm(y ~ 1, family = stats::binomial(), offset = lp))[1],
        error = function(e) NA_real_)
      PerformanceTable$CalibrationSlope[row] <- tryCatch(
        stats::coef(stats::glm(y ~ lp, family = stats::binomial()))[2],
        error = function(e) NA_real_)
      PerformanceTable$ObservedExpectedRatio[row] <- mean(y) / mean(pred)
    } else {
      PerformanceTable$AdjustedR2[row] <- summary(model)$adj.r.squared
    }
  }
  if(length(covariates)){if(binary)PerformanceTable$DeltaAUC_vs_Covariates<-PerformanceTable$AUC-PerformanceTable$AUC[PerformanceTable$Model=="Covariates"]else PerformanceTable$DeltaR2_vs_Covariates<-PerformanceTable$R2-PerformanceTable$R2[PerformanceTable$Model=="Covariates"]}
  ThresholdTable<-tibble::tibble();RawBiomarkerThreshold<-NULL;ROCData<-tibble::tibble();CalibrationData<-tibble::tibble();MarginalPredictionData<-tibble::tibble();Plots<-list(ROC=NULL,Probability=NULL,Calibration=NULL,CalibrationGrouped=NULL,BiomarkerDistribution=NULL,PredictedObserved=NULL,BiomarkerRelationship=NULL,Residuals=NULL)
  if(binary){threshold_rows<-list();for(name in names(predictions))if(all(is.finite(predictions[[name]]))){result<-.BiomarkerThreshold(y,predictions[[name]],ThresholdMethod,ProbabilityThresholdValue,CILevel);if(!is.null(result))threshold_rows[[name]]<-dplyr::bind_cols(tibble::tibble(Source="Model probability",Model=name,Threshold=result$Threshold,ThresholdScale="Predicted probability",Direction=result$Direction),result$Metrics)};if(biomarker_type=="continuous"){result<-.BiomarkerThreshold(y,df_analysis[[biomarker_var]],ThresholdMethod,RawThresholdValue,CILevel,raw_direction);if(!is.null(result))RawBiomarkerThreshold<-dplyr::bind_cols(tibble::tibble(Source="Raw biomarker",Model="Biomarker",Threshold=result$Threshold,ThresholdScale=biomarker_label,Direction=result$Direction),result$Metrics)}else if(nlevels(df_analysis[[biomarker_var]])==2){level<-levels(df_analysis[[biomarker_var]])[2];RawBiomarkerThreshold<-dplyr::bind_cols(tibble::tibble(Source="Raw biomarker",Model="Biomarker",Threshold=NA_real_,ThresholdScale=paste0(biomarker_label," = ",level),Direction=paste0("Positive level: ",level)),.BiomarkerDiagnostic(y,df_analysis[[biomarker_var]]==level,CILevel))};ThresholdTable<-dplyr::bind_rows(c(threshold_rows,if(is.null(RawBiomarkerThreshold))list()else list(RawBiomarkerThreshold)))
    roc_rows<-lapply(names(predictions),function(name){if(!all(is.finite(predictions[[name]]))||length(unique(predictions[[name]]))<2)return(NULL);roc<-pROC::roc(y,predictions[[name]],levels=c(0,1),direction="<",quiet=TRUE);coords<-pROC::coords(roc,"all",ret=c("specificity","sensitivity","threshold"),transpose=FALSE);tibble::tibble(Model=name,Specificity=as.numeric(coords$specificity),Sensitivity=as.numeric(coords$sensitivity),Threshold=as.numeric(coords$threshold),FalsePositiveRate=1-as.numeric(coords$specificity))});ROCData<-dplyr::bind_rows(roc_rows);if(nrow(ROCData))Plots$ROC<-ggplot2::ggplot(ROCData,ggplot2::aes(.data$FalsePositiveRate,.data$Sensitivity,color=.data$Model))+ggplot2::geom_line()+ggplot2::geom_abline(intercept=0,slope=1,linetype=2)+ggplot2::coord_equal()+ggplot2::theme_minimal()+ggplot2::labs(x="1 - Specificity",y="Sensitivity",title=paste0("ROC curves for ",biomarker_label))
  }
  if (binary && fits$Adjusted$Status == "ok") {
    values<-if(biomarker_type=="continuous")seq(stats::quantile(df_analysis[[biomarker_var]],.02),stats::quantile(df_analysis[[biomarker_var]],.98),length.out=100)else levels(df_analysis[[biomarker_var]]);MarginalPredictionData<-dplyr::bind_rows(lapply(values,function(value){newdata<-df_analysis;newdata[[biomarker_var]]<-if(biomarker_type=="continuous")value else factor(value,levels=levels(df_analysis[[biomarker_var]]));tibble::tibble(BiomarkerValue=value,Probability=mean(stats::predict(models$Adjusted,newdata,type="response")))}));ProbabilityPlot<-ggplot2::ggplot(MarginalPredictionData,ggplot2::aes(.data$BiomarkerValue,.data$Probability));if(biomarker_type=="continuous")ProbabilityPlot<-ProbabilityPlot+ggplot2::geom_line()else ProbabilityPlot<-ProbabilityPlot+ggplot2::geom_point(size=3);Plots$Probability<-ProbabilityPlot+ggplot2::theme_minimal()+ggplot2::labs(x=biomarker_label,y=paste0("Adjusted probability of ",positive_level))
    CalibrationData <- .BiomarkerCalibration(y, predictions$Adjusted, CalibrationGroups)
    Plots$CalibrationGrouped <- ggplot2::ggplot(CalibrationData,
      ggplot2::aes(.data$MeanPredicted, .data$ObservedRate)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2) +
      ggplot2::geom_point() +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::theme_minimal() +
      ggplot2::labs(x = "Mean predicted probability", y = "Observed event rate",
        title = "Grouped calibration")
    if (nrow(CalibrationData) > 1L) {
      Plots$CalibrationGrouped <- Plots$CalibrationGrouped + ggplot2::geom_line()
    }
    df_Calibration <- tibble::tibble(Observed = y, Predicted = predictions$Adjusted)
    if (length(unique(signif(predictions$Adjusted, 14))) < 4L) {
      Plots$Calibration <- Plots$CalibrationGrouped
    } else {
      Plots$Calibration <- ggplot2::ggplot(df_Calibration,
        ggplot2::aes(.data$Predicted, .data$Observed)) +
        ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2) +
        ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = TRUE) +
        ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
        ggplot2::theme_minimal() +
        ggplot2::labs(x = "Predicted probability", y = "Observed probability",
          title = "Smooth calibration")
    }
  }
  if(!binary && fits$Adjusted$Status == "ok") { PlotData <- tibble::tibble(Observed = y, Fitted = predictions$Adjusted, Residual = stats::residuals(models$Adjusted), Biomarker = df_analysis[[biomarker_var]]); Plots$PredictedObserved <- ggplot2::ggplot(PlotData, ggplot2::aes(.data$Fitted, .data$Observed)) + ggplot2::geom_point(alpha = .7) + ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2) + ggplot2::theme_minimal() + ggplot2::labs(x = "Adjusted model prediction", y = outcome_label, title = "Predicted versus observed outcome"); Plots$Residuals <- ggplot2::ggplot(PlotData, ggplot2::aes(.data$Fitted, .data$Residual)) + ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_point(alpha = .7) + ggplot2::theme_minimal() + ggplot2::labs(x = "Fitted value", y = "Residual", title = "Adjusted model residuals"); if(biomarker_type == "continuous") Plots$BiomarkerRelationship <- ggplot2::ggplot(PlotData, ggplot2::aes(.data$Biomarker, .data$Observed)) + ggplot2::geom_point(alpha = .7) + ggplot2::geom_smooth(method = "loess", formula = y ~ x) + ggplot2::theme_minimal() + ggplot2::labs(x = biomarker_label, y = outcome_label) else Plots$BiomarkerRelationship <- ggplot2::ggplot(PlotData, ggplot2::aes(.data$Biomarker, .data$Observed)) + ggplot2::geom_boxplot() + ggplot2::theme_minimal() + ggplot2::labs(x = biomarker_label, y = outcome_label) }
  Predictions<-tibble::tibble(Row=df_analysis$.scidr_row,Observed=y,ObservedLevel=if(binary)as.character(y_original)else NA_character_,Biomarker=df_analysis[[biomarker_var]],BiomarkerPrediction=predictions$Biomarker,CovariatePrediction=predictions$Covariates,AdjustedPrediction=predictions$Adjusted);formulas_validation<-formulas[!vapply(formulas,is.null,logical(1))];if(!length(covariates))formulas_validation$Adjusted<-NULL;ValidationResult<-.BiomarkerValidation(df_analysis,formulas_validation,y,binary,Validation,CVFolds,BootstrapR,seed,apparent,fits,ids)
  Metadata<-list(InputRows=nrow(data), Participants=if (is.null(id_var)) NA_integer_ else length(unique(data[[id_var]])),
    IDVariable=id_var, NParticipants=if (is.null(ids)) NA_integer_ else length(units),
    ExcludedRows=which(!complete), OutcomeVariable=outcome_var,OutcomeLabel=outcome_label,OutcomeType=OutcomeType,PositiveLevel=positive_level,NegativeLevel=negative_level,BiomarkerVariable=biomarker_var,BiomarkerLabel=biomarker_label,BiomarkerType=biomarker_type,Covariates=covariates,Formulas=formulas,ThresholdMethod=ThresholdMethod,RawDirection=raw_direction,ValidationMethod=Validation,CILevel=CILevel,Prevalence=if(binary)mean(y)else NA_real_,N=nrow(df_analysis),NPositive=if(binary)sum(y)else NA_integer_,NNegative=if(binary)sum(!y)else NA_integer_,NMissing=sum(!complete),Relabeled=Relabel,ModelStatus=tibble::tibble(Model=names(fits),Status=vapply(fits,`[[`,character(1),"Status"),Note=vapply(fits,`[[`,character(1),"Note")),MarginalPredictionData=MarginalPredictionData)
  list(Models=models,PerformanceTable=PerformanceTable,RegressionTable=tibble::tibble(),ThresholdTable=ThresholdTable,RawBiomarkerThreshold=RawBiomarkerThreshold,Predictions=Predictions,ROCData=ROCData,CalibrationData=CalibrationData,Validation=ValidationResult$Table,ValidationPredictions=ValidationResult$Predictions,ValidationDetails=ValidationResult$Details,Plots=Plots,Metadata=Metadata)
}
