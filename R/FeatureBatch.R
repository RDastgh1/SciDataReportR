#' Fit parallel univariate linear models by missingness pattern
#'
#' Estimates a separate slope for each numeric feature using model-complete
#' observations. The QR decomposition is shared only among identical samples.
#' Intervals are pointwise. Adjusted probabilities use the successful fits.
#' @param features Numeric matrix or data frame with named columns.
#' @param outcome Numeric response vector in the same row order.
#' @param design Numeric adjustment matrix including the intercept. Defaults to an intercept.
#' @param rows Logical inclusion mask applied before complete-case selection.
#' @param Standardization Standardize predictors only, both predictors and outcome, or neither.
#' @param adjust_method Multiple testing method passed to stats::p.adjust.
#' @return A table of coefficients, standard errors, 95 percent intervals, sample
#' counts, significance, scaling and failure status in input column order.
#' @examples
#' FitFeatureRegressions(iris[1:3], iris$Petal.Width)
#' @export
FitFeatureRegressions <- function(features, outcome, design = NULL, rows = NULL,
                                  Standardization = c("predictor","both","none"), adjust_method = "BH") {
  mode <- match.arg(Standardization)
  x <- as.matrix(features)
  n <- nrow(x)
  if (is.null(design)) design <- matrix(1, n, 1)
  design <- as.matrix(design)
  if (is.null(rows)) rows <- rep(TRUE,n)
  if (!n || !ncol(x) || !is.numeric(x) || is.null(colnames(x)) || anyNA(colnames(x)) ||
      any(!nzchar(colnames(x))) || anyDuplicated(colnames(x)) || !is.numeric(outcome) ||
      !is.null(dim(outcome)) || length(outcome)!=n || !is.numeric(design) ||
      nrow(design)!=n || !ncol(design) || !is.logical(rows) || length(rows)!=n || anyNA(rows)) {
    stop("Use named numeric features, a conformable numeric outcome and design, and a logical row mask.")
  }
  valid <- rows & is.finite(outcome) & rowSums(!is.finite(design))==0
  if (any(valid) && !any(colSums(design[valid,,drop=FALSE]!=1)==0)) stop("Include an intercept in design.")
  mask <- is.finite(x) & valid
  groups <- split(seq_len(ncol(x)), apply(mask,2,function(v) paste(which(!v),collapse=",")))
  df_out <- tibble::tibble(Variable = colnames(x), N = as.integer(colSums(mask)),
    Estimate = NA_real_, StdError = NA_real_, ConfLow = NA_real_, ConfHigh = NA_real_,
    PValue = NA_real_, PValueFDR = NA_real_, PredictorSD = NA_real_, OutcomeSD = NA_real_,
    Standardization = mode, Status = "Insufficient observations")
  for (j in groups) {
    ok <- mask[,j[1]]
    if (sum(ok)<3) next
    q <- qr(design[ok,,drop=FALSE])
    df <- sum(ok)-q$rank-1
    if (df<1) next
    y <- outcome[ok]
    block <- x[ok,j,drop=FALSE]
    sx <- apply(block,2,stats::sd)
    sy <- stats::sd(y)
    df_out$PredictorSD[j] <- sx
    df_out$OutcomeSD[j] <- sy
    df_out$Status[j] <- "Constant or aliased"
    if (!is.finite(sy) || sy==0) next
    use <- which(is.finite(sx) & sx>0)
    if (!length(use)) next
    block <- block[,use,drop=FALSE]
    j <- j[use]
    if (mode!="none") block <- scale(block)
    if (mode=="both") y <- as.numeric(scale(y))
    v <- qr.resid(q,y)
    r <- qr.resid(q,block)
    ss <- colSums(r^2)
    use <- which(ss > .Machine$double.eps*colSums(scale(block,scale=FALSE)^2))
    if (!length(use)) next
    j <- j[use]
    ss <- ss[use]
    r <- r[,use,drop=FALSE]
    beta <- drop(crossprod(v,r))/ss
    se <- sqrt(colSums((v-sweep(r,2,beta,"*"))^2)/df/ss)
    df_out$Estimate[j] <- beta
    df_out$StdError[j] <- se
    df_out$ConfLow[j] <- beta-stats::qt(.975,df)*se
    df_out$ConfHigh[j] <- beta+stats::qt(.975,df)*se
    df_out$PValue[j] <- 2*stats::pt(-abs(beta/se),df)
    df_out$Status[j] <- ifelse(is.finite(df_out$PValue[j]),"ok","Undefined inference")
  }
  tested <- is.finite(df_out$PValue)
  df_out$PValueFDR[tested] <- stats::p.adjust(df_out$PValue[tested],adjust_method)
  df_out
}

#' Connect features to typed evidence in a two-column plot
#'
#' @param data Long data frame of memberships. Duplicate links count once.
#' @param feature_var,term_var,type_var Names of feature, term and evidence type columns.
#' @param codebook Optional feature codebook with Variable and Label.
#' @param variables Optional ordered subset of feature names.
#' @return A list containing Plot, Links, Summary and Unmatched. No evidence
#' weights or biological significance thresholds are assigned.
#' @export
PlotFeatureEvidence <- function(data,feature_var,term_var,type_var,codebook=NULL,variables=NULL) {
  cols <- c(feature_var,term_var,type_var)
  if (!is.data.frame(data) || length(cols)!=3 || anyDuplicated(cols) || !all(cols %in% names(data))) stop("Supply three distinct evidence columns.")
  df_links <- unique(data.frame(Feature=as.character(data[[feature_var]]),Term=as.character(data[[term_var]]),Type=as.character(data[[type_var]])))
  if (anyNA(df_links) || any(!nzchar(trimws(as.matrix(df_links))))) stop("Missing evidence keys.")
  if (is.null(variables)) variables <- unique(df_links$Feature)
  df_links <- df_links[df_links$Feature %in% variables,,drop=FALSE]
  if (!nrow(df_links)) stop("No matching evidence.")
  vars_used <- intersect(variables,df_links$Feature)
  df_links$i <- match(df_links$Feature,vars_used)
  df_links$j <- match(df_links$Term,unique(df_links$Term))*length(vars_used)/length(unique(df_links$Term))
  df_links$Label <- vapply(df_links$Feature,FeatureDisplayLabel,character(1),data=list(),codebook=codebook)
  plot <- ggplot2::ggplot(df_links) +
    ggplot2::geom_segment(ggplot2::aes(x=0,xend=1,y=.data$i,yend=.data$j,color=.data$Type),alpha=.55) +
    ggplot2::geom_text(data=df_links[!duplicated(df_links$Feature),],ggplot2::aes(x=-.02,y=.data$i,label=.data$Label),hjust=1,size=3) +
    ggplot2::geom_text(data=df_links[!duplicated(df_links$Term),],ggplot2::aes(x=1.02,y=.data$j,label=.data$Term),hjust=0,size=3) +
    ggplot2::coord_cartesian(xlim=c(-.58,2.7),clip="off") + ggplot2::theme_void() +
    ggplot2::theme(legend.position="bottom") + ggplot2::labs(color=NULL)
  list(Plot=plot,Links=df_links,Summary=table(df_links$Feature,df_links$Type),Unmatched=setdiff(variables,vars_used))
}
