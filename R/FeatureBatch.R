#' Connect features to typed evidence in a two-column plot
#'
#' @description Show which pathways, modules or other terms are linked to each feature. A
#' line indicates membership in a set.
#'
#' @param data Long data frame of memberships. Duplicate links count once.
#' @param feature_var,term_var,type_var Names of feature, term and evidence type columns.
#' @param codebook Optional feature codebook with Variable and Label.
#' @param variables Optional ordered subset of feature names.
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A list containing Plot, Links, Summary and Unmatched. No evidence
#' weights or biological significance thresholds are assigned.
#' @export
#' @seealso [CreateFeatureEvidenceObj()],
#'   [FeatureSet_AnnotateSignatures()]
#' @examples
#' df_Links <- data.frame(Variable = c("IL6", "CRP", "IL6"),
#'   Term = c("Inflammation", "Inflammation", "Module 1"),
#'   Type = c("Pathway", "Pathway", "Module"))
#' fit <- PlotFeatureEvidence(df_Links, "Variable", "Term", "Type")
#' fit$Plot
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
  plot$layers[[1]]$mapping$text <- ggplot2::aes(text = FormatPlotTooltip(
    Feature = .data$Label, Term = .data$Term, Evidence = .data$Type))$text
  list(Plot=plot,Links=df_links,Summary=table(df_links$Feature,df_links$Type),Unmatched=setdiff(variables,vars_used))
}
