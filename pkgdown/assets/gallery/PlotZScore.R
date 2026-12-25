library(SciDataReportR)
library(dplyr)
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- SampleVariableTypes %>%
  filter(Category == "Lab Measures") %>%
  arrange(Subcategory, Label) %>%
  pull(Variable)

stopifnot(!anyDuplicated(vars_Biomarkers),
          all(vars_Biomarkers %in% names(df_All)))
p_Zscore <- PlotZScore(
  df_All, TargetVar = "Diagnosis", variables = vars_Biomarkers,
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory",
  RemoveXAxisLabels = TRUE, sort = FALSE, SigFDR_YCoord = 1.75
) +
  ggplot2::labs(shape = "Diagnosis") +
  ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
p_Zscore
ProfileLegend <-
function (widget)
{
    shown <- character()
    for (i in seq_along(widget$x$data)) {
        trace <- widget$x$data[[i]]
        if (identical(trace$mode, "lines"))
            trace$hoverinfo <- "skip"
        if (nzchar(trace$name)) {
            category <- sub("^\\((.*),[^,]+\\)$", "\\1", trace$name)
            trace$name <- trace$legendgroup <- category
            trace$showlegend <- identical(trace$mode, "markers") &&
                !category %in% shown
            if (trace$showlegend)
                shown <- c(shown, category)
        }
        widget$x$data[[i]] <- trace
    }
    widget$x$layout$xaxis$showticklabels <- FALSE
    widget$x$layout$hovermode <- "closest"
    widget$x$layout$legend <- list(font = list(size = 12))
    widget
}
if (interactive()) {
  ProfileLegend(plotly::ggplotly(p_Zscore, tooltip = "text"))
}
