# Plot survival curves or hazard ratios

Plot a fitted
[`Survival_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Analyze.md)
result without refitting. Each step down represents an event. A tick
marks a time with one or more censored observations. Check
`fit$Results$AtRisk` before interpreting a late drop. A Cox forest plot
shows the hazard ratio and its 95% confidence interval.

## Usage

``` r
Survival_Plot(fit, conf_int = TRUE, censor = TRUE, show_log_rank = FALSE, ...)
```

## Arguments

- fit:

  Result of
  [`Survival_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Analyze.md).

- conf_int:

  Show pointwise 95% confidence bands for Kaplan-Meier curves.

- censor:

  Show censoring marks on the curves.

- show_log_rank:

  Display the previously calculated log-rank p-value.

- ...:

  Additional arguments for
  [`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)
  for Cox models.

## Value

A ggplot object. The time axis and group legend use the labels attached
to the data when the model was fit.

## See also

[`Survival_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Analyze.md),
[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)

## Examples

``` r
df_Lung <- survival::lung
df_Lung$event <- df_Lung$status == 2
df_Lung$sex <- factor(df_Lung$sex, levels = 1:2, labels = c("Male", "Female"))
attr(df_Lung$time, "label") <- "Follow-up (days)"
attr(df_Lung$sex, "label") <- "Sex"
km <- Survival_Analyze(df_Lung, "time", "event", method = "kaplan_meier",
  group_var = "sex", log_rank = TRUE)
Survival_Plot(km, show_log_rank = TRUE)
```
