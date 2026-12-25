# Annotate correlation and biomarker heatmaps

Add correlation coefficients, differences between correlations or
biomarker performance measures to a heatmap.

## Usage

``` r
add_r_and_stars(
  res,
  star_from = c("existing", "raw", "fdr", "P", "P_adj", "column"),
  star_col = NULL,
  r_var = "R",
  r_digits = 2,
  r_size = 3,
  r_color = "black",
  r_nudge_y = -0.28,
  star_size = 6,
  star_color = "black",
  star_nudge_y = 0.15,
  remove_existing_stars = TRUE,
  IncludeTrendSymbol = FALSE,
  p_breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  p_labels = c("***", "**", "*", "")
)

add_delta_r_and_stars(
  res,
  star_from = c("fdr", "raw"),
  delta_digits = 2,
  delta_size = 3,
  star_size = 5,
  delta_color = "black",
  star_color = "black",
  delta_nudge_y = -0.18,
  star_nudge_y = 0.2,
  remove_existing_stars = TRUE,
  IncludeTrendSymbol = FALSE
)

add_biomarker_values(
  plot,
  value_var = "HeatmapValue",
  digits = 2,
  size = 3,
  color = "black"
)
```

## Arguments

- res:

  For `add_r_and_stars()`, the result of
  [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md).
  For `add_delta_r_and_stars()`, the result of
  [`PlotCorrelationComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationComparisons.md).

- star_from:

  Use `"raw"` or `"fdr"` to select the source of the stars.
  `add_delta_r_and_stars()` defaults to `"fdr"`. See Details for the
  additional options in `add_r_and_stars()`.

- star_col:

  Column containing the symbols for `star_from = "column"`.

- r_var:

  Column containing correlation coefficients.

- r_digits, delta_digits:

  Decimal places for correlations or differences.

- r_size, delta_size, star_size:

  Text sizes for correlations, differences and stars.

- r_color, delta_color, star_color:

  Text colors for correlations, differences and stars.

- r_nudge_y, delta_nudge_y, star_nudge_y:

  Vertical offsets for the labels.

- remove_existing_stars:

  Remove the previous star layer before adding labels.

- IncludeTrendSymbol:

  Add a plus sign for `0.05 < p <= 0.10` when computing symbols with the
  default cutoffs.

- p_breaks, p_labels:

  Cutoffs and symbols for computing stars from p-values.

- plot:

  The heatmap in `screen$Plots$Heatmap` from
  [`Biomarker_ScreenPerformance()`](https://rdastgh1.github.io/SciDataReportR/reference/Biomarker_ScreenPerformance.md).

- value_var:

  Column in `plot$data` containing the biomarker measure to display.

- digits, size, color:

  Decimal places, text size and color for biomarker labels.

## Value

A ggplot with the selected labels.

## Details

`add_r_and_stars()` defaults to `"existing"` and checks the adjusted
plot first. `"raw"` and `"fdr"` reuse the corresponding star columns
when available. To recalculate stars, use `"P"` for raw p-values or
`"P_adj"` for adjusted p-values. Use `"column"` for a custom set of
symbols.

`add_delta_r_and_stars()` shows the comparison group correlation minus
the reference group correlation. The stars refer to the test of that
difference.

## See also

[`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md),
[`PlotCorrelationComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationComparisons.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("AXL", "Adiponectin")
correlations <- PlotCorrelationsHeatmap(df_All, predictor_vars = vars_Biomarkers)
add_r_and_stars(correlations, star_from = "fdr")


comparison <- PlotCorrelationComparisons(
  df_All, predictor_vars = "AXL", outcome_vars = "Adiponectin",
  group_var = "Diagnosis", reference_group = "Control",
  comparison_group = "Impaired"
)
#> Comparing Impaired to Control: DeltaR = r(Impaired) - r(Control).
add_delta_r_and_stars(comparison)


screen <- Biomarker_ScreenPerformance(
  df_All, outcome_vars = "Diagnosis", biomarker_vars = vars_Biomarkers,
  covariates = "age", positive_level = "Impaired"
)
#> Diagnosis: treating "Impaired" as the positive outcome level.
add_biomarker_values(screen$Plots$Heatmap)
```
