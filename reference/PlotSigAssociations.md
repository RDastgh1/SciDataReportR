# Plot group differences selected from an ANOVA matrix

This wrapper for
[`ggstatsplot::ggbetweenstats()`](https://www.indrapatil.com/ggstatsplot/reference/ggbetweenstats.html)
plots the group comparisons that meet the p-value threshold in
[`PlotAnovaRelationshipsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAnovaRelationshipsMatrix.md).
Each plot shows the individual observations and distributions by group.

## Usage

``` r
PlotSigAssociations(
  data,
  AnovaMatrixObject,
  PVar = "PValue",
  Pthresh = 0.05,
  DataFrame = lifecycle::deprecated()
)
```

## Arguments

- data:

  The data frame used to create the ANOVA matrix.

- AnovaMatrixObject:

  The output of the PlotAnovaRelationshipsMatrix function.

- PVar:

  P-value column used to filter significance. Defaults to raw
  `"PValue"`; use `"PValueFDR"` for BH-adjusted selection.

- Pthresh:

  The significance threshold (default is 0.05).

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

## Value

A list of group comparison plots. Use `plots[[1]]` to view the first
plot when at least one comparison meets the threshold.

## Details

`PVar` determines which comparisons are plotted. The subtitle comes from
a new comparison of the observed values by group. If the matrix included
covariates or a multiple-comparison correction, use the matrix results
for the adjusted p-values.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

Patil I (2021). Visualizations with statistical details: The
'ggstatsplot' approach. Journal of Open Source Software, 6(61), 3167.
[doi:10.21105/joss.03167](https://doi.org/10.21105/joss.03167)

## See also

[`PlotAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAssociations.md),
[`PlotPartialRegressionScatter()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPartialRegressionScatter.md)

## Examples

``` r
# \donttest{
# Build an ANOVA relationships matrix, then plot the significant pairs
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
av <- PlotAnovaRelationshipsMatrix(
  df_All,
  CatVars = c("Diagnosis", "sex"),
  ContVars = c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                    "Adiponectin", "Leptin", "Fibrinogen", "MMP7")
)

plots <- PlotSigAssociations(df_All, av, PVar = "PValueFDR")

# Display the first significant-association plot
if (length(plots)) plots[[1]]

# }
```
