# Plot the association between two variables

`PlotAssociations()` is a wrapper for three functions in the
`ggstatsplot` package. It chooses the plot and statistical test based on
the types of variables you select.

## Usage

``` r
PlotAssociations(
  data,
  Var1,
  Var2,
  Ordinal = NULL,
  IncludeTrendSymbol = FALSE,
  DataFrame = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  CatMethod = c("auto", "chisq", "fisher"),
  fisher_seed = 1L,
  ShowBarTests = FALSE
)
```

## Arguments

- data:

  A data frame with one row per observation.

- Var1, Var2:

  Column names supplied as strings.

- Ordinal:

  Older option for ordered factors. `TRUE` treats them as groups.
  `FALSE` excludes them and cannot be used if either variable is
  ordered.

- IncludeTrendSymbol:

  Add a plus sign when the overall p-value is above 0.05 and at most
  0.10.

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- TreatOrdinalAs:

  Use `"Categorical"` for ordered groups (default) or `"Continuous"` for
  their level ranks. Supply only one ordinal option.

- CatMethod:

  Use `"auto"` to select Fisher's test if any expected count is below
  five and Pearson's chi-squared test otherwise. Use `"fisher"` or
  `"chisq"` to choose the test. Fisher's test is exact for two-by-two
  tables and uses 10,000 simulations for larger tables.

- fisher_seed:

  Local seed for simulated Fisher tests. Use `NULL` to use the current
  random number stream.

- ShowBarTests:

  Show tests of equal proportions within each bar.

## Value

A ggplot. Use `plot$Results` to extract the statistical result and
`plot$Metadata` to review the analysis settings. For two categorical
variables, `Test` identifies the overall test, `MinExpected` is the
smallest expected count and `Estimate` is Cramer's V. The chi-squared
test uses no continuity correction.

## Details

- **Two continuous variables**.
  [`ggstatsplot::ggscatterstats()`](https://www.indrapatil.com/ggstatsplot/reference/ggscatterstats.html)
  plots `Var1` on the x-axis and `Var2` on the y-axis. The subtitle
  reports the Pearson correlation.

- **Two categorical variables**.
  [`ggstatsplot::ggbarstats()`](https://www.indrapatil.com/ggstatsplot/reference/ggbarstats.html)
  shows the distribution of `Var1` within each level of `Var2`. Each bar
  adds up to 100%. The subtitle tests whether the two variables are
  associated. For example, it compares diagnosis across all genotypes.
  Optional tests above the bars compare proportions within each genotype
  with equal proportions. These answer a different question.

- **One categorical and one continuous variable**.
  [`ggstatsplot::ggbetweenstats()`](https://www.indrapatil.com/ggstatsplot/reference/ggbetweenstats.html)
  plots the individual observations, boxplots and distributions by
  group. The categorical variable is always on the x-axis. The subtitle
  reports Welch's t-test for two groups or Welch's ANOVA for more than
  two groups.

Use
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
to attach codebook labels and convert numeric group codes to factors.
Without a label, the plot uses the column name. For two categorical
variables, missing values are included as a separate level when present.
The continuous and mixed plots use complete pairs.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

Patil I (2021). Visualizations with statistical details: The
'ggstatsplot' approach. Journal of Open Source Software, 6(61), 3167.
[doi:10.21105/joss.03167](https://doi.org/10.21105/joss.03167)

## See also

[`PlotSigAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSigAssociations.md),
[`PlotPartialRegressionScatter()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPartialRegressionScatter.md),
[`PlotBlandAltman()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBlandAltman.md),
[`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

# Percentage of participants in each diagnostic group by APOE genotype
PlotAssociations(df_All, "Diagnosis", "Genotype")


# Two continuous variables (scatter plot with correlation)
association <- PlotAssociations(df_All, "age", "AXL")
association

association$Results
#> # A tibble: 1 × 32
#>   parameter1 parameter2 effectsize        estimate conf.level conf.low conf.high
#>   <chr>      <chr>      <chr>                <dbl>      <dbl>    <dbl>     <dbl>
#> 1 age        AXL        Pearson correlat…   0.0958       0.95  -0.0137     0.203
#> # ℹ 25 more variables: statistic <dbl>, df.error <int>, p.value <dbl>,
#> #   method <chr>, n.obs <int>, conf.method <chr>, expression <list>,
#> #   Outcome <chr>, Predictor <chr>, Group <chr>, Term <chr>, Estimate <dbl>,
#> #   ConfLow <dbl>, ConfHigh <dbl>, PValue <dbl>, N <dbl>, PValueFDR <dbl>,
#> #   OutcomeLabel <chr>, PredictorLabel <chr>, TermLabel <chr>,
#> #   EffectType <chr>, ReferenceValue <dbl>, Status <chr>, Reason <chr>,
#> #   Significant <lgl>

# One continuous and one categorical variable (box/violin plot)
PlotAssociations(df_All, "Diagnosis", "AXL")
```
