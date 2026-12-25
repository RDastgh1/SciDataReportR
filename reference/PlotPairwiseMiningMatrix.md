# Plot non-directional mixed-type pairwise mining matrices

Screen continuous and categorical variables against a referent group.
Color shows magnitude. The continuous panel uses absolute differences on
the referent scale. The categorical panel uses Cramér’s V. Covariates
apply only to continuous comparisons. For these models, `N` counts all
observations used in the fit. `NGroup` and `NReferent` count the two
groups in each contrast after excluding missing outcomes and covariates.

## Usage

``` r
PlotPairwiseMiningMatrix(
  data,
  group_var,
  variables,
  Referent,
  covariates = NULL,
  adjust_scope = c("per_group", "per_variable", "matrix", "none"),
  adjust_method = c("fdr", "bonferroni", "holm", "none"),
  star_p = c("raw", "adjusted", "none"),
  adjusted_outline = FALSE,
  adjusted_significance_threshold = 0.05,
  adjusted_outline_color = "black",
  adjusted_outline_linewidth = 1,
  variable_metadata = NULL,
  max_levels = 30,
  continuous_fill_limits = NULL,
  categorical_fill_limits = NULL,
  x_axis_text_angle = 0,
  row_label_width = 58,
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  p_adjust_method = lifecycle::deprecated(),
  continuity_correction = TRUE,
  CatMethod = c("auto", "chisq", "fisher"),
  fisher_seed = 1L
)
```

## Arguments

- data:

  A data frame with labelled variables.

- group_var:

  Character scalar naming the grouping variable.

- variables:

  Character vector of continuous or categorical variables.

- Referent:

  Character scalar naming the referent level of `group_var`.

- covariates:

  Optional character vector of covariates. Continuous contrasts use
  these covariates; Cramer's V screening remains unadjusted.

- adjust_scope:

  Multiple-comparison correction scope: `"per_group"`, `"per_variable"`,
  `"matrix"`, or `"none"`.

- adjust_method:

  Method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html).

- star_p:

  Defaults to `"raw"` even though the default adjustment method is
  `"fdr"`. Choose `"adjusted"` for corrected stars or `"none"` to hide
  stars. Omit `PVar` when hiding stars because an explicit `PVar`
  overrides `star_p` here.

- adjusted_outline:

  Logical; outline cells significant after adjustment.

- adjusted_significance_threshold:

  Threshold for adjusted-significant outlines.

- adjusted_outline_color, adjusted_outline_linewidth:

  Appearance of the adjusted-significant outline.

- variable_metadata:

  Optional data frame with `Variable` and optional `AnchorN`,
  `AlignedN`, `FilledPrior`, `FilledFuture`, and `TimeExtended`.

- max_levels:

  Maximum categorical levels allowed for one variable.

- continuous_fill_limits, categorical_fill_limits:

  Optional non-negative plotting limits for the continuous and
  categorical magnitude matrices.

- x_axis_text_angle:

  Numeric angle for phenotype labels.

- row_label_width:

  Approximate character width used to wrap row labels.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  Choose `"PValue"` for raw values, `"PValueFDR"` for BH, or
  `"AdjustedPValue"` for the method selected by `adjust_method`. Without
  an explicit `PVar`, `star_p` selects the source.

- TreatOrdinalAs:

  Use ordered groups by default or `"Continuous"` to analyze level
  ranks.

- p_adjust_method:

  Deprecated. Use `adjust_method`.

- continuity_correction:

  Apply Yates' correction to two-by-two chi-squared p-values (default
  `TRUE`). This does not affect Cramer's V or Fisher's exact test. Use
  the same setting when comparing functions.

- CatMethod:

  Use `"auto"` to select Fisher's test if any expected count is below
  five and Pearson's chi-squared test otherwise. Use `"fisher"` or
  `"chisq"` to choose the test. Fisher's test is exact for two-by-two
  tables and uses 10,000 simulations for larger tables.

- fisher_seed:

  Local seed for simulated Fisher tests. Use `NULL` to use the current
  random number stream.

## Value

An object of class `"SciDataReportRPairwiseMiningMatrix"` with `Plots`,
`Results`, `ContinuousAudit`, `CategoryLevelResults`, `Settings`,
`Models`, and `Warnings`. `Plots$Continuous` displays absolute
referent-SD mean differences and `Plots$Categorical` displays pairwise
Cramer's V. Both use an independent pale-gray-to-navy magnitude scale.

## Details

The required Referent determines the phenotype comparison columns.
Continuous cells are absolute `Group - Referent` contrasts in
reference-SD units. Categorical cells are pairwise Cramer's V values
from contingency tables, one row per variable. Check `Test` and
`MinExpected` in `Results` for each comparison. Cramer's V uses the
uncorrected Pearson statistic. For a two-by-two chi-squared test, the
p-value uses Yates' continuity correction by default. Each panel has its
own legend because the units differ.

Categorical input safeguards apply to `group_var`. Numeric columns are
converted locally to factors, with a warning, only when all observed
values are finite whole-number codes and there are at most 10 distinct
non-missing values. Other numeric inputs error: explicitly convert the
column to a factor first if categorical treatment is intended (for
example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values
alone do not establish categorical meaning. Factors, character columns,
and logical columns are accepted; more than 10 observed categories warn
and continue. Entirely missing columns produce unavailable statistical
requests; unsupported types error. Caller data are unchanged, and
existing restrictions on the required number of groups still apply.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Reading the plot

- **Rows** show measurements or individual category levels.

- **Columns** show groups compared with `Referent`.

- **Color** shows effect magnitude. The same color can represent
  differences in either direction.

- **Shape and size** are fixed for the tiles. Stars and optional
  outlines indicate significance.

- **Missing cells**. Check group counts and missing values when a
  contrast cannot be estimated.

## References

Model contrasts use
[`emmeans::contrast()`](https://rvlenth.github.io/emmeans/reference/contrast.html).

Lenth R, Piaskowski J (2026). emmeans: Estimated Marginal Means, aka
Least-Squares Means. R package version 2.0.3.
[doi:10.32614/CRAN.package.emmeans](https://doi.org/10.32614/CRAN.package.emmeans)

## See also

[`MakePairwiseHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/MakePairwiseHeatmap.md),
[`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
table(df_All$Genotype)
#> 
#> E2E2 E2E3 E2E4 E3E3 E3E4 E4E4 
#>    2   37    8  167  106   13 
# Only two participants have E2E2.
df_Genotypes <- dplyr::filter(df_All, Genotype != "E2E2")
vars_Biomarkers <- c("Apolipoprotein_E", "Ab_42", "tau", "p_tau")
screen <- PlotPairwiseMiningMatrix(
  df_Genotypes, group_var = "Genotype", variables = c(vars_Biomarkers, "sex"),
  Referent = "E3E3", adjust_scope = "matrix", star_p = "adjusted"
)
screen$Plots$Continuous

screen$Plots$Categorical

# Check the counts before interpreting chi-square tests for small groups.
table(df_Genotypes$Genotype, df_Genotypes$sex)
#>       
#>        Female Male
#>   E2E2      0    0
#>   E2E3     22   15
#>   E2E4      4    4
#>   E3E3    100   67
#>   E3E4     70   36
#>   E4E4      8    5
```
