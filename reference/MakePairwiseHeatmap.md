# Make a pairwise referent heatmap

Compare each group with a named referent for continuous outcomes.
Positive values mean the comparison group has a higher mean. Color shows
the difference in referent SD or MAD units. Tests use the original
analysis scale.

## Usage

``` r
MakePairwiseHeatmap(
  data,
  group_var,
  variables,
  Referent,
  covariates = NULL,
  Parametric = TRUE,
  alternative = c("two.sided", "greater", "less"),
  adjust_scope = c("per_variable", "per_group", "matrix", "none"),
  adjust_method = c("none", "bonferroni", "fdr", "holm"),
  star_p = c("adjusted", "raw", "none"),
  adjusted_outline = FALSE,
  adjusted_significance_threshold = 0.05,
  adjusted_outline_color = "black",
  adjusted_outline_linewidth = 1,
  low_color = "#52BCA3FF",
  mid_color = "white",
  high_color = "#E58606FF",
  fill_midpoint = 0,
  fill_limits = NULL,
  fill_oob = scales::squish,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_caption = FALSE,
  x_axis_text_angle = 0,
  return_models = FALSE,
  star_color = "black",
  star_size = 4,
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  ancova_method = c("HC3", "classical", "HC3_residual"),
  diagnostics = TRUE,
  log_vars = NULL,
  id_var = NULL,
  continuous_vars = NULL,
  p_adjust_method = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame.

- group_var:

  Character scalar naming the grouping variable.

- variables:

  Character vector of continuous outcome variables. Ordered factors
  selected here use level ranks (1, 2, 3, ...).

- Referent:

  Character scalar naming the referent level of `group_var`.

- covariates:

  Optional character vector of covariates.

- Parametric:

  Use Welch tests and Z-score colors when TRUE, or Wilcoxon rank-sum
  tests and M-score colors when FALSE. With covariates this selects only
  the color scale. Use `ancova_method` for inference.

- alternative:

  For two groups, `"greater"` tests the second factor level against the
  first regardless of which group is displayed as the referent. With
  more groups, contrasts remain two-sided.

- adjust_scope:

  Multiple-comparison correction scope. `"per_group"` adjusts across
  variables within each group-vs-referent contrast; `"per_variable"`
  adjusts across group contrasts within each variable; `"matrix"`
  adjusts across all displayed cells; `"none"` applies no correction.

- adjust_method:

  Method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). The
  default `"none"` leaves p-values uncorrected. Scope alone does not
  enable correction.

- star_p:

  By default, stars use `AdjustedPValue`. With `adjust_method = "none"`
  this equals the raw p-value. For BH across biomarkers within each
  group comparison, set `adjust_method = "fdr"` and
  `adjust_scope = "per_group"`. Use `star_p = "none"` to hide stars.

- adjusted_outline:

  Logical; outline cells significant after adjustment.

- adjusted_significance_threshold:

  Threshold for adjusted-significant outlines. Defaults to `Pthresh`
  unless set separately.

- adjusted_outline_color, adjusted_outline_linewidth:

  Appearance of the adjusted-significant outline.

- low_color, mid_color, high_color:

  Diverging heatmap colors.

- fill_midpoint:

  Numeric midpoint for the fill scale.

- fill_limits:

  Optional numeric vector of length 2. If `NULL`, symmetric limits are
  computed from the observed estimated mean differences.

- fill_oob:

  Out-of-bounds handler for the fill scale.

- cluster_rows, cluster_columns:

  Logical; optionally cluster rows or columns based on estimated mean
  differences.

- show_caption:

  Logical; add an explanatory caption to the plot.

- x_axis_text_angle:

  Numeric angle for x-axis labels. Defaults to `0`.

- return_models:

  Include analysis-scale linear models for adjusted comparisons.
  Unadjusted two-sample tests do not fit a linear model.

- star_color, star_size:

  Appearance of p-value stars.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  Choose `"PValue"` for raw main tests or `"PValueFDR"` for
  Benjamini–Hochberg (BH) adjustment across testable outcomes.
  `addQ = TRUE` displays the q-value column. `PairwiseMethod` controls
  comparisons within each outcome separately.

- ancova_method:

  Adjusted continuous inference. Use `"HC3"` for robust inference with
  small-sample contrast degrees of freedom, `"classical"` for ordinary
  Type II ANCOVA, or `"HC3_residual"` for the previous HC3 tests
  (residual degrees of freedom for two-sided tests and normal one-sided
  tests).

- diagnostics:

  Include group-level `Diagnostics` and flag concerns in analysis notes.
  Flags include fewer than 10 complete observations, 20% exclusions or a
  10 percentage point gap, a twofold SD ratio, absolute standardized
  third moment of at least 1.5, observations beyond three IQRs from
  either quartile, observed or expected cells below five, and group
  indicator R-squared of at least 0.9 on the covariates. These are
  screening heuristics. SD and skew describe observed outcomes among
  complete cases.

- log_vars:

  Optional names of strictly positive continuous outcomes. Use their
  natural logs throughout summaries, diagnostics, tests and effect
  sizes. This changes the estimand. Choose the scale before looking at
  results. Nonpositive or infinite values cause an error. Missing values
  stay missing.

- id_var:

  Optional participant ID column name. Rejects missing or repeated IDs
  when supplied.

- continuous_vars:

  Optional names of numeric outcomes to treat as continuous even when
  only two distinct values are observed.

- p_adjust_method:

  Deprecated. Use `adjust_method`.

## Value

Use `$Plot` for the heatmap and `$Results` for individual contrasts.
`AnalysisDifference` is in analysis units and `Estimate` is in referent
units. Check `$ScalingParameters`, `$Diagnostics` when enabled, and
`$Warnings` for unavailable cells. The object also includes `$Settings`,
`$AxisOrder`, `$Models` and `$Metadata`.

## Details

Each contrast is comparison group minus referent. Without covariates,
only those two groups contribute observations. Adjusted comparisons use
a common complete-case model per outcome across groups. The default HC3
tests use approximate Satterthwaite degrees of freedom.

`AnalysisDifference` is the mean difference on the analysis scale.
`Estimate`, `EstimatedMeanDifference`, standard errors and two-sided 95%
intervals use the referent scale. For rank tests the displayed
difference is descriptive and no mean-difference standard error or
interval is given. Scaling uses observed referent values before
covariate filtering. A zero or unavailable scale produces failed cells
with zero fitted observations.

By default stars use raw p-values and `AdjustedPValue` equals `PValue`.
Set `adjust_method = "bonferroni"` to match the default table correction
within each outcome. `PValueFDR` always gives BH within the requested
scope (matrix if scope is none). For the previous correction and
annotation settings use
`adjust_scope = "per_group", adjust_method = "fdr", star_p = "raw"`.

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

## Comparing groups

Each column compares one group with the referent. `cluster_rows` changes
the order of the variables. To compare results with
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md),
use the same outcomes, reference group, covariates, analysis scale, test
and adjustment method. Set `adjust_scope = "per_variable"` to adjust
within each outcome.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## Reading the plot

- **Rows** show measurements.

- **Columns** show groups compared with `Referent`.

- **Color** shows the signed difference on the reference group scale.

- **Shape and size** are fixed for the tiles. Read the significance
  symbols separately from the direction of the difference.

- **Missing cells**. A contrast requires data from both groups and a
  usable reference scale.

## References

Adjusted contrasts use `emmeans`. Robust standard errors use
[`sandwich::vcovHC()`](https://sandwich.R-Forge.R-project.org/reference/vcovHC.html).

Lenth R, Piaskowski J (2026). emmeans: Estimated Marginal Means, aka
Least-Squares Means. R package version 2.0.3.
[doi:10.32614/CRAN.package.emmeans](https://doi.org/10.32614/CRAN.package.emmeans)

Zeileis A (2004). Econometric Computing with HC and HAC Covariance
Matrix Estimators. Journal of Statistical Software, 11(10), 1-17.
[doi:10.18637/jss.v011.i10](https://doi.org/10.18637/jss.v011.i10)

## See also

[`ApplyFDRCorrection()`](https://rdastgh1.github.io/SciDataReportR/reference/ApplyFDRCorrection.md),
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md),
[`PlotPairwiseMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotPairwiseMiningMatrix.md),
[`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
# Only two participants have E2E2.
df_Genotypes <- subset(df_All, Genotype != "E2E2")
vars_Biomarkers <- c("Apolipoprotein_E", "Ab_42", "tau", "p_tau")
res <- MakePairwiseHeatmap(
  df_Genotypes, group_var = "Genotype", variables = vars_Biomarkers,
  Referent = "E3E3", adjust_method = "fdr", adjust_scope = "matrix"
)
res$Plot

head(res$Results)
#> # A tibble: 6 × 56
#>   Outcome   Predictor TestRole ComparisonLevel ReferenceLevel Term  Test  NGroup
#>   <chr>     <chr>     <chr>    <chr>           <chr>          <chr> <chr>  <int>
#> 1 Apolipop… Genotype  Pairwise E2E3            E3E3           E2E3… Welc…     37
#> 2 Apolipop… Genotype  Pairwise E2E4            E3E3           E2E4… Welc…      8
#> 3 Apolipop… Genotype  Pairwise E3E4            E3E3           E3E4… Welc…    106
#> 4 Apolipop… Genotype  Pairwise E4E4            E3E3           E4E4… Welc…     13
#> 5 Ab_42     Genotype  Pairwise E2E3            E3E3           E2E3… Welc…     26
#> 6 Ab_42     Genotype  Pairwise E2E4            E3E3           E2E4… Welc…      7
#> # ℹ 48 more variables: NReferent <int>, N <int>, GroupMean <dbl>,
#> #   ReferenceMean <dbl>, Estimate <dbl>, StandardError <dbl>, ConfLow <dbl>,
#> #   ConfHigh <dbl>, PValue <dbl>, Status <chr>, Reason <chr>, Variable <chr>,
#> #   VariableLabel <chr>, TransformedVariable <chr>, ScoreType <chr>,
#> #   GroupLabel <chr>, Group <chr>, ReferentLabel <chr>, Referent <chr>,
#> #   Contrast <chr>, NCompleteModel <int>, ModelStatus <chr>, Notes <chr>,
#> #   DroppedGroupLevels <chr>, ModelFormulaInternal <chr>, ModelFormula <chr>, …
```
