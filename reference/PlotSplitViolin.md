# Split violin with aligned half-boxplots, significance label, sample sizes, and label-aware title

Draws a split (left/right) violin for up to two groups at a single
x-position, overlays per-group boxplots aligned with each half, and
optionally annotates the plot with a p-value significance label.
Supports displaying sample sizes (n) and automatically using variable
labels for axis and title when available.

## Usage

``` r
PlotSplitViolin(
  data,
  Var,
  group_var,
  covariates = NULL,
  nonparametric = FALSE,
  alternative = c("two.sided", "greater", "less"),
  annotation_text = NULL,
  show_ns = FALSE,
  plot_title = NULL,
  use_var_label_as_title = FALSE,
  show_n = TRUE,
  n_position = c("legend", "top"),
  n_size = 3.5,
  left_group = NULL,
  color_palette = NULL,
  box_offset = 0.11,
  box_width = 0.15,
  star_from = c("quantile", "data_max", "whisker"),
  star_quantile = 0.995,
  star_pad = 0.05,
  star_size = 6,
  p_label = c("stars", "p_value", "both"),
  IncludeTrendSymbol = FALSE,
  ...,
  Group = lifecycle::deprecated(),
  covars = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

## Arguments

- data:

  A data frame containing `Var`, `Group`, and optional covariates.

- Var:

  Numeric outcome variable (tidy-eval). Ordered measurements use level
  ranks (1, 2, 3, ...).

- group_var:

  Grouping variable (\<= 2 unique values).

- covariates:

  Character vector of covariates (default `NULL`).

- nonparametric:

  Logical. If `FALSE`, uses linear model + emmeans contrast. If `TRUE`,
  uses Wilcoxon (with residualization if covariates are present).

- alternative:

  Hypothesis alternative. For two groups, `"greater"` tests whether the
  second factor level is greater than the first; defaults to
  `"two.sided"`.

- annotation_text:

  Optional manual annotation (e.g., "\*", "ns").

- show_ns:

  Logical; if `TRUE`, display "ns" for non-significant results.

- plot_title:

  Optional custom plot title.

- use_var_label_as_title:

  Logical; if `TRUE`, uses variable label as title.

- show_n:

  Logical; if `TRUE`, display sample size per group.

- n_position:

  Where to display n: "legend" or "top".

- n_size:

  Text size for n labels when shown on top.

- left_group:

  Optional group to force on left side.

- color_palette:

  Optional named vector of colors.

- box_offset:

  Horizontal offset for boxplots.

- box_width:

  Width of boxplots.

- star_from:

  Position method ("quantile","data_max","whisker").

- star_quantile:

  Quantile used for placement.

- star_pad:

  Padding above anchor.

- star_size:

  Text size for annotation.

- p_label:

  P-value annotation style: significance `"stars"` (default), exact
  `"p_value"`, or `"both"`.

- IncludeTrendSymbol:

  Logical; add a plus sign for `0.05 < p <= 0.10`.

- ...:

  Additional arguments reserved for future extensions.

- Group:

  **Deprecated** (since 19.15.0). Use `group_var` instead.

- covars:

  **Deprecated** (since 19.15.0). Use `covariates` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

## Value

A ggplot2 object. The exact test result is available from
`attr(plot, "comparison")`.

## Details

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

## References

The half violins use code adapted from Frederik Tiedemann's
[`gghalves::geom_half_violin()`](https://rdrr.io/pkg/gghalves/man/geom_half_violin.html).
The parametric comparison uses `emmeans`.

Tiedemann F (2022). gghalves: Compose Half-Half Plots Using Your
Favourite Geoms. R package version 0.1.4.
[doi:10.32614/CRAN.package.gghalves](https://doi.org/10.32614/CRAN.package.gghalves)

Lenth R, Piaskowski J (2026). emmeans: Estimated Marginal Means, aka
Least-Squares Means. R package version 2.0.3.
[doi:10.32614/CRAN.package.emmeans](https://doi.org/10.32614/CRAN.package.emmeans)

## See also

[`PlotGroupBoxplot()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupBoxplot.md),
[`PlotContinuousDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotContinuousDistributions.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

# Ab_42 has a clear Diagnosis-group difference in the bundled teaching data.
PlotSplitViolin(df_All, Var = "Ab_42", group_var = "Diagnosis")


# Pre-specify the direction through factor order before requesting a one-sided test.
df_All$Diagnosis <- factor(df_All$Diagnosis, levels = c("Control", "Impaired"))
PlotSplitViolin(df_All, Var = "Ab_42", group_var = "Diagnosis", alternative = "greater")
```
