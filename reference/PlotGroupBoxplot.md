# Plot distributions by group

Compare distributions of numeric variables across groups. Each group
appears on the x-axis with a separate box for each measurement.

## Usage

``` r
PlotGroupBoxplot(
  data,
  group_var,
  variables,
  codebook = NULL,
  Scale = FALSE,
  ScoreType = c("auto", "z", "t", "raw"),
  ReferenceLines = c("auto", "z", "t", "none"),
  group_label = c("n_percent", "n", "none"),
  Relabel = TRUE,
  FillTitle = "Test",
  palette = NULL,
  y_label = NULL,
  BoxplotWidth = 0.75,
  OutlierSize = 0.8,
  base_size = 14,
  Data = lifecycle::deprecated(),
  Variables = lifecycle::deprecated(),
  Codebook = lifecycle::deprecated(),
  GroupLabel = lifecycle::deprecated(),
  Palette = lifecycle::deprecated(),
  YLabel = lifecycle::deprecated(),
  BaseSize = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame.

- group_var:

  Character string naming the group variable.

- variables:

  Character vector of variable names to plot. Ordered measurements use
  level ranks (1, 2, 3, ...).

- codebook:

  Optional codebook data frame with columns `Variable` and `Label`.

- Scale:

  Logical. If `TRUE`, variables are z-scored across all participants
  before plotting. Default is `FALSE`.

- ScoreType:

  Character. One of `"auto"`, `"z"`, `"t"`, or `"raw"`. Used for axis
  labeling and reference-line defaults.

- ReferenceLines:

  Character. One of `"auto"`, `"z"`, `"t"`, or `"none"`.

  If `"auto"`, z-score reference lines are added only when
  `Scale = TRUE`.

  If `"z"`, lines are added at `-1`, `-0.5`, `0`, `0.5`, and `1`.

  If `"t"`, lines are added at `40`, `45`, `50`, `55`, and `60`.

  If `"none"`, no reference lines are added so users can customize
  overlays manually using additional ggplot layers.

- group_label:

  Character. One of `"n_percent"`, `"n"`, or `"none"`.

  `"n_percent"` adds group size and percent to the x-axis label.

  `"n"` adds only sample size.

  `"none"` uses only the group/value.

- Relabel:

  Logical. If `TRUE`, variable labels are used when available. Labels
  are pulled first from `Codebook`, then from variable label attributes.
  Default is `TRUE`.

- FillTitle:

  Character string used as the fill legend title. Default is `"Test"`.

- palette:

  Optional character vector of colors used for the fill scale. If
  `NULL`, a stable 20-color default palette is used. If more than 20
  variables are plotted, colors are interpolated from the default
  palette so the function does not fail.

- y_label:

  Optional y-axis label. If `NULL`, an appropriate label is chosen
  automatically from `Scale` and `ScoreType`.

- BoxplotWidth:

  Numeric width passed to
  [`ggplot2::geom_boxplot()`](https://ggplot2.tidyverse.org/reference/geom_boxplot.html).
  Default is `0.75`.

- OutlierSize:

  Numeric size of outlier points. Default is `0.8`.

- base_size:

  Base font size for the plot theme. Default is `14`.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

- Codebook:

  **Deprecated** (since 19.15.0). Use `codebook` instead.

- GroupLabel:

  Deprecated. Use `group_label`.

- Palette:

  Deprecated. Use `palette`.

- YLabel:

  Deprecated. Use `y_label`.

- BaseSize:

  Deprecated. Use `base_size`.

## Value

A `ggplot` object.

## Details

Variables can optionally be z-scored across all participants before
plotting. Reference lines can be automatically added for z-score or
T-score style interpretation, or omitted entirely for custom overlays.
By default, reference lines are only added automatically when
`Scale = TRUE`.

Variable labels are used by default when available from a codebook or
from variable label attributes.

Categorical input safeguards apply to `group_var`. Numeric columns are
converted locally to factors, with a warning, only when all observed
values are finite whole-number codes and there are at most 10 distinct
non-missing values. Other numeric inputs error: explicitly convert the
column to a factor first if categorical treatment is intended (for
example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values
alone do not establish categorical meaning. Factors, character columns,
and logical columns are accepted; more than 10 observed categories warn
and continue. Entirely missing or unsupported columns error. Caller data
are unchanged, and existing restrictions on the required number of
groups still apply.

## See also

[`AssemblePlots()`](https://rdastgh1.github.io/SciDataReportR/reference/AssemblePlots.md),
[`PlotGroupHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotGroupHeatmap.md),
[`PlotFeatureGroupComparisons()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureGroupComparisons.md),
[`PlotFeatureHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureHeatmap.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
PlotGroupBoxplot(
  df_All, group_var = "Diagnosis",
  variables = c("tau", "p_tau", "IL_16", "Vitronectin", "Ab_42", "Creatine_Kinase_MB"),
  Scale = TRUE, FillTitle = "Biomarker", group_label = "none"
)

```
