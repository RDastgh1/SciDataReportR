# Plot categorical composition by cluster

Compare the distribution of categorical variables across clusters. Use
the group sizes to check how many participants each proportion
represents.

## Usage

``` r
Cluster_PlotComposition(
  data,
  variables,
  cluster,
  facet_by = c("variable", "cluster"),
  style = c("stacked", "enrichment", "heatmap"),
  positive = NULL,
  show_cohort = TRUE,
  digits = 0L
)
```

## Arguments

- data:

  Data frame containing the categorical variables.

- variables:

  Categorical variable names.

- cluster:

  Cluster assignment vector aligned to `data`.

- facet_by:

  Whether stacked-bar facets represent categorical variables (the
  default) or clusters.

- style:

  Either `"stacked"` for composition bars or `"enrichment"` for a
  cluster-first heatmap of percentage-point differences from the cohort,
  or "heatmap" for category prevalence (including a cohort reference).

- positive:

  For heatmap only, retain one category (for example "Yes", TRUE or 1);
  logical and binary numeric variables always use TRUE and 1 when
  selecting positive categories. NULL shows every observed category.

- show_cohort:

  For heatmap, include the whole clustered cohort (default TRUE).

- digits:

  Decimal places for heatmap percentages (default 0).

## Value

A `ggplot` object, or `NULL` when no categorical variables are given.

## Details

Heatmap prevalence uses the non-missing denominator per variable and
cluster; cell text shows percentage and denominator. The prevalence
attribute retains Variable, Label, Value, Cluster, N, PresentN and
Prevalence. Enrichment colours show percentage-point differences from
the cohort; text shows within-cluster percentages. Noise 0 remains a
numbered label.

## See also

[`Cluster_PlotMap()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMap.md),
[`Cluster_PlotSilhouette()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotSilhouette.md),
[`Cluster_PlotSplits()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotSplits.md)
