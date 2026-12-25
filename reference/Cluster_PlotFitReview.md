# Plot cluster fit-review metrics

The candidate-model review used to choose the number of clusters: one
panel per criterion, one line per model family, with each panel labelled
by its preferred direction. A clustering model's own `fit_plot` is this
figure, so `Cluster_PlotFitReview(model)` and `model$plots$fit_plot`
show the same thing.

## Usage

``` r
Cluster_PlotFitReview(
  fit_table,
  x = "Classes",
  metrics = NULL,
  group = NULL,
  title = "Candidate model review",
  metric_direction = NULL,
  ncol = 1,
  base_size = 11
)
```

## Arguments

- fit_table:

  Candidate-model fit table, or a fitted model from a
  `CreateClusterModel_*()` function (its candidate fit table is used).

- x:

  Candidate-count column name. Defaults to `"Classes"`, or to `"MinPts"`
  for density-based tables that have no `Classes` column.

- metrics:

  Numeric metric columns to display, in panel order. When `NULL`, the
  pipeline's review metrics are used (see Details).

- group:

  Optional candidate-family column, such as `"ModelLabel"` for Mclust or
  `"Epsilon"` for HDBSCAN. When `NULL`, it is inferred when possible.

- title:

  Plot title.

- metric_direction:

  Optional named character vector giving the preferred direction
  (`"higher"` or `"lower"`) of metrics, for example `c(BIC = "lower")`.
  It overrides the directions recorded by the clustering pipeline in
  `attr(fit_table, "MetricDirection")` and the package defaults.

- ncol:

  Number of panel columns (default 1, one metric per row). Use 2 for
  slides or other wide, short spaces.

- base_size:

  Base font size passed to
  [`ggplot2::theme_bw()`](https://ggplot2.tidyverse.org/reference/ggtheme.html)
  (default 11).

## Value

A `ggplot` object.

## Details

SOM mixture reviews show the smallest cluster as a percentage of people,
without point labels. Metric directions and marker meanings are
described below. Panels form one column with a shared x scale. The
ordinary ggplot carries `attr(plot, "recommended_height")` in inches:
max(4, 1.5 times the panel count plus 1.5). Use that value for Quarto
fig-height or ggsave height; device and viewer sizes are never changed
automatically. Ineligible candidates remain faded, small clusters use
open markers, and membership means and lowest-cluster means use solid
and dashed lines. Recommended remains in the fit table without any ring,
highlight or plot label.

**Default panels.** SOM + Mclust shows BIC, AIC, ICL and LogLik fitted
to nodes, node entropy, person-level boundary percentage, mean and
lowest-cluster mean membership probabilities, smallest-cluster
participant count, and mean ARI when stability ran. BoundaryPct stays a
0-1 share in the table and is displayed as a percentage. Membership
lines are solid/dashed. Other pipelines show their own decision metrics.
Pass metrics to choose panels yourself.

**Directions.** Each panel is labelled with the metric's preferred
direction, such as "BIC (lower is better)". Directions that do not
depend on the backend are built in: AIC, BIC and ICL are
lower-is-better; LogLik and Entropy are higher-is-better. Reported
mixture criteria use AIC = -2 LogLik + 2p, BIC = -2 LogLik + p log(n),
and ICL = BIC + 2 times classification entropy, where classification
entropy is minus the sum of log maximum posterior probabilities. This
reverses mclust's BIC and ICL signs, without changing candidate
preferences. For SOM mixtures, n is the number of fitted nodes;
occupancy-weighted fits instead use total occupancy, weighted LogLik and
weighted classification entropy. AHP directions are recorded in the
table; `metric_direction` overrides them.

Plots have no subtitles or captions. Membership lines are solid for the
mean and dashed for the lowest cluster mean. BIC/AIC/ICL and LogLik use
SOM nodes in SOM mixture plots. Open smallest-cluster markers flag a
small cluster for review; faded points are ineligible. These displays do
not alter the recommendation.

**Marked candidates.** The candidate recommended by the composite (AHP)
index is retained in the table but is not highlighted in the plot. For
SOM + Mclust, point shape shows mixture support: candidates with fewer
SOM nodes than mixture parameters ("over-parameterized") or failing the
model-support eligibility criteria cannot be recommended.
min_cluster_prop only marks small clusters; it does not exclude a
candidate or affect the recommendation.

**What the criteria describe.** For SOM + Mclust with the default
`node_weighting = "uniform"`, AIC, BIC and ICL describe the mixture
fitted to the SOM nodes, so the sample size in BIC is the number of
nodes in the mixture, not the number of participants. Compare them
across candidates on the same map, never across grid sizes.

## See also

[`Cluster_ModelSelectionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ModelSelectionTable.md),
[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md)
