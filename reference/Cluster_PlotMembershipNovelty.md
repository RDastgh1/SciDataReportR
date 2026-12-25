# Plot cluster membership against distance from the map

Shows the two person-level questions together: how clearly a person
belongs to their cluster (x, `MembershipProbability`) and how far they
are from the training data (y, `-log10(NoveltyP)`). Dashed lines mark
the Unusual and Outlier NoveltyP cut-offs. Corners read as: bottom right
= clear member, typical; top right = clear member but far from the map
(an extreme version of the cluster); bottom left = between clusters,
typical; top left = between clusters and far from the map.

## Usage

``` r
Cluster_PlotMembershipNovelty(
  object,
  unusual_alpha = 0.01,
  outlier_alpha = 0.001
)
```

## Arguments

- object:

  A fitted clustering pipeline or a Cluster_Project result whose
  `DataWithClusters` has `MembershipProbability` and `NoveltyP`.

- unusual_alpha, outlier_alpha:

  NoveltyP cut-offs drawn as dashed lines (defaults 0.01 and 0.001, as
  in the pipelines). With n reference people NoveltyP cannot fall below
  1 / (n + 1); when an alpha is smaller than that, the line is drawn at
  the minimum the labels actually use (Outlier then means farther than
  every training person), as for `DistanceFit`.

## Value

A ggplot. Points are coloured by Cluster; triangles are boundary people
(`Flag_BoundaryParticipant`), circles are not. Unmapped people are
dropped. Hover text (`aes(text)`) gives ID, cluster and `FitSummary` for
[`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html)
with `tooltip = "text"`.

## See also

[`Cluster_ExportProbabilities()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ExportProbabilities.md),
[`Cluster_PlotNoveltyCalibration()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotNoveltyCalibration.md)
