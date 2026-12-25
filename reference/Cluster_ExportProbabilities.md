# Export person-level cluster membership weights

Extract the membership weights for each participant and cluster. For a
hard assignment, the assigned cluster gets 1 and the others get 0.

## Usage

``` r
Cluster_ExportProbabilities(
  object,
  format = c("wide", "long"),
  include = c("id", "cluster", "fit")
)
```

## Arguments

- object:

  A fitted SciDataReportR clustering model or Cluster_Project result.

- format:

  wide (default) returns one row per input person; long returns one row
  per mapped person and candidate cluster, in person/cluster order.

- include:

  Optional columns: id (the saved id_var, otherwise .row_id), cluster
  (the assigned Cluster in wide format), and fit (Membership,
  DistanceFit, NoveltyP, FitClass, when available, in either format).
  Long format always includes candidate Cluster, Probability and
  Assigned.

## Value

A tibble. Wide has Prob_1, ..., Prob_k and MembershipProbability (the
person-level probability of the reported Cluster); SOM mixture weights
come from `SoftProb_*`, native mixture/class weights from `Prob_*`. Long
has integer candidate Cluster, Probability and logical Assigned.
Unmapped people have NA weights in wide and no long rows. Noise has
assigned Cluster 0 and NA weights; long represents each noise person by
one Cluster 0, Probability NA, Assigned TRUE row. All defined
probability rows sum to one within 1e-8; malformed weights error.
Probability columns have labels and the identifier retains its label.
attr(result, "hard_assignments") identifies one-hot hard-method exports;
attr(result, "unmapped_n") counts unmapped people. Both cases message.

## Details

Hard k-means, hierarchical, HDBSCAN and Gower + PAM workflows, including
their SOM variants, export 1 for the assigned cluster and 0 for the
others, not uncertainty estimates. A SOM + Mclust fit with hard
assignment still exports its person-level SoftProb\_\* values. Every
saved cluster is retained even if absent from a projected cohort. No
model or projection values are modified. Missing optional fit columns
are omitted.

## Weighting by membership

Join outcomes and predictors by identifier before fitting. For example,
`lm(outcome ~ predictor, data = subset(df_Weights, Cluster == 1), weights = Probability)`.
Here df_Weights is the long export joined to those variables. Posterior
weighting does not itself account for estimation or classification
uncertainty.

## See also

[`Cluster_PlotMembershipNovelty()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMembershipNovelty.md),
[`Cluster_PlotNoveltyCalibration()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotNoveltyCalibration.md),
[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md)
