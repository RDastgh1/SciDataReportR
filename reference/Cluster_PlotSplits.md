# Show how participants move between clusters as k increases

Compare cluster assignments for the same participants as the number of
clusters increases. Use this plot to see whether one cluster splits into
smaller groups or participants move between several groups.

## Usage

``` r
Cluster_PlotSplits(
  object,
  models = NULL,
  k_range = NULL,
  title = "Where participants go as clusters are added"
)
```

## Arguments

- object:

  An exploratory model from
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md),
  or a data frame whose columns are cluster assignments for the same
  participants at increasing k (column names such as `"k2"`, `"k3"`; one
  row per participant; treated as a single model family).

- models:

  Optional integer vector of model families to show (SOM + Mclust
  objects only). Defaults to every family with at least two consecutive
  k.

- k_range:

  Optional integer vector restricting the k shown.

- title:

  Plot title.

## Value

A list with `plot` (a ggplot) and `transitions` (a tibble with one row
per model and step).

## Reading the plot

Wider bands represent more participants. Each column represents one
solution. The plot uses the longest run of consecutive values of k for
each model and participants with assignments at every value in that run.

Cluster labels are arbitrary at every k, so each solution's clusters are
reordered to follow their largest parent in the previous solution; this
keeps a cluster that is carried forward in the same vertical position.

For each step from k to k + 1 the transition table reports:

- `ParentPurity`: the share of participants whose cluster at k + 1 came
  mostly from their own cluster at k (each cluster at k + 1 is credited
  to its largest parent). Values near 1 mean new clusters are carved out
  of existing ones (a hierarchical split); lower values mean
  participants are reshuffled between clusters.

- `SplitCluster`: the cluster at k whose members are divided most evenly
  among clusters at k + 1 (its largest child holds the smallest share of
  it), with `SplitRetained` giving that largest share.

- `SmallestNewCluster`: the smallest cluster at k + 1 as a share of
  participants.

For exploratory SOM + Mclust models, the plot follows the cluster of
each participant's best-matching node. This may differ from the final
assignment when a model uses soft membership across several nodes. To
compare your own assignments, supply a data frame with one column per
solution and one row per participant, as in the first example.

## References

`ggalluvial` draws the flows between cluster assignments.

Brunson JC (2020). ggalluvial: Layered Grammar for Alluvial Plots.
Journal of Open Source Software, 5(49), 2017.
[doi:10.21105/joss.02017](https://doi.org/10.21105/joss.02017)

## See also

[`Cluster_PlotComposition()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotComposition.md),
[`Cluster_PlotMap()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMap.md),
[`Cluster_PlotSilhouette()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotSilhouette.md)
