# Explain participants' SOM + Mclust assignments

Shows how a participant's cluster is reached: their best-matching SOM
node (hard assignment), the nearest nodes used by soft assignment with
their distances and weights, each of those nodes' Mclust cluster
probabilities, and the blended soft probabilities. Everything is
computed with the model's own settings, so the results reproduce the
model's `Cluster_Hard`, `Cluster_Soft`, `SoftProb_*` and boundary flags.

## Usage

``` r
SOM_ExplainAssignment(object, row, data = NULL)
```

## Arguments

- object:

  A model from
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md).

- row:

  Row number(s) to explain: rows of `data`, or of the training data
  (`object$DataWithClusters`) when `data` is `NULL`.

- data:

  Optional new data. Rows are scaled with the frozen training
  preprocessing, as
  [`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md)
  does. `NULL` explains training participants.

## Value

An object of class `SOMAssignmentExplanation`: a list with

- person:

  One row per explained row: `Row`, best-matching node (`SOM_Node`,
  `SOM_Distance`, `NodeN` training participants on it), `Cluster_Hard`,
  `Cluster_Soft`, `SoftMargin`, `SoftEntropy`,
  `Flag_BoundaryParticipant`, `BoundaryReason`, `SoftProb_*`, and
  `Cluster` under the model's `assignment` rule.

- nodes:

  One row per explained row and nearest node: `Row`, `Rank`, `NodeID`,
  `Distance`, `Weight`, the node's cluster (`NodeCluster`), `NodeN`, and
  the node's Mclust probabilities `NodeProb_*`.

- settings:

  The assignment settings used.

Printing it writes the explanation out. Pass `nodes$NodeID` to
[`SOM_PlotMap()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotMap.md)'s
`highlight_nodes` to show the nodes on the map.

## Details

Soft probabilities are a weighted average of the nearest nodes' Mclust
probabilities, \\p_c = \sum_i w_i q\_{ic}\\, where the weights \\w_i\\
sum to one and come from the model's `soft_kernel`: inverse squared
distance to the node prototype, or a Gaussian kernel with the bandwidth
stored at training. This is fuzzy k-nearest-neighbour classification
with SOM node prototypes as the neighbours. A participant is a boundary
participant when the margin between their two largest probabilities is
below `boundary_margin_threshold` or their normalized entropy is above
`boundary_entropy_threshold`. Distances are Euclidean, on the scale the
SOM was trained on.

## References

[`kohonen::map()`](https://rdrr.io/pkg/kohonen/man/map.kohonen.html)
maps observations to the fitted grid.

Wehrens R, Kruisselbrink J (2018). Flexible Self-Organizing Maps in
kohonen 3.0. Journal of Statistical Software, 87(7), 1-18.
[doi:10.18637/jss.v087.i07](https://doi.org/10.18637/jss.v087.i07)

## See also

[`SOM_CheckResiduals()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_CheckResiduals.md),
[`SOM_PlotMap()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotMap.md)
