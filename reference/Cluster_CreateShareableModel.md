# Export a parameter-based clustering model for sharing

Create a copy of a finalized cluster model that another researcher can
use to assign participants to the same clusters with
[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md).
The original model is unchanged.

## Usage

``` r
Cluster_CreateShareableModel(
  model,
  prepare_masks = NULL,
  reference_quantiles = 1000L,
  min_cell = 10L,
  suppress_counts = FALSE,
  sparse_nodes = c("shrink", "warn"),
  sparse_min = 5L,
  medoids = c("pooled", "keep"),
  allow_individual_values = FALSE
)
```

## Arguments

- model:

  An original full finalized model with training rows. Existing
  shareable models cannot be re-exported: use the full model. Numeric
  models fitted to ordered factors retain level names and ranks for
  projection. Check the level names before sharing the model.

- prepare_masks:

  Optional list of character vectors naming variables to omit. Masks are
  prepared on the full model before training rows are removed.

- reference_quantiles:

  Number of empirical quantile knots per reference distribution (at
  least 2; default 1000). Novelty p-values interpolate ranks between
  knots; exact exported decision cutoffs are retained separately.

- min_cell:

  Warn for recovery confusion cells or cluster counts below this
  positive integer (default 10), including zero cells.

- suppress_counts:

  Suppress recovery counts and export within-cluster confusion
  percentages instead. This does not provide formal privacy.

- sparse_nodes:

  `"shrink"` replaces occupied nodes with fewer than `sparse_min`
  people, or codes coinciding with one person's profile, by averages of
  at least `sparse_min` nearest training profiles. This applies to every
  exported codebook. Labels stay fixed. `"warn"` retains codes with a
  disclosure warning, so exact projections can be compared explicitly.

- sparse_min:

  Minimum distinct-person support for exported SOM codes, native HDBSCAN
  exemplars, pooled medoids and synthetic summaries (default 5),
  independent of `min_cell`, which controls aggregate warnings.

- medoids:

  `"pooled"` (default) replaces native hierarchical and Gower medoids
  with nearest-member means/modes supported by `sparse_min` people.
  `"keep"` warns and exempts only exact medoid coordinates from the
  scan.

- allow_individual_values:

  Logical; default FALSE errors on privacy-scan findings. TRUE also
  skips collision-only pooling repairs and warns instead; minimum
  aggregate support is still required.

## Value

A model with class `c("ShareableClusterModel", class(model))`.

## Details

The fitted input retains its training data. Only the exported copy
removes training rows, identifiers, fitted engines and training plots.
Synthetic summaries are pooled to at least max(5, sparse_min) people,
including sparse node groups; they enable unforeseen missing-variable
patterns after serialization. Numeric generation is Gaussian on training
scaling; categorical generation uses class-conditional item
probabilities. See
[cluster-projection-diagnostics](https://rdastgh1.github.io/SciDataReportR/reference/cluster-projection-diagnostics.md)
for the Gower independence and HDBSCAN noise approximations.

`Specification$sharing$sensitivity` contains aggregate comparisons of
full and exported codebooks on training and synthetic people: cluster
agreement, mean ARI, boundary changes, absolute NoveltyP-shift
quantiles, signed change in the NoveltyP \<= 0.01 share, and changes by
shrunk node. Both scorers use their own recalibrated novelty references
for actual-output shifts. Separate `CommonNovelty*` fields use the
original reference to isolate prototype changes. Native HDBSCAN also
reports noise and support changes.

Native HDBSCAN exports pooled non-noise exemplars and drops unused noise
cores. Seeded groups are merged to `sparse_min` distinct people. Rare
labels borrow nearest people from another cluster, retaining their label
and warning; donor support may overlap. Native medoids use means/modes
of nearest members. Scorers and prepared references are recalibrated
before rows are stripped; no clustering engine is refitted. HDBSCAN
support is calibrated using leave-one-person-out pooled distances to
correct each contributor's pull toward its exemplar. Intermediate fold
scorers are not exported. SOM range endpoints are extrema of
sorted-group means, so exported range flags describe a pooled training
envelope, not the exact observed extrema.

The final recursive scan flags vectors matching one training person on
at least two aligned coordinates (all coordinates for a one-variable
profile) within 1e-10. Single values are flagged only when unique to one
training person; common single-value coincidences are allowed.
Structural metadata and categorical labels are excepted. Training-sized
objects are rejected, including objects inside structural attributes.
Known raw/scaled measurement vectors are checked in their coordinate
space; full-width vectors with absent or unrecognized coordinate names
use training variable order; unknown partial vectors are checked
conservatively.

This is **not anonymization** or a formal privacy guarantee: aggregates,
small cells and category labels can still disclose information. Only the
exported copy changes; input models and cluster numbers are unchanged.

## What is included in the shared model?

|  |  |
|----|----|
| Included | Removed |
| Variables, factor levels and scoring information | Participant identifiers and training data |
| Parameters used to assign new participants | Individual assignments and residuals |
| Aggregate reference distributions and prepared masks | Original model fits and training plots |

Pooling measurements from several participants can change assignments,
particularly near cluster boundaries. Review
`Specification$sharing$sensitivity` before sharing. Check category
labels and small cell counts for sensitive information. Removing
training rows does not guarantee anonymity.

## See also

[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md),
[`Cluster_PrepareMask()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PrepareMask.md),
[`Cluster_PlotMaskRecovery()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMaskRecovery.md)
