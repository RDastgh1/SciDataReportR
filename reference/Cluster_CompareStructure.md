# Compare marker structure between a cluster model's training data and new data

Asks whether markers **relate** to each other the same way in two
groups, separately from whether their **levels** differ. Correlations do
not change when a marker is shifted or rescaled, so the result is the
same whether the data are on the training scale or their own; this is
why the test can catch differences that the distance-based projection
diagnostics miss once marker levels are aligned.

## Usage

``` r
Cluster_CompareStructure(
  object,
  data,
  variables = NULL,
  by = c("overall", "cluster"),
  n_perm = 5000L,
  alpha = 0.05,
  n_splits = 200L,
  probs = 0.95,
  min_n = 30L,
  method = "spearman",
  seed = 23492L,
  labels = c("Reference", "Comparison"),
  variable_groups = NULL,
  edge_threshold = 0.1
)
```

## Arguments

- object:

  A finalized SOM + Mclust model from
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md),
  or a data frame (group A).

- data:

  New data (group B): raw data for a model (projected with
  [`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md)
  when `by` includes `"cluster"`), or a data frame.

- variables:

  Variables to compare when `object` is a data frame; defaults to the
  model's variables.

- by:

  `"overall"`, `"cluster"`, or both. Cluster comparisons pair training
  people in cluster k with new people assigned to k (models only).

- n_perm:

  Number of permutations. The smallest possible Holm-adjusted edge P is
  (number of edges) / (`n_perm` + 1); a message is shown when this
  cannot fall below `alpha`.

- alpha:

  Significance level for Holm-adjusted edges.

- n_splits, probs:

  No-shift splits and the quantile used for `delta`.

- min_n:

  Smallest group size for a within-cluster comparison.

- method:

  Correlation method (default `"spearman"`).

- seed:

  Random seed.

- labels:

  Two group names for plot axes, legends, and facets.

- variable_groups:

  Optional named character vector mapping variables to groups.

- edge_threshold:

  Minimum absolute partial correlation shown in side-by-side networks.

## Value

Object of class `ClusterStructureComparison` with `global`, `edges`,
`by_cluster` (list), `no_shift`, `verdict`, `policy`, and `plots`:
`Heatmap`, `Agreement`, `DifferenceNetwork`, `SideBySideNetwork`, and
`Volcano`. Each available cluster has the same plots.

## Details

The method is a permutation test in the style of the Network Comparison
Test (van Borkulo et al., 2023) on Spearman partial correlations (the
Gaussian graphical model network implied by the correlation matrix;
Williams & Rast, 2020). It reports:

- global structure M, the largest absolute edge difference;

- global strength S, the difference in summed absolute edges;

- every edge, with a permutation P and Holm-adjusted P.

Large groups make small edge differences significant, so an edge is
called `Meaningful` only when it is significant **and** its difference
exceeds the no-shift threshold `delta`. `delta` is the `probs` quantile
of M across random splits of the reference group in the same size ratio
as the comparison (conservative, because each split is smaller than the
real groups). This follows the configural and structural steps of
profile similarity (Morin et al., 2016). Permutations pool each group's
within-group ranks, so level or scale differences between the groups do
not enter the null. The test complements in-group proportion and
prediction strength (Kapp & Tibshirani, 2006; Tibshirani & Walther,
2005).

The default uses Spearman partial correlations: each marker is ranked
within its cohort, with average ranks for ties. Complete-data Spearman
correlation is the sample Pearson correlation of these ranks. Its
inverse gives correlation-implied partial correlations; if inversion
fails, a `1e-6` diagonal ridge is added before retrying. This is not a
shrinkage or graphical-lasso covariance estimator. Rows incomplete in
selected markers are excluded by the public comparison. The internal
missing-data fallback uses pairwise-complete correlations.

Strictly increasing marker transformations preserve ranks and hence the
default test, including mean/SD alignment with positive SD.
Transformations that create ties need not preserve results; decreasing
transformations can reverse signed edges. Whole-cohort structure can
differ solely because phenotype prevalence differs despite unchanged
within-phenotype structure; `by = "cluster"` compares within assigned
phenotypes to address this.

Permutations pool each cohort's ranks divided by its size plus one, then
randomly reassign cohort labels with fixed group sizes. Global structure
uses an upper tail of the maximum absolute partial-correlation
difference; global strength uses a two-sided absolute tail. Each P is
`(1 + exceedances) / (n_perm + 1)`. The global tables add
`PResolution = 1 / (n_perm + 1)` and `NResamples = n_perm`; Printed
output shows their resolution without changing P. Edge P values use the
same plus-one construction, with Holm adjustment across all marker pairs
within each comparison.

## References

van Borkulo CD, et al. (2023). Comparing network structures on three
aspects: a permutation test. Psychological Methods 28(6):1273-1285.

Williams DR, Rast P (2020). Back to the basics: rethinking partial
correlation network methodology. British Journal of Mathematical and
Statistical Psychology 73(2):187-212.

Morin AJS, et al. (2016). Person-centered methodologies in the
organizational sciences: introduction to the feature topic.
Organizational Research Methods 19(2):231-254.

Kapp AV, Tibshirani R (2006). Are clusters found in one dataset present
in another dataset? Biostatistics 8(1):9-31.

Tibshirani R, Walther G (2005). Cluster validation by prediction
strength. Journal of Computational and Graphical Statistics
14(3):511-528.

## See also

[`Cluster_CompareModels()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CompareModels.md),
[`Cluster_ModelSelectionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ModelSelectionTable.md)
