# Build a weighted feature correlation network

Group correlated features into modules using weighted gene co-expression
network analysis (WGCNA). Each module eigengene summarizes the
measurements for that module across samples.

## Usage

``` r
WGCNA_CreateObject(
  data,
  variables,
  sample_id = NULL,
  network_type = c("signed", "unsigned", "signed_hybrid"),
  soft_power = NULL,
  sft_rsq = 0.85,
  min_module_size = 30,
  deep_split = 2,
  merge_cut_height = 0.25,
  keep_tom = FALSE,
  seed = 23492L,
  n_modules = NULL,
  AssessResolution = FALSE,
  ResolutionSettings = NULL,
  AnalyzeSubmodules = FALSE,
  SubmoduleSelection = "largest",
  SubmoduleMinSize = NULL,
  SubmoduleMinProportion = NULL,
  ReturnCombinedData = TRUE
)
```

## Arguments

- data:

  A data frame with samples in rows and features in columns.

- variables:

  Explicit feature columns to include. Ordered factors selected here use
  level ranks (1, 2, 3, ...).

- sample_id:

  Optional unique sample ID column. Supply it to join eigengenes to
  clinical data.

- network_type:

  One of `"signed"`, `"unsigned"`, or `"signed_hybrid"`.

- soft_power:

  Optional soft-thresholding power.

- sft_rsq:

  Target scale-free topology fit for automatic power selection.

- min_module_size:

  Minimum dynamic-tree-cut module size.

- deep_split:

  Dynamic tree-cut sensitivity from 0 through 4.

- merge_cut_height:

  Eigengene dissimilarity for module merging when `n_modules = NULL`.

- keep_tom:

  Store the topological-overlap matrix.

- seed:

  Optional random seed.

- n_modules:

  Optional positive whole number of non-grey modules to return. `NULL`
  retains height-based merging. Otherwise, the dynamic tree cut runs
  first, then its non-grey eigengenes are clustered using Pearson
  dissimilarity (`1 - cor`) and average linkage and cut into `n_modules`
  groups. Grey remains unassigned and is not counted. If too few modules
  are detected, raise `deep_split` or lower `min_module_size`. Final
  groups use the standard WGCNA colors in decreasing size order (largest
  turquoise, second blue), with ties ordered by their alphabetically
  first original module color. `merge_cut_height` is ignored for this
  merging procedure.

- AssessResolution, ResolutionSettings:

  Compare dynamic cuts on the same participants. Supply rows of
  soft_power, min_module_size, deep_split and merge_cut_height. Omitted
  columns inherit primary values. ARI includes grey. No fixed module
  count is imposed on alternatives.

- AnalyzeSubmodules, SubmoduleSelection:

  Recompute topology within largest or named non-grey modules at the
  original power. Keep splits only with two or more assigned children.

- SubmoduleMinSize, SubmoduleMinProportion:

  Optional parent thresholds replacing largest selection.

- ReturnCombinedData:

  If TRUE, append scores to the original data in input order. Excluded
  rows retain NA scores. Existing columns are preserved. New names
  receive suffixes such as `_2` on conflict. See `ScoreNames` for the
  final names. FALSE leaves `CombinedData` NULL and keeps the scores and
  fitted model.

## Value

A `feature_wgcna_obj`. Use `fit$EigengeneData` for regression and plots.
It contains one row per input sample and one column per non-grey module.
`Scores` contains just those module values. `CombinedData` appends them
to the input once. Submodule scores are available separately. If
supplied, the sample ID is the first column with its original name and
type. Otherwise rows follow input order and no ID is added. The original
`fit$eigengenes` includes MEgrey when grey features are present.
`fit$Submodules$EigengeneData` has the same layout for supported splits
and is NULL when there are none. The object also contains module
assignments, diagnostics, hub statistics, and the matrix used for
fitting. `params$n_modules` stores the requested count (or `NULL`), and
`n_modules` stores the final non-grey module count. Eigengenes and
memberships reflect the final assignments. Plots contains SoftThreshold,
Dendrogram, ModuleSummary, TOMHeatmap and Network. The heatmap shows up
to 200 features ranked by absolute membership in tree order. The network
shows up to 40 top features and their strongest positive TOM edges.
Plotting limits do not change fitting. The full TOM is retained only on
request.

## Details

Resolution contains Summary, Sizes and Correspondence. Fit is signed
scale-free R squared. Each power shares its topology across cuts. Child
networks recompute overlap using only parent neighbors. Submodules
contains Status, Assignments, Eigengenes, Relationships and Hubs ranked
by within-child adjacency sums. This is exploratory sensitivity analysis
on the original sample.

## References

`WGCNA` calculates the network and module eigengenes.
[`dynamicTreeCut::cutreeDynamic()`](https://rdrr.io/pkg/dynamicTreeCut/man/cutreeDynamic.html)
identifies modules in the dendrogram.

Langfelder P, Horvath S (2008). WGCNA: an R package for weighted
correlation network analysis. BMC Bioinformatics, 9, 559.
[doi:10.1186/1471-2105-9-559](https://doi.org/10.1186/1471-2105-9-559)

Langfelder P, Zhang B, Horvath S (2016). dynamicTreeCut: Methods for
Detection of Clusters in Hierarchical Clustering Dendrograms. R package
version 1.63-1.
[doi:10.32614/CRAN.package.dynamicTreeCut](https://doi.org/10.32614/CRAN.package.dynamicTreeCut)

## See also

[`WGCNA_PlotSoftThreshold()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_PlotSoftThreshold.md),
[`WGCNA_PlotDendrogram()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_PlotDendrogram.md),
[`WGCNA_PlotModuleTraitHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_PlotModuleTraitHeatmap.md),
[`WGCNA_ComputeModuleFeatureSetEnrichment()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_ComputeModuleFeatureSetEnrichment.md)

## Examples

``` r
if (FALSE) { # \dontrun{
set.seed(104)
df_Panel <- as.data.frame(matrix(rnorm(3000), nrow = 60))
vars_Features <- names(df_Panel)
df_Panel$SampleID <- paste0("S", seq_len(nrow(df_Panel)))
fit <- WGCNA_CreateObject(df_Panel, vars_Features, sample_id = "SampleID",
  soft_power = 6, min_module_size = 5)
df_All <- fit$CombinedData
df_Eigengenes <- fit$EigengeneData
head(df_Eigengenes)
} # }
```
