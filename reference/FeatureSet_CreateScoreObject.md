# Fit participant feature-set scores

Calculate a score for each participant and feature set. Save the fitted
object to score another cohort using the same features and training
parameters.

## Usage

``` r
FeatureSet_CreateScoreObject(
  data,
  feature_sets,
  id_var = NULL,
  methods = "mean_z",
  min_features = 2L,
  min_coverage = 0,
  min_observed = 0.8,
  max_missing = 1,
  MissingDataStrategy = c("available", "complete", "impute"),
  ImputeMethod = c("median", "mean"),
  codebook = NULL,
  reference = NULL,
  variables = NULL,
  alpha = 0.25,
  normalize = FALSE,
  plot_sets = NULL,
  batch_size = NULL,
  method_strategies = NULL,
  exploratory = FALSE,
  ReturnCombinedData = TRUE
)
```

## Arguments

- data:

  Training measurements in participant rows.

- feature_sets:

  Named character lists, long FeatureSet and Variable columns, mapped
  FeatureSets, GSEA leading edges, ORA contributors, signature Groups or
  WGCNA modules. For outcome-selected scores, supply the original
  variables panel and validate on independent data.

- id_var:

  Optional unique participant key.

- methods:

  One or more of mean_z, pca and ssgsea.

- min_features:

  Minimum eligible count.

- min_coverage, min_observed, max_missing:

  Minimum eligible/reference, minimum observed/eligible and maximum
  training feature missing fraction.

- MissingDataStrategy:

  Available means average observed z scores. PCA needs complete set rows
  and ssGSEA needs complete panel rows unless imputed. Complete also
  restricts mean scoring and scaling to complete set rows.

- ImputeMethod:

  Training median or mean before standardization.

- codebook:

  Optional Variable and Label columns for features and sets.

- reference:

  Named complete memberships or named sizes for coverage only.

- variables:

  Eligible candidate panel including ssGSEA background. Defaults to the
  union of requested members. Never include clinical metadata. Ordered
  factors selected here use level ranks (1, 2, 3, ...).

- alpha, normalize:

  GSVA rank exponent and range normalization. Ranks use supplied
  measurements (including any prior transformation), without z scaling.
  GSVA averages ties. A targeted panel changes the rank background.
  Range normalization depends on the cohort and sets and prevents
  independent projection.

- plot_sets:

  Sets for detailed plots (first ten by default).

- batch_size:

  Optional positive integer limiting sets per fit. All batches share the
  panel. Normalized ssGSEA requires a single batch.

- method_strategies:

  Optional named overrides for methods, using available, complete or
  impute.

- exploratory:

  Flag outcome-selected sets in metadata. Automatically enabled for
  enrichment inputs.

- ReturnCombinedData:

  If TRUE, append scores to the original data in input order. Excluded
  rows retain NA scores. Existing columns are preserved. New names
  receive suffixes such as `_2` on conflict. See `ScoreNames` for the
  final names. FALSE leaves `CombinedData` NULL and keeps the scores and
  fitted model.

## Value

A fitted list with Scores, CombinedData, Codebook, Membership, Coverage,
ParticipantCoverage, exclusions, PCA summaries, MethodAgreement,
Preprocessing, Metadata and Plots. PCA points toward positive summed
loadings. Near cancellation uses the largest absolute loading as
positive. Mixed signs merit inspection.

## References

The ssGSEA option uses
[`GSVA::ssgseaParam()`](https://rdrr.io/pkg/GSVA/man/ssgseaParam-class.html)
and [`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html).

Hänzelmann S, Castelo R, Guinney J (2013). GSVA: gene set variation
analysis for microarray and RNA-Seq data. BMC Bioinformatics, 14, 7.
[doi:10.1186/1471-2105-14-7](https://doi.org/10.1186/1471-2105-14-7)

## See also

[`FeatureSet_AnalyzeOutcomes()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeOutcomes.md),
[`FeatureSet_ProjectScores()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_ProjectScores.md)

## Examples

``` r
fit <- FeatureSet_CreateScoreObject(iris, list(Flower = names(iris)[1:4]),
  methods = c("mean_z", "pca"))
FeatureSet_ProjectScores(fit, iris[1:3, ])
#> $Metadata
#> $Metadata$id_var
#> NULL
#> 
#> $Metadata$methods
#> [1] "mean_z" "pca"   
#> 
#> $Metadata$strategy
#> [1] "available"
#> 
#> $Metadata$impute
#> [1] "median"
#> 
#> $Metadata$strategies
#>      mean_z         pca 
#> "available" "available" 
#> 
#> $Metadata$exploratory
#> [1] FALSE
#> 
#> $Metadata$min_observed
#> [1] 0.8
#> 
#> $Metadata$min_features
#> [1] 2
#> 
#> $Metadata$min_coverage
#> [1] 0
#> 
#> $Metadata$max_missing
#> [1] 1
#> 
#> $Metadata$panel
#> [1] "Sepal.Length" "Sepal.Width"  "Petal.Length" "Petal.Width" 
#> 
#> $Metadata$alpha
#> [1] 0.25
#> 
#> $Metadata$normalize
#> [1] FALSE
#> 
#> $Metadata$reference
#> NULL
#> 
#> $Metadata$feature_sets
#> $Metadata$feature_sets$Flower
#> [1] "Sepal.Length" "Sepal.Width"  "Petal.Length" "Petal.Width" 
#> 
#> 
#> $Metadata$plot_sets
#> [1] "Flower"
#> 
#> 
#> $Preprocessing
#> $Preprocessing$Flower_mean_z
#> $Preprocessing$Flower_mean_z$set
#> [1] "Flower"
#> 
#> $Preprocessing$Flower_mean_z$method
#> [1] "mean_z"
#> 
#> $Preprocessing$Flower_mean_z$variables
#> [1] "Sepal.Length" "Sepal.Width"  "Petal.Length" "Petal.Width" 
#> 
#> $Preprocessing$Flower_mean_z$parameters
#>                  Variable   N     Mean        SD
#> Sepal.Length Sepal.Length 150 5.843333 0.8280661
#> Sepal.Width   Sepal.Width 150 3.057333 0.4358663
#> Petal.Length Petal.Length 150 3.758000 1.7652982
#> Petal.Width   Petal.Width 150 1.199333 0.7622377
#> 
#> 
#> $Preprocessing$Flower_pca
#> $Preprocessing$Flower_pca$set
#> [1] "Flower"
#> 
#> $Preprocessing$Flower_pca$method
#> [1] "pca"
#> 
#> $Preprocessing$Flower_pca$variables
#> [1] "Sepal.Length" "Sepal.Width"  "Petal.Length" "Petal.Width" 
#> 
#> $Preprocessing$Flower_pca$parameters
#>                  Variable   N     Mean        SD
#> Sepal.Length Sepal.Length 150 5.843333 0.8280661
#> Sepal.Width   Sepal.Width 150 3.057333 0.4358663
#> Petal.Length Petal.Length 150 3.758000 1.7652982
#> Petal.Width   Petal.Width 150 1.199333 0.7622377
#> 
#> $Preprocessing$Flower_pca$orientation
#> [1] "Sum"
#> 
#> $Preprocessing$Flower_pca$weights
#> Sepal.Length  Sepal.Width Petal.Length  Petal.Width 
#>    0.5210659   -0.2693474    0.5804131    0.5648565 
#> 
#> 
#> 
#> $Membership
#> # A tibble: 4 × 3
#>   FeatureSet Variable     Reason
#>   <chr>      <chr>        <chr> 
#> 1 Flower     Sepal.Length NA    
#> 2 Flower     Sepal.Width  NA    
#> 3 Flower     Petal.Length NA    
#> 4 Flower     Petal.Width  NA    
#> 
#> $Coverage
#>   FeatureSet  Label Reference Measured Eligible Coverage
#> 1     Flower Flower         4        4        4        1
#> 
#> $ExcludedSets
#> NULL
#> 
#> $Loadings
#>              FeatureSet     Variable        Label    Loading
#> Sepal.Length     Flower Sepal.Length Sepal.Length  0.5210659
#> Sepal.Width      Flower  Sepal.Width  Sepal.Width -0.2693474
#> Petal.Length     Flower Petal.Length Petal.Length  0.5804131
#> Petal.Width      Flower  Petal.Width  Petal.Width  0.5648565
#> 
#> $ExplainedVariance
#>   FeatureSet  Variance Orientation Ambiguous Mixed
#> 1     Flower 0.7296245         Sum     FALSE  TRUE
#> 
#> $Codebook
#>        Variable         Label Category   Type Method
#> 1 Flower_mean_z Flower mean Z   Flower Double mean_z
#> 2    Flower_pca    Flower PC1   Flower Double    pca
#> 
#> $ExcludedFeatures
#> # A tibble: 0 × 3
#> # ℹ 3 variables: FeatureSet <chr>, Variable <chr>, Reason <chr>
#> 
#> $OrdinalScores
#> named list()
#> 
#> $Scores
#>   Flower_mean_z Flower_pca
#> 1    -0.6322189  -2.257141
#> 2    -0.9793858  -2.074013
#> 3    -0.9392153  -2.356335
#> 
#> $ScoreNames
#> [1] "Flower_mean_z" "Flower_pca"   
#> 
#> $Diagnostics
#>           Score Scored Missing
#> 1 Flower_mean_z      3       0
#> 2    Flower_pca      3       0
#> 
#> $CombinedData
#>   Sepal.Length Sepal.Width Petal.Length Petal.Width Species Flower_mean_z
#> 1          5.1         3.5          1.4         0.2  setosa    -0.6322189
#> 2          4.9         3.0          1.4         0.2  setosa    -0.9793858
#> 3          4.7         3.2          1.3         0.2  setosa    -0.9392153
#>   Flower_pca
#> 1  -2.257141
#> 2  -2.074013
#> 3  -2.356335
#> 
#> $Plots
#> $Plots$Coverage

#> 
#> $Plots$Completeness

#> 
#> $Plots$Distributions

#> 
#> $Plots$Correlation

#> 
#> $Plots$Agreement

#> 
#> $Plots$ExplainedVariance

#> 
#> $Plots$Loadings

#> 
#> 
#> $ParticipantCoverage
#>       ID FeatureSet      Variable Observed Proportion Imputed Scored
#> 1...1  1     Flower Flower_mean_z        4          1       0   TRUE
#> 2...2  2     Flower Flower_mean_z        4          1       0   TRUE
#> 3...3  3     Flower Flower_mean_z        4          1       0   TRUE
#> 1...4  1     Flower    Flower_pca        4          1       0   TRUE
#> 2...5  2     Flower    Flower_pca        4          1       0   TRUE
#> 3...6  3     Flower    Flower_pca        4          1       0   TRUE
#> 
#> $MethodAgreement
#>   FeatureSet         First     Second N Correlation
#> 1     Flower Flower_mean_z Flower_pca 3   -0.272463
#> 
#> attr(,"class")
#> [1] "feature_set_score_obj"
```
