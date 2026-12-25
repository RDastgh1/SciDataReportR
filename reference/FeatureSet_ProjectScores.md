# Apply fitted feature-set transformations without refitting

Apply the feature sets and scoring parameters from
[`FeatureSet_CreateScoreObject()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_CreateScoreObject.md)
to a new cohort. Check coverage before comparing scores across cohorts.

## Usage

``` r
FeatureSet_ProjectScores(object, data, ReturnCombinedData = TRUE)
```

## Arguments

- object:

  Object from
  [`FeatureSet_CreateScoreObject()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_CreateScoreObject.md).

- data:

  New participant rows with training feature names.

- ReturnCombinedData:

  If TRUE, append scores to the original data in input order.
  Projections use the fitted score names. Excluded rows retain NA
  scores. If a column already exists, the score gets a suffix such as
  `_2`. See `ScoreNames`. FALSE leaves `CombinedData` NULL and keeps the
  scores and fitted model.

## Value

Updated scoring object with new scores and coverage.

## References

For ssGSEA, [`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html)
calculates scores for the new samples.

Hänzelmann S, Castelo R, Guinney J (2013). GSVA: gene set variation
analysis for microarray and RNA-Seq data. BMC Bioinformatics, 14, 7.
[doi:10.1186/1471-2105-14-7](https://doi.org/10.1186/1471-2105-14-7)

## See also

[`FeatureSet_AnalyzeOutcomes()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeOutcomes.md),
[`FeatureSet_CreateScoreObject()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_CreateScoreObject.md)

## Examples

``` r
fit <- FeatureSet_CreateScoreObject(iris,list(Flower=names(iris)[1:4]))
FeatureSet_ProjectScores(fit,iris[1,])
#> $Metadata
#> $Metadata$id_var
#> NULL
#> 
#> $Metadata$methods
#> [1] "mean_z"
#> 
#> $Metadata$strategy
#> [1] "available"
#> 
#> $Metadata$impute
#> [1] "median"
#> 
#> $Metadata$strategies
#>      mean_z 
#> "available" 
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
#> NULL
#> 
#> $ExplainedVariance
#> NULL
#> 
#> $Codebook
#>        Variable         Label Category   Type Method
#> 1 Flower_mean_z Flower mean Z   Flower Double mean_z
#> 
#> $ExcludedFeatures
#> # A tibble: 0 × 3
#> # ℹ 3 variables: FeatureSet <chr>, Variable <chr>, Reason <chr>
#> 
#> $OrdinalScores
#> named list()
#> 
#> $Scores
#>   Flower_mean_z
#> 1    -0.6322189
#> 
#> $ScoreNames
#> [1] "Flower_mean_z"
#> 
#> $Diagnostics
#>           Score Scored Missing
#> 1 Flower_mean_z      1       0
#> 
#> $CombinedData
#>   Sepal.Length Sepal.Width Petal.Length Petal.Width Species Flower_mean_z
#> 1          5.1         3.5          1.4         0.2  setosa    -0.6322189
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
#> 
#> $ParticipantCoverage
#>   ID FeatureSet      Variable Observed Proportion Imputed Scored
#> 1  1     Flower Flower_mean_z        4          1       0   TRUE
#> 
#> $MethodAgreement
#> # A tibble: 0 × 0
#> 
#> attr(,"class")
#> [1] "feature_set_score_obj"
```
