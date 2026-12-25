# Assess missingness in a wide feature matrix

Count missing values for each feature and flag features above the
specified threshold. Use
[`PlotMissingData()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMissingData.md)
to see which participants have missing measurements.

## Usage

``` r
AssessFeatureMissingness(
  data,
  variables = NULL,
  max_missing = 0.5,
  intensity_heuristic = TRUE,
  intensity_cutoff = 0.3,
  missing_threshold = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame with samples in rows.

- variables:

  Character vector of numeric feature columns. Ordered factors selected
  here use level ranks (1, 2, 3, ...).

- max_missing:

  Numeric proportion above which a feature is flagged.

- intensity_heuristic:

  Logical. Whether to calculate the exploratory
  missingness-versus-sample-intensity correlation.

- intensity_cutoff:

  Minimum absolute correlation for an intensity-dependent flag.

- missing_threshold:

  Deprecated. Use `max_missing`.

## Value

A list with a feature-level `summary` tibble and `plot`.

## See also

[`PlotMissingData()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMissingData.md),
[`TransformFeatureMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/TransformFeatureMatrix.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("AXL", "Adiponectin", "Apolipoprotein_A1")

missingness <- AssessFeatureMissingness(df_All, variables = vars_Biomarkers)
missingness$summary
#> # A tibble: 3 × 6
#>   Variable         PctMissing IntensityCorrelation MissingnessType Flagged Note 
#>   <chr>                 <dbl>                <dbl> <chr>           <lgl>   <chr>
#> 1 AXL                       0                   NA None            FALSE   NA   
#> 2 Adiponectin               0                   NA None            FALSE   NA   
#> 3 Apolipoprotein_…          0                   NA None            FALSE   NA   
```
