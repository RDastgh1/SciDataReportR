# Transform selected features in a wide data frame

Apply the same transformation to selected numeric measurements. Compare
skewness before and after transformation to decide whether to use the
transformed values.

## Usage

``` r
TransformFeatureMatrix(
  data,
  variables = NULL,
  method = c("none", "log1p", "log2", "log10", "glog"),
  pseudocount = 1,
  glog_lambda = 1
)
```

## Arguments

- data:

  A data frame with samples in rows.

- variables:

  Character vector of numeric feature columns. Ordered factors selected
  here use level ranks (1, 2, 3, ...).

- method:

  One of `"none"`, `"log1p"`, `"log2"`, `"log10"`, or `"glog"`.

- pseudocount:

  Numeric value added before plain-log transformations.

- glog_lambda:

  Positive stabilization value. glog uses base 2 and
  `log2((x + sqrt(x^2 + glog_lambda^2)) / 2)`. log1p uses the natural
  log, log2 uses base 2 and log10 uses base 10.

## Value

A list with transformed `data`, a feature-level `summary`, and a
before/after skewness `plot`.

## See also

[`AssessFeatureMissingness()`](https://rdastgh1.github.io/SciDataReportR/reference/AssessFeatureMissingness.md),
[`PlotMissingData()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMissingData.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- c("AXL", "Adiponectin", "Apolipoprotein_A1")

# Some measurements are negative. Use the generalized log.
transformed <- TransformFeatureMatrix(
  df_All, variables = vars_Biomarkers, method = "glog"
)
transformed$summary
#> # A tibble: 3 × 4
#>   Variable          BeforeSkewness AfterSkewness Method
#>   <chr>                      <dbl>         <dbl> <chr> 
#> 1 AXL                       0.0127        -0.199 glog  
#> 2 Adiponectin               0.143          0.491 glog  
#> 3 Apolipoprotein_A1        -0.0214         0.154 glog  
```
