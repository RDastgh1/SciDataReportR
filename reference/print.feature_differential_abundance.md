# Print a feature differential abundance object

Display a summary of the fitted differential abundance analysis. Use
`ResultsTable` to work with the individual feature estimates.

## Usage

``` r
# S3 method for class 'feature_differential_abundance'
print(x, ...)
```

## Arguments

- x:

  A `feature_differential_abundance` object, as returned by
  [`DifferentialAbundance_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/DifferentialAbundance_Analyze.md).

- ...:

  Unused.

## Value

`x`, invisibly.

## See also

[`DifferentialAbundance_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/DifferentialAbundance_Analyze.md),
[`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md)

## Examples

``` r
# \donttest{
set.seed(3)
df_Panel <- data.frame(Group = rep(c("Case", "Control"), each = 20),
  matrix(rnorm(800), nrow = 40))
df_Panel$X1 <- df_Panel$X1 + 2 * (df_Panel$Group == "Case")
fit <- DifferentialAbundance_Analyze(df_Panel, paste0("X", 1:20),
  "Group", reference = "Control")
print(fit)
#> <feature_differential_abundance>
#>   Predictor: Group (group)
#>   Samples:   40 (0 dropped for incomplete design)
#>   Tested:    20 features, 0 excluded
#>   Case vs Control: 1 with FDR < 0.05 (2 with P < 0.05)
# }
```
