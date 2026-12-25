# Assess agreement between two measurements

Plot the difference between paired measurements against their mean. Use
measurements of the same quantity in the same units.

## Usage

``` r
PlotBlandAltman(
  data,
  Variable1,
  Variable2,
  DataFrame = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

## Arguments

- data:

  A data frame containing the variables to compare.

- Variable1:

  The name of the first variable (as a string) to compare.

- Variable2:

  The name of the second variable (as a string) to compare.

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

## Value

A list containing:

- plot:

  A ggplot2 object of the Bland-Altman plot.

- Results:

  Bias and both limits of agreement, their 95 percent confidence
  intervals and the number of complete pairs (`N`).

- stats:

  A list of Bland-Altman statistics from the BlandAltmanLeh package.

## Details

Each row is one pair. Missing values in other columns do not affect the
analysis. The bias is the mean of `Variable1` minus `Variable2`. The
approximate 95% limits of agreement are the mean difference plus or
minus 1.96 SD of the differences. Compare these limits with the largest
clinically acceptable difference. Check whether the bias or variability
changes with the magnitude of the measurements. Two methods can be
highly correlated despite a systematic difference.

## Note

Adapted from code written by Eran Shorer.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

[`BlandAltmanLeh::bland.altman.stats()`](https://rdrr.io/pkg/BlandAltmanLeh/man/bland.altman.stats.html)
calculates the bias and limits of agreement.

Lehnert B (2015). BlandAltmanLeh: Plots (Slightly Extended) Bland-Altman
Plots. R package version 0.3.1.
[doi:10.32614/CRAN.package.BlandAltmanLeh](https://doi.org/10.32614/CRAN.package.BlandAltmanLeh)

## See also

[`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md),
[`PlotAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAssociations.md)

## Examples

``` r
# Device B reads about 2 units higher than device A.
truth <- rnorm(80, mean = 100, sd = 15)
df_Methods <- data.frame(
  DeviceA = truth + rnorm(80, sd = 3),
  DeviceB = truth + 2 + rnorm(80, sd = 3),
  Site = rep(c("East", "West", NA, "West"), 20)
)
df_Methods$DeviceB[1] <- NA
result <- PlotBlandAltman(df_Methods, "DeviceA", "DeviceB")
result$plot


# All 79 pairs contribute, including those with missing site information.
result$Results[c("Term", "Estimate", "ConfLow", "ConfHigh", "N")]
#> # A tibble: 3 × 5
#>   Term                     Estimate ConfLow ConfHigh     N
#>   <chr>                       <dbl>   <dbl>    <dbl> <int>
#> 1 Lower limit of agreement    -9.46  -11.0    -7.91     79
#> 2 Bias                        -1.59   -2.49   -0.688    79
#> 3 Upper limit of agreement     6.29    4.73    7.85     79

# A device with no systematic offset but less precise measurements
df_Methods$DeviceC <- truth + rnorm(80, sd = 12)
noisy <- PlotBlandAltman(df_Methods, "DeviceA", "DeviceC")
noisy$plot

noisy$Results[c("Term", "Estimate", "ConfLow", "ConfHigh", "N")]
#> # A tibble: 3 × 5
#>   Term                     Estimate ConfLow ConfHigh     N
#>   <chr>                       <dbl>   <dbl>    <dbl> <int>
#> 1 Lower limit of agreement  -24.2    -28.9    -19.5     80
#> 2 Bias                       -0.148   -2.88     2.58    80
#> 3 Upper limit of agreement   23.9     19.2     28.6     80
cor(df_Methods$DeviceA, df_Methods$DeviceC)
#> [1] 0.7999881
```
