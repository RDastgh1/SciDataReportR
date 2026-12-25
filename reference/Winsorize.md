# Winsorize a numeric vector using SD or IQR thresholds

Perform winsorization on a numeric vector by capping extreme values at
calculated lower and upper thresholds. Thresholds can be based on either
standard deviation (assuming approximate normality) or interquartile
range (robust to skewed distributions).

## Usage

``` r
Winsorize(
  data,
  sdlim = 2.5,
  iqrlim = 1.5,
  method = "sd",
  side = "both",
  Data = lifecycle::deprecated(),
  ReturnDetailed = FALSE
)
```

## Arguments

- data:

  A numeric vector to be winsorized.

- sdlim:

  Numeric. Number of standard deviations for the "sd" method.

- iqrlim:

  Numeric. Multiplier for the IQR when method = "iqr" (default 1.5).

- method:

  Character string specifying the method: "sd" (default) or "iqr".

- side:

  Character string specifying which tail(s) to winsorize: "both"
  (default), "right" for high values only, or "left" for low values
  only.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- ReturnDetailed:

  Set to TRUE to review the limits and individual observations that
  changed. Defaults to FALSE.

## Value

By default, a numeric vector of the same length and in the same order.
Values beyond the selected limits are capped. Missing values stay in
their original positions. With `ReturnDetailed = TRUE`, the result is a
list with:

- `Values`: the same vector returned by the default call.

- `Thresholds`: named lower and upper limits (`Lower`, `Upper`). An
  unused or undefined limit is NA.

- `NChanged`: number of observations capped.

- `Changes`: one row per change, with the original input position
  (`Row`, starting at 1), `Original`, `Winsorized` and `Side`. An empty
  data frame means no values changed.

- `Method` and `Side`: the settings used.

## Details

Winsorization replaces extreme values with the nearest threshold value
rather than discarding them, limiting the influence of outliers while
retaining the sample size. The term originates with the statistician
Charles P. Winsor; see Dixon (1960) and Tukey (1962) for early
treatments of the estimator.

## References

Tukey, J. W. (1962). The future of data analysis. *The Annals of
Mathematical Statistics*, 33(1), 1-67.
[doi:10.1214/aoms/1177704711](https://doi.org/10.1214/aoms/1177704711)

Dixon, W. J. (1960). Simplified estimation from censored normal samples.
*The Annals of Mathematical Statistics*, 31(2), 385-391.
[doi:10.1214/aoms/1177705900](https://doi.org/10.1214/aoms/1177705900)

## See also

[`IQROutliers()`](https://rdastgh1.github.io/SciDataReportR/reference/IQROutliers.md),
[`PlotContinuousDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotContinuousDistributions.md)

## Examples

``` r
# Keep the observed and capped values in separate columns.
df_Labs <- data.frame(result = c(1, 2, 3, 4, 100, NA))
df_Labs$capped <- Winsorize(df_Labs$result, method = "iqr")
df_Labs
#>   result capped
#> 1      1      1
#> 2      2      2
#> 3      3      3
#> 4      4      4
#> 5    100      7
#> 6     NA     NA

# Which observations changed? Row 5 went from 100 to 7.
review <- Winsorize(df_Labs$result, method = "iqr", ReturnDetailed = TRUE)
review$Thresholds
#> Lower Upper 
#>    -1     7 
review$NChanged
#> [1] 1
review$Changes
#>   Row Original Winsorized  Side
#> 1   5      100          7 right
identical(review$Values, df_Labs$capped)
#> [1] TRUE

x <- c(rnorm(100), 10, 15, -12)

# SD-based winsorization
Winsorize(x, method = "sd", sdlim = 2.5)
#>   [1] -0.22859174 -0.77637805 -0.80475163 -0.22354317  0.70319155 -0.82900280
#>   [7]  1.33359220 -1.54974209  0.18466346 -0.15969467  0.78301852 -0.20218143
#>  [13]  1.53636326  0.04226837 -0.75669340  1.62750516 -1.08502683 -0.59281035
#>  [19] -1.47501372  0.25714745  0.88806787 -0.08606704  0.52672613  0.11422006
#>  [25]  1.48422865 -1.38636035 -0.38515033 -1.28940058 -0.32965927 -0.69771174
#>  [31] -1.76152570  0.80108822  0.95180336  0.16438144 -1.20667402 -0.48100768
#>  [37]  0.71421451  1.74655526 -1.10025779  0.55272826  0.30394163 -0.17458848
#>  [43]  0.96898383  0.04388832  0.15460991  0.10986648 -1.76461763  1.65620790
#>  [49]  0.39860652  0.25990290  0.53726975 -0.22303762 -1.04230977 -1.97865354
#>  [55]  0.30802509  0.23605015 -0.72190025 -0.64939937  1.95089892  0.80668062
#>  [61]  1.85343406  1.18954300 -0.13197801 -0.17087672 -1.30598992 -0.54128567
#>  [67]  1.31827786 -2.27822291  1.82302169 -0.68444194  1.88409759  1.95727615
#>  [73]  0.92806969 -0.05953293  1.86131427 -0.88098538 -0.61812817 -0.97711593
#>  [79]  0.95657062 -0.19089707 -0.40833345  0.92347765 -0.14639576 -1.24124777
#>  [85] -0.84111009 -0.44601431 -1.55283133  0.52424746 -0.07595736 -0.01894421
#>  [91] -0.19545946  1.63831435 -2.07817275  1.53791369  0.16504826 -0.93380060
#>  [97]  0.51521397  1.45372638 -0.81658208  0.39087082  6.07419329  6.07419329
#> [103] -5.77300769

# IQR-based winsorization
Winsorize(x, method = "iqr", iqrlim = 1.5)
#>   [1] -0.22859174 -0.77637805 -0.80475163 -0.22354317  0.70319155 -0.82900280
#>   [7]  1.33359220 -1.54974209  0.18466346 -0.15969467  0.78301852 -0.20218143
#>  [13]  1.53636326  0.04226837 -0.75669340  1.62750516 -1.08502683 -0.59281035
#>  [19] -1.47501372  0.25714745  0.88806787 -0.08606704  0.52672613  0.11422006
#>  [25]  1.48422865 -1.38636035 -0.38515033 -1.28940058 -0.32965927 -0.69771174
#>  [31] -1.76152570  0.80108822  0.95180336  0.16438144 -1.20667402 -0.48100768
#>  [37]  0.71421451  1.74655526 -1.10025779  0.55272826  0.30394163 -0.17458848
#>  [43]  0.96898383  0.04388832  0.15460991  0.10986648 -1.76461763  1.65620790
#>  [49]  0.39860652  0.25990290  0.53726975 -0.22303762 -1.04230977 -1.97865354
#>  [55]  0.30802509  0.23605015 -0.72190025 -0.64939937  1.95089892  0.80668062
#>  [61]  1.85343406  1.18954300 -0.13197801 -0.17087672 -1.30598992 -0.54128567
#>  [67]  1.31827786 -2.27822291  1.82302169 -0.68444194  1.88409759  1.95727615
#>  [73]  0.92806969 -0.05953293  1.86131427 -0.88098538 -0.61812817 -0.97711593
#>  [79]  0.95657062 -0.19089707 -0.40833345  0.92347765 -0.14639576 -1.24124777
#>  [85] -0.84111009 -0.44601431 -1.55283133  0.52424746 -0.07595736 -0.01894421
#>  [91] -0.19545946  1.63831435 -2.07817275  1.53791369  0.16504826 -0.93380060
#>  [97]  0.51521397  1.45372638 -0.81658208  0.39087082  3.11865629  3.11865629
#> [103] -3.05406869

# Winsorize high-value outliers only
Winsorize(x, method = "iqr", iqrlim = 1.5, side = "right")
#>   [1]  -0.22859174  -0.77637805  -0.80475163  -0.22354317   0.70319155
#>   [6]  -0.82900280   1.33359220  -1.54974209   0.18466346  -0.15969467
#>  [11]   0.78301852  -0.20218143   1.53636326   0.04226837  -0.75669340
#>  [16]   1.62750516  -1.08502683  -0.59281035  -1.47501372   0.25714745
#>  [21]   0.88806787  -0.08606704   0.52672613   0.11422006   1.48422865
#>  [26]  -1.38636035  -0.38515033  -1.28940058  -0.32965927  -0.69771174
#>  [31]  -1.76152570   0.80108822   0.95180336   0.16438144  -1.20667402
#>  [36]  -0.48100768   0.71421451   1.74655526  -1.10025779   0.55272826
#>  [41]   0.30394163  -0.17458848   0.96898383   0.04388832   0.15460991
#>  [46]   0.10986648  -1.76461763   1.65620790   0.39860652   0.25990290
#>  [51]   0.53726975  -0.22303762  -1.04230977  -1.97865354   0.30802509
#>  [56]   0.23605015  -0.72190025  -0.64939937   1.95089892   0.80668062
#>  [61]   1.85343406   1.18954300  -0.13197801  -0.17087672  -1.30598992
#>  [66]  -0.54128567   1.31827786  -2.27822291   1.82302169  -0.68444194
#>  [71]   1.88409759   1.95727615   0.92806969  -0.05953293   1.86131427
#>  [76]  -0.88098538  -0.61812817  -0.97711593   0.95657062  -0.19089707
#>  [81]  -0.40833345   0.92347765  -0.14639576  -1.24124777  -0.84111009
#>  [86]  -0.44601431  -1.55283133   0.52424746  -0.07595736  -0.01894421
#>  [91]  -0.19545946   1.63831435  -2.07817275   1.53791369   0.16504826
#>  [96]  -0.93380060   0.51521397   1.45372638  -0.81658208   0.39087082
#> [101]   3.11865629   3.11865629 -12.00000000

# Compare distributions on the same x-axis scale.

set.seed(42)
x <- c(rnorm(200, mean = 10, sd = 2), 30, 32, -8, -10)
df_Comparison <- data.frame(
  raw        = x,
  winsorized = Winsorize(x, method = "iqr", iqrlim = 1.5)
)

df_Compare <- tidyr::pivot_longer(
  df_Comparison,
  cols = dplyr::everything(),
  names_to = "Version",
  values_to = "Value"
)
df_Compare$Version <- factor(
  df_Compare$Version,
  levels = c("raw", "winsorized"),
  labels = c("Raw", "Winsorized")
)

ggplot2::ggplot(df_Compare, ggplot2::aes(x = Value)) +
  ggplot2::geom_histogram(bins = 40, na.rm = TRUE) +
  ggplot2::facet_wrap(~ Version, ncol = 1) +
  ggplot2::coord_cartesian(xlim = range(df_Comparison$raw, na.rm = TRUE)) +
  ggplot2::labs(
    title = "Winsorization pulls outliers to the limits",
    subtitle = "Both panels share the raw data's x range",
    x = "Value", y = "Count"
  ) +
  ggplot2::theme_bw()


# The four extreme values are gone from the tails and have reappeared as
# taller bars at the winsorized limits; nothing was dropped.
range(df_Comparison$raw)
#> [1] -10  32
range(df_Comparison$winsorized)
#> [1]  4.985675 15.049195
length(df_Comparison$raw) == length(df_Comparison$winsorized)
#> [1] TRUE
```
