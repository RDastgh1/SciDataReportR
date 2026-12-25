# Plot a feature WGCNA dendrogram

Inspect how features cluster together in the network. The color below
each feature identifies its assigned module. Grey indicates unassigned
features.

## Usage

``` r
WGCNA_PlotDendrogram(wgcna_obj)
```

## Arguments

- wgcna_obj:

  A `feature_wgcna_obj`.

## Value

Invisibly returns `wgcna_obj` after drawing base graphics.

## References

[`WGCNA::plotDendroAndColors()`](https://rdrr.io/pkg/WGCNA/man/plotDendroAndColors.html)
draws the dendrogram and module assignments.

Langfelder P, Horvath S (2008). WGCNA: an R package for weighted
correlation network analysis. BMC Bioinformatics, 9, 559.
[doi:10.1186/1471-2105-9-559](https://doi.org/10.1186/1471-2105-9-559)

## See also

[`WGCNA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_CreateObject.md),
[`WGCNA_PlotSoftThreshold()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_PlotSoftThreshold.md)

## Examples

``` r
# \donttest{
set.seed(12)
df_Panel <- as.data.frame(matrix(rnorm(1200), nrow = 60))
vars_Panel <- names(df_Panel)
df_Panel[1:6] <- df_Panel[1:6] + rnorm(60, sd = 3)
fit <- WGCNA_CreateObject(df_Panel, vars_Panel, soft_power = 6,
  min_module_size = 4)
WGCNA_PlotDendrogram(fit)

# }
```
