# Plot feature WGCNA soft-threshold diagnostics

Compare network fit and connectivity across candidate powers to help
choose the soft threshold for WGCNA.

## Usage

``` r
WGCNA_PlotSoftThreshold(wgcna_obj)
```

## Arguments

- wgcna_obj:

  A fitted WGCNA object.

## Value

A ggplot object.

## See also

[`WGCNA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_CreateObject.md),
[`WGCNA_PlotDendrogram()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_PlotDendrogram.md)

## Examples

``` r
# \donttest{
set.seed(12)
df_Panel <- as.data.frame(matrix(rnorm(1200), nrow = 60))
vars_Panel <- names(df_Panel)
df_Panel[1:6] <- df_Panel[1:6] + rnorm(60, sd = 3)
fit <- WGCNA_CreateObject(df_Panel, vars_Panel, soft_power = 6,
  min_module_size = 4)
WGCNA_PlotSoftThreshold(fit)

# }
```
