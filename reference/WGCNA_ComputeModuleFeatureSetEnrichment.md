# Interpret parent or child WGCNA modules using feature sets

Grey assignments remain in the panel but are never selected as groups.
Hubs are ranked by connectivity when available and absolute membership
otherwise.

## Usage

``` r
WGCNA_ComputeModuleFeatureSetEnrichment(
  wgcna_obj,
  collections,
  level = c("module", "submodule"),
  background = wgcna_obj$modules$Variable,
  mapped_only = FALSE,
  hub_n = 5,
  effects = NULL,
  codebook = NULL,
  ...
)
```

## Arguments

- wgcna_obj:

  A fitted WGCNA_CreateObject result.

- collections:

  Named sets accepted by FeatureSet_AnalyzeORA.

- level:

  Parent modules or submodules.

- background:

  Assay universe including grey by default.

- mapped_only:

  Restrict background to the union of input sets before size filtering.

- hub_n:

  Number of candidate hubs per group.

- effects:

  Optional feature effects named by assay.

- codebook:

  Optional feature labels.

- ...:

  Additional FeatureSet_AnalyzeORA settings.

## Value

Feature enrichment with Membership for assignments, SetMembership for
tested sets, Hubs and Plots. Missing splits return Status and no tests.

## See also

[`WGCNA_PlotModuleTraitHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_PlotModuleTraitHeatmap.md),
[`WGCNA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_CreateObject.md),
[`FeatureSet_AnalyzeORA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeORA.md)

## Examples

``` r
# \donttest{
set.seed(12)
df_Panel <- as.data.frame(matrix(rnorm(1200), nrow = 60))
vars_Panel <- names(df_Panel)
df_Panel[1:6] <- df_Panel[1:6] + rnorm(60, sd = 3)
fit <- WGCNA_CreateObject(df_Panel, vars_Panel, soft_power = 6,
  min_module_size = 4)
#> Warning: executing %dopar% sequentially: no parallel backend registered
sets <- list(PanelA = vars_Panel[1:6], PanelB = vars_Panel[7:12])
enrichment <- WGCNA_ComputeModuleFeatureSetEnrichment(fit, sets)
enrichment$Results
#> # A tibble: 2 × 26
#>   Key   Source Term  OriginalSize  Size Fraction Eligible Meets5 Meets10 Meets15
#>   <chr> <chr>  <chr>        <int> <int>    <dbl> <lgl>    <lgl>  <lgl>   <lgl>  
#> 1 Pane… Colle… Pane…            6     6        1 TRUE     TRUE   FALSE   FALSE  
#> 2 Pane… Colle… Pane…            6     6        1 TRUE     TRUE   FALSE   FALSE  
#> # ℹ 16 more variables: Group <chr>, Members <int>, Background <int>,
#> #   Hits <int>, Expected <dbl>, FoldEnrichment <dbl>, Drivers <list>,
#> #   PValue <dbl>, OddsRatio <dbl>, ConfHigh <dbl>, ConfLow <dbl>, Tests <int>,
#> #   FDR <dbl>, AdjustedPValue <dbl>, GlobalFDR <dbl>,
#> #   GlobalAdjustedPValue <dbl>
# }
```
