# Plot feature module-trait associations

Compare module associations across traits using an existing table of
effect estimates and adjusted p-values. Fit the models before calling
this function.

## Usage

``` r
WGCNA_PlotModuleTraitHeatmap(module_trait_obj)
```

## Arguments

- module_trait_obj:

  A data frame with one row per module and trait. Supply Module, Trait,
  Effect and FDR. Use comparable effect estimates across cells.
  Previously saved `feature_module_trait_obj` objects are also accepted.

## Value

A ggplot. Tile colour shows Effect and text shows the supplied FDR.

## Reading the plot

- **Rows** show modules.

- **Columns** show traits.

- **Color** shows the supplied effect estimate.

- **Shape and size** are fixed for the tiles. Numbers show FDR-adjusted
  p-values.

- **Missing cells**. A missing effect is grey. A missing FDR leaves the
  tile unlabelled.

## See also

[`WGCNA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_CreateObject.md),
[`WGCNA_ComputeModuleFeatureSetEnrichment()`](https://rdastgh1.github.io/SciDataReportR/reference/WGCNA_ComputeModuleFeatureSetEnrichment.md)

## Examples

``` r
df_Results <- data.frame(Module = c("Blue", "Brown"), Trait = "Age",
  Effect = c(0.25, -0.12), FDR = c(0.02, 0.24))
WGCNA_PlotModuleTraitHeatmap(df_Results)
```
