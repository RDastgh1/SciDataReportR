# Prepare reusable calibration for a missing-variable projection

Prepare a clustering model for a cohort that is missing one or more
training variables. Save the returned model to reuse the same set of
omitted variables.

## Usage

``` r
Cluster_PrepareMask(model, mask, gaussian_bandwidth = NULL)
```

## Arguments

- model:

  A full fitted clustering model with training data and folds.

- mask:

  Character vector of training variables to omit.

- gaussian_bandwidth:

  `NULL` follows saved provenance. `"auto"` recalculates the Gaussian
  SOM bandwidth from masked cross-fitted training distances; `"stored"`
  preserves its saved value. Legacy Gaussian models without provenance
  require an explicit choice.

## Value

A copy of the fitted model with a reusable masked-reference cache.
Assign the return value to retain it across calls and serialization.

## See also

[`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md),
[`Cluster_CreateShareableModel()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_CreateShareableModel.md),
[`Cluster_PlotMaskRecovery()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMaskRecovery.md)
