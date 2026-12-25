# Per-variable misfit to the SOM map

NoveltyP asks how far a person is from their best-matching node overall.
A person can be close overall yet badly fitted on one test (typical on
five tests, extreme on one). This splits each person's misfit by
variable: the absolute residual (z-score minus the node prototype)
divided by that variable's cross-fitted training root-mean-square
residual, so 1 is a typical misfit on that test for a person the map was
not trained on. Parameter-only projections use aggregate training mean
squared residuals; individual training residuals are not required or
reconstructed.

## Usage

``` r
SOM_CheckResiduals(object, cutoff = 3)
```

## Arguments

- object:

  A finalized SOM pipeline fit (training people, cross-fitted residuals)
  or a
  [`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md)
  result of one (projected people).

- cutoff:

  Flag a person when any scaled residual exceeds this (default 3).

## Value

Tibble, one row per person with residuals: `.row_id`, `Resid_<variable>`
(scaled), `MaxResidual`, `WorstVariable` and `Flag_VariableMisfit`.

## See also

[`SOM_ExplainAssignment()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ExplainAssignment.md),
[`SOM_PlotMap()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotMap.md)
