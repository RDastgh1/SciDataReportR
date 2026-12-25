# Check novelty scores in a held-out sample

Use participants from the same population who were left out of model
fitting. At 0.05 on the x-axis, the curve shows the proportion of
participants with `NoveltyP <= 0.05`. The dashed line shows the expected
proportion for uniformly distributed p-values. Ties can put the curve
below the line.

## Usage

``` r
Cluster_PlotNoveltyCalibration(
  object,
  thresholds = c(0.001, 0.01, 0.05, 0.1),
  return_data = FALSE,
  ReturnData = lifecycle::deprecated()
)
```

## Arguments

- object:

  A
  [`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md)
  result with `DataWithClusters$NoveltyP`.

- thresholds:

  Cutoffs between 0 and 1 for the table. The plot uses all nonmissing
  scores regardless of the cutoffs.

- return_data:

  Set to TRUE to return the calibration table with the plot.

- ReturnData:

  Deprecated. Use `return_data`.

## Value

A ggplot. With `return_data = TRUE`, a list with `Plot` and
`CalibrationTable`. For each `threshold`, the table gives the proportion
at or below the cutoff (`observed_share`), the number of nonmissing
scores (`n`) and exact binomial 95% confidence limits (`conf_low`,
`conf_high`). If all scores are missing, `n` is zero and the estimates
are NA.

## Details

The reference scores come from cross-fitted maps. New participants are
scored on the final map, so the observed proportion can differ from the
threshold even in the same population.

## See also

[`Cluster_ExportProbabilities()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_ExportProbabilities.md),
[`Cluster_PlotMembershipNovelty()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_PlotMembershipNovelty.md)
