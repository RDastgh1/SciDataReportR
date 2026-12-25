# Project PEER scores onto new data

Uses the fitted feature order, scaling and missing-data policy without
refitting. All training features and adjustment columns are required.
The peer package is only needed for fitting. Review the training
ProjectionAgreement before use. Projection uses a unit normal factor
prior and fixed training posterior mean weights and noise precisions. It
ignores weight uncertainty and holds known covariates fixed. Scores are
approximate and may differ from fitted scores.

## Usage

``` r
PEER_Project(data, PEERInput, ReturnCombinedData = TRUE)
```

## Arguments

- data:

  Data frame of new observations.

- PEERInput:

  Full fitted object from
  [`PEER_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PEER_CreateObject.md).

- ReturnCombinedData:

  If TRUE, append scores to the original data in input order.
  Projections use the fitted score names. Excluded rows retain NA
  scores. If a column already exists, the score gets a suffix such as
  `_2`. See `ScoreNames`. FALSE leaves `CombinedData` NULL and keeps the
  scores and fitted model.

## Value

A ProjectPEERObj with Scores, CombinedData, LoadingsUsed, PEERObj,
VarsUsed, Center, Scale, Preprocessing and Mode. Excluded rows retain NA
scores.

## See also

[`PEER_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PEER_CreateObject.md),
[`PlotEmbedding()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotEmbedding.md)

## Examples

``` r
if (FALSE) { # requireNamespace("peer", quietly = TRUE)
# \donttest{
data(SimulatedPhenotypeData)
df_Training <- subset(SimulatedPhenotypeData, Cohort == "Training")
vars_Panel <- paste0("Var", 1:6)
fit <- PEER_CreateObject(df_Training, variables = vars_Panel, numFactors = 2)
df_New <- subset(SimulatedPhenotypeData, Cohort == "Projection")
projected <- PEER_Project(df_New, fit)
head(projected$Scores)
# }
}
```
