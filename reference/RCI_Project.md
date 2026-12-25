# Project a trained RCI object onto new data

Apply previously learned regression-based Reliable Change Index (RCI)
models to a new or expanded longitudinal dataset WITHOUT refitting
models.

## Usage

``` r
RCI_Project(
  data,
  object,
  id_var = NULL,
  Data = lifecycle::deprecated(),
  ID = lifecycle::deprecated(),
  ReturnCombinedData = TRUE,
  Object = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame.

- object:

  A SciDataReportR_RCI object created with
  [`RCI_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_CreateObject.md).

- id_var:

  Optional ID column override.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- ID:

  **Deprecated** (since 19.15.0). Use `id_var` instead.

- ReturnCombinedData:

  Append results to the original data.

- Object:

  Deprecated. Use `object`.

## Value

See
[`RCI_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_CreateObject.md).
The original models and thresholds are reused. Follow-ups without a
matching reference model are listed in `Diagnostics`. An older model
without visit-specific fits uses its original pooled fit.

## Details

Supports both wide and long data structures and returns:

- tidy longitudinal RCI values

- original data merged with projected RCI outputs

- publication-ready plots

## See also

[`RCI_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_CreateObject.md),
[`FitLongitudinalMixedModels()`](https://rdastgh1.github.io/SciDataReportR/reference/FitLongitudinalMixedModels.md)

## Examples

``` r
set.seed(42)
rci_data <- data.frame(
  id = rep(1:30, each = 2),
  visit = rep(c("Baseline", "Followup"), 30),
  Score = round(rnorm(60, mean = 50, sd = 10), 1)
)

rci <- RCI_CreateObject(
  data = rci_data,
  variables = "Score",
  DataFormat = "long",
  id_var = "id",
  VisitColumn = "visit",
  BaselineVisit = "Baseline"
)

projected <- RCI_Project(data = rci_data, object = rci, id_var = "id")
projected$Plots$Spaghetti$Score
```
