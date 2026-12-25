# Create a Reliable Change Index (RCI) object

Learn regression-based Reliable Change Index (RCI) models relative to a
user-defined reference visit and calculate projected RCI values.

## Usage

``` r
RCI_CreateObject(
  data,
  variables,
  DataFormat = c("wide", "long"),
  id_var,
  Method = "regression",
  BaselineSpecifier = NULL,
  FollowupSpecifier = NULL,
  SpecifierPosition = c("suffix", "prefix"),
  VisitColumn = NULL,
  VisitOrder = NULL,
  BaselineVisit = NULL,
  Confidence = 0.95,
  Relabel = TRUE,
  Data = lifecycle::deprecated(),
  Variables = lifecycle::deprecated(),
  ID = lifecycle::deprecated(),
  ReturnCombinedData = TRUE,
  visit_map = NULL
)
```

## Arguments

- data:

  A data frame.

- variables:

  Character vector of canonical variable names.

- DataFormat:

  Either "wide" or "long".

- id_var:

  ID column.

- Method:

  Currently only "regression" is supported.

- BaselineSpecifier:

  Baseline visit identifier for wide data.

- FollowupSpecifier:

  Follow-up visit identifier for wide data.

- SpecifierPosition:

  Either "suffix" or "prefix".

- VisitColumn:

  Visit column for long data.

- VisitOrder:

  Optional ordering of visits.

- BaselineVisit:

  Reference visit used for RCI calculations.

- Confidence:

  Confidence interval threshold.

- Relabel:

  Logical; use variable labels when available.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

- ID:

  **Deprecated** (since 19.15.0). Use `id_var` instead.

- ReturnCombinedData:

  Append scores and classifications to the original rows.

- visit_map:

  Optional named list for wide data, one entry per variable. Give exact
  column names by visit. For example, supply
  `list(CRP = c(BL = "CRP_BL", FU6 = "CRP_FU6"))` with
  `BaselineVisit = "BL"`. This replaces the specifiers and is saved for
  projection.

## Value

A SciDataReportR_RCI object. `RCIValues` contains scored pairs. `Scores`
and optional `CombinedData` follow input order, with missing scores for
baseline and excluded rows. `GeneratedVariables` lists the new columns.
`RCIValues$OutsideReferenceRange` flags baseline values outside the
range used to fit that visit's model. `Diagnostics` reports exclusions
and model status by variable and visit. `Models` stores the fits by
variable and, in `ByVisit`, by follow-up. `Variables`, `Metadata` and
`Plots` contain labels, settings and figures.

## Details

Supports both wide and long longitudinal data structures.

Long format is recommended for datasets with more than two visits.

Supply one row per participant and visit in long data, or one row per
participant in wide data. For example, use `BaselineSpecifier = "_BL"`
and `FollowupSpecifier = "_FU"` for columns like CRP_BL, CRP_FU6 and
CRP_FU12. Automatic matching accepts the exact follow-up specifier or a
numeric visit suffix. Other matching columns such as CRP_FU6_flag are
reported and excluded. Use `visit_map` for other naming conventions.

Each follow-up is regressed on baseline separately for each variable.
The intercept and slope capture the change expected in the reference
group at that visit, including any average practice effect. Visit labels
determine the interval. Individual differences in elapsed time are not
modeled. Use at least five complete pairs with variation in baseline and
residuals.

The RCI is the observed minus predicted follow-up divided by the
reference residual standard deviation. With `Confidence = 0.95`, an RCI
of 2 is a reliable increase. An increase may represent worsening for
symptom scores. These are normal cutoffs for standardized residuals, not
prediction intervals. In-sample classifications are descriptive. Use
[`RCI_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_Project.md)
for new data.

## References

The regression model uses
[`stats::lm()`](https://rdrr.io/r/stats/lm.html).

R Core Team (2026). R: A Language and Environment for Statistical
Computing. R Foundation for Statistical Computing, Vienna, Austria.

## See also

[`RCI_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/RCI_Project.md),
[`FitLongitudinalMixedModels()`](https://rdastgh1.github.io/SciDataReportR/reference/FitLongitudinalMixedModels.md)

## Examples

``` r
# Simulate a baseline visit and two follow-ups.
df_Visits <- expand.grid(ID = 1:30, Visit = c("Baseline", "Month 3", "Month 6"))
baseline <- rep(65:79, 2)
df_Visits$Pulse <- baseline[df_Visits$ID] + rep(c(0, 1, -2, 2, -1, 3, -3),
  length.out = nrow(df_Visits))
df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == "Month 3"] <- 96
df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == "Month 6"] <- 51
rci <- RCI_CreateObject(
  data = df_Visits, variables = "Pulse", DataFormat = "long",
  id_var = "ID", VisitColumn = "Visit", BaselineVisit = "Baseline"
)

# Individual trajectories across visits
rci$Plots$Spaghetti$Pulse


# Participant-level reliable-change values
rci$Plots$Waterfall$Pulse


# Baseline values relative to reliable change
rci$Plots$Quadrant$Pulse
```
