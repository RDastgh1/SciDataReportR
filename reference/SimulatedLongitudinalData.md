# Fictional longitudinal observations and codebook

Use these fully simulated data to practice working with repeated visits,
missing measurements and mixed variable types. All groups, symptoms and
scores are fictional. The data do not describe a real study.

## Usage

``` r
data(SimulatedLongitudinalData)
  data(SimulatedLongitudinalVariableTypes)
```

## Format

`SimulatedLongitudinalData` has 1,312 attended visits and 44 columns.
The 300 participants each have a baseline visit. Follow-up visits are
scheduled at 3, 6, 12 and 18 months. The combination of `ID` and `Visit`
identifies each row.

- ID, Group, Site:

  Participant identifier, study group and site.

- Visit:

  Scheduled month, with zero for baseline.

- VisitDate, DaysSinceBaseline:

  Observed date and elapsed days.

- Dropout:

  One on the last observed visit for a participant who withdrew early,
  zero otherwise.

- Symptom_A to Symptom_Q:

  Binary responses, zero for no and one for yes.

- Severity_A to Severity_F:

  Ordered responses from zero (none) to three (high).

- Score_A to Score_H:

  Continuous scores. Higher scores indicate greater burden.

- Measure_A to Measure_F:

  Continuous measurements in arbitrary units.

`SimulatedLongitudinalVariableTypes` has one row per variable with the
name, label, category, type, value mapping, missing code, recode flag
and notes.

## Details

Missed visits have no row. Missing answers at an attended visit are
`NA`. Use
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
to attach labels and decode responses. Select one visit for independent
participant comparisons. Use elapsed days to plot actual visit timing.

## See also

[`PlotTimeSwimmer()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotTimeSwimmer.md),
[`PlotDirectionalHeatmaps()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotDirectionalHeatmaps.md)

## Examples

``` r
data(SimulatedLongitudinalData)
data(SimulatedLongitudinalVariableTypes)
df_Visits <- RevalueData(
  SimulatedLongitudinalData, SimulatedLongitudinalVariableTypes
)$RevaluedData
df_Baseline <- subset(df_Visits, Visit == "Baseline")
table(df_Baseline$Group, df_Baseline$Site)
#>          
#>           Site A Site B Site C
#>   Group A     31     37     32
#>   Group B     36     37     27
#>   Group C     33     26     41
table(df_Visits$Visit, df_Visits$Dropout)
#>           
#>             No Yes
#>   Baseline 300   0
#>   Month 3  263  15
#>   Month 6  239  17
#>   Month 12 210  40
#>   Month 18 228   0
```
