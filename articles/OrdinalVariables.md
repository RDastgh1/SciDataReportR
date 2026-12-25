# Working with ordinal variables

## How common are severe symptoms?

Suppose half the participants in one group report no symptoms and half
report severe symptoms. In another group, half report mild symptoms and
half report moderate symptoms. Both groups have the same mean rank. Only
one has participants who report severe symptoms. Use
`TreatOrdinalAs = "Categorical"` to compare the proportion of
participants in each category by group. Use `"Continuous"` to compare
mean severity ranks. For the mean, a change from None to Mild counts the
same as a change from Moderate to Severe. Decide whether that assumption
makes sense for your scale.

## Load packages

``` r

library(SciDataReportR)
library(dplyr)
```

## Create a labelled ordinal example

``` r

set.seed(20260802)

df_Raw <- data.frame(
  Group = factor(rep(c("Control", "Disease"), each = 45)),
  SymptomSeverity = c(
    sample(0:3, 45, replace = TRUE, prob = c(0.45, 0.30, 0.18, 0.07)),
    sample(0:3, 45, replace = TRUE, prob = c(0.12, 0.28, 0.35, 0.25))
  ),
  Age = round(stats::rnorm(90, mean = 48, sd = 12))
)

VariableTypes <- data.frame(
  Variable = c("Group", "SymptomSeverity", "Age"),
  Label = c("Participant group", "Symptom Severity", "Age (years)"),
  Type = c("Categorical", "Ordinal", "Continuous"),
  Recode = c("No", "Yes", "No"),
  Code = c(NA, "0=None;1=Mild;2=Moderate;3=Severe", NA)
)
```

> **Note**
>
> The example uses 90 simulated participants in `df_Raw` and the
> codebook `VariableTypes` defined above.

``` r

df_Revalued <- RevalueData(df_Raw, VariableTypes)$RevaluedData
levels(df_Revalued$SymptomSeverity)
```

    [1] "None"     "Mild"     "Moderate" "Severe"  

The codebook maps 0, 1, 2 and 3 to the four severity labels. Numeric
analyses use the **positions of the ordered levels**. None is 1, Mild is
2, Moderate is 3 and Severe is 4. Even if the original codes were 0, 1,
5 and 10, the ranks would still be 1 through 4.

## Comparison tables

Use `TreatOrdinalAs` to choose what to show in the table.

| Value           | Table behavior                                    |
|-----------------|---------------------------------------------------|
| `"Categorical"` | Show ordinal levels and use a categorical test.   |
| `"Continuous"`  | Summarize and compare the level ranks.            |
| `"Both"`        | Show separate categorical and continuous entries. |
| `"Exclude"`     | Leave ordered factors out of the analysis.        |

``` r

tbl_Categorical <- MakeComparisonTable(
  data = df_Revalued,
  group_var = "Group",
  variables = "SymptomSeverity",
  TreatOrdinalAs = "Categorical"
)

tbl_Categorical
```

[TABLE]

Comparison by Participant group (values: mean (SD)). {.table .gt_table
.caption-top style="width:100%;" quarto-bootstrap="false"}

``` r

tbl_Continuous <- MakeComparisonTable(
  data = df_Revalued,
  group_var = "Group",
  variables = "SymptomSeverity",
  TreatOrdinalAs = "Continuous"
)

tbl_Continuous
```

[TABLE]

Comparison by Participant group (values: mean (SD)). {.table .gt_table
.caption-top quarto-bootstrap="false"}

``` r

tbl_Both <- MakeComparisonTable(
  data = df_Revalued,
  group_var = "Group",
  variables = "SymptomSeverity",
  TreatOrdinalAs = "Both"
)

tbl_Both
```

[TABLE]

Comparison by Participant group (values: mean (SD)). {.table .gt_table
.caption-top style="width:100%;" quarto-bootstrap="false"}

With `TreatOrdinalAs = "Both"`, the original data are not changed. The
table uses temporary analysis columns and displays them as **Symptom
Severity (categorical)** and **Symptom Severity (continuous)**. With
`Relabel = FALSE`, the same entries use the raw variable name instead:
`SymptomSeverity (categorical)` and `SymptomSeverity (continuous)`.

## Plotting options

Choose the plot based on the question you want to answer.

| Function | Ordinal parameter | Valid values |
|----|----|----|
| [`PlotCategoricalDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCategoricalDistributions.md) | `TreatOrdinalAs` | `"Categorical"`, `"Exclude"` |
| [`PlotContinuousDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotContinuousDistributions.md) | `TreatOrdinalAs` | `"Continuous"`, `"Exclude"` |
| [`PlotCorrelationsHeatmap()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotCorrelationsHeatmap.md) | `TreatOrdinalAs` | `"Continuous"`, `"Exclude"` |
| [`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md) | `TreatOrdinalAs` | all four values |

Use separate plots to see the number of people in each category and the
distribution of ranks.

``` r

PlotCategoricalDistributions(
  data = df_Revalued,
  variables = "SymptomSeverity",
  TreatOrdinalAs = "Categorical"
)
```

![](OrdinalVariables_files/figure-html/CategoricalOrdinalDistribution-1.png)

``` r

PlotContinuousDistributions(
  data = df_Revalued,
  variables = "SymptomSeverity",
  TreatOrdinalAs = "Continuous"
)
```

![](OrdinalVariables_files/figure-html/ContinuousOrdinalDistribution-1.png)

## Compare ranks and categories in the same matrix

For an example with a larger biomarker panel, see the [mining matrix
vignette](https://rdastgh1.github.io/SciDataReportR/articles/PlotMiningMatrix.md).

With `TreatOrdinalAs = "Both"`,
[`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)
compares the categories and the ranks with age and group separately. It
skips the comparison of severity with its own ranks.

``` r

vars_Mining <- c("Group", "SymptomSeverity", "Age")

MiningObj <- PlotMiningMatrix(
  data = df_Revalued,
  outcome_vars = vars_Mining,
  TreatOrdinalAs = "Both",
  Relabel = TRUE
)

MiningObj$Unadjusted$plot
```

![](OrdinalVariables_files/figure-html/OrdinalMiningMatrix-1.png)

Look for **Symptom Severity (categorical)** and **Symptom Severity
(continuous)**. Use `MiningObj$Results` to check the test and sample
size for each pair.

## Reproducibility

``` r

# save.image()
print(sessionInfo())
```
