# Detect outliers using the Tukey IQR rule and visualize results

Identify potential outliers in a numeric variable using the Tukey
interquartile range (IQR) rule (Tukey, 1977). It returns a tibble of the
detected outlier rows and a ggplot visualization showing the variable
across groups with outlier points highlighted.

## Usage

``` r
IQROutliers(
  data,
  Variable,
  id_var = NULL,
  group = NULL,
  df = lifecycle::deprecated(),
  id = lifecycle::deprecated(),
  iqr_scope = c("overall", "within_group")
)
```

## Arguments

- data:

  A data frame or tibble containing the variable to evaluate.

- Variable:

  A string specifying the name of the numeric variable to test. Ordered
  measurements use level ranks (1, 2, 3, ...).

- id_var:

  Optional ID column. IDs appear in the outlier table and in point
  labels on hover when you use
  [`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).

- group:

  Optional grouping column. Draw one boxplot per group.

- df:

  **Deprecated** (since 19.15.0). Use `data` instead.

- id:

  **Deprecated** (since 19.15.0). Use `id_var` instead.

- iqr_scope:

  Use `"overall"` to flag observations against the full sample, even
  when the plot is grouped. Use `"within_group"` to calculate separate
  limits for each group. Rows with a missing group are excluded in this
  mode.

## Value

A list with two elements:

- `outlierdf`: a tibble containing only rows flagged as outliers,
  including the ID (when requested), variable, group (when requested),
  and outlier flag.

- `p`: a ggplot2 object showing a boxplot and jittered points colored by
  outlier status.

## Details

The outlier rule is defined as: \$\$value \< Q1 - 1.5 \* IQR \\
\textrm{or} \\ value \> Q3 + 1.5 \* IQR\$\$

Outliers are visually highlighted using jittered points colored red,
while the boxplot remains uncolored to prevent creation of a separate
outlier-only box.

Red points fall outside the selected limits. The box and whiskers always
describe the observations in each group. A point beyond a whisker can be
inside the overall limits. Missing measurements are ignored. When the
IQR is zero, values different from the common quartile are flagged.

## References

Tukey, J. W. (1977). *Exploratory Data Analysis*. Addison-Wesley.

## See also

[`Winsorize()`](https://rdastgh1.github.io/SciDataReportR/reference/Winsorize.md),
[`PlotContinuousDistributions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotContinuousDistributions.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
# Assign example IDs before filtering or sorting.
df_All$ParticipantID <- sprintf("P%03d", seq_len(nrow(df_All)))
Outliers <- IQROutliers(df_All, "Ferritin", id_var = "ParticipantID")
Outliers$outlierdf
#>   ParticipantID  Ferritin outlier
#> 1          P101 4.9282032    TRUE
#> 2          P123 0.6832816    TRUE
#> 3          P178 0.6076810    TRUE
#> 4          P296 4.9282032    TRUE
Outliers$p

if (interactive() && requireNamespace("plotly", quietly = TRUE)) {
  plotly::ggplotly(Outliers$p, tooltip = "text")
}
```
