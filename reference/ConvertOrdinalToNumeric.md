# Prepare ordinal variables for analysis

Use ordered factors as categories or score them by level. For example,
low, moderate and high are scored 1, 2 and 3 even if the original codes
in
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
were 0, 2 and 10. Missing observations stay missing.

## Usage

``` r
ConvertOrdinalToNumeric(
  data,
  variables = NULL,
  TreatOrdinalAs = c("Continuous", "Categorical", "Both", "Exclude"),
  Relabel = TRUE,
  ReturnMetadata = FALSE,
  Data = lifecycle::deprecated(),
  Variables = lifecycle::deprecated()
)
```

## Arguments

- data:

  The data frame containing the variables.

- variables:

  Character vector of variables to consider. If `NULL`, all columns are
  considered.

- TreatOrdinalAs:

  How ordinal variables are handled: `"Continuous"`, `"Categorical"`,
  `"Both"`, or `"Exclude"`.

- Relabel:

  Logical; when `TreatOrdinalAs = "Both"`, apply descriptive labels to
  the derived categorical and continuous variables.

- ReturnMetadata:

  Logical; if `FALSE` (default), return only the transformed data frame.
  If `TRUE`, return a list containing the data, selected variables,
  ordinal variables, variable map, and treatment.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Variables:

  **Deprecated** (since 19.15.0). Use `variables` instead.

## Value

A transformed data frame, or a metadata list when
`ReturnMetadata = TRUE`.

## Handling ordinal variables

The order of the factor levels determines the ranks. For example, if
severity is recorded as None, Mild, Moderate and Severe, the ranks are
1, 2, 3 and 4. Severe is still 4 if no one reports moderate symptoms.
Use
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
first if your data contain numeric codes.

- `"Continuous"`:

  Replace the ordered factor with its ranks.

- `"Categorical"`:

  Keep the ordered factor.

- `"Both"`:

  Keep the original column and add a categorical and a numeric version.
  Use `variable_map` to find their names.

- `"Exclude"`:

  Remove the variable from the analysis list. The original column stays
  in the data frame. Use `ReturnMetadata = TRUE` and select the columns
  in `variables` to see the effect.

Using ranks as a linear predictor assumes the same change in the outcome
for each increase of one level. Use categories if the change from mild
to moderate symptoms may differ from the change from moderate to severe.

## See also

[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md),
[`CreateBinaryMapping()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateBinaryMapping.md)

## Examples

``` r
df_Visits <- data.frame(
  age = c(52, 61, 77, 48),
  severity = ordered(c("None", "Mild", "Severe", NA),
    levels = c("None", "Mild", "Moderate", "Severe"))
)
ConvertOrdinalToNumeric(df_Visits)
#>   age severity
#> 1  52        1
#> 2  61        2
#> 3  77        4
#> 4  48       NA

both <- ConvertOrdinalToNumeric(df_Visits, TreatOrdinalAs = "Both",
  ReturnMetadata = TRUE)
both$data[both$variable_map$severity]
#>   .scidr_ordinal_categorical_severity .scidr_ordinal_continuous_severity
#> 1                                None                                  1
#> 2                                Mild                                  2
#> 3                              Severe                                  4
#> 4                                <NA>                                 NA

selected <- ConvertOrdinalToNumeric(df_Visits, TreatOrdinalAs = "Exclude",
  ReturnMetadata = TRUE)
selected$data[selected$variables]
#>   age
#> 1  52
#> 2  61
#> 3  77
#> 4  48
```
