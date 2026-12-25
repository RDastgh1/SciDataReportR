# Edit variable lists and reverse factor levels

Use `InsertValues()` and `RemoveString()` to edit a vector of variable
names. Use `ReverseFactorLevels()` to change the order of factor levels
in a data frame.

## Usage

``` r
InsertValues(vec, values, after_value, location = "after")

RemoveString(Orig, Remove)

ReverseFactorLevels(data, variables, df = lifecycle::deprecated())
```

## Arguments

- vec:

  Character vector to update.

- values:

  Values to insert, in the order supplied.

- after_value:

  A single nonmissing value in `vec`. If repeated, the first match is
  used. A missing match raises an error.

- location:

  Insert `"before"` or `"after"` the match.

- Orig:

  Original character vector.

- Remove:

  Values to remove. Absent values are ignored.

- data:

  Data frame containing the factors.

- variables:

  Names of factor columns to reverse.

- df:

  Deprecated. Use `data`.

## Value

`InsertValues()` and `RemoveString()` return a vector. Removing entries
preserves the order and duplicates of the remaining values.
`ReverseFactorLevels()` returns a data frame with the selected factor
levels reversed and the variable labels retained.

## See also

[`GetNumVars()`](https://rdastgh1.github.io/SciDataReportR/reference/VariableSelection.md)
and
[`GetCatVars()`](https://rdastgh1.github.io/SciDataReportR/reference/VariableSelection.md)
to select variables by type.

## Examples

``` r
vars_Table <- c("age", "Diagnosis", "AXL")
vars_Table <- InsertValues(vars_Table, "sex", after_value = "age")
RemoveString(vars_Table, "Diagnosis")
#> [1] "age" "sex" "AXL"

df_Data <- data.frame(group = factor(c("A", "B", "A")))
df_Reversed <- ReverseFactorLevels(df_Data, "group")
levels(df_Reversed$group)
#> [1] "B" "A"
```
