# Formatted decision table for a SOM grid screen

Review the candidate map sizes from
[`SOM_ScreenGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ScreenGrid.md).
Check how many nodes are empty or contain only one participant before
selecting a grid.

## Usage

``` r
SOM_GridDecisionTable(x)
```

## Arguments

- x:

  A `SOMGridScreen` object.

## Value

A data frame with one row per screened side: map measures and pass/fail
on selection criteria and a descriptive noise comparison.

## See also

[`SOM_ScreenGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ScreenGrid.md),
[`SOM_SelectGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_SelectGrid.md)
