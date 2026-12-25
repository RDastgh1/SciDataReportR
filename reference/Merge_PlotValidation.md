# Plot merge validation diagnostics

Create diagnostic plots from a
[`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md)
result. The plots show validation check status, key coverage,
join-variable auditing, duplicate-variable agreement, and
duplicate-variable conflict counts. Use this after running
[`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md)
to quickly inspect whether a merged dataset appears trustworthy.

## Usage

``` r
Merge_PlotValidation(
  MergeObj,
  Plot = c("All", "Checks", "Coverage", "JoinAudit", "Agreement", "Conflicts"),
  interactive = TRUE,
  Interactive = lifecycle::deprecated()
)
```

## Arguments

- MergeObj:

  A list returned by
  [`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md).

- Plot:

  Character value specifying which plot to return. Options are `"All"`,
  `"Checks"`, `"Coverage"`, `"JoinAudit"`, `"Agreement"`, and
  `"Conflicts"`. Default is `"All"`.

- interactive:

  Logical; if `TRUE`, plots are converted to interactive `plotly`
  objects using
  [`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).
  Default is `TRUE`.

- Interactive:

  **Deprecated** (since 19.15.0). Use `interactive` instead.

## Value

If `Plot = "All"`, a named list of plots. Otherwise, a single plot
object. Plot objects are either `ggplot` objects or `plotly`
htmlwidgets, depending on `Interactive`.

## Details

The function expects the object returned by
[`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md).
It does not re-run any merge validation checks.

## References

Interactive plots use
[`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).

Sievert C (2020). Interactive Web-Based Data Visualization with R,
plotly, and shiny. Chapman and Hall/CRC. ISBN 9781138331457.
[doi:10.1201/9780429447273](https://doi.org/10.1201/9780429447273)

## See also

[`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md),
[`Merge_SafeMerge()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SafeMerge.md),
[`Merge_ExploreValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_ExploreValidation.md)

## Examples

``` r
set.seed(1)

# `site` comes from both sources and disagrees, leaving a site.x/site.y pair
left <- data.frame(
  id = 1:50,
  site = sample(c("A", "B"), 50, replace = TRUE),
  x = rnorm(50)
)
right <- data.frame(
  id = c(1:45, 101:105),
  site = sample(c("A", "B"), 50, replace = TRUE),
  y = rnorm(50)
)
merged <- merge(left, right, by = "id")

validation <- Merge_Validate(left, right, merged, keys = "id")

diagnostics <- Merge_PlotValidation(
  validation,
  Plot = "All",
  interactive = FALSE
)

# Merge-check status, key coverage, join audit, agreement, and conflicts
diagnostics$Checks

diagnostics$Coverage

diagnostics$JoinAudit

diagnostics$Agreement

diagnostics$Conflicts
```
