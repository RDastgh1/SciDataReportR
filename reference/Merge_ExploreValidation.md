# Explore merge validation results interactively

Create an interactive HTML dashboard from a
[`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md)
result object. Review the merge using a traffic-light checks table (with
rows/columns/unique-key context folded in as informational rows), a
coverage explorer, an expandable duplicate-variable conflict explorer,
and suggested actions.

## Usage

``` r
Merge_ExploreValidation(
  MergeObj,
  title = "Merge validation explorer",
  top_n = 10,
  TableHeight = 350,
  Detail = c("Compact", "Full"),
  TopN = lifecycle::deprecated(),
  Title = lifecycle::deprecated()
)
```

## Arguments

- MergeObj:

  A list returned by
  [`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md).

- title:

  Character title shown at the top of the dashboard. Default is
  `"Merge validation explorer"`.

- top_n:

  Integer number of example variables or records to show in previews and
  expanded sections. Default is `10`.

- TableHeight:

  Height in pixels for scrollable reactable tables. Default is `350`.

- Detail:

  Either `"Compact"` (default) or `"Full"`. In `"Compact"` mode, the
  coverage explorer and conflicts explorer render as collapsed
  click-to-expand accordion sections labeled with their item counts. In
  `"Full"` mode, the same sections are expanded by default. In both
  modes, sections with nothing to show (no unmatched keys, no duplicated
  variables, no suggested actions) are omitted entirely.

- TopN:

  Deprecated. Use `top_n`.

- Title:

  Deprecated. Use `title`.

## Value

An
[`htmltools::tagList()`](https://rstudio.github.io/htmltools/reference/tagList.html)
object containing an interactive dashboard.

## Details

View the interactive HTML report in the RStudio Viewer, Quarto, R
Markdown, Shiny, or saved as HTML. If needed in an interactive console,
wrap the result with
[`htmltools::browsable()`](https://rstudio.github.io/htmltools/reference/browsable.html).
The reference page uses a static preview because pkgdown cannot host the
live dashboard.

## Dashboard preview

![Merge validation dashboard showing merge checks, coverage review, and
recommended actions](figures/ExploreMergeValidation.png)

## References

The interactive table uses
[`reactable::reactable()`](https://glin.github.io/reactable/reference/reactable.html).

Lin G (2025). reactable: Interactive Data Tables for R. R package
version 0.4.5.
[doi:10.32614/CRAN.package.reactable](https://doi.org/10.32614/CRAN.package.reactable)

## See also

[`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md),
[`Merge_SafeMerge()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_SafeMerge.md),
[`Merge_PlotValidation()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_PlotValidation.md)

## Examples

``` r
set.seed(1)
left  <- data.frame(id = 1:50, x = rnorm(50))
right <- data.frame(id = 1:50, y = rnorm(50))
merged <- merge(left, right, by = "id")

validation <- Merge_Validate(left, right, merged, keys = "id")

# Render the interactive dashboard in an HTML report, Shiny app, Viewer,
# or standalone HTML file.
dashboard <- Merge_ExploreValidation(validation)
```
