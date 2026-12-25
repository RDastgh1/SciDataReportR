# Explore dataset comparison results interactively

Create an interactive HTML dashboard from a
[`Dataset_Compare()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_Compare.md)
result object. Review dataset changes using summary cards, a
traffic-light checks table, and an expandable variable-change explorer
that shows side-by-side old and new values for modified cells.

## Usage

``` r
Dataset_ExploreComparison(
  CompareObj,
  title = "Dataset comparison explorer",
  top_n = 10,
  TopN = lifecycle::deprecated(),
  Title = lifecycle::deprecated()
)
```

## Arguments

- CompareObj:

  A list returned by
  [`Dataset_Compare()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_Compare.md).

- title:

  Character title shown at the top of the dashboard. Default is
  `"Dataset comparison explorer"`.

- top_n:

  Integer number of example variables or records to show in previews and
  expanded sections. Default is `10`.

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
Markdown, Shiny, or standalone HTML. The reference page uses a static
preview because pkgdown cannot host the live dashboard.

## Dashboard preview

![Dataset comparison dashboard showing summary cards, validation checks,
and variable-change explorer](figures/ExploreDatasetComparison.png)

## References

The interactive table uses
[`reactable::reactable()`](https://glin.github.io/reactable/reference/reactable.html).

Lin G (2025). reactable: Interactive Data Tables for R. R package
version 0.4.5.
[doi:10.32614/CRAN.package.reactable](https://doi.org/10.32614/CRAN.package.reactable)

## See also

[`Dataset_Compare()`](https://rdastgh1.github.io/SciDataReportR/reference/Dataset_Compare.md)

## Examples

``` r
data(SampleData)

old_data <- cbind(id = seq_len(nrow(SampleData)), SampleData)
new_data <- old_data[-c(1, 2), ]
new_data$MMP7[1:12] <- new_data$MMP7[1:12] * 1.15
new_data$tau[20:35] <- new_data$tau[20:35] + 5
new_data$QualityReview <- ifelse(seq_len(nrow(new_data)) %% 3 == 0, "Review", "Pass")
new_data$Smoker <- NULL
new_data <- rbind(
  new_data,
  transform(new_data[1, ], id = max(old_data$id) + 1, QualityReview = "New record")
)

comparison <- Dataset_Compare(old_data, new_data, keys = "id")

# Render the dashboard in an HTML report, Shiny app, Viewer, or HTML file
dashboard <- Dataset_ExploreComparison(comparison, top_n = 8)
```
