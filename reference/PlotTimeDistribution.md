# Plot Time Distribution

Plot the distribution of time-based data.

## Usage

``` r
PlotTimeDistribution(
  data,
  DateVariable = "Date",
  Data = lifecycle::deprecated()
)
```

## Arguments

- data:

  The data frame containing the time-based data.

- DateVariable:

  The name of the column in the data frame containing the date
  information. Default is "Date".

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

## Value

A ggplot object displaying the distribution of time-based data.

## References

The distribution and dot layers use
[`ggdist::stat_halfeye()`](https://mjskay.github.io/ggdist/reference/stat_halfeye.html)
and
[`ggdist::stat_dots()`](https://mjskay.github.io/ggdist/reference/stat_dots.html).

Kay M (2024). ggdist: Visualizations of Distributions and Uncertainty in
the Grammar of Graphics. IEEE Transactions on Visualization and Computer
Graphics, 30(1), 414-424.
[doi:10.1109/TVCG.2023.3327195](https://doi.org/10.1109/TVCG.2023.3327195)

## See also

[`PlotSwimmerTransitions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSwimmerTransitions.md),
[`PlotTimeSwimmer()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotTimeSwimmer.md),
[`SummarizeTransitions()`](https://rdastgh1.github.io/SciDataReportR/reference/SummarizeTransitions.md)

## Examples

``` r
set.seed(1)
df <- data.frame(
  Date = as.Date("2024-01-01") + sample(0:364, 200, replace = TRUE)
)

PlotTimeDistribution(df, DateVariable = "Date")
```
