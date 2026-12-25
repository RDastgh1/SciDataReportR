# Create a data dictionary for a data frame

Generate a stable data dictionary for a data frame using
[`codebook::skim_codebook()`](https://rubenarslan.github.io/codebook/reference/skim_codebook.html).
It is designed to work even when skim output omits type-specific summary
columns, such as numeric summaries for data frames without numeric
variables.

## Usage

``` r
Codebook_MakeDictionary(
  data,
  digits = 2,
  DataFrame = lifecycle::deprecated(),
  numdecimals = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame.

- digits:

  Number of decimals to display for numeric variables.

- DataFrame:

  **Deprecated** (since 19.15.0). Use `data` instead.

- numdecimals:

  **Deprecated** (since 19.15.0). Use `digits` instead.

## Value

A data frame with one row per variable and stable summary columns.

## References

Arslan RC (2019). How to automatically document data with the codebook
package to facilitate data re-use. Advances in Methods and Practices in
Psychological Science, 2(2), 169-187.
[doi:10.1177/2515245919838783](https://doi.org/10.1177/2515245919838783)

## See also

[`Codebook_FormattedDictionary()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_FormattedDictionary.md),
[`Codebook_CreateTemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_CreateTemplate.md)

## Examples

``` r
df <- tibble::tibble(
  group = factor(c("A", "B", "A")),
  status = c("yes", "no", "yes")
)
if (requireNamespace("codebook", quietly = TRUE)) {
  Codebook_MakeDictionary(df)
}
#> # A tibble: 2 × 14
#>   Variable Label Type      `Ordered Factor` n_missing complete_rate n_unique
#>   <chr>    <chr> <chr>     <chr>            <chr>     <chr>         <chr>   
#> 1 group    ""    factor    "FALSE"          0         1             2       
#> 2 status   ""    character " "              0         1             2       
#> # ℹ 7 more variables: `Top Counts` <chr>, Mean <chr>, Median <chr>, SD <chr>,
#> #   Min <chr>, Max <chr>, Histogram <chr>
```
