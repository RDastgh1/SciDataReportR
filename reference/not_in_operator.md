# Check which values are absent from a vector

Return `TRUE` for each value in the first vector that is absent from the
second. Use this to identify variables missing from a codebook.

## Usage

``` r
x %notin% y

x %!in% y
```

## Arguments

- x:

  Values to check.

- y:

  Reference values.

## Value

A logical vector with one entry per value in `x`.

## Details

`%notin%` and `%!in%` are equivalent spellings.

## See also

[`VariableSelection()`](https://rdastgh1.github.io/SciDataReportR/reference/VariableSelection.md),
[`Codebook_Update()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Update.md)

## Examples

``` r
c("age", "score") %notin% c("age", "sex")
#> [1] FALSE  TRUE
```
