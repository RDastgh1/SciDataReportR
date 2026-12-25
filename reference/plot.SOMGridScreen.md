# Plot a SOM grid screen

**\[superseded\]**

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) is superseded
by `x$plots$screen`.

## Usage

``` r
# S3 method for class 'SOMGridScreen'
plot(x, ncol = 1, base_size = 10, ...)
```

## Arguments

- x:

  A
  [`SOM_ScreenGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ScreenGrid.md)
  result.

- ncol:

  Number of panel columns (default 1).

- base_size:

  Base font size; labels scale with it (default 10).

- ...:

  Unused.

## Value

A ggplot.

## See also

[`SOM_ScreenGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ScreenGrid.md),
[`SOM_SelectGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_SelectGrid.md)
