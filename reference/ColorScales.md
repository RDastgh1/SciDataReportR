# Color scales for categorical variables

Apply
[`SciDataPalette()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataPalette.md)
to categorical groups in a ggplot. Use `scale_color_SciData()` for
points, lines and outlines and `scale_fill_SciData()` for filled areas,
bars and boxes.

## Usage

``` r
scale_color_SciData(...)

scale_fill_SciData(...)
```

## Arguments

- ...:

  Additional arguments to
  [`ggplot2::scale_color_manual()`](https://ggplot2.tidyverse.org/reference/scale_manual.html)
  or
  [`ggplot2::scale_fill_manual()`](https://ggplot2.tidyverse.org/reference/scale_manual.html).
  The palette supplies `values`.

## Value

A discrete ggplot2 scale.

## References

These functions supply the SciDataReportR palette to
[`ggplot2::scale_color_manual()`](https://ggplot2.tidyverse.org/reference/scale_manual.html)
and
[`ggplot2::scale_fill_manual()`](https://ggplot2.tidyverse.org/reference/scale_manual.html).

Wickham H (2016). ggplot2: Elegant Graphics for Data Analysis.
Springer-Verlag New York. ISBN 978-3-319-24277-4.
[doi:10.1007/978-3-319-24277-4](https://doi.org/10.1007/978-3-319-24277-4)

## See also

[`SciDataPalette()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataPalette.md),
[PValueScales](https://rdastgh1.github.io/SciDataReportR/reference/PValueScales.md),
[`geom_starcaption()`](https://rdastgh1.github.io/SciDataReportR/reference/geom_starcaption.md)

## Examples

``` r
ggplot2::ggplot(iris, ggplot2::aes(Sepal.Length, Sepal.Width, color = Species)) +
  ggplot2::geom_point() +
  scale_color_SciData()


ggplot2::ggplot(iris, ggplot2::aes(Species, Sepal.Length, fill = Species)) +
  ggplot2::geom_boxplot() +
  scale_fill_SciData()
```
