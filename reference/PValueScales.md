# Color and fill scales for p-values

Use `scale_color_pvalue()` for points and lines and
`scale_fill_pvalue()` for bars and heatmap cells. Supply p-values on
their original scale. The color scale gives more space to values near
0.05, 0.01 and 0.001. Colors become less saturated above 0.05.

## Usage

``` r
scale_color_pvalue(
  palette = "inferno",
  direction = -1,
  name = "P-value",
  breaks = c(1, 0.1, 0.05, 0.01, 0.001, 1e-05, 1e-08),
  labels = .format_pvalue_labels,
  limits = c(1e-08, 1),
  na.value = "grey80",
  guide = NULL,
  ...
)

scale_fill_pvalue(
  palette = "inferno",
  direction = -1,
  name = "P-value",
  breaks = c(1, 0.1, 0.05, 0.01, 0.001, 1e-05, 1e-08),
  labels = .format_pvalue_labels,
  limits = c(1e-08, 1),
  na.value = "grey80",
  guide = NULL,
  ...
)
```

## Arguments

- palette:

  Either `"inferno"` or `"viridis"`.

- direction:

  With `-1`, smaller p-values have darker colors. Use `1` to reverse the
  palette.

- name:

  Legend title.

- breaks:

  P-values to show on the legend.

- labels:

  Function or character vector for the legend labels.

- limits:

  Range of p-values. Values outside the range use the color at the
  nearest limit.

- na.value:

  Color for missing values.

- guide:

  Legend guide. The default is a taller color bar. Use `"colourbar"` for
  the standard ggplot2 color bar.

- ...:

  Additional arguments to
  [`ggplot2::continuous_scale()`](https://ggplot2.tidyverse.org/reference/continuous_scale.html).

## Value

A continuous ggplot2 scale.

## References

Both scales use
[`ggplot2::continuous_scale()`](https://ggplot2.tidyverse.org/reference/continuous_scale.html).

Wickham H (2016). ggplot2: Elegant Graphics for Data Analysis.
Springer-Verlag New York. ISBN 978-3-319-24277-4.
[doi:10.1007/978-3-319-24277-4](https://doi.org/10.1007/978-3-319-24277-4)

## See also

[ColorScales](https://rdastgh1.github.io/SciDataReportR/reference/ColorScales.md),
[`SciDataPalette()`](https://rdastgh1.github.io/SciDataReportR/reference/SciDataPalette.md),
[`geom_starcaption()`](https://rdastgh1.github.io/SciDataReportR/reference/geom_starcaption.md)

## Examples

``` r
df_Results <- data.frame(
  Measure = c("Age", "Education", "Visit"),
  Estimate = c(-0.4, 0.3, 0.1),
  PValue = c(0.002, 0.03, 0.25)
)
ggplot2::ggplot(df_Results, ggplot2::aes(Estimate, Measure, color = PValue)) +
  ggplot2::geom_point(size = 3) +
  scale_color_pvalue()


ggplot2::ggplot(df_Results, ggplot2::aes(Estimate, Measure, fill = PValue)) +
  ggplot2::geom_col() +
  scale_fill_pvalue()
```
