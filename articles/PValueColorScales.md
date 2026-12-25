# Threshold-aware p-value color scales

``` r

library(SciDataReportR)
library(ggplot2)
library(dplyr)
```

On a linear scale from 0 to 1, p-values of 0.001 and 0.05 can look
almost identical. Use
[`scale_color_pvalue()`](https://rdastgh1.github.io/SciDataReportR/reference/PValueScales.md)
for points and lines or
[`scale_fill_pvalue()`](https://rdastgh1.github.io/SciDataReportR/reference/PValueScales.md)
for filled areas to show more detail around 0.05, 0.01 and 0.001.

Supply p-values on their original scale. If the y-axis shows
`-log10(p)`, map color to the original p-value. The scale changes how
the values are displayed. It does not adjust for multiple comparisons.

For example, a raw p-value of 0.01 has a height of 2 on a `-log10(p)`
axis. Pass 0.01 to the color scale. If the question is which results
remain significant after correction, map color to the adjusted p-value
and identify the adjustment in the legend.

## Basic usage

Use
[`scale_color_pvalue()`](https://rdastgh1.github.io/SciDataReportR/reference/PValueScales.md)
when a raw p-value is mapped to `color`.

``` r

df_ColorExample <- data.frame(
  Estimate = seq(-2, 2, length.out = 80),
  PValue = 10^seq(0, -8, length.out = 80)
)

ggplot(
  df_ColorExample,
  aes(x = Estimate, y = 1, color = PValue)
) +
  geom_point(size = 3) +
  scale_color_pvalue() +
  theme_minimal() +
  labs(x = "Estimate", y = NULL)
```

![](PValueColorScales_files/figure-html/BasicColorScale-1.png)

Use
[`scale_fill_pvalue()`](https://rdastgh1.github.io/SciDataReportR/reference/PValueScales.md)
when the p-value controls a filled geometry.

``` r

df_FillExample <- expand.grid(
  Outcome = paste("Outcome", 1:4),
  Marker = paste("Marker", 1:5)
) %>%
  dplyr::mutate(PValue = 10^seq(0, -6, length.out = dplyr::n()))

ggplot(
  df_FillExample,
  aes(x = Marker, y = Outcome, fill = PValue)
) +
  geom_tile(color = "white") +
  scale_fill_pvalue() +
  theme_minimal() +
  labs(x = NULL, y = NULL)
```

![](PValueColorScales_files/figure-html/BasicFillScale-1.png)

## Volcano plot example

In a volcano plot, the y-axis and color serve different purposes. The
y-axis uses `-log10(PValue)` to place stronger evidence higher on the
plot. The color scale must still receive the raw `PValue`, because the
p-value scale performs its own threshold-aware mapping and displays raw
values in the legend.

``` r

set.seed(2026)

df_Volcano <- data.frame(
  Feature = paste0("Feature_", seq_len(250)),
  log2FoldChange = stats::rnorm(250),
  PValue = 10^stats::runif(250, min = -7, max = 0)
)

ggplot(
  df_Volcano,
  aes(
    x = log2FoldChange,
    y = -log10(PValue),
    color = PValue
  )
) +
  geom_point(size = 2, alpha = 0.85) +
  scale_color_pvalue() +
  theme_minimal() +
  labs(
    x = expression(log[2] * " fold change"),
    y = expression(-log[10] * "(P-value)")
  )
```

![](PValueColorScales_files/figure-html/VolcanoPlot-1.png)

## Bubble plot example

Enrichment plots often use point size for the number of contributing
genes and color for statistical evidence. The color aesthetic again
receives the raw enrichment p-value.

``` r

df_Enrichment <- data.frame(
  Pathway = paste("Pathway", LETTERS[1:10]),
  EnrichmentRatio = seq(1.2, 3.8, length.out = 10),
  GeneCount = c(8, 12, 15, 7, 20, 11, 18, 9, 14, 22),
  PValue = c(0.32, 0.12, 0.049, 0.025, 0.011, 0.006, 0.0018, 0.0007, 1e-4, 1e-6)
)

ggplot(
  df_Enrichment,
  aes(
    x = EnrichmentRatio,
    y = reorder(Pathway, EnrichmentRatio),
    size = GeneCount,
    color = PValue
  )
) +
  geom_point() +
  scale_color_pvalue() +
  theme_minimal() +
  labs(x = "Enrichment ratio", y = NULL, size = "Gene count")
```

![](PValueColorScales_files/figure-html/EnrichmentBubblePlot-1.png)

## Supported palettes

Inferno is the default. Viridis is available when a cooler palette fits
the surrounding figure better.

``` r

ggplot(
  df_ColorExample,
  aes(x = Estimate, y = PValue, color = PValue)
) +
  geom_point(size = 3) +
  scale_color_pvalue(palette = "viridis") +
  scale_y_log10() +
  theme_minimal() +
  labs(y = "P-value")
```

![](PValueColorScales_files/figure-html/SupportedPalettes-1.png)

The supported values are:

``` r

scale_color_pvalue(palette = "inferno")
scale_color_pvalue(palette = "viridis")
scale_fill_pvalue(palette = "inferno")
scale_fill_pvalue(palette = "viridis")
```

## Advanced options

`limits` sets the raw p-value range represented by the scale. Values
outside the range are squished to the nearest limit. `breaks` and
`labels` control the raw values displayed on the legend.
`direction = -1` is the default and makes smaller p-values darker;
`direction = 1` reverses the palette. The default guide uses a taller
vertical colorbar so the threshold labels remain legible. Pass
`guide = "colourbar"` to restore ggplot2’s standard guide dimensions, or
provide a custom
[`ggplot2::guide_colourbar()`](https://ggplot2.tidyverse.org/reference/guide_colourbar.html)
for complete control.

``` r

ggplot(
  df_Enrichment,
  aes(
    x = EnrichmentRatio,
    y = reorder(Pathway, EnrichmentRatio),
    fill = PValue
  )
) +
  geom_point(shape = 21, size = 6, color = "grey20") +
  scale_fill_pvalue(
    palette = "inferno",
    direction = 1,
    limits = c(1e-6, 1),
    breaks = c(1, 0.05, 0.01, 0.001, 1e-6),
    labels = c("1", "0.05", "0.01", "0.001", "1e-6")
  ) +
  theme_minimal() +
  labs(x = "Enrichment ratio", y = NULL)
```

![](PValueColorScales_files/figure-html/AdvancedScaleOptions-1.png)

## Common mistakes

Do not transform the value supplied to the color or fill aesthetic.

``` r

# Incorrect: the p-value scale would receive transformed evidence values.
ggplot(
  df_Volcano,
  aes(
    x = log2FoldChange,
    y = -log10(PValue),
    color = -log10(PValue)
  )
) +
  geom_point() +
  scale_color_pvalue()
```

Instead, transform only the positional axis and pass the raw p-value to
the color scale.

``` r

# Correct: color receives a raw p-value between 0 and 1.
ggplot(
  df_Volcano,
  aes(
    x = log2FoldChange,
    y = -log10(PValue),
    color = PValue
  )
) +
  geom_point() +
  scale_color_pvalue()
```

The same rule applies to `fill`: use `fill = PValue`, not
`fill = -log10(PValue)`. Do not use these scales for effect sizes, fold
changes, correlations, z-scores, probabilities, feature importance, or
other continuous quantities.

## Reproducibility
