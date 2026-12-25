# Plot significant interaction pairs

Select interaction rows from a matrix result and reuse
[`PlotInteractionEffectsContinuous()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsContinuous.md)
for each single-pair display.

## Usage

``` r
PlotSigInteractions(
  data,
  InteractionObject,
  PVar = "PValue",
  Pthresh = 0.05,
  adjust = TRUE,
  standardize = TRUE,
  ncol = NULL,
  max_plots = 25
)
```

## Arguments

- data:

  Data used to fit the source matrix.

- InteractionObject:

  Output of
  [`PlotInteractionEffectsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsMatrix.md)
  with Results and Metadata. Plot layer data is never used for
  selection.

- PVar:

  Selection column: "PValue" or "PValueFDR".

- Pthresh:

  Select p-values strictly below this cutoff.

- adjust:

  Display model-based covariate-adjusted partial residuals. The
  predictor is residualized on nuisance covariates and moderator terms;
  the outcome partial residual is the full-model residual plus the
  fitted predictor contribution on that residualized predictor.
  Independent covariate-only residualization of both axes would not
  preserve interaction slopes in general. FALSE displays raw values and
  an unadjusted model.

- standardize:

  Scale axes using full fitted-sample SDs, pooled over groups.

- ncol:

  Optional positive integer requesting a patchwork layout.

- max_plots:

  Maximum number of plots, ordered by selected p-value.

## Value

Named list of ggplots, with selected interaction rows in attribute
Results. When ncol is supplied, attribute Layout holds a patchwork.
Empty selections return an empty list with a message.

## Details

The caption gives the interaction estimate and raw and FDR-adjusted
p-values from the original matrix, even when `adjust = FALSE`. For more
than two groups, it reports the joint test instead of a single contrast.
Use `plots[[1]]$Results` for the displayed model's group slopes,
confidence intervals and sample sizes. Metadata and source formulas are
retained as attributes. Continuous moderator lines are at the
model-sample mean minus/plus one SD; point colours remain continuous.
Points, lines, and bands share a navy-teal-orange gradient saturated at
those bounds. A separate fitted-line legend gives SD offsets and actual
moderator values; the colourbar marks the saturated endpoints.

## References

When `ncol` is specified,
[`patchwork::wrap_plots()`](https://patchwork.data-imaginist.com/reference/wrap_plots.html)
arranges the panels.

Pedersen T (2025). patchwork: The Composer of Plots. R package version
1.3.2.
[doi:10.32614/CRAN.package.patchwork](https://doi.org/10.32614/CRAN.package.patchwork)

## See also

[`PlotInteractionEffectsContinuous()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsContinuous.md),
[`PlotInteractionEffectsMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotInteractionEffectsMatrix.md)

## Examples

``` r
set.seed(1)
df_Study <- data.frame(Group = rep(0:1, 60))
df_Study$IL6 <- df_Study$Group + rnorm(120)
df_Study$CRP <- 0.5 * df_Study$Group + rnorm(120)
df_Study$Fatigue <- df_Study$IL6 + df_Study$CRP + rnorm(120)
df_Study$Group <- factor(df_Study$Group)
df_Study$Fatigue <- df_Study$Fatigue + 2 * df_Study$IL6 * (df_Study$Group == "1")
fit <- PlotInteractionEffectsMatrix(df_Study, interVar = "Group",
  predictor_vars = c("IL6", "CRP"), outcome_vars = "Fatigue")
plots <- PlotSigInteractions(df_Study, fit)
names(plots)
#> [1] "Fatigue__IL6"
if (length(plots)) plots[[1]]
```
