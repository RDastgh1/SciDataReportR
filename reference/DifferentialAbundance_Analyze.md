# Analyze differential feature abundance with moderated statistics

Fits one linear model per feature with `limma` and moderates the
feature-wise variances by empirical Bayes, which stabilizes inference in
small samples. Feature abundance is the response:
`feature ~ predictor + covariates`. This is the feature-neutral engine
shared by the omics packages (proteins, metabolites, and similar wide
feature matrices).

## Usage

``` r
DifferentialAbundance_Analyze(
  data,
  variables,
  predictor_var,
  covariates = NULL,
  contrasts = NULL,
  reference = NULL,
  block_var = NULL,
  trend = FALSE,
  robust = FALSE,
  adjust_method = "BH",
  alpha = 0.05,
  min_samples = 3,
  feature_label = "feature",
  TreatOrdinalAs = "Categorical"
)

# S3 method for class 'feature_differential_abundance'
plot(
  x,
  contrast = NULL,
  significance_metric = c("FDR", "PValue"),
  alpha = NULL,
  min_effect = 0,
  label_top_n = 10,
  label_by = "Variable",
  ...
)
```

## Arguments

- data:

  A wide data frame with samples in rows, containing the feature
  columns, the predictor, and optional covariates. Abundances should be
  on a log (or otherwise approximately normal) scale.

- variables:

  Character vector of numeric feature columns. Ordered factors selected
  here use level ranks (1, 2, 3, ...).

- predictor_var:

  Character. Group column (character, factor, or logical) or a numeric
  column. Groups are compared pairwise; a numeric predictor gives the
  change in abundance per unit.

- covariates:

  Optional character vector of adjustment columns.

- contrasts:

  Optional group comparisons, as a list of length-two character vectors
  `c(numerator, denominator)`; for example `list(c("Case", "Control"))`
  estimates Case minus Control. Defaults to every other group versus
  `reference`. Ignored for a numeric predictor.

- reference:

  Reference group for the default contrasts. Defaults to the first
  factor level.

- block_var:

  Optional column identifying repeated or paired samples from the same
  participant. The within-participant correlation is estimated with
  [`limma::duplicateCorrelation()`](https://rdrr.io/pkg/limma/man/dupcor.html)
  (requires the `statmod` package).

- trend:

  Logical. Allow the prior variance to depend on mean abundance
  (`limma::eBayes(trend = TRUE)`).

- robust:

  Logical. Make the variance moderation robust to outlier features
  (`limma::eBayes(robust = TRUE)`).

- adjust_method:

  P-value adjustment method, applied across features within each
  contrast.

- alpha:

  Significance threshold. Defaults to the value used in the analysis.

- min_samples:

  Minimum non-missing samples required to test a feature.

- feature_label:

  Singular noun used in the methods text and plot labels, such as
  `"protein"` or `"metabolite"`.

- TreatOrdinalAs:

  Use ordered levels as groups for the predictor by default. Use
  `"Continuous"` to analyze their ranks (1, 2, 3, ...).

- x:

  A `feature_differential_abundance` object, as returned by
  `DifferentialAbundance_Analyze()` or one of its omics wrappers.

- contrast:

  Contrast to plot. Defaults to the first.

- significance_metric:

  Metric used for coloring and the threshold line: `"FDR"` (default) or
  `"PValue"`. The y-axis always shows the P-value.

- min_effect:

  Optional minimum absolute effect for a feature to be colored as
  significant.

- label_top_n:

  Number of most significant features to label.

- label_by:

  Column of the results used for labels. Defaults to `"Variable"`.

- ...:

  Reserved for the plot method.

## Value

A `feature_differential_abundance` object with:

- `ResultsTable`:

  One row per contrast and feature: `Contrast`, `Variable`,
  `Effect`/`Estimate` (difference in mean abundance, or slope),
  `EffectType`, `ConfLow`, `ConfHigh`, `StdError`, `TStatistic`,
  `PValue`, `FDR`, `AveAbundance`, `N`, `Significant`, `FDRSignificant`,
  and `Direction`.

- `Plot`:

  Volcano plot for the first contrast.

- `Plots`:

  Named list of ggplot volcano plots, one per contrast. Height uses the
  raw p-value. Color uses FDR by default.

- `SampleAudit`:

  Samples supplied, dropped for an incomplete design, and analyzed.

- `ExcludedFeatures`:

  Features not tested, with the reason.

- `Design`, `Fit`:

  The design matrix and the `limma` fit.

- `Metadata`:

  Settings used, contrast names, group sizes, the within-block
  correlation, and a `Methods` sentence.

## Details

Samples missing the predictor, a covariate, or the block are dropped and
counted in `SampleAudit`. Missing feature values are handled per
feature.

## References

The models use
[`limma::lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html) and
[`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html).

Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK (2015). limma
powers differential expression analyses for RNA-sequencing and
microarray studies. Nucleic Acids Research, 43(7), e47.
[doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)

## See also

[`PlotVolcanoEffects()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotVolcanoEffects.md)

## Examples

``` r
if (requireNamespace("limma", quietly = TRUE)) {
  set.seed(1)
  df_wide <- data.frame(
    Group = rep(c("Control", "Case"), each = 10),
    Age = round(runif(20, 30, 70)),
    matrix(rnorm(20 * 30), nrow = 20, dimnames = list(NULL, paste0("F", 1:30)))
  )
  df_wide$F1 <- df_wide$F1 + 2 * (df_wide$Group == "Case")
  da <- DifferentialAbundance_Analyze(
    df_wide, paste0("F", 1:30), "Group",
    covariates = "Age", reference = "Control"
  )
  da
  da$Plot
  names(da$Plots)
  # Use the fitted results for a custom plot without repeating the analysis.
  df_Contrast <- subset(da$ResultsTable, Contrast == da$Metadata$Contrasts[1])
  ggplot2::ggplot(df_Contrast, ggplot2::aes(Effect, -log10(PValue),
                                           colour = FDRSignificant)) +
    ggplot2::geom_point() +
    ggplot2::labs(x = "Difference in mean abundance", colour = "Significant after FDR") +
    ggplot2::theme_bw()
}
```
