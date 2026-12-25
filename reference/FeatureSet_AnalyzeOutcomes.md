# Compare feature-set results across outcomes and adjustment models

Fit numeric score predictors against continuous or binary outcomes, or
run enrichment from previously fitted feature models, one outcome per
table. Keep distinct scales in separate panels. Ranking and selection
must use explicitly chosen statistics from a single outcome and
contrast.

## Usage

``` r
FeatureSet_AnalyzeOutcomes(
  data,
  outcome_vars = NULL,
  predictor_vars = NULL,
  models = list(Unadjusted = NULL),
  analysis = c("scores", "GSEA", "ORA"),
  collections = NULL,
  score_var = "Estimate",
  selection_var = "FDR",
  threshold = 0.05,
  codebook = NULL,
  ...
)
```

## Arguments

- data:

  Combined score and outcome data, or named list of feature results for
  enrichment.

- outcome_vars, predictor_vars:

  Outcomes and numeric scores for regression.

- models:

  Named covariate lists for primary and sensitivity fits.

- analysis:

  Regression on scores, ranked enrichment or overrepresentation.

- collections:

  Feature sets for enrichment.

- score_var, selection_var, threshold:

  Ranking statistic or selection probability and cutoff.

- codebook:

  Optional Variable and Label data.

- ...:

  Additional settings passed to the selected shared analysis.

## Value

Results, Models, Matrices and Plots. Adjustment is internal to each
model.

## References

The ranked enrichment analysis uses `fgsea`.

Korotkevich G, Sukhov V, Sergushichev A (2019). Fast gene set enrichment
analysis. bioRxiv. [doi:10.1101/060012](https://doi.org/10.1101/060012)

## See also

[`FeatureSet_CreateScoreObject()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_CreateScoreObject.md),
[`FeatureSet_ProjectScores()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_ProjectScores.md)

## Examples

``` r
set.seed(1)
df_Study <- data.frame(Group = rep(0:1, 60))
df_Study$IL6 <- df_Study$Group + rnorm(120)
df_Study$CRP <- 0.5 * df_Study$Group + rnorm(120)
df_Study$Fatigue <- df_Study$IL6 + df_Study$CRP + rnorm(120)
sets <- list(Inflammation = c("IL6", "CRP"))
fit <- FeatureSet_CreateScoreObject(df_Study, sets, methods = "mean_z")
analysis <- FeatureSet_AnalyzeOutcomes(fit$CombinedData, outcome_vars = "Fatigue",
  predictor_vars = fit$ScoreNames, models = list(Unadjusted = NULL, Adjusted = "Group"))
analysis$Results
#> # A tibble: 2 × 33
#>   Model    Status Reason Outcome OutcomeLabel OutcomeFamily EffectType Predictor
#>   <chr>    <chr>  <chr>  <chr>   <chr>        <chr>         <chr>      <chr>    
#> 1 Unadjus… ok     NA     Fatigue Fatigue      linear        Estimate   Inflamma…
#> 2 Adjusted ok     NA     Fatigue Fatigue      linear        Estimate   Inflamma…
#> # ℹ 25 more variables: PredictorLabel <chr>, Term <chr>, Level <chr>,
#> #   TermLabel <chr>, N <int>, Estimate <dbl>, Standardization <chr>,
#> #   ExplicitScale <lgl>, PredictorSD <dbl>, OutcomeSD <dbl>,
#> #   PredictorCenter <dbl>, OutcomeCenter <dbl>, EffectScale <chr>,
#> #   StdError <dbl>, ConfLow <dbl>, ConfHigh <dbl>, PValue <dbl>,
#> #   Significant <lgl>, ReferenceValue <dbl>, PValueFDR <dbl>, Group <chr>,
#> #   Panel <chr>, Key <chr>, Value <dbl>, FDR <dbl>
```
