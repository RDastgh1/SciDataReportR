# Gene set enrichment analysis (GSEA) of ranked features

Perform gene set enrichment analysis (GSEA) using a ranked list of
genes, proteins, metabolites or other measurements and a collection of
feature sets.

## Usage

``` r
FeatureSet_AnalyzeGSEA(
  collections,
  ranks,
  feature_var = "Variable",
  score_var = "Estimate",
  unit = c("assay", "identifier"),
  universe = NULL,
  duplicate_method = c("error", "max_abs", "mean", "median", "first"),
  min_size = 10,
  max_size = 500,
  algorithm = c("auto", "simple", "multilevel"),
  n_perm = 10000,
  score_type = c("auto", "std", "pos", "neg"),
  gsea_param = 1,
  eps = 1e-10,
  seed = 23492,
  BPPARAM = NULL,
  by_source = FALSE,
  adjustment = c("source", "pooled"),
  method = "BH",
  cutoff = 0.05,
  sensitivity_size = NULL,
  collapse = FALSE,
  overlap = "significant",
  overlap_members = c("tested", "input", "leading"),
  top_n = 15,
  combined = FALSE,
  curves = NULL,
  codebook = NULL,
  size_thresholds = c(5, 10, 15),
  nperm = lifecycle::deprecated()
)
```

## Arguments

- collections:

  Named character sets, long FeatureSet and Variable data, or list with
  FeatureSets and optional Coverage (FeatureSet, Source, Term).

- ranks:

  Named numeric statistics, data frame or list with Results.

- feature_var, score_var:

  Columns in tabular rankings.

- unit:

  Analysis unit recorded for provenance.

- universe:

  Optional explicit measured, tested or mapped IDs. Defaults to all
  finite scores.

- duplicate_method:

  Handling repeated ranking keys.

- min_size, max_size:

  Inclusive set size limits after restriction.

- algorithm:

  fgsea backend.

- n_perm:

  Simple permutation count.

- score_type:

  Automatic uses positive for nonnegative scores, standard otherwise.

- gsea_param, eps:

  Rank weight and multilevel precision.

- seed:

  Local seed, or NULL for caller-controlled random state.

- BPPARAM:

  Optional BiocParallel backend. Defaults to serial.

- by_source:

  Run fgsea separately per source before adjustment.

- adjustment:

  Adjust within source or across all tests.

- method:

  Method for AdjustedPValue and significance filtering. FDR columns
  always use BH.

- cutoff:

  Discovery threshold.

- sensitivity_size:

  Re-adjust retained tests at this minimum size without refitting. NULL
  skips adjustment, returns a zero-row Sensitivity table with the
  Results schema and omits SensitivityFDR. Use 15 for the previous
  default.

- collapse:

  Optionally collapse significant sets within each source.

- overlap:

  Significant, all, top, explicit keys or NULL to omit.

- overlap_members:

  Tested, original input or leading-edge memberships.

- top_n:

  Display limit per collection.

- combined:

  Combine collection panels.

- curves:

  Keys to display with fgsea enrichment curves.

- codebook:

  Optional Variable and Label data.

- size_thresholds:

  Positive integer cutoffs for logical Meets columns based on distinct
  tested members (background for ORA, ranked universe for GSEA),
  including coverage. Duplicates retain first occurrence. NULL disables
  flags. Metadata\$SizeThresholds records the cutoffs. Flags never
  change the testing family.

- nperm:

  Deprecated. Use `n_perm`.

## Value

`Results` contains one row per tested set. `FDR` uses the
Benjamini-Hochberg adjustment. `AdjustedPValue` uses `method` and
determines which sets appear in `Significant`. `LeadingEdge` lists the
features that contribute to the enrichment score. `Coverage` includes
sets that did not meet the size criteria.

## Details

Use one statistic per feature from the same comparison. Keep the full
ranking, including features that were not statistically significant. The
background includes all features with finite scores unless you restrict
it with `universe`. Names in the ranking must match those in the sets.
Check `Coverage` for the number of matched features in each set.

With signed regression coefficients, a positive normalized enrichment
score (NES) indicates that members of the set tend to occur toward the
positive end of the ranking. A negative NES indicates enrichment toward
the negative end. Reversing the comparison reverses the ranking.

Use GSEA to ask whether members of a set tend to rank together at one
end of the list. Use
[`FeatureSet_AnalyzeORA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeORA.md)
to ask whether a set is overrepresented in a list you have already
selected.

## References

Ranked enrichment uses `fgsea`.

Korotkevich G, Sukhov V, Sergushichev A (2019). Fast gene set enrichment
analysis. bioRxiv. [doi:10.1101/060012](https://doi.org/10.1101/060012)

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/FeatureSetInterpretation.html)

[`FeatureSet_AnalyzeORA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeORA.md),
[`FeatureSet_FormatLeadingEdgeMembers()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_FormatLeadingEdgeMembers.md)

## Examples

``` r
if (requireNamespace("fgsea", quietly = TRUE)) {
  # Simulate a protein panel with higher inflammatory markers in cases
  sets <- list(Inflammation = c("IL6", "TNF", "CRP", "IL1B"),
               Complement = c("C3", "C4", "C5", "C9"))
  vars_Proteins <- c(unlist(sets, use.names = FALSE), "ALB", "TF", "APOA1", "IGF1")
  set.seed(12)
  df_Panel <- data.frame(Case = rep(0:1, each = 30))
  for (v in vars_Proteins) {
    df_Panel[[v]] <- rnorm(60) + df_Panel$Case * (v %in% sets$Inflammation)
  }

  # Rank all proteins by the estimated difference between cases and controls
  df_Results <- data.frame(Variable = vars_Proteins)
  df_Results$Estimate <- vapply(vars_Proteins, function(v) {
    coef(lm(df_Panel[[v]] ~ Case, data = df_Panel))[2]
  }, numeric(1))

  # The example sets are small. The default minimum is 10 matched features.
  fit <- FeatureSet_AnalyzeGSEA(sets, df_Results, min_size = 3,
    algorithm = "simple", n_perm = 1000)
  fit$Results[c("Term", "Size", "NES", "FDR")]
  fit$LeadingEdge
}
#> # A tibble: 8 × 6
#>   Key          Variable Label Statistic Direction Source    
#>   <chr>        <chr>    <chr>     <dbl>     <dbl> <chr>     
#> 1 Inflammation IL6      IL6       1.11          1 Collection
#> 2 Inflammation TNF      TNF       0.984         1 Collection
#> 3 Inflammation CRP      CRP       0.970         1 Collection
#> 4 Inflammation IL1B     IL1B      0.958         1 Collection
#> 5 Complement   C3       C3       -0.281        -1 Collection
#> 6 Complement   C4       C4       -0.238        -1 Collection
#> 7 Complement   C5       C5        0.137        -1 Collection
#> 8 Complement   C9       C9        0.234        -1 Collection
```
