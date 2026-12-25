# Test overrepresentation of selected feature groups

Test whether a selected list contains more members of a feature set than
expected given the features available for selection. Use the full list
of tested features as the background. For a ranked list, use
[`FeatureSet_AnalyzeGSEA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeGSEA.md).

## Usage

``` r
FeatureSet_AnalyzeORA(
  collections,
  selected,
  background,
  min_size = 1,
  max_size = Inf,
  min_hits = 1,
  adjustment = c("group_source", "group", "source", "pooled"),
  method = "BH",
  cutoff = 0.05,
  outside = c("error", "drop"),
  exact = FALSE,
  overlap = "significant",
  overlap_members = c("tested", "input", "contributors"),
  top_n = 15,
  combined = FALSE,
  codebook = NULL,
  size_thresholds = c(5, 10, 15)
)
```

## Arguments

- collections:

  Named character sets, long FeatureSet and Variable data, or list with
  FeatureSets and optional Coverage (FeatureSet, Source, Term).

- selected:

  Feature vector, named group list, or Group and Variable data frame.

- background:

  Explicit universe in the same identifier space.

- min_size, max_size:

  Inclusive set size limits after restriction.

- min_hits:

  Minimum hits to report a discovery.

- adjustment:

  Adjustment by group and source, group, source, or all tests.

- method:

  Method for AdjustedPValue and significance filtering. FDR columns
  always use BH.

- cutoff:

  Discovery threshold.

- outside:

  Error on or audit and discard selected IDs outside the universe.

- exact:

  Use slower one-sided Fisher tests with confidence intervals.

- overlap:

  Significant, all, top, explicit keys or NULL to omit.

- overlap_members:

  Use tested, input or contributing members.

- top_n:

  Display limit per collection.

- combined:

  Combine collection panels.

- codebook:

  Optional Variable and Label data.

- size_thresholds:

  Positive integer cutoffs for logical Meets columns based on distinct
  tested members (background for ORA, ranked universe for GSEA),
  including coverage. Duplicates retain first occurrence. NULL disables
  flags. Metadata\$SizeThresholds records the cutoffs. Flags never
  change the testing family.

## Value

`$Results` includes eligible sets, including those with zero hits. `FDR`
uses BH within the selected family and `GlobalFDR` uses BH across all
tests. `AdjustedPValue` and `GlobalAdjustedPValue` use `method`.
`$Significant` requires `AdjustedPValue < cutoff` and at least
`min_hits`. Check `$Coverage`, `$ExcludedSets` and `$Contributors` to
see which features contributed.

## Details

All eligible sets including zero hits enter adjustment. The minimum hit
count filters discoveries only. OddsRatio is the sample cross-product
ratio unless exact is requested, which gives Fisher conditional
estimates and one-sided intervals.

## See also

[`FeatureSet_AnalyzeGSEA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeGSEA.md),
[`FeatureSet_FormatLeadingEdgeMembers()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_FormatLeadingEdgeMembers.md),
[`FeatureSet_AnnotateSignatures()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnnotateSignatures.md),
[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md)

## Examples

``` r
sets <- list(Inflammation = c("IL6", "TNF", "CRP", "IL1B"),
             Complement = c("C3", "C4", "C5", "C9"))
vars_Tested <- c(unlist(sets, use.names = FALSE), "ALB", "TF", "APOA1", "IGF1")
vars_Selected <- c("IL6", "TNF", "CRP", "ALB")
fit <- FeatureSet_AnalyzeORA(sets, vars_Selected, vars_Tested, min_size = 3)
fit$Results
#> # A tibble: 2 × 26
#>   Key   Source Term  OriginalSize  Size Fraction Eligible Meets5 Meets10 Meets15
#>   <chr> <chr>  <chr>        <int> <int>    <dbl> <lgl>    <lgl>  <lgl>   <lgl>  
#> 1 Infl… Colle… Infl…            4     4        1 TRUE     FALSE  FALSE   FALSE  
#> 2 Comp… Colle… Comp…            4     4        1 TRUE     FALSE  FALSE   FALSE  
#> # ℹ 16 more variables: Group <chr>, Members <int>, Background <int>,
#> #   Hits <int>, Expected <dbl>, FoldEnrichment <dbl>, Drivers <list>,
#> #   PValue <dbl>, OddsRatio <dbl>, ConfHigh <dbl>, ConfLow <dbl>, Tests <int>,
#> #   FDR <dbl>, AdjustedPValue <dbl>, GlobalFDR <dbl>,
#> #   GlobalAdjustedPValue <dbl>
```
