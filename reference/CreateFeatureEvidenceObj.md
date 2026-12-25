# Compare results for the same features across analyses

Combine regression results with pathway, module and signature membership
in one table. Use this to see which features appear in several analyses
and whether the direction of association changes in a sensitivity
analysis.

## Usage

``` r
CreateFeatureEvidenceObj(
  primary = NULL,
  sensitivity = list(),
  gsea = NULL,
  ora = NULL,
  signatures = list(),
  modules = NULL,
  scores = NULL,
  importance = NULL,
  membership = NULL,
  variables = NULL,
  codebook = NULL,
  tiers = NULL,
  cutoff = 0.05,
  plot_n = 20
)
```

## Arguments

- primary:

  A regression result or its `Results` table. Select one outcome and
  contrast, with one row per feature. Supply `Variable` or `Predictor`,
  `Estimate` for comparisons, and `FDR` or `PValueFDR` to flag
  associations.

- sensitivity:

  Named list of results in the same format as `primary`.

- gsea, ora:

  Results from
  [`FeatureSet_AnalyzeGSEA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeGSEA.md)
  or
  [`FeatureSet_AnalyzeORA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeORA.md).

- signatures:

  Named list of FeatureSet_AnnotateSignatures results.

- modules:

  Optional module enrichment result or assignment table.

- scores:

  Optional long Variable, Term, Estimate and optional FDR table for
  pathway score associations, one row per supporting membership.

- importance:

  Optional uniquely named numeric feature importance.

- membership:

  A data frame with one row per feature and term. Include `Variable`
  (the feature ID), `Term` (for example, a pathway name) and `Type` (for
  example, "Pathway"). Use `Source` to identify the collection. A
  feature belonging to two pathways should have two rows here and one
  row in each regression table.

- variables:

  Optional measured universe. Extra IDs are audited.

- codebook:

  Optional variable labels.

- tiers:

  Optional function returning one tier per evidence row.

- cutoff:

  Significance threshold for primary adjusted probabilities.

- plot_n:

  Maximum features to display, ordered by number of linked terms.

## Value

A list with one row per feature in `EvidenceTable`. Use `Membership` for
individual links and `Summary` for counts. In `Agreement`, TRUE means
the estimates are on the same side of the reference value or both equal
it. Check `Comparable` before interpreting agreement. `Diagnostics`
lists unmatched features, missing primary results, duplicate links and
conflicts. The list also includes `Network`, `Plots` and `Metadata`.

## Reading the results

`Terms` counts distinct combinations of evidence type, term and source.
`Collections` counts distinct nonmissing sources. `LeadingEdges` and
`EnrichedSets` count significant GSEA and ORA sets, respectively, in
which the feature contributed. These counts are NA if the corresponding
analysis was not supplied.

In the example, IL6 belongs to two pathways in the same panel. Its
coefficient decreases from 0.32 to 0.26 after adjustment and stays
positive. The two pathway memberships describe the same protein. They do
not establish that the association was replicated in two independent
samples.

## See also

[`PlotFeatureEvidence()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotFeatureEvidence.md),
[`FeatureSet_AnnotateSignatures()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnnotateSignatures.md),
[`MakeUnivariateRegressionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeUnivariateRegressionTable.md)

## Examples

``` r
# Example regression results for one outcome
df_Primary <- data.frame(Variable = c("IL6", "CRP", "TNF"),
  Estimate = c(0.32, 0.18, -0.04), FDR = c(0.01, 0.04, 0.65))
df_Adjusted <- data.frame(Variable = c("IL6", "CRP", "TNF"),
  Estimate = c(0.26, 0.12, 0.02), FDR = c(0.03, 0.09, 0.87))
df_Links <- data.frame(Variable = c("IL6", "CRP", "IL6", "TNF"),
  Term = c("Inflammatory response", "Inflammatory response",
           "Cytokine signaling", "Cytokine signaling"),
  Type = "Pathway", Source = "Example panel")

evidence <- CreateFeatureEvidenceObj(primary = df_Primary,
  sensitivity = list(Adjusted = df_Adjusted), membership = df_Links)
evidence$EvidenceTable
#> # A tibble: 3 × 12
#>   Variable Label Estimate   FDR Terms Collections LeadingEdges EnrichedSets
#>   <chr>    <chr>    <dbl> <dbl> <int>       <int>        <int>        <int>
#> 1 IL6      IL6       0.32  0.01     2           1           NA           NA
#> 2 CRP      CRP       0.18  0.04     1           1           NA           NA
#> 3 TNF      TNF      -0.04  0.65     1           1           NA           NA
#> # ℹ 4 more variables: Sources <chr>, TestStatus <chr>, Adjusted_Estimate <dbl>,
#> #   Adjusted_Agreement <lgl>
evidence$Membership
#> # A tibble: 4 × 4
#>   Variable Term                  Type    Source       
#>   <chr>    <chr>                 <chr>   <chr>        
#> 1 IL6      Inflammatory response Pathway Example panel
#> 2 CRP      Inflammatory response Pathway Example panel
#> 3 IL6      Cytokine signaling    Pathway Example panel
#> 4 TNF      Cytokine signaling    Pathway Example panel
# TNF changes direction after adjustment. Both estimates are close to zero.
evidence$Agreement
#> # A tibble: 3 × 5
#>   Variable Model    Estimate Comparable Agreement
#>   <chr>    <chr>       <dbl> <lgl>      <lgl>    
#> 1 IL6      Adjusted     0.26 TRUE       TRUE     
#> 2 CRP      Adjusted     0.12 TRUE       TRUE     
#> 3 TNF      Adjusted     0.02 TRUE       FALSE    
evidence$Diagnostics
#> $Unmatched
#> character(0)
#> 
#> $MissingPrimary
#> character(0)
#> 
#> $Duplicates
#> [1] 0
#> 
#> $Conflicts
#> # A tibble: 0 × 4
#> # ℹ 4 variables: Variable <chr>, Term <chr>, Type <chr>, Source <chr>
#> 
```
