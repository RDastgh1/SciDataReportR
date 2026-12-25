# Calculate overlap between pathways

Compare the genes, proteins or metabolites in each pair of pathways.

## Usage

``` r
Pathway_CalculateOverlap(
  data,
  pathway_var,
  member_var,
  similarity_method = c("jaccard", "overlap", "count"),
  min_shared_members = 1L,
  member_subset = NULL,
  cluster_cutoff = NULL
)
```

## Arguments

- data:

  A data frame with one row per pathway and feature combination. Repeat
  the pathway name for each member. Repeat the feature ID if it belongs
  to more than one pathway. Use the same identifiers throughout.
  Duplicate memberships count once. Blank and missing IDs are excluded.

- pathway_var, member_var:

  Names of the pathway and feature columns in `data`.

- similarity_method:

  Use `"jaccard"` for the fraction of all distinct features shared,
  `"overlap"` for the fraction of the smaller pathway shared or
  `"count"` for the number shared.

- min_shared_members:

  Minimum number of shared features for a pair to appear in the edge
  table. This filter does not determine cluster membership.

- member_subset:

  Optional vector of feature IDs. Restrict both pathways to these
  features before calculating overlap.

- cluster_cutoff:

  Set a similarity cutoff between 0 (exclusive) and 1 (inclusive) to
  group pathways by complete linkage. Use `"jaccard"` or `"overlap"` for
  clustering. The default, NULL, returns a pairwise table.

## Value

By default, a table with `From`, `To`, `SharedCount`, `Weight` and a
list of shared `Members`. With `cluster_cutoff`, a list containing
`nodes`, `edges`, the `Similarity` matrix, pathway `Members` and
`Parameters`. Pass this list to
[`Pathway_PlotOverlapNetwork()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_PlotOverlapNetwork.md).

## Interpreting overlap

Suppose one pathway contains 10 proteins and another contains 20. Five
proteins occur in both. There are 25 different proteins across the two
pathways, so the Jaccard similarity is 5/25 = 0.20. The overlap
coefficient is 5/10 = 0.50. In other words, half the smaller pathway is
also included in the larger one, even though only 20% of all distinct
proteins are shared.

Use the overlap coefficient to see whether a smaller pathway is largely
contained in a broader one. Use Jaccard similarity to assess how similar
the two lists are overall. Neither measure tests enrichment.

## See also

[`Pathway_PlotOverlapNetwork()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_PlotOverlapNetwork.md),
[`Pathway_PlotEnrichment()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_PlotEnrichment.md)

## Examples

``` r
df_Members <- data.frame(
  Pathway = c("Inflammatory response", "Inflammatory response",
              "Cytokine signaling", "Cytokine signaling", "Lipid transport"),
  Protein = c("CRP", "IL6", "IL6", "TNF", "APOA1")
)
pairs <- Pathway_CalculateOverlap(df_Members, "Pathway", "Protein")
pairs$Members
#> [[1]]
#> [1] "IL6"
#> 
network <- Pathway_CalculateOverlap(df_Members, "Pathway", "Protein",
  cluster_cutoff = 0.5)
network$nodes
#> # A tibble: 3 × 6
#>   Pathway               SetSize Cluster Representative        Shared    Unique
#>   <chr>                   <int>   <int> <chr>                 <list>    <list>
#> 1 Cytokine signaling          2       1 Cytokine signaling    <chr [2]> <chr> 
#> 2 Inflammatory response       2       2 Inflammatory response <chr [2]> <chr> 
#> 3 Lipid transport             1       3 Lipid transport       <chr [1]> <chr> 
network$edges
#> # A tibble: 1 × 5
#>   From               To                    SharedCount Weight Members  
#>   <chr>              <chr>                       <int>  <dbl> <list>   
#> 1 Cytokine signaling Inflammatory response           1  0.333 <chr [1]>
```
