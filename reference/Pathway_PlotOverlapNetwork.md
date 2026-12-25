# Plot overlap between pathways

Show which pathways share genes, proteins or metabolites.

## Usage

``` r
Pathway_PlotOverlapNetwork(
  network_data,
  seed = 1L,
  color_var = NULL,
  size_var = NULL,
  layout = c("fr", "circle"),
  edge_width = NULL,
  wrap_width = NULL,
  include = NULL,
  keep_isolates = TRUE,
  representatives_only = FALSE,
  return_data = FALSE
)
```

## Arguments

- network_data:

  A list returned by
  [`Pathway_CalculateOverlap()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_CalculateOverlap.md)
  with `cluster_cutoff` specified. Its default pairwise table alone is
  insufficient. To supply your own network, use a list with two data
  frames named `nodes` and `edges`. Each row of `nodes` identifies one
  pathway by `Pathway` or `PathwayID`. Optional `PathwayName` values are
  used as labels. Each row of `edges` gives two matching IDs (`From`,
  `To`) and their numeric `Weight`. Alternatively use `Source`, `Target`
  and `Similarity`.

- seed:

  Seed for the network layout.

- color_var, size_var:

  Node columns for colour (numeric centered at zero or discrete) and
  size.

- layout, edge_width, wrap_width:

  Force-directed fr or circle, optional edge width range and label
  width.

- include, keep_isolates, representatives_only:

  Optional node IDs, retain isolated nodes, or restrict to cluster
  representatives identified in the `Representative` column of `nodes`.

- return_data:

  Return Plot, included nodes and edges and excluded IDs.

## Value

A network plot. With `return_data = TRUE`, a list containing `Plot`, the
displayed `nodes` and `edges`, and the `Excluded` pathway IDs.

## Reading the network

Each point represents a pathway. Thicker lines indicate greater overlap.
By default, the points have the same size and color. Use
`size_var = "SetSize"` to show the number of features in each pathway. A
pathway without a line has no retained connection to another displayed
pathway.

In the example, IL6 links inflammatory response and cytokine signaling.
The pathways share one of three proteins, so the line has a Jaccard
weight of 1/3. They remain in separate clusters at a cutoff of 0.5.
Raising `min_shared_members` to 2 when calculating overlap would remove
that line.

## References

`igraph` creates the network and `ggraph` draws it.

Csárdi G, Nepusz T, Traag V, Horvát S, Zanini F, Noom D, Müller K,
Schoch D, Salmon M (2026). igraph: Network Analysis and Visualization in
R. R package version 2.3.3.
[doi:10.5281/zenodo.7682609](https://doi.org/10.5281/zenodo.7682609)

Pedersen T (2025). ggraph: An Implementation of Grammar of Graphics for
Graphs and Networks. R package version 2.2.2.
[doi:10.32614/CRAN.package.ggraph](https://doi.org/10.32614/CRAN.package.ggraph)

## See also

[`Pathway_CalculateOverlap()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_CalculateOverlap.md),
[`Pathway_PlotEnrichment()`](https://rdastgh1.github.io/SciDataReportR/reference/Pathway_PlotEnrichment.md)

## Examples

``` r
# \donttest{
df_Members <- data.frame(
  Pathway = c("Inflammatory response", "Inflammatory response",
              "Cytokine signaling", "Cytokine signaling", "Lipid transport"),
  Protein = c("CRP", "IL6", "IL6", "TNF", "APOA1")
)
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
Pathway_PlotOverlapNetwork(network, size_var = "SetSize")

# }
```
