# View a SOM and its people in three training principal components

Projects frozen node vectors and mapped people into the first three
principal components of the matrix used to train the SOM. Lines connect
adjacent grid nodes, making folds and stretches visible. This diagnostic
does not refit or reassign the model.

## Usage

``` r
SOM_PlotMap3D(
  object,
  color_by = c("Cluster", "NoveltyP"),
  show_training = TRUE,
  show_links = FALSE,
  shape_by = c("DistanceFit", "none"),
  show_grid = TRUE,
  max_people = NULL,
  seed = 23492L
)
```

## Arguments

- object:

  A fitted SOM + Mclust, k-means, hierarchical or HDBSCAN pipeline, or a
  Cluster_Project result retaining its frozen training map and
  residuals.

- color_by:

  Colour people by numbered Cluster (default) or NoveltyP, using
  [`scale_color_pvalue()`](https://rdastgh1.github.io/SciDataReportR/reference/PValueScales.md)
  for the latter. Nodes always use their saved cluster colours.

- show_training:

  For projections, show mapped training people as a small grey
  translucent reference cloud (default TRUE). Ignored for fits.

- show_links:

  For projections, add one dark line from each mapped person to their
  saved best-matching node (default FALSE). Ignored for fits; links do
  not recompute nodes or distances. A link shows only the part of the
  person's distance that lies in PC1-PC3, so a short link can still
  belong to a person far from the map; hover the person for the full
  distance.

- shape_by:

  DistanceFit or none. Omitted: DistanceFit for projections, none for
  fits. Typical uses circle, Unusual diamond, Outlier x. These are fixed
  marker symbols, independent of cluster colours or p-value colours.

- show_grid:

  Draw the light grey lines joining adjacent grid nodes (default TRUE).
  Set FALSE to see links without the grid.

- max_people:

  Optional maximum number of people to draw (default NULL, everyone).
  Larger cohorts are randomly thinned after residuals are aligned; node
  sizes still reflect every mapped person.

- seed:

  Seed for the thinning draw, default 23492L. The global random stream
  is restored afterwards.

## Value

A titled plotly htmlwidget with grid edges, cluster-coloured nodes sized
by the displayed cohort's occupancy, and smaller translucent people.
Node hover text reports node number, people and cluster; person hover
text reports ID, cluster, MembershipProbability and NoveltyP (NA if
unavailable). PC axes include training explained variance. Unmapped
people are excluded with a message. Legend entries are Grid, Nodes, the
grey Training people reference and Links where applicable, plus separate
cluster/shape keys. The person colour bar describes the selected
variable. Projected people are drawn last. Cluster-colour and
DistanceFit-shape keys are separate legend groups and do not multiply by
cluster. Three independent training components are required.

## Details

Requires the optional plotly package. PCA uses the SOM's frozen training
matrix via PCA_CreateObject(Mode = "omics", backend = "prcomp", rotate =
"none", center = TRUE, scale = FALSE, n_components = 3, Relabel =
FALSE). Nodes and people are placed with PCA_Project(). Projections use
the same training PCA basis; their transformed values are recovered from
retained full-map residuals plus the corresponding node vectors. Node
size describes training occupancy for a fitted model and projected
occupancy for a projection, including mapped people with missing values.
Person coordinates and links require all displayed input coordinates;
partially observed people contribute to occupancy but are omitted from
the 3D person traces. Empty nodes remain visible. If no identifier was
supplied, the input row number is shown. Parameter-only projections
retain the frozen training PCA basis and omit the training cloud. Masked
projections cannot display unmeasured full coordinates. A shareable fit
cannot display its removed training people.

## References

The interactive map uses
[`plotly::plot_ly()`](https://rdrr.io/pkg/plotly/man/plot_ly.html).

Sievert C (2020). Interactive Web-Based Data Visualization with R,
plotly, and shiny. Chapman and Hall/CRC. ISBN 9781138331457.
[doi:10.1201/9780429447273](https://doi.org/10.1201/9780429447273)

## See also

[`SOM_PlotMap()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotMap.md),
[`SOM_PlotSoftMembership()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotSoftMembership.md)
