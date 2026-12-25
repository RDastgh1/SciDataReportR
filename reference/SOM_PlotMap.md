# Plot the SOM of a SOM + Mclust model

Draws the trained self-organizing map as its grid of nodes, coloured by
cluster, by the number of participants on each node, by the share of
boundary participants, by the U-matrix, or by one clustering variable.
Black lines mark cluster borders: the edges between neighbouring nodes
that belong to different clusters.

## Usage

``` r
SOM_PlotMap(
  object,
  fill = "Cluster",
  borders = TRUE,
  highlight_nodes = NULL,
  title = NULL,
  glyph = c("None", "Radar"),
  glyph_variables = NULL,
  glyph_colour = "white",
  glyph_alpha = 0.8,
  glyph_linewidth = 0.3,
  points = FALSE,
  data = NULL,
  point_colour = "Cluster",
  point_alpha = 0.6,
  point_size = 0.3,
  seed = 23492L
)
```

## Arguments

- object:

  A model from
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  or a
  [`Cluster_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/Cluster_Project.md)
  result using its frozen training map.

- fill:

  What to colour nodes by: `"Cluster"` (each node's Mclust cluster),
  `"People"` (training participants whose best-matching node it is),
  `"Boundary"` (the share of those participants flagged as boundary
  participants under soft assignment), `"UMatrix"` (the mean distance
  from the node's prototype to its neighbours' prototypes), or the name
  of a clustering variable (the node prototypes' values for that
  variable, on the scale the SOM was trained on). `"None"` draws
  light-grey nodes with white outlines and no background-fill legend.

- borders:

  Logical; draw cluster borders.

- highlight_nodes:

  Optional node IDs to outline, for example
  `SOM_ExplainAssignment(model, row)$nodes$NodeID`.

- title:

  Plot title. `NULL` names the point layer, radar layer, or `fill`, in
  that priority order.

- glyph:

  Optional node glyph: `"None"` (default) or `"Radar"`, a circular glyph
  with one variable-coloured wedge per clustering variable.

- glyph_variables:

  Clustering variables to show as wedges, using raw or `Z_` names.
  `NULL` uses all variables in model order.

- glyph_colour:

  Wedge outline colour; default `"white"`. Use `"Cluster"` (or the
  model's cluster-column name) for node phenotype colours from
  SciDataPalette, or a literal colour such as `"black"`. Wedge fills
  always identify variables.

- glyph_alpha:

  Wedge fill and outline opacity, between 0 and 1; default 0.8.

- glyph_linewidth:

  Wedge outline width; default 0.3.

- points:

  Logical; draw individuals inside their best-matching nodes.

- data:

  Optional point data containing `SOM_Node`, or the model's `id_var` to
  join to `object$DataWithClusters`. Defaults to
  `object$DataWithClusters`. Missing node assignments are dropped with a
  count message. Joins preserve input rows and report unmatched/missing
  IDs, duplicate input keys, and added columns; duplicate model IDs
  cause an error.

- point_colour:

  A column name (checked first) or literal colour. Cluster columns
  always use the discrete cluster palette, including numeric IDs.
  Character, factor and logical columns use SciDataPalette; numeric
  columns use viridis.

- point_alpha:

  Constant opacity (default 0.6), or a numeric column name mapped
  through an alpha scale with range `c(0.1, 1)`.

- point_size:

  Point size; default 0.3.

- seed:

  Local jitter seed; default 23492L. The global RNG state is preserved.

## Value

A `ggplot` object.

## Details

Radar radii rescale each variable's codebook values across nodes by
min-max scaling to `[0.1, 1]`; constant variables use the midpoint 0.55.
Glyphs fit inside each node. Equal-angle wedges follow `glyph_variables`
(or the model's variable order), clockwise with the first wedge centred
at 12 o'clock. Wedge colours come from SciDataPalette in model variable
order, so subsetting or reordering variables preserves their colours.
The Variable legend uses stored model labels, falling back to column
labels and then raw names. Background node fills have a separate legend,
including a discrete Cluster legend for numeric cluster IDs. Points are
jittered uniformly within a disc of radius 0.3 node spacings. Layers are
drawn as nodes, borders, radars, points, then highlighted nodes.

Node IDs follow kohonen's numbering, row by row from the bottom left of
the map; they match `ModelFit$node$NodeID` and the participant column
`SOM_Node`. Nodes with no training participants are grey in the boundary
map. High U-matrix values mark places where neighbouring prototypes
differ most; when they line up with cluster borders, the clusters follow
natural gaps in the data rather than cutting a continuum (see
`ModelInfo_SOM$diagnostics$border_alignment`).

Grey boundary-map nodes have no mapped training people. Cluster 0 is
density-method noise. The map is a grid display, not a
distance-preserving projection of people. There are no subtitles or
captions.

## See also

[`SOM_CheckResiduals()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_CheckResiduals.md),
[`SOM_ExplainAssignment()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ExplainAssignment.md),
[`SOM_PlotMap3D()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotMap3D.md),
[`SOM_PlotSoftMembership()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotSoftMembership.md)
