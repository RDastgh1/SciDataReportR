# Inspect person-level SOM soft membership

Compare the membership probabilities for each participant across
clusters. Similar probabilities in several clusters indicate an
uncertain assignment.

## Usage

``` r
SOM_PlotSoftMembership(
  object,
  clusters = NULL,
  color_by = "Cluster",
  margin_thresholds = NULL,
  entropy_thresholds = NULL,
  shading_n = 500L,
  seed = 23492L,
  shading = c("rule", "none"),
  shading_bins = 150L
)
```

## Arguments

- object:

  A fitted Pipeline_SOM_MClust model or its Cluster_Project result.

- clusters:

  Optional subset of at least two cluster numbers, in vertex order. NULL
  shows every cluster in numerical order. Subsets condition on their
  retained probability, shown by opacity; RemainingProbability records
  the omitted mass.

- color_by:

  Name of a person-level or input-data column to color points by.
  Default Cluster; numeric columns use a continuous SciDataReportR
  palette. "BoundaryRule" colours people by which rule flagged them:
  Clear, Margin, Entropy or Both (margin below and entropy above the
  saved cut-offs).

- margin_thresholds:

  Optional finite preview margin cut-offs in between zero and one.
  Curves default to 101 cut-offs from 0 to 0.5 and always include the
  saved setting and supplied values. The legacy grid also uses supplied
  previews.

- entropy_thresholds:

  Optional finite entropy preview cut-offs in between zero and one.
  Curves default to 0.4, 0.5, 0.6, 0.7, 0.8 and 0.9, plus the saved
  setting and an entropy-rule-off curve. The legacy grid retains its
  existing defaults.

- shading_n:

  Maximum hit-and-run draws per unresolved fibre (default 500L). Stop
  when both clear and flagged witnesses are found; certified cells need
  no draws. Sampling never certifies absence of a flag or clear
  membership.

- seed:

  Isolated fibre-sampling seed, default 23492L; caller RNG restored.

- shading:

  rule (default) certifies fibre rules; none omits shading. Rule needs
  all clusters shown; a cluster subset is drawn without shading.

- shading_bins:

  Bins per polygon axis (default 150L).

## Value

A list with the following elements:

- plots:

  Polygon, MarginEntropy, ThresholdCurves, and deprecated ThresholdGrid
  ggplots. ThresholdGrid remains available for one release.

- data:

  people (mapped rows), polygon (PolygonX/Y, retained and
  RemainingProbability), vertices (Cluster, PolygonX/Y), shading (bin
  centres, BinX/BinY/Bin,
  Rule/Certified/WitnessFlagged/WitnessClear/SampleN and conservative
  MinimumMarginLower/MaximumEntropyUpper), threshold_curves,
  threshold_grid, and settings. BoundaryPct and all returned shares are
  0-1; curves display percentages. Entropy is NA for the
  entropy-rule-off curve.

- excluded_n:

  Number of unmapped input people excluded from the plots.

- notes:

  Exclusion notes, including mapped people with zero probability in
  selected clusters, omitted from Polygon only; and unresolved rule-cell
  counts.

## Details

SoftProb\_\* remain person-level blended probabilities under both soft
and hard assignment. Every cluster is a vertex of a regular polygon;
people are probability-weighted vertex averages. Two clusters form a
line segment with no shading; three form an equilateral triangle. Rule
mode enumerates every fibre vertex (supports of at most three). A
softmax dual bounds maximum entropy; margin bounds include all possible
vertex winners. Clear-margin fibre vertices are enumerated separately
for each winner; concavity bounds their minimum entropy. For k\>3 the
bounds cover the entire rectangular bin, certifying Always/Never
conservatively. Hit-and-run supplies witnesses, never a proof of
absence. Depends includes unresolved bins (Certified FALSE), not just
proven mixed fibres. This is finite-resolution certification, not an
exact planar rule for k\>3. Above six clusters, sufficient entropy/mass
bounds replace exponential clear-margin enumeration; more cells may
remain unresolved. Three-cluster point fibres are classified exactly at
bin centres, with no Depends labels. MarginEntropy carries a plotly
tooltip (use plotly::ggplotly(p, tooltip = "text")): ID, row, cluster,
top two clusters with probabilities, margin, entropy and which rule
flagged the person. Open circles always show the real
Flag_BoundaryParticipant. Subset views condition coordinates on retained
mass and show that mass with opacity. Polygon and scatter share
right-hand person-colour scales. ThresholdCurves shows the percentage
flagged by margin below OR entropy above each pair of cut-offs, with the
current pair marked and labelled. The standard x range is 0-0.5; saved
or requested values above 0.5 extend it. With no finite diagnostics
shares are NA. Previewing does not modify the object or save files.

## Scales and boundary sensitivity

NoveltyP, NoveltyQ and numeric p-value-like column names use
[`scale_color_pvalue()`](https://rdastgh1.github.io/SciDataReportR/reference/PValueScales.md)
with a compact right-hand bar and breaks at 1, 0.1, 0.05, 0.01 and
0.001. Lower p-values are drawn last and points have a dark outline.
Other numeric colours retain the SciDataReportR gradient. The polygon
has no centre label. The deprecated ThresholdGrid shows boundary
percentage for every Margin/Entropy pair: boundary means margin below
the margin threshold or normalized entropy above the entropy threshold.
Tile colours span the observed finite boundary shares (including
constant shares); all-NA grids use a 0-1 fallback. Each cell prints its
percentage and the current pair has an outlined border, helping assess
sensitivity to moving the two thresholds. BoundaryPct remains a 0-1
share in returned data. Returned grid columns are Margin and Entropy;
settings uses Margin, Entropy and BoundaryShare.

## See also

[`SOM_PlotMap()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotMap.md),
[`SOM_PlotMap3D()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_PlotMap3D.md)
