# Screen SOM grid sizes from the map alone

Trains self-organizing maps over a range of square grid sizes and
measures each map before any clustering model is fitted. No value of `k`
and no Mclust covariance model enters the screen, so the chosen map is
fixed before candidate cluster solutions are compared on it.
[`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
runs this screen automatically when no grid size is supplied.

For every side the screen reports:

- resolution: variance captured and quantization error (mean distance
  from each person to their node);

- map error: topographic error (share of people whose two closest nodes
  are not adjacent);

- neighbourhood preservation: trustworthiness and continuity on a sample
  of people (Venna and Kaski, 2001);

- sparse nodes: empty, one-person and low-density nodes;

- stability: Cohen's kappa for "same or adjacent node" between pairs of
  maps, both across seeds and across seeds plus jitter (small normal
  noise added to every z-score; Hennig, 2007). Every participant is kept
  in every refit: subsamples overstate sparse nodes because the final
  map is trained on everyone.

Trustworthiness measures whether the map's k = 10 nearest neighbours are
also neighbours in the data (Venna and Kaski; k is reduced for tiny
samples). Continuity measures whether the data's k = 10 nearest
neighbours remain neighbours on the map (Venna and Kaski; the same
small-sample reduction applies). Low-density nodes are occupied nodes
with fewer than `low_density_n` people, reported only, alongside empty
nodes. Neighbour kappa is agreement beyond chance between two refitted
maps on whether sampled pairs share or neighbour a node; it is reported
only and typically falls as map size grows.

The grid is then chosen by
[`SOM_SelectGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_SelectGrid.md).

## Usage

``` r
SOM_ScreenGrid(
  data,
  variables = NULL,
  ZScoreType = c("Center and Scale", "Center Only", "Scale Only", "ZScoreObj",
    "PreZScored"),
  ZScoreObject = NULL,
  ZScoreVars = NULL,
  sides = NULL,
  refits = NULL,
  jitter_sd = 0.25,
  seed = 23492L,
  som_topo = "hexagonal",
  som_neigh = "gaussian",
  som_epochs = 100L,
  min_nodes_per_variable = 3,
  max_nodes_per_variable = 30,
  max_nodes = NULL,
  max_one_person_prop = 0.1,
  max_empty_prop = 0.05,
  low_density_n = 3L,
  pair_sample = 20000L,
  trust_sample = 1000L,
  trust_k = 10L,
  select = "target",
  progress = FALSE,
  cores = 1L,
  reliability = NULL,
  noise_sd = NULL
)
```

## Arguments

- data:

  A data frame.

- variables:

  Numeric clustering variables. Defaults to all numeric columns.

- ZScoreType, ZScoreObject, ZScoreVars:

  Preprocessing, as in
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md),
  so the screen sees the same matrix as the pipeline.

- sides:

  Optional integer vector of square grid sides to screen. By default the
  screen covers two sides below the smaller of the variable floor and
  the 5 \* sqrt(n) target, up to two sides above the larger of the two,
  and never more than one side past the cap. Wide ranges are screened
  every other side, always keeping the floor, target and cap.

- refits:

  Map refits per side for each perturbation (seed, and seed plus
  jitter). Default `5`, or `3` when there are more than 5,000
  participants.

- jitter_sd:

  Stability-perturbation SD in z-score units, one value or one per
  variable (default 0.25). Independent of measurement noise: changing
  reliability or noise_sd alone does not change the refitted maps.

- seed:

  SOM seed, default 23492L. The first seed refit of each side is exactly
  the map
  [`CreateClusterModel_SOM_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_SOM_MClust.md)
  trains with the same seed.

- som_topo, som_neigh, som_epochs:

  SOM topology, neighbourhood function and batch epochs, matching the
  pipeline defaults.

- min_nodes_per_variable, max_nodes_per_variable, max_nodes,
  max_one_person_prop, max_empty_prop, select:

  Selection settings passed to
  [`SOM_SelectGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_SelectGrid.md).

- low_density_n:

  Nodes holding fewer than this many people are counted as low-density
  (reported, not used for selection). Default `3`.

- pair_sample:

  Number of person pairs sampled for neighbour kappa.

- trust_sample, trust_k:

  Sample size and neighbourhood size for trustworthiness and continuity.

- progress:

  Print one line per screened side.

- cores:

  Workers for per-side refits, using the clustering stability backend.
  Default 1. Seeds are fixed per fit; serial and parallel metrics match.
  refit_status records failures and table reports seed/jitter success
  rates. If all seed fits fail for a side, screening stops with the
  cause.

- reliability:

  Optional measurement reliability in between zero and one, one value or
  one per fitting variable, in fitting-variable order. The noise
  diagnostic uses noise_sd = sqrt(1 - reliability), in z-score units.
  Cannot be combined with noise_sd. Values of 1 imply zero measurement
  noise.

- noise_sd:

  Optional nonnegative measurement noise SD in z-score units, one value
  or one per variable. If neither noise_sd nor reliability is supplied,
  assume 0.25 per variable, independently of jitter_sd. Settings retain
  noise_sd, reliability, noise_source, noise_description and the
  Euclidean noise_distance = sqrt(sum(noise_sd^2)); the source is
  described in settings and this help page. table\$FinerThanNoise
  records whether mean quantization error is below this level; despite
  its historical name, it does not establish noise fitting.

## Value

A `SOMGridScreen` object with `table` (one row per side), `refit_status`
(Side, Refit, Type, Status, Error for seed and jitter fits),
`table$SuccessRate_seed` and `table$SuccessRate_jitter` (shares fitted),
`refits` (one row per seed refit), `pairs` (one row per pair of refits),
`selection` (chosen side, floor, ceilings, reason, warnings) and
`settings` and `plots$screen`. The screening figure uses one column of
panels with a shared x axis and in-panel labels; its
`recommended_height` attribute gives a suggested height in inches (9
inches for five panels).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns the
same figure. Use
[`SOM_GridDecisionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_GridDecisionTable.md)
for a formatted table.

## Reading the screen plot

Grey shading marks the allowed grid interval; the dotted vertical line
is the 5 \* sqrt(n) target and the solid line the selected side. Dashed
horizontal lines show the noise distance on map-error panels and
sparsity limits on occupancy panels. Noise from reliability uses
sqrt(1 - reliability) per variable, then sqrt(sum(noise_sd^2)); without
supplied reliability/noise_sd, the level assumes noise SD 0.25 per
variable. This is an assumption, not an estimated reliability. The
comparison is descriptive; it does not select the grid or establish that
the map fits noise. The level is the root mean squared length of a
single error vector, not a mean retest distance.
settings\$noise_description names the actual source. Metric names are
printed in their panels. No subtitles or captions are added.

## Output shares and plots

table\$Nodes is integer. EmptyNodeShare, OnePersonNodeShare,
LowDensityNodeShare and PeopleOnLowDensityShare are mean shares across
refits, with corresponding \_SD columns. They replace misleading \*Nodes
and PeopleOnLowDensity names. SmoothedEmptyNodeShare and
SmoothedOnePersonNodeShare are weighted quasibinomial predictions of
node shares versus log(people per node), with node count as the weight.
Small nonzero predictions are expected; selection uses their full
precision. SOM_GridDecisionTable displays percentages to one decimal.
The plot is available as \$plots\$screen, also at
model\$ModelInfo_SOM\$grid_screen\$plots\$screen. Reselecting refreshes
it.

## References

[`kohonen::supersom()`](https://rdrr.io/pkg/kohonen/man/supersom.html)
fits each candidate map.

Wehrens R, Kruisselbrink J (2018). Flexible Self-Organizing Maps in
kohonen 3.0. Journal of Statistical Software, 87(7), 1-18.
[doi:10.18637/jss.v087.i07](https://doi.org/10.18637/jss.v087.i07)

Vesanto J, Himberg J, Alhoniemi E, Parhankangas J (2000). SOM Toolbox
for Matlab 5. Helsinki University of Technology, Report A57.

Kiviluoto K (1996). Topology preservation in self-organizing maps.
Proceedings of the IEEE International Conference on Neural Networks,
294-299.

Venna J, Kaski S (2001). Neighborhood preservation in nonlinear
projection methods: an experimental study. ICANN 2001, 485-491.

Hennig C (2007). Cluster-wise assessment of cluster stability.
Computational Statistics & Data Analysis 52, 258-271.

## See also

[`SOM_SelectGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_SelectGrid.md),
[`SOM_GridDecisionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_GridDecisionTable.md)
