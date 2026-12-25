# Choose a SOM grid size from a grid screen

Applies the map-only selection rule to a
[`SOM_ScreenGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ScreenGrid.md)
result. Thresholds can be changed and the choice redone without
refitting any maps.

1.  Floor: `min_nodes_per_variable` nodes per clustering variable
    (default 3), so the mixture step has enough nodes to estimate spread
    in every dimension.

2.  Ceiling: the smallest of

    - the sparsity ceiling: the largest side before the smoothed
      one-person share exceeds `max_one_person_prop` or the smoothed
      empty share exceeds `max_empty_prop`;

    - the effective cap: the larger of `max_nodes_per_variable * p`
      (default 30 nodes per variable) and the rounded target grid's node
      count, limited by `max_nodes` only when explicitly supplied. The
      per-variable cap can never block the 5 \* sqrt(n) target.

3.  Choice: the 5 \* sqrt(n) target (Vesanto et al., 2000), moved into
    the allowed range. A floor above the ceiling errors; supply explicit
    dimensions or revise the screen settings.

The chosen map is also checked: a warning is given if its topographic
error is high compared with the other sides screened (a folded map), or
if its trustworthiness is below 0.80.

## Usage

``` r
SOM_SelectGrid(
  x,
  min_nodes_per_variable = 3,
  max_nodes_per_variable = 30,
  max_nodes = NULL,
  max_one_person_prop = 0.1,
  max_empty_prop = 0.05,
  noise_sd = NULL,
  select = "target",
  seed = 23492L,
  reliability = NULL
)
```

## Arguments

- x:

  A `SOMGridScreen` object.

- min_nodes_per_variable:

  Floor, in nodes per clustering variable.

- max_nodes_per_variable:

  Nominal cap in nodes per variable (default 30). The effective cap is
  max(max_nodes_per_variable \* p, target grid nodes), so it never
  blocks the rounded 5 \* sqrt(n) target. For n = 18000 and p = 15, the
  26 by 26 target is allowed despite 30 \* 15 = 450. An explicit
  max_nodes may still reduce that cap.

- max_nodes:

  Optional absolute cap on the number of nodes.

- max_one_person_prop:

  Largest allowed smoothed share of one-person nodes.

- max_empty_prop:

  Largest allowed smoothed share of empty nodes.

- noise_sd:

  Measurement noise SD in z-score units (scalar or one per variable).
  Mutually exclusive with reliability. NULL retains a screen's resolved
  measurement noise, or assumes 0.25 per variable for older screens.

- select:

  Selection rule; only `"target"` is supported.

- seed:

  Default 23492L; accepted for a consistent screen interface. Selection
  uses the already fitted screen and is deterministic.

- reliability:

  Optional reliability in between zero and one, scalar or one per
  variable. Uses noise_sd = sqrt(1 - reliability) for the diagnostic,
  not refit jitter. The source is recorded in settings; plot reference
  lines are described below.

## Value

The screen with updated `table` pass/fail columns and `selection`.

## Details

The 5 \* sqrt(n) target is clamped to the floor and the minimum sparsity
and node-cap ceiling. Stability and the comparison of mean quantization
error with the noise level are descriptive only. A floor above the
ceiling errors. selection\$ceilings reports every limit and
selection\$ceiling_binding identifies the binding limit.

## See also

[`SOM_ScreenGrid()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_ScreenGrid.md),
[`SOM_GridDecisionTable()`](https://rdastgh1.github.io/SciDataReportR/reference/SOM_GridDecisionTable.md)
