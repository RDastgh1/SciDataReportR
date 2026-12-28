# Plot longitudinal swimmer timelines

Create swimmer-style longitudinal timeline plots from long-format visit
data. Each row in the input data represents a subject visit or
observation. The function can visualize longitudinal state trajectories,
visit timing, and events over time.

## Usage

``` r
PlotTimeSwimmer(
  data,
  id_var,
  time_var,
  State = NULL,
  Event = NULL,
  EventType = NULL,
  TimeScale = c("from_first", "observed", "from_event"),
  EventReference = NULL,
  StateInterval = c("forward", "point"),
  Format = c("state_path", "visit_points", "event_rug", "minimal"),
  sort_by = c("duration", "last_time", "first_time", "state", "id"),
  time_unit = c("auto", "days", "weeks", "months", "years", "visits"),
  Relabel = TRUE,
  codebook = NULL,
  LineWidth = 5,
  point_size = 2.5,
  Alpha = 0.9,
  base_size = 13,
  Data = lifecycle::deprecated(),
  ID = lifecycle::deprecated(),
  Codebook = lifecycle::deprecated(),
  Time = lifecycle::deprecated(),
  SortBy = lifecycle::deprecated(),
  TimeUnit = lifecycle::deprecated(),
  PointSize = lifecycle::deprecated(),
  BaseSize = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame in long format with one row per visit or observation.

- id_var:

  Character string naming the participant ID column.

- time_var:

  Character string naming the time variable.

- State:

  Optional character string naming a state/group variable used for
  coloring timelines or visit points.

- Event:

  Optional character string naming a logical or binary event indicator
  variable.

- EventType:

  Optional character string naming an event category variable. Used for
  event point shapes/colors.

- TimeScale:

  Character. One of `"from_first"`, `"observed"`, or `"from_event"`.

  `"observed"` uses raw observed time values.

  `"from_first"` normalizes each subject relative to their first
  observed timepoint.

  `"from_event"` normalizes each subject relative to the first
  occurrence of `EventReference`.

- EventReference:

  Value identifying an event. For a logical indicator, set this to
  `TRUE`. With `NULL`, every nonmissing value gets a marker, including
  `FALSE` and 0. Required for `TimeScale = "from_event"`.

- StateInterval:

  Character. One of `"forward"` or `"point"`.

  `"forward"` extends the current state forward until the next visit.

  `"point"` only colors visit points without extending intervals.

- Format:

  Character. One of `"state_path"`, `"visit_points"`, `"event_rug"`, or
  `"minimal"`.

- sort_by:

  Character. One of `"duration"`, `"last_time"`, `"first_time"`,
  `"state"`, or `"id"`.

- time_unit:

  Character. One of `"auto"`, `"days"`, `"weeks"`, `"months"`,
  `"years"`, or `"visits"`. With `"auto"`, dates and explicit day names
  such as `Day`, `DaysSinceBaseline`, `days_since_enrollment` and
  `StudyDay` use days. Other numeric time variables default to visits.

- Relabel:

  Logical. If `TRUE`, use labels from `Codebook` or variable attributes
  when available.

- codebook:

  Optional codebook data frame with columns `Variable` and `Label`.

- LineWidth:

  Numeric line width for swimmer segments. Default is `5`.

- point_size:

  Numeric point size for visit/event points. Default is `2.5`.

- Alpha:

  Numeric alpha transparency for swimmer segments. Default is `0.9`.

- base_size:

  Base font size for the plot theme. Default is `13`.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- ID:

  **Deprecated** (since 19.15.0). Use `id_var` instead.

- Codebook:

  **Deprecated** (since 19.15.0). Use `codebook` instead.

- Time:

  Deprecated. Use `time_var`.

- SortBy:

  Deprecated. Use `sort_by`.

- TimeUnit:

  Deprecated. Use `time_unit`.

- PointSize:

  Deprecated. Use `point_size`.

- BaseSize:

  Deprecated. Use `base_size`.

## Value

A `ggplot` object.

## Details

Time can be represented using dates or numeric visit values. Timelines
can optionally be normalized relative to each participant's first visit
or the first occurrence of a specified event.

States can either be displayed as continuous intervals extending forward
until the next visit (`StateInterval = "forward"`) or shown only as
visit points (`StateInterval = "point"`).

## Visit order and event timing

State paths extend each state to the next visit, and ordering by
duration puts the longest observed timelines at the top. Visit points
instead retain only the observed visits, and `last_time` ranks
participants by their most recent observed follow-up.

Event rugs center time on each participant's first flare, so the input
includes only participants who experienced the selected event; ordering
by state then groups participants by their initial clinical state.

## See also

[`PlotSwimmerTransitions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSwimmerTransitions.md),
[`SummarizeTransitions()`](https://rdastgh1.github.io/SciDataReportR/reference/SummarizeTransitions.md),
[`PlotTimeDistribution()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotTimeDistribution.md)

## Examples

``` r
df_swimmer <- tibble::tibble(
  ID = c("P01", "P01", "P01", "P02", "P02", "P03", "P03", "P03", "P04", "P04"),
  Day = c(0, 90, 365, 0, 270, 0, 180, 540, 0, 120),
  State = c("Stable", "Flare", "Recovered", "Stable", "Stable",
            "Flare", "Flare", "Recovered", "Stable", "Withdrawn"),
  Event = c(FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE),
  EventType = c(NA, "Flare", NA, NA, NA, "Flare", NA, NA, NA, "Withdrawal")
)

# State paths, ordered by duration
PlotTimeSwimmer(
  data = df_swimmer,
  id_var = "ID",
  time_var = "Day",
  State = "State",
  Event = "Event",
  EventType = "EventType",
  EventReference = TRUE,
  Format = "state_path",
  sort_by = "duration",
  time_unit = "months"
)


# Visit points, ordered by last observed follow-up
PlotTimeSwimmer(
  data = df_swimmer,
  id_var = "ID",
  time_var = "Day",
  State = "State",
  Format = "visit_points",
  sort_by = "last_time",
  time_unit = "months"
)


# Event rugs, centered on each participant's first flare
PlotTimeSwimmer(
  data = subset(df_swimmer, ID %in% c("P01", "P03")),
  id_var = "ID",
  time_var = "Day",
  State = "State",
  Event = "Event",
  EventType = "EventType",
  TimeScale = "from_event",
  EventReference = TRUE,
  Format = "event_rug",
  sort_by = "state",
  time_unit = "months"
)

```
