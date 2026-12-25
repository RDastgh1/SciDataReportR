# Summarize participant transitions for a binary longitudinal condition

Create participant-level and condition-level summary tables for a binary
condition observed across repeated visits. The summary uses the same
transition logic and data preparation workflow as
[`PlotSwimmerTransitions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSwimmerTransitions.md)
so that plotting and summary outputs remain aligned.

## Usage

``` r
SummarizeTransitions(
  data,
  id_var,
  time_var,
  status_var,
  date_var = NULL,
  participant_subset = NULL,
  max_participants = NULL,
  order_participants_by = c("first_positive", "first_transition", "ever_positive",
    "ever_positive_then_burden", "input_order", "n_visits", "n_positive", "pct_positive"),
  x_axis_type = c("visit", "date", "time_from_baseline"),
  time_from_baseline_unit = c("days", "months", "years")
)
```

## Arguments

- data:

  A data frame containing repeated observations per participant.

- id_var:

  Unquoted column name identifying the participant.

- time_var:

  Unquoted column name representing visit order, visit number, or time
  index.

- status_var:

  Unquoted column name representing the binary condition status.

- date_var:

  Optional unquoted visit date column. This is required when
  `x_axis_type = "date"` or `x_axis_type = "time_from_baseline"`.

- participant_subset:

  Optional vector of participant IDs to include.

- max_participants:

  Optional maximum number of participants to retain after ordering is
  applied.

- order_participants_by:

  Character string controlling participant order. Options are
  `"first_positive"`, `"first_transition"`, `"ever_positive"`,
  `"ever_positive_then_burden"`, `"input_order"`, `"n_visits"`,
  `"n_positive"`, and `"pct_positive"`.

- x_axis_type:

  Character string indicating whether longitudinal ordering should
  follow aligned visit number (`"visit"`), actual date (`"date"`), or
  elapsed time from baseline (`"time_from_baseline"`).

- time_from_baseline_unit:

  Character string specifying the unit for
  `x_axis_type = "time_from_baseline"`. Options are `"days"`,
  `"months"`, and `"years"`.

## Value

A list with:

- `participant_summary`: participant-level summary table

- `condition_summary`: one-row tibble with overall counts

- `Plots`: figures for the two summaries, described below

## Details

Transition rules are:

- `0 -> 1` = developed condition

- `1 -> 0` = resolved condition

Missing values remain missing and are not recoded to 0.

The returned condition-level summary includes:

- number of participants

- number ever positive

- number who developed the condition

- number who resolved the condition

- number sustained after development

- number sustained after resolution

## Figures

`Plots$ConditionCascade` shows counts and percentages of the cohort.
`Plots$TransitionPatterns` assigns each participant to one pattern. The
indicators in `participant_summary` can overlap. For example, a
participant can develop and subsequently resolve the condition.

## See also

[`PlotSwimmerTransitions()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotSwimmerTransitions.md)
for the participant-level swimmer plot.

## Examples

``` r
toy_df <- tibble::tibble(
  ParticipantID = rep(paste0("P", 1:4), each = 4),
  VisitOrder = rep(1:4, times = 4),
  VisitDate = rep(seq.Date(as.Date("2024-01-01"), by = "month", length.out = 4), times = 4),
  MetSBinary = c(
    0, 0, 1, 1,
    1, 1, 0, 0,
    0, 0, 0, 0,
    TRUE, TRUE, TRUE, TRUE
  )
)

transitions <- SummarizeTransitions(
  data = toy_df,
  id_var = ParticipantID,
  time_var = VisitOrder,
  status_var = MetSBinary,
  date_var = VisitDate,
  x_axis_type = "time_from_baseline",
  time_from_baseline_unit = "months"
)

transitions$condition_summary
#> # A tibble: 1 × 6
#>   n_participants n_ever_positive n_developed_condition n_resolved_condition
#>            <int>           <int>                 <int>                <int>
#> 1              4               3                     1                    1
#> # ℹ 2 more variables: n_sustained_after_development <int>,
#> #   n_sustained_after_resolution <int>

# \donttest{
# A larger cohort, where a positive visit tends to be followed by another
set.seed(9)
n_participants <- 60

df_Longitudinal <- do.call(rbind, lapply(seq_len(n_participants), function(i) {
  n_visits <- sample(3:5, 1)
  status <- numeric(n_visits)
  status[1] <- stats::rbinom(1, 1, 0.3)
  for (j in seq_len(n_visits)[-1]) {
    status[j] <- stats::rbinom(1, 1, if (status[j - 1] == 1) 0.8 else 0.25)
  }
  data.frame(
    ParticipantID = sprintf("P%02d", i),
    VisitOrder = seq_len(n_visits),
    MetSBinary = status
  )
}))

transitions <- SummarizeTransitions(
  data = df_Longitudinal,
  id_var = ParticipantID,
  time_var = VisitOrder,
  status_var = MetSBinary
)

# Six counts in one row
FreezeTableHeader(transitions$condition_summary, full_width = TRUE)
#> <style>.cell-output-display:has(> table[data-sdr-sticky]) {overflow:visible !important;}table[data-sdr-sticky] {overflow-wrap:anywhere;}table[data-sdr-sticky] thead th {z-index:2;}</style>
#> <table data-sdr-sticky="page" class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> n_participants </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> n_ever_positive </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> n_developed_condition </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> n_resolved_condition </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> n_sustained_after_development </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> n_sustained_after_resolution </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:right;"> 60 </td>
#>    <td style="text-align:right;"> 43 </td>
#>    <td style="text-align:right;"> 30 </td>
#>    <td style="text-align:right;"> 15 </td>
#>    <td style="text-align:right;"> 13 </td>
#>    <td style="text-align:right;"> 4 </td>
#>   </tr>
#> </tbody>
#> </table>

# The same six numbers as a cascade
transitions$Plots$ConditionCascade


# The cohort split into mutually exclusive patterns
transitions$Plots$TransitionPatterns


# The participant-level table
FreezeTableHeader(
  dplyr::select(
    transitions$participant_summary,
    .plot_id, n_visits, n_positive, pct_positive, ever_positive,
    developed_condition, resolved_condition
  ),
  height = "300px", full_width = TRUE
)
#> <div style="border: 1px solid #ddd; padding: 0;overflow-y: scroll; height:300px; "><table class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> .plot_id </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> n_visits </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> n_positive </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> pct_positive </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> ever_positive </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> developed_condition </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> resolved_condition </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> P06 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.5000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P07 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.7500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P10 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.4000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P11 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 1.0000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P13 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 1.0000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P19 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 1.0000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P20 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 1.0000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P26 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 1.0000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P27 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.7500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P30 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.6000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P32 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.7500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P43 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.6666667 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P44 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.4000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P49 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 1.0000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P53 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P56 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.6000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P58 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 1.0000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P60 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.6666667 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P05 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.6666667 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P08 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.3333333 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P23 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.7500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P24 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.7500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P36 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 0.8000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P39 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 0.8000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P42 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.7500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P50 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P02 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.6000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P04 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.6000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P29 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.3333333 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P38 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P46 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P51 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0.6000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P15 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.4000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P18 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P34 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P37 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.4000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P45 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.4000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P47 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 2 </td>
#>    <td style="text-align:right;"> 0.4000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P54 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2500000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P09 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P17 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P33 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P52 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 0.2000000 </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> TRUE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P01 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P03 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P12 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P14 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P16 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P21 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P22 </td>
#>    <td style="text-align:right;"> 5 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P25 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P28 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P31 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P35 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P40 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P41 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P48 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P55 </td>
#>    <td style="text-align:right;"> 3 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P57 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> P59 </td>
#>    <td style="text-align:right;"> 4 </td>
#>    <td style="text-align:right;"> 0 </td>
#>    <td style="text-align:right;"> 0.0000000 </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>    <td style="text-align:left;"> FALSE </td>
#>   </tr>
#> </tbody>
#> </table></div>
# }
```
