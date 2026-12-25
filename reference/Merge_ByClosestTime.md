# Merge Two Data Frames by Closest Time

Merge two data frames based on the closest time in the specified time
columns. It optionally merges using one or more matching variables
(e.g., IDs). The resulting merged data frame contains the closest time
matches and time differences.

## Usage

``` r
Merge_ByClosestTime(
  DataFrame1,
  DataFrame2,
  TimeVar1,
  TimeVar2,
  keys = NULL,
  is_date = FALSE,
  MergeBy = lifecycle::deprecated(),
  max_time_difference = Inf,
  time_units = NULL,
  direction = c("closest", "earlier", "later"),
  ties = c("earlier", "later", "first", "error")
)
```

## Arguments

- DataFrame1:

  A data frame containing the first set of data.

- DataFrame2:

  A data frame containing the second set of data.

- TimeVar1:

  The name of the time variable in DataFrame1 (as a string).

- TimeVar2:

  The name of the time variable in DataFrame2 (as a string).

- keys:

  Optional. Character vector of variable(s) to merge by. Must exist in
  BOTH data frames and be in the same order.

- is_date:

  Logical. Indicates whether the time variables are dates (TRUE) or
  POSIXct (FALSE).

- MergeBy:

  **Deprecated** (since 19.15.0). Use `keys` instead.

- max_time_difference:

  Largest allowed absolute gap in `time_units`. The default is
  unlimited. A gap equal to the limit is included.

- time_units:

  Use "days", "hours", "minutes" or "seconds". Defaults to days for
  dates and seconds for timestamps. Numeric times must already use the
  requested units (default seconds).

- direction:

  Match the closest record, or require a record on or before ("earlier")
  or on or after ("later") the first time.

- ties:

  For equal gaps choose "earlier", "later", "first" in input order, or
  "error". Identical timestamps use input order and are flagged.

## Value

A list containing `merged_dataframe` in the original row order, signed
numeric `time_differences`, `time_units` and `Diagnostics`. Inspect
`Diagnostics$Matches` for source row numbers, ties and exclusions.

## Checking the match

A positive gap means the second record came later. Missing times or keys
never match. Unmatched rows keep their original data and receive missing
values for the added columns. A lab can be used for more than one visit.
Omitting keys allows matches across participants.

In the example, three participants are matched within two weeks, while
the fourth has only a lab predating the visit by more than seven
months - that row should be dropped rather than analyzed as if the two
measurements were contemporaneous. Always inspect `time_differences`
before using the merged data.

## See also

[`Merge_FragmentedRecords()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_FragmentedRecords.md),
[`Merge_Validate()`](https://rdastgh1.github.io/SciDataReportR/reference/Merge_Validate.md)

## Examples

``` r
# Clinic visits with blood pressure
visits <- data.frame(
  id         = c("A", "B", "C", "D"),
  visit_date = as.Date(c("2024-03-01", "2024-05-20", "2024-02-10",
                         "2024-04-01")),
  sbp        = c(120, 135, 128, 142)
)

# Lab draws (multiple per participant, on different dates)
labs <- data.frame(
  id         = c("A", "A", "B", "B", "C", "D"),
  lab_date   = as.Date(c("2024-01-05", "2024-03-10", "2024-01-20",
                         "2024-06-01", "2024-02-15", "2023-08-15")),
  creatinine = c(0.9, 1.1, 0.8, 1.0, 1.2, 1.4)
)

ShowTable <- function(x, caption = NULL) {
  kableExtra::kable_styling(
    knitr::kable(x, format = "html", caption = caption),
    bootstrap_options = c("striped", "hover", "condensed"),
    full_width = FALSE
  )
}

# The two tables do not line up
ShowTable(visits, "Clinic visits")
#> <table class="table table-striped table-hover table-condensed" style="width: auto !important; margin-left: auto; margin-right: auto;">
#> <caption>Clinic visits</caption>
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;"> id </th>
#>    <th scope="col" style="text-align:left;"> visit_date </th>
#>    <th scope="col" style="text-align:right;"> sbp </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> A </td>
#>    <td style="text-align:left;"> 2024-03-01 </td>
#>    <td style="text-align:right;"> 120 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> B </td>
#>    <td style="text-align:left;"> 2024-05-20 </td>
#>    <td style="text-align:right;"> 135 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> C </td>
#>    <td style="text-align:left;"> 2024-02-10 </td>
#>    <td style="text-align:right;"> 128 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> D </td>
#>    <td style="text-align:left;"> 2024-04-01 </td>
#>    <td style="text-align:right;"> 142 </td>
#>   </tr>
#> </tbody>
#> </table>
ShowTable(labs, "Lab draws")
#> <table class="table table-striped table-hover table-condensed" style="width: auto !important; margin-left: auto; margin-right: auto;">
#> <caption>Lab draws</caption>
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;"> id </th>
#>    <th scope="col" style="text-align:left;"> lab_date </th>
#>    <th scope="col" style="text-align:right;"> creatinine </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> A </td>
#>    <td style="text-align:left;"> 2024-01-05 </td>
#>    <td style="text-align:right;"> 0.9 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> A </td>
#>    <td style="text-align:left;"> 2024-03-10 </td>
#>    <td style="text-align:right;"> 1.1 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> B </td>
#>    <td style="text-align:left;"> 2024-01-20 </td>
#>    <td style="text-align:right;"> 0.8 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> B </td>
#>    <td style="text-align:left;"> 2024-06-01 </td>
#>    <td style="text-align:right;"> 1.0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> C </td>
#>    <td style="text-align:left;"> 2024-02-15 </td>
#>    <td style="text-align:right;"> 1.2 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> D </td>
#>    <td style="text-align:left;"> 2023-08-15 </td>
#>    <td style="text-align:right;"> 1.4 </td>
#>   </tr>
#> </tbody>
#> </table>

# For each visit, attach the lab drawn closest in time (within participant)
res <- Merge_ByClosestTime(
  visits, labs,
  TimeVar1 = "visit_date",
  TimeVar2 = "lab_date",
  keys = "id",
  is_date = TRUE
)

res$Diagnostics$Matches
#> # A tibble: 4 × 6
#>   LeftRow RightRow TimeDifference Tied  Reused Status 
#>     <int>    <int>          <dbl> <lgl> <lgl>  <chr>  
#> 1       1        2              9 FALSE FALSE  Matched
#> 2       2        4             12 FALSE FALSE  Matched
#> 3       3        5              5 FALSE FALSE  Matched
#> 4       4        6           -230 FALSE FALSE  Matched
# To exclude distant labs during matching, set max_time_difference = 14.
# One row per visit, with the nearest lab attached
ShowTable(res$merged_dataframe, "Visits with nearest lab")
#> <table class="table table-striped table-hover table-condensed" style="width: auto !important; margin-left: auto; margin-right: auto;">
#> <caption>Visits with nearest lab</caption>
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;"> id </th>
#>    <th scope="col" style="text-align:left;"> visit_date </th>
#>    <th scope="col" style="text-align:right;"> sbp </th>
#>    <th scope="col" style="text-align:left;"> lab_date </th>
#>    <th scope="col" style="text-align:right;"> creatinine </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> A </td>
#>    <td style="text-align:left;"> 2024-03-01 </td>
#>    <td style="text-align:right;"> 120 </td>
#>    <td style="text-align:left;"> 2024-03-10 </td>
#>    <td style="text-align:right;"> 1.1 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> B </td>
#>    <td style="text-align:left;"> 2024-05-20 </td>
#>    <td style="text-align:right;"> 135 </td>
#>    <td style="text-align:left;"> 2024-06-01 </td>
#>    <td style="text-align:right;"> 1.0 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> C </td>
#>    <td style="text-align:left;"> 2024-02-10 </td>
#>    <td style="text-align:right;"> 128 </td>
#>    <td style="text-align:left;"> 2024-02-15 </td>
#>    <td style="text-align:right;"> 1.2 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> D </td>
#>    <td style="text-align:left;"> 2024-04-01 </td>
#>    <td style="text-align:right;"> 142 </td>
#>    <td style="text-align:left;"> 2023-08-15 </td>
#>    <td style="text-align:right;"> 1.4 </td>
#>   </tr>
#> </tbody>
#> </table>

# The gap for each match, which decides whether it is usable
ShowTable(
  data.frame(
    id = res$merged_dataframe$id,
    visit_date = res$merged_dataframe$visit_date,
    DaysToNearestLab = as.numeric(res$time_differences)
  ),
  "Time gap between each visit and its matched lab"
)
#> <table class="table table-striped table-hover table-condensed" style="width: auto !important; margin-left: auto; margin-right: auto;">
#> <caption>Time gap between each visit and its matched lab</caption>
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;"> id </th>
#>    <th scope="col" style="text-align:left;"> visit_date </th>
#>    <th scope="col" style="text-align:right;"> DaysToNearestLab </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> A </td>
#>    <td style="text-align:left;"> 2024-03-01 </td>
#>    <td style="text-align:right;"> 9 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> B </td>
#>    <td style="text-align:left;"> 2024-05-20 </td>
#>    <td style="text-align:right;"> 12 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> C </td>
#>    <td style="text-align:left;"> 2024-02-10 </td>
#>    <td style="text-align:right;"> 5 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> D </td>
#>    <td style="text-align:left;"> 2024-04-01 </td>
#>    <td style="text-align:right;"> -230 </td>
#>   </tr>
#> </tbody>
#> </table>
```
