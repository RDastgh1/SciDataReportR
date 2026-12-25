# Detect unusual combinations of recorded values

Screen explicitly selected variables without changing the input data.
Flags are review candidates, not proof of entry errors. Attached
variable labels (for example from
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md))
are used for display.

## Usage

``` r
Anomaly_Detect(
  data,
  variables = NULL,
  id_var = NULL,
  stratify_by = NULL,
  methods = c("conditional", "isolation", "dates", "missingness"),
  thresholds = NULL,
  method_args = list(),
  Relabel = TRUE,
  seed = 23492L,
  date_pairs = NULL,
  explain_isolation = TRUE,
  explanation_args = list(),
  codebook = NULL,
  time_types = NULL,
  time_units = NULL,
  time_formats = NULL,
  flag_percentile = 0.99,
  TreatOrdinalAs = "Categorical"
)
```

## Arguments

- data:

  A data frame with uniquely named columns.

- variables:

  Unique character vector of model input columns. NULL (default) selects
  all supported columns except supplied ID and strata columns, reporting
  unsupported columns in Diagnostics. Names that `data` does not carry
  are skipped with a warning and recorded in an `absent_columns`
  diagnostic, so a stale entry in a long selection does not cost the
  run; `id_var`, `time_var` and `stratify_by` must exist, since a
  missing one would change what every finding means. RevalueData() is
  not required; absent codebook labels fall back to column names.
  Numeric codes remain numeric; explicitly recode categorical variables
  before detection.

- id_var:

  Optional participant ID column name; retained for review and
  automatically excluded from model variables even if selected.

- stratify_by:

  Optional character vector defining independent fits and ranks.

- methods:

  Subset of `conditional`, `isolation`, `local`, `distance`, `cellwise`,
  `dates`. Dates screening needs no optional backend package.

- thresholds:

  Named numeric cutoffs on native scores. Scores at least the cutoff are
  flagged. Without cutoffs score-only flags are `NA`. Conditional and
  date flags are native and cannot be overridden. Cellwise cutoffs use
  absolute residuals.

- method_args:

  Named lists of backend settings keyed by method. Only explicit backend
  formals are accepted, excluding wrapper-controlled data, seeds, output
  formats, weights, and input transformations. For cellwise supply DDC
  settings directly (not nested inside `DDCpars`). Dates accepts
  `min_observations = 20`, `iqr_multiplier = 3`,
  `majority_fraction = 0.95`.

- Relabel:

  Use attached labels; record missing labels and fall back to names.

- seed:

  Non-negative integer seed; the caller's RNG state is restored.

- date_pairs:

  NULL examines all unique pairs of selected date columns. Alternatively
  supply a two-column character matrix. Pair direction is always second
  minus first in selected-variable order, even if a supplied pair is
  reversed. Self-pairs and duplicate unordered pairs error. A zero-row,
  two-column matrix disables pair checks. More than 100 automatic pairs
  warns.

- explain_isolation:

  Automatically screen columns for selected isolation records? Default
  TRUE; FALSE skips this cost. Requires optional digest.

- explanation_args:

  Named list. Shared settings: method = "sensitivity" (or "shap"), top_n
  = 10 per stratum, rows = NULL (unique original row references override
  top_n), background_n = 50. Fast sensitivity settings: replacements = 3
  reference rows, batch_size = 64 features (automatically reduced to
  bound wide input batches). SHAP-only settings: nsim = 64, repeats = 3;
  requires optional fastshap \>= 0.1.1. All counts are positive
  integers; nsim and background_n must be \>= 2. Every actual model
  input is screened. No model is refit or saved; computation is serial
  and reproducible.

- codebook:

  Optional data frame with exact raw names in Variable and optional
  Label and Category columns. Nonblank explicit labels override attached
  labels; categories default to Uncategorized. Explicit Type =
  clock/duration plus TimeUnit/TimeFormat control temporal modeling
  copies; other Type values do not trigger recoding or conversion.
  Original inputs remain unchanged. Identical duplicate entries
  collapse; conflicting duplicates error. Missing/unmatched metadata and
  unused entries are diagnosed. Resolved metadata is retained in
  Metadata\$VariableMetadata, outside detection and explanation
  fingerprints.

- time_types:

  Optional named clock/duration overrides, resolved before codebook
  declarations then attached scidr_type attributes. Plain difftime
  defaults to duration; unclassified hms requires a declaration. Names
  must identify selected model columns. No temporal meaning is inferred
  from names.

- time_units:

  Named input units for untyped numeric temporal columns: secs, mins,
  hours, days or weeks (usual aliases accepted). Typed difftime/hms
  objects use their own physical unit attributes.

- time_formats:

  Named HMS, HM or MS parsing formats for text. Clock values support
  HMS/HM; durations support all three. See
  [`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md).

- flag_percentile:

  Default cutoff for score-only methods, as a fraction strictly between
  0 and 1; default 0.99 flags the top 1 percent of scores within each
  method and stratum. Applied only where a method produced scores but no
  flags at all, so native conditional, date and cellwise flags and any
  explicit `thresholds` entry always take precedence. Small strata can
  legitimately yield no flags. NULL leaves score-only methods unflagged,
  in which case ranks are the only ordering. A percentile cutoff is a
  review budget chosen for convenience, not an estimated error rate.

- TreatOrdinalAs:

  Keep ordered factors as categories or use `"Continuous"` to model
  their level ranks. ReviewData retains the original values.

## Value

A `DataAnomalyResult` list with `Results` (one record per method),
`CellResults`, `IntervalResults`, `ParticipantSummary`, `Summary`,
`Diagnostics`, `ReviewData`, `DateResults`, `Metadata`,
`FeatureSensitivity`, `FeatureContributions`, `ExplanationSummary`, and
`ExplanationMetadata`. Larger scores are more unusual; ranks are within
method and stratum. Unscored rows are not treated as normal.

## Details

Durations use local seconds. Clock fields use paired sine/cosine
features over 24 hours; model-to-source maps and exclusions are retained
in Metadata\$FeatureMaps and declarations in Metadata\$TimeConversions.
Invalid clocks are diagnosed and their field values unavailable, never
wrapped. Text parsing failures mask only affected modeling values;
missing parsing configuration makes the column unavailable. Native
missing-data policies remain in effect. Originals and classes remain in
ReviewData. Sensitivity and optional SHAP explain original columns
through the exact encoded prediction wrapper, keeping each clock pair
together. Clock cellwise evidence is collapsed by source field;
component predictions are technical details, not inferred replacement
times. Conditional clock boundaries are displayed as clock regions, not
linear clock limits or clinical ranges. LOF uses circular distances for
clock fields in mixed data and jointly scaled paired coordinates in
numeric data. Dates/time stamps remain separate: clock fields do not
enter date_pairs or imply an elapsed interval. Circular longitudinal
trajectories and stripping dates from timestamps are not supported. An
hms column left undeclared is modelled as plain seconds and recorded in
an `ambiguous_temporal_seconds` diagnostic: correct for a duration, and
for a clock it loses only wrap-around handling, so 23:50 and 00:10 read
as far apart. Declare `Type` to model a clock circularly.

FeatureSensitivity retains original values, signed ScoreDecrease
(original score minus mean score after replacing one column with
reference values), replacement-score mean/range/count and positive
ranks. Positive effects suggest columns to inspect, not errors; effects
are not additive. The same up-to-three reference rows are used across
columns and selected records within each stratum. Native missing-value
handling is retained. Replacement ranges are not confidence intervals or
error probabilities. FeatureContributions is exclusively for explicit
method = "shap" runs: adjusted additive contributions with simulation
SD/range and positive ranks. ExplanationSummary records Method, score,
status (Explained, Not requested or Unavailable), and SHAP
baseline/reconstruction fields (NA for sensitivity). ExplanationMetadata
records settings, model inputs, transformations, sampled
background/reference rows, seeds, elapsed screening time and a separate
fingerprint. Elapsed time is excluded from that fingerprint. Background
observations may contain errors. Replacing correlated or derived values
can create unrealistic combinations; neither method establishes
independent effects, clinical implausibility, interactions or
corrections. SHAP cost grows with records, features, nsim and repeats
and can be substantial for wide datasets. Explanation failures preserve
successful detection scores.

Dates and POSIXct timestamps are modeled locally as elapsed days from
per-column reference dates recorded in `Metadata$DateConversions`.
Original classes/time zones remain in `ReviewData`. Date-like strings
are not inferred. The dates method screens columns and signed within-row
intervals per stratum with outer Tukey fences (type-7 quartiles).
Negative intervals are not inherently incorrect. With zero IQR,
departures from a modal value are flagged only if its observed fraction
meets majority_fraction; otherwise unavailable. Scores measure excess
beyond limits divided by max(IQR, 1 day), aggregated by maximum per
record. These are review priorities, not error probabilities.
DateResults contains every check, original readable dates, sample sizes,
observed ranges, fence values, rules, status, flags and optional
ID/context. Column ValueDays/ranges/fences use the recorded reference;
interval values use signed days. LowerDate/UpperDate show readable
column fences. Zero dates yields not applicable. One date yields only
column checks. Chronology is learned without names, fixed calendar
rules, or date parsing.

Conditional and isolation methods use native missing-data handling.
Local and distance methods use complete rows. DDC uses native filtering.
Numeric-only methods exclude categorical columns with diagnostics. No
imputation or automatic correction is performed. Mixed-data LOF uses a
quadratic-size Gower distance matrix; select manageable strata. Backend
failures are recorded rather than replaced with another method. `.Row`
is reserved. ID, time, and strata columns cannot use result field names
(`Method`, `Stratum`, `Status`, `Score`, `Flag`, `Threshold`,
`Explanation`, `Rank`); rename conflicting context columns first.

## Conditional pattern

`conditional` uses `outliertree` to find values that are unusual within
a subgroup learned from the other columns. A numeric column with fewer
than `method_args$conditional$min_distinct` distinct values (default 10)
is compared as a category rather than as a number. Such columns – counts
that are usually zero, rarely-endorsed items – have a near-zero spread,
so every departure from the dominant value otherwise reads as an extreme
conditional outlier and the method flags much of the sample. As a
category, a rare value is judged by how often it occurs instead. Date
and clock columns are never converted, since they are few-valued by
nature in small studies and the explanations depend on their formatting.
A `conditional_discrete_as_categorical` diagnostic names the converted
columns; set `min_distinct = 0` to disable the conversion entirely.

## Unexpected missingness

The default `"missingness"` method checks whether a blank is unexpected
for that record. Without `rpart`, it only checks for gaps in groups of
variables that tend to go missing together. For example, if three fields
are usually completed together, a record missing just one of them may be
flagged. With `rpart` installed, for each selected field with both
observed and missing values it fits one small `rpart` classification
tree per analysis group, predicting whether the field is blank from the
other selected fields' values and from their own missing/observed
indicators. A blank is flagged only when its leaf holds at least
`min_reference` records of which at least `min_observed_fraction` carry
a value, so a field that is deliberately skipped for part of the sample
is not reported for the records that skip it. The leaf's decision path
is retained as the finding's comparison conditions and is what the
explanation names. Settings in `method_args$missingness` are
`min_reference = 20`, `min_observed_fraction = 0.95`, `cp = 0.01`,
`maxdepth = 4`, `max_levels = 20`, and `max_predictors = 200`;
categorical fields with more than `max_levels` values contribute their
indicator but no value splits. On wide frames, where every other field
contributes both a value column and an indicator, fitting against all of
them dominates the run time, so when the candidates exceed
`max_predictors` only the strongest by marginal association with the
blank are offered to each tree and a `missingness_predictors_screened`
diagnostic is recorded. The screen ranks candidates only – the tree
still searches the survivors in full – but a predictor that matters
solely through an interaction, with no marginal signal of its own, can
be screened out; raise `max_predictors` to widen the search at a
proportional cost in time. When no value rule is found, the blank is
judged against the group of variables it goes missing with. Those groups
are discovered, not declared: columns are clustered on how similarly
they go blank (complete-linkage on Jaccard distance over the missing
indicator), which recovers the forms a wide merged frame is built from
without knowing what any column measures. A blank is reported when the
record carries most of its group – the gap is at most `max_block_gap` of
the group – while at least `min_observed_fraction` of the records
carrying any of that group carry all of it. A record missing most of a
group has skipped the form and is not reported. Group settings are
`min_block_events = 5` (blanks a column needs before it can join a
group), `min_block_size = 3`, `block_similarity = 0.8` and
`max_block_gap = 0.5`; the discovered groups are returned in
`Metadata$Settings$missingness$Blocks` and shown on the explorer page so
the grouping can be checked before its findings are believed. A blank
explained by neither a value rule nor a group has no comparison group at
all and is **not** reported: a `missingness_unexplained` diagnostic is
recorded, and the column appears in the explorer's completeness table
instead. This is deliberate – "this column is mostly full and you are
blank" is a fact about the column, not an anomaly about the record. The
reviewed row is excluded; with an ID, all records with that ID are
excluded. Missing IDs use row exclusion. The leaf's observed fraction is
a descriptive score, not a validated prediction or error probability.
`thresholds["missingness"]` overrides the observed-fraction cutoff,
retaining minimum reference support; `flag_percentile` does not apply.
Only [`is.na()`](https://rdrr.io/r/base/NA.html) values are missing:
sentinel codes are not automatically recoded. Skip logic and selective
testing can explain flags. No values are filled. All-missing columns
cannot be assessed. Comparisons are cached across fields, with cost
increasing with the number of selected variables and comparison groups.
Exclude `"missingness"` from `methods` to disable this screening.

## References

The conditional, isolation, local, distance and cellwise methods use
`outliertree`, `isotree`, `dbscan`, `robustbase` and `cellWise`,
respectively. Missingness trees use `rpart`. Optional SHAP estimates use
`fastshap`.

Cortes D (2026). outliertree: Explainable Outlier Detection Through
Decision Tree Conditioning. R package version 1.10.0-2.
[doi:10.32614/CRAN.package.outliertree](https://doi.org/10.32614/CRAN.package.outliertree)

Cortes D (2026). isotree: Isolation-Based Outlier Detection. R package
version 0.6.1-5.
[doi:10.32614/CRAN.package.isotree](https://doi.org/10.32614/CRAN.package.isotree)

Hahsler M, Piekenbrock M, Doran D (2019). dbscan: Fast Density-Based
Clustering with R. Journal of Statistical Software, 91(1), 1-30.
[doi:10.18637/jss.v091.i01](https://doi.org/10.18637/jss.v091.i01)

Maechler M, Rousseeuw P, Croux C, Todorov V, Ruckstuhl A,
Salibian-Barrera M, Verbeke T, Koller M, Conceicao EL, Anna di Palma M
(2026). robustbase: Basic Robust Statistics. R package version 0.99-7.
[doi:10.32614/CRAN.package.robustbase](https://doi.org/10.32614/CRAN.package.robustbase)

Raymaekers J, Rousseeuw P (2026). cellWise: Analyzing Data with Cellwise
Outliers. R package version 2.5.7.
[doi:10.32614/CRAN.package.cellWise](https://doi.org/10.32614/CRAN.package.cellWise)

Therneau T, Atkinson B (2026). rpart: Recursive Partitioning and
Regression Trees. R package version 4.1.27.
[doi:10.32614/CRAN.package.rpart](https://doi.org/10.32614/CRAN.package.rpart)

Greenwell B (2024). fastshap: Fast Approximate Shapley Values. R package
version 0.1.1.
[doi:10.32614/CRAN.package.fastshap](https://doi.org/10.32614/CRAN.package.fastshap)

## See also

[See full
example](https://rdastgh1.github.io/SciDataReportR/articles/data-anomalies.html)

[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md),
[`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md);
[`vignette("data-anomalies")`](https://rdastgh1.github.io/SciDataReportR/articles/data-anomalies.md)
for the workflow.

Other data anomalies:
[`Anomaly_CreateReport()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReport.md),
[`Anomaly_CreateReviewQueue()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_CreateReviewQueue.md),
[`Anomaly_DetectLongitudinal()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_DetectLongitudinal.md),
[`Anomaly_Explore()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_Explore.md),
[`Anomaly_PlotTrajectories()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_PlotTrajectories.md),
[`Anomaly_SaveExplorer()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SaveExplorer.md),
[`Anomaly_SummarizeDecisions()`](https://rdastgh1.github.io/SciDataReportR/reference/Anomaly_SummarizeDecisions.md)

## Examples

``` r
set.seed(24)
df_Example <- data.frame(ID = 1:80, x = rnorm(80))
df_Example$y <- df_Example$x + rnorm(80, sd = 0.1)
df_Example$y[1] <- 10
if (requireNamespace("robustbase", quietly = TRUE)) {
  anomalies <- Anomaly_Detect(df_Example, c("x", "y"),
    id_var = "ID", methods = "distance")
  anomalies$Results
}
#> # A tibble: 80 × 10
#>     .Row Method   Stratum Status   Score Flag  Threshold Explanation  Rank    ID
#>    <int> <chr>      <int> <chr>    <dbl> <lgl>     <dbl> <chr>       <int> <int>
#>  1     1 distance       1 evalu… 128.    TRUE       31.0 NA              1     1
#>  2     2 distance       1 evalu…   0.903 FALSE      31.0 NA             52     2
#>  3     3 distance       1 evalu…   2.11  FALSE      31.0 NA             15     3
#>  4     4 distance       1 evalu…   1.37  FALSE      31.0 NA             36     4
#>  5     5 distance       1 evalu…   1.19  FALSE      31.0 NA             40     5
#>  6     6 distance       1 evalu…   1.37  FALSE      31.0 NA             35     6
#>  7     7 distance       1 evalu…   2.49  FALSE      31.0 NA              9     7
#>  8     8 distance       1 evalu…   1.14  FALSE      31.0 NA             45     8
#>  9     9 distance       1 evalu…   0.918 FALSE      31.0 NA             49     9
#> 10    10 distance       1 evalu…   0.216 FALSE      31.0 NA             77    10
#> # ℹ 70 more rows
```
