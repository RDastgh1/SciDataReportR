# SciDataReportR API reference

Generated from `NAMESPACE` and `man/*.Rd` for SciDataReportR 23.0.0.
Run `Rscript tools/build_scidatareportr_skill_reference.R` after changing exports or Rd documentation.

This catalog has one entry per public export. Usage blocks omit arguments explicitly marked `lifecycle::deprecated()`; consult the compatibility guide for migration help.

## `%notin%`

**Purpose:** Check which values are absent from a vector

**Canonical usage**
```r
x \%notin\% y
```

**Description:** Return `TRUE` for each value in the first vector that is absent from the second. Use this to identify variables missing from a codebook.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: Values to check.
- `y`: Reference values.

**Returns:** A logical vector with one entry per value in `x`.

**See also:** `VariableSelection()`, `Codebook_Update()`

## `add_biomarker_values`

**Purpose:** Annotate correlation and biomarker heatmaps

**Canonical usage**
```r
add_r_and_stars(
  res,
  star_from = c("existing", "raw", "fdr", "P", "P_adj", "column"),
  star_col = NULL,
  r_var = "R",
  r_digits = 2,
  r_size = 3,
  r_color = "black",
  r_nudge_y = -0.28,
  star_size = 6,
  star_color = "black",
  star_nudge_y = 0.15,
  remove_existing_stars = TRUE,
  IncludeTrendSymbol = FALSE,
  p_breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  p_labels = c("***", "**", "*", "")
)

add_delta_r_and_stars(
  res,
  star_from = c("fdr", "raw"),
  delta_digits = 2,
  delta_size = 3,
  star_size = 5,
  delta_color = "black",
  star_color = "black",
  delta_nudge_y = -0.18,
  star_nudge_y = 0.2,
  remove_existing_stars = TRUE,
  IncludeTrendSymbol = FALSE
)

add_biomarker_values(
  plot,
  value_var = "HeatmapValue",
  digits = 2,
  size = 3,
  color = "black"
)
```

**Description:** Add correlation coefficients, differences between correlations or biomarker performance measures to a heatmap.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `add_r_and_stars`, `add_delta_r_and_stars`

**Arguments**
- `res`: For `add_r_and_stars()`, the result of `PlotCorrelationsHeatmap()`. For `add_delta_r_and_stars()`, the result of `PlotCorrelationComparisons()`.
- `star_from`: Use `"raw"` or `"fdr"` to select the source of the stars. `add_delta_r_and_stars()` defaults to `"fdr"`. See Details for the additional options in `add_r_and_stars()`.
- `star_col`: Column containing the symbols for `star_from = "column"`.
- `r_var`: Column containing correlation coefficients.
- `r_digits, delta_digits`: Decimal places for correlations or differences.
- `r_size, delta_size, star_size`: Text sizes for correlations, differences and stars.
- `r_color, delta_color, star_color`: Text colors for correlations, differences and stars.
- `r_nudge_y, delta_nudge_y, star_nudge_y`: Vertical offsets for the labels.
- `remove_existing_stars`: Remove the previous star layer before adding labels.
- `IncludeTrendSymbol`: Add a plus sign for verb0.05 < p <= 0.10 when computing symbols with the default cutoffs.
- `p_breaks, p_labels`: Cutoffs and symbols for computing stars from p-values.
- `plot`: The heatmap in `screen$Plots$Heatmap` from `Biomarker_ScreenPerformance()`.
- `value_var`: Column in `plot$data` containing the biomarker measure to display.
- `digits, size, color`: Decimal places, text size and color for biomarker labels.

**Returns:** A ggplot with the selected labels.

**See also:** `PlotCorrelationsHeatmap()`, `PlotCorrelationComparisons()`

## `add_delta_r_and_stars`

**Purpose:** Annotate correlation and biomarker heatmaps

**Canonical usage**
```r
add_r_and_stars(
  res,
  star_from = c("existing", "raw", "fdr", "P", "P_adj", "column"),
  star_col = NULL,
  r_var = "R",
  r_digits = 2,
  r_size = 3,
  r_color = "black",
  r_nudge_y = -0.28,
  star_size = 6,
  star_color = "black",
  star_nudge_y = 0.15,
  remove_existing_stars = TRUE,
  IncludeTrendSymbol = FALSE,
  p_breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  p_labels = c("***", "**", "*", "")
)

add_delta_r_and_stars(
  res,
  star_from = c("fdr", "raw"),
  delta_digits = 2,
  delta_size = 3,
  star_size = 5,
  delta_color = "black",
  star_color = "black",
  delta_nudge_y = -0.18,
  star_nudge_y = 0.2,
  remove_existing_stars = TRUE,
  IncludeTrendSymbol = FALSE
)

add_biomarker_values(
  plot,
  value_var = "HeatmapValue",
  digits = 2,
  size = 3,
  color = "black"
)
```

**Description:** Add correlation coefficients, differences between correlations or biomarker performance measures to a heatmap.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `add_r_and_stars`, `add_biomarker_values`

**Arguments**
- `res`: For `add_r_and_stars()`, the result of `PlotCorrelationsHeatmap()`. For `add_delta_r_and_stars()`, the result of `PlotCorrelationComparisons()`.
- `star_from`: Use `"raw"` or `"fdr"` to select the source of the stars. `add_delta_r_and_stars()` defaults to `"fdr"`. See Details for the additional options in `add_r_and_stars()`.
- `star_col`: Column containing the symbols for `star_from = "column"`.
- `r_var`: Column containing correlation coefficients.
- `r_digits, delta_digits`: Decimal places for correlations or differences.
- `r_size, delta_size, star_size`: Text sizes for correlations, differences and stars.
- `r_color, delta_color, star_color`: Text colors for correlations, differences and stars.
- `r_nudge_y, delta_nudge_y, star_nudge_y`: Vertical offsets for the labels.
- `remove_existing_stars`: Remove the previous star layer before adding labels.
- `IncludeTrendSymbol`: Add a plus sign for verb0.05 < p <= 0.10 when computing symbols with the default cutoffs.
- `p_breaks, p_labels`: Cutoffs and symbols for computing stars from p-values.
- `plot`: The heatmap in `screen$Plots$Heatmap` from `Biomarker_ScreenPerformance()`.
- `value_var`: Column in `plot$data` containing the biomarker measure to display.
- `digits, size, color`: Decimal places, text size and color for biomarker labels.

**Returns:** A ggplot with the selected labels.

**See also:** `PlotCorrelationsHeatmap()`, `PlotCorrelationComparisons()`

## `add_r_and_stars`

**Purpose:** Annotate correlation and biomarker heatmaps

**Canonical usage**
```r
add_r_and_stars(
  res,
  star_from = c("existing", "raw", "fdr", "P", "P_adj", "column"),
  star_col = NULL,
  r_var = "R",
  r_digits = 2,
  r_size = 3,
  r_color = "black",
  r_nudge_y = -0.28,
  star_size = 6,
  star_color = "black",
  star_nudge_y = 0.15,
  remove_existing_stars = TRUE,
  IncludeTrendSymbol = FALSE,
  p_breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  p_labels = c("***", "**", "*", "")
)

add_delta_r_and_stars(
  res,
  star_from = c("fdr", "raw"),
  delta_digits = 2,
  delta_size = 3,
  star_size = 5,
  delta_color = "black",
  star_color = "black",
  delta_nudge_y = -0.18,
  star_nudge_y = 0.2,
  remove_existing_stars = TRUE,
  IncludeTrendSymbol = FALSE
)

add_biomarker_values(
  plot,
  value_var = "HeatmapValue",
  digits = 2,
  size = 3,
  color = "black"
)
```

**Description:** Add correlation coefficients, differences between correlations or biomarker performance measures to a heatmap.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `add_delta_r_and_stars`, `add_biomarker_values`

**Arguments**
- `res`: For `add_r_and_stars()`, the result of `PlotCorrelationsHeatmap()`. For `add_delta_r_and_stars()`, the result of `PlotCorrelationComparisons()`.
- `star_from`: Use `"raw"` or `"fdr"` to select the source of the stars. `add_delta_r_and_stars()` defaults to `"fdr"`. See Details for the additional options in `add_r_and_stars()`.
- `star_col`: Column containing the symbols for `star_from = "column"`.
- `r_var`: Column containing correlation coefficients.
- `r_digits, delta_digits`: Decimal places for correlations or differences.
- `r_size, delta_size, star_size`: Text sizes for correlations, differences and stars.
- `r_color, delta_color, star_color`: Text colors for correlations, differences and stars.
- `r_nudge_y, delta_nudge_y, star_nudge_y`: Vertical offsets for the labels.
- `remove_existing_stars`: Remove the previous star layer before adding labels.
- `IncludeTrendSymbol`: Add a plus sign for verb0.05 < p <= 0.10 when computing symbols with the default cutoffs.
- `p_breaks, p_labels`: Cutoffs and symbols for computing stars from p-values.
- `plot`: The heatmap in `screen$Plots$Heatmap` from `Biomarker_ScreenPerformance()`.
- `value_var`: Column in `plot$data` containing the biomarker measure to display.
- `digits, size, color`: Decimal places, text size and color for biomarker labels.

**Returns:** A ggplot with the selected labels.

**See also:** `PlotCorrelationsHeatmap()`, `PlotCorrelationComparisons()`

## `Anomaly_CreateReport`

**Purpose:** Create a report of potential data errors

**Canonical usage**
```r
Anomaly_CreateReport(
  data,
  variables = NULL,
  id_var = NULL,
  stratify_by = NULL,
  file = NULL,
  output_dir = ".",
  longitudinal = NULL,
  title = "Data anomaly review",
  workbook = TRUE,
  explorer = TRUE,
  codebook = NULL,
  top_n = 10,
  overwrite = FALSE,
  review_variables = NULL,
  layout = c("compact", "full"),
  ...
)
```

**Description:** Identify unusual observations and potential data errors. Generate an interactive HTML report and an Excel workbook for review. The original dataset is unchanged.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with uniquely named columns.
- `variables`: Model input columns, as in `Anomaly_Detect()`. NULL (default) selects all supported columns except ID and strata.
- `id_var`: Optional participant ID column name, retained for review.
- `stratify_by`: Optional character vector defining independent fits.
- `file`: Destination `.html` path for the explorer, in an existing directory. NULL (default) writes verbDataAnomalyReview_<date>.html into `output_dir`. The workbook replaces the extension with `.xlsx`.
- `output_dir`: Directory used when `file` is NULL. Default the working directory.
- `longitudinal`: NULL (default) for cross-sectional screening only, or a named list of `Anomaly_DetectLongitudinal()` arguments, at least `time_var` and `variables`, run on the same `data` and added to the same queue as a second analysis.
- `title`: Dashboard title, also the report heading.
- `workbook`: Write the Excel review workbook? Default TRUE. Requires optional openxlsx and jsonlite.
- `explorer`: Write the standalone HTML explorer? Default TRUE. Requires optional DT and htmltools.
- `codebook`: Optional presentation codebook as in `Anomaly_Detect()`.
- `top_n`: Positive integer limit per method and stratum for unclassified score-only candidates added to the queue. Default 10.
- `overwrite`: Allow replacement of existing files? Default FALSE.
- `review_variables`: Optional character vector of screened column names limiting which findings the HTML explorer lists; whole-record findings are always listed. Detection and the Excel workbook are unaffected, so the workbook remains the complete record of findings.
- `layout`: Workbook layout. `"compact"` (the default) writes one visible sheet of one-line rows carrying the columns a reviewer scans and the editable decision fields; the supporting sheets and the remaining columns are hidden rather than dropped, so decisions still import. `"full"` shows every sheet and column with wrapped multi-line cells.
- `...`: Passed to `Anomaly_Detect()`, for example `methods`, `thresholds`, `flag_percentile`, `method_args`, or the temporal arguments. The same `...` is not forwarded to the longitudinal detector; supply those settings inside `longitudinal`.
- `Title`: Deprecated. Use `title`.

**Returns:** Invisibly, a list with `Queue` (the `AnomalyReviewQueue`), `Results` (named list of detection results) and `Files` (named character vector of the paths written). Each written file is also reported with a message.

**See also:** `Anomaly_Detect()`, `Anomaly_Explore()`, `Anomaly_SummarizeDecisions()` Other data anomalies: `Anomaly_CreateReviewQueue()`, `Anomaly_Detect()`, `Anomaly_DetectLongitudinal()`, `Anomaly_Explore()`, `Anomaly_PlotTrajectories()`, `Anomaly_SaveExplorer()`, `Anomaly_SummarizeDecisions()`

## `Anomaly_CreateReviewQueue`

**Purpose:** Build a collaborator review queue from anomaly evidence

**Canonical usage**
```r
Anomaly_CreateReviewQueue(
  AnomalyObj,
  id_var = NULL,
  context_vars = NULL,
  include_ranked = TRUE,
  top_n = 10,
  codebook = NULL,
  variables = NULL
)
```

**Description:** Convert flagged findings into specific, traceable issues without changing source data. Study IDs are optional; source rows identify records within a detection snapshot. Statistical rarity is kept separate from reviewer-assigned priority.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `AnomalyObj`: A DataAnomalyResult or a uniquely named list of such results. Different analyses retain independent row namespaces.
- `id_var`: Optional retained ID column name. NULL uses each detector's ID metadata when available. An override can add retained IDs without refitting.
- `context_vars`: Optional character vector of additional retained columns to display. Recorded time and stratification columns are included automatically.
- `include_ranked`: Include high-scoring unflagged records in addition to native and cutoff-based flags? Default TRUE.
- `top_n`: Positive integer limit per method and stratum for unclassified ranked candidates, only when include_ranked is TRUE.
- `codebook`: Optional presentation codebook as in `Anomaly_Detect()`. Overrides matching saved labels/categories across analyses. Source detection objects, issue identities and evidence remain unchanged. The resolved catalog is retained in queue metadata for exploration and Excel.
- `variables`: Optional character vector of screened column names. NULL keeps every finding. Otherwise only findings attributed to a listed column are kept, together with whole-record findings, which are raised about no one field. Detection is unchanged: the models were fitted on the full selection, so a kept finding is still conditioned on every screened column, and coverage in Summary still describes the whole screen.

**Returns:** An AnomalyReviewQueue list with Issues, Evidence, Summary, Diagnostics, Metadata, and Sources (unaltered original detection objects). Issues contain editable ReviewStatus, Priority, ProposedCorrection, SourceChecked, Reviewer, ReviewedOn and Notes. No corrections are applied automatically.

**See also:** `Anomaly_ExportReviewQueue()`, `Anomaly_SummarizeDecisions()` Other data anomalies: `Anomaly_CreateReport()`, `Anomaly_Detect()`, `Anomaly_DetectLongitudinal()`, `Anomaly_Explore()`, `Anomaly_PlotTrajectories()`, `Anomaly_SaveExplorer()`, `Anomaly_SummarizeDecisions()`

## `Anomaly_Detect`

**Purpose:** Detect unusual combinations of recorded values

**Canonical usage**
```r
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

**Description:** Screen explicitly selected variables without changing the input data. Flags are review candidates, not proof of entry errors. Attached variable labels (for example from `RevalueData()`) are used for display.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with uniquely named columns.
- `variables`: Unique character vector of model input columns. NULL (default) selects all supported columns except supplied ID and strata columns, reporting unsupported columns in Diagnostics. Names that `data` does not carry are skipped with a warning and recorded in an `absent_columns` diagnostic, so a stale entry in a long selection does not cost the run; `id_var`, `time_var` and `stratify_by` must exist, since a missing one would change what every finding means. RevalueData() is not required; absent codebook labels fall back to column names. Numeric codes remain numeric; explicitly recode categorical variables before detection.
- `id_var`: Optional participant ID column name; retained for review and automatically excluded from model variables even if selected.
- `stratify_by`: Optional character vector defining independent fits and ranks.
- `methods`: Subset of `conditional`, `isolation`, `local`, `distance`, `cellwise`, `dates`. Dates screening needs no optional backend package.
- `thresholds`: Named numeric cutoffs on native scores. Scores at least the cutoff are flagged. Without cutoffs score-only flags are `NA`. Conditional and date flags are native and cannot be overridden. Cellwise cutoffs use absolute residuals.
- `method_args`: Named lists of backend settings keyed by method. Only explicit backend formals are accepted, excluding wrapper-controlled data, seeds, output formats, weights, and input transformations. For cellwise supply DDC settings directly (not nested inside `DDCpars`). Dates accepts `min_observations = 20`, `iqr_multiplier = 3`, `majority_fraction = 0.95`.
- `Relabel`: Use attached labels; record missing labels and fall back to names.
- `seed`: Non-negative integer seed; the caller's RNG state is restored.
- `date_pairs`: NULL examines all unique pairs of selected date columns. Alternatively supply a two-column character matrix. Pair direction is always second minus first in selected-variable order, even if a supplied pair is reversed. Self-pairs and duplicate unordered pairs error. A zero-row, two-column matrix disables pair checks. More than 100 automatic pairs warns.
- `explain_isolation`: Automatically screen columns for selected isolation records? Default TRUE; FALSE skips this cost. Requires optional digest.
- `explanation_args`: Named list. Shared settings: method = "sensitivity" (or "shap"), top_n = 10 per stratum, rows = NULL (unique original row references override top_n), background_n = 50. Fast sensitivity settings: replacements = 3 reference rows, batch_size = 64 features (automatically reduced to bound wide input batches). SHAP-only settings: nsim = 64, repeats = 3; requires optional fastshap >= 0.1.1. All counts are positive integers; nsim and background_n must be >= 2. Every actual model input is screened. No model is refit or saved; computation is serial and reproducible.
- `codebook`: Optional data frame with exact raw names in Variable and optional Label and Category columns. Nonblank explicit labels override attached labels; categories default to Uncategorized. Explicit Type = clock/duration plus TimeUnit/TimeFormat control temporal modeling copies; other Type values do not trigger recoding or conversion. Original inputs remain unchanged. Identical duplicate entries collapse; conflicting duplicates error. Missing/unmatched metadata and unused entries are diagnosed. Resolved metadata is retained in Metadata$VariableMetadata, outside detection and explanation fingerprints.
- `time_types`: Optional named clock/duration overrides, resolved before codebook declarations then attached scidr_type attributes. Plain difftime defaults to duration; unclassified hms requires a declaration. Names must identify selected model columns. No temporal meaning is inferred from names.
- `time_units`: Named input units for untyped numeric temporal columns: secs, mins, hours, days or weeks (usual aliases accepted). Typed difftime/hms objects use their own physical unit attributes.
- `time_formats`: Named HMS, HM or MS parsing formats for text. Clock values support HMS/HM; durations support all three. See `RevalueData()`.
- `flag_percentile`: Default cutoff for score-only methods, as a fraction strictly between 0 and 1; default 0.99 flags the top 1 percent of scores within each method and stratum. Applied only where a method produced scores but no flags at all, so native conditional, date and cellwise flags and any explicit `thresholds` entry always take precedence. Small strata can legitimately yield no flags. NULL leaves score-only methods unflagged, in which case ranks are the only ordering. A percentile cutoff is a review budget chosen for convenience, not an estimated error rate.
- `TreatOrdinalAs`: Keep ordered factors as categories or use `"Continuous"` to model their level ranks. ReviewData retains the original values.

**Returns:** A `DataAnomalyResult` list with `Results` (one record per method), `CellResults`, `IntervalResults`, `ParticipantSummary`, `Summary`, `Diagnostics`, `ReviewData`, `DateResults`, `Metadata`, `FeatureSensitivity`, `FeatureContributions`, `ExplanationSummary`, and `ExplanationMetadata`. Larger scores are more unusual; ranks are within method and stratum. Unscored rows are not treated as normal.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/data-anomalies.htmlSee full example `Anomaly_CreateReport()`, `Anomaly_Explore()`, `Anomaly_CreateReviewQueue()`, `Anomaly_DetectLongitudinal()`; `vignette("data-anomalies")` for the workflow. Other data anomalies: `Anomaly_CreateReport()`, `Anomaly_CreateReviewQueue()`, `Anomaly_DetectLongitudinal()`, `Anomaly_Explore()`, `Anomaly_PlotTrajectories()`, `Anomaly_SaveExplorer()`, `Anomaly_SummarizeDecisions()`

## `Anomaly_DetectLongitudinal`

**Purpose:** Detect unusual longitudinal changes and trajectories

**Canonical usage**
```r
Anomaly_DetectLongitudinal(
  data,
  variables,
  id_var,
  time_var,
  stratify_by = NULL,
  methods = c("change", "transition"),
  covariates = NULL,
  thresholds = NULL,
  method_args = list(),
  Relabel = TRUE,
  seed = 23492L,
  codebook = NULL,
  flag_percentile = 0.99,
  TreatOrdinalAs = "Categorical"
)
```

**Description:** Screen long-format repeated observations using empirical change rates, leave-one-participant-out categorical transitions, or in-sample mixed-model residuals. These diagnostics do not establish that either endpoint is wrong.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with uniquely named columns.
- `variables`: Unique character vector of model input columns. NULL (default) selects all supported columns except supplied ID and strata columns, reporting unsupported columns in Diagnostics. Names that `data` does not carry are skipped with a warning and recorded in an `absent_columns` diagnostic, so a stale entry in a long selection does not cost the run; `id_var`, `time_var` and `stratify_by` must exist, since a missing one would change what every finding means. RevalueData() is not required; absent codebook labels fall back to column names. Numeric codes remain numeric; explicitly recode categorical variables before detection.
- `id_var`: Required participant identifier column name.
- `time_var`: Required numeric, Date, or POSIXct time column. Dates and timestamps are converted to elapsed days; numeric times keep their units.
- `stratify_by`: Optional character vector defining independent fits and ranks.
- `methods`: Subset of `change`, `transition`, and `trajectory`.
- `covariates`: Optional character vector of fixed-effect covariates for trajectory models. Time is included automatically.
- `thresholds`: Optional named cutoffs for change, trajectory, or transition scores. Values at least the cutoff are flagged; otherwise flags are `NA`.
- `method_args`: Named lists keyed by method. Change and transition have no tunable settings. Trajectory accepts `control` for `nlme::lmeControl()`.
- `Relabel`: Use attached labels; record missing labels and fall back to names.
- `seed`: Non-negative integer seed; the caller's RNG state is restored.
- `codebook`: Optional labels/categories for presentation. Temporal modeling declarations apply to Anomaly_Detect(), not this longitudinal detector. Circular longitudinal outcomes and clock-only ordering are not supported.
- `flag_percentile`: Default cutoff for score-only methods, as in `Anomaly_Detect()`; default 0.99. NULL leaves change, trajectory and transition scores unflagged.
- `TreatOrdinalAs`: Keep ordered factors as categories or use `"Continuous"` to model their level ranks. ReviewData retains the original values.

**Returns:** A `DataAnomalyResult` with the same components as `Anomaly_Detect()`. `IntervalResults` links both original endpoint rows. `CellResults` contains trajectory fitted values and residuals.

**See also:** `Anomaly_Detect()`, `Anomaly_CreateReport()`, `Anomaly_PlotTrajectories()` Other data anomalies: `Anomaly_CreateReport()`, `Anomaly_CreateReviewQueue()`, `Anomaly_Detect()`, `Anomaly_Explore()`, `Anomaly_PlotTrajectories()`, `Anomaly_SaveExplorer()`, `Anomaly_SummarizeDecisions()`

## `Anomaly_Explore`

**Purpose:** Explore data anomaly results interactively

**Canonical usage**
```r
Anomaly_Explore(
  AnomalyObj,
  title = "Data anomaly explorer",
  top_n = 10,
  TableHeight = 500,
  Detail = c("Compact", "Full"),
  IncludePlots = TRUE,
  codebook = NULL,
  variables = NULL
)
```

**Description:** Display coverage, scores, flags, explanations, and longitudinal histories.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `AnomalyObj`: A result from `Anomaly_Detect()` or `Anomaly_DetectLongitudinal()`, or an AnomalyReviewQueue from `Anomaly_CreateReviewQueue()`. Detection results are converted automatically; the issue worklist appears before the original technical views.
- `title`: Dashboard title.
- `top_n`: Positive integer retained for compatibility with earlier history previews. Interactive plots are selected individually; all rows are accessible.
- `TableHeight`: Positive scrolling table height in pixels, default 500. NULL also uses 500 pixels for compatibility.
- `Detail`: `Compact` for collapsed detail sections, or `Full` to open them.
- `IncludePlots`: Logical; enable interactive distributions, date intervals and histories, drawn only when an issue is selected. Requires optional plotly; default TRUE selects and plots the first issue automatically when plotly is installed. Set FALSE for smaller HTML. Use `Anomaly_PlotTrajectories()` separately for selected histories.
- `codebook`: Optional presentation codebook as in `Anomaly_Detect()`. Overrides matching saved labels/categories for this view only, including older results. Does not refit models or change decisions and fingerprints.
- `variables`: Optional character vector of screened column names. NULL shows every finding. Otherwise the page lists only findings attributed to a listed column, together with whole-record findings, which are raised about no one field. This narrows the display only: detection is unchanged, the models were fitted on the full selection, so a shown finding is still conditioned on every screened column, and the coverage summary still describes the whole screen.
- `TopN`: Deprecated. Use `top_n`.
- `Title`: Deprecated. Use `title`.

**Returns:** An `htmltools::tagList()` for Quarto, RStudio Viewer, or standalone HTML. No files are saved. Requires DT and htmltools; interactive plots use the locally bundled Plotly JavaScript, with no external services. Requires digest for queue identity. Scores retain their native scales and are not error probabilities.

**See also:** `Anomaly_SaveExplorer()`, `Anomaly_CreateReport()` Other data anomalies: `Anomaly_CreateReport()`, `Anomaly_CreateReviewQueue()`, `Anomaly_Detect()`, `Anomaly_DetectLongitudinal()`, `Anomaly_PlotTrajectories()`, `Anomaly_SaveExplorer()`, `Anomaly_SummarizeDecisions()`

## `Anomaly_ExportReviewQueue`

**Purpose:** Export an anomaly review queue for collaborator decisions

**Canonical usage**
```r
Anomaly_ExportReviewQueue(
  ReviewObj,
  file,
  overwrite = FALSE,
  layout = c("compact", "full")
)
```

**Description:** Write Review, Evidence, Read me, Contributions and a hidden manifest. The optional Contributions sheet has a separately validated explanation fingerprint. Original values and evidence are read-only by convention and verified on import; yellow review columns are editable. No source data are changed.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `ReviewObj`: An AnomalyReviewQueue from `Anomaly_CreateReviewQueue()`.
- `file`: Destination .xlsx path in an existing directory.
- `overwrite`: Allow replacement of an existing workbook? Default FALSE.
- `layout`: `"compact"` (the default) or `"full"`. Compact is built for scanning a queue: one sheet and nothing else, one line per finding, and only the columns a reviewer reads (order, record, measure, value, anomaly type, tier, codebook category, extreme value, why flagged) followed by the editable decision fields. A column empty for every finding is dropped, and the codebook category is dropped unless a codebook assigned a category to at least one screened column -- supply `codebook` to `Anomaly_Detect()` or `Anomaly_CreateReviewQueue()` to sort and filter the sheet by category. The long explanations, the Evidence sheet and the snapshot manifest are not written, so a compact workbook cannot be read back by `Anomaly_ImportReviewDecisions()` -- it is a deliverable, not a round trip. Use `"full"` when decisions must be imported: every sheet, every column, cells wrapped over as many lines as their text needs.

**Returns:** The destination path, invisibly. Requires optional openxlsx and jsonlite.

**See also:** `Anomaly_CreateReviewQueue()`, `Anomaly_ImportReviewDecisions()`

## `Anomaly_ImportReviewDecisions`

**Purpose:** Import collaborator decisions into an existing anomaly review snapshot

**Canonical usage**
```r
Anomaly_ImportReviewDecisions(ReviewObj, file)
```

**Description:** Validate a review workbook and copy only editable review fields into a queue. Original source data and detection evidence are never changed.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `ReviewObj`: An AnomalyReviewQueue from `Anomaly_CreateReviewQueue()`.
- `file`: Path to the review workbook exported with `layout = "full"`.

**Returns:** An updated AnomalyReviewQueue. The input object is unchanged. Omitted issues and blank reviewer cells preserve existing decisions; an explicit Unreviewed resets status. ReviewedOn must be a valid YYYY-MM-DD string.

**See also:** `Anomaly_ExportReviewQueue()`, `Anomaly_CreateReviewQueue()`

## `Anomaly_PlotTrajectories`

**Purpose:** Plot retained histories for longitudinal anomaly review

**Canonical usage**
```r
Anomaly_PlotTrajectories(
  AnomalyObj,
  participants = NULL,
  variables = NULL,
  top_n = 10
)
```

**Description:** Create ordinary ggplot objects without Plotly or a browser runtime. Highlighted records are review candidates, not confirmed incorrect values. Full retained histories are shown, with separate lines for strata.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `AnomalyObj`: A result from `Anomaly_DetectLongitudinal()`.
- `participants`: Optional vector of participant IDs. NULL selects participants represented by the top-ranked evaluated records (native flags first).
- `variables`: Optional character vector of retained model variable names. NULL uses all model variables.
- `top_n`: Positive integer limiting automatic selection to the first top_n unique candidate records, not the number of visits in each plotted history.
- `TopN`: Deprecated. Use `top_n`.

**Returns:** A named list of ggplot objects, one per participant and variable. No plots are saved. Names use participant IDs and codebook-derived labels.

**See also:** `Anomaly_DetectLongitudinal()` Other data anomalies: `Anomaly_CreateReport()`, `Anomaly_CreateReviewQueue()`, `Anomaly_Detect()`, `Anomaly_DetectLongitudinal()`, `Anomaly_Explore()`, `Anomaly_SaveExplorer()`, `Anomaly_SummarizeDecisions()`

## `Anomaly_SaveExplorer`

**Purpose:** Save an anomaly explorer as a standalone HTML file

**Canonical usage**
```r
Anomaly_SaveExplorer(
  AnomalyObj,
  file,
  overwrite = FALSE,
  self_contained = TRUE,
  ...
)
```

**Description:** Write the `Anomaly_Explore()` dashboard to a single HTML file that a collaborator can open in any browser without R, Quarto, or a network connection. Interactive dependencies are inlined when pandoc is available.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `AnomalyObj`: A detection result or an `AnomalyReviewQueue`, as in `Anomaly_Explore()`.
- `file`: Destination `.html` path in an existing directory.
- `overwrite`: Allow replacement of an existing file? Default FALSE.
- `self_contained`: Inline scripts, styles and data into one file using pandoc? Default TRUE. Without pandoc, a sidecar verb_files directory of dependencies is kept beside the HTML and a message says so; both must then be sent together.
- `...`: Passed to `Anomaly_Explore()`, for example `title`, `IncludePlots`, `Detail` or `codebook`.

**Returns:** The destination path, invisibly. No input data is modified.

**See also:** `Anomaly_Explore()`, `Anomaly_CreateReport()`, `Anomaly_ExportReviewQueue()` Other data anomalies: `Anomaly_CreateReport()`, `Anomaly_CreateReviewQueue()`, `Anomaly_Detect()`, `Anomaly_DetectLongitudinal()`, `Anomaly_Explore()`, `Anomaly_PlotTrajectories()`, `Anomaly_SummarizeDecisions()`

## `Anomaly_SummarizeDecisions`

**Purpose:** Summarize collaborator review decisions

**Canonical usage**
```r
Anomaly_SummarizeDecisions(
  ReviewObj,
  by = c("status", "variable", "analysis", "priority", "reviewer")
)
```

**Description:** Report what reviewers decided, after `Anomaly_ImportReviewDecisions()` has copied a returned workbook into a queue. Read-only: source data is never modified and no corrections are applied, so acting on the decisions remains the analyst's judgement.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `ReviewObj`: An `AnomalyReviewQueue`, normally one returned by `Anomaly_ImportReviewDecisions()`.
- `by`: Grouping for the counts: `status` (default), `variable`, `analysis`, `priority`, or `reviewer`.

**Returns:** A list with `Counts` (a tibble of issue counts by the requested grouping and review status), `Corrections` (one row per issue with a proposed correction, with its record, field, recorded value, proposed value, reviewer and notes), and `Progress` (issues reviewed, outstanding and the reviewed fraction). Unreviewed issues are counted, never dropped.

**See also:** `Anomaly_ImportReviewDecisions()`, `Anomaly_CreateReviewQueue()` Other data anomalies: `Anomaly_CreateReport()`, `Anomaly_CreateReviewQueue()`, `Anomaly_Detect()`, `Anomaly_DetectLongitudinal()`, `Anomaly_Explore()`, `Anomaly_PlotTrajectories()`, `Anomaly_SaveExplorer()`

## `ApplyFDRCorrection`

**Purpose:** Apply multiple-comparison correction across a p-value matrix

**Canonical usage**
```r
ApplyFDRCorrection(
  pmat,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  outcome_margin = 2,
  method = "fdr",
  outcome_ids = NULL,
  predictor_ids = NULL,
  symmetric = "auto",
  include_diagonal = FALSE
)
```

**Description:** Adjust p-values across the entire matrix or separately for each outcome or predictor. Missing p-values are excluded from the adjustment.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `pmat`: A numeric matrix or data frame of p-values, or a plain numeric vector. Matrices and data frames keep their dimensions and dimnames.
- `fdr_scope`: Either `"matrix"` (default), `"per_outcome"`, or `"per_predictor"`. `"matrix"` corrects across all p-values at once (one family). `"per_outcome"` corrects separately within each outcome's p-values: for matrix input, groups run along `outcome_margin`; for vector input, groups are defined by `outcome_ids`.
- `outcome_margin`: For matrix/data-frame input with `fdr_scope = "per_outcome"`: `2` (default) if outcomes are columns, `1` if outcomes are rows. Ignored for `"matrix"` scope and for vector input.
- `method`: Correction method passed to `stats::p.adjust()`. Default `"fdr"` (Benjamini-Hochberg).
- `outcome_ids`: Optional vector (same length as `pmat`) identifying the outcome each p-value belongs to. Only used - and then required - when `pmat` is a vector and `fdr_scope = "per_outcome"`. This is how the long-format table functions (for example `PlotPhiHeatmap()` or `PlotChiSqCovar()`) group their p-values by outcome.
- `predictor_ids`: Optional vector (same length as `pmat`) identifying the predictor each p-value belongs to. Only used - and then required - when `pmat` is a vector and `fdr_scope = "per_predictor"`.
- `symmetric`: How to treat a square matrix whose two triangles hold the same p-values. `"auto"` (default) detects symmetry and corrects each pair once; `TRUE` requires it (and errors if `pmat` is not symmetric); `FALSE` restores the whole-matrix behavior that counts each pair twice. Ignored for vector input. See the Symmetric matrices section.
- `include_diagonal`: Logical; for symmetric input, whether the diagonal (self-comparisons) joins the family being corrected. Default `FALSE`, which excludes it and returns `NA` on the diagonal.

**Returns:** An object of the same shape as `pmat` (matrix, data frame, or vector) containing adjusted p-values. Non-finite entries remain `NA`.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/fdr-correction.htmlSee full example `MakeComparisonTable()`, `MakePairwiseHeatmap()`, `MakeUnivariateRegressionTable()`

## `AssemblePlots`

**Purpose:** Assemble ggplot objects into a unified multi-panel figure

**Canonical usage**
```r
AssemblePlots(
  Plots,
  ncol = NULL,
  nrow = NULL,
  AutoLayout = TRUE,
  RemoveNULL = TRUE,
  CollectLegend = TRUE,
  LegendPosition = "bottom",
  LegendRelativeSize = 0.08,
  Theme = ggplot2::theme_minimal(),
  BaseFontSize = 12,
  GlobalTheme = NULL,
  GlobalLayers = NULL,
  RemoveTitles = FALSE,
  UseNamesAsTitles = FALSE,
  Align = "hv",
  Axis = "tblr",
  Labels = NULL,
  LabelSize = 14,
  SuggestedBaseWidth = 4,
  SuggestedBaseHeight = 4,
  ReturnMetadata = FALSE,
  CommonLimits = FALSE
)
```

**Description:** A SciDataReportR wrapper around `cowplot::plot_grid()` and `cowplot::get_legend()`. Cowplot supplies the underlying grid layout, alignment, panel-label, and shared-legend tools; `AssemblePlots()` packages them into one reporting-oriented workflow.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `Plots`: A ggplot object or list of ggplot objects.
- `ncol`: Optional number of columns.
- `nrow`: Optional number of rows.
- `AutoLayout`: Logical; automatically estimate layout when `ncol` and `nrow` are not supplied.
- `RemoveNULL`: Logical; remove NULL plots before assembly.
- `CollectLegend`: Use the first plot's legend for all panels. Set to FALSE if the panels use different variables, palettes or legend labels.
- `LegendPosition`: Position of shared legend. One of `"top"`, `"bottom"`, `"left"`, `"right"`, or `"none"`.
- `LegendRelativeSize`: Relative size allocated to legend area.
- `Theme`: Optional global ggplot theme.
- `BaseFontSize`: Base font size applied globally.
- `GlobalTheme`: Optional additional theme applied globally.
- `GlobalLayers`: Optional list of ggplot layers/scales applied to all plots.
- `RemoveTitles`: Logical; remove plot titles globally.
- `UseNamesAsTitles`: Logical; use plot list names as titles when plot titles are missing.
- `Align`: Plot alignment passed to cowplot.
- `Axis`: Axis alignment passed to cowplot.
- `Labels`: Optional panel labels.
- `LabelSize`: Panel label font size.
- `SuggestedBaseWidth`: Base width per column used for suggested figure dimensions.
- `SuggestedBaseHeight`: Base height per row used for suggested figure dimensions.
- `ReturnMetadata`: Logical; if `TRUE`, returns plot plus metadata.
- `CommonLimits`: Use `"x"`, `"y"` or `"both"` to share axis limits. TRUE shares continuous axes and leaves categorical axes alone. To match point sizes or continuous colors, specify the scales together, e.g., `c("x", "size", "color")` or `c("y", "fill")`. The default is FALSE. Use the same units and transformation in each panel. Axis limits use the plotted layers after applying `GlobalLayers`. Set manual limits consistently across panels or omit them. Only Cartesian axes are supported.

**Returns:** If `ReturnMetadata = FALSE`, returns a ggplot object. If `ReturnMetadata = TRUE`, returns a list containing: PlotCombined plot object nrowEstimated number of rows ncolEstimated number of columns SuggestedWidthSuggested figure width SuggestedHeightSuggested figure height NumPlotsNumber of plots CommonLimitsShared ranges in data units, when requested.

**See also:** `PlotGroupHeatmap()`, `PlotGroupBoxplot()`

## `AssessFeatureMissingness`

**Purpose:** Assess missingness in a wide feature matrix

**Canonical usage**
```r
AssessFeatureMissingness(
  data,
  variables = NULL,
  max_missing = 0.5,
  intensity_heuristic = TRUE,
  intensity_cutoff = 0.3
)
```

**Description:** Count missing values for each feature and flag features above the specified threshold. Use `PlotMissingData()` to see which participants have missing measurements.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with samples in rows.
- `variables`: Character vector of numeric feature columns. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `max_missing`: Numeric proportion above which a feature is flagged.
- `intensity_heuristic`: Logical. Whether to calculate the exploratory missingness-versus-sample-intensity correlation.
- `intensity_cutoff`: Minimum absolute correlation for an intensity-dependent flag.
- `missing_threshold`: Deprecated. Use `max_missing`.

**Returns:** A list with a feature-level `summary` tibble and `plot`.

**See also:** `PlotMissingData()`, `TransformFeatureMatrix()`

## `Biomarker_EvaluatePerformance`

**Purpose:** Evaluate biomarker performance

**Canonical usage**
```r
Biomarker_EvaluatePerformance(
  data,
  outcome_var,
  biomarker_var,
  covariates = NULL,
  positive_level = NULL,
  outcome_type = c("auto", "binary", "continuous"),
  ThresholdMethod = c("youden", "sensitivity", "specificity", "custom"),
  ThresholdValue = NULL,
  RawThresholdValue = NULL,
  ProbabilityThresholdValue = NULL,
  Validation = c("none", "bootstrap", "cross_validation"),
  BootstrapR = 500,
  CVFolds = 10,
  CIBootstrapR = 500,
  CILevel = 0.95,
  CalibrationGroups = 10,
  seed = 23492L,
  Relabel = TRUE,
  codebook = NULL,
  verbose = TRUE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  raw_direction = c("higher", "lower"),
  id_var = NULL
)
```

**Description:** Evaluate one biomarker against a binary or continuous outcome. For a binary outcome, specify which level is positive. Include covariates to compare the biomarker model with a covariate-only model and a combined model.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `outcome_var`: One outcome variable name.
- `biomarker_var`: One biomarker variable name.
- `covariates`: Optional covariate variable names.
- `positive_level`: Positive binary outcome level, or `NULL` to use the second observed level.
- `outcome_type`: One of `"auto"`, `"binary"`, or `"continuous"`.
- `ThresholdMethod`: One of `"youden"`, `"sensitivity"`, `"specificity"`, or `"custom"`.
- `ThresholdValue`: Minimum sensitivity or specificity. The cutoff maximizes the other measure among observed ROC points meeting the target. An infinite cutoff indicates that no sample tested positive.
- `RawThresholdValue`: Custom raw-biomarker threshold.
- `ProbabilityThresholdValue`: Custom predicted-probability threshold.
- `Validation`: Defaults to `"none"`. Use `"cross_validation"` for out-of-fold predictions or `"bootstrap"` for optimism estimates. Inspect verb$Validation separately from verb$PerformanceTable.
- `BootstrapR`: Number of bootstrap optimism-correction resamples.
- `CVFolds`: Number of cross-validation folds.
- `CIBootstrapR`: Number of bootstrap confidence-interval resamples.
- `CILevel`: Confidence level.
- `CalibrationGroups`: Maximum number of calibration groups. Participants with the same predicted probability stay together, so groups may differ in size.
- `seed`: Random seed.
- `Relabel`: Use codebook labels, then label attributes, for presentation.
- `codebook`: Optional data frame with `Variable` and `Label`.
- `verbose`: Print positive-level information.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `TreatOrdinalAs`: Compare ordered biomarkers as groups or use `"Continuous"` for their level ranks. Use `outcome_type = "continuous"` to analyze an ordered outcome by rank.
- `raw_direction`: For numeric biomarkers, classify values at or above the cutoff (`"higher"`) or at or below it (`"lower"`) as positive. Model probabilities always use the higher direction.
- `PositiveLevel`: Deprecated. Use `positive_level`.
- `OutcomeType`: Deprecated. Use `outcome_type`.
- `Verbose`: Deprecated. Use `verbose`.
- `id_var`: Optional participant ID column. All visits from a participant stay together in a fold or bootstrap sample. IDs cannot be missing. If omitted, rows are sampled independently.

**Returns:** Start with verb$Metadata$ModelStatus and verb$PerformanceTable. verb$Predictions contains predictions from models fitted to the analysis sample. Review verb$Validation and verb$ValidationPredictions for resampling output. For binary outcomes, distinguish verb$RawBiomarkerThreshold in assay units from probability cutoffs in verb$ThresholdTable. The object also includes verb$Models, verb$RegressionTable, verb$ROCData, verb$CalibrationData, verb$Plots and verb$Results.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.htmlSee full example `Biomarker_ScreenPerformance()`, `DiagnosticLR_CreateTable()`

## `Biomarker_ScreenPerformance`

**Purpose:** Screen biomarker performance across outcomes

**Canonical usage**
```r
Biomarker_ScreenPerformance(
  data,
  outcome_vars,
  biomarker_vars,
  covariates = NULL,
  positive_level = NULL,
  outcome_type = c("auto", "binary", "continuous"),
  Validation = c("none", "bootstrap", "cross_validation"),
  BootstrapR = 500,
  CVFolds = 10,
  CIBootstrapR = 200,
  CILevel = 0.95,
  HeatmapMetric = "AdjustedAUC",
  seed = 23492L,
  Relabel = TRUE,
  codebook = NULL,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  id_var = NULL,
  AnalysisSample = c("per_biomarker", "common")
)
```

**Description:** Applies `Biomarker_EvaluatePerformance()` across many candidate biomarkers and one or more binary or continuous outcomes. The function returns comparison tables and screening plots, including an interactive-ready heatmap whose cells contain hover text.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `outcome_vars`: Character vector of outcome variable names.
- `biomarker_vars`: Character vector of biomarker variable names.
- `covariates`: Optional character vector of covariate variable names.
- `positive_level`: Optional positive level. Supply one value for all binary outcomes or a named character vector with names matching `outcome_vars`.
- `outcome_type`: One of `"auto"`, `"binary"`, or `"continuous"`, applied to all outcomes unless auto-detection is used.
- `Validation`: One of `"none"`, `"bootstrap"`, or `"cross_validation"`.
- `BootstrapR`: Number of bootstrap resamples for internal validation.
- `CVFolds`: Number of cross-validation folds.
- `CIBootstrapR`: Number of bootstrap resamples for performance confidence intervals.
- `CILevel`: Confidence level. Default is `0.95`.
- `HeatmapMetric`: For binary outcomes, `"AdjustedAUC"` shows the AUC of the adjusted model from verb$PerformanceTable. “Adjusted” refers to covariates. For validation estimates, inspect the individual objects in verb$Evaluations.
- `seed`: Random seed used for resampling.
- `Relabel`: Logical indicating whether labels should be used when available.
- `codebook`: Optional data frame with columns `Variable` and `Label`.
- `cluster_rows, cluster_columns`: Logical; cluster heatmap rows and columns.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `TreatOrdinalAs`: Compare ordered biomarkers as groups or use `"Continuous"` for their level ranks. Use `outcome_type = "continuous"` to analyze an ordered outcome by rank.
- `PositiveLevel`: Deprecated. Use `positive_level`.
- `OutcomeType`: Deprecated. Use `outcome_type`.
- `id_var`: Optional participant ID column. Visits from a participant stay together during validation and bootstrap resampling. See `Biomarker_EvaluatePerformance()` for how intervals are calculated.
- `AnalysisSample`: By default, `"per_biomarker"` uses all complete observations for each biomarker, outcome and covariates. Use `"common"` to compare biomarkers in the same participants. For each outcome, include rows with observed values for that outcome, every requested biomarker and all covariates. Exclude nonfinite numeric values. Missing measurements for other outcomes do not affect this comparison. Check the original row numbers in each evaluation's `Predictions$Row` and `Metadata$ExcludedRows`.

**Returns:** `Validation` combines the validation metrics across pairs. For fold or bootstrap details, see `ValidationDetails` within each entry of `Evaluations`. Check verb$FailureTable and the sample size for each biomarker–outcome pair before comparing performance. Use verb$PerformanceTable for model metrics, verb$Plots$Heatmap for the overview and verb$Evaluations for individual fits. The result also includes verb$RegressionTable, verb$ThresholdTable, verb$AxisOrder, verb$Results and verb$Metadata.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/BiomarkerPerformance.htmlSee full example `Biomarker_EvaluatePerformance()`, `DiagnosticLR_CreateTable()`

## `Cluster_CompareMethodStability`

**Purpose:** Compare projectable clustering methods with common participant subsamples

**Canonical usage**
```r
Cluster_CompareMethodStability(
  data,
  variables,
  candidates = NULL,
  stability_resamples = 10L,
  seed = 23492L,
  seed_stability = seed,
  stability_cores = NULL,
  subsample_fraction = 0.9,
  keep_models = FALSE
)
```

**Description:** Fits each requested candidate on the same full reference cohort, then on identical 90% participant subsamples. Every refit is projected to the full complete reference cohort before participant-level agreement is calculated. This makes ARI comparable across clustering methods rather than comparing only participants retained by a particular refit.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the clustering variables.
- `variables`: Numeric clustering variables.
- `candidates`: A candidate specification data frame. `NULL` constructs the planned SOM/Mclust, Mclust, K-means, HDBSCAN, and Ward-plus-random-forest candidate set. See `Cluster_DefaultBenchmarkCandidates()`.
- `stability_resamples`: Number of common 90% subsample refits. Defaults to 10 for screening. `0` skips refits: each candidate is fitted once and its native metrics are reported, with stability columns and ranks `NA`.
- `seed`: Root random seed, default 23492L.
- `seed_stability`: Seed used to generate the shared participant draws.
- `stability_cores`: Optional number of parallel workers.
- `subsample_fraction`: Proportion of complete reference participants retained in each refit.
- `keep_models`: Logical; retain full-data reference models in the screen result. Defaults to `FALSE` to avoid holding one large model per candidate. Confirmation always retains its selected projectable models.
- `stability_seed`: Deprecated alias for `seed_stability`.

**Returns:** A `ClusterMethodStabilityBenchmark` object with `decision_table`, `replicates`, shared `subsamples`, `participant_inclusion`, and full-data `models`. With `keep_models = FALSE`, `models` is an empty list.

**See also:** `Cluster_ConfirmMethodStability()`, `Cluster_DefaultBenchmarkCandidates()`

## `Cluster_CompareModels`

**Purpose:** Compare fitted clustering models and projected cohorts in separate tables

**Canonical usage**
```r
Cluster_CompareModels(..., reference = NULL, match = c("auto", "row"))
```

**Description:** Compare cluster sizes and fit across training models. Review projected cohorts separately to see how well new participants match the training groups.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `...`: Uniquely named fitted CreateClusterModel_* models or Cluster_Project results. Rows retain the supplied order; no user-side list is required.
- `reference`: Optional fitted reference model for adjusted Rand index (ARI) comparisons. NULL leaves ARI unavailable; projections never get ARI.
- `match`: Alignment mode: auto (default) uses unique explicit IDs when both fits have them, otherwise equal-N row order. row forces equal-N row order even across different variable sets. Invalid/conflicting explicit IDs in auto mode make ARI unavailable, rather than falling back silently.

**Returns:** A ClusterModelComparison list with fitted and projected tibbles. fitted has Model, N, Clusters and ARI. projected has Model, N, Clusters, Typical, Unusual, Outlier, Clear, Uncertain, NotAssessed and TopDriftVariable. Counts are integer; Clusters lists sizes in numbered order, noise 0 first. All-NA columns are dropped. Empty tables retain Model/N/Clusters schema. attr(result, "notes") contains aggregated matching methods and exceptional noise/exclusion/unavailable-ARI notes; print() displays both tables; notes remain available via attr().

**See also:** `Cluster_CompareStructure()`, `Cluster_ModelSelectionTable()`, `Cluster_PlotFitReview()`

## `Cluster_CompareStructure`

**Purpose:** Compare marker structure between a cluster model's training data and new data

**Canonical usage**
```r
Cluster_CompareStructure(
  object,
  data,
  variables = NULL,
  by = c("overall", "cluster"),
  n_perm = 5000L,
  alpha = 0.05,
  n_splits = 200L,
  probs = 0.95,
  min_n = 30L,
  method = "spearman",
  seed = 23492L,
  labels = c("Reference", "Comparison"),
  variable_groups = NULL,
  edge_threshold = 0.1
)
```

**Description:** Asks whether markers relate to each other the same way in two groups, separately from whether their levels differ. Correlations do not change when a marker is shifted or rescaled, so the result is the same whether the data are on the training scale or their own; this is why the test can catch differences that the distance-based projection diagnostics miss once marker levels are aligned.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A finalized SOM + Mclust model from `CreateClusterModel_SOM_MClust()`, or a data frame (group A).
- `data`: New data (group B): raw data for a model (projected with `Cluster_Project()` when `by` includes `"cluster"`), or a data frame.
- `variables`: Variables to compare when `object` is a data frame; defaults to the model's variables.
- `by`: `"overall"`, `"cluster"`, or both. Cluster comparisons pair training people in cluster k with new people assigned to k (models only).
- `n_perm`: Number of permutations. The smallest possible Holm-adjusted edge P is (number of edges) / (`n_perm` + 1); a message is shown when this cannot fall below `alpha`.
- `alpha`: Significance level for Holm-adjusted edges.
- `n_splits, probs`: No-shift splits and the quantile used for `delta`.
- `min_n`: Smallest group size for a within-cluster comparison.
- `method`: Correlation method (default `"spearman"`).
- `seed`: Random seed.
- `labels`: Two group names for plot axes, legends, and facets.
- `variable_groups`: Optional named character vector mapping variables to groups.
- `edge_threshold`: Minimum absolute partial correlation shown in side-by-side networks.

**Returns:** Object of class `ClusterStructureComparison` with `global`, `edges`, `by_cluster` (list), `no_shift`, `verdict`, `policy`, and `plots`: `Heatmap`, `Agreement`, `DifferenceNetwork`, `SideBySideNetwork`, and `Volcano`. Each available cluster has the same plots.

**See also:** `Cluster_CompareModels()`, `Cluster_ModelSelectionTable()`

## `Cluster_ConfirmMethodStability`

**Purpose:** Confirm method-specific stability leaders

**Canonical usage**
```r
Cluster_ConfirmMethodStability(
  benchmark,
  candidates = NULL,
  confirm_resamples = 30L,
  seed = 23492L
)
```

**Description:** Repeat the stability analysis with more subsamples for the candidates selected from `Cluster_CompareMethodStability()`.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `benchmark`: A `ClusterMethodStabilityBenchmark` object.
- `candidates`: Optional candidate IDs or decision-table rows. If omitted, confirms the ARI-leading eligible candidate within each method variant.
- `confirm_resamples`: Number of common refits, default 30.
- `seed`: Root random seed for the refits, default 23492L.

**Returns:** A `ClusterMethodStabilityConfirmation` object.

**See also:** `Cluster_CompareMethodStability()`, `Cluster_DefaultBenchmarkCandidates()`

## `Cluster_CreateShareableModel`

**Purpose:** Export a parameter-based clustering model for sharing

**Canonical usage**
```r
Cluster_CreateShareableModel(
  model,
  prepare_masks = NULL,
  reference_quantiles = 1000L,
  min_cell = 10L,
  suppress_counts = FALSE,
  sparse_nodes = c("shrink", "warn"),
  sparse_min = 5L,
  medoids = c("pooled", "keep"),
  allow_individual_values = FALSE
)
```

**Description:** Create a copy of a finalized cluster model that another researcher can use to assign participants to the same clusters with `Cluster_Project()`. The original model is unchanged.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `model`: An original full finalized model with training rows. Existing shareable models cannot be re-exported: use the full model. Numeric models fitted to ordered factors retain level names and ranks for projection. Check the level names before sharing the model.
- `prepare_masks`: Optional list of character vectors naming variables to omit. Masks are prepared on the full model before training rows are removed.
- `reference_quantiles`: Number of empirical quantile knots per reference distribution (at least 2; default 1000). Novelty p-values interpolate ranks between knots; exact exported decision cutoffs are retained separately.
- `min_cell`: Warn for recovery confusion cells or cluster counts below this positive integer (default 10), including zero cells.
- `suppress_counts`: Suppress recovery counts and export within-cluster confusion percentages instead. This does not provide formal privacy.
- `sparse_nodes`: `"shrink"` replaces occupied nodes with fewer than `sparse_min` people, or codes coinciding with one person's profile, by averages of at least `sparse_min` nearest training profiles. This applies to every exported codebook. Labels stay fixed. `"warn"` retains codes with a disclosure warning, so exact projections can be compared explicitly.
- `sparse_min`: Minimum distinct-person support for exported SOM codes, native HDBSCAN exemplars, pooled medoids and synthetic summaries (default 5), independent of `min_cell`, which controls aggregate warnings.
- `medoids`: `"pooled"` (default) replaces native hierarchical and Gower medoids with nearest-member means/modes supported by `sparse_min` people. `"keep"` warns and exempts only exact medoid coordinates from the scan.
- `allow_individual_values`: Logical; default FALSE errors on privacy-scan findings. TRUE also skips collision-only pooling repairs and warns instead; minimum aggregate support is still required.

**Returns:** A model with class `c("ShareableClusterModel", class(model))`.

**See also:** `Cluster_Project()`, `Cluster_PrepareMask()`, `Cluster_PlotMaskRecovery()`

## `Cluster_DefaultBenchmarkCandidates`

**Purpose:** Construct default common-method benchmark candidates

**Canonical usage**
```r
Cluster_DefaultBenchmarkCandidates()
```

**Description:** List the clustering methods and settings used by `Cluster_CompareMethodStability()`. Subset the table to compare only the models of interest.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- None documented.

**Returns:** A candidate specification tibble for `Cluster_CompareMethodStability()`.

**See also:** `Cluster_CompareMethodStability()`, `Cluster_ConfirmMethodStability()`

## `Cluster_ExportProbabilities`

**Purpose:** Export person-level cluster membership weights

**Canonical usage**
```r
Cluster_ExportProbabilities(
  object,
  format = c("wide", "long"),
  include = c("id", "cluster", "fit")
)
```

**Description:** Extract the membership weights for each participant and cluster. For a hard assignment, the assigned cluster gets 1 and the others get 0.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A fitted SciDataReportR clustering model or Cluster_Project result.
- `format`: wide (default) returns one row per input person; long returns one row per mapped person and candidate cluster, in person/cluster order.
- `include`: Optional columns: id (the saved id_var, otherwise .row_id), cluster (the assigned Cluster in wide format), and fit (Membership, DistanceFit, NoveltyP, FitClass, when available, in either format). Long format always includes candidate Cluster, Probability and Assigned.

**Returns:** A tibble. Wide has Prob_1, ..., Prob_k and MembershipProbability (the person-level probability of the reported Cluster); SOM mixture weights come from verbSoftProb_*, native mixture/class weights from verbProb_*. Long has integer candidate Cluster, Probability and logical Assigned. Unmapped people have NA weights in wide and no long rows. Noise has assigned Cluster 0 and NA weights; long represents each noise person by one Cluster 0, Probability NA, Assigned TRUE row. All defined probability rows sum to one within 1e-8; malformed weights error. Probability columns have labels and the identifier retains its label. attr(result, "hard_assignments") identifies one-hot hard-method exports; attr(result, "unmapped_n") counts unmapped people. Both cases message.

**See also:** `Cluster_PlotMembershipNovelty()`, `Cluster_PlotNoveltyCalibration()`, `Cluster_Project()`

## `Cluster_ModelSelectionTable`

**Purpose:** Model-selection table for clustering candidates

**Canonical usage**
```r
Cluster_ModelSelectionTable(object, metrics = NULL)
```

**Description:** One row per candidate model with the criteria used to choose the number of clusters, formatted for reports and slides. It shows the same metrics as `Cluster_PlotFitReview()`, in the same order and labelled with the same preferred directions, together with eligibility, the composite (AHP) recommendation and, for SOM + Mclust, the participant cluster sizes each candidate gives.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A fitted model from a verbCreateClusterModel_*() function, or its candidate fit table.
- `metrics`: Metric columns to show, in column order. When `NULL`, the pipeline's review metrics are used, as in `Cluster_PlotFitReview()`.

**Returns:** A data frame with one row per candidate, sorted by number of clusters and then model.

**See also:** `Cluster_CompareModels()`, `Cluster_CompareStructure()`, `Cluster_PlotFitReview()`

## `Cluster_PlotComposition`

**Purpose:** Plot categorical composition by cluster

**Canonical usage**
```r
Cluster_PlotComposition(
  data,
  variables,
  cluster,
  facet_by = c("variable", "cluster"),
  style = c("stacked", "enrichment", "heatmap"),
  positive = NULL,
  show_cohort = TRUE,
  digits = 0L
)
```

**Description:** Compare the distribution of categorical variables across clusters. Use the group sizes to check how many participants each proportion represents.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the categorical variables.
- `variables`: Categorical variable names.
- `cluster`: Cluster assignment vector aligned to `data`.
- `facet_by`: Whether stacked-bar facets represent categorical variables (the default) or clusters.
- `style`: Either `"stacked"` for composition bars or `"enrichment"` for a cluster-first heatmap of percentage-point differences from the cohort, or "heatmap" for category prevalence (including a cohort reference).
- `positive`: For heatmap only, retain one category (for example "Yes", TRUE or 1); logical and binary numeric variables always use TRUE and 1 when selecting positive categories. NULL shows every observed category.
- `show_cohort`: For heatmap, include the whole clustered cohort (default TRUE).
- `digits`: Decimal places for heatmap percentages (default 0).

**Returns:** A `ggplot` object, or `NULL` when no categorical variables are given.

**See also:** `Cluster_PlotMap()`, `Cluster_PlotSilhouette()`, `Cluster_PlotSplits()`

## `Cluster_PlotFitReview`

**Purpose:** Plot cluster fit-review metrics

**Canonical usage**
```r
Cluster_PlotFitReview(
  fit_table,
  x = "Classes",
  metrics = NULL,
  group = NULL,
  title = "Candidate model review",
  metric_direction = NULL,
  ncol = 1,
  base_size = 11
)
```

**Description:** The candidate-model review used to choose the number of clusters: one panel per criterion, one line per model family, with each panel labelled by its preferred direction. A clustering model's own `fit_plot` is this figure, so `Cluster_PlotFitReview(model)` and `model$plots$fit_plot` show the same thing.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `fit_table`: Candidate-model fit table, or a fitted model from a verbCreateClusterModel_*() function (its candidate fit table is used).
- `x`: Candidate-count column name. Defaults to `"Classes"`, or to `"MinPts"` for density-based tables that have no `Classes` column.
- `metrics`: Numeric metric columns to display, in panel order. When `NULL`, the pipeline's review metrics are used (see Details).
- `group`: Optional candidate-family column, such as `"ModelLabel"` for Mclust or `"Epsilon"` for HDBSCAN. When `NULL`, it is inferred when possible.
- `title`: Plot title.
- `metric_direction`: Optional named character vector giving the preferred direction (`"higher"` or `"lower"`) of metrics, for example `c(BIC = "lower")`. It overrides the directions recorded by the clustering pipeline in `attr(fit_table, "MetricDirection")` and the package defaults.
- `ncol`: Number of panel columns (default 1, one metric per row). Use 2 for slides or other wide, short spaces.
- `base_size`: Base font size passed to `ggplot2::theme_bw()` (default 11).

**Returns:** A `ggplot` object.

**See also:** `Cluster_ModelSelectionTable()`, `Cluster_CompareModels()`

## `Cluster_PlotMap`

**Purpose:** Plot a two-dimensional cluster review map

**Canonical usage**
```r
Cluster_PlotMap(
  data,
  x,
  y,
  ClusterVar = "Cluster",
  centroids = NULL,
  title = "Cluster review map",
  xlab = NULL,
  ylab = NULL,
  noise_label = 0L
)
```

**Description:** Cluster assignments in a two-dimensional review space. The space is frozen at training time and reused for projection so training and projected cases are directly comparable. It is a display space only and does not affect the clustering itself.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing coordinates and a cluster column.
- `x, y`: Coordinate variable names.
- `ClusterVar`: Cluster column name.
- `centroids`: Optional data frame of centroid coordinates in the same two columns, overlaid as crosses.
- `title, xlab, ylab`: Plot annotations.
- `noise_label`: Cluster value treated as noise, or `NULL` to disable.

**Returns:** A `ggplot` object.

**See also:** `Cluster_PlotComposition()`, `Cluster_PlotSilhouette()`, `Cluster_PlotSplits()`

## `Cluster_PlotMaskRecovery`

**Purpose:** Plot training cluster recovery after masking variables

**Canonical usage**
```r
Cluster_PlotMaskRecovery(object)
```

**Description:** Check whether participants stay in the same cluster when one or more measurements are left out.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A projection with one or more missingness patterns, or a model with exactly one prepared mask.

**Returns:** A ggplot showing per-cluster recall and precision, with the recovery threshold, faceted by pattern when needed.

**See also:** `Cluster_Project()`, `Cluster_CreateShareableModel()`, `Cluster_PrepareMask()`

## `Cluster_PlotMembershipNovelty`

**Purpose:** Plot cluster membership against distance from the map

**Canonical usage**
```r
Cluster_PlotMembershipNovelty(
  object,
  unusual_alpha = 0.01,
  outlier_alpha = 0.001
)
```

**Description:** Shows the two person-level questions together: how clearly a person belongs to their cluster (x, `MembershipProbability`) and how far they are from the training data (y, `-log10(NoveltyP)`). Dashed lines mark the Unusual and Outlier NoveltyP cut-offs. Corners read as: bottom right = clear member, typical; top right = clear member but far from the map (an extreme version of the cluster); bottom left = between clusters, typical; top left = between clusters and far from the map.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A fitted clustering pipeline or a Cluster_Project result whose `DataWithClusters` has `MembershipProbability` and `NoveltyP`.
- `unusual_alpha, outlier_alpha`: NoveltyP cut-offs drawn as dashed lines (defaults 0.01 and 0.001, as in the pipelines). With n reference people NoveltyP cannot fall below 1 / (n + 1); when an alpha is smaller than that, the line is drawn at the minimum the labels actually use (Outlier then means farther than every training person), as for `DistanceFit`.

**Returns:** A ggplot. Points are coloured by Cluster; triangles are boundary people (`Flag_BoundaryParticipant`), circles are not. Unmapped people are dropped. Hover text (`aes(text)`) gives ID, cluster and `FitSummary` for `plotly::ggplotly()` with `tooltip = "text"`.

**See also:** `Cluster_ExportProbabilities()`, `Cluster_PlotNoveltyCalibration()`

## `Cluster_PlotNoveltyCalibration`

**Purpose:** Check novelty scores in a held-out sample

**Canonical usage**
```r
Cluster_PlotNoveltyCalibration(
  object,
  thresholds = c(0.001, 0.01, 0.05, 0.1),
  return_data = FALSE
)
```

**Description:** Use participants from the same population who were left out of model fitting. At 0.05 on the x-axis, the curve shows the proportion of participants with `NoveltyP <= 0.05`. The dashed line shows the expected proportion for uniformly distributed p-values. Ties can put the curve below the line.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `object`: A `Cluster_Project()` result with `DataWithClusters$NoveltyP`.
- `thresholds`: Cutoffs between 0 and 1 for the table. The plot uses all nonmissing scores regardless of the cutoffs.
- `return_data`: Set to TRUE to return the calibration table with the plot.
- `ReturnData`: Deprecated. Use `return_data`.

**Returns:** A ggplot. With `return_data = TRUE`, a list with `Plot` and `CalibrationTable`. For each `threshold`, the table gives the proportion at or below the cutoff (`observed_share`), the number of nonmissing scores (`n`) and exact binomial 95% confidence limits (`conf_low`, `conf_high`). If all scores are missing, `n` is zero and the estimates are NA.

**See also:** `Cluster_ExportProbabilities()`, `Cluster_PlotMembershipNovelty()`

## `Cluster_PlotSilhouette`

**Purpose:** Plot a silhouette profile

**Canonical usage**
```r
Cluster_PlotSilhouette(
  silhouette,
  title = "Silhouette profile",
  observation_unit = "Participant"
)
```

**Description:** The classic silhouette profile: one bar per observation, sorted within cluster, with the average silhouette width marked. Bars near zero or below sit closer to a neighbouring cluster than their own.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `silhouette`: A `cluster::silhouette()` object or a matrix with `cluster`, `neighbor`, and `sil_width` columns.
- `title`: Plot title.
- `observation_unit`: Label for the observations represented by bars; defaults to `"Participant"`. Use `"SOM node"` for node clustering.

**Returns:** A `ggplot` object, or `NULL` when silhouette widths are unavailable.

**See also:** `Cluster_PlotComposition()`, `Cluster_PlotMap()`, `Cluster_PlotSplits()`

## `Cluster_PlotSplits`

**Purpose:** Show how participants move between clusters as k increases

**Canonical usage**
```r
Cluster_PlotSplits(
  object,
  models = NULL,
  k_range = NULL,
  title = "Where participants go as clusters are added"
)
```

**Description:** Compare cluster assignments for the same participants as the number of clusters increases. Use this plot to see whether one cluster splits into smaller groups or participants move between several groups.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: An exploratory model from `CreateClusterModel_SOM_MClust()`, or a data frame whose columns are cluster assignments for the same participants at increasing k (column names such as `"k2"`, `"k3"`; one row per participant; treated as a single model family).
- `models`: Optional integer vector of model families to show (SOM + Mclust objects only). Defaults to every family with at least two consecutive k.
- `k_range`: Optional integer vector restricting the k shown.
- `title`: Plot title.

**Returns:** A list with `plot` (a ggplot) and `transitions` (a tibble with one row per model and step).

**See also:** `Cluster_PlotComposition()`, `Cluster_PlotMap()`, `Cluster_PlotSilhouette()`

## `Cluster_PrepareMask`

**Purpose:** Prepare reusable calibration for a missing-variable projection

**Canonical usage**
```r
Cluster_PrepareMask(model, mask, gaussian_bandwidth = NULL)
```

**Description:** Prepare a clustering model for a cohort that is missing one or more training variables. Save the returned model to reuse the same set of omitted variables.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `model`: A full fitted clustering model with training data and folds.
- `mask`: Character vector of training variables to omit.
- `gaussian_bandwidth`: `NULL` follows saved provenance. `"auto"` recalculates the Gaussian SOM bandwidth from masked cross-fitted training distances; `"stored"` preserves its saved value. Legacy Gaussian models without provenance require an explicit choice.

**Returns:** A copy of the fitted model with a reusable masked-reference cache. Assign the return value to retain it across calls and serialization.

**See also:** `Cluster_Project()`, `Cluster_CreateShareableModel()`, `Cluster_PlotMaskRecovery()`

## `Cluster_Project`

**Purpose:** Assign new participants to an existing cluster solution

**Canonical usage**
```r
Cluster_Project(object, data, ..., vars_cluster = NULL, min_observed = 0.5)

\method{Cluster_Project}{Pipeline_SOM_MClust}(
  object,
  data,
  ClusterVariableName = NULL,
  unusual_alpha = 0.01,
  outlier_alpha = 0.001,
  group_screen_alpha = 0.05,
  novel_group_min_n = 10L,
  novel_group_min_screens = 2L,
  novel_group_min_overlap = 0.5,
  benchmark_resamples = 500L,
  structure_test = TRUE,
  structure_n_perm = 2000L,
  seed = 23492L,
  missing_variables = NULL,
  mask_recovery_threshold = 0.8,
  vars_cluster = NULL,
  min_observed = 0.5,
  ...
)
```

**Description:** Use a finalized model to assign new participants to clusters. The original scaling, model parameters and cluster definitions are retained. Check how well participants fit their assigned clusters and whether the new cohort differs from the training cohort.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `object`: A finalized model from a verbCreateClusterModel_* function or a copy created with `Cluster_CreateShareableModel()`.
- `data`: A data frame with one row per participant. Use the same units and factor levels as in training. For a model fitted to precomputed z-scores, supply scores calculated using the training means and SDs.
- `...`: Additional options for the fitted method. The SOM + Mclust options below apply to `CreateClusterModel_SOM_MClust()` models.
- `vars_cluster`: NULL uses training variable names. An unnamed character vector supplies data column names in training order. A named vector maps model variable names to data columns; unspecified variables retain their training names. Absent columns are detected automatically. Mapping is saved in Specification$projection$vars_cluster. Model-named scoring columns in the result contain the mapped values, including when names are swapped.
- `min_observed`: Minimum proportion of model variables observed per person (default 0.5). At least two variables are also required. People below either threshold remain verbNot mapped (incomplete data).
- `ClusterVariableName`: Optional name for the cluster column; defaults to `object$ClusterVariableName`. If that column already exists in `data` it is overwritten (with a message).
- `unusual_alpha`: Person-level distance-fit threshold (default 0.01). DistanceFit is Typical above this cutoff, Unusual up to it, or Outlier below outlier_alpha. Independent of the new-group screen.
- `outlier_alpha`: Person-level outlier threshold (default 0.001), no larger than unusual_alpha. Below empirical resolution, uses the minimum NoveltyP tail instead, with a message and an explicit Specification rule.
- `group_screen_alpha`: Per-person screen that feeds the group search (default 0.05): people with `NoveltyP <= group_screen_alpha` are `Flag_Unusual`. Pooling weakly unusual people is how a group can be detected even when no member is an individual outlier.
- `novel_group_min_n`: Minimum number of unusual participants in a candidate group for SOM + Mclust.
- `novel_group_min_screens`: Positive integer number of qualifying screen levels required for a candidate group, including its own (default 2).
- `novel_group_min_overlap`: Overlap required between qualifying groups: intersection divided by the smaller membership, in (0, 1] (default 0.5).
- `benchmark_resamples`: Positive integer replacement draws for size-matched no-shift effect ranges (default 500); no maps or mixtures are refitted.
- `structure_test`: Logical; test whether markers relate to each other as in training (default `TRUE`). See `Cluster_CompareStructure()`. Adds `ProjectionFit$structure` (overall and within-cluster network comparisons) and a "Marker structure" row to `cohort_shift`, whose no-shift range is 0 to the 95th percentile of the largest edge difference across size-ratio-matched training splits. Rank correlations ignore marker level and scale, so this test can flag cohorts the distance tests pass. Without training rows, projection warns and skips the permutation test. An exported network can still provide a descriptive comparison.
- `structure_n_perm`: Permutations for the structure test (default 2000).
- `seed`: Root projection seed (default 23492L). Novelty uses this seed and benchmark uses seed + 934523 (modulo the largest R integer). The caller's random stream is restored. Stored only in Specification$seed; derived seeds are only in Specification$seeds.
- `missing_variables`: Deprecated in 21.38.0. Retained for one version; supplying it emits a message and does not change automatic masking.
- `mask_recovery_threshold`: Per-cluster reference recall required for recovery (default 0.8). Failed clusters set `Flag_UnreliableCluster`.

**Returns:** A list with `DataWithClusters` (all input rows in their original order, cluster assignments and participant diagnostics) and `ProjectionFit` (summaries, plots and method-specific diagnostics). The available fields depend on the fitted model. See cluster-projection-diagnostics for the statistical methods. For models fitted without a SOM, see the output section of the fitting function, for example `CreateClusterModel_KMeans()`.

**See also:** `Cluster_CreateShareableModel()`, `Cluster_PrepareMask()`, `Cluster_PlotMaskRecovery()`, `Cluster_ExportProbabilities()`

## `Codebook_AddVariable`

**Purpose:** Add a new variable to a codebook

**Canonical usage**
```r
Codebook_AddVariable(
  codebook,
  VariableName,
  VariableLabel = NA,
  VariableType = NA,
  VariableCategory = NA,
  VariableRecode = NA,
  VariableCode = NA,
  VariableExclude = NA,
  VariableNotes = NA,
  WarnNewValues = TRUE,
  ...
)
```

**Description:** Adds one or more variable entries to a codebook while preserving its existing schema. In addition to the standard codebook fields, named values supplied through `...` populate user-defined columns. A new named `...` column is added to the codebook (with `NA` for existing rows) and produces a warning.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `codebook`: A data frame representing the codebook. It must contain a `Variable` column.
- `VariableName`: One or more unique, non-missing, non-empty character names that do not already appear in `codebook$Variable`.
- `VariableLabel`: Labels; each `NA` defaults to its corresponding name.
- `VariableType`: Values for the `Type` column.
- `VariableCategory`: Values for the `Category` column.
- `VariableRecode`: Values for the `Recode` column.
- `VariableCode`: Values for the `Code` column.
- `VariableExclude`: Values for the `Exclude` column.
- `VariableNotes`: Values for the `Notes` column.
- `CB`: Deprecated (since 19.15.0). Use `codebook` instead.
- `WarnNewValues`: Whether to warn about values not previously seen in an existing column. Type and class mismatch warnings remain enabled.
- `...`: Named atomic values for user-defined codebook columns. Names matching existing columns populate them. New names create a column and warn. Standard fields (`Variable`, `Label`, `Type`, `Category`, `Recode`, `Code`, `Exclude`, and `Notes`) must be supplied through their corresponding formal arguments.

**Returns:** A data frame representing the updated codebook with the new variable added.

**See also:** `Codebook_Update()`, `Codebook_CreateTemplate()`

## `Codebook_CreateTemplate`

**Purpose:** Create a codebook from a data frame

**Canonical usage**
```r
Codebook_CreateTemplate(
  data,
  CSVFileName = NULL,
  GuessCategorical = TRUE
)
```

**Description:** Create one row per variable. Use `CSVFileName` to save the codebook as a CSV or Excel file.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables to be summarized.
- `CSVFileName`: A string specifying the output path. Filenames ending in `.xlsx` (case-insensitive) are saved as Excel workbooks using the optional `openxlsx` package; other filenames are saved as CSV. If NULL (the default), no file is created.
- `GuessCategorical`: A logical variable specifying if the function should guess what variables are categorical based on having <= 5 unique values
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.

**Returns:** A data frame with the following columns: VariableThe names of the variables in the input data frame. LabelThe labels of the variables, if available; otherwise, the variable names. TypeThe data types of the variables, converted to more user-friendly descriptions. CategoryA placeholder column for categorizing variables (default is NA). Recode1 for variables with value labels. Otherwise NA. CodeThe stored codes and their labels, if available. NotesA placeholder column for any additional notes (default is an empty string). ExcludeA placeholder column for exclusion flags (default is NA). MissingCodeMissing values to recode, initially blank.

**See also:** `RevalueData()` to apply an edited template, `Codebook_Update()` to add rows for new variables without losing existing edits, and `Codebook_FormattedDictionary()` to render the finished codebook.

## `Codebook_FormattedDictionary`

**Purpose:** Create a formatted data dictionary table

**Canonical usage**
```r
Codebook_FormattedDictionary(
  data,
  digits = 2
)
```

**Description:** Display a data dictionary for the columns in `data`. Pass the recoded dataset so the table can use its attached labels. Select columns first to show only the variables used in a particular analysis.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame for which the data dictionary is to be created.
- `digits`: Number of decimals to display for numeric variables (default: 2).
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `numdecimals`: Deprecated (since 19.15.0). Use `digits` instead.

**Returns:** A `gt` table for display. To update a codebook, review the changes separately with `Codebook_Update()`.

**See also:** `Codebook_MakeDictionary()`, `Codebook_CreateTemplate()`

## `Codebook_MakeDictionary`

**Purpose:** Create a data dictionary for a data frame

**Canonical usage**
```r
Codebook_MakeDictionary(
  data,
  digits = 2
)
```

**Description:** Generate a stable data dictionary for a data frame using `codebook::skim_codebook()`. It is designed to work even when skim output omits type-specific summary columns, such as numeric summaries for data frames without numeric variables.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `digits`: Number of decimals to display for numeric variables.
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `numdecimals`: Deprecated (since 19.15.0). Use `digits` instead.

**Returns:** A data frame with one row per variable and stable summary columns.

**See also:** `Codebook_FormattedDictionary()`, `Codebook_CreateTemplate()`

## `Codebook_Merge`

**Purpose:** Merge multiple codebooks using harmonization rules

**Canonical usage**
```r
Codebook_Merge(
  codebooks,
  Rules = NULL,
  VariableCol = "Variable",
  warn = TRUE,
  strict = FALSE
)
```

**Description:** Merge metadata by variable name. Use `Codebook_MergeApp()` to review differences across sources and save your choices as rules.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `codebooks`: Named list of codebook data frames.
- `Rules`: Optional harmonization rules generated from `Codebook_MergeApp()`.
- `VariableCol`: Name of variable identifier column.
- `warn`: Logical; emit warnings.
- `strict`: Logical; stop on unresolved conflicts.

**Returns:** A list containing: CodebookMerged harmonized codebook ConflictReportDetected conflicts AppliedRulesApplied rules

**See also:** `Codebook_MergeApp()`, `RevalueData()`

## `Codebook_MergeApp`

**Purpose:** Interactive codebook harmonization dashboard

**Canonical usage**
```r
Codebook_MergeApp(
  codebooks,
  VariableCol = "Variable",
  auto_type_mapping = TRUE,
  ignore_columns = NULL
)
```

**Description:** Compare two or more codebooks and review differences in variable names, labels, data types and other metadata. Choose how to resolve conflicts and generate rules for `Codebook_Merge()`.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `codebooks`: Named list of codebook data frames.
- `VariableCol`: Name of variable identifier column.
- `auto_type_mapping`: Logical; normalize common type synonyms.
- `ignore_columns`: Optional metadata columns to ignore.

**Returns:** Launches a Shiny app.

**See also:** `Codebook_Merge()`, `RevalueData()`

## `Codebook_Update`

**Purpose:** Update an existing codebook based on a given data frame

**Canonical usage**
```r
Codebook_Update(
  data,
  codebook,
  RemoveMissing = TRUE,
  ReplaceLabels = FALSE
)
```

**Description:** Compare the columns in `data` with the entries in `codebook`. Check `NewVariables`, `NotExistingVariables` and `MismatchedLabels` before using `UpdatedCodebook`.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame to check against the codebook.
- `codebook`: One row per variable. The only required column is `Variable`. Names must be unique and nonblank.
- `RemoveMissing`: Defaults to `TRUE`. Set `RemoveMissing = FALSE` when checking a subset of a larger dataset so the returned codebook retains variables outside the subset.
- `ReplaceLabels`: Set to `TRUE` to replace codebook labels with different labels attached to `data`. Unlabelled variables keep their codebook labels. Other columns are retained.
- `Dataframe`: Deprecated (since 19.15.0). Use `data` instead.
- `Codebook`: Deprecated (since 19.15.0). Use `codebook` instead.

**Returns:** A list with the updated codebook (`UpdatedCodebook`), variables added (`NewVariables`), variables absent from `data` (`NotExistingVariables`) and label differences before replacement (`MismatchedLabels`).

**See also:** `Codebook_AddVariable()`, `Codebook_CreateTemplate()`, `VariableSelection()`

## `ConvertOrdinalToNumeric`

**Purpose:** Prepare ordinal variables for analysis

**Canonical usage**
```r
ConvertOrdinalToNumeric(
  data,
  variables = NULL,
  TreatOrdinalAs = c("Continuous", "Categorical", "Both", "Exclude"),
  Relabel = TRUE,
  ReturnMetadata = FALSE
)
```

**Description:** Use ordered factors as categories or score them by level. For example, low, moderate and high are scored 1, 2 and 3 even if the original codes in `RevalueData()` were 0, 2 and 10. Missing observations stay missing.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the variables.
- `variables`: Character vector of variables to consider. If `NULL`, all columns are considered.
- `TreatOrdinalAs`: How ordinal variables are handled: `"Continuous"`, `"Categorical"`, `"Both"`, or `"Exclude"`.
- `Relabel`: Logical; when `TreatOrdinalAs = "Both"`, apply descriptive labels to the derived categorical and continuous variables.
- `ReturnMetadata`: Logical; if `FALSE` (default), return only the transformed data frame. If `TRUE`, return a list containing the data, selected variables, ordinal variables, variable map, and treatment.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.

**Returns:** A transformed data frame, or a metadata list when `ReturnMetadata = TRUE`.

**See also:** `RevalueData()`, `CreateBinaryMapping()`

## `CreateBinaryMapping`

**Purpose:** Create a Mapping Table for Binary Variables

**Canonical usage**
```r
CreateBinaryMapping(
  data,
  CatVars,
  prefer = NULL
)
```

**Description:** Identifies binary variables and returns a deterministic mapping for 0/1 coding. Factors with explicit order (ordered = TRUE) do NOT use heuristics; the highest (last) level is Positive. Logicals map to Negative = "FALSE", Positive = "TRUE". Numeric 0/1 (or any 2-value numeric) maps Positive to the numeric maximum. Characters / unordered factors use minimal heuristics (no race/PWH/sex terms).

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `CatVars`: Character vector of candidate binary variables.
- `prefer`: Optional named character vector of explicit positive levels, e.g., c(STATUS = "PWH", Smoker = "Yes"). This overrides other rules.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.

**Returns:** A data.frame with columns: Variable, Label, PositiveLevel, NegativeLevel.

**See also:** `GetBinaryVars()` to find the candidates.

## `CreateClusterModel_Gower_PAM`

**Purpose:** Fit a projectable Gower-distance PAM model for mixed clinical data

**Canonical usage**
```r
CreateClusterModel_Gower_PAM(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  final_k = NULL,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  crossfit_folds = 5L
)
```

**Description:** Calculate Gower distances and partition participants around medoids. A medoid is an observed participant who represents the group.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric, logical, factor, or ordered variables.
- `variables`: Variables used for clustering.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate medoid counts in exploratory mode.
- `final_k`: Final medoid count in finalized mode.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed.
- `stability_resamples`: Number of 90% participant subsample refits.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A fitted PAM model with frozen medoids, numeric ranges, categorical levels, silhouette and medoid-distance metrics in `ModelInfo$fit_table`, and subsample stability. Mean silhouette is higher-is-better and mean assigned-medoid Gower distance is lower-is-better (a dissimilarity, not a probability). Figures sit beside what they describe: `fit_plot` reviews candidates; `ModelInfo$plots` holds `silhouette` (the per-participant profile from the selected PAM solution), `silhouette_by_k`, `gower_map`, `categorical_composition`, `categorical_composition_by_cluster`, `categorical_enrichment`, and `profiles`; `ModelInfo$FitDiagnostics$plots` holds the medoid-distance histogram; `ModelFit$plots` holds assignment-margin figures; and `Stability$plots` holds cluster-recovery and complementary stability diagnostics.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_HDBSCAN`

**Purpose:** Fit a projectable HDBSCAN model

**Canonical usage**
```r
CreateClusterModel_HDBSCAN(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  minPts_range = 2:10,
  cluster_selection_epsilon_range = c(0, 0.05, 0.1),
  final_minPts = NULL,
  final_cluster_selection_epsilon = NULL,
  ZScoreType = NULL,
  Scaling = NULL,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  minPts = NULL,
  epsilon = NULL,
  crossfit_folds = 5L
)
```

**Description:** Use HDBSCAN to identify dense groups of participants and flag observations outside those groups as noise.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either `"exploratory"` or `"finalize"`.
- `minPts_range`: Candidate minimum-points settings in exploratory mode.
- `cluster_selection_epsilon_range`: Candidate extraction epsilon values.
- `final_minPts, final_cluster_selection_epsilon`: Finalized density settings.
- `ZScoreType`: Frozen numeric preprocessing. `Scaling` is a compatibility alias.
- `Scaling`: Compatibility alias for `ZScoreType`.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use `0` to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `minPts`: Selected density minPts for finalize; do not also supply final_minPts.
- `epsilon`: Selected density epsilon for finalize; do not also supply final_cluster_selection_epsilon.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A fitted HDBSCAN model with cluster/noise assignments, membership probabilities, outlier scores, frozen nearest-core support thresholds, and subsample ARI/Jaccard and noise-recovery metrics. Persistence is higher-is-better, noise proportion is lower-is-better, and the extracted class count is data-derived; membership probability and outlier score are assignment diagnostics rather than candidate fit metrics. Figures sit beside what they describe: `fit_plot` reviews the density grid; `ModelInfo$plots` holds `density_review`, `persistence`, `cluster_persistence`, and `profiles`; `ModelInfo$FitDiagnostics$plots` holds the nearest-core-distance histogram and `outlier_score_by_cluster`, both measured against the same frozen reference a projected case is triaged on; `ModelFit$plots` holds membership-probability figures; and `Stability$plots` holds subsample agreement, per-cluster recovery, and noise recovery.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_Hierarchical`

**Purpose:** Perform hierarchical clustering

**Canonical usage**
```r
CreateClusterModel_Hierarchical(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  final_k = NULL,
  linkage = "ward.D2",
  distance = "euclidean",
  ZScoreType = NULL,
  ClusterVariableName = "Cluster",
  stability_resamples = 0L,
  seed = 23492L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  crossfit_folds = 5L
)
```

**Description:** Perform hierarchical clustering using continuous variables. Each merge joins two groups in the dendrogram.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Character vector of clustering variables.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Explicit cluster count in finalize mode.
- `linkage`: Agglomeration linkage: `"ward.D2"` (default), `"average"`, `"complete"`, or `"single"`.
- `distance`: `"euclidean"` (default) or `"manhattan"`. Ward linkage requires Euclidean distance.
- `ZScoreType`: Frozen numeric preprocessing; defaults to center and scale.
- `ClusterVariableName`: Name of the appended cluster column.
- `stability_resamples`: Number of full-pipeline 90% participant subsample refits.
- `seed`: Root seed, default 23492L. Participant subsampling uses seed + 1, modulo the largest R integer; derived seeds are in Specification$seeds.
- `stability_progress`: Whether to print stability progress.
- `stability_cores`: Worker count, or `NULL` for the shared memory-aware policy.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A `Pipeline_Hierarchical` object with `ModelInfo`, `ModelInfo_Hierarchical`, `fit_plot`, `Preprocessing`, `Specification`, and `Stability`. `ModelInfo` contains the tree, fit table, medoids, silhouette, profile plots, dendrogram, and frozen distance diagnostics. Finalized models also contain `DataWithClusters` and `ModelFit`. `ModelFit` holds distances and margins, not posterior probabilities.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_KMeans`

**Purpose:** Fit a projectable K-means clustering model

**Canonical usage**
```r
CreateClusterModel_KMeans(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  final_k = NULL,
  ZScoreType = NULL,
  Scaling = NULL,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  nstart = 50L,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  crossfit_folds = 5L
)
```

**Description:** Use K-means to group participants with similar measurements around a cluster mean.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Number of clusters for a finalized K-means solution.
- `ZScoreType`: Frozen numeric preprocessing. `Scaling` is a compatibility alias.
- `Scaling`: Compatibility alias for `ZScoreType`.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `nstart`: Number of random K-means starts.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use `0` to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A fitted model with `ModelInfo$fit_table` (WSS, between-cluster sum of squares, silhouette, Calinski-Harabasz index, and minimum cluster size) and subsample stability. WSS is lower-is-better; between-cluster sum of squares, silhouette, and Calinski-Harabasz are higher-is-better. Figures sit beside what they describe: `fit_plot` reviews candidates; `ModelInfo$plots` holds `elbow`, `silhouette` (the per-participant silhouette profile of the selected solution), `silhouette_by_k`, `calinski_harabasz`, `centre_heatmap`, `centre_profile`, and `profiles`; `ModelInfo$FitDiagnostics$plots` holds the distance-to-centroid histogram; `ModelFit$plots` holds assignment-margin figures; and `Stability$plots` holds cluster-recovery and complementary stability diagnostics. `ModelInfo$ReviewSpace` freezes the two-dimensional review space shared by the training and projection maps; it is diagnostic only and does not affect clustering.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_LatentClass`

**Purpose:** Fit a projectable latent class model for categorical measures

**Canonical usage**
```r
CreateClusterModel_LatentClass(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  final_k = NULL,
  ClusterVariableName = "Cluster",
  nrep = 20L,
  seed = 23492L,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  boundary_margin_threshold = 0.2,
  boundary_entropy_threshold = 0.6,
  crossfit_folds = 5L
)
```

**Description:** Fit a latent class model to group participants with similar response patterns.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing categorical variables.
- `variables`: Variables included in the latent class model.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate class counts.
- `final_k`: Optional class count; when supplied, fit only this solution.
- `ClusterVariableName`: Output class column name.
- `nrep`: Number of random starts per candidate.
- `seed`: Root random seed; stability uses seed + 1. Random seed controlling latent-class random starts.
- `stability_resamples`: Number of 90% participant subsample refits.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `boundary_margin_threshold`: Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
- `boundary_entropy_threshold`: Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A fitted latent-class model with BIC, AIC, log likelihood, entropy, class-size and subsample stability metrics in `ModelInfo$fit_table`. Log likelihood and entropy are higher-is-better; AIC and BIC are lower-is-better. Figures sit beside what they describe: `fit_plot` reviews candidates; `ModelInfo$plots` holds `response_probabilities`, `item_profiles`, `bic`, `entropy`, `posterior_map`, and `categorical_composition`; `ModelFit$plots` holds posterior-confidence figures; and `Stability$plots` holds cluster-recovery and complementary recovery. `ModelInfo$StandardErrors` records whether poLCA standard errors are available. If its variance calculation fails with a matrix-size error, the same seeded fit is retried without standard errors; estimates and posterior membership remain available, with the failure reason recorded.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_MCA_MClust`

**Purpose:** Fit MCA followed by Mclust for nominal categorical data

**Canonical usage**
```r
CreateClusterModel_MCA_MClust(
  data,
  variables,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  models = c(1L, 2L, 3L, 6L),
  final_k = NULL,
  final_model = NULL,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  model = NULL,
  n_components = NULL,
  boundary_margin_threshold = 0.2,
  boundary_entropy_threshold = 0.6,
  crossfit_folds = 5L,
  variance_threshold = 0.75
)
```

**Description:** Use multiple correspondence analysis (MCA) to summarize categorical responses, then fit a Gaussian mixture to the coordinates.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate cluster counts in exploratory mode.
- `models`: Numeric tidyLPA mclust model IDs. The supported models are: `1` (EEI), equal variance and zero covariance; `2` (VVI), varying variance and zero covariance; `3` (EEE), equal variance and equal covariance; and `6` (VVV), varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are estimated separately for each cluster. Models 4 and 5 require OpenMx and are not supported by these pipelines.
- `final_k, final_model`: Finalized cluster count and numeric model ID.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `mca_variance_threshold`: Deprecated. Use `variance_threshold` as a proportion instead of a percentage.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use `0` to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `model`: Selected covariance-model number for finalize; do not also supply final_model.
- `n_components`: Number of retained reduction components for finalize; NULL retains the variance-threshold rule.
- `boundary_margin_threshold`: Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
- `boundary_entropy_threshold`: Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.
- `components`: Deprecated. Use `n_components`.
- `variance_threshold`: Proportion of cumulative inertia to retain when `n_components` is NULL.

**Returns:** A fitted MCA plus Mclust model containing the frozen MCA object, mixture-model fit and subsample stability metrics, and posterior probabilities. `ModelInfo$plots` leads with the reduction layer's `scree` and `loadings`, followed by the mixture-model structure figures in MCA score space and `categorical_composition` restated on the original items. BIC/ICL/AIC, entropy, and uncertainty use the same interpretation as Mclust.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_MClust`

**Purpose:** Fit a projectable Gaussian-mixture clustering model

**Canonical usage**
```r
CreateClusterModel_MClust(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  models = c(1L, 2L, 3L, 6L),
  final_k = NULL,
  final_model = NULL,
  ZScoreType = NULL,
  Scaling = NULL,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  model = NULL,
  boundary_margin_threshold = 0.2,
  boundary_entropy_threshold = 0.6,
  crossfit_folds = 5L
)
```

**Description:** Fit a Gaussian mixture model to identify groups with different means or covariance patterns.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate cluster counts in exploratory mode.
- `models`: Numeric tidyLPA mclust model IDs. The supported models are: `1` (EEI), equal variance and zero covariance; `2` (VVI), varying variance and zero covariance; `3` (EEE), equal variance and equal covariance; and `6` (VVV), varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are estimated separately for each cluster. Models 4 and 5 require OpenMx and are not supported by these pipelines.
- `final_k, final_model`: Finalized cluster count and numeric model ID.
- `ZScoreType`: Frozen numeric preprocessing. `Scaling` is a compatibility alias.
- `Scaling`: Compatibility alias for `ZScoreType`.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use `0` to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `model`: Selected covariance-model number for finalize; do not also supply final_model.
- `boundary_margin_threshold`: Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
- `boundary_entropy_threshold`: Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A projectable mixture model. `ModelInfo$fit_table` contains BIC, ICL, entropy, uncertainty, and subsample stability metrics. `BIC` and `ICL` are reported as negative mclust criteria, where lower is better; `AIC` is reported on the conventional scale, where lower is better. With p fitted parameters and n fitted people, AIC = -2 LogLik + 2p, BIC = -2 LogLik + p log(n), and ICL = BIC + 2 times classification entropy (minus the sum of log maximum posterior probabilities). LogLik is shown higher-is-better. Backend model objects retain mclust's original signs. Entropy is higher-is-better classification separation and maximum uncertainty is lower-is-better. Shared stability fields are defined in the clustering reference vignette. `ModelInfo$AHP` the advisory recommendation. Figures sit beside what they describe: `fit_plot` reviews candidates; `ModelInfo$plots` holds `bic`, `icl`, `entropy`, `centre_heatmap`, `centre_profile`, and `profiles`; `ModelInfo$FitDiagnostics$plots` holds the Mahalanobis distance histogram; `ModelFit$plots` holds posterior-confidence figures; and `Stability$plots` holds cluster-recovery and complementary stability diagnostics.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_PCA_KMeans`

**Purpose:** Fit PCA followed by K-means

**Canonical usage**
```r
CreateClusterModel_PCA_KMeans(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  final_k = NULL,
  ZScoreType = NULL,
  Scaling = NULL,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  nstart = 50L,
  variance_threshold = 0.85,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  n_components = NULL,
  crossfit_folds = 5L
)
```

**Description:** Use principal component analysis (PCA) to summarize correlated variables, then cluster participants by their component scores using K-means.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Number of clusters for a finalized PCA + K-means solution.
- `ZScoreType`: Frozen numeric preprocessing. `Scaling` is a compatibility alias.
- `Scaling`: Compatibility alias for `ZScoreType`.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `nstart`: Number of random K-means starts.
- `variance_threshold`: Proportion of cumulative variance to retain when `n_components` is NULL.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use `0` to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `n_components`: Number of retained reduction components for finalize; NULL retains the variance-threshold rule.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.
- `components`: Deprecated. Use `n_components`.
- `pca_variance_threshold`: Deprecated. Use `variance_threshold`.

**Returns:** A frozen PCA and K-means pipeline with full-pipeline subsample stability. `ModelInfo$plots` leads with the reduction layer's `scree` and `loadings`, followed by the K-means structure figures in score space (including the per-participant `silhouette` profile) and `profiles` restated in the original measurement scale. WSS/BSS, silhouette, and Calinski-Harabasz use the same interpretation as K-means.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_PCA_MClust`

**Purpose:** Fit PCA followed by Mclust

**Canonical usage**
```r
CreateClusterModel_PCA_MClust(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  models = c(1L, 2L, 3L, 6L),
  final_k = NULL,
  final_model = NULL,
  ZScoreType = NULL,
  Scaling = NULL,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  variance_threshold = 0.85,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  model = NULL,
  n_components = NULL,
  boundary_margin_threshold = 0.2,
  boundary_entropy_threshold = 0.6,
  crossfit_folds = 5L
)
```

**Description:** Use PCA to summarize correlated variables, then fit a Gaussian mixture model to the component scores.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate cluster counts in exploratory mode.
- `models`: Numeric tidyLPA mclust model IDs. The supported models are: `1` (EEI), equal variance and zero covariance; `2` (VVI), varying variance and zero covariance; `3` (EEE), equal variance and equal covariance; and `6` (VVV), varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are estimated separately for each cluster. Models 4 and 5 require OpenMx and are not supported by these pipelines.
- `final_k, final_model`: Finalized cluster count and numeric model ID.
- `ZScoreType`: Frozen numeric preprocessing. `Scaling` is a compatibility alias.
- `Scaling`: Compatibility alias for `ZScoreType`.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `variance_threshold`: Proportion of cumulative variance to retain when `n_components` is NULL.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use `0` to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `model`: Selected covariance-model number for finalize; do not also supply final_model.
- `n_components`: Number of retained reduction components for finalize; NULL retains the variance-threshold rule.
- `boundary_margin_threshold`: Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
- `boundary_entropy_threshold`: Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.
- `components`: Deprecated. Use `n_components`.
- `pca_variance_threshold`: Deprecated. Use `variance_threshold`.

**Returns:** A frozen PCA and Gaussian-mixture pipeline with full-pipeline subsample stability. `ModelInfo$plots` leads with the reduction layer's `scree` and `loadings`, followed by the mixture-model structure figures in score space and `profiles` restated in the original measurement scale. Candidate metrics and the advisory recommendation are in `ModelInfo$fit_table` and `ModelInfo$AHP`; BIC/ICL/AIC, entropy, and uncertainty use the same interpretation as Mclust.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_SOM_HDBSCAN`

**Purpose:** Fit HDBSCAN clusters on a frozen self-organizing map

**Canonical usage**
```r
CreateClusterModel_SOM_HDBSCAN(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  minPts_range = 2:10,
  cluster_selection_epsilon_range = c(0, 0.05, 0.1),
  final_minPts = NULL,
  final_cluster_selection_epsilon = NULL,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  som_xdim = NULL,
  som_ydim = NULL,
  map_from = NULL,
  grid_screen_args = list(),
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  ...
)
```

**Description:** Fit a self-organizing map (SOM), then group its nodes using HDBSCAN on the node profiles.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame used to train the SOM and node-level HDBSCAN model.
- `variables`: Numeric variables used for SOM training.
- `method`: Either `"exploratory"` or `"finalize"`.
- `minPts_range`: Candidate HDBSCAN minimum-point settings for SOM nodes.
- `cluster_selection_epsilon_range`: Candidate HDBSCAN extraction epsilon settings.
- `final_minPts`: Optional finalized HDBSCAN minimum-point setting.
- `final_cluster_selection_epsilon`: Optional finalized extraction epsilon.
- `ClusterVariableName`: Name of the appended cluster column.
- `seed`: Root seed, default 23492L. Derived seeds preserve the previous SOM (934521), node-clustering (93421) and cross-fit (934523) streams. The derived stability seed defaults to 93422; all seeds are stored in Specification.
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no `map_from`), the grid is chosen from the map alone by `SOM_ScreenGrid()` before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in `ModelInfo_SOM$grid_screen`; review it with `plot()` and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory `Pipeline_SOM_MClust` object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on `data`; pass `ZScoreType = "ZScoreObj"` to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `stability_resamples`: Number of 90% participant subsample refits used for the selected model's stability in either mode. Subsamples are drawn without replacement and reuse the reference model's resolved SOM grid dimensions.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `...`: SOM map and preprocessing controls passed to `CreateClusterModel_SOM_MClust()`. Unknown names error. Assignment is always hard and node weighting uniform; neither can be overridden.

**Returns:** A `Pipeline_SOM_HDBSCAN` object containing frozen SOM and HDBSCAN node models, assignments, diagnostics, and a projection specification. Persistence and minimum node-cluster size are higher-is-better, noise proportion is lower-is-better, and extracted class count is data-derived. Mapped people inherit integer node labels, including noise as Cluster 0; only incomplete people have NA clusters. fit_table$Classes and fit_table$NoiseProportion describe nodes. ParticipantClasses and ParticipantNoiseProportion describe the mapped training people under each candidate. These additional diagnostics do not change candidate ranking. Specification$selected records minPts and lowercase epsilon, matching `CreateClusterModel_HDBSCAN()`.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_SOM_Hierarchical`

**Purpose:** Fit hierarchical clusters on a frozen self-organizing map

**Canonical usage**
```r
CreateClusterModel_SOM_Hierarchical(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  final_k = NULL,
  linkage = "ward.D2",
  distance = "euclidean",
  ClusterVariableName = "Cluster",
  seed = 23492L,
  som_xdim = NULL,
  som_ydim = NULL,
  map_from = NULL,
  grid_screen_args = list(),
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  ...
)
```

**Description:** Fit a self-organizing map (SOM), then group its nodes using hierarchical clustering of the node profiles.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Character vector of clustering variables.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Explicit cluster count in finalize mode.
- `linkage`: Agglomeration linkage: `"ward.D2"` (default), `"average"`, `"complete"`, or `"single"`.
- `distance`: `"euclidean"` (default) or `"manhattan"`. Ward linkage requires Euclidean distance.
- `ClusterVariableName`: Name of the appended cluster column.
- `seed`: Root SOM seed (default 23492L); cross-fit and stability use seed + 2 and seed + 1. Derived seeds are stored in Specification.
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no `map_from`), the grid is chosen from the map alone by `SOM_ScreenGrid()` before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in `ModelInfo_SOM$grid_screen`; review it with `plot()` and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory `Pipeline_SOM_MClust` object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on `data`; pass `ZScoreType = "ZScoreObj"` to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `stability_resamples`: Number of full-pipeline 90% participant subsample refits.
- `stability_progress`: Whether to print stability progress.
- `stability_cores`: Worker count, or `NULL` for the shared memory-aware policy.
- `...`: Additional SOM controls passed to `CreateClusterModel_SOM_MClust()`, including `som_xdim`, `som_ydim`, `som_epochs`, `ZScoreType`, and `Relabel`. Assignment is always hard and node weighting is always uniform. Unknown forwarded argument names error.

**Returns:** A `Pipeline_SOM_Hierarchical` object with the shared SOM outputs, `ModelInfo_Hierarchical`, and `ModelInfo` containing the node dendrogram, candidate fit table, medoids, profiles, silhouette, and cluster sizes. Candidate `MinClusterN` counts nodes; `MinParticipantN` counts people. `cluster_sizes` reports both for the selected cut, including empty nodes. Finalized objects retain `DataWithClusters`, `ModelFit`, and SOM distance diagnostics. Probability fields inherited from the SOM infrastructure are missing because hierarchical clustering has no posterior probabilities.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_SOM_KMeans`

**Purpose:** Fit covariance-aware K-means clusters on a frozen SOM

**Canonical usage**
```r
CreateClusterModel_SOM_KMeans(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  final_k = NULL,
  nstart = 50L,
  covariance_shrinkage = 0.05,
  ClusterVariableName = "Cluster",
  seed = 23492L,
  som_xdim = NULL,
  som_ydim = NULL,
  map_from = NULL,
  grid_screen_args = list(),
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  ...
)
```

**Description:** Fit a self-organizing map (SOM), then group its nodes using K-means on the transformed node profiles.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Character vector of clustering variables.
- `method`: Either `"exploratory"` or `"finalize"`.
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Explicit cluster count in finalize mode.
- `nstart`: Number of K-means random starts; defaults to 50.
- `covariance_shrinkage`: Number from zero to one, default 0.05. Covariance is shrunk toward a spherical matrix with the same average variance. Zero requires positive-definite node covariance.
- `ClusterVariableName`: Name of the appended cluster column.
- `seed`: Root seed, default 23492L. Derived seeds preserve the previous SOM (934521), node-clustering (93421) and cross-fit (934523) streams. The derived stability seed defaults to 934522; all seeds are stored in Specification.
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no `map_from`), the grid is chosen from the map alone by `SOM_ScreenGrid()` before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in `ModelInfo_SOM$grid_screen`; review it with `plot()` and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory `Pipeline_SOM_MClust` object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on `data`; pass `ZScoreType = "ZScoreObj"` to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `stability_resamples`: Number of full-pipeline 90% participant subsample refits.
- `stability_progress`: Whether to print stability progress.
- `stability_cores`: Worker count, or `NULL` for the shared memory-aware policy.
- `...`: SOM preprocessing and map controls passed to `CreateClusterModel_SOM_MClust()`, including `ZScoreType`, `som_xdim`, `som_ydim`, `som_epochs`, and `Relabel`. Assignment is hard and node weighting is uniform; mixture and stability controls in `...` are rejected. Unknown forwarded argument names error.

**Returns:** A `Pipeline_SOM_KMeans` object with `ModelInfo`, `ModelInfo_KMeans`, `ModelInfo_SOM`, `fit_plot`, `Specification`, and `Stability`. Finalized models include `DataWithClusters` and `ModelFit`. `ModelInfo$Whitening` freezes the node mean, raw and regularized covariance, and transforms. `ModelInfo$fit_table` reports whitened-node WSS, silhouette, Calinski-Harabasz, minimum node and participant counts, and size balance. `ModelInfo$centers` and profile figures use original SOM feature units; `kmeans_model$centers` uses whitened coordinates. `cluster_sizes` reports node and participant counts, including empty nodes.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateClusterModel_SOM_MClust`

**Purpose:** Cluster self-organizing map nodes using Gaussian mixtures

**Canonical usage**
```r
CreateClusterModel_SOM_MClust(
  data,
  variables = NULL,
  method = c("exploratory", "finalize"),
  k_range = 2:10,
  models = c(1, 2, 3, 6),
  final_k = NULL,
  final_model = NULL,
  ClusterVariableName = "Cluster",
  ZScoreType = c("Center and Scale", "Center Only", "Scale Only", "ZScoreObj",
    "PreZScored"),
  ZScoreObject = NULL,
  som_xdim = NULL,
  som_ydim = NULL,
  map_from = NULL,
  grid_screen_args = list(),
  som_topo = "hexagonal",
  som_neigh = "gaussian",
  som_epochs = 100L,
  node_weighting = c("uniform", "occupancy"),
  assignment = c("soft", "hard"),
  soft_n_nodes = 3L,
  soft_kernel = c("inverse", "gaussian"),
  soft_bandwidth = NULL,
  boundary_margin_threshold = 0.2,
  boundary_entropy_threshold = 0.6,
  cluster_order = c("model", "size"),
  Relabel = TRUE,
  ZScorePrefix = "Z_",
  ZScoreVars = NULL,
  id_var = NULL,
  model_min_nodes_per_cluster = NULL,
  model_min_nodes_per_variable = 3,
  mixture_min_node_people = 0L,
  min_cluster_prop = 0.05,
  criteria_weights = NULL,
  crossfit_folds = 5L,
  stability_resamples = 0L,
  stability_type = c("subsample", "seed"),
  stability_candidates = c("all", "best_per_k"),
  stability_top_n = NULL,
  stability_fractions = 0.9,
  stability_progress = FALSE,
  stability_cores = NULL,
  seed = 23492L,
  mixture_control = list(),
  structure_control = list()
)
```

**Description:** Fit a self-organizing map (SOM), then group its nodes using a Gaussian mixture model on the node profiles.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the variables to be used in SOM and clustering.
- `variables`: Optional character vector of variable names. If NULL, numeric variables are auto-detected using `SciDataReportR::GetNumVars(df, Ordinal = FALSE)`. In `ZScoreType = "PreZScored"`, this can also be NULL if you supply `ZScoreVars` or if Z-score columns can be auto-detected by prefix.
- `method`: One of `"exploratory"` (default) or `"finalize"`. In `"exploratory"`, a grid of models is fit and AHP chooses the recommended solution. In `"finalize"`, the user must specify `final_k` and `final_model`.
- `k_range`: Integer vector of numbers of clusters/profiles to consider in exploratory mode. Default `2:10`.
- `models`: Case-insensitive Mclust names (EEI, VVI, EEE, VVV) or IDs. Integer vector of model specifications for tidyLPA's mclust backend. Model 1 uses equal variance and zero covariance; model 2 uses varying variance and zero covariance; model 3 uses equal variance and equal covariance; and model 6 uses varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are cluster-specific. Supported values and the default are `c(1, 2, 3, 6)`. Models 4 and 5 require OpenMx and are intentionally unsupported.
- `final_k`: Integer; number of profiles for `method = "finalize"`.
- `final_model`: Case-insensitive Mclust name or integer ID. Integer; model specification for `method = "finalize"` (should be one of `models`).
- `ClusterVariableName`: Name of the cluster column in the output. Defaults to `"Cluster"`. If this column already exists in `df`, it is overwritten (with a message).
- `ZScoreType`: One of: `"Center and Scale"` (default) `"Center Only"` `"Scale Only"` `"ZScoreObj"` (use an existing ZScore object) `"PreZScored"` (use existing Z-score columns in df as-is)
- `ZScoreObject`: Optional ZScoreObj (from `ZScore_CreateObject()` or `ZScore_Project()`) to use when `ZScoreType = "ZScoreObj"`.
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no `map_from`), the grid is chosen from the map alone by `SOM_ScreenGrid()` before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in `ModelInfo_SOM$grid_screen`; review it with `plot()` and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory `Pipeline_SOM_MClust` object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on `data`; pass `ZScoreType = "ZScoreObj"` to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `som_topo`: SOM topology for `kohonen::somgrid()`, default `"hexagonal"`.
- `som_neigh`: SOM neighbourhood function, default `"gaussian"`.
- `som_epochs`: Positive integer batch SOM training epochs, also used for grid screening and stability refits. Default 100.
- `node_weighting`: Whether SOM nodes enter the mixture with equal map-space weight (`"uniform"`, default) or their training participant occupancy (`"occupancy"`). Occupancy weighting supports Models 1--3 only.
- `assignment`: Participant phenotype definition: `"hard"` maps the Mclust class of the best-matching SOM node; `"soft"` sums the Mclust node posterior probabilities across nearby SOM nodes and chooses the largest participant-level probability. Both outputs are always retained; the default `"soft"` controls the canonical `Cluster`.
- `soft_n_nodes`: Number of nearest SOM nodes used by soft projection. Their inverse-squared standardized-feature distances are normalized to proximity weights. Default `3`.
- `soft_kernel`: Soft assignment kernel: inverse squared distance (default) or Gaussian. Inverse is fuzzy k-nearest neighbours over prototypes with fuzzifier 2 (Keller, Gray and Givens, 1985).
- `soft_bandwidth`: Positive Gaussian bandwidth. NULL uses the median training distance to the closest node, with 1 used for a zero median. The resolved bandwidth is stored in Specification$projection and reused by projection; refits resolve their own bandwidth.
- `boundary_margin_threshold`: Minimum difference between the largest and second-largest soft class probabilities before a participant is flagged as a boundary participant. Default `0.20`.
- `boundary_entropy_threshold`: Maximum normalized soft-membership entropy before a participant is flagged as a boundary participant. Default `0.60`. A flag is set if either boundary criterion is met.
- `cluster_order`: How finalized clusters are numbered: `"model"` (default) keeps the mixture's own order, which matches earlier versions; `"size"` renumbers them largest first (by map nodes) so numbering does not depend on the mixture's arbitrary component order. Mixture parameters in `ModelInfo_MClust` keep the mixture's order; `ModelInfo_MClust$cluster_order` maps one to the other.
- `Relabel`: Logical; if TRUE (default), aweSOM plots are relabeled using variable labels from the original `df` (via Hmisc or sjlabelled when available) by stripping the Z-score prefix.
- `ZScorePrefix`: Character prefix used for Z-score columns when `ZScoreType = "PreZScored"`. Default `"Z_"`.
- `ZScoreVars`: Optional character vector of Z-score column names to use when `ZScoreType = "PreZScored"`. If NULL, the function attempts to infer them from `variables` or by detecting columns starting with `ZScorePrefix`.
- `id_var`: Optional character scalar. If provided and present in `df`, this column is carried into `DataWithClusters` for convenience.
- `model_min_nodes_per_cluster`: Optional warning threshold for average SOM nodes per requested cluster. NULL (default) disables this check.
- `model_min_nodes_per_variable`: Positive eligibility threshold in SOM nodes per clustering variable (default 3). A candidate is ineligible when the map has fewer than this many nodes per variable entering the mixture, or fewer nodes than free mixture parameters (over-parameterized).
- `mixture_min_node_people`: Minimum number of training participants a SOM node must hold to enter the node-level mixture fit. Default `0` fits every node. Use `1` to leave empty nodes out, so unoccupied map regions do not count as observations in AIC/BIC. Nodes left out are classified afterwards by the fitted mixture model, so every node still carries a phenotype and posterior probabilities for projection.
- `min_cluster_prop`: Smallest-cluster share used only for Flag_SmallCluster (default 0.05). It never affects eligibility, AHP or recommendation. Five percent can still represent many people in a large sample.
- `criteria_weights`: Composite selection weights. NULL gives equal weights over AIC, BIC and Entropy, adding Reproducibility when stability runs. Accepted criteria are AIC, BIC, Entropy, Reproducibility, Posterior and Boundary. Posterior and Boundary are opt-in; Boundary favors fewer boundary people. Supply a named non-negative vector with positive total, or a square positive reciprocal pairwise matrix with matching criterion row/column names. The matrix's principal eigenvector supplies AHP weights; Saaty's consistency ratio warns above 0.10. Reproducibility requires positive stability_resamples.
- `crossfit_folds`: Balanced distance-calibration folds (default 5). Must be an integer from 2 through the complete training count. Only the returned model is calibrated; candidate, grid-screen and stability fits are excluded. Each fold refits a map with the same grid size, topology and epochs on the remaining people, initialized from those rows only. Held-out distances calibrate NoveltyP, training novelty ranks and no-shift ranges; held-out residuals supply the variable-drift reference. Preprocessing is fitted once on full training data and held fixed within folds. Grid size is not selected again and mixtures are not refitted. NoveltyP is a cross-fitted empirical novelty p-value (conformal-style): projected people use the final full-data map, unlike held-out references. Split-conformal finite-sample validity is not guaranteed; calibration is empirical. See `Cluster_PlotNoveltyCalibration()`.
- `stability_resamples`: Number of 90% participant subsample refits used to assess reproducibility for every successful exploratory candidate. Subsamples are drawn without replacement and reuse the reference model's resolved SOM grid dimensions and the reference SOM seed. Each refit maps the complete reference cohort before scoring participant assignments. Defaults to `0` (disabled); use `30` for an exploratory stability screen.
- `stability_type`: `subsample` (default), `seed`, or both. Seed refits retain every participant, vary SOM and mixture seeds from seed_stability, and keep the grid fixed. With both types, AHP reproducibility is the mean of their two mean ARIs (subsampling uses the primary retained fraction). Stability tables include StabilityType; cluster_recovery_summary holds per-cluster MeanJaccard by type. Only mean ARI is summarized.
- `stability_candidates`: Which candidates receive subsample stability: `"all"` (default) or `"best_per_k"`, the highest-ranked candidate (by the composite index without reproducibility, eligible first) at each number of profiles, so stability can inform the choice of k across the whole range. Candidates without stability keep `NA` reproducibility and are not recommended.
- `stability_top_n`: Optional integer. When supplied, stability is estimated only for the top `stability_top_n` candidates ranked by the composite index without reproducibility (eligible candidates first); the others keep `NA` stability and are not recommended. Use it to screen a large candidate grid, e.g. `stability_top_n = 5`.
- `stability_fractions`: Shares retained in subsample stability refits, drawn without replacement (default 0.90 retains 90% and leaves out 10%). Used only when stability_resamples > 0 and subsample stability is requested; seed-only refits retain all complete people.
- `stability_progress`: Logical; if TRUE, print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. `NULL` uses a conservative estimate based on CPU, refit count, and memory: the smaller of 50% physical RAM and 75% currently available RAM. Explicit values are retained up to the scheduler/CPU limit and warn if their estimated memory exceeds that budget. Each worker holds a refit in memory.
- `seed`: Integer root seed (default 23492L), saved only in Specification$seed. Derived SOM, mixture, cross-fit and stability seeds are stored only in Specification$seeds: seed, seed - 841100, seed + 2, and seed + 1, reduced modulo the largest R integer. map_from retains its saved SOM seed.
- `mixture_control`: Named list of engine overrides: mixture_progress = FALSE, mixture_em_itmax = 1000L, mixture_em_tol = 1e-05, mixture_weighted_starts = 10L, mixture_bootstrap_n = 0L, mixture_timeout_seconds = 120, mixture_drop_zero_sd = TRUE, mixture_zero_sd_tol = 1e-08, skip_model_after_n_failures = 2L, slow_fit_seconds = 120. Unknown or duplicate names error. NULL timeou disables it. mixture_weighted_starts is the number of seeded random starts for occupancy-weighted mixtures; the highest log-likelihood fit is kept. The resolved list is stored in Specification$mixture_control.
- `structure_control`: List controlling the marker-structure reference stored at finalize for `Cluster_Project()`'s structure test and `Cluster_CompareStructure()`: `enabled` (default `TRUE`), `method` (`"spearman"`), `n_splits` (no-shift splits, 200), `probs` (0.95) and `seed`. Stored in `ModelInfo_SOM$ProjectionReference$structure`.

**Returns:** A list of class `"Pipeline_SOM_MClust"` with components: `method`, `vars_used`, `ZScoreType`, `ZScoreObject`, `ZScoreVars`, `ClusterVariableName` `DataWithClusters`: original `df` with canonical cluster, hard/soft assignment, soft membership, and boundary diagnostic columns appended `DataWithClusters$SOM_Distance_CrossFit`: held-out Euclidean distances from independent fold maps. Incomplete rows remain NA. `SOM_Distance_Training` retains in-sample distances. ProjectionReference$selected_reference identifies the training default. ProjectionReference$crossfit contains folds and seed (calibration controls), distances (.row_id, fold, SOM_Distance_CrossFit), residuals (.row_id and Resid_* columns), variable_contribution (including median_sq_residual, the median squared residual per variable), and no_shift_benchmark (Fold, N, ReferenceN, DistanceShift, DistanceDistribution): descriptive fold-versus-remainder diagnostics only, not no-shift ranges. Projection computes size-matched bootstrap ranges without map-training uncertainty. `ModelFit$boundary_summary`: BoundaryReason, N and Share among complete participants. `ModelFit$boundary_threshold_grid` gives Margin, Entropy and BoundaryPct for 15 threshold combinations. BoundaryPct is a 0-1 share, displayed as percent only. The original 15 rows and order are preserved; an absent model-threshold pair is appended once. Defaults 0.20 / 0.60 are review conventions, not estimates. `ModelInfo_SOM$diagnostics`: map_quality (one-row tibble of quantization error, variance captured, topographic error and sparse node counts/shares), u_matrix (NodeID and U), and border_alignment (border/interior mean U, difference and one-sided 999-permutation p-value, conditional on permutations with both border and interior nodes; ValidPermutations reports that count). `ModelInfo_MClust$ahp_sensitivity`: weight schemes, normalized weights, top candidate and rank of the current recommendation. `BoundaryPct` in the fit table is the share of complete boundary participants (0--1). `fit_plot`: the candidate review drawn by `Cluster_PlotFitReview()`: AIC, BIC, entropy and boundary % against k by model family, plus mean ARI across refits when stability is run and the BLRT p-value when bootstraps are requested. The recommendation remains in the table and ineligible candidates are marked. `ModelInfo_SOM`: list with `som_model`, `som_codes`, `som_grid`, `som_grid_info`, `grid_screen` (the `SOM_ScreenGrid()` result when the grid was chosen automatically, otherwise NULL), `training_variable_summary`, `SOMFit` (distance diagnostics, baselines, and per-cluster flags), `plots` (aweSOM plots) `ModelInfo_MClust`: list with `mixture_models`, `fit_table`, `AHP` information, and `diagnostics` for LPA warnings, failures, runtimes, and preprocessing `Stability`: subsample replicate, cluster recovery, and summary tables when `stability_resamples > 0` `ModelFit`: list with `node` (one row per SOM node: its prototype, Mclust posterior probabilities `NodeProb_*`, `Cluster`, `NodeN` training participants, and `Flag_BorderNode`, TRUE when a neighbouring node on the map belongs to another cluster), and probability plots. Person-level mapping and probabilities are in DataWithClusters. `SOM_PlotMap()` draws the node table on the map.

**See also:** `Cluster_Project()`, `Cluster_CompareModels()`, `Cluster_CompareMethodStability()`

## `CreateFeatureEvidenceObj`

**Purpose:** Compare results for the same features across analyses

**Canonical usage**
```r
CreateFeatureEvidenceObj(
  primary = NULL,
  sensitivity = list(),
  gsea = NULL,
  ora = NULL,
  signatures = list(),
  modules = NULL,
  scores = NULL,
  importance = NULL,
  membership = NULL,
  variables = NULL,
  codebook = NULL,
  tiers = NULL,
  cutoff = 0.05,
  plot_n = 20
)
```

**Description:** Combine regression results with pathway, module and signature membership in one table. Use this to see which features appear in several analyses and whether the direction of association changes in a sensitivity analysis.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `primary`: A regression result or its `Results` table. Select one outcome and contrast, with one row per feature. Supply `Variable` or `Predictor`, `Estimate` for comparisons, and `FDR` or `PValueFDR` to flag associations.
- `sensitivity`: Named list of results in the same format as `primary`.
- `gsea, ora`: Results from `FeatureSet_AnalyzeGSEA()` or `FeatureSet_AnalyzeORA()`.
- `signatures`: Named list of FeatureSet_AnnotateSignatures results.
- `modules`: Optional module enrichment result or assignment table.
- `scores`: Optional long Variable, Term, Estimate and optional FDR table for pathway score associations, one row per supporting membership.
- `importance`: Optional uniquely named numeric feature importance.
- `membership`: A data frame with one row per feature and term. Include `Variable` (the feature ID), `Term` (for example, a pathway name) and `Type` (for example, "Pathway"). Use `Source` to identify the collection. A feature belonging to two pathways should have two rows here and one row in each regression table.
- `variables`: Optional measured universe. Extra IDs are audited.
- `codebook`: Optional variable labels.
- `tiers`: Optional function returning one tier per evidence row.
- `cutoff`: Significance threshold for primary adjusted probabilities.
- `plot_n`: Maximum features to display, ordered by number of linked terms.

**Returns:** A list with one row per feature in `EvidenceTable`. Use `Membership` for individual links and `Summary` for counts. In `Agreement`, TRUE means the estimates are on the same side of the reference value or both equal it. Check `Comparable` before interpreting agreement. `Diagnostics` lists unmatched features, missing primary results, duplicate links and conflicts. The list also includes `Network`, `Plots` and `Metadata`.

**See also:** `PlotFeatureEvidence()`, `FeatureSet_AnnotateSignatures()`, `MakeUnivariateRegressionTable()`

## `CreateProjectFolders`

**Purpose:** Create Project Folder Structure

**Canonical usage**
```r
CreateProjectFolders(base_path = ".")
```

**Description:** Create a project folder structure with the following directories: Data/ Raw/ Clean/ Scripts/ Reports/

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `base_path`: A character string specifying the base directory where the folders should be created. Defaults to the current working directory.

**Returns:** A message indicating that the project structure has been created successfully.

**See also:** `use_GetStartedScript()`, `use_EDATemplate()`, `KeepEnv()`

## `CreateStatisticsTable`

**Purpose:** Create Statistics Table

**Canonical usage**
```r
CreateStatisticsTable(
  data,
  TargetVar,
  alternative = c("two.sided", "greater", "less"),
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  continuity_correction = FALSE
)
```

**Description:** Generate a table of statistics including means, standard deviations, counts, and p-values.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the variables of interest.
- `TargetVar`: The target variable for which statistics will be calculated.
- `alternative`: Hypothesis alternative for two-group tests. `"greater"` tests whether the second target-factor level is greater than the first.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `TreatOrdinalAs`: Compare ordered measurements as groups or use `"Continuous"` for their level ranks.
- `continuity_correction`: Apply Yates' correction to two-by-two chi-squared p-values (default `FALSE`). This does not affect Cramer's V or Fisher's exact test. Use the same setting when comparing functions.

**Returns:** An HTML table. Use verb$Results for unrounded statistics and verb$Metadata for the analysis settings. The highlighted p-values use `PVar` and `Pthresh`. Only the main row of each variable has a p-value.

**See also:** `CreateSummaryTable()`, `MakeTable1()`, `MakeComparisonTable()`

## `CreateSummaryTable`

**Purpose:** Create Summary Table

**Canonical usage**
```r
CreateSummaryTable(
  data,
  variables = NULL,
  digits = 2,
  Relabel = TRUE,
  Ordinal = NULL,
  TreatOrdinalAs = "Continuous",
  ScrollBoxHeight = "700px",
  Output = c("html", "data"),
  SkewnessThreshold = 10,
  KurtosisThreshold = 10,
  max_missing = 0.3
)
```

**Description:** Summarize numeric variables and flag potential problems with missingness or distribution shape. Use the default HTML table in a report or set `Output = "data"` to filter the statistics and flags in R.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataset containing the variables of interest.
- `variables`: A character vector specifying the variables for which summary statistics will be calculated.
- `digits`: Number of decimal places to round the summary statistics.
- `Relabel`: Logical, indicating whether to use variable labels as column headers.
- `Ordinal`: TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered factors.
- `TreatOrdinalAs`: How ordinal variables are handled. This numeric descriptive table accepts `"Continuous"` or `"Exclude"`.
- `ScrollBoxHeight`: Height of the scroll box for displaying the table.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `numdecimals`: Deprecated (since 19.15.0). Use `digits` instead.
- `Output`: Return a formatted HTML table (`"html"`) or a plain data frame (`"data"`).
- `SkewnessThreshold, KurtosisThreshold`: Absolute values above these thresholds are flagged. Kurtosis is excess kurtosis from `summarytools::descr()`, with 0 as the normal reference.
- `MissingThreshold`: Deprecated. Use `max_missing` (proportion missing). The old value is the percentage valid.
- `max_missing`: Flag a variable when the proportion missing exceeds this value. For example, 0.30 flags more than 30% missing. Rounding does not affect the flag.

**Returns:** A formatted HTML table, or a base data frame with one row per variable, rounded statistics, display labels, and logical diagnostic flags.

**See also:** `CreateStatisticsTable()`, `MakeTable1()`, `MakeComparisonTable()`, `PlotCategoricalDistributions()`

## `Dataset_Compare`

**Purpose:** Compare two versions of a dataset

**Canonical usage**
```r
Dataset_Compare(
  OldData,
  NewData,
  keys,
  interactive = FALSE,
  top_n = 10,
  return_plots = TRUE
)
```

**Description:** Compare two datasets by one or more keys. Review added and removed records and variables, then check individual values. Each changed value has its own row.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `OldData`: A data frame representing the earlier dataset version.
- `NewData`: A data frame representing the newer dataset version.
- `keys`: Character vector of key variables used to align records across the two datasets. Multiple keys are supported, such as `c("study_id", "TimePoint")`.
- `Keys`: Deprecated (since 19.15.0). Use `keys` instead.
- `interactive`: Set to TRUE for Plotly hover details, including sample keys and changed values. The default returns ggplot figures. Review the hover content before sharing a report.
- `top_n`: Maximum number of variables in the ranked table and plots, and number of examples in hover text. Defaults to 10.
- `return_plots`: Set to FALSE to skip figure creation for batch comparisons.

**Returns:** A list with dataset comparison results, including: PlotsFive figures named Checks, SummaryMetrics, StructureChanges, VariableChanges and TopChangedVariables. NULL if return_plots is FALSE. SummaryTextA plain-text summary of the dataset comparison. SummaryOne-row tibble with core comparison metrics. FingerprintTibble comparing rows, columns, and unique key combinations. KeyTypesTibble showing key variable classes before coercion. ChecksTibble summarizing comparison checks and pass/warning/fail status. StructureChangesTibble of variables added to or removed from NewData, using normalized variable names. AddedVariablesTibble of variables present in NewData but not OldData, using normalized variable names. RemovedVariablesTibble of variables present in OldData but not NewData, using normalized variable names. AddedRecordsTibble of key combinations present in NewData but not OldData. RemovedRecordsTibble of key combinations present in OldData but not NewData. DuplicateKeysList containing duplicated key rows from OldData and NewData. ComparisonKeysList describing matching keys, compared keys, and keys excluded from cell comparison due to duplicate key combinations. NameRepairAuditTibble describing variables whose raw names differ after removing tibble-style `...number` suffixes. ComparisonVariableMapTibble mapping normalized variable names to the raw OldData and NewData names used for cell-level comparison. ClassAuditTibble comparing variable classes for common non-key variables. ModifiedValuesLong-format tibble of cell-level value changes. VariableChangeSummaryTibble summarizing changes by variable. TopChangedVariablesTop changed variables by number of modified values. SuspiciousChangesTibble of high-change-rate or class-change variables.

**See also:** `Dataset_ExploreComparison()`

## `Dataset_ExploreComparison`

**Purpose:** Explore dataset comparison results interactively

**Canonical usage**
```r
Dataset_ExploreComparison(
  CompareObj,
  title = "Dataset comparison explorer",
  top_n = 10
)
```

**Description:** Create an interactive HTML dashboard from a `Dataset_Compare()` result object. Review dataset changes using summary cards, a traffic-light checks table, and an expandable variable-change explorer that shows side-by-side old and new values for modified cells.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `CompareObj`: A list returned by `Dataset_Compare()`.
- `title`: Character title shown at the top of the dashboard. Default is `"Dataset comparison explorer"`.
- `top_n`: Integer number of example variables or records to show in previews and expanded sections. Default is `10`.
- `TopN`: Deprecated. Use `top_n`.
- `Title`: Deprecated. Use `title`.

**Returns:** An `htmltools::tagList()` object containing an interactive dashboard.

**See also:** `Dataset_Compare()`

## `DiagnosticLR_CreateTable`

**Purpose:** Calculate diagnostic likelihood ratios

**Canonical usage**
```r
DiagnosticLR_CreateTable(
  data,
  outcome_vars,
  predictor_vars,
  positive_level = NULL,
  predictor_positive_level = NULL,
  stratify_by = NULL,
  confidence_level = 0.95,
  continuity_correction = NULL,
  Relabel = TRUE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Calculates diagnostic likelihood ratios for categorical diagnostic results and binary outcomes. A likelihood ratio is the probability of a result among outcome-positive participants divided by its probability among outcome-negative participants; this is a diagnostic accuracy measure, not a nested-model test.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `outcome_vars`: Character vector of binary outcome variable names.
- `predictor_vars`: Character vector of categorical or binary diagnostic predictor names.
- `positive_level`: Optional outcome-positive level specification: `NULL`, one level for all outcomes, or a named vector keyed by outcome variable. Unspecified variables use their second observed level in factor order or sorted order for other inputs.
- `predictor_positive_level`: Optional positive-result specification for binary predictors: `NULL`, one level for all predictors, or a named vector.
- `stratify_by`: Optional character vector of variables defining strata.
- `confidence_level`: Confidence level for log-scale LR confidence intervals.
- `continuity_correction`: Optional positive value added to all four calculation cells only if a zero cell occurs. `NULL` preserves zero and infinite estimates.
- `Relabel`: Logical; use attached variable labels when available.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.

**Returns:** A list containing `Results`, `BinarySummary`, compact and expanded `gt` tables (`FormattedTable`, `LargeTable`, `BinaryFormattedTable`, and `BinaryLargeTable`), and `Metadata`.

**See also:** `DiagnosticLR_PlotHeatmap()` for matrix views and `DiagnosticLR_PlotForest()` for estimate-and-interval views.

## `DiagnosticLR_PlotForest`

**Purpose:** Plot diagnostic likelihood ratios as a forest plot

**Canonical usage**
```r
DiagnosticLR_PlotForest(
  x,
  result = c("all", "positive", "negative"),
  predictor_order = c("original", "alphabetical", "strength"),
  outcome_order = c("original", "alphabetical", "strength"),
  facet_by = c("outcome", "predictor"),
  facet_strata = TRUE,
  limits = NULL,
  p_size = 2
)
```

**Description:** Visualizes likelihood ratios calculated by `DiagnosticLR_CreateTable()` without recalculating diagnostic statistics. Each point is a diagnostic test result and its horizontal interval is the likelihood-ratio confidence interval. The logarithmic scale makes reciprocal likelihood ratios equally distant from the neutral value of one.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: An object returned by `DiagnosticLR_CreateTable()`, or a tidy data frame compatible with its `Results` element.
- `result`: Diagnostic result levels to display: `"all"`, `"positive"`, or `"negative"`. Positive and negative selections require the result object.
- `predictor_order`: Predictor ordering: `"original"`, `"alphabetical"`, or `"strength"`. Strength orders predictors by their largest finite absolute log2 likelihood ratio.
- `outcome_order`: Outcome ordering with the same choices.
- `facet_by`: Plot panels by `"outcome"` (the default) or `"predictor"`.
- `facet_strata`: Logical; add strata as facet row groups when present.
- `limits`: Optional numeric vector of two positive, increasing likelihood ratio limits. By default, limits are chosen from finite estimates and confidence intervals while always including one.
- `p_size`: Numeric point size.

**Returns:** A ggplot object. Its `DiagnosticLRForestData`, `DiagnosticLRForestLimits`, and `DiagnosticLRForestFacetBy` attributes retain the prepared data and resolved plotting settings.

**See also:** `DiagnosticLR_CreateTable()` to calculate diagnostic LRs, and `DiagnosticLR_PlotHeatmap()` for matrix and count-matrix views.

## `DiagnosticLR_PlotHeatmap`

**Purpose:** Plot a diagnostic likelihood-ratio heatmap

**Canonical usage**
```r
DiagnosticLR_PlotHeatmap(
  x,
  result = c("all", "positive", "negative"),
  predictor_order = c("original", "alphabetical", "strength", "cluster"),
  outcome_order = c("original", "alphabetical", "strength", "cluster"),
  orientation = c("auto", "predictors_rows", "outcomes_rows"),
  show_values = "auto",
  show_ci_marker = TRUE,
  facet_strata = TRUE,
  cap = NULL,
  na_color = "grey90",
  multi_outcome = c("auto", "combined", "split")
)
```

**Description:** Visualizes results created by `DiagnosticLR_CreateTable()` without recomputing statistics. Tile fill is log2(LR), so reciprocal evidence is equally distant from LR 1. Multi-outcome input can return a compact screening overview alongside outcome-specific diagnostic panels.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: An object returned by `DiagnosticLR_CreateTable()`, or a tidy data frame compatible with its `Results` element.
- `result`: Diagnostic result levels to display: `"all"`, `"positive"`, or `"negative"`. Positive and negative selections require the result object.
- `predictor_order`: Predictor ordering: `"original"`, `"alphabetical"`, `"strength"`, or `"cluster"`.
- `outcome_order`: Outcome ordering with the same choices.
- `orientation`: Tile orientation: `"auto"`, `"predictors_rows"`, or `"outcomes_rows"`.
- `show_values`: `"auto"`, `TRUE`, or `FALSE`; auto labels at most 150 tiles.
- `show_ci_marker`: Logical; append `*` when the unadjusted LR CI excludes 1.
- `facet_strata`: Logical; facet separate diagnostic strata when present.
- `cap`: Optional positive maximum absolute log2(LR) for color scaling.
- `na_color`: Fill color for unavailable LR values.
- `multi_outcome`: Multi-outcome display: `"auto"` returns a split overview/panel list for multiple outcomes, `"combined"` returns one all-results matrix, and `"split"` always returns the linked plot list.

**Returns:** A named list. Single-outcome and combined displays contain `DiagnosticLR`, `DiagnosticMatrices`, `DiagnosticLRData`, and `DiagnosticMatrixData`. Split multi-outcome displays contain `Overview`, `ByOutcome`, `DiagnosticMatrices`, and their corresponding tidy data.

**See also:** `DiagnosticLR_CreateTable()` to calculate displayed LRs.

## `DifferentialAbundance_Analyze`

**Purpose:** Analyze differential feature abundance with moderated statistics

**Canonical usage**
```r
DifferentialAbundance_Analyze(
  data,
  variables,
  predictor_var,
  covariates = NULL,
  contrasts = NULL,
  reference = NULL,
  block_var = NULL,
  trend = FALSE,
  robust = FALSE,
  adjust_method = "BH",
  alpha = 0.05,
  min_samples = 3,
  feature_label = "feature",
  TreatOrdinalAs = "Categorical"
)

\method{plot}{feature_differential_abundance}(
  x,
  contrast = NULL,
  significance_metric = c("FDR", "PValue"),
  alpha = NULL,
  min_effect = 0,
  label_top_n = 10,
  label_by = "Variable",
  ...
)
```

**Description:** Fits one linear model per feature with `limma` and moderates the feature-wise variances by empirical Bayes, which stabilizes inference in small samples. Feature abundance is the response: `feature ~ predictor + covariates`. This is the feature-neutral engine shared by the omics packages (proteins, metabolites, and similar wide feature matrices).

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A wide data frame with samples in rows, containing the feature columns, the predictor, and optional covariates. Abundances should be on a log (or otherwise approximately normal) scale.
- `variables`: Character vector of numeric feature columns. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `predictor_var`: Character. Group column (character, factor, or logical) or a numeric column. Groups are compared pairwise; a numeric predictor gives the change in abundance per unit.
- `covariates`: Optional character vector of adjustment columns.
- `contrasts`: Optional group comparisons, as a list of length-two character vectors `c(numerator, denominator)`; for example `list(c("Case", "Control"))` estimates Case minus Control. Defaults to every other group versus `reference`. Ignored for a numeric predictor.
- `reference`: Reference group for the default contrasts. Defaults to the first factor level.
- `block_var`: Optional column identifying repeated or paired samples from the same participant. The within-participant correlation is estimated with `limma::duplicateCorrelation()` (requires the `statmod` package).
- `trend`: Logical. Allow the prior variance to depend on mean abundance (`limma::eBayes(trend = TRUE)`).
- `robust`: Logical. Make the variance moderation robust to outlier features (`limma::eBayes(robust = TRUE)`).
- `adjust_method`: P-value adjustment method, applied across features within each contrast.
- `alpha`: Significance threshold. Defaults to the value used in the analysis.
- `min_samples`: Minimum non-missing samples required to test a feature.
- `feature_label`: Singular noun used in the methods text and plot labels, such as `"protein"` or `"metabolite"`.
- `TreatOrdinalAs`: Use ordered levels as groups for the predictor by default. Use `"Continuous"` to analyze their ranks (1, 2, 3, ...).
- `x`: A `feature_differential_abundance` object, as returned by `DifferentialAbundance_Analyze()` or one of its omics wrappers.
- `contrast`: Contrast to plot. Defaults to the first.
- `significance_metric`: Metric used for coloring and the threshold line: `"FDR"` (default) or `"PValue"`. The y-axis always shows the P-value.
- `min_effect`: Optional minimum absolute effect for a feature to be colored as significant.
- `label_top_n`: Number of most significant features to label.
- `label_by`: Column of the results used for labels. Defaults to `"Variable"`.
- `...`: Reserved for the plot method.

**Returns:** A `feature_differential_abundance` object with: `ResultsTable`One row per contrast and feature: `Contrast`, `Variable`, `Effect`/`Estimate` (difference in mean abundance, or slope), `EffectType`, `ConfLow`, `ConfHigh`, `StdError`, `TStatistic`, `PValue`, `FDR`, `AveAbundance`, `N`, `Significant`, `FDRSignificant`, and `Direction`. `Plot`Volcano plot for the first contrast. `Plots`Named list of ggplot volcano plots, one per contrast. Height uses the raw p-value. Color uses FDR by default. `SampleAudit`Samples supplied, dropped for an incomplete design, and analyzed. `ExcludedFeatures`Features not tested, with the reason. `Design`, `Fit`The design matrix and the `limma` fit. `Metadata`Settings used, contrast names, group sizes, the within-block correlation, and a `Methods` sentence.

**See also:** `PlotVolcanoEffects()`

## `FeatureSet_AnalyzeGSEA`

**Purpose:** Gene set enrichment analysis (GSEA) of ranked features

**Canonical usage**
```r
FeatureSet_AnalyzeGSEA(
  collections,
  ranks,
  feature_var = "Variable",
  score_var = "Estimate",
  unit = c("assay", "identifier"),
  universe = NULL,
  duplicate_method = c("error", "max_abs", "mean", "median", "first"),
  min_size = 10,
  max_size = 500,
  algorithm = c("auto", "simple", "multilevel"),
  n_perm = 10000,
  score_type = c("auto", "std", "pos", "neg"),
  gsea_param = 1,
  eps = 1e-10,
  seed = 23492,
  BPPARAM = NULL,
  by_source = FALSE,
  adjustment = c("source", "pooled"),
  method = "BH",
  cutoff = 0.05,
  sensitivity_size = NULL,
  collapse = FALSE,
  overlap = "significant",
  overlap_members = c("tested", "input", "leading"),
  top_n = 15,
  combined = FALSE,
  curves = NULL,
  codebook = NULL,
  size_thresholds = c(5, 10, 15)
)
```

**Description:** Perform gene set enrichment analysis (GSEA) using a ranked list of genes, proteins, metabolites or other measurements and a collection of feature sets.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `collections`: Named character sets, long FeatureSet and Variable data, or list with FeatureSets and optional Coverage (FeatureSet, Source, Term).
- `ranks`: Named numeric statistics, data frame or list with Results.
- `feature_var, score_var`: Columns in tabular rankings.
- `unit`: Analysis unit recorded for provenance.
- `universe`: Optional explicit measured, tested or mapped IDs. Defaults to all finite scores.
- `duplicate_method`: Handling repeated ranking keys.
- `min_size, max_size`: Inclusive set size limits after restriction.
- `algorithm`: fgsea backend.
- `n_perm`: Simple permutation count.
- `score_type`: Automatic uses positive for nonnegative scores, standard otherwise.
- `gsea_param, eps`: Rank weight and multilevel precision.
- `seed`: Local seed, or NULL for caller-controlled random state.
- `BPPARAM`: Optional BiocParallel backend. Defaults to serial.
- `by_source`: Run fgsea separately per source before adjustment.
- `adjustment`: Adjust within source or across all tests.
- `method`: Method for AdjustedPValue and significance filtering. FDR columns always use BH.
- `cutoff`: Discovery threshold.
- `sensitivity_size`: Re-adjust retained tests at this minimum size without refitting. NULL skips adjustment, returns a zero-row Sensitivity table with the Results schema and omits SensitivityFDR. Use 15 for the previous default.
- `collapse`: Optionally collapse significant sets within each source.
- `overlap`: Significant, all, top, explicit keys or NULL to omit.
- `overlap_members`: Tested, original input or leading-edge memberships.
- `top_n`: Display limit per collection.
- `combined`: Combine collection panels.
- `curves`: Keys to display with fgsea enrichment curves.
- `codebook`: Optional Variable and Label data.
- `size_thresholds`: Positive integer cutoffs for logical Meets columns based on distinct tested members (background for ORA, ranked universe for GSEA), including coverage. Duplicates retain first occurrence. NULL disables flags. Metadata$SizeThresholds records the cutoffs. Flags never change the testing family.
- `nperm`: Deprecated. Use `n_perm`.

**Returns:** `Results` contains one row per tested set. `FDR` uses the Benjamini-Hochberg adjustment. `AdjustedPValue` uses `method` and determines which sets appear in `Significant`. `LeadingEdge` lists the features that contribute to the enrichment score. `Coverage` includes sets that did not meet the size criteria.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/FeatureSetInterpretation.htmlSee full example `FeatureSet_AnalyzeORA()`, `FeatureSet_FormatLeadingEdgeMembers()`

## `FeatureSet_AnalyzeORA`

**Purpose:** Test overrepresentation of selected feature groups

**Canonical usage**
```r
FeatureSet_AnalyzeORA(
  collections,
  selected,
  background,
  min_size = 1,
  max_size = Inf,
  min_hits = 1,
  adjustment = c("group_source", "group", "source", "pooled"),
  method = "BH",
  cutoff = 0.05,
  outside = c("error", "drop"),
  exact = FALSE,
  overlap = "significant",
  overlap_members = c("tested", "input", "contributors"),
  top_n = 15,
  combined = FALSE,
  codebook = NULL,
  size_thresholds = c(5, 10, 15)
)
```

**Description:** Test whether a selected list contains more members of a feature set than expected given the features available for selection. Use the full list of tested features as the background. For a ranked list, use `FeatureSet_AnalyzeGSEA()`.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `collections`: Named character sets, long FeatureSet and Variable data, or list with FeatureSets and optional Coverage (FeatureSet, Source, Term).
- `selected`: Feature vector, named group list, or Group and Variable data frame.
- `background`: Explicit universe in the same identifier space.
- `min_size, max_size`: Inclusive set size limits after restriction.
- `min_hits`: Minimum hits to report a discovery.
- `adjustment`: Adjustment by group and source, group, source, or all tests.
- `method`: Method for AdjustedPValue and significance filtering. FDR columns always use BH.
- `cutoff`: Discovery threshold.
- `outside`: Error on or audit and discard selected IDs outside the universe.
- `exact`: Use slower one-sided Fisher tests with confidence intervals.
- `overlap`: Significant, all, top, explicit keys or NULL to omit.
- `overlap_members`: Use tested, input or contributing members.
- `top_n`: Display limit per collection.
- `combined`: Combine collection panels.
- `codebook`: Optional Variable and Label data.
- `size_thresholds`: Positive integer cutoffs for logical Meets columns based on distinct tested members (background for ORA, ranked universe for GSEA), including coverage. Duplicates retain first occurrence. NULL disables flags. Metadata$SizeThresholds records the cutoffs. Flags never change the testing family.

**Returns:** verb$Results includes eligible sets, including those with zero hits. `FDR` uses BH within the selected family and `GlobalFDR` uses BH across all tests. `AdjustedPValue` and `GlobalAdjustedPValue` use `method`. verb$Significant requires `AdjustedPValue < cutoff` and at least `min_hits`. Check verb$Coverage, verb$ExcludedSets and verb$Contributors to see which features contributed.

**See also:** `FeatureSet_AnalyzeGSEA()`, `FeatureSet_FormatLeadingEdgeMembers()`, `FeatureSet_AnnotateSignatures()`, `PCA_CreateObject()`

## `FeatureSet_AnalyzeOutcomes`

**Purpose:** Compare feature-set results across outcomes and adjustment models

**Canonical usage**
```r
FeatureSet_AnalyzeOutcomes(
  data,
  outcome_vars = NULL,
  predictor_vars = NULL,
  models = list(Unadjusted = NULL),
  analysis = c("scores", "GSEA", "ORA"),
  collections = NULL,
  score_var = "Estimate",
  selection_var = "FDR",
  threshold = 0.05,
  codebook = NULL,
  ...
)
```

**Description:** Fit numeric score predictors against continuous or binary outcomes, or run enrichment from previously fitted feature models, one outcome per table. Keep distinct scales in separate panels. Ranking and selection must use explicitly chosen statistics from a single outcome and contrast.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Combined score and outcome data, or named list of feature results for enrichment.
- `outcome_vars, predictor_vars`: Outcomes and numeric scores for regression.
- `models`: Named covariate lists for primary and sensitivity fits.
- `analysis`: Regression on scores, ranked enrichment or overrepresentation.
- `collections`: Feature sets for enrichment.
- `score_var, selection_var, threshold`: Ranking statistic or selection probability and cutoff.
- `codebook`: Optional Variable and Label data.
- `...`: Additional settings passed to the selected shared analysis.

**Returns:** Results, Models, Matrices and Plots. Adjustment is internal to each model.

**See also:** `FeatureSet_CreateScoreObject()`, `FeatureSet_ProjectScores()`

## `FeatureSet_AnnotateSignatures`

**Purpose:** Interpret component and latent factor loadings

**Canonical usage**
```r
FeatureSet_AnnotateSignatures(
  object,
  collections = NULL,
  top_n = 10,
  selection = c("absolute", "per_sign"),
  direction = c("separate", "combined", "both"),
  min_loading = 0,
  min_contribution = 0,
  details = NULL,
  codebook = NULL,
  ranked = FALSE,
  gsea_args = list(),
  ...
)
```

**Description:** Signs depend on fitted orientation. Contribution is the share of squared loading magnitude within a column, not explained variance. Ranked tests use all finite loadings and adjust separately per component.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: PCA or PEER fit with LoadingTable and Scores, a named matrix, or data frame with Variable and numeric columns.
- `collections`: Optional named sets for exploratory enrichment.
- `top_n`: Maximum loadings per component or per sign. Inf retains all.
- `selection`: Select largest absolute weights overall or by sign.
- `direction`: Test separate signs, combined, or both.
- `min_loading, min_contribution`: Inclusive absolute loading and contribution limits.
- `details`: Optional unique feature metadata keyed by Variable, including Effect for association plots, Module and Hub if available.
- `codebook`: Optional Variable and Label data.
- `ranked`: Also run GSEA for all loading vectors.
- `gsea_args`: Named settings for FeatureSet_AnalyzeGSEA.
- `...`: Additional FeatureSet_AnalyzeORA settings.

**Returns:** AllLoadings, selected Loadings, Groups, Enrichment, Ranked, SuggestedLabels, ExplainedVariance when supplied and Plots.

**See also:** `CreateFeatureEvidenceObj()`, `PlotFeatureEvidence()`, `PCA_CreateObject()`, `FeatureSet_AnalyzeORA()`

## `FeatureSet_CreateScoreObject`

**Purpose:** Fit participant feature-set scores

**Canonical usage**
```r
FeatureSet_CreateScoreObject(
  data,
  feature_sets,
  id_var = NULL,
  methods = "mean_z",
  min_features = 2L,
  min_coverage = 0,
  min_observed = 0.8,
  max_missing = 1,
  MissingDataStrategy = c("available", "complete", "impute"),
  ImputeMethod = c("median", "mean"),
  codebook = NULL,
  reference = NULL,
  variables = NULL,
  alpha = 0.25,
  normalize = FALSE,
  plot_sets = NULL,
  batch_size = NULL,
  method_strategies = NULL,
  exploratory = FALSE,
  ReturnCombinedData = TRUE
)
```

**Description:** Calculate a score for each participant and feature set. Save the fitted object to score another cohort using the same features and training parameters.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Training measurements in participant rows.
- `feature_sets`: Named character lists, long FeatureSet and Variable columns, mapped FeatureSets, GSEA leading edges, ORA contributors, signature Groups or WGCNA modules. For outcome-selected scores, supply the original variables panel and validate on independent data.
- `id_var`: Optional unique participant key.
- `methods`: One or more of mean_z, pca and ssgsea.
- `min_features`: Minimum eligible count.
- `min_coverage, min_observed, max_missing`: Minimum eligible/reference, minimum observed/eligible and maximum training feature missing fraction.
- `MissingDataStrategy`: Available means average observed z scores. PCA needs complete set rows and ssGSEA needs complete panel rows unless imputed. Complete also restricts mean scoring and scaling to complete set rows.
- `ImputeMethod`: Training median or mean before standardization.
- `codebook`: Optional Variable and Label columns for features and sets.
- `reference`: Named complete memberships or named sizes for coverage only.
- `variables`: Eligible candidate panel including ssGSEA background. Defaults to the union of requested members. Never include clinical metadata. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `alpha, normalize`: GSVA rank exponent and range normalization. Ranks use supplied measurements (including any prior transformation), without z scaling. GSVA averages ties. A targeted panel changes the rank background. Range normalization depends on the cohort and sets and prevents independent projection.
- `plot_sets`: Sets for detailed plots (first ten by default).
- `batch_size`: Optional positive integer limiting sets per fit. All batches share the panel. Normalized ssGSEA requires a single batch.
- `method_strategies`: Optional named overrides for methods, using available, complete or impute.
- `exploratory`: Flag outcome-selected sets in metadata. Automatically enabled for enrichment inputs.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Excluded rows retain NA scores. Existing columns are preserved. New names receive suffixes such as verb_2 on conflict. See `ScoreNames` for the final names. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.

**Returns:** A fitted list with Scores, CombinedData, Codebook, Membership, Coverage, ParticipantCoverage, exclusions, PCA summaries, MethodAgreement, Preprocessing, Metadata and Plots. PCA points toward positive summed loadings. Near cancellation uses the largest absolute loading as positive. Mixed signs merit inspection.

**See also:** `FeatureSet_AnalyzeOutcomes()`, `FeatureSet_ProjectScores()`

## `FeatureSet_FormatLeadingEdgeMembers`

**Purpose:** Format leading-edge member identifiers

**Canonical usage**
```r
FeatureSet_FormatLeadingEdgeMembers(members)
```

**Description:** Combine the unique feature identifiers from a GSEA leading edge into a single string for a results table.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `members`: List of character vectors, one per pathway.

**Returns:** Unique identifiers in input order separated by semicolons.

**See also:** `FeatureSet_AnalyzeGSEA()`, `FeatureSet_AnalyzeORA()`

## `FeatureSet_ProjectScores`

**Purpose:** Apply fitted feature-set transformations without refitting

**Canonical usage**
```r
FeatureSet_ProjectScores(object, data, ReturnCombinedData = TRUE)
```

**Description:** Apply the feature sets and scoring parameters from `FeatureSet_CreateScoreObject()` to a new cohort. Check coverage before comparing scores across cohorts.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: Object from `FeatureSet_CreateScoreObject()`.
- `data`: New participant rows with training feature names.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Projections use the fitted score names. Excluded rows retain NA scores. If a column already exists, the score gets a suffix such as verb_2. See `ScoreNames`. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.

**Returns:** Updated scoring object with new scores and coverage.

**See also:** `FeatureSet_AnalyzeOutcomes()`, `FeatureSet_CreateScoreObject()`

## `FitLongitudinalMixedModels`

**Purpose:** Fit longitudinal linear mixed-effects models

**Canonical usage**
```r
FitLongitudinalMixedModels(
  data,
  participant_id,
  draw_id,
  time_var,
  profile = c("wide", "long"),
  feature_vars = NULL,
  feature_var = NULL,
  value_var = NULL,
  group_var = NULL,
  covariates = NULL,
  assay_status = NULL,
  unassayed_status = "not_assayed",
  codebook = NULL,
  min_participants = 5,
  min_measurements = 8,
  adjust_method = "BH",
  reml = NULL,
  term_test = NULL
)
```

**Description:** Fit one linear mixed-effects model per measurement using `lmerTest::lmer()`. Each participant has a random intercept. With a group variable, the time-by-group interaction tests whether the average slopes differ by group. Time is numeric. The model does not include random slopes. Wide data use REML and coefficient t-tests by default. Long data use maximum likelihood and Type III F-tests. P-values are adjusted across features separately for each term.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Input data frame, either one row per draw (wide) or one row per draw and feature (long). Ordered measurements use level ranks (1, 2, 3, ...).
- `participant_id, draw_id, time_var`: Names of participant, draw, and time columns.
- `profile`: `"wide"` uses one row per participant and draw, with one column per feature. The defaults are REML and coefficient t-tests. `"long"` uses one row per participant, draw and feature. The defaults are maximum likelihood and Type III F-tests. Specify `reml` and `term_test` explicitly when comparing profiles.
- `feature_vars`: Numeric feature columns, required for `"wide"`.
- `feature_var, value_var`: Feature identifier and value columns, required for `"long"`.
- `group_var`: Optional categorical group variable for time-by-group interaction.
- `covariates`: Optional fixed-effect covariate column names.
- `assay_status`: Optional long-format assay-status column.
- `unassayed_status`: Status identifying unassayed measurements.
- `codebook`: Optional data frame with `Variable` and `Label` columns.
- `min_participants, min_measurements`: Minimum observed coverage.
- `adjust_method`: Method for AdjustedPValue within each term. FDR always uses BH.
- `reml`: Optional override for REML; `NULL` uses the profile default.
- `term_test`: Optional `"coefficient"` or `"type3"` override; `NULL` uses the profile default. Overrides may not reproduce the source package.

**Returns:** Review verb$Coverage for observed measurements, verb$Results$N for the fitted sample size and verb$Failures for skipped features. verb$Results includes model terms, test results and fit notes. BH adjustment is separate for each term across features. verb$Models, verb$ModelData and verb$Metadata retain the fits, long data and settings.

**See also:** `PlotFeatureTrajectories()`, `InterpolateLongitudinalData()`

## `FreezeTableHeader`

**Purpose:** Freeze the header row of a long table when scrolling

**Canonical usage**
```r
FreezeTableHeader(
  x,
  height = NULL,
  width = NULL,
  header_background = "white",
  bootstrap_options = c("striped", "hover", "condensed"),
  full_width = FALSE,
  font_size = NULL,
  ...,
  filters = NULL,
  digits = NULL
)
```

**Description:** Render a table with a "sticky" header row that stays visible while the reader scrolls, so the column meanings are never lost in a long table. This is handy for the tall tables produced by `MakeComparisonTable()` and other `gtsummary` helpers when they are knit into HTML Quarto or R Markdown documents.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: A `gtsummary` object (such as the output of `MakeComparisonTable()`), a data frame or tibble, or an existing `kableExtra` / `knitr_kable` object.
- `height`: Optional CSS height for a scroll box, for example `"400px"` or `"60vh"`. When supplied, the table scrolls within a box of this height with the header frozen. When `NULL` (default), the header sticks during page-level scrolling instead.
- `width`: Optional CSS width for the scroll box, for example `"100%"`. Only used when `height` is supplied.
- `header_background`: Background color for the frozen header row. Defaults to `"white"` so the header cleanly covers rows scrolling underneath it.
- `bootstrap_options`: Character vector of `kableExtra` bootstrap styling options passed to `kableExtra::kable_styling()`. Defaults to `c("striped", "hover", "condensed")`.
- `full_width`: Logical; passed to `kableExtra::kable_styling()`. Default `FALSE`.
- `font_size`: Optional numeric font size passed to `kableExtra::kable_styling()`.
- `...`: Additional arguments passed to `kableExtra::kable_styling()`.
- `filters`: NULL preserves static output. For HTML data frames use TRUE for all columns or supply column names. Numeric ranges are inclusive, factors and logicals have selectors, and text and collapsed list columns support literal searches. Convert categorical strings to factors first. Filters combine locally and leave statistics unchanged. Interactive tables use DT with no pagination, default width 100 percent and height 60vh. Static styling options apply only to static tables.
- `digits`: Optional number of decimal places for interactive numeric display. Sorting and filtering use the underlying numbers.

**Returns:** A `kableExtra` HTML table object with a frozen header, suitable for printing in a Quarto or R Markdown chunk, or a DT widget when filters are requested.

**See also:** `MakeComparisonTable()`

## `geom_starcaption`

**Purpose:** Add a Caption Explaining Star Annotations

**Canonical usage**
```r
geom_starcaption(IncludeTrendSymbol = FALSE)
```

**Description:** Add a caption to a ggplot explaining the meaning of star annotations (*, **, ***). It is most commonly added to correlation heatmaps produced by `PlotCorrelationsHeatmap()` or to downstream plots derived from that function with `add_r_and_stars()`.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `IncludeTrendSymbol`: Logical; include the nominal-trend plus sign in the caption.

**Returns:** A `labs()` object that can be added to a ggplot, especially SciDataReportR heatmaps that use star annotations.

**See also:** ColorScales, `SciDataPalette()`, PValueScales

## `GetBinaryVars`

**Purpose:** Select numeric, categorical and binary variables

**Canonical usage**
```r
GetBinaryVars(
  data,
  Ordinal = TRUE,
  Revalued = TRUE,
  count_missing = FALSE
)
```

**Description:** Use these functions after `RevalueData()` to select variables by their class in the recoded data.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `GetNumVars`, `GetCatVars`

**Arguments**
- `data`: Data frame to check.
- `Ordinal`: Include ordered factors. Defaults to `FALSE` for `GetNumVars()` and `TRUE` for `GetCatVars()` and `GetBinaryVars()`.
- `DataFrame`: Deprecated. Use `data`.
- `Revalued`: With `TRUE`, `GetBinaryVars()` selects factors with two levels, including unused levels. With `FALSE`, it checks all columns for exactly two distinct observed values and ignores `Ordinal`.
- `count_missing`: For raw data only. Set `TRUE` to count missingness as a separate value as in earlier versions. By default 0, 1 and NA are binary, whereas 1, 1 and NA are constant.

**Returns:** A character vector of column names in data order.

**See also:** `CreateBinaryMapping()` to check the positive level for each variable.

## `GetCatVars`

**Purpose:** Select numeric, categorical and binary variables

**Canonical usage**
```r
GetBinaryVars(
  data,
  Ordinal = TRUE,
  Revalued = TRUE,
  count_missing = FALSE
)
```

**Description:** Use these functions after `RevalueData()` to select variables by their class in the recoded data.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `GetNumVars`, `GetBinaryVars`

**Arguments**
- `data`: Data frame to check.
- `Ordinal`: Include ordered factors. Defaults to `FALSE` for `GetNumVars()` and `TRUE` for `GetCatVars()` and `GetBinaryVars()`.
- `DataFrame`: Deprecated. Use `data`.
- `Revalued`: With `TRUE`, `GetBinaryVars()` selects factors with two levels, including unused levels. With `FALSE`, it checks all columns for exactly two distinct observed values and ignores `Ordinal`.
- `count_missing`: For raw data only. Set `TRUE` to count missingness as a separate value as in earlier versions. By default 0, 1 and NA are binary, whereas 1, 1 and NA are constant.

**Returns:** A character vector of column names in data order.

**See also:** `CreateBinaryMapping()` to check the positive level for each variable.

## `GetNumVars`

**Purpose:** Select numeric, categorical and binary variables

**Canonical usage**
```r
GetBinaryVars(
  data,
  Ordinal = TRUE,
  Revalued = TRUE,
  count_missing = FALSE
)
```

**Description:** Use these functions after `RevalueData()` to select variables by their class in the recoded data.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `GetCatVars`, `GetBinaryVars`

**Arguments**
- `data`: Data frame to check.
- `Ordinal`: Include ordered factors. Defaults to `FALSE` for `GetNumVars()` and `TRUE` for `GetCatVars()` and `GetBinaryVars()`.
- `DataFrame`: Deprecated. Use `data`.
- `Revalued`: With `TRUE`, `GetBinaryVars()` selects factors with two levels, including unused levels. With `FALSE`, it checks all columns for exactly two distinct observed values and ignores `Ordinal`.
- `count_missing`: For raw data only. Set `TRUE` to count missingness as a separate value as in earlier versions. By default 0, 1 and NA are binary, whereas 1, 1 and NA are constant.

**Returns:** A character vector of column names in data order.

**See also:** `CreateBinaryMapping()` to check the positive level for each variable.

## `InsertValues`

**Purpose:** Edit variable lists and reverse factor levels

**Canonical usage**
```r
InsertValues(vec, values, after_value, location = "after")

RemoveString(Orig, Remove)
```

**Description:** Use `InsertValues()` and `RemoveString()` to edit a vector of variable names. Use `ReverseFactorLevels()` to change the order of factor levels in a data frame.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `RemoveString`, `ReverseFactorLevels`

**Arguments**
- `vec`: Character vector to update.
- `values`: Values to insert, in the order supplied.
- `after_value`: A single nonmissing value in `vec`. If repeated, the first match is used. A missing match raises an error.
- `location`: Insert `"before"` or `"after"` the match.
- `Orig`: Original character vector.
- `Remove`: Values to remove. Absent values are ignored.
- `data`: Data frame containing the factors.
- `variables`: Names of factor columns to reverse.
- `df`: Deprecated. Use `data`.

**Returns:** `InsertValues()` and `RemoveString()` return a vector. Removing entries preserves the order and duplicates of the remaining values. `ReverseFactorLevels()` returns a data frame with the selected factor levels reversed and the variable labels retained.

**See also:** `GetNumVars()` and `GetCatVars()` to select variables by type.

## `InspectFile`

**Purpose:** Inspect a scientific data file before import

**Canonical usage**
```r
InspectFile(
  path,
  sheet = NULL,
  preview_rows = 20,
  check_styles = TRUE,
  check_sheets = TRUE,
  check_header = TRUE,
  quiet = FALSE
)
```

**Description:** `InspectFile()` checks common import risks before a file is read into an analysis workflow. It is especially useful for Excel workbooks, where multiple sheets, metadata rows, unnamed columns, duplicate column names, and workbook formatting can change how the data should be interpreted.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `path`: Path to the file.
- `sheet`: Sheet name or index for Excel files. If `NULL`, the first sheet is inspected.
- `preview_rows`: Number of rows to preview when checking header and column name issues.
- `check_styles`: Logical. For `.xlsx` files, check whether workbook styles or formatting exist. This can be slower for large workbooks.
- `check_sheets`: Logical. For Excel files, check whether the workbook has multiple sheets.
- `check_header`: Logical. For Excel files, attempt to detect whether the header row is not row 1.
- `quiet`: Logical. If `FALSE`, print a compact inspection summary.

**Returns:** Invisibly returns a list containing file inspection metadata.

**See also:** `ReadSciData()`, `Codebook_CreateTemplate()`

## `InterpolateLongitudinalData`

**Purpose:** Interpolate continuous longitudinal measurements relative to a referent

**Canonical usage**
```r
InterpolateLongitudinalData(
  data,
  id_var,
  time_var,
  variables,
  target_times = c(3, 6, 9),
  time_unit = "months",
  method = "monoH.FC",
  max_gap = NULL,
  max_distance = NULL,
  duplicate_times = "error",
  bounds = NULL,
  overshoot_action = "missing",
  plots = TRUE,
  plot_variables = NULL,
  plot_participants = NULL
)
```

**Description:** Estimate measurements at common target times independently for each participant and variable. Time must already be numeric and aligned to a referent of zero. No extrapolation or single-observation carrying is performed.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Longitudinal data frame, one row per participant/visit and one column per measurement. The input is not modified.
- `id_var`: Character scalar naming the participant ID column.
- `time_var`: Character scalar naming numeric time relative to zero.
- `variables`: Unique character vector of continuous numeric columns.
- `target_times`: Unique finite numeric target times. Default `c(3, 6, 9)`.
- `time_unit`: Character scalar describing the supplied time unit. Default `"months"`. No conversion is performed.
- `method`: One of `"monoH.FC"` (default), `"natural"`, `"fmm"`, or `"linear"`.
- `max_gap`: Optional positive finite maximum bracketing interval width.
- `max_distance`: Optional positive finite maximum distance from a target to each of its two supporting observations.
- `duplicate_times`: Duplicate participant/time policy: `"error"` (default), `"mean"`, or `"median"`. Aggregation uses nonmissing values per variable.
- `bounds`: Optional data frame with unique `Variable` entries and numeric `Lower` and `Upper` columns. Infinite limits are allowed, missing limits are not. Omitted variables are unrestricted.
- `overshoot_action`: One of `"missing"` (default), `"flag"`, or `"clamp"`. Applies to estimated values when the supporting cubic segment exceeds its endpoint range or the target estimate violates supplied bounds. Observed values are only flagged, never changed. Clamping uses the intersection of the local endpoint range and variable bounds; an empty intersection returns missing. Segment violations can be flagged even when the target is in range.
- `plots`: Logical; return built-in QC plots. No plots are saved.
- `plot_variables`: Optional unique subset of `variables` for trajectories.
- `plot_participants`: Optional unique participant IDs for trajectories. Both selectors must be supplied to generate trajectory pages.

**Returns:** A list containing: InterpolatedDataOne row per participant/target, preserving participant first-appearance and target input order. Contains the original ID column, `TargetTime`, `ClosestVisitTime`, `VisitTimeDiff`, and measurement columns. DiagnosticsOne row per participant/target/variable. `Value` is the returned estimate; `RawEstimate` precedes bounds handling; `Adjustment` is Value minus RawEstimate. Status is observed, interpolated, or missing. Includes reasons, actual method, usable observation count, closest usable observation, supporting times/values, distances, gap, segment extrema, `LocalBoundsViolation`, and `VariableBoundsViolation`. Missing reasons are no_observations, insufficient_observations, outside_range, max_gap, max_distance, numerical_failure, bounds_violation, or incompatible_bounds. Observed bound violations use reason observed_bounds_violation. VariableSummaryCounts and percentages by variable/target, explicit participant denominators, missing-reason counts, flags, and gap summaries. MetadataSettings, labels, input dimensions, participant count, missing-time count, duplicate-key audit, and referent convention. PlotsEstimationStatus, VariableCoverage, GapDistribution, FlagSummary, and Trajectories (a named list of pages of six panels). Trajectory curves show only supported portions and are generated only for selected cases. Empty list when plots is FALSE.

**See also:** `FitLongitudinalMixedModels()`, `PlotFeatureTrajectories()`, `PlotSamplingSchedule()`

## `IQROutliers`

**Purpose:** Detect outliers using the Tukey IQR rule and visualize results

**Canonical usage**
```r
IQROutliers(
  data,
  Variable,
  id_var = NULL,
  group = NULL,
  iqr_scope = c("overall", "within_group")
)
```

**Description:** Identify potential outliers in a numeric variable using the Tukey interquartile range (IQR) rule (Tukey, 1977). It returns a tibble of the detected outlier rows and a ggplot visualization showing the variable across groups with outlier points highlighted.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame or tibble containing the variable to evaluate.
- `Variable`: A string specifying the name of the numeric variable to test. Ordered measurements use level ranks (1, 2, 3, ...).
- `id_var`: Optional ID column. IDs appear in the outlier table and in point labels on hover when you use `plotly::ggplotly()`.
- `group`: Optional grouping column. Draw one boxplot per group.
- `df`: Deprecated (since 19.15.0). Use `data` instead.
- `id`: Deprecated (since 19.15.0). Use `id_var` instead.
- `iqr_scope`: Use `"overall"` to flag observations against the full sample, even when the plot is grouped. Use `"within_group"` to calculate separate limits for each group. Rows with a missing group are excluded in this mode.

**Returns:** A list with two elements: `outlierdf`: a tibble containing only rows flagged as outliers, including the ID (when requested), variable, group (when requested), and outlier flag. `p`: a ggplot2 object showing a boxplot and jittered points colored by outlier status.

**See also:** `Winsorize()`, `PlotContinuousDistributions()`

## `KeepEnv`

**Purpose:** Keep selected objects in an environment and remove everything else

**Canonical usage**
```r
KeepEnv(
  Keep,
  Env = parent.frame(),
  DryRun = FALSE,
  Invert = FALSE,
  quiet = FALSE
)
```

**Description:** Keeps only the objects specified in `Keep` within `Env` and removes all other objects in that environment. Optionally returns a summary of what was removed.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `Keep`: Character vector of object names to keep.
- `Env`: Environment to clean. Defaults to the calling environment.
- `DryRun`: If TRUE, does not remove anything and only reports what would be removed.
- `Invert`: If TRUE, removes only `Keep` and keeps everything else.
- `quiet`: If TRUE, suppresses messages.
- `Quiet`: If TRUE, suppresses messages.

**Returns:** Invisible list with `kept` and `removed` vectors.

**See also:** `use_GetStartedScript()`, `CreateProjectFolders()`

## `MakeComparisonTable`

**Purpose:** Make comparison table with covariate adjustment, effect sizes, and pairwise contrasts

**Canonical usage**
```r
MakeComparisonTable(
  data,
  group_var = NULL,
  variables,
  ...,
  covariates = NULL,
  value_digits = 2,
  p_digits = 3,
  AddEffectSize = FALSE,
  effect_size_digits = 2,
  AddPairwise = FALSE,
  PairwiseMethod = "bonferroni",
  Parametric = TRUE,
  alternative = c("two.sided", "greater", "less"),
  ParametricDisplay = NULL,
  IncludeOverallN = FALSE,
  IncludeMissing = FALSE,
  suppress_warnings = FALSE,
  Referent = NULL,
  IncludeOverallStats = FALSE,
  ShowPositiveBinaryOnLabel = TRUE,
  CatMethod = c("auto", "chisq", "fisher"),
  MultiCatAdjusted = c("multinomial_LR", "none"),
  ShowNotes = c("auto", "always", "never"),
  NotesPosition = c("last", "after_test", "before_pairwise"),
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  addQ = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  continuous_vars = NULL,
  id_var = NULL,
  fisher_seed = 1L,
  anova_method = c("welch", "classical"),
  ancova_method = c("HC3", "classical", "HC3_residual"),
  binary_method = c("standard", "firth"),
  diagnostics = TRUE,
  log_vars = NULL,
  SignedEffectSize = FALSE,
  continuity_correction = FALSE
)
```

**Description:** This wrapper around Daniel Sjoberg and colleagues' `gtsummary` package summarizes a cohort or compares independent groups. With `group_var`, the function selects a test for each row based on the outcome type, number of groups, covariates and requested method. Use `covariates = c("age", "sex")` to adjust the comparisons and `AddEffectSize = TRUE` to display effect sizes. Group summaries describe the observed data. Each adjusted model uses its own complete cases.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `group_var`: Character scalar naming the grouping variable.
- `variables`: Character vector of variables to summarize.
- `...`: Optional additional variable names supplied individually.
- `covariates`: Optional character vector of covariates for adjusted models.
- `value_digits`: Number of digits for descriptive statistics.
- `p_digits`: Number of digits for p-values.
- `AddEffectSize`: Show effect sizes in the table. Changing this option leaves the statistics in verb$Results unchanged.
- `effect_size_digits`: Number of digits for effect sizes.
- `AddPairwise`: Logical; add pairwise comparison columns.
- `PairwiseMethod`: Within-outcome adjustment for valid pairwise tests. Pairwise columns, bolding and pairwise `Significant` flags use this method and `Pthresh`. `PVar` controls the main tests. `PValue` retains the original test, `AdjustedPValue` the displayed correction and `PValueFDR` separate BH values. Use `"none"` to show uncorrected pairwise p-values.
- `Parametric`: Logical. Choose mean or rank tests without covariates. With covariates this sets the default display only.
- `alternative`: Hypothesis alternative. Defaults to `"two.sided"`. For a two-level group factor, `"greater"` tests whether the second factor level is greater than the first; `"less"` tests the reverse. Directional hypotheses should be chosen before inspecting the data.
- `ParametricDisplay`: Logical; display continuous summaries as mean (SD). If `FALSE`, display the median and interquartile range (IQR). Defaults to `Parametric`.
- `IncludeOverallN`: Logical; add N column.
- `IncludeMissing`: Logical; include missing rows in summaries.
- `suppress_warnings`: Logical; suppress selected gtsummary warnings.
- `Referent`: Optional reference group. When specified, contrasts use comparison minus referent, as in `MakePairwiseHeatmap()`. One-sided hypotheses still follow factor order. With no referent, two-sided pairs retain the order of the factor levels.
- `IncludeOverallStats`: Logical; add overall summary column.
- `ShowPositiveBinaryOnLabel`: Logical; for binary variables, show only the second factor level (larger numeric value or TRUE), the event used for directional tests. Set to FALSE to display both levels.
- `CatMethod`: For two-sided unadjusted categorical comparisons, `"auto"` selects Fisher's test when any expected count is below five. Otherwise it uses Pearson's chi-squared test. Choose `"chisq"` or `"fisher"` to override this rule. Fisher's test is exact for two-by-two tables and simulated for larger tables. Check `Test` and `MinExpected` in `Results`.
- `MultiCatAdjusted`: Adjusted multicategory method. Currently `"multinomial_LR"` or `"none"`.
- `ShowNotes`: Whether to show the Analysis notes column. One of `"auto"`, `"always"`, or `"never"`.
- `NotesPosition`: Analysis notes column position. One of `"last"`, `"after_test"`, or `"before_pairwise"`.
- `Relabel`: Logical; if TRUE (default), use attached variable labels.
- `TreatOrdinalAs`: How ordinal variables are treated: `"Categorical"`, `"Continuous"`, `"Both"`, or `"Exclude"`.
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `CompVariable`: Deprecated (since 19.15.0). Use `group_var` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `Covariates`: Deprecated (since 19.15.0). Use `covariates` instead.
- `ValueDigits`: Deprecated (since 19.15.0). Use `value_digits` instead.
- `pDigits`: Deprecated (since 19.15.0). Use `p_digits` instead.
- `EffectSizeDigits`: Deprecated (since 19.15.0). Use `effect_size_digits` instead.
- `addQ`: Logical; add Benjamini-Hochberg FDR q-values across valid main outcome tests. Defaults to `FALSE`. Uses the reported main p-values, including covariate adjustment when applicable. Missing tests are excluded. Q-values appear only on main outcome rows, with values below `Pthresh` bolded independently of p-values. Pairwise columns are unchanged. Summary-only tables omit q-values.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: Choose `"PValue"` for raw main tests or `"PValueFDR"` for Benjamini–Hochberg (BH) adjustment across testable outcomes. `addQ = TRUE` displays the q-value column. `PairwiseMethod` controls comparisons within each outcome separately.
- `continuous_vars`: Optional names of numeric outcomes to treat as continuous even when only two distinct values are observed.
- `id_var`: Optional participant ID column name. Rejects missing or repeated IDs when supplied.
- `fisher_seed`: Local random seed for simulated Fisher tests on larger tables (10,000 replicates). Use NULL to follow the caller's random stream.
- `anova_method`: Unadjusted parametric comparisons with three or more groups use `"welch"` by default. Use `"classical"` for pooled ANOVA.
- `ancova_method`: Adjusted continuous inference. Use `"HC3"` for robust inference with small-sample contrast degrees of freedom, `"classical"` for ordinary Type II ANCOVA, or `"HC3_residual"` for the previous HC3 tests (residual degrees of freedom for two-sided tests and normal one-sided tests).
- `binary_method`: Adjusted binary models use `"standard"` maximum likelihood or `"firth"` penalized likelihood via the optional logistf package. Firth tests use penalized likelihood ratios and signed roots for directional tests. Select the method in advance. No automatic fallback.
- `diagnostics`: Include group-level `Diagnostics` and flag concerns in analysis notes. Flags include fewer than 10 complete observations, 20% exclusions or a 10 percentage point gap, a twofold SD ratio, absolute standardized third moment of at least 1.5, observations beyond three IQRs from either quartile, observed or expected cells below five, and group indicator R-squared of at least 0.9 on the covariates. These are screening heuristics. SD and skew describe observed outcomes among complete cases.
- `log_vars`: Optional names of strictly positive continuous outcomes. Use their natural logs throughout summaries, diagnostics, tests and effect sizes. This changes the estimand. Choose the scale before looking at results. Nonpositive or infinite values cause an error. Missing values stay missing.
- `SignedEffectSize`: If `TRUE`, show signed two-group effects where available. Positive values indicate higher values or ranks in the second factor level. Cramer's V and Cohen's f are always unsigned.
- `continuity_correction`: Apply Yates' correction to two-by-two chi-squared p-values (default `FALSE`). This does not affect Cramer's V or Fisher's exact test. Use the same setting when comparing functions.

**Returns:** Print `comparison` to see the table. Use `comparison$Results` for estimates, p-values and test status. Check `comparison$Diagnostics` for counts, exclusions and flags by outcome and group. `comparison$Metadata$Failed` records unavailable tests. Diagnostics are on by default for group comparisons. Summary-only calls, including a grouping variable with just one retained level, return before this component is added.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.htmlSee full example `ApplyFDRCorrection()`, `MakePairwiseHeatmap()`, `CreateStatisticsTable()`, `CreateSummaryTable()`

## `MakeFacetCatComparisonTable`

**Purpose:** Compare groups across categorical variables

**Canonical usage**
```r
MakeFacetCatComparisonTable(
  data,
  FacetVariables,
  variables,
  covariates = NULL,
  value_digits = 2,
  p_digits = 3,
  AddEffectSize = FALSE,
  effect_size_digits = 2,
  AddPairwise = FALSE,
  PairwiseMethod = "bonferroni",
  Parametric = TRUE,
  ParametricDisplay = NULL,
  IncludeOverallN = FALSE,
  IncludeMissing = FALSE,
  suppress_warnings = FALSE,
  Referent = NULL,
  IncludeOverallStats = FALSE,
  ShowPositiveBinaryOnLabel = TRUE,
  CompFun = MakeComparisonTable,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  ...,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Create a separate `MakeComparisonTable()` for each categorical facet and combine the tables side by side with `gtsummary::tbl_merge()`.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing all variables to be analyzed.
- `FacetVariables`: A character vector of variable names to facet by. The function automatically selects those that are categorical (`factor` or `character`).
- `variables`: Names of the measurements to compare (for example, `"Ab_42"`).
- `covariates`: Optional character vector of covariate names to adjust for.
- `value_digits`: Number of decimal digits to display for numeric values (default = 2).
- `p_digits`: Number of decimal digits to display for p-values (default = 3).
- `AddEffectSize`: Logical; if TRUE, include effect sizes (default = FALSE).
- `effect_size_digits`: Decimal digits for effect size values (default = 2).
- `AddPairwise`: Logical; if TRUE, include pairwise comparisons (default = FALSE).
- `PairwiseMethod`: Method for pairwise comparison p-value adjustment (default = "bonferroni").
- `Parametric`: Logical; if TRUE, use parametric tests (default = TRUE).
- `ParametricDisplay`: Optional vector specifying which statistics to display for parametric tests.
- `IncludeOverallN`: Logical; if TRUE, adds overall N to the table (default = FALSE).
- `IncludeMissing`: Logical; if TRUE, includes missing categories (default = FALSE).
- `suppress_warnings`: Logical; suppress internal warnings (default = FALSE).
- `Referent`: Optional string specifying the referent category for binary or categorical comparisons.
- `IncludeOverallStats`: Logical; if TRUE, adds overall descriptive statistics (default = FALSE).
- `ShowPositiveBinaryOnLabel`: Logical; if TRUE, labels binary variables with positive outcome (default = TRUE).
- `CompFun`: Comparison function to apply; defaults to `MakeComparisonTable`.
- `Relabel`: Logical; if TRUE (default), use attached variable labels.
- `TreatOrdinalAs`: How ordinal variables are treated in each table.
- `...`: Additional arguments passed to the comparison function. With the default `CompFun`, `addQ = TRUE` adds BH/FDR q-values across main outcomes separately within each facet's table; pairwise p-values are unchanged.
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `Covariates`: Deprecated (since 19.15.0). Use `covariates` instead.
- `ValueDigits`: Deprecated (since 19.15.0). Use `value_digits` instead.
- `pDigits`: Deprecated (since 19.15.0). Use `p_digits` instead.
- `EffectSizeDigits`: Deprecated (since 19.15.0). Use `effect_size_digits` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.

**Returns:** A `gtsummary` table created by merging each facet's `MakeComparisonTable()` output side-by-side using `gtsummary::tbl_merge()`. Each facet variable is labeled with its own tab spanner header for clarity.

**See also:** `MakeComparisonTable()` for a single grouping, and `MakeTable1()` for a plain descriptive table with no grouping at all.

## `MakePairwiseHeatmap`

**Purpose:** Make a pairwise referent heatmap

**Canonical usage**
```r
MakePairwiseHeatmap(
  data,
  group_var,
  variables,
  Referent,
  covariates = NULL,
  Parametric = TRUE,
  alternative = c("two.sided", "greater", "less"),
  adjust_scope = c("per_variable", "per_group", "matrix", "none"),
  adjust_method = c("none", "bonferroni", "fdr", "holm"),
  star_p = c("adjusted", "raw", "none"),
  adjusted_outline = FALSE,
  adjusted_significance_threshold = 0.05,
  adjusted_outline_color = "black",
  adjusted_outline_linewidth = 1,
  low_color = "#52BCA3FF",
  mid_color = "white",
  high_color = "#E58606FF",
  fill_midpoint = 0,
  fill_limits = NULL,
  fill_oob = scales::squish,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_caption = FALSE,
  x_axis_text_angle = 0,
  return_models = FALSE,
  star_color = "black",
  star_size = 4,
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  ancova_method = c("HC3", "classical", "HC3_residual"),
  diagnostics = TRUE,
  log_vars = NULL,
  id_var = NULL,
  continuous_vars = NULL
)
```

**Description:** Compare each group with a named referent for continuous outcomes. Positive values mean the comparison group has a higher mean. Color shows the difference in referent SD or MAD units. Tests use the original analysis scale.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `group_var`: Character scalar naming the grouping variable.
- `variables`: Character vector of continuous outcome variables. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `Referent`: Character scalar naming the referent level of `group_var`.
- `covariates`: Optional character vector of covariates.
- `Parametric`: Use Welch tests and Z-score colors when TRUE, or Wilcoxon rank-sum tests and M-score colors when FALSE. With covariates this selects only the color scale. Use `ancova_method` for inference.
- `alternative`: For two groups, `"greater"` tests the second factor level against the first regardless of which group is displayed as the referent. With more groups, contrasts remain two-sided.
- `adjust_scope`: Multiple-comparison correction scope. `"per_group"` adjusts across variables within each group-vs-referent contrast; `"per_variable"` adjusts across group contrasts within each variable; `"matrix"` adjusts across all displayed cells; `"none"` applies no correction.
- `adjust_method`: Method passed to `stats::p.adjust()`. The default `"none"` leaves p-values uncorrected. Scope alone does not enable correction.
- `star_p`: By default, stars use `AdjustedPValue`. With `adjust_method = "none"` this equals the raw p-value. For BH across biomarkers within each group comparison, set `adjust_method = "fdr"` and `adjust_scope = "per_group"`. Use `star_p = "none"` to hide stars.
- `adjusted_outline`: Logical; outline cells significant after adjustment.
- `adjusted_significance_threshold`: Threshold for adjusted-significant outlines. Defaults to `Pthresh` unless set separately.
- `adjusted_outline_color, adjusted_outline_linewidth`: Appearance of the adjusted-significant outline.
- `low_color, mid_color, high_color`: Diverging heatmap colors.
- `fill_midpoint`: Numeric midpoint for the fill scale.
- `fill_limits`: Optional numeric vector of length 2. If `NULL`, symmetric limits are computed from the observed estimated mean differences.
- `fill_oob`: Out-of-bounds handler for the fill scale.
- `cluster_rows, cluster_columns`: Logical; optionally cluster rows or columns based on estimated mean differences.
- `show_caption`: Logical; add an explanatory caption to the plot.
- `x_axis_text_angle`: Numeric angle for x-axis labels. Defaults to `0`.
- `return_models`: Include analysis-scale linear models for adjusted comparisons. Unadjusted two-sample tests do not fit a linear model.
- `star_color, star_size`: Appearance of p-value stars.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: Choose `"PValue"` for raw main tests or `"PValueFDR"` for Benjamini–Hochberg (BH) adjustment across testable outcomes. `addQ = TRUE` displays the q-value column. `PairwiseMethod` controls comparisons within each outcome separately.
- `ancova_method`: Adjusted continuous inference. Use `"HC3"` for robust inference with small-sample contrast degrees of freedom, `"classical"` for ordinary Type II ANCOVA, or `"HC3_residual"` for the previous HC3 tests (residual degrees of freedom for two-sided tests and normal one-sided tests).
- `diagnostics`: Include group-level `Diagnostics` and flag concerns in analysis notes. Flags include fewer than 10 complete observations, 20% exclusions or a 10 percentage point gap, a twofold SD ratio, absolute standardized third moment of at least 1.5, observations beyond three IQRs from either quartile, observed or expected cells below five, and group indicator R-squared of at least 0.9 on the covariates. These are screening heuristics. SD and skew describe observed outcomes among complete cases.
- `log_vars`: Optional names of strictly positive continuous outcomes. Use their natural logs throughout summaries, diagnostics, tests and effect sizes. This changes the estimand. Choose the scale before looking at results. Nonpositive or infinite values cause an error. Missing values stay missing.
- `id_var`: Optional participant ID column name. Rejects missing or repeated IDs when supplied.
- `continuous_vars`: Optional names of numeric outcomes to treat as continuous even when only two distinct values are observed.
- `p_adjust_method`: Deprecated. Use `adjust_method`.

**Returns:** Use verb$Plot for the heatmap and verb$Results for individual contrasts. `AnalysisDifference` is in analysis units and `Estimate` is in referent units. Check verb$ScalingParameters, verb$Diagnostics when enabled, and verb$Warnings for unavailable cells. The object also includes verb$Settings, verb$AxisOrder, verb$Models and verb$Metadata.

**See also:** `ApplyFDRCorrection()`, `MakeComparisonTable()`, `PlotPairwiseMiningMatrix()`, `PlotMiningMatrix()`

## `MakeTable1`

**Purpose:** Create Summary Table using gtsummary

**Canonical usage**
```r
MakeTable1(
  data,
  variables = NULL,
  TreatOrdinalAs = "Categorical",
  Relabel = TRUE,
  IncludeMissing = "ifany"
)
```

**Description:** Summarize the selected variables with `gtsummary::tbl_summary()`. Use `TreatOrdinalAs` to specify how to summarize ordinal variables.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame to create the summary table from.
- `variables`: Optional. A character vector specifying the names of variables to include in the summary table. If NULL, all variables are included.
- `TreatOrdinalAs`: Character. Specifies how ordinal variables should be treated. Can be "Continuous", "Categorical", or "Both".
- `Relabel`: Logical; if TRUE (default), use attached variable labels.
- `AutoDetectDistribution`: Deprecated. This argument has no effect.
- `IncludeMissing`: Character matching gtsummary criteria. Can be "no", "ifany", or "always". Default is "ifany"
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.

**Returns:** A summary table created using gtsummary.

**See also:** `CreateStatisticsTable()`, `CreateSummaryTable()`, `MakeComparisonTable()`

## `MakeUnivariateRegressionTable`

**Purpose:** Univariate Regression Table

**Canonical usage**
```r
MakeUnivariateRegressionTable(
  data,
  outcome_vars,
  predictor_vars,
  covariates = NULL,
  standardize = FALSE,
  Method = c("auto", "lm", "logistic"),
  LogisticExponentiate = TRUE,
  return_models = FALSE,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  group_var = NULL,
  include_pooled = TRUE,
  fdr_scope = c("none", "per_predictor", "per_outcome", "matrix"),
  standardization_sample = c("existing", "model_complete", "feature_observed"),
  Standardization = NULL,
  codebook = NULL
)
```

**Description:** Fit one model per outcome–predictor pair, with the same optional covariates in each model. Use this for screening. Use `MultivariableRegressionTable()` to include the predictors together.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the variables
- `outcome_vars`: Character vector of outcome variable names
- `predictor_vars`: Character vector of predictor variable names
- `covariates`: Character vector of covariate variable names (default: NULL)
- `standardize`: Logical indicating whether to standardize numeric variables (default: FALSE)
- `Method`: With `"auto"`, numeric outcomes use linear regression, including numeric 0/1 outcomes. Use a two-level factor or specify `Method = "logistic"` for a binary outcome. Check the event level before interpreting the estimate.
- `LogisticExponentiate`: Logical. If `TRUE`, logistic regression estimates are exponentiated and reported as odds ratios.
- `return_models`: Logical. If `TRUE`, return fitted model objects in `ModelSummaries`. Default is `FALSE` to keep large screening runs lighter.
- `Relabel`: Logical; if TRUE (default), display attached variable labels.
- `TreatOrdinalAs`: How ordinal outcomes and predictors are handled.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `OutcomeVars`: Deprecated (since 19.15.0). Use `outcome_vars` instead.
- `PredictorVars`: Deprecated (since 19.15.0). Use `predictor_vars` instead.
- `Covars`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: The default `"PValue"` uses raw p-values. To highlight BH-adjusted results, set both `PVar = "PValueFDR"` and a correction scope such as `fdr_scope = "matrix"`. The default `fdr_scope = "none"` leaves BH values unavailable.
- `group_var`: Optional categorical stratification variable. Fits each observed level separately, excluding missing group values. Group is NA without stratification. The name "Pooled" is reserved.
- `include_pooled`: Include a pooled model adjusted for group_var (TRUE).
- `fdr_scope`: BH correction family: "none" (default, no adjustment), "per_predictor" (across outcomes), "per_outcome" (across predictors), or "matrix" (all tests). Each Group is corrected separately.
- `standardization_sample`: Which observations define scaling parameters: `"existing"` preserves the current behavior, `"model_complete"` uses the complete observations in each fitted model, and `"feature_observed"` uses available values for each variable in the current group. Logistic outcomes are never standardized. Scaling parameters and sample counts are returned in `Metadata$Scaling`. `Metadata$ModelDiagnostics` records failures, warnings, convergence, rank deficiency, sparse outcomes (fewer than five observations in an outcome category), and possible separation. The separation flag is a heuristic based on extreme fitted probabilities or fitting warnings; it does not prove or rule out separation.
- `Standardization`: Optional both, predictor or none. Overrides the default legacy flag. Binary outcomes remain unchanged. Odds ratio SE is on the log scale.
- `codebook`: Optional Variable, Label and Units columns.
- `Standardize`: Deprecated. Use `standardize`.
- `ReturnModels`: Deprecated. Use `return_models`.

**Returns:** A list containing: FormattedTable: A `gt` table with formatted regression results LargeTable: A `gt` table with unformatted regression results Results: A tidy data frame with one row per estimated term. Columns: `Outcome`, `OutcomeLabel`, `OutcomeFamily`, `EffectType`, `Predictor`, `PredictorLabel`, `Term`, `Level`, `TermLabel`, `N`, `Estimate`, `StdError`, `ConfLow`, `ConfHigh`, `PValue`, `Significant`, and `ReferenceValue`. Filter this data frame before passing it to `PlotForestFromTable()`. ModelSummaries: A list of fitted model objects when `return_models = TRUE`, otherwise `NULL` Metadata: Outcome families and analysis settings

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/MakeUnivariateRegressionTable.htmlSee full example `PlotForestFromTable()` to visualize `Results`, `MultivariableRegressionTable()` for mutually adjusted models, and `ApplyFDRCorrection()` for multiple-comparison correction.

## `MCA_CreateObject`

**Purpose:** Create a reusable MCA object and visualizations

**Canonical usage**
```r
MCA_CreateObject(
  data,
  variables,
  VariableCategories = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  n_components = NULL,
  ImputeMissing = FALSE,
  seed = 23492L,
  ReturnCombinedData = TRUE,
  variance_threshold = 0.75,
  TreatOrdinalAs = "Categorical"
)
```

**Description:** Use multiple correspondence analysis (MCA) to summarize patterns across categorical variables. Each participant receives a score on each retained dimension. Categories are treated as nominal, even for ordered factors.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the data to be analyzed.
- `variables`: A vector of column names in `data` to be included in the MCA.
- `VariableCategories`: An optional vector to assign specific categories to the variables in `variables`. These will be used to color the loadings plot.
- `minThresh`: Deprecated. Use `variance_threshold` as a proportion. The old value is a percentage.
- `scale`: Deprecated. This argument has no effect.
- `center`: Deprecated. This argument has no effect.
- `Relabel`: Use variable labels in the category plot when available.
- `Ordinal`: Set to TRUE to include ordered factors or FALSE to exclude them.
- `n_components`: An optional integer specifying the number of components to retain. If NULL, the number of components will be determined based on `variance_threshold`.
- `ImputeMissing`: Logical, if TRUE, missing values will be imputed using `missRanger`. Default is FALSE.
- `seed`: Random seed for imputation, default 23492L.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Excluded rows retain NA scores. Existing columns are preserved. New names receive suffixes such as verb_2 on conflict. See `ScoreNames` for the final names. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
- `VarsToReduce`: Deprecated. Use `variables`.
- `variance_threshold`: A numeric value representing the minimum cumulative variance threshold to determine the number of components. Use 0.75 for 75%.
- `numComponents`: Deprecated. Use `n_components`.
- `TreatOrdinalAs`: Use the levels as categories. MCA does not use the distance between levels. Options are `"Categorical"`, `"Exclude"`. Supply only one ordinal option.

**Returns:** A list with the following elements: p_screeA `ggplot` object representing the scree plot, showing the cumulative and percentage of variance explained by each component. mcaresultsThe fitted FactoMineR model. LoadingTableCategory coordinates for each dimension. CategoryMapObserved values and their fitted category names for `MCA_Project()`. ScoresIndividual results. Use `Scores$coord` for participant coordinates. ScoreNamesNames of the coordinates appended to the original data. CombinedDataThe original data combined with the MCA scores. LollipopA `ggplot` object showing a lollipop plot of category coordinates across components.

**See also:** `MCA_Project()`, `CreateClusterModel_MCA_MClust()`, `PCA_CreateObject()`

## `MCA_Project`

**Purpose:** Project new observations onto fitted MCA dimensions

**Canonical usage**
```r
MCA_Project(data, MCAInput, ReturnCombinedData = TRUE)
```

**Description:** Use the category coordinates from `MCA_CreateObject()` to compare visits on the same axes. Calls the predict method for MCA from FactoMineR. Reordering factor levels in the new data does not change the coordinates.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the original categorical variables.
- `MCAInput`: Fitted `MCA_CreateObject()` result with a CategoryMap. Recreate older objects that lack the map.
- `ReturnCombinedData`: Append coordinates to the new data, preserving input rows and existing columns. Set to FALSE to omit CombinedData.

**Returns:** A list with Scores (coord and cos2 matrices), ScoreNames, CombinedData, VarsUsed and ExcludedRows (input row positions).

**See also:** None documented.

## `Mediation_AnalyzeFeatures`

**Purpose:** Analyze individual feature mediators

**Canonical usage**
```r
Mediation_AnalyzeFeatures(
  data,
  exposure_var,
  mediator_vars,
  outcome_var,
  outcome_type = c("continuous", "binary"),
  positive = NULL,
  control_value,
  treat_value,
  covariates = NULL,
  sims = 1000L,
  bootstrap = FALSE,
  adjust_method = "BH",
  family = c("requested", "valid"),
  include_proportion = FALSE,
  seed = NULL,
  id_var = NULL
)
```

**Description:** Fits a linear mediator model and a continuous or binary outcome model for each feature, using `mediation::mediate()` for causal mediation estimates. These effects require appropriate temporal ordering, consistency, overlap, correct models, and no relevant unmeasured confounding, including confounding of the mediator-outcome relation affected by exposure. Selection and testing in the same sample are exploratory. For binary outcomes, effects are average probability differences, not odds ratios.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame with one row per participant. Ordered exposures, mediators and continuous outcomes use level ranks (1, 2, 3, ...).
- `exposure_var, outcome_var`: Exposure and outcome variable names.
- `mediator_vars`: Numeric feature mediator names.
- `outcome_type`: Continuous or binary outcome.
- `positive`: Positive level of a binary outcome.
- `control_value, treat_value`: Numeric exposure values for the contrast.
- `covariates`: Baseline covariate variable names used in both models.
- `sims`: Number of simulation draws or bootstrap replicates.
- `bootstrap`: Use bootstrap rather than quasi-Bayesian intervals.
- `adjust_method`: Method for adjustment of indirect-effect P-values.
- `family`: Adjust over requested mediators or valid tests.
- `include_proportion`: Include the engine's average proportion mediated. This is an average of treatment-specific indirect-to-total ratios; it may be unstable when total effects are near zero and may lie outside 0 to 1. It is not a fraction of an odds ratio for binary outcomes.
- `seed`: Optional reproducible seed; the prior random state is restored.
- `id_var`: Optional participant ID column. When supplied, IDs must be complete and unique. These mediation models require one row per person.

**Returns:** `Results`, per-feature `Fits` with included row indices, and `Metadata`.

**See also:** `Mediation_AnalyzeJointFeatures()`, `MakeUnivariateRegressionTable()`

## `Mediation_AnalyzeJointFeatures`

**Purpose:** Analyze a joint set of feature mediators

**Canonical usage**
```r
Mediation_AnalyzeJointFeatures(
  data,
  exposure_var,
  mediator_vars,
  outcome_var,
  outcome_type = c("continuous", "binary"),
  positive = NULL,
  covariates = NULL,
  n_boot = 1000L,
  seed = NULL,
  id_var = NULL
)
```

**Description:** Fits an imputation-based natural effect model with `medflex::neImpute()` and `medflex::neModel()`. The indirect effect is the joint effect through the whole mediator set, not separate feature effects. Causal interpretation requires temporal ordering, adequate overlap, correct models, and absence of relevant unmeasured exposure, mediator, and outcome confounding. The binary outcome model reports effects on the log-odds scale. Joint proportions mediated are not calculated.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame with one row per participant. Ordered exposures, mediators and continuous outcomes use level ranks (1, 2, 3, ...).
- `exposure_var, outcome_var`: Exposure and outcome variable names.
- `mediator_vars`: Numeric feature mediator names.
- `outcome_type`: Continuous or binary outcome.
- `positive`: Positive level of a binary outcome.
- `covariates`: Baseline covariate variable names used in both models.
- `n_boot`: Number of bootstrap replicates.
- `seed`: Optional reproducible seed; the prior random state is restored.
- `id_var`: Optional participant ID column. When supplied, IDs must be complete and unique. These mediation models require one row per person.

**Returns:** `Model`, `Results`, `Effects`, `Audit`, and `Metadata`; model failures are recorded in `Error`. All mediators share a complete-case sample.

**See also:** `Mediation_AnalyzeFeatures()`, `MakeUnivariateRegressionTable()`

## `Merge_ByClosestTime`

**Purpose:** Merge Two Data Frames by Closest Time

**Canonical usage**
```r
Merge_ByClosestTime(
  DataFrame1,
  DataFrame2,
  TimeVar1,
  TimeVar2,
  keys = NULL,
  is_date = FALSE,
  max_time_difference = Inf,
  time_units = NULL,
  direction = c("closest", "earlier", "later"),
  ties = c("earlier", "later", "first", "error")
)
```

**Description:** Merge two data frames based on the closest time in the specified time columns. It optionally merges using one or more matching variables (e.g., IDs). The resulting merged data frame contains the closest time matches and time differences.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `DataFrame1`: A data frame containing the first set of data.
- `DataFrame2`: A data frame containing the second set of data.
- `TimeVar1`: The name of the time variable in DataFrame1 (as a string).
- `TimeVar2`: The name of the time variable in DataFrame2 (as a string).
- `keys`: Optional. Character vector of variable(s) to merge by. Must exist in BOTH data frames and be in the same order.
- `is_date`: Logical. Indicates whether the time variables are dates (TRUE) or POSIXct (FALSE).
- `MergeBy`: Deprecated (since 19.15.0). Use `keys` instead.
- `max_time_difference`: Largest allowed absolute gap in `time_units`. The default is unlimited. A gap equal to the limit is included.
- `time_units`: Use "days", "hours", "minutes" or "seconds". Defaults to days for dates and seconds for timestamps. Numeric times must already use the requested units (default seconds).
- `direction`: Match the closest record, or require a record on or before ("earlier") or on or after ("later") the first time.
- `ties`: For equal gaps choose "earlier", "later", "first" in input order, or "error". Identical timestamps use input order and are flagged.

**Returns:** A list containing `merged_dataframe` in the original row order, signed numeric `time_differences`, `time_units` and `Diagnostics`. Inspect `Diagnostics$Matches` for source row numbers, ties and exclusions.

**See also:** `Merge_FragmentedRecords()`, `Merge_Validate()`

## `Merge_Detail`

**Purpose:** Print a plain-text detail report for one Merge_SafeMerge result

**Canonical usage**
```r

```

**Description:** Print static `knitr::kable()` tables (no plots, no htmlwidgets) for the key diagnostic sections of a `Merge_SafeMerge()` result: the validation checks, unmatched key combinations on each side, overlapping non-key variables, and suspicious duplicate-variable conflicts. Sections with nothing to show are skipped entirely.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `m`: A list returned by `Merge_SafeMerge()` (must contain a `validation` element from `Merge_Validate()` and a `log` tibble).
- `top_n`: Integer. Maximum number of rows shown for the left-only and right-only unmatched-key previews. Default is `10`.
- `TopN`: Deprecated. Use `top_n`.

**Returns:** `m`, invisibly. Called for its printed output.

**See also:** `Merge_SafeMerge()`, `Merge_SummaryTable()`, `Merge_ExploreValidation()`

## `Merge_ExploreValidation`

**Purpose:** Explore merge validation results interactively

**Canonical usage**
```r
Merge_ExploreValidation(
  MergeObj,
  title = "Merge validation explorer",
  top_n = 10,
  TableHeight = 350,
  Detail = c("Compact", "Full")
)
```

**Description:** Create an interactive HTML dashboard from a `Merge_Validate()` result object. Review the merge using a traffic-light checks table (with rows/columns/unique-key context folded in as informational rows), a coverage explorer, an expandable duplicate-variable conflict explorer, and suggested actions.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `MergeObj`: A list returned by `Merge_Validate()`.
- `title`: Character title shown at the top of the dashboard. Default is `"Merge validation explorer"`.
- `top_n`: Integer number of example variables or records to show in previews and expanded sections. Default is `10`.
- `TableHeight`: Height in pixels for scrollable reactable tables. Default is `350`.
- `Detail`: Either `"Compact"` (default) or `"Full"`. In `"Compact"` mode, the coverage explorer and conflicts explorer render as collapsed click-to-expand accordion sections labeled with their item counts. In `"Full"` mode, the same sections are expanded by default. In both modes, sections with nothing to show (no unmatched keys, no duplicated variables, no suggested actions) are omitted entirely.
- `TopN`: Deprecated. Use `top_n`.
- `Title`: Deprecated. Use `title`.

**Returns:** An `htmltools::tagList()` object containing an interactive dashboard.

**See also:** `Merge_Validate()`, `Merge_SafeMerge()`, `Merge_PlotValidation()`

## `Merge_FragmentedRecords`

**Purpose:** Merge fragmented records into a single observation

**Canonical usage**
```r
Merge_FragmentedRecords(
  data,
  id_var = "subject",
  date_var = "date",
  session_var = "session",
  keep_session = TRUE,
  session_name = "first_session",
  n_rows_name = "n_rows_collapsed",
  arrange_desc_session = FALSE,
  empty_strings_to_na = TRUE,
  conflicts = c("warn", "error", "first")
)
```

**Description:** Merges multiple rows representing fragments of the same observation (e.g., participant visit, assessment session, study encounter, or questionnaire administration) into a single row by selecting the first non-missing value within each variable.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing fragmented records.
- `id_var`: Character string specifying the participant identifier variable. Default is `"subject"`.
- `date_var`: Character string specifying the visit or assessment date variable. Default is `"date"`.
- `session_var`: Character string specifying the session identifier variable used to order fragmented records. Default is `"session"`.
- `keep_session`: Logical. If `TRUE`, the first session value encountered within each group is retained. Default is `TRUE`.
- `session_name`: Character string specifying the name of the retained session variable. Default is `"first_session"`.
- `n_rows_name`: Character string specifying the name of the variable recording the number of rows merged. Default is `"n_rows_collapsed"`.
- `arrange_desc_session`: Logical. If `TRUE`, records are ordered by descending session number before merging. Default is `FALSE`.
- `empty_strings_to_na`: Logical. If `TRUE`, empty character strings are converted to missing values prior to merging. Default is `TRUE`.
- `df`: Deprecated (since 19.15.0). Use `data` instead.
- `conflicts`: Warn and keep the first nonmissing value ("warn"), stop on disagreement ("error"), or keep the first silently ("first").

**Returns:** A data frame containing one row per unique combination of `id_var` and `date_var`. Additional variables may include: n_rows_collapsedNumber of fragmented rows merged. first_sessionFirst session value retained, if `keep_session = TRUE`.

**See also:** `Merge_ByClosestTime()`, `Merge_Validate()`

## `Merge_PlotValidation`

**Purpose:** Plot merge validation diagnostics

**Canonical usage**
```r
Merge_PlotValidation(
  MergeObj,
  Plot = c("All", "Checks", "Coverage", "JoinAudit", "Agreement", "Conflicts"),
  interactive = TRUE
)
```

**Description:** Create diagnostic plots from a `Merge_Validate()` result. The plots show validation check status, key coverage, join-variable auditing, duplicate-variable agreement, and duplicate-variable conflict counts. Use this after running `Merge_Validate()` to quickly inspect whether a merged dataset appears trustworthy.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `MergeObj`: A list returned by `Merge_Validate()`.
- `Plot`: Character value specifying which plot to return. Options are `"All"`, `"Checks"`, `"Coverage"`, `"JoinAudit"`, `"Agreement"`, and `"Conflicts"`. Default is `"All"`.
- `interactive`: Logical; if `TRUE`, plots are converted to interactive `plotly` objects using `plotly::ggplotly()`. Default is `TRUE`.
- `Interactive`: Deprecated (since 19.15.0). Use `interactive` instead.

**Returns:** If `Plot = "All"`, a named list of plots. Otherwise, a single plot object. Plot objects are either `ggplot` objects or `plotly` htmlwidgets, depending on `Interactive`.

**See also:** `Merge_Validate()`, `Merge_SafeMerge()`, `Merge_ExploreValidation()`

## `Merge_SafeMerge`

**Purpose:** Safely merge two data frames with relationship-aware validation

**Canonical usage**
```r
Merge_SafeMerge(
  df_before,
  df_add,
  by,
  name,
  method = c("exact", "closest_time"),
  time_var_before = NULL,
  time_var_add = NULL,
  min_match_rate = 0.95,
  harmonize_keys = TRUE,
  key_parser = NULL,
  stop_on_failed_numeric = TRUE,
  expected_relationship = c("one-to-one", "many-to-one", "one-to-many", "many-to-many",
    "auto"),
  fail_on_new_duplicate_variables = TRUE,
  fail_on_inherited_duplicate_variables = FALSE,
  ...
)
```

**Description:** `Merge_SafeMerge()` performs a merge, validates its structure, logs merge metrics, and returns the merged data plus validation results. It is designed for reproducible database construction pipelines where row count, column count, key coverage, duplicate keys, expected merge relationships, and unresolved duplicate variables need to be audited every time the merge is run.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `df_before`: Data frame on the left side of the merge.
- `df_add`: Data frame to add to `df_before`.
- `by`: Character vector of merge key column names.
- `name`: Single character label used in the merge log and summary table.
- `method`: Merge method. `"exact"` uses `dplyr::left_join()`. `"closest_time"` uses `Merge_ByClosestTime()`.
- `time_var_before`: Required when `method = "closest_time"`. Time variable in `df_before`.
- `time_var_add`: Required when `method = "closest_time"`. Time variable in `df_add`.
- `min_match_rate`: Numeric between 0 and 1. Merges below this left-key match rate are marked as `"WARNING"` unless another structural blocker makes them `"FAIL"`.
- `harmonize_keys`: If `TRUE`, align the key types before merging. Character keys retain leading zeros. Import long IDs as text before merging.
- `key_parser`: Named functions applied to both sides. Use `list(ID = trimws)` to remove whitespace. The merge stops if parsing collapses distinct IDs within either source or discards a nonmissing value.
- `stop_on_failed_numeric`: If `TRUE`, stop when one key column is numeric and the two columns cannot both be converted to numbers.
- `expected_relationship`: Character. Expected relationship between `df_before` and `df_add` under `by`. Defaults to `"one-to-one"` to preserve strict historical behavior. One of: `"one-to-one"`: both sides should be unique by `by`. `"many-to-one"`: left side may repeat keys, right side should be unique. `"one-to-many"`: left side should be unique, right side may repeat. `"many-to-many"`: both sides may repeat. `"auto"`: infer and report relationship, but do not enforce it.
- `fail_on_new_duplicate_variables`: Logical. If `TRUE`, unresolved duplicate variable pairs introduced by the current merge cause the merge status to be `"FAIL"`. Default is `TRUE`.
- `fail_on_inherited_duplicate_variables`: Logical. If `TRUE`, unresolved duplicate variable pairs already present in `df_before` cause the merge status to be `"FAIL"`. Default is `FALSE`.
- `...`: Additional arguments passed to `Merge_ByClosestTime()` when `method = "closest_time"`.

**Returns:** A list with: `data`: Merged data frame. `validation`: Full validation object from `Merge_Validate()`, with additional current-merge-aware duplicate-variable diagnostics. `log`: One-row tibble containing merge log metrics. `summary`: A `knitr::kable()` summary table.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/merge-qc-workflow.htmlSee full example `Merge_Validate()`, `Merge_ExploreValidation()`, `Merge_PlotValidation()`

## `Merge_SummaryTable`

**Purpose:** Combine Merge_SafeMerge logs into a single summary table

**Canonical usage**
```r
Merge_SummaryTable(merge_log, flagged_only = FALSE)
```

**Description:** Bind the one-row verb$log tibbles produced by `Merge_SafeMerge()` into a single table, one row per merge, optionally filtered to merges that did not pass cleanly. Useful as an end-of-pipeline rollup after a sequence of merges.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `merge_log`: A list of verb$log tibbles from `Merge_SafeMerge()` results. Full `Merge_SafeMerge()` result objects are also accepted (the verb$log element is extracted automatically), as is a single log tibble.
- `flagged_only`: Logical. If `TRUE`, only rows with `Status != "PASS"` are returned. Default is `FALSE`.

**Returns:** A tibble with one row per merge and the same columns as a `Merge_SafeMerge()` verb$log tibble.

**See also:** `Merge_SafeMerge()`

## `Merge_Validate`

**Purpose:** Validate a merge between two source data frames and a merged result

**Canonical usage**
```r
Merge_Validate(
  LeftData,
  RightData,
  MergedData,
  keys,
  expected_relationship = c("one-to-one", "many-to-one", "one-to-many", "many-to-many",
    "auto")
)
```

**Description:** `Merge_Validate()` audits a completed merge by comparing the left/source data, right/add-on data, and merged result. It checks key coverage, key uniqueness, expected merge relationship, row inflation, overlapping non-key variables, unresolved `.x`/`.y` or verb_x/verb_y columns, and duplicated-variable conflicts.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `LeftData`: A data frame used as the left side of the merge.
- `RightData`: A data frame used as the right side of the merge.
- `MergedData`: A data frame produced by merging `LeftData` and `RightData`.
- `keys`: Character vector of merge key column names.
- `Keys`: Deprecated. Use `keys`.
- `expected_relationship`: Character. Expected relationship between `LeftData` and `RightData` under `keys`. Defaults to `"one-to-one"` to preserve strict historical behavior. One of: `"one-to-one"`: left keys and right keys should both be unique. `"many-to-one"`: left keys may repeat, right keys should be unique. This is common when merging participant-level data into a longitudinal participant-visit master table by `record_id`. `"one-to-many"`: left keys should be unique, right keys may repeat. `"many-to-many"`: both sides may repeat. This is allowed only when explicitly expected. `"auto"`: infer and report relationship, but do not fail solely because of duplicate keys or relationship type.

**Returns:** A list containing merge validation summaries, checks, relationship audits, duplicate-key audits, coverage tables, overlap audits, duplicated variable audits, conflict tables, and suggested actions.

**See also:** `Merge_ByClosestTime()`, `Merge_FragmentedRecords()`, `Merge_SafeMerge()`, `Merge_ExploreValidation()`

## `MScore_CreateObject`

**Purpose:** Calculate robust M-scores for numeric variables

**Canonical usage**
```r
MScore_CreateObject(
  data,
  variables = NULL,
  names_prefix = "M_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE,
  constant = 1.4826,
  ReturnCombinedData = TRUE
)
```

**Description:** Calculate median/MAD-based M-scores for selected numeric variables and return both the transformed data and the parameters needed to review or reuse the transformation.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of numeric variables to transform. If `NULL`, numeric variables are detected with `GetNumVars()`. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `names_prefix`: Prefix for generated M-score columns.
- `RetainLabels`: Logical; keep variable labels when possible.
- `RenameLabels`: Logical; rename generated labels when labels are retained.
- `center`: Logical; subtract the median before scaling.
- `scale`: Logical; divide by the median absolute deviation.
- `constant`: Scaling constant passed to `stats::mad()`.
- `df`: Deprecated (since 19.15.0). Use `data` instead.
- `ReturnCombinedData`: Set to `FALSE` to omit the original data and return only the scores and their settings. The default is `TRUE`.

**Returns:** An object of class `"MScoreObj"`, a list with: `Scores` and `MScores` contain the calculated scores. `ScoreNames` gives the column names in variable order. If a name is already in use, a suffix such as verb_2 or verb_3 is added. `CombinedData` and `DataWithM` contain the original data with the scores appended. Both are `NULL` when `ReturnCombinedData = FALSE`. `NamesPrefix` records the prefix used for the scores. `Parameters`: data frame with `Variable`, `N`, `Median`, and `MAD` `Center`: logical flag used `Scale`: logical flag used `Constant`: MAD scaling constant used

**See also:** `MScore_Project()`, `ZScore_CreateObject()`, `PlotZScore()`

## `MScore_Project`

**Purpose:** Apply reference medians and median absolute deviations to new observations

**Canonical usage**
```r
MScore_Project(data, parameters, ReturnCombinedData = TRUE)
```

**Description:** Use the same reference scale at each visit. A change from baseline can disappear if each visit is centered on its own median.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the original measurement columns.
- `parameters`: A fitted `MScore_CreateObject()` result. The original centering, scaling and ordered level ranks are reused.
- `ReturnCombinedData`: Append the score columns to the original data. Set to FALSE to return just the scores and their settings.

**Returns:** An MScoreObj with Scores, MScores, ScoreNames, Parameters and the fitted settings. CombinedData and DataWithM preserve input rows and are NULL if not requested. Parameters describes the reference sample. A zero or missing reference MAD gives missing scores when scaling.

**See also:** `ZScore_Project()`

## `MultivariableRegressionTable`

**Purpose:** Multivariable regression table

**Canonical usage**
```r
MultivariableRegressionTable(
  data,
  outcome_vars,
  predictor_vars,
  covariates = NULL,
  standardize = TRUE,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  FDR = TRUE,
  FDRAlpha = 0.05,
  IncludeTrendSymbol = FALSE,
  Method = c("lm", "ridge", "lasso", "elasticnet"),
  CVFolds = 10,
  Lambda = c("lambda.min", "lambda.1se"),
  seed = 23492L,
  MissingDataStrategy = c("complete_cases", "drop_sparse_impute", "impute",
    "drop_sparse_complete_cases"),
  MaxMissingPredictor = 0.3,
  ImputeMethod = c("median_mode"),
  MinCompleteCases = NULL,
  outcome_modes = "auto",
  reference_levels = NULL,
  binary_subsets = NULL,
  Pthresh = 0.05,
  PVar = "PValue",
  id_var = NULL
)
```

**Description:** Fit each outcome with all selected predictors and covariates together. Use the compact table for reporting and the coefficient table to inspect individual factor contrasts.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing outcomes, predictors, and covariates.
- `outcome_vars`: Character vector of outcome variable names.
- `predictor_vars`: Character vector of predictor variable names.
- `covariates`: Optional character vector of covariate variable names. Covariates are treated as mandatory adjustments: for penalized methods (`"ridge"`, `"lasso"`, `"elasticnet"`) they are exempted from the penalty (`penalty.factor = 0`), so they are never shrunk or selected out of the model.
- `standardize`: Defaults to `TRUE`. Set `standardize = FALSE` to report effects in the original continuous-variable units. Check the coefficient scale and reference levels before interpreting the model.
- `Relabel`: Logical. If `TRUE`, use variable labels from `sjlabelled` when available.
- `TreatOrdinalAs`: How ordinal outcomes and predictors are handled.
- `FDR`: Logical. If `TRUE`, calculate FDR-adjusted p-values for ordinary regression terms. BH covers all estimable non-intercept coefficients across outcomes, including covariates. Compact tables show the first coefficient per predictor (`Coefficient`), not a joint factor test. See `Results` for all contrasts.
- `FDRAlpha`: Legacy significance-threshold alias, retained in metadata. An explicitly supplied `Pthresh` takes precedence; `PVar` selects the p-value source.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Method`: Regression method. One of `"lm"`, `"ridge"`, `"lasso"`, or `"elasticnet"`.
- `CVFolds`: Number of cross-validation folds for penalized models.
- `Lambda`: Lambda selection rule for penalized models. One of `"lambda.min"` or `"lambda.1se"`.
- `seed`: Random seed used for deterministic cross-validation folds.
- `MissingDataStrategy`: Default `"complete_cases"` retains requested terms and removes incomplete rows per outcome. Review exclusions for selection bias. `"drop_sparse_impute"` restores the previous default. Single imputation can bias adjusted effects and understates uncertainty in the missing values.
- `MaxMissingPredictor`: Maximum allowed missingness proportion for predictors and covariates before they are dropped by sparse-drop strategies. Default is `0.30`.
- `ImputeMethod`: Imputation method for predictor/covariate missingness. Currently `"median_mode"`: median for numeric variables and mode for factor, character, and logical variables.
- `MinCompleteCases`: Optional minimum number of modeling rows required after missing-data handling.
- `outcome_modes`: Multi-category outcome strategy. Supply a single `"auto"` or a named character vector whose values are `"auto"`, `"multinomial"`, `"ordinal"`, `"one_vs_rest"`, `"binary_subset"`, or `"skip"`. In automatic mode, ordered factors use proportional-odds regression and unordered factors use multinomial regression.
- `reference_levels`: Optional named character vector giving reference levels for categorical outcomes. Unspecified outcomes use their first retained factor level.
- `binary_subsets`: Optional named list. Each outcome assigned `"binary_subset"` must have exactly two level names here, ordered as reference then event.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `OutcomeVars`: Deprecated (since 19.15.0). Use `outcome_vars` instead.
- `PredictorVars`: Deprecated (since 19.15.0). Use `predictor_vars` instead.
- `Covars`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `Standardize`: Deprecated. Use `standardize`.
- `id_var`: Optional participant ID column. For penalized regression all visits from the same participant stay in one tuning fold. Check `Fold` in `Metadata$AnalysisSettings$Tuning` for the assignment in model row order. This changes fold assignment only. Imputation still precedes tuning.

**Returns:** `fit$Results` contains the coefficient-level results. `fit$LargeTable` shows one coefficient per predictor and outcome contrast, including covariates. Check `Coefficient` to see which factor contrast is displayed. `fit$FormattedTable` reports predictors only. For ordinary models, BH includes the estimable non-intercept coefficients across outcomes, including covariates. Check verb$ModelSummary and verb$Diagnostics for failed fits. The other components are verb$Models, verb$RegressionMatrix, verb$VariableImportanceMatrix, verb$Predictions, verb$Multicollinearity, verb$Plots and verb$Metadata.

**See also:** `MakeUnivariateRegressionTable()`, `PlotBetaProfile()`, `PlotForestFromTable()`

## `NormativeTScore_Apply`

**Purpose:** Apply a normative T-score model to new data

**Canonical usage**
```r
NormativeTScore_Apply(
  data,
  normative_obj,
  score_prefix = "Norm"
)
```

**Description:** Calculate predicted scores, z-scores and T-scores using the model and transformations saved by `NormativeTScore_CreateModel()`.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the test variable, count variable, and all predictors required by the normative model.
- `normative_obj`: A list returned by `NormativeTScore_CreateModel()`.
- `score_prefix`: A character string prefix used when naming output columns. Defaults to `"Norm"`.
- `df`: Deprecated (since 19.15.0). Use `data` instead.

**Returns:** A tibble containing the original data plus scored columns, each named using the `score_prefix` string as a prefix: verbscore_prefixRawThe raw input score. verbscore_prefixScaledThe transformed analysis-scale score. verbscore_prefixPredictedThe predicted score from the normative model. verbscore_prefixZThe z-score. verbscore_prefixTThe T-score. Existing columns are preserved. Use `attr(result, "ScoreNames")` for the generated names and `attr(result, "Diagnostics")` to identify extrapolation, missing predictors or categories absent from the reference sample. `attr(result, "Diagnostics")` also distinguishes missing measurements from invalid transformations. `Scored` indicates whether the T-score is finite. Predictions outside a numeric reference range are retained. Unseen categories receive missing predictions and scores.

**See also:** `NormativeTScore_CreateModel()`, `ZScore_CreateObject()`

## `NormativeTScore_CreateModel`

**Purpose:** Create normative T-scores from a regression model

**Canonical usage**
```r
NormativeTScore_CreateModel(
  data,
  test_var,
  count_var,
  covariates,
  reference_var,
  reference_value,
  include_practice_effect = FALSE,
  baseline_count_value = 1,
  reverse_score = FALSE,
  convert_seconds = FALSE,
  seconds_divisor = 1000,
  log_transform = TRUE,
  codebook = NULL,
  return_plots = TRUE
)
```

**Description:** Fits a normative regression model in a user-defined reference subgroup and uses the model residual standard deviation to convert observed scores into z-scores and T-scores. This is useful for creating demographically adjusted cognitive norms with optional practice effect adjustment and optional preprocessing such as unit conversion, log transformation, and reverse scoring.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the test variable, count variable, reference group variable, and covariates.
- `test_var`: A character string naming the raw test score variable.
- `count_var`: A character string naming the visit count or practice count variable.
- `covariates`: A character vector of covariate column names to include in the normative model.
- `reference_var`: A character string naming the variable used to define the normative reference group.
- `reference_value`: The value of `reference_var` that defines the normative reference group.
- `include_practice_effect`: Logical. If `TRUE`, `count_var` is included as a predictor and the model is fit using all available visits in the reference group. If `FALSE`, the model is fit only on rows where `count_var == baseline_count_value`.
- `baseline_count_value`: The value of `count_var` used to define the baseline visit when `include_practice_effect = FALSE`. Defaults to `1`.
- `reverse_score`: Logical. If `TRUE`, the analysis-scale score is multiplied by `-1` so that higher values reflect better performance.
- `convert_seconds`: Logical. If `TRUE`, the raw score is divided by `seconds_divisor` before further processing.
- `seconds_divisor`: Numeric divisor used when `convert_seconds = TRUE`. Defaults to `1000`.
- `log_transform`: Logical. If `TRUE`, applies `log10()` to the analysis score after optional unit conversion and before optional reverse scoring.
- `codebook`: Optional data frame with columns `Variable` and `Label`. If supplied, plot labels use variable labels when available.
- `return_plots`: Logical. If `TRUE`, returns a list of diagnostic plots.
- `df`: Deprecated (since 19.15.0). Use `data` instead.

**Returns:** A list with the following elements: dataA tibble containing the original data plus `NormRaw`, `NormScaled`, `NormPredicted`, `NormZ`, and `NormT`. modelThe fitted `lm` object. model_summaryA tibble of coefficient estimates. model_fitA one-row tibble containing model fit statistics. training_dataThe rows used to fit the normative model. plotsA named list of ggplot objects when `return_plots = TRUE`. settingsA list of preprocessing and modeling settings used.

**See also:** `NormativeTScore_Apply()`, `ZScore_CreateObject()`

## `Pathway_CalculateOverlap`

**Purpose:** Calculate overlap between pathways

**Canonical usage**
```r
Pathway_CalculateOverlap(
  data,
  pathway_var,
  member_var,
  similarity_method = c("jaccard", "overlap", "count"),
  min_shared_members = 1L,
  member_subset = NULL,
  cluster_cutoff = NULL
)
```

**Description:** Compare the genes, proteins or metabolites in each pair of pathways.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with one row per pathway and feature combination. Repeat the pathway name for each member. Repeat the feature ID if it belongs to more than one pathway. Use the same identifiers throughout. Duplicate memberships count once. Blank and missing IDs are excluded.
- `pathway_var, member_var`: Names of the pathway and feature columns in `data`.
- `similarity_method`: Use `"jaccard"` for the fraction of all distinct features shared, `"overlap"` for the fraction of the smaller pathway shared or `"count"` for the number shared.
- `min_shared_members`: Minimum number of shared features for a pair to appear in the edge table. This filter does not determine cluster membership.
- `member_subset`: Optional vector of feature IDs. Restrict both pathways to these features before calculating overlap.
- `cluster_cutoff`: Set a similarity cutoff between 0 (exclusive) and 1 (inclusive) to group pathways by complete linkage. Use `"jaccard"` or `"overlap"` for clustering. The default, NULL, returns a pairwise table.

**Returns:** By default, a table with `From`, `To`, `SharedCount`, `Weight` and a list of shared `Members`. With `cluster_cutoff`, a list containing `nodes`, `edges`, the `Similarity` matrix, pathway `Members` and `Parameters`. Pass this list to `Pathway_PlotOverlapNetwork()`.

**See also:** `Pathway_PlotOverlapNetwork()`, `Pathway_PlotEnrichment()`

## `Pathway_PlotEnrichment`

**Purpose:** Plot pathway enrichment from a standardized results table

**Canonical usage**
```r
Pathway_PlotEnrichment(
  data,
  pathway_var,
  effect_var,
  metric_var = "FDR",
  plot_type = c("bubble", "barplot", "matrix", "volcano"),
  size_var = NULL,
  outcome_var = NULL,
  outline_metric = metric_var,
  cutoff = 0.05,
  signed = FALSE,
  fill_var = metric_var,
  outline_width = 0.65,
  tooltip_var = NULL,
  reorder = TRUE,
  collection_var = NULL,
  max_pathways = NULL,
  wrap_width = NULL,
  limits = NULL
)
```

**Description:** Plot enrichment results from a table with one row per pathway or pathway and outcome. Use a matrix to compare effects across outcomes.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: One row per pathway or pathway and outcome.
- `pathway_var, effect_var, metric_var`: Display label, numeric effect and significance columns.
- `plot_type`: Plot geometry.
- `size_var, outcome_var`: Optional size column or required matrix outcome column.
- `outline_metric, cutoff`: Significance column and inclusive threshold for outlines.
- `signed`: Draw a zero reference for signed bar plots.
- `fill_var`: Column used for bar color.
- `outline_width`: Width of significant bar borders. Specify explicitly to outline significant points.
- `tooltip_var`: Optional tooltip for interactive conversion.
- `reorder`: Order by effect for dot and bar plots.
- `collection_var`: Optional column to split into a named plot list.
- `max_pathways, wrap_width`: Maximum unique sets ordered by lowest metric and optional label width.
- `limits`: Optional list of manual `x_limits`, `y_limits`, `size_limits` and `color_limits`. For automatic limits across panels, use `AssemblePlots()`.

**Returns:** A ggplot without filtering the supplied results.

**See also:** `Pathway_CalculateOverlap()`, `Pathway_PlotOverlapNetwork()`

## `Pathway_PlotOverlapNetwork`

**Purpose:** Plot overlap between pathways

**Canonical usage**
```r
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

**Description:** Show which pathways share genes, proteins or metabolites.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `network_data`: A list returned by `Pathway_CalculateOverlap()` with `cluster_cutoff` specified. Its default pairwise table alone is insufficient. To supply your own network, use a list with two data frames named `nodes` and `edges`. Each row of `nodes` identifies one pathway by `Pathway` or `PathwayID`. Optional `PathwayName` values are used as labels. Each row of `edges` gives two matching IDs (`From`, `To`) and their numeric `Weight`. Alternatively use `Source`, `Target` and `Similarity`.
- `seed`: Seed for the network layout.
- `color_var, size_var`: Node columns for colour (numeric centered at zero or discrete) and size.
- `layout, edge_width, wrap_width`: Force-directed fr or circle, optional edge width range and label width.
- `include, keep_isolates, representatives_only`: Optional node IDs, retain isolated nodes, or restrict to cluster representatives identified in the `Representative` column of `nodes`.
- `return_data`: Return Plot, included nodes and edges and excluded IDs.

**Returns:** A network plot. With `return_data = TRUE`, a list containing `Plot`, the displayed `nodes` and `edges`, and the `Excluded` pathway IDs.

**See also:** `Pathway_CalculateOverlap()`, `Pathway_PlotEnrichment()`

## `PCA_CreateObject`

**Purpose:** Create a reusable PCA object and visualizations

**Canonical usage**
```r
PCA_CreateObject(
  data,
  variables,
  VariableCategories = NULL,
  Relabel = TRUE,
  variance_threshold = 0.85,
  scale = TRUE,
  center = TRUE,
  Ordinal = NULL,
  n_components = NULL,
  Mode = c("classic", "omics"),
  backend = c("psych", "prcomp", "irlba"),
  rotate = c("varimax", "none"),
  maxComponents = 20,
  maxScreeComponents = 20,
  VarianceFilter = NULL,
  VarianceFilterMethod = c("top_n", "variance_quantile"),
  MissingnessWarningThreshold = 0.2,
  ParticipantMissingnessWarningThreshold = 0.2,
  MissingDataStrategy = c("complete_cases", "impute", "stop"),
  ImputeMethod = c("missRanger", "median"),
  MaxMissingForImputation = 0.2,
  ImputeRowsWithAllMissing = FALSE,
  suppress_warnings = FALSE,
  seed = 23492L,
  ReturnCombinedData = TRUE,
  TreatOrdinalAs = "Continuous"
)
```

**Description:** Perform principal component analysis (PCA) on specified variables and return reusable PCA results, scores, loading tables, combined data, and plots.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables for PCA.
- `variables`: Character vector of raw variable names to include in PCA.
- `VariableCategories`: Optional vector used to color variables in the lollipop plot and mark rows in the loading heatmap. If supplied, it should be the same length and order as `variables`.
- `Relabel`: Logical. If `TRUE`, variable labels are used in output tables and plots when available. If `FALSE`, raw variable names are used. Default is `TRUE`.
- `variance_threshold`: Numeric threshold for cumulative variance used to select the number of components when `n_components = NULL`. Default is `0.85`.
- `scale`: Logical. If `TRUE`, variables are scaled by their standard deviation before PCA. Default is `TRUE`.
- `center`: Logical. If `TRUE`, variables are centered before PCA. Default is `TRUE`.
- `Ordinal`: Set to TRUE to include ordered factors or FALSE to exclude them.
- `n_components`: Optional integer number of components to retain. If `NULL`, the number is selected using `variance_threshold`.
- `Mode`: Character. Either `"classic"` or `"omics"`. `"classic"` preserves the original `psych::principal()` behavior. `"omics"` uses capped PCA logic for higher-dimensional data.
- `backend`: Character. PCA backend to use. Options are `"psych"`, `"prcomp"`, and `"irlba"`. Default is `"psych"` for compatibility.
- `rotate`: Character. Rotation method. Options are `"varimax"` and `"none"`. Default is `"varimax"`.
- `maxComponents`: Integer. Maximum number of final components to retain in `"omics"` mode when `n_components = NULL`. Default is `20`.
- `maxScreeComponents`: Integer. Maximum number of components used to estimate and plot the scree curve in `"omics"` mode. Default is `20`.
- `VarianceFilter`: Optional numeric value for variance filtering before PCA in `"omics"` mode. If `VarianceFilterMethod = "top_n"`, keeps the top `VarianceFilter` measurements with the largest variances. If `VarianceFilterMethod = "variance_quantile"`, keeps variables with variance at or above the specified quantile.
- `VarianceFilterMethod`: Character. Either `"top_n"` or `"variance_quantile"`. Default is `"top_n"`.
- `MissingnessWarningThreshold`: Numeric threshold for warning about variable-level missingness. Default is `0.20`.
- `ParticipantMissingnessWarningThreshold`: Numeric threshold for warning about participant-level missingness. Default is `0.20`.
- `MissingDataStrategy`: Character. Missing-data handling strategy. Options are `"complete_cases"`, `"impute"`, and `"stop"`. Default is `"complete_cases"`, which fits PCA only on rows complete across the final PCA variables and returns `NA` PCA scores for incomplete rows.
- `ImputeMethod`: Character. Missing-data imputation method used only when `MissingDataStrategy = "impute"`. Options are `"missRanger"` and `"median"`. Default is `"missRanger"`.
- `MaxMissingForImputation`: Numeric value between 0 and 1. When `MissingDataStrategy = "impute"`, rows with missingness greater than this value across the final PCA variables are excluded from PCA scoring and receive `NA` component scores. Default is `0.20`, meaning rows can be imputed if at least 80 percent of PCA variables are observed.
- `ImputeRowsWithAllMissing`: Logical. If `FALSE`, rows with 100 percent missingness across PCA variables are not imputed even if `MaxMissingForImputation = 1`. Default is `FALSE`.
- `suppress_warnings`: Logical. If `TRUE`, suppresses PCA-specific warning messages from this function. Default is `FALSE`.
- `imputeMethod`: Deprecated (since 19.15.0). Use `ImputeMethod` instead. If supplied, it sets `ImputeMethod` and uses `MissingDataStrategy = "impute"` unless `MissingDataStrategy` was explicitly set.
- `seed`: Random seed for imputation, default 23492L.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Excluded rows retain NA scores. Existing columns are preserved. New names receive suffixes such as verb_2 on conflict. See `ScoreNames` for the final names. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
- `VarsToReduce`: Deprecated. Use `variables`.
- `minThresh`: Deprecated. Use `variance_threshold`.
- `numComponents`: Deprecated. Use `n_components`.
- `TreatOrdinalAs`: Use ordered level ranks. The fitted object stores these scores for `PCA_Project()`. Options are `"Continuous"`, `"Exclude"`. Supply only one ordinal option.
- `SuppressWarnings`: Deprecated. Use `suppress_warnings`.

**Returns:** A list with the following elements: p_screeA ggplot scree and cumulative variance plot. pcaresultsThe PCA result object. In `"classic"` mode this is a `psych::principal()` result after `psych::fa.sort()`. In `"omics"` mode with `"prcomp"` or `"irlba"`, this is a harmonized list containing loadings, scores, scoring weights (matching PCA_Project), variance information, backend, mode, and rotation. LoadingTableA data frame of component loadings with raw variable names, labels, and duplicate-safe plot labels. ScoresA data frame of component scores aligned to the original row order of `Data`. Rows not used for PCA scoring receive `NA` scores. CombinedDataThe original input data with component scores appended. LoadingHeatmapA ggplot of all retained loadings. Color indicates direction and magnitude. Optional dots show variable categories. LollipopA ggplot lollipop loading plot. ScaleParamsA list containing centering and scaling parameters. VarsUsedCharacter vector of variables actually used in PCA after preprocessing. VarianceTableA variance table used for optional omics variance filtering, or `NULL`. PreprocessingA list documenting variables dropped during preprocessing, missingness summaries, rows used for PCA, rows excluded from PCA, and rows imputed. ModeThe PCA mode used. BackendThe PCA backend used. CenterLogical flag indicating whether centering was used. ScaleLogical flag indicating whether scaling was used.

**See also:** `FeatureSet_AnnotateSignatures()`, `FeatureSet_AnalyzeORA()`, `MCA_CreateObject()`, `CreateClusterModel_MCA_MClust()`

## `PCA_ExtractComponentSummary`

**Purpose:** Extract PCA component summaries

**Canonical usage**
```r
PCA_ExtractComponentSummary(
  PCAObject,
  loading_threshold = 0.4,
  top_n = NULL,
  use_labels = TRUE,
  html_format = TRUE
)
```

**Description:** List the variables with the largest absolute loadings for each component from `PCA_CreateObject()`. The default cutoff is `abs(loading) >= 0.4`.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `PCAObject`: Output object from PCA_CreateObject().
- `loading_threshold`: Minimum absolute loading required for inclusion. Default is 0.4.
- `top_n`: Optional maximum number of contributors per component. If NULL, all contributors above threshold are retained.
- `use_labels`: Logical indicating whether variable labels should be used when available. Default TRUE.
- `html_format`: Logical indicating whether negative contributors should be formatted using red HTML text. Default TRUE.

**Returns:** A list containing: LongTable A tidy tibble with one row per contributor. SummaryTable A compact tibble with one row per component and comma-separated contributor summaries. SummaryTableLines A compact tibble with one row per component and line-separated contributor summaries. FormattedSummaryTable A formatted gt table with comma-separated contributors. FormattedSummaryTableLines A formatted gt table with line-separated contributors.

**See also:** `PCA_CreateObject()`, `PCA_Project()`, `PCA_Plot()`

## `PCA_Plot`

**Purpose:** Plot PCA scores

**Canonical usage**
```r
PCA_Plot(
  PCAObj,
  Var = NULL,
  t = "NULL",
  HoverVar = NULL,
  HoverVars = NULL,
  component_indices = NULL,
  Mode = c("auto", "3D", "2D"),
  ColorType = c("auto", "factor", "continuous"),
  Relabel = TRUE,
  title = NULL
)
```

**Description:** Create an interactive 2D or 3D Plotly scatter plot from a PCA object created by `PCA_CreateObject()`.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `PCAObj`: A PCA object returned by `PCA_CreateObject()`. Must contain `Scores`. Grouping and hover labels require `CombinedData`.
- `Var`: Optional character string naming a variable in `PCAObj$CombinedData` used to color points. Default is `NULL`.
- `t`: Deprecated compatibility argument for color type. Use `ColorType` instead. If set to `"Factor"`, `Var` is treated as categorical. Any other value treats `Var` as continuous. Default is `"NULL"`.
- `HoverVar`: Optional character string naming one variable in `PCAObj$CombinedData` to display in hover text. Retained for backward compatibility. Prefer `HoverVars` for new code. Default is `NULL`.
- `HoverVars`: Optional character vector naming one or more variables in `PCAObj$CombinedData` to display in hover text. If `NULL`, row number is shown. Default is `NULL`.
- `component_indices`: Optional character or numeric vector specifying which score columns to plot. Supply two components for 2D or three components for 3D. If `NULL`, the first three score columns are used.
- `Mode`: Character. Either `"auto"`, `"3D"`, or `"2D"`. If `"auto"`, the plot dimension is inferred from `component_indices`. If `component_indices = NULL`, `"auto"` defaults to 3D. Default is `"auto"`.
- `ColorType`: Character. Either `"auto"`, `"factor"`, or `"continuous"`. `"auto"` treats character, factor, logical, and labelled variables as categorical and numeric variables as continuous. Default is `"auto"`.
- `Relabel`: Logical. If `TRUE`, labels attached to hover variables are used in hover text when available. If `FALSE`, raw variable names are used. Default is `TRUE`.
- `title`: Optional plot title. Default is `NULL`, which produces no title.
- `Components`: Deprecated. Use `component_indices`.
- `Title`: Deprecated. Use `title`.

**Returns:** A Plotly htmlwidget.

**See also:** `PCA_CreateObject()`, `PCA_Project()`, `PCA_ExtractComponentSummary()`

## `PCA_Project`

**Purpose:** Project PCA scores onto new data

**Canonical usage**
```r
PCA_Project(
  data,
  variables = NULL,
  PCAInput,
  InputType = c("PCAObj", "LoadingTable"),
  center = TRUE,
  scale = TRUE,
  require_all_vars = FALSE,
  ReturnCombinedData = TRUE
)
```

**Description:** Apply a fitted PCA solution to new observations. Use the full `PCA_CreateObject()` result to reuse the training means, scales and scoring weights. Set `require_all_vars = TRUE` when every fitted feature must be present.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame on which to project PCA scores. Fitted objects retain the training ranks for ordered levels. With a loading table, supply ordered factors with the same levels in the same order as the training data.
- `variables`: Optional character vector of variable names to use. If NULL, uses all variables that appear in both Data and the PCA solution.
- `PCAInput`: Either: the full object returned by PCA_CreateObject (when InputType = "PCAObj"), or a loading table like PCA_CreateObject()$LoadingTable (when InputType = "LoadingTable").
- `InputType`: `"PCAObj"` uses the stored scoring information. `"LoadingTable"` uses loadings and calculates any requested centering and scaling from the new data. Scores from the two paths can differ.
- `center`: Logical; only used when InputType is "LoadingTable". For "PCAObj", the centering choice is taken from PCAInput$ScaleParams$center and this argument is ignored (with a warning if it conflicts).
- `scale`: Logical; only used when InputType is "LoadingTable". For "PCAObj", the scaling choice is taken from PCAInput$ScaleParams$scale and this argument is ignored (with a warning if it conflicts).
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `require_all_vars`: If `TRUE`, require every fitted PCA variable for projection and reject nonnumeric variables. The default `FALSE` retains the historical partial-variable behavior.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Projections use the fitted score names. Excluded rows retain NA scores. If a column already exists, the score gets a suffix such as verb_2. See `ScoreNames`. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
- `VarsToReduce`: Deprecated. Use `variables`.

**Returns:** A list with: ScoresData frame of projected PCA scores. CombinedDataOriginal Data with scores appended as new columns. LoadingsUsedMatrix of loadings used for projection. PCAObjPCA object used (if InputType is "PCAObj"), otherwise NULL. VarsUsedVariables used from Data for projection. CenterLogical flag indicating whether centering was applied for projection. ScaleLogical flag indicating whether scaling was applied for projection.

**See also:** `PCA_CreateObject()`, `PCA_Plot()`, `PCA_ExtractComponentSummary()`

## `PEER_CreateObject`

**Purpose:** Estimate PEER factors

**Canonical usage**
```r
PEER_CreateObject(
  data,
  variables = NULL,
  numFactors = NULL,
  covariates = NULL,
  Relabel = TRUE,
  scale = TRUE,
  MissingDataStrategy = c("complete_cases", "stop"),
  ReturnCombinedData = TRUE
)
```

**Description:** Fits the optional PMBio peer R package to centered numeric measurements. Use `PEER_Project()` for approximate scoring of new observations. ProjectionAgreement compares fitted and approximate scores on the training rows. Factor relevance is inverse ARD precision, not percent variance explained.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Wide data frame. Input order is retained.
- `variables`: Distinct numeric measurement column names. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `numFactors`: Number of hidden factors requested for fitting.
- `covariates`: Optional numeric adjustment columns. Dummy-code factors first.
- `Relabel`: Use variable labels in plots when available.
- `scale`: Standardize measurements using training standard deviations.
- `MissingDataStrategy`: Exclude incomplete rows or stop. Only measurements and explicit adjustment columns determine eligibility.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Excluded rows retain NA scores. Existing columns are preserved. New names receive suffixes such as verb_2 on conflict. See `ScoreNames` for the final names. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
- `VarsToReduce`: Deprecated. Use `variables`.

**Returns:** A list with Scores, CombinedData, VarsUsed, Preprocessing, and Mode. Training adds LoadingTable, FactorTable, ProjectionAgreement, Model, p_relevance, Lollipop, and p_convergence. No external pointer is required.

**See also:** `PEER_Project()`, `PlotEmbedding()`

## `PEER_Project`

**Purpose:** Project PEER scores onto new data

**Canonical usage**
```r
PEER_Project(data, PEERInput, ReturnCombinedData = TRUE)
```

**Description:** Uses the fitted feature order, scaling and missing-data policy without refitting. All training features and adjustment columns are required. The peer package is only needed for fitting. Review the training ProjectionAgreement before use. Projection uses a unit normal factor prior and fixed training posterior mean weights and noise precisions. It ignores weight uncertainty and holds known covariates fixed. Scores are approximate and may differ from fitted scores.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame of new observations.
- `PEERInput`: Full fitted object from `PEER_CreateObject()`.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Projections use the fitted score names. Excluded rows retain NA scores. If a column already exists, the score gets a suffix such as verb_2. See `ScoreNames`. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.

**Returns:** A ProjectPEERObj with Scores, CombinedData, LoadingsUsed, PEERObj, VarsUsed, Center, Scale, Preprocessing and Mode. Excluded rows retain NA scores.

**See also:** `PEER_CreateObject()`, `PlotEmbedding()`

## `Plot2GroupStats`

**Purpose:** Compare two groups across several variables

**Canonical usage**
```r
Plot2GroupStats(
  data,
  variables = NULL,
  VariableCategories = NULL,
  impClust,
  normalClust,
  group_var,
  max_missing = 0.8,
  max_levels = 10,
  x_axis = c("signed_logp", "signed_effect", "effect", "logp"),
  sort_by = c("q", "p", "effect", "signed_logp", "signed_effect", "none"),
  mct_args = list(),
  palette = NULL,
  point_size = 3.5,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  continuity_correction = FALSE,
  CategoryColumn = "Category"
)
```

**Description:** Plot p-values or effect sizes from `MakeComparisonTable()`. On a signed axis, positive values indicate higher values or ranks in the second group. Shape shows the selected p-value category. Color shows the variable category if supplied, or the BH-adjusted p-value category. Set `PVar = "PValueFDR"` for BH-adjusted log axes, shapes and labels.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame or a saved two-group `MakeComparisonTable()` result. A saved comparison supplies the group order, tests, effect sizes and adjusted p-values. Use `variables` to plot a subset.
- `variables`: character vector of variables to analyze
- `VariableCategories`: A codebook with a `Variable` column, a vector named by variable, or a vector in the same order as the requested variables.
- `impClust, normalClust`: Select the two groups in raw data. Factors keep their level order. For character groups the order is `normalClust`, then `impClust`. Omit both arguments when plotting a saved comparison.
- `group_var`: column name in `Data` holding the group labels
- `max_missing`: drop vars with > this fraction missing (default 0.80)
- `max_levels`: drop factors with > this many levels (default 10)
- `label_q`: Deprecated. Use `Pthresh` and choose the p-value column with `PVar`.
- `x_axis`: one of c("signed_logp","signed_effect","effect","logp")
- `sort_by`: one of c("q","p","effect","signed_logp","signed_effect","none")
- `mct_args`: Additional arguments for `MakeComparisonTable()` with raw data, such as `list(covariates = "age")`. Include the covariates in `data`. Only list the outcomes in `variables`.
- `palette`: Optional paletteer palette string for category colors. When `NULL` (the default), the SciDataReportR palette is used. Passing a paletteer string such as `"pals::alphabet"` still works as before.
- `point_size`: numeric constant for point size (default 3.5)
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `GroupVar`: Deprecated (since 19.15.0). Use `group_var` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `missing_threshold`: Deprecated. Use `max_missing`.
- `TreatOrdinalAs`: Use ordered levels as groups for outcomes by default. Use `"Continuous"` to analyze their ranks (1, 2, 3, ...), or `"Both"` to return separate categorical and rank results.
- `continuity_correction`: Apply Yates' correction to two-by-two chi-squared p-values (default `FALSE`). This does not affect Cramer's V or Fisher's exact test. Use the same setting when comparing functions.
- `CategoryColumn`: Column in the codebook used to color the points. Defaults to `"Category"`. Use `"Subcategory"` for the biomarker examples.

**Returns:** A list with the plot, table, pvaltable, data_used, Results and Metadata. For saved comparisons `data_used` is NULL. Use verb$Results for the original estimates and p-values. Outcomes without a direction are omitted from signed axes. Use `x_axis = "logp"` to include them.

**See also:** `PlotPValueComparisons()`, `MakeComparisonTable()`

## `PlotAnovaRelationshipsMatrix`

**Purpose:** Plot ANOVA Relationships Matrix

**Canonical usage**
```r
PlotAnovaRelationshipsMatrix(
  data,
  CatVars,
  ContVars,
  covariates = NULL,
  Relabel = TRUE,
  Parametric = TRUE,
  Ordinal = NULL,
  min_n = 4,
  eps = 1e-08,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "ByRole"
)
```

**Description:** Compare each continuous outcome across levels of each categorical variable. Use ANOVA by default, ANCOVA for covariate-adjusted comparisons, or `Parametric = FALSE` for unadjusted Kruskal–Wallis tests.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the variables of interest.
- `CatVars`: Character vector of categorical variable names.
- `ContVars`: Character vector of continuous variable names.
- `covariates`: Optional character vector of covariate names for ANCOVA analysis.
- `Relabel`: Logical indicating whether to relabel variables with their labels (default is TRUE).
- `Parametric`: Logical indicating whether to use parametric (ANOVA) or non-parametric (Kruskal-Wallis) tests (default is TRUE).
- `Ordinal`: Set to TRUE to include ordered factors or FALSE to exclude them.
- `min_n`: Minimum number of complete observations required for a tested relationship.
- `eps`: Skip comparisons with an outcome SD at or below this tolerance. Parametric fits also require a finite residual sum of squares above the tolerance.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `fdr_scope`: Use `"matrix"` for all displayed group effects, `"per_outcome"` across `CatVars` within one continuous outcome, or `"per_predictor"` across `ContVars` within one categorical variable. Covariate terms are excluded.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Covariates`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `TreatOrdinalAs`: Keep groups in `CatVars` and use ordered level ranks in `ContVars`. Options are `"ByRole"`, `"Exclude"`. Supply only one ordinal option.

**Returns:** `fit$Unadjusted` and `fit$FDRCorrected` each contain verb$plot and verb$PvalTable. Use `fit$FDRCorrected$plot` for BH-adjusted results. `fit$p` and `fit$p_fdr` are aliases for the two lists. Use `fit$Results` for numerical results and `fit$Metadata` for analysis settings.

**See also:** `PlotChiSqCovar()`, `PlotMiningMatrix()`

## `PlotAssociations`

**Purpose:** Plot the association between two variables

**Canonical usage**
```r
PlotAssociations(
  data,
  Var1,
  Var2,
  Ordinal = NULL,
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  CatMethod = c("auto", "chisq", "fisher"),
  fisher_seed = 1L,
  ShowBarTests = FALSE
)
```

**Description:** `PlotAssociations()` is a wrapper for three functions in the `ggstatsplot` package. It chooses the plot and statistical test based on the types of variables you select.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with one row per observation.
- `Var1, Var2`: Column names supplied as strings.
- `Ordinal`: Older option for ordered factors. `TRUE` treats them as groups. `FALSE` excludes them and cannot be used if either variable is ordered.
- `IncludeTrendSymbol`: Add a plus sign when the overall p-value is above 0.05 and at most 0.10.
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `TreatOrdinalAs`: Use `"Categorical"` for ordered groups (default) or `"Continuous"` for their level ranks. Supply only one ordinal option.
- `CatMethod`: Use `"auto"` to select Fisher's test if any expected count is below five and Pearson's chi-squared test otherwise. Use `"fisher"` or `"chisq"` to choose the test. Fisher's test is exact for two-by-two tables and uses 10,000 simulations for larger tables.
- `fisher_seed`: Local seed for simulated Fisher tests. Use `NULL` to use the current random number stream.
- `ShowBarTests`: Show tests of equal proportions within each bar.

**Returns:** A ggplot. Use `plot$Results` to extract the statistical result and `plot$Metadata` to review the analysis settings. For two categorical variables, `Test` identifies the overall test, `MinExpected` is the smallest expected count and `Estimate` is Cramer's V. The chi-squared test uses no continuity correction.

**See also:** `PlotSigAssociations()`, `PlotPartialRegressionScatter()`, `PlotBlandAltman()`, `PlotCorrelationsHeatmap()`

## `PlotBetaProfile`

**Purpose:** Plot standardized beta profiles across continuous predictors

**Canonical usage**
```r
PlotBetaProfile(
  data,
  predictor_vars,
  outcome_var,
  covariates = NULL,
  VariableCategories = NULL,
  Sort = c("original", "pvalue", "fdr", "effect", "within_category_pvalue",
    "within_category_effect"),
  adjust_method = "fdr",
  Alpha = 0.05,
  Relabel = TRUE,
  codebook = NULL,
  RemoveXAxisLabels = TRUE,
  InteractiveLabels = TRUE,
  Pthresh = 0.05,
  PVar = "PValue",
  CategoryColumn = "Category"
)
```

**Description:** Fit a separate linear regression model for each predictor and plot the standardized coefficients and 95% confidence intervals for one outcome.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the outcome, predictors, and covariates. Ordered predictors and outcomes use level ranks (1, 2, 3, ...).
- `predictor_vars`: Nonempty character vector of numeric predictor names.
- `outcome_var`: Character string naming a numeric continuous outcome.
- `covariates`: Optional character vector of covariate names. Covariates are included without automatic standardization.
- `VariableCategories`: A codebook with a `Variable` column, a vector named by variable, or a vector in the same order as the requested variables.
- `Sort`: Variable ordering. One of `"original"`, `"pvalue"`, `"fdr"`, `"effect"`, `"within_category_pvalue"`, or `"within_category_effect"`.
- `adjust_method`: Method for `Results$AdjustedPValue` and the tooltip. `FDR` always uses BH.
- `Alpha`: Numeric significance threshold recorded in the returned metadata. Significance does not control plot color.
- `Relabel`: Logical. If `TRUE`, display labels are resolved from the supplied codebook, then variable label attributes, with variable names as the fallback.
- `codebook`: Optional data frame containing `Variable` and `Label`.
- `RemoveXAxisLabels`: Logical. If `TRUE`, x-axis labels are hidden.
- `InteractiveLabels`: Logical. If `TRUE`, the point layer contains a `text` aesthetic for `plotly::ggplotly(..., tooltip = "text")`.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `AdjustMethod`: Deprecated. Use `adjust_method`.
- `CategoryColumn`: Column in the codebook used to color the points. Defaults to `"Category"`. Use `"Subcategory"` for the biomarker examples.

**Returns:** A named list with four elements: `Plot`A ggplot object showing standardized betas and 95% CIs. `ResultsTable`A tibble with one successfully analyzed predictor per row and columns `Variable`, `Label`, `Category`, `Beta`, `SE`, `CILow`, `CIHigh`, `PValue`, `FDR`, `N`, `R`, `AdjustedR`, and `Tooltip`. `Results`Model estimates, raw and adjusted p-values and model status. `Metadata`A named list describing the outcome, requested and analyzed predictors, covariates, adjustment method, alpha threshold, sorting mode, confidence level, and number of fitted models.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/getting-started.htmlSee full example `PlotVolcanoEffects()`, `PlotForestFromTable()`, `MultivariableRegressionTable()`

## `PlotBlandAltman`

**Purpose:** Assess agreement between two measurements

**Canonical usage**
```r
PlotBlandAltman(
  data,
  Variable1,
  Variable2,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Plot the difference between paired measurements against their mean. Use measurements of the same quantity in the same units.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables to compare.
- `Variable1`: The name of the first variable (as a string) to compare.
- `Variable2`: The name of the second variable (as a string) to compare.
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.

**Returns:** A list containing: plotA ggplot2 object of the Bland-Altman plot. ResultsBias and both limits of agreement, their 95 percent confidence intervals and the number of complete pairs (`N`). statsA list of Bland-Altman statistics from the BlandAltmanLeh package.

**See also:** `PlotCorrelationsHeatmap()`, `PlotAssociations()`

## `PlotCategoricalDistributions`

**Purpose:** Plot categorical distributions

**Canonical usage**
```r
PlotCategoricalDistributions(
  data,
  variables = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  TreatOrdinalAs = "Categorical",
  LabelType = "percent",
  MissingLabel = "Missing",
  Output = c("plot", "data")
)
```

**Description:** Plot the distributions of categorical variables in a data frame.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the variables to be plotted.
- `variables`: Optional. A character vector specifying the names of the categorical variables to be plotted. If NULL, categorical variables are automatically detected.
- `Relabel`: Use attached labels when available. Variables with the same label also show their names so each variable has a separate bar.
- `Ordinal`: TRUE uses `TreatOrdinalAs = "Categorical"`. FALSE excludes ordered factors.
- `TreatOrdinalAs`: How ordinal variables are handled. This categorical plot accepts `"Categorical"` or `"Exclude"`.
- `LabelType`: Character. Either "percent" or "count", indicating what should be shown on the x-axis and inside the bars.
- `MissingLabel`: Character label to use for missing values.
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `Output`: Use `"plot"` for a stacked bar plot or `"data"` for frequencies.

**Returns:** A ggplot by default. With `Output = "data"`, a tibble with one row per observed level, the variable name and label, count, percentage, missing count and missing percentage. Percentages use all rows and range from 0 to 100. `IsMissing` distinguishes missing observations from a category named "Missing".

**See also:** `CreateSummaryTable()`, `PlotContinuousDistributions()`

## `PlotChiSqCovar`

**Purpose:** Compare categorical variables using chi-squared tests

**Canonical usage**
```r
PlotChiSqCovar(
  data,
  predictor_vars,
  outcome_vars,
  covariates = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  min_n = 4,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  continuity_correction = TRUE
)
```

**Description:** Test whether the distribution of one categorical variable differs across levels of another. The plot shows Cramer's V for each pair.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data.frame containing the dataset.
- `predictor_vars`: Character vector of x-axis categorical variables.
- `outcome_vars`: Names of categorical variables on the y-axis. Pass `NULL` explicitly to reuse `predictor_vars`.
- `covariates`: Optional categorical columns required to be nonmissing. These columns restrict the sample. They do not stratify or adjust the test.
- `Relabel`: Logical; whether to use variable labels (sjlabelled) in the plot.
- `Ordinal`: Set to TRUE to include ordered factors or FALSE to exclude them.
- `min_n`: Minimum number of complete observations required for a tested association.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `xVars`: Deprecated (since 19.15.0). Use `predictor_vars` instead.
- `yVars`: Deprecated (since 19.15.0). Use `outcome_vars` instead.
- `fdr_scope`: Use `"matrix"` across all tests, `"per_outcome"` across predictors for each y-axis outcome, or `"per_predictor"` across outcomes for each x-axis predictor.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `covars`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `TreatOrdinalAs`: Compare counts across levels. The chi-squared test does not test for an ordered trend. Options are `"Categorical"`, `"Exclude"`. Supply only one ordinal option.
- `continuity_correction`: Apply Yates' correction to two-by-two chi-squared p-values (default `TRUE`). This does not affect Cramer's V or Fisher's exact test. Use the same setting when comparing functions.

**Returns:** A list with: pggplot for unadjusted p-values pvaltablewide table of unadjusted p-values p_FDRggplot for FDR-adjusted p-values pvaltable_FDRwide table of FDR-adjusted p-values ResultsOne row per requested pair with the sample size, p-value, Cramer's V and the smallest expected cell count (`MinExpected`) for tested pairs.

**See also:** `PlotAnovaRelationshipsMatrix()`, `PlotMiningMatrix()`

## `PlotContinuousDistributions`

**Purpose:** Plot Continuous Distributions

**Canonical usage**
```r
PlotContinuousDistributions(
  data,
  variables = NULL,
  Fill = NULL,
  Relabel = TRUE,
  FacetLabelStyle = c("auto", "both", "label_only", "variable_only"),
  ncol = 3,
  Ordinal = NULL,
  TreatOrdinalAs = "Categorical"
)
```

**Description:** Inspect the distribution of each continuous variable before comparing groups. Each panel combines individual observations, a boxplot and a half violin. Use `Fill` to show groups and `FacetLabelStyle = "label_only"` to display the labels attached by `RevalueData()`.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables to be plotted.
- `variables`: Character vector of column names to plot.
- `Fill`: Optional column name for grouping.
- `Relabel`: Logical; use variable labels when available.
- `FacetLabelStyle`: One of "auto" (default: the label when the variable has one, otherwise the name), "both", "label_only", "variable_only". Variables with the same label also show their names to keep panels separate.
- `ncol`: Number of columns in the facet grid.
- `Ordinal`: TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered factors.
- `TreatOrdinalAs`: How ordinal variables are handled. `"Continuous"` includes their numeric score; `"Exclude"` omits them. `"Both"` is not meaningful for this plot and errors.
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.

**Returns:** A ggplot object.

**See also:** `IQROutliers()`, `Winsorize()`, `PlotSplitViolin()`, `PlotGroupBoxplot()`

## `PlotCorrelationComparisons`

**Purpose:** Compare correlations between two independent groups

**Canonical usage**
```r
PlotCorrelationComparisons(
  data,
  predictor_vars = NULL,
  outcome_vars = NULL,
  group_var,
  comparison_group = NULL,
  reference_group = NULL,
  covariates = NULL,
  method = "pearson",
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  min_n = 4,
  eps = 1e-12,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  reversal_style = c("outline", "stripe", "none"),
  interactive = c("none", "plotly", "girafe", "both"),
  low_color = "#B2182B",
  mid_color = "white",
  high_color = "#2166AC",
  color_limits = c(-2, 2),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  triangle = c("full", "upper", "lower"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Compare the same correlation in two independent groups. `DeltaR` is the comparison group correlation minus the reference group correlation. A positive value means the correlation is more positive in the comparison group. Check `TestAvailable` and `ComparisonStatus` before reporting a p-value. Stripes mark a change of sign.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `predictor_vars`: Character vector of predictor variables. If `NULL`, variable selection is inherited from `PlotCorrelationsHeatmap()`.
- `outcome_vars`: Optional character vector of outcome variables. If `NULL`, the same variables are used on both axes.
- `group_var`: Character string naming the grouping variable.
- `comparison_group`: Optional level of `group_var` used as the comparison group. Positive DeltaR values indicate a more positive correlation in this group relative to the reference group.
- `reference_group`: Optional level of `group_var` used as the reference group.
- `covariates`: Optional character vector of covariates used to calculate partial correlations within each group.
- `method`: Correlation method. Either `"pearson"` or `"spearman"`.
- `Relabel`: Logical indicating whether variable labels should be used when available.
- `TreatOrdinalAs`: Passed to `PlotCorrelationsHeatmap()`.
- `min_n`: Minimum number of complete observations required for an individual correlation.
- `eps`: Variance tolerance passed to `PlotCorrelationsHeatmap()`.
- `fdr_scope`: Scope for FDR correction of correlation-comparison tests. One of `"matrix"`, `"per_outcome"`, or `"per_predictor"`.
- `reversal_style`: How correlations with opposite signs should be shown. One of `"outline"` (default), `"stripe"`, or `"none"`. Stripes are a static-only display option and require `ggpattern`.
- `interactive`: Optional interactive output. One of `"none"` (default), `"plotly"`, `"girafe"`, or `"both"`. Static ggplots are always retained in `Unadjusted$plot` and `FDRCorrected$plot`; requested widgets are added under `Interactive`.
- `low_color`: Color representing negative DeltaR values.
- `mid_color`: Color representing DeltaR = 0.
- `high_color`: Color representing positive DeltaR values.
- `color_limits`: Limits for the DeltaR color scale. The theoretical range is -2 to 2.
- `cluster_rows, cluster_columns`: Logical; cluster heatmap rows and columns.
- `triangle`: Display "full" (default), "upper", or "lower" half of a symmetric comparison matrix. This affects plots only; returned matrices and Results remain complete.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.

**Returns:** A list containing: CorrelationsThe original `PlotCorrelationsHeatmap()` objects for the comparison and reference groups. UnadjustedMatrices and heatmap using raw comparison p-values. FDRCorrectedMatrices and heatmap using FDR-adjusted comparison p-values. ResultsA tibble with one row per correlation pair. DirectionReversalLogical matrix indicating opposite correlation signs between groups. MetadataComparison settings, group information, and the inferential approximation used. InteractiveOptional Plotly and/or ggiraph widgets.

**See also:** `PlotCorrelationsHeatmap()`, `PlotSplitCorrelationHeatmap()`, `PlotSigCorrelations()`

## `PlotCorrelationsHeatmap`

**Purpose:** Plot correlations heatmap

**Canonical usage**
```r
PlotCorrelationsHeatmap(
  data,
  predictor_vars = NULL,
  outcome_vars = NULL,
  covariates = NULL,
  method = "pearson",
  Relabel = TRUE,
  Ordinal = NULL,
  TreatOrdinalAs = "Categorical",
  min_n = 3,
  eps = 1e-12,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  triangle = c("full", "upper", "lower"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Computes correlations or partial correlations and plots a heatmap. Handles: continuous + categorical covariates labelled data non-syntactic names sparse real-world datasets ordinal variables partial correlations via residualization

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: data.frame
- `predictor_vars`: character vector
- `outcome_vars`: character vector
- `covariates`: Optional numeric or categorical covariates. Pearson partial correlations use pair-specific complete cases and residual degrees of freedom `n - rank(design) - 1` (design includes the intercept).
- `method`: Pearson, Spearman or Kendall. Adjusted Spearman uses average ranks for both variables and numeric covariates before residualization, with approximate t inference using residual degrees of freedom. Adjusted Kendall is unavailable. Pearson intervals use the Fisher transformation. Failed adjustments are excluded from testing and correction.
- `Relabel`: use labels
- `Ordinal`: TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered factors.
- `TreatOrdinalAs`: How ordinal variables are handled. `"Continuous"` includes ordinal scores and `"Exclude"` omits them.
- `min_n`: minimum complete rows
- `eps`: Minimum residual variance after standardizing both variables.
- `fdr_scope`: BH across distinct testable pairs (`"matrix"`), within each column (`"per_outcome"`) or within each row (`"per_predictor"`). Variables are never tested against themselves.
- `cluster_rows, cluster_columns`: Logical; cluster predictor rows and/or outcome columns from their displayed correlation profiles. Defaults retain the caller-supplied variable order.
- `triangle`: Display `"full"` (default), `"upper"`, or `"lower"` half of a symmetric correlation matrix. This affects the plot only; returned matrices remain complete. Triangle display is applied only when the same variables occur on both axes.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `xVars`: Deprecated (since 19.15.0). Use `predictor_vars` instead.
- `yVars`: Deprecated (since 19.15.0). Use `outcome_vars` instead.
- `covars`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.

**Returns:** Use verb$Unadjusted$plot and verb$FDRCorrected$plot to view the heatmaps. Each branch contains `r`, `p` and `npairs` matrices. Check `npairs` for the number of observations contributing to each cell and verb$Diagnostics for unavailable comparisons. verb$Results and verb$Metadata contain the long-form results and settings. verb$p and verb$p_fdr alias the two branches.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.htmlSee full example `PlotBlandAltman()`, `PlotAssociations()`, `PlotCorrelationComparisons()`, `PlotSplitCorrelationHeatmap()`

## `PlotDirectionalHeatmaps`

**Purpose:** Create directional heatmaps across continuous & binary variables

**Canonical usage**
```r
PlotDirectionalHeatmaps(
  data,
  variables = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  triangle = c("full", "upper", "lower"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  predictor_vars = NULL,
  outcome_vars = NULL,
  covariates = NULL,
  TreatOrdinalAs = "Continuous"
)
```

**Description:** Combines: Continuous~Continuous (Pearson/Spearman) Binary~Binary (Phi; 1 == PositiveLevel) Binary~Continuous (r_pb; 1 == PositiveLevel) into a square or rectangular heatmap with raw and FDR-star overlays.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of variables to include (subset of `data` columns). The analysis is symmetric: every variable is related to every other, so a single variable set defines both axes. If NULL, uses all detected continuous + binary vars.
- `Relabel`: Logical; use sjlabelled variable labels if present.
- `Ordinal`: Set to TRUE to include ordered factors or FALSE to exclude them.
- `fdr_scope`: One of `"matrix"` (default), `"per_outcome"`, or `"per_predictor"`, threaded through to the three sub-analyses (`PlotCorrelationsHeatmap()`, `PlotPhiHeatmap()`, `PlotPointCorrelationsHeatmap()`). Correction is applied within each sub-analysis block (continuous~continuous, binary~binary, binary~continuous), matching historical behavior; each sub-function's documented outcome orientation applies within its block. In two-set mode only requested pairs enter these families; point-biserial outcomes remain the continuous variables regardless of display axis.
- `cluster_rows, cluster_columns`: Logical; cluster heatmap rows and columns.
- `triangle`: Ignored in two-set mode. Display `"full"` (default), `"upper"`, or `"lower"` half of a symmetric directional matrix. This affects plots only and is applied only when the same variables occur on both axes.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `predictor_vars, outcome_vars`: Optional column (x-axis) and row (y-axis) variable sets, respectively, matching historical `xVars` and `yVars`. Supply both for rectangular mode; `variables` (with a warning) and `triangle` are ignored. Self-pairs are blank. A single set uses both axes. Legacy positional character vectors in arguments two and three mean columns and rows; a logical third argument still means `Relabel`.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `xVars`: Deprecated (since 19.15.0). Use `predictor_vars` instead.
- `yVars`: Deprecated (since 19.15.0). Use `outcome_vars` instead.
- `covariates`: Optional character vector naming numeric or categorical adjustment variables. Covariates are excluded from the heatmap axes; explicitly requesting them on an axis produces a warning. Binary variables retain their positive-level 0/1 coding. Adjusted estimates are partial Pearson correlations, using pair-specific complete cases and residual test degrees of freedom `n - rank(design) - 1` (including the intercept). Failed adjustments warn and are marked failed in `Results` and `Metadata`; fallback estimates do not carry adjusted significance. `Unadjusted` refers to raw p-values, including when estimates adjust for covariates. Without covariates, existing estimates and tests are unchanged.
- `TreatOrdinalAs`: By default, keep binary groups and score other ordered variables by rank. Explicit `"Continuous"` also ranks binary groups. `"Categorical"` requires two levels. Options are `"Continuous"`, `"Categorical"`, `"Exclude"`. Supply only one ordinal option.

**Returns:** list(Unadjusted, FDRCorrected, Relabel, BinaryMapping, Excluded)

**See also:** `PlotPhiHeatmap()`, `PlotPointCorrelationsHeatmap()`

## `PlotEmbedding`

**Purpose:** Plot two components of an embedding

**Canonical usage**
```r
PlotEmbedding(
  object,
  group_var = NULL,
  component_indices = 1:2
)
```

**Description:** Plot two score columns from a fitted PCA, PEER, UMAP or t-SNE object. Use a grouping variable to color participants without refitting the model.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `object`: PCA, PEER, UMAP or t-SNE result with Scores. Grouping requires CombinedData.
- `group_var`: Optional numeric or categorical color column.
- `component_indices`: Two distinct score names or positions.
- `Components`: Deprecated. Use `component_indices`.

**Returns:** A ggplot. Missing group values never alter the fitted embedding.

**See also:** `PEER_CreateObject()`, `PEER_Project()`, `UMAP_CreateObject()`, `UMAP_Project()`

## `PlotFeatureEvidence`

**Purpose:** Connect features to typed evidence in a two-column plot

**Canonical usage**
```r
PlotFeatureEvidence(
  data,
  feature_var,
  term_var,
  type_var,
  codebook = NULL,
  variables = NULL
)
```

**Description:** Show which pathways, modules or other terms are linked to each feature. A line indicates membership in a set.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Long data frame of memberships. Duplicate links count once.
- `feature_var, term_var, type_var`: Names of feature, term and evidence type columns.
- `codebook`: Optional feature codebook with Variable and Label.
- `variables`: Optional ordered subset of feature names.

**Returns:** A list containing Plot, Links, Summary and Unmatched. No evidence weights or biological significance thresholds are assigned.

**See also:** `CreateFeatureEvidenceObj()`, `FeatureSet_AnnotateSignatures()`

## `PlotFeatureGroupComparisons`

**Purpose:** Plot feature group comparisons

**Canonical usage**
```r
PlotFeatureGroupComparisons(data, variables, group_var, codebook = NULL)
```

**Description:** Compare the distribution of each measurement across groups. Each panel shows one feature and each point represents one observation. Features with the same label stay in separate panels. If labels repeat, check the variable names in the warning and update the codebook.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Wide sample-by-feature data frame.
- `variables`: Feature columns. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `group_var`: Grouping column.
- `codebook`: Optional codebook.

**Returns:** A faceted ggplot.

**See also:** `PlotFeatureHeatmap()`, `PlotGroupBoxplot()`

## `PlotFeatureHeatmap`

**Purpose:** Plot a clustered feature-expression heatmap

**Canonical usage**
```r
PlotFeatureHeatmap(
  data,
  variables,
  scale_rows = TRUE,
  codebook = NULL,
  sample_id = NULL
)
```

**Description:** Compare measurement patterns across samples. Hierarchical clustering places samples and features with similar profiles next to each other.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Wide sample-by-feature data frame.
- `variables`: Feature columns. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `scale_rows`: Whether to z-score each feature across samples. (The name follows the heatmap convention in which features are the scaled features.) Features with no variance are shown as zero.
- `codebook`: Optional codebook.
- `sample_id`: Optional column of unique sample labels. Defaults to the row names of `data`.

**Returns:** A ggplot heatmap with samples and features in hierarchical-clustering order.

**See also:** `PlotFeatureGroupComparisons()`, `PlotGroupBoxplot()`

## `PlotFeatureTrajectories`

**Purpose:** Plot repeated feature measurements or a sampling schedule

**Canonical usage**
```r
PlotFeatureTrajectories(
  data,
  variables,
  id_var,
  time_var,
  group_var = NULL,
  codebook = NULL
)

PlotSamplingSchedule(data, id_var, time_var, group_var = NULL, codebook = NULL)
```

**Description:** Plot individual measurements over time. Use `PlotSamplingSchedule()` to check when each participant contributed samples.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `PlotSamplingSchedule`

**Arguments**
- `data`: One row per sample.
- `variables`: Numeric features to display in separate panels. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `id_var, time_var`: Participant and time column names.
- `group_var`: Optional group column.
- `codebook`: Optional Variable and Label table.

**Returns:** A trajectory ggplot or a list of sampling and density plots.

**See also:** `FitLongitudinalMixedModels()`, `InterpolateLongitudinalData()`

## `PlotForestFromTable`

**Purpose:** Plot regression estimates and confidence intervals

**Canonical usage**
```r
PlotForestFromTable(
  UnivariateRegressionTables,
  p_size = 2,
  Flip = FALSE,
  PVar = "PValue",
  Pthresh = 0.05,
  show_interaction_p = FALSE,
  facet_scales = c("fixed", "free", "free_x", "free_y"),
  xlim = NULL,
  simple = FALSE,
  codebook = NULL,
  top_n = NULL,
  SignificantOnly = FALSE,
  variables = NULL
)
```

**Description:** Plot estimates and confidence intervals from `MakeUnivariateRegressionTable()` or a continuous-outcome `PlotVolcanoEffects()` analysis. The forest plot uses the estimates and units from the original analysis.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `UnivariateRegressionTables`: The result from `PlotVolcanoEffects()` for a continuous outcome, its `ResultsTable`, or the full list returned by `MakeUnivariateRegressionTable()` or its `Results` data frame. To filter or reorder terms, edit `Results` before plotting. Required columns are `OutcomeLabel`, `TermLabel`, `Estimate`, `ConfLow`, `ConfHigh`, and `PValue` (`Significant` and `ReferenceValue` are recomputed if absent). Lists created by older package versions (without a `Results` element) are still supported.
- `p_size`: Numeric. Size of the points in the plot. Default is 2.
- `Flip`: Logical. If `FALSE`, outcomes are facets and predictors/terms are rows. If `TRUE`, predictors/terms are facets and outcomes are rows.
- `PVar`: Use `"PValue"` or `"PValueFDR"` for point highlighting and filtering. Supply a table that already contains the chosen values. For `MakeUnivariateRegressionTable()`, request a nonempty BH family when fitting, for example `fdr_scope = "matrix"`. The forest plot uses the supplied p-values.
- `Pthresh`: Significance cutoff, default 0.05, applied per estimate.
- `show_interaction_p`: Annotate interaction p-values when Interaction rows are present; simple slopes are displayed side by side by level.
- `facet_scales`: Facet scales: "fixed", "free", "free_x", or "free_y".
- `xlim`: Optional two-element x-axis display range; estimates are retained.
- `simple`: Logical. Plot a flat table with Variable, Estimate, ConfLow and ConfHigh around zero.
- `codebook`: Optional labels for simple effects.
- `top_n, SignificantOnly, variables`: Select by smallest PVar, significance or predictor names. Continuous volcano objects and ResultsTable are accepted directly.
- `TopN`: Deprecated. Use `top_n`.
- `pSize`: Deprecated. Use `p_size`.

**Returns:** A ggplot object representing the forest plot.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/PlotForestFromTable.htmlSee full example `PlotVolcanoEffects()`, `PlotBetaProfile()`, `MultivariableRegressionTable()`

## `PlotGroupBoxplot`

**Purpose:** Plot distributions by group

**Canonical usage**
```r
PlotGroupBoxplot(
  data,
  group_var,
  variables,
  codebook = NULL,
  Scale = FALSE,
  ScoreType = c("auto", "z", "t", "raw"),
  ReferenceLines = c("auto", "z", "t", "none"),
  group_label = c("n_percent", "n", "none"),
  Relabel = TRUE,
  FillTitle = "Test",
  palette = NULL,
  y_label = NULL,
  BoxplotWidth = 0.75,
  OutlierSize = 0.8,
  base_size = 14
)
```

**Description:** Compare distributions of numeric variables across groups. Each group appears on the x-axis with a separate box for each measurement.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `group_var`: Character string naming the group variable.
- `variables`: Character vector of variable names to plot. Ordered measurements use level ranks (1, 2, 3, ...).
- `codebook`: Optional codebook data frame with columns `Variable` and `Label`.
- `Scale`: Logical. If `TRUE`, variables are z-scored across all participants before plotting. Default is `FALSE`.
- `ScoreType`: Character. One of `"auto"`, `"z"`, `"t"`, or `"raw"`. Used for axis labeling and reference-line defaults.
- `ReferenceLines`: Character. One of `"auto"`, `"z"`, `"t"`, or `"none"`. If `"auto"`, z-score reference lines are added only when `Scale = TRUE`. If `"z"`, lines are added at `-1`, `-0.5`, `0`, `0.5`, and `1`. If `"t"`, lines are added at `40`, `45`, `50`, `55`, and `60`. If `"none"`, no reference lines are added so users can customize overlays manually using additional ggplot layers.
- `group_label`: Character. One of `"n_percent"`, `"n"`, or `"none"`. `"n_percent"` adds group size and percent to the x-axis label. `"n"` adds only sample size. `"none"` uses only the group/value.
- `Relabel`: Logical. If `TRUE`, variable labels are used when available. Labels are pulled first from `Codebook`, then from variable label attributes. Default is `TRUE`.
- `FillTitle`: Character string used as the fill legend title. Default is `"Test"`.
- `palette`: Optional character vector of colors used for the fill scale. If `NULL`, a stable 20-color default palette is used. If more than 20 variables are plotted, colors are interpolated from the default palette so the function does not fail.
- `y_label`: Optional y-axis label. If `NULL`, an appropriate label is chosen automatically from `Scale` and `ScoreType`.
- `BoxplotWidth`: Numeric width passed to `ggplot2::geom_boxplot()`. Default is `0.75`.
- `OutlierSize`: Numeric size of outlier points. Default is `0.8`.
- `base_size`: Base font size for the plot theme. Default is `14`.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `Codebook`: Deprecated (since 19.15.0). Use `codebook` instead.
- `GroupLabel`: Deprecated. Use `group_label`.
- `Palette`: Deprecated. Use `palette`.
- `YLabel`: Deprecated. Use `y_label`.
- `BaseSize`: Deprecated. Use `base_size`.

**Returns:** A `ggplot` object.

**See also:** `AssemblePlots()`, `PlotGroupHeatmap()`, `PlotFeatureGroupComparisons()`, `PlotFeatureHeatmap()`

## `PlotGroupHeatmap`

**Purpose:** Plot group summaries as a heatmap

**Canonical usage**
```r
PlotGroupHeatmap(
  data,
  variable_labels = NULL,
  title = NULL,
  value_label = NULL,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  group_var = NULL,
  variables = NULL,
  statistic = c("mean", "median"),
  codebook = NULL,
  group_label = NULL
)
```

**Description:** Supply one row per group, or specify a grouping variable to calculate means or medians from individual observations. Use measures on a comparable scale. The heatmap uses the original measurement scale.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Numeric matrix or data frame. Row names identify groups when group_var is omitted.
- `variable_labels`: Optional display labels in measurement order.
- `title, value_label`: Plot title and measurement label.
- `cluster_rows, cluster_columns`: Use hierarchical clustering to place groups or measurements with similar profiles next to each other. This changes the order of the rows or columns and keeps all groups separate.
- `group_var`: Optional grouping column. Rows without a group are excluded.
- `variables`: Measurement names. Defaults to all columns except group_var. Ordered measurements use level ranks (1, 2, 3, ...).
- `statistic`: Group summary, "mean" or "median". Missing measurements are excluded separately for each group and variable.
- `codebook`: Optional data frame with Variable and Label columns.
- `group_label`: Optional group axis or legend title.

**Returns:** A ggplot, or NULL for empty input.

**See also:** `AssemblePlots()`, `PlotGroupBoxplot()`, `PlotSpiderChart()`

## `PlotInteractionEffectsContinuous`

**Purpose:** Plot Single Interaction Effect

**Canonical usage**
```r
PlotInteractionEffectsContinuous(
  data,
  interVar = NULL,
  outcome_var = NULL,
  predictor_var = NULL,
  covariates = NULL,
  n_lines = 3,
  alpha = 0.6,
  point_size = 2,
  Pthresh = 0.05,
  PVar = "PValue",
  adjust = TRUE,
  standardize = FALSE,
  covariate_interactions = FALSE,
  TreatOrdinalAs = "Exclude",
  interaction_results = NULL,
  source_formula = NULL
)
```

**Description:** Creates a scatter plot with regression lines showing the interaction between a predictor and outcome variable, moderated by either a continuous or categorical variable.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables to be analyzed
- `interVar`: Character string specifying the interaction variable (moderator)
- `outcome_var`: Character string specifying the outcome variable
- `predictor_var`: Character string specifying the predictor variable
- `covariates`: Character vector of covariate names to include in the model
- `n_lines`: For continuous moderators, number of lines to plot (default: 3 for low/med/high)
- `alpha`: Transparency level for points (default: 0.6)
- `point_size`: Size of points (default: 2)
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `outcomeVar`: Deprecated (since 19.15.0). Use `outcome_var` instead.
- `predictorVar`: Deprecated (since 19.15.0). Use `predictor_var` instead.
- `covars`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `adjust`: Display model-based covariate-adjusted partial residuals.
- `standardize`: Use pooled model-sample SD units for both axes.
- `covariate_interactions`: Allow moderator-specific covariate effects.
- `TreatOrdinalAs`: Ordinal treatment passed to PlotInteractionEffectsMatrix.
- `interaction_results`: Optional source interaction row, retaining its original multiple-testing q-value in the annotation.
- `source_formula`: Optional stored matrix formula; validated against the supplied model specification and used for adjusted displays.

**Returns:** A ggplot object showing the interaction effect

**See also:** `PlotInteractionEffectsMatrix()`, `PlotSigInteractions()`

## `PlotInteractionEffectsMatrix`

**Purpose:** Plot Interaction Effects Matrix

**Canonical usage**
```r
PlotInteractionEffectsMatrix(
  data,
  interVar = NULL,
  outcome_vars = NULL,
  predictor_vars = NULL,
  covariates = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  TreatOrdinalAs = "Exclude",
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  Pthresh = 0.05,
  PVar = "PValue",
  covariate_interactions = FALSE,
  mode = c("auto", "slopes", "coefficients"),
  xVarLabels = NULL,
  yVarLabels = NULL
)
```

**Description:** Compare simple slopes or test the interaction between each predictor and the moderator. Each row represents an outcome and each column a predictor.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables to be analyzed
- `interVar`: Character string specifying the interaction variable (moderator). Can be categorical or continuous.
- `outcome_vars`: Character vector of outcome variable names (displayed on rows)
- `predictor_vars`: Character vector of predictor variable names (displayed on columns)
- `covariates`: Character vector of covariate names to include in the models
- `Relabel`: Logical indicating whether to use variable labels if available (default: TRUE)
- `Ordinal`: TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered factors.
- `TreatOrdinalAs`: How ordinal variables are handled. This interaction matrix accepts `"Exclude"`, `"Continuous"`, or `"Categorical"`. Categorical ordinal outcomes are not supported by the linear models.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `outcomeVars`: Deprecated (since 19.15.0). Use `outcome_vars` instead.
- `predictorVars`: Deprecated (since 19.15.0). Use `predictor_vars` instead.
- `fdr_scope`: One of `"matrix"` (default), `"per_outcome"`, or `"per_predictor"`, passed to `ApplyFDRCorrection()`. `"matrix"` adjusts all interaction p-values together. `"per_outcome"` adjusts across predictor columns separately within each outcome row. `"per_predictor"` adjusts across outcome rows separately within each predictor column.
- `covars`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Interaction significance cutoff, default 0.05. Cells are displayed when their raw (unadjusted plot) or BH-adjusted (FDR plot) interaction p-value is at or below this cutoff in slope mode. Coefficient mode uses a strict cutoff (p < Pthresh).
- `PVar`: P-value column used for `Results$Significant`, default `"PValue"`. `"PValueFDR"` uses BH-adjusted values. The named raw and FDR matrix plots always use their respective p-value columns.
- `covariate_interactions`: Logical, default FALSE. Interact every covariate with the moderator, allowing moderator-specific covariate effects.
- `mode`: By default, numeric predictors use simple slopes. If any predictor is categorical, the entire matrix uses interaction tests. A categorical moderator alone does not change the choice. Use factors for numeric category codes. Set "coefficients" for interaction tests with numeric predictors. Terms with multiple coefficients use a joint F-test. Metadata$InteractionMode records the choice.
- `xVarLabels, yVarLabels`: Optional axis labels in predictor and outcome order for coefficient mode. By default, use variable labels when available.

**Returns:** In coefficient mode, `Results` contains one interaction test per pair and `Coefficients` contains the individual terms. `C` and `pvals` contain estimates and raw p-values. `p` uses `PVar`. `p_FDR` and `pvals_FDR` use BH-adjusted p-values. Slope mode returns the following components: UnadjustedList with unadjusted results including: C: Matrix of interaction coefficients S: Matrix of slope direction indicators (1 = same, -1 = reversed) P: Matrix of p-values D: Matrix of interaction coefficient signs Slope1: Matrix of slopes at low values of interVar (mean - 1SD for continuous, reference group for categorical) Slope2: Matrix of slopes at high values of interVar (mean + 1SD for continuous, comparison group for categorical) Slope1Std, Slope2Std, SlopeDeltaStd: Common-scale standardized slope matrices plot: ggplot object of the heatmap pvaltable: P-value table in wide format FDRCorrectedList with FDR-corrected results (same structure as Unadjusted) RelabelLogical indicating whether relabeling was applied CovariatesCharacter vector of covariates used interVarThe interaction variable name raw_dataProcessed data frame with all calculated values ResultsLong-form interaction and simple-slope inference MetadataModel provenance, failures, scaling, and analysis choices SlopeDifferenceLimitsShared symmetric plot limits

**See also:** `PlotInteractionEffectsContinuous()`, `PlotSigInteractions()`

## `PlotMiningMatrix`

**Purpose:** Screen associations between continuous and categorical variables

**Canonical usage**
```r
PlotMiningMatrix(
  data,
  outcome_vars,
  predictor_vars = NULL,
  covariates = NULL,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  Parametric = TRUE,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Screen a mix of continuous and categorical variables in one matrix. The x-axis contains outcomes and the y-axis contains predictors. Color shows absolute effect size. Shape shows significance for the selected p-value.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `outcome_vars`: Variable names for the columns of the matrix.
- `predictor_vars`: Variable names for the rows. If omitted, the same variables appear on both axes.
- `covariates`: Variable names to exclude from the tested axes. Listing a covariate here does not adjust the individual models for that variable.
- `Relabel`: Use labels instead of names.
- `TreatOrdinalAs`: How ordinal variables are handled: `"Categorical"`, `"Continuous"`, `"Both"`, or `"Exclude"`. With `"Both"`, each ordered variable is tested as categories and as ranks against other variables. The two versions of the same variable are never compared with each other.
- `Parametric`: Use parametric tests.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `OutcomeVars`: Deprecated (since 19.15.0). Use `outcome_vars` instead.
- `PredictorVars`: Deprecated (since 19.15.0). Use `predictor_vars` instead.
- `fdr_scope`: One of `"matrix"`, `"per_outcome"`, or `"per_predictor"`. Correction includes only requested pairs. Matrix scope counts each unordered pair once. `"per_outcome"` groups by x-axis outcome (`XVar`), correcting over predictors; `"per_predictor"` groups by y-axis predictor (`YVar`), correcting over outcomes.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10. Defaults to FALSE; the trend legend entry is omitted when disabled.
- `Covariates`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.

**Returns:** `screen$Unadjusted$plot` contains the plot, including when `PVar = "PValueFDR"`. Inspect `screen$Unadjusted$PvalTable` for raw and BH values and `screen$Unadjusted$Missing` for requested pairs without finite p-values. `screen$Results` and `screen$Metadata` contain the numerical results and settings.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/PlotMiningMatrix.htmlSee full example See `vignette("PlotMiningMatrix", package = "SciDataReportR")` for a larger panel and a comparison of raw and adjusted p-values. `PlotAnovaRelationshipsMatrix()`, `PlotChiSqCovar()`, `PlotPairwiseMiningMatrix()`, `MakePairwiseHeatmap()`

## `PlotMissingData`

**Purpose:** Plot Missing Data

**Canonical usage**
```r
PlotMissingData(
  data,
  variables = NULL,
  HoverVars = NULL,
  x_var = NULL,
  facet_by = NULL,
  Relabel = TRUE,
  show_perc = TRUE,
  show_perc_var = TRUE,
  cluster = FALSE
)
```

**Description:** Show which measurements are missing for each record. By default, columns follow the input row order. Set `facet_by = "Diagnosis"` to review missingness separately by diagnosis, or supply `x_var` to organize the plot by another variable.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of variables to visualize. If NULL, all columns except `HoverVars`, `x_var`, and `facet_by` are used.
- `HoverVars`: Optional character vector of columns to include in hover text. Useful for participant IDs, visit names, dates, sites, etc.
- `x_var`: Optional single column name to use for the x-axis. Numeric and date variables retain their original scale; categorical variables use a discrete axis. Missing x values are displayed as `"Missing"`.
- `facet_by`: Optional single column name used to create missingness panels. Missing facet values are displayed in a `"Missing"` panel.
- `Relabel`: Logical. If TRUE, variable labels are used when available.
- `show_perc`: Logical. If TRUE, overall missingness percentages are shown in the legend.
- `show_perc_var`: Logical. If TRUE, variable-specific missingness percentages are appended to y-axis labels.
- `cluster`: Logical. If TRUE, variables are clustered by missingness pattern.
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.

**Returns:** A ggplot with one row per displayed variable. Inspect the pattern after recoding missing-value codes with `RevalueData()`.

**See also:** `AssessFeatureMissingness()`, `TransformFeatureMatrix()`

## `PlotPairwiseMiningMatrix`

**Purpose:** Plot non-directional mixed-type pairwise mining matrices

**Canonical usage**
```r
PlotPairwiseMiningMatrix(
  data,
  group_var,
  variables,
  Referent,
  covariates = NULL,
  adjust_scope = c("per_group", "per_variable", "matrix", "none"),
  adjust_method = c("fdr", "bonferroni", "holm", "none"),
  star_p = c("raw", "adjusted", "none"),
  adjusted_outline = FALSE,
  adjusted_significance_threshold = 0.05,
  adjusted_outline_color = "black",
  adjusted_outline_linewidth = 1,
  variable_metadata = NULL,
  max_levels = 30,
  continuous_fill_limits = NULL,
  categorical_fill_limits = NULL,
  x_axis_text_angle = 0,
  row_label_width = 58,
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  continuity_correction = TRUE,
  CatMethod = c("auto", "chisq", "fisher"),
  fisher_seed = 1L
)
```

**Description:** Screen continuous and categorical variables against a referent group. Color shows magnitude. The continuous panel uses absolute differences on the referent scale. The categorical panel uses Cramér’s V. Covariates apply only to continuous comparisons. For these models, `N` counts all observations used in the fit. `NGroup` and `NReferent` count the two groups in each contrast after excluding missing outcomes and covariates.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with labelled variables.
- `group_var`: Character scalar naming the grouping variable.
- `variables`: Character vector of continuous or categorical variables.
- `Referent`: Character scalar naming the referent level of `group_var`.
- `covariates`: Optional character vector of covariates. Continuous contrasts use these covariates; Cramer's V screening remains unadjusted.
- `adjust_scope`: Multiple-comparison correction scope: `"per_group"`, `"per_variable"`, `"matrix"`, or `"none"`.
- `adjust_method`: Method passed to `stats::p.adjust()`.
- `star_p`: Defaults to `"raw"` even though the default adjustment method is `"fdr"`. Choose `"adjusted"` for corrected stars or `"none"` to hide stars. Omit `PVar` when hiding stars because an explicit `PVar` overrides `star_p` here.
- `adjusted_outline`: Logical; outline cells significant after adjustment.
- `adjusted_significance_threshold`: Threshold for adjusted-significant outlines.
- `adjusted_outline_color, adjusted_outline_linewidth`: Appearance of the adjusted-significant outline.
- `variable_metadata`: Optional data frame with `Variable` and optional `AnchorN`, `AlignedN`, `FilledPrior`, `FilledFuture`, and `TimeExtended`.
- `max_levels`: Maximum categorical levels allowed for one variable.
- `continuous_fill_limits, categorical_fill_limits`: Optional non-negative plotting limits for the continuous and categorical magnitude matrices.
- `x_axis_text_angle`: Numeric angle for phenotype labels.
- `row_label_width`: Approximate character width used to wrap row labels.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: Choose `"PValue"` for raw values, `"PValueFDR"` for BH, or `"AdjustedPValue"` for the method selected by `adjust_method`. Without an explicit `PVar`, `star_p` selects the source.
- `TreatOrdinalAs`: Use ordered groups by default or `"Continuous"` to analyze level ranks.
- `p_adjust_method`: Deprecated. Use `adjust_method`.
- `continuity_correction`: Apply Yates' correction to two-by-two chi-squared p-values (default `TRUE`). This does not affect Cramer's V or Fisher's exact test. Use the same setting when comparing functions.
- `CatMethod`: Use `"auto"` to select Fisher's test if any expected count is below five and Pearson's chi-squared test otherwise. Use `"fisher"` or `"chisq"` to choose the test. Fisher's test is exact for two-by-two tables and uses 10,000 simulations for larger tables.
- `fisher_seed`: Local seed for simulated Fisher tests. Use `NULL` to use the current random number stream.

**Returns:** An object of class `"SciDataReportRPairwiseMiningMatrix"` with `Plots`, `Results`, `ContinuousAudit`, `CategoryLevelResults`, `Settings`, `Models`, and `Warnings`. `Plots$Continuous` displays absolute referent-SD mean differences and `Plots$Categorical` displays pairwise Cramer's V. Both use an independent pale-gray-to-navy magnitude scale.

**See also:** `MakePairwiseHeatmap()`, `PlotMiningMatrix()`

## `PlotPartialRegressionScatter`

**Purpose:** Partial Regression Plot

**Canonical usage**
```r
PlotPartialRegressionScatter(
  data,
  IndepVar,
  DepVar,
  covariates = NULL,
  Relabel = TRUE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Generate a partial regression plot for a specified independent and dependent variable while adjusting for covariates. In addition to the figure, key parameters such as the correlation method, whether relabeling was used, the covariates, R-squared, p-value, and sample size are returned.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataset to use.
- `IndepVar`: A string specifying the independent variable. Ordered measurements use level ranks (1, 2, 3, ...).
- `DepVar`: A string specifying the dependent variable.
- `covariates`: A character vector of covariate names for adjustment. Defaults to NULL.
- `Relabel`: Logical indicating whether to use labelled names from the data (using sjlabelled::get_label). Defaults to TRUE.
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `Covariates`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.

**Returns:** A list containing: plotA ggplot2 object representing the partial regression plot. methodThe correlation method (as provided). RelabelLogical; whether relabeling was applied. CovariatesThe vector of covariates. r2The R-squared of the partial regression model. p_valueThe p-value for the independent variable coefficient. nThe sample size (number of complete cases). equationThe regression equation string.

**See also:** `PlotAssociations()`, `PlotSigAssociations()`

## `PlotPhiHeatmap`

**Purpose:** Plot Phi Correlations Between Binary Variables

**Canonical usage**
```r
PlotPhiHeatmap(
  data,
  CatVars,
  Relabel = TRUE,
  binary_map = NULL,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  triangle = c("full", "upper", "lower"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  covariates = NULL
)
```

**Description:** Computes pairwise phi coefficients between binary categorical variables with explicit 0/1 coding (1 == PositiveLevel from `CreateBinaryMapping()`), then renders heatmap-style plots with raw and FDR-adjusted significance.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `CatVars`: Character vector of binary categorical variable names.
- `Relabel`: Logical; if TRUE, uses sjlabelled variable labels for axes.
- `binary_map`: Optional mapping as returned by `CreateBinaryMapping()`. If NULL, a mapping is created internally for `CatVars`.
- `fdr_scope`: Use `"matrix"` to adjust across the matrix, `"per_outcome"` for a separate family within each y-axis variable, or `"per_predictor"` for a separate family within each x-axis variable. `triangle` controls which cells are drawn.
- `cluster_rows, cluster_columns`: Logical; cluster y-axis rows and/or x-axis columns using displayed Phi-coefficient profiles.
- `triangle`: Display `"full"` (default), `"upper"`, or `"lower"` half of the symmetric Phi matrix. This affects the plot only; returned results remain complete.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `covariates`: Optional character vector naming numeric or categorical adjustment variables. Covariates are excluded from the heatmap axes; explicitly requesting them on an axis produces a warning. Binary variables retain their positive-level 0/1 coding. Adjusted estimates are partial Pearson correlations, using pair-specific complete cases and residual test degrees of freedom `n - rank(design) - 1` (including the intercept). Failed adjustments warn and are marked failed in `Results` and `Metadata`; fallback estimates do not carry adjusted significance. `Unadjusted` refers to raw p-values, including when estimates adjust for covariates. Without covariates, existing estimates and tests are unchanged.

**Returns:** A list with: `Unadjusted`: list(PvalTable, plot) `FDRCorrected`: list(PvalTable, plot) `method`: "Phi", or "Partial correlation" with covariates `Covariates`: adjustment variable names The legacy `Phi` column also holds partial correlations when adjusted `Relabel` `BinaryMapping` (used)

**See also:** `PlotDirectionalHeatmaps()`, `PlotPointCorrelationsHeatmap()`

## `PlotPointCorrelationsHeatmap`

**Purpose:** Plot Point-Biserial Correlations Between Binary and Continuous Variables

**Canonical usage**
```r
PlotPointCorrelationsHeatmap(
  data,
  CatVars,
  ContVars,
  covariates = NULL,
  Relabel = TRUE,
  Ordinal = NULL,
  binary_map = NULL,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "ByRole"
)
```

**Description:** Calculates point-biserial correlations (binary vs continuous) with explicit 0/1 coding where 1 == PositiveLevel from `CreateBinaryMapping()`, and renders heatmap-style tiles.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `CatVars`: Character vector of binary categorical variables.
- `ContVars`: Character vector of continuous variables.
- `covariates`: Optional numeric or categorical covariates. After binary-map coding, partial Pearson correlations use the same pairwise engine as `PlotCorrelationsHeatmap()`. Tests use residual degrees of freedom `n - rank(design) - 1`, including the intercept in the design rank. Complete cases are selected separately for each pair and its covariates. Failed adjustments and pairs with fewer than three observations are unavailable.
- `Relabel`: Logical; use sjlabelled variable labels for axes.
- `Ordinal`: Set to TRUE to include ordered factors or FALSE to exclude them.
- `binary_map`: Optional mapping as returned by `CreateBinaryMapping()`. If NULL, a mapping is created internally for `CatVars`.
- `fdr_scope`: Use `"matrix"` to adjust across all pairs, `"per_outcome"` across binary variables within each continuous outcome, or `"per_predictor"` across continuous outcomes within each binary variable.
- `cluster_rows, cluster_columns`: Logical; cluster continuous y-axis rows and/or binary x-axis columns using displayed correlation profiles.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Covariates`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `TreatOrdinalAs`: Keep binary groups in `CatVars` and use ordered level ranks in `ContVars`. Options are `"ByRole"`, `"Exclude"`. Supply only one ordinal option.

**Returns:** Check verb$BinaryMapping before interpreting the sign. With no covariates, a positive point-biserial correlation means the group coded 1 has a higher mean. Use verb$Unadjusted$plot or verb$FDRCorrected$plot for the heatmap. Review verb$Results, verb$Diagnostics and verb$Metadata for individual tests.

**See also:** `PlotDirectionalHeatmaps()`, `PlotPhiHeatmap()`

## `PlotPValueComparisons`

**Purpose:** Plot P-Value Comparisons

**Canonical usage**
```r
PlotPValueComparisons(
  data,
  group_var,
  variables = NULL,
  VariableCategories = NULL,
  Relabel = TRUE,
  alternative = c("two.sided", "greater", "less"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  x_axis = c("logp", "signed_logp", "effect", "signed_effect"),
  sort_by = c("none", "p", "q", "effect"),
  max_missing = 1,
  max_levels = Inf,
  TreatOrdinalAs = "Categorical",
  continuity_correction = FALSE,
  CategoryColumn = "Category"
)
```

**Description:** Plot p-values or effect sizes from `MakeComparisonTable()`. By default, outcomes with smaller p-values appear farther to the right.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame or a completed `MakeComparisonTable()` result. For a saved comparison, specify only display options and the outcomes to plot. Selecting a subset retains the original adjusted p-values.
- `group_var`: Character string specifying the name of the column in `data` that contains the group labels.
- `variables`: Column names to compare. The default uses all columns except `group_var`. Select outcomes explicitly to keep IDs and administrative fields out of the tests.
- `VariableCategories`: A codebook with a `Variable` column, a vector named by variable, or a vector in the same order as the requested variables.
- `Relabel`: Use attached variable labels on the y-axis and for significant points. Variables without labels retain their names.
- `alternative`: Hypothesis alternative for two-group tests. `"greater"` tests whether the second group factor level is greater than the first.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `GroupVariable`: Deprecated (since 19.15.0). Use `group_var` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `x_axis`: Use `"logp"` for the negative log10 of the selected p-value or `"effect"` for the effect size. With two groups and continuous outcomes, use `"signed_logp"` or `"signed_effect"` to show direction. Positive values indicate higher values or ranks in the second factor level.
- `sort_by`: Keep the input order (`"none"`), put the smallest raw (`"p"`) or BH-adjusted (`"q"`) p-values first, or put the largest effect sizes first (`"effect"`).
- `max_missing`: Exclude outcomes with a proportion missing above this value, calculated among rows with a known group. Default is 1.
- `max_levels`: Maximum number of observed categories for a categorical outcome. The default (`Inf`) applies no limit.
- `missing_threshold`: Deprecated. Use `max_missing`.
- `TreatOrdinalAs`: Use ordered levels as groups for outcomes by default. Use `"Continuous"` to analyze their ranks (1, 2, 3, ...), or `"Both"` to return separate categorical and rank results.
- `continuity_correction`: Apply Yates' correction to two-by-two chi-squared p-values (default `FALSE`). This does not affect Cramer's V or Fisher's exact test. Use the same setting when comparing functions.
- `CategoryColumn`: Column in the codebook used to color the points. Defaults to `"Category"`. Use `"Subcategory"` for the biomarker examples.

**Returns:** A ggplot. Use `p$Results` for raw and BH-adjusted p-values, `p$Metadata` for analysis settings and `p$ComparisonTable` for the underlying table when comparisons were run.

**See also:** `Plot2GroupStats()`, `MakeComparisonTable()`

## `PlotSamplingSchedule`

**Purpose:** Plot repeated feature measurements or a sampling schedule

**Canonical usage**
```r
PlotFeatureTrajectories(
  data,
  variables,
  id_var,
  time_var,
  group_var = NULL,
  codebook = NULL
)

PlotSamplingSchedule(data, id_var, time_var, group_var = NULL, codebook = NULL)
```

**Description:** Plot individual measurements over time. Use `PlotSamplingSchedule()` to check when each participant contributed samples.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `PlotFeatureTrajectories`

**Arguments**
- `data`: One row per sample.
- `variables`: Numeric features to display in separate panels. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `id_var, time_var`: Participant and time column names.
- `group_var`: Optional group column.
- `codebook`: Optional Variable and Label table.

**Returns:** A trajectory ggplot or a list of sampling and density plots.

**See also:** `FitLongitudinalMixedModels()`, `InterpolateLongitudinalData()`

## `PlotSigAssociations`

**Purpose:** Plot group differences selected from an ANOVA matrix

**Canonical usage**
```r
PlotSigAssociations(
  data,
  AnovaMatrixObject,
  PVar = "PValue",
  Pthresh = 0.05
)
```

**Description:** This wrapper for `ggstatsplot::ggbetweenstats()` plots the group comparisons that meet the p-value threshold in `PlotAnovaRelationshipsMatrix()`. Each plot shows the individual observations and distributions by group.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame used to create the ANOVA matrix.
- `AnovaMatrixObject`: The output of the PlotAnovaRelationshipsMatrix function.
- `PVar`: P-value column used to filter significance. Defaults to raw `"PValue"`; use `"PValueFDR"` for BH-adjusted selection.
- `Pthresh`: The significance threshold (default is 0.05).
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.

**Returns:** A list of group comparison plots. Use `plots[[1]]` to view the first plot when at least one comparison meets the threshold.

**See also:** `PlotAssociations()`, `PlotPartialRegressionScatter()`

## `PlotSigCorrelations`

**Purpose:** Plot Significant Correlations

**Canonical usage**
```r
PlotSigCorrelations(
  data,
  CorrelationHeatmapObject,
  PVar = "PValue",
  Pthresh = 0.05,
  selected_pairs = NULL,
  group_var = NULL
)
```

**Description:** Plot the pairs that meet the p-value threshold in `PlotCorrelationsHeatmap()`. For unadjusted Pearson correlations without a grouping variable, this function wraps `ggstatsplot::ggscatterstats()`. Other plots use ggplot2.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataset used to generate the scatterplots.
- `CorrelationHeatmapObject`: The output of the PlotCorrelationsHeatmap function.
- `PVar`: P-value column used to filter significance. Defaults to raw `"PValue"`; use `"PValueFDR"` for BH-adjusted selection.
- `Pthresh`: The significance threshold (default is 0.05).
- `DataFrame`: Deprecated (since 19.15.0). Use `data` instead.
- `selected_pairs`: Optional data frame with `XVar` and `YVar` columns; restricts plots to those pairs that also meet the P-value threshold.
- `group_var`: Optional categorical variable for point colors. In this mode the line is a pooled ordinary least-squares fit, and the displayed association remains the one calculated in the supplied heatmap object.

**Returns:** A list of scatterplot objects for significant correlations.

**See also:** `PlotCorrelationComparisons()`, `PlotCorrelationsHeatmap()`, `PlotSplitCorrelationHeatmap()`

## `PlotSigInteractions`

**Purpose:** Plot significant interaction pairs

**Canonical usage**
```r
PlotSigInteractions(
  data,
  InteractionObject,
  PVar = "PValue",
  Pthresh = 0.05,
  adjust = TRUE,
  standardize = TRUE,
  ncol = NULL,
  max_plots = 25
)
```

**Description:** Select interaction rows from a matrix result and reuse `PlotInteractionEffectsContinuous()` for each single-pair display.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data used to fit the source matrix.
- `InteractionObject`: Output of `PlotInteractionEffectsMatrix()` with Results and Metadata. Plot layer data is never used for selection.
- `PVar`: Selection column: "PValue" or "PValueFDR".
- `Pthresh`: Select p-values strictly below this cutoff.
- `adjust`: Display model-based covariate-adjusted partial residuals. The predictor is residualized on nuisance covariates and moderator terms; the outcome partial residual is the full-model residual plus the fitted predictor contribution on that residualized predictor. Independent covariate-only residualization of both axes would not preserve interaction slopes in general. FALSE displays raw values and an unadjusted model.
- `standardize`: Scale axes using full fitted-sample SDs, pooled over groups.
- `ncol`: Optional positive integer requesting a patchwork layout.
- `max_plots`: Maximum number of plots, ordered by selected p-value.

**Returns:** Named list of ggplots, with selected interaction rows in attribute Results. When ncol is supplied, attribute Layout holds a patchwork. Empty selections return an empty list with a message.

**See also:** `PlotInteractionEffectsContinuous()`, `PlotInteractionEffectsMatrix()`

## `PlotSpiderChart`

**Purpose:** Plot a spider chart across continuous and binary variables

**Canonical usage**
```r
PlotSpiderChart(
  data,
  variables,
  group_var = NULL,
  Relabel = TRUE,
  ContinuousSummary = "mean",
  ContinuousScaling = "zscore",
  Fill = FALSE,
  FillAlpha = 0.2,
  Facet = FALSE,
  VariableOrder = "input",
  VariableCategories = NULL,
  BinaryPositiveValue = 1,
  palette = NULL,
  LineSize = 1,
  point_size = 2,
  ShowPoints = FALSE,
  LegendTitle = NULL,
  plot_title = NULL,
  Subtitle = NULL,
  Caption = NULL,
  AxisLabelSize = 12,
  AxisTextSize = 10,
  StripTextSize = 11,
  WrapLabels = TRUE,
  LabelWrapWidth = 22,
  LabelRadiusMultiplier = 1.22,
  PlotMarginTop = 40,
  PlotMarginRight = 120,
  PlotMarginBottom = 40,
  PlotMarginLeft = 120,
  interactive = FALSE,
  InteractiveHeight = 700,
  InteractiveWidth = NULL,
  InteractiveAxisMin = NULL,
  InteractiveAxisMax = NULL,
  tooltip_digits = 2
)
```

**Description:** Summarize the selected variables on a spider chart. Continuous variables are plotted as mean z-scores by default using `ZScore_CreateObject()`, while binary variables are plotted as percentages. It can overlay groups on one spider chart or facet by group, optionally fill the polygons, relabel spokes using variable labels, wrap long labels, reorder variables to visually emphasize between-group differences, and optionally return an interactive radar chart using plotly.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of variable names to plot. Ordered measurements with more than two observed levels use level ranks (1, 2, 3, ...).
- `group_var`: Optional grouping variable name. If NULL, one overall summary profile is plotted.
- `Relabel`: Logical; if TRUE, use variable labels when available.
- `ContinuousSummary`: Character; one of `"mean"` or `"median"`.
- `ContinuousScaling`: Character; one of `"zscore"`, `"none"`, or `"minmax"`.
- `Fill`: Logical; if TRUE, add transparent polygon fills in the static ggplot version and filled polygons in the interactive version.
- `FillAlpha`: Numeric transparency for fills.
- `Facet`: Logical; if TRUE and `GroupVariable` is supplied, facet by group instead of overlaying all groups on one spider chart. Ignored when `interactive = TRUE`.
- `VariableOrder`: Character; one of `"input"`, `"discrimination"`, `"hierarchical"`, `"greedy"`, or `"category_discrimination"`.
- `VariableCategories`: Optional character vector of categories for `Variables`. Must be the same length as `Variables` when supplied.
- `BinaryPositiveValue`: Optional positive value to use for non-factor binary variables. Defaults to `1`. For factor variables, the second factor level is used.
- `palette`: Optional character name of an `hcl.colors()` palette. When `NULL` (the default), the SciDataReportR palette is used. Passing a name such as `"Dark 3"` still works exactly as before.
- `LineSize`: Numeric line width for the static ggplot version.
- `point_size`: Numeric point size for the static ggplot version.
- `ShowPoints`: Logical; if TRUE, show points at each spoke in the static ggplot version.
- `LegendTitle`: Optional legend title. Defaults to `GroupVariable`.
- `plot_title`: Optional plot title.
- `Subtitle`: Optional plot subtitle.
- `Caption`: Optional plot caption.
- `AxisLabelSize`: Numeric axis text size for spoke labels in the static ggplot version.
- `AxisTextSize`: Numeric text size for radial axis labels in the static ggplot version.
- `StripTextSize`: Numeric facet strip text size in the static ggplot version.
- `WrapLabels`: Logical; if TRUE, wrap long spoke labels.
- `LabelWrapWidth`: Numeric wrap width passed to `stringr::str_wrap()`.
- `LabelRadiusMultiplier`: Numeric multiplier controlling how far labels sit outside the spider in the static ggplot version.
- `PlotMarginTop`: Numeric top plot margin for the static ggplot version.
- `PlotMarginRight`: Numeric right plot margin for the static ggplot version.
- `PlotMarginBottom`: Numeric bottom plot margin for the static ggplot version.
- `PlotMarginLeft`: Numeric left plot margin for the static ggplot version.
- `interactive`: Logical; if TRUE, return an interactive plotly radar chart instead of a static ggplot. Default is `FALSE`.
- `InteractiveHeight`: Numeric height in pixels for the interactive widget.
- `InteractiveWidth`: Optional width passed to plotly layout. Defaults to NULL.
- `InteractiveAxisMin`: Optional numeric minimum for the interactive radial axis. If NULL, auto-detected from the summarized values.
- `InteractiveAxisMax`: Optional numeric maximum for the interactive radial axis. If NULL, auto-detected from the summarized values.
- `tooltip_digits`: Integer number of digits to show in interactive tooltips.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `GroupVariable`: Deprecated (since 19.15.0). Use `group_var` instead.
- `TooltipDigits`: Deprecated (since 19.15.0). Use `tooltip_digits` instead.
- `MakeInteractive`: Deprecated (since 19.15.0). Use `interactive` instead.
- `Palette`: Deprecated. Use `palette`.
- `PointSize`: Deprecated. Use `point_size`.
- `PlotTitle`: Deprecated. Use `plot_title`.

**Returns:** A ggplot object when `interactive = FALSE`, otherwise a plotly htmlwidget.

**See also:** `PlotGroupHeatmap()`

## `PlotSplitCorrelationHeatmap`

**Purpose:** Plot correlations within two strata as split triangles

**Canonical usage**
```r
PlotSplitCorrelationHeatmap(
  data,
  predictor_vars = NULL,
  outcome_vars = NULL,
  split_var,
  split_levels = NULL,
  covariates = NULL,
  method = "pearson",
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  min_n = 3,
  eps = 1e-12,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  interactive = c("none", "plotly"),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Display within-group correlations for two groups in opposite halves of one matrix. BH correction is applied separately within each group. To test whether the correlations differ between independent groups, use `PlotCorrelationComparisons()`.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A long data frame with one column per measured variable and a column identifying the stratum of each record.
- `predictor_vars, outcome_vars`: Character vectors passed to `PlotCorrelationsHeatmap()`. Predictors are rows and outcomes are columns. Defaults use numeric predictors (excluding `split_var`) and the same variables as outcomes.
- `split_var`: Name of the column identifying strata.
- `split_levels`: Two observed values of `split_var`, in triangle order. If omitted, exactly two observed values are required; factor order is respected, otherwise first-observed order is used.
- `covariates, method, Relabel, TreatOrdinalAs, min_n, eps, fdr_scope, IncludeTrendSymbol`: Passed to `PlotCorrelationsHeatmap()`. FDR correction is performed separately within each stratum, before any display alignment.
- `interactive`: Either `"none"` (default) or `"plotly"`. Static plots are always returned; Plotly widgets require the suggested plotly package.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.

**Returns:** A list with `Unadjusted` and `FDRCorrected`, each containing a static `plot` and named lists of matrices `r`, `p`, and `npairs`, indexed by split level. `p` and `p_fdr` alias these branches. `Correlations` holds the source results; `Results` contains one row per stratum and cell; `Metadata` records settings, axis order, counts, and unavailable results. Optional widgets are in `Interactive$Plotly$Unadjusted` and `Interactive$Plotly$FDRCorrected`.

**See also:** `PlotCorrelationComparisons()`, `PlotCorrelationsHeatmap()`, `PlotSigCorrelations()`

## `PlotSplitViolin`

**Purpose:** Split violin with aligned half-boxplots, significance label, sample sizes, and label-aware title

**Canonical usage**
```r
PlotSplitViolin(
  data,
  Var,
  group_var,
  covariates = NULL,
  nonparametric = FALSE,
  alternative = c("two.sided", "greater", "less"),
  annotation_text = NULL,
  show_ns = FALSE,
  plot_title = NULL,
  use_var_label_as_title = FALSE,
  show_n = TRUE,
  n_position = c("legend", "top"),
  n_size = 3.5,
  left_group = NULL,
  color_palette = NULL,
  box_offset = 0.11,
  box_width = 0.15,
  star_from = c("quantile", "data_max", "whisker"),
  star_quantile = 0.995,
  star_pad = 0.05,
  star_size = 6,
  p_label = c("stars", "p_value", "both"),
  IncludeTrendSymbol = FALSE,
  ...,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Draws a split (left/right) violin for up to two groups at a single x-position, overlays per-group boxplots aligned with each half, and optionally annotates the plot with a p-value significance label. Supports displaying sample sizes (n) and automatically using variable labels for axis and title when available.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing `Var`, `Group`, and optional covariates.
- `Var`: Numeric outcome variable (tidy-eval). Ordered measurements use level ranks (1, 2, 3, ...).
- `group_var`: Grouping variable (<= 2 unique values).
- `covariates`: Character vector of covariates (default `NULL`).
- `nonparametric`: Logical. If `FALSE`, uses linear model + emmeans contrast. If `TRUE`, uses Wilcoxon (with residualization if covariates are present).
- `alternative`: Hypothesis alternative. For two groups, `"greater"` tests whether the second factor level is greater than the first; defaults to `"two.sided"`.
- `annotation_text`: Optional manual annotation (e.g., "*", "ns").
- `show_ns`: Logical; if `TRUE`, display "ns" for non-significant results.
- `plot_title`: Optional custom plot title.
- `use_var_label_as_title`: Logical; if `TRUE`, uses variable label as title.
- `show_n`: Logical; if `TRUE`, display sample size per group.
- `n_position`: Where to display n: "legend" or "top".
- `n_size`: Text size for n labels when shown on top.
- `left_group`: Optional group to force on left side.
- `color_palette`: Optional named vector of colors.
- `box_offset`: Horizontal offset for boxplots.
- `box_width`: Width of boxplots.
- `star_from`: Position method ("quantile","data_max","whisker").
- `star_quantile`: Quantile used for placement.
- `star_pad`: Padding above anchor.
- `star_size`: Text size for annotation.
- `p_label`: P-value annotation style: significance `"stars"` (default), exact `"p_value"`, or `"both"`.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `...`: Additional arguments reserved for future extensions.
- `Group`: Deprecated (since 19.15.0). Use `group_var` instead.
- `covars`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.

**Returns:** A ggplot2 object. The exact test result is available from `attr(plot, "comparison")`.

**See also:** `PlotGroupBoxplot()`, `PlotContinuousDistributions()`

## `PlotSwimmerTransitions`

**Purpose:** Plot swimmer-style transitions for a binary condition over repeated visits

**Canonical usage**
```r
PlotSwimmerTransitions(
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
  time_from_baseline_unit = c("days", "months", "years"),
  show_transition_points = TRUE,
  show_lines = TRUE,
  show_y_axis_labels = FALSE,
  interactive = FALSE,
  plot_title = NULL,
  x_label = NULL,
  y_label = NULL,
  return_data = FALSE
)
```

**Description:** Create a swimmer-style longitudinal plot for a binary condition measured across repeated visits. The plot shows condition status at each visit, highlights transition points where the condition develops or resolves, and supports multiple participant ordering strategies for exploratory quality control, longitudinal debugging, or figure creation.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing repeated observations per participant.
- `id_var`: Unquoted column name identifying the participant.
- `time_var`: Unquoted column name representing visit order, visit number, or time index.
- `status_var`: Unquoted column name representing the binary condition status. Accepted encodings include numeric 0/1, logical TRUE/FALSE, factor values such as `"Yes"` and `"No"`, and character values such as `"1"` and `"0"`.
- `date_var`: Optional unquoted visit date column. This is required when `x_axis_type = "date"` or `x_axis_type = "time_from_baseline"`.
- `participant_subset`: Optional vector of participant IDs to include.
- `max_participants`: Optional maximum number of participants to display after ordering is applied.
- `order_participants_by`: Character string controlling participant order in the plot. Options are `"first_positive"`, `"first_transition"`, `"ever_positive"`, `"ever_positive_then_burden"`, `"input_order"`, `"n_visits"`, `"n_positive"`, and `"pct_positive"`.
- `x_axis_type`: Character string indicating whether the x-axis should use aligned visit number (`"visit"`), actual calendar date (`"date"`), or elapsed time from each participant's baseline date (`"time_from_baseline"`).
- `time_from_baseline_unit`: Character string specifying the unit for `x_axis_type = "time_from_baseline"`. Options are `"days"`, `"months"`, and `"years"`.
- `show_transition_points`: Logical. If `TRUE`, transition visits are highlighted.
- `show_lines`: Logical. If `TRUE`, a swimmer line is drawn across visits within each participant.
- `show_y_axis_labels`: Logical. If `TRUE`, show participant labels on the y-axis. Defaults to `FALSE`.
- `interactive`: Logical. If `TRUE`, return an interactive plotly object. Defaults to `FALSE`.
- `plot_title`: Optional custom plot title.
- `x_label`: Optional x-axis label.
- `y_label`: Optional y-axis label. Defaults to `NULL`.
- `return_data`: Logical. If `TRUE`, return both the plot and the processed data.
- `make_interactive`: Deprecated (since 19.15.0). Use `interactive` instead.

**Returns:** A `ggplot` object by default. If `interactive = TRUE`, returns a `plotly` object. If `return_data = TRUE`, returns a list with: `plot`: the `ggplot` or `plotly` object `plot_data`: the processed visit-level plotting data `participant_summary`: the participant-level summary table

**See also:** `PlotTimeSwimmer()`, `SummarizeTransitions()`, `PlotTimeDistribution()`

## `PlotTimeDistribution`

**Purpose:** Plot Time Distribution

**Canonical usage**
```r
PlotTimeDistribution(
  data,
  DateVariable = "Date"
)
```

**Description:** Plot the distribution of time-based data.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the time-based data.
- `DateVariable`: The name of the column in the data frame containing the date information. Default is "Date".
- `Data`: Deprecated (since 19.15.0). Use `data` instead.

**Returns:** A ggplot object displaying the distribution of time-based data.

**See also:** `PlotSwimmerTransitions()`, `PlotTimeSwimmer()`, `SummarizeTransitions()`

## `PlotTimeSwimmer`

**Purpose:** Plot longitudinal swimmer timelines

**Canonical usage**
```r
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
  base_size = 13
)
```

**Description:** Create swimmer-style longitudinal timeline plots from long-format visit data. Each row in the input data represents a subject visit or observation. The function can visualize longitudinal state trajectories, visit timing, and events over time.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame in long format with one row per visit or observation.
- `id_var`: Character string naming the participant ID column.
- `time_var`: Character string naming the time variable.
- `State`: Optional character string naming a state/group variable used for coloring timelines or visit points.
- `Event`: Optional character string naming a logical or binary event indicator variable.
- `EventType`: Optional character string naming an event category variable. Used for event point shapes/colors.
- `TimeScale`: Character. One of `"from_first"`, `"observed"`, or `"from_event"`. `"observed"` uses raw observed time values. `"from_first"` normalizes each subject relative to their first observed timepoint. `"from_event"` normalizes each subject relative to the first occurrence of `EventReference`.
- `EventReference`: Value identifying an event. For a logical indicator, set this to `TRUE`. With `NULL`, every nonmissing value gets a marker, including `FALSE` and 0. Required for `TimeScale = "from_event"`.
- `StateInterval`: Character. One of `"forward"` or `"point"`. `"forward"` extends the current state forward until the next visit. `"point"` only colors visit points without extending intervals.
- `Format`: Character. One of `"state_path"`, `"visit_points"`, `"event_rug"`, or `"minimal"`.
- `sort_by`: Character. One of `"duration"`, `"last_time"`, `"first_time"`, `"state"`, or `"id"`.
- `time_unit`: Character. One of `"auto"`, `"days"`, `"weeks"`, `"months"`, `"years"`, or `"visits"`.
- `Relabel`: Logical. If `TRUE`, use labels from `Codebook` or variable attributes when available.
- `codebook`: Optional codebook data frame with columns `Variable` and `Label`.
- `LineWidth`: Numeric line width for swimmer segments. Default is `5`.
- `point_size`: Numeric point size for visit/event points. Default is `2.5`.
- `Alpha`: Numeric alpha transparency for swimmer segments. Default is `0.9`.
- `base_size`: Base font size for the plot theme. Default is `13`.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `ID`: Deprecated (since 19.15.0). Use `id_var` instead.
- `Codebook`: Deprecated (since 19.15.0). Use `codebook` instead.
- `Time`: Deprecated. Use `time_var`.
- `SortBy`: Deprecated. Use `sort_by`.
- `TimeUnit`: Deprecated. Use `time_unit`.
- `PointSize`: Deprecated. Use `point_size`.
- `BaseSize`: Deprecated. Use `base_size`.

**Returns:** A `ggplot` object.

**See also:** `PlotSwimmerTransitions()`, `SummarizeTransitions()`, `PlotTimeDistribution()`

## `PlotVolcanoEffects`

**Purpose:** Plot volcano-style association effects

**Canonical usage**
```r
PlotVolcanoEffects(
  data,
  predictor_vars,
  outcome_var,
  covariates = NULL,
  outcome_type = c("auto", "continuous", "categorical"),
  EffectMetric = c("auto", "cohens_d", "log2fc"),
  adjust_method = "fdr",
  Alpha = 0.05,
  Format = c("tiered", "classic", "fdr_only", "directional", "effect_gradient",
    "minimal", "neon"),
  LabelMode = c("none", "top_n", "raw", "significant", "fdr", "extreme"),
  top_n = 10,
  Relabel = TRUE,
  codebook = NULL,
  InteractiveLabels = TRUE,
  color_by = NULL,
  TooltipData = NULL,
  TooltipFields = NULL,
  Pthresh = 0.05,
  PVar = "PValue",
  label_top_n = NULL,
  outline_fdr = FALSE,
  color_values = NULL,
  xlim = NULL,
  ylim = NULL,
  max_labels = NULL,
  label_strip = NULL,
  Standardization = c("both", "predictor", "none"),
  standardization_sample = c("model_complete", "feature_observed", "existing"),
  TreatOrdinalAs = "Categorical"
)
```

**Description:** Screen a set of predictor variables against one outcome and visualize the association results as volcano plots. The function supports continuous outcomes using standardized beta values, and two-group categorical outcomes using either Cohen-style standardized effects or log2 fold change effects. Optional covariates are included in the model for each predictor.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `predictor_vars`: Character vector of predictor variable names to screen.
- `outcome_var`: Character string naming the outcome variable.
- `covariates`: Optional character vector of covariate variable names.
- `outcome_type`: Outcome type. One of `"auto"`, `"continuous"`, or `"categorical"`. If `"auto"`, numeric outcomes are treated as continuous and nonnumeric two-level outcomes are treated as categorical.
- `EffectMetric`: Effect metric. One of `"auto"`, `"cohens_d"`, or `"log2fc"`. Used for two-group categorical outcomes. For continuous outcomes the default scales both variables. For two groups, `"cohens_d"` scales the biomarker by the overall SD of the complete model observations. With no covariates, the effect is the second group mean minus the first, divided by that SD. Factors follow their observed levels in factor order. Other values follow their natural sort order. Check `Group2Level` and `Group1Level` in `ResultsTable` to see which group is subtracted from which.
- `adjust_method`: Multiple-comparison correction method passed to `stats::p.adjust()` for `AdjustedPValue`. `FDR` and `PValueFDR` always use BH.
- `Alpha`: Significance threshold for raw and adjusted p-values. Default is `0.05`.
- `Format`: Color format. One of `"tiered"`, `"classic"`, `"fdr_only"`, `"directional"`, `"effect_gradient"`, `"minimal"`, or `"neon"`.
- `LabelMode`: Labeling mode. One of `"none"`, `"top_n"`, `"raw"`, `"significant"`, `"fdr"`, or `"extreme"`. `"raw"` labels variables with `PValue < Alpha`; `"significant"` is retained as an alias for `"raw"`. `"fdr"` labels variables with `FDR < Alpha`. The default is `"none"`.
- `top_n`: Number of variables to label when `LabelMode` is `"top_n"` or `"extreme"`. Default is `10`.
- `Relabel`: Logical. If `TRUE`, variable labels are used when available. Labels are pulled first from `Codebook` if supplied, then from variable label attributes. Default is `TRUE`.
- `codebook`: Optional codebook data frame with columns `Variable` and `Label`.
- `InteractiveLabels`: Logical. If `TRUE`, a `text` aesthetic is added for compatibility with `plotly::ggplotly(tooltip = "text")`. Default is `TRUE`.
- `color_by`: Optional category mapping used to color points in both `RawPPlot` and `FDRPlot`. Supply either a data frame with `Variable` and `Category` columns or a named atomic vector whose names are predictor variable names and whose values are categories. Tested predictors without a mapping are shown as `"Unmapped"` in grey. When `NULL` (the default), the existing significance-based `Format` colors are used unchanged.
- `TooltipData`: Optional one-row-per-variable data frame joined into the result table before plots are built.
- `TooltipFields`: Columns from `TooltipData` appended to interactive point tooltips. Defaults to every supplied annotation column.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `xVars`: Deprecated (since 19.15.0). Use `predictor_vars` instead.
- `yVar`: Deprecated (since 19.15.0). Use `outcome_var` instead.
- `Covariates`: Deprecated (since 19.15.0). Use `covariates` instead.
- `Codebook`: Deprecated (since 19.15.0). Use `codebook` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: Select `"PValue"` for raw p-values, `"PValueFDR"` for BH or `"AdjustedPValue"` for the method specified by `adjust_method`. With `adjust_method = "none"`, `AdjustedPValue` equals `PValue`. The BH column is still calculated.
- `label_top_n`: Optional non-negative integer. Label every FDR-significant feature, then add features in ascending nominal p-value order until at least this many are labeled. FDR-significant labels are never capped by this value, including when it is zero. Uses codebook labels and requires `ggrepel`. NULL preserves the existing `LabelMode`/`top_n` behavior.
- `outline_fdr`: Add black rings around points with FDR below `Alpha`.
- `color_values`: Optional named vector of colors for annotation categories or significance groups. Names define the legend order; absent categories remain in the legend to support common legends across panels.
- `xlim, ylim`: Optional finite increasing numeric pairs, applied as coordinate zooms to both plots. `ylim` uses the displayed negative log10 scale. When report controls are requested, zero p-values are displayed at `-log10(.Machine$double.xmin)` without changing the stored statistics.
- `max_labels`: Optional non-negative integer cap. Overrides `label_top_n` and legacy label modes: select FDR-significant features first by nominal p-value, then fill with nominally significant features (p < `Alpha`). Never exceeds the cap; zero disables point labels. NULL preserves existing behavior.
- `label_strip`: Optional regex removed from displayed point labels only. All matches are removed; ResultsTable (including PlotLabel), codebook labels, tooltips, and statistics are unchanged by this argument.
- `Standardization`: Scale both, predictor only, or neither for continuous outcomes.
- `standardization_sample`: Complete model rows (existing) or each observed column.
- `AdjustMethod`: Deprecated. Use `adjust_method`.
- `TopN`: Deprecated. Use `top_n`.
- `TreatOrdinalAs`: Use ordered levels as groups for the outcome by default. Use `"Continuous"` to analyze their ranks (1, 2, 3, ...). Numeric predictors use ranks.
- `OutcomeType`: Deprecated. Use `outcome_type`.
- `ColorBy`: Deprecated. Use `color_by`.

**Returns:** verb$RawPPlot uses raw p-values on the vertical axis. verb$FDRPlot uses BH values. verb$ResultsTable contains the plotted effects, `RawSignificant`, `FDRSignificant` and the selected `Significant` flag. Use verb$Results for standardized result columns and verb$Metadata to review the model and effect scaling.

**See also:** For a continuous outcome, `PlotForestFromTable()` displays confidence intervals from the fitted models. `PlotBetaProfile()` fits separate standardized models and groups predictors by category. See also `DifferentialAbundance_Analyze()`.

## `PlotZScore`

**Purpose:** Plot Z-score group differences with statistical significance

**Canonical usage**
```r
PlotZScore(
  data,
  TargetVar,
  variables,
  VariableCategories = NULL,
  Relabel = TRUE,
  sort = TRUE,
  RemoveXAxisLabels = TRUE,
  Ordinal = NULL,
  TreatOrdinalAs = "Continuous",
  Parametric = TRUE,
  alternative = c("two.sided", "greater", "less"),
  SigP_YCoord = 1.5,
  SigFDR_YCoord = 1.6,
  Pthresh = 0.05,
  PVar = "PValue",
  CategoryColumn = "Category"
)
```

**Description:** Compare group means across outcomes measured in different units. Each outcome is standardized across all observed groups for display. Tests use the original values.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the data to be analyzed.
- `TargetVar`: A string specifying the column name of the grouping variable.
- `variables`: A vector of strings specifying the column names of the variables to be analyzed.
- `VariableCategories`: A codebook with a `Variable` column, a vector named by variable, or a vector in the same order as the requested variables.
- `Relabel`: Logical; if TRUE, variables will be relabeled using their labels from the data frame.
- `sort`: Logical; if TRUE, variables will be sorted by category and p-value.
- `RemoveXAxisLabels`: Hide the individual variable labels on the x-axis. The axis has no title in either setting. For large panels, use `plotly::ggplotly(p_Zscore, tooltip = "text")` on the returned plot to see each label, group, sample size and mean on hover.
- `Ordinal`: TRUE uses `TreatOrdinalAs = "Continuous"`. FALSE excludes ordered factors.
- `TreatOrdinalAs`: How ordinal variables are handled. This numeric plot accepts `"Continuous"` or `"Exclude"`.
- `Parametric`: Logical; if TRUE, Welch tests (t-test/ANOVA) will be used; otherwise, non-parametric tests (Wilcoxon/Kruskal-Wallis) will be used.
- `alternative`: Hypothesis alternative for two-group tests. `"greater"` tests whether the second group factor level is greater than the first.
- `SigP_YCoord`: Numeric; the y-coordinate for marking significant p-values.
- `SigFDR_YCoord`: Numeric; the y-coordinate for marking significant FDR-adjusted p-values.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: With `"PValue"` (the default), blue stars mark raw p-values below `Pthresh`. Green stars mark p-values below the same threshold after Benjamini-Hochberg correction across testable outcomes. A biomarker can have both stars. Use `"PValueFDR"` to show only the green stars.
- `CategoryColumn`: Column in the codebook used to color the points. Defaults to `"Category"`. Use `"Subcategory"` for the biomarker examples.

**Returns:** A ggplot showing mean Z-scores by group. Use `p$Results` to check sample sizes, p-values and failed tests. `p$Metadata` records the analysis settings. A group with one observation has no estimated standard error.

**See also:** hrefhttps://rdastgh1.github.io/SciDataReportR/articles/getting-started.htmlSee full example `PlotBetaProfile()` to plot standardized regression coefficients for a continuous outcome, `MScore_CreateObject()`, `ZScore_CreateObject()`, `ZScore_Project()`

## `PrepareVisitChanges`

**Purpose:** Pair participants and calculate follow-up minus baseline

**Canonical usage**
```r
PrepareVisitChanges(
  data,
  id_var,
  visit_var,
  group_var,
  feature_vars,
  baseline,
  followup
)
```

**Description:** Shared by the metabolite and protein workflows. Only participants with a recorded, consistent group at both visits are included. Duplicate ID and visit combinations stop the calculation. No statistical tests are run.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Long data with one row per participant and visit.
- `id_var, visit_var, group_var`: Identifier, visit, and group column names.
- `feature_vars`: Numeric feature variable names. Ordered measurements use level ranks (1, 2, 3, ...).
- `baseline, followup`: Two distinct visit values.

**Returns:** A list with `Changes` (one row per eligible participant), `Audit` (unmatched IDs, group exclusions and missing values by feature) and `Metadata` (visit labels and direction of change).

**See also:** `FitLongitudinalMixedModels()`, `PlotFeatureTrajectories()`, `InterpolateLongitudinalData()`, `RCI_CreateObject()`

## `PrepSPSS`

**Purpose:** Prepare a data frame for SPSS export

**Canonical usage**
```r
PrepSPSS(
  data,
  path = NULL,
  name_map_path = NULL,
  label_map_path = NULL,
  return = c("list", "data", "map"),
  quiet = FALSE,
  show_map = FALSE,
  max_length = 64,
  max_label_length = 120,
  compress = "byte",
  ...
)
```

**Description:** `PrepSPSS()` converts column names to SPSS-safe variable names while preserving the original column names as variable labels. It also returns and optionally writes a name map so users can track original and exported names.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame or tibble.
- `path`: Optional file path ending in `.sav`. If supplied, the prepared data are written using `haven::write_sav()`.
- `name_map_path`: Optional file path for saving the name map as a CSV.
- `label_map_path`: Optional file path for saving the label map (all truncated labels alongside their original text) as a CSV.
- `return`: One of `"list"`, `"data"`, or `"map"`.
- `quiet`: Logical. If `FALSE`, prints a compact summary.
- `show_map`: Logical. If `TRUE`, prints the full original-to-SPSS name map. The default is `FALSE` because large scientific datasets can have thousands of renamed variables.
- `max_length`: Maximum SPSS variable-name length. Defaults to 64.
- `max_label_length`: Maximum value-label length in bytes. Defaults to 120, the SPSS limit enforced by `haven::write_sav()`. Factor levels and value labels longer than this are truncated and recorded in the label map.
- `compress`: Compression type passed to `haven::write_sav()`.
- `...`: Additional arguments passed to `haven::write_sav()` if `path` is supplied.

**Returns:** Depending on `return`, either a list (with elements `data`, `name_map`, and `label_map`), the prepared data frame, or the name map.

**See also:** `ReadSciData()`, `RevalueData()`

## `RCI_CreateObject`

**Purpose:** Create a Reliable Change Index (RCI) object

**Canonical usage**
```r
RCI_CreateObject(
  data,
  variables,
  DataFormat = c("wide", "long"),
  id_var,
  Method = "regression",
  BaselineSpecifier = NULL,
  FollowupSpecifier = NULL,
  SpecifierPosition = c("suffix", "prefix"),
  VisitColumn = NULL,
  VisitOrder = NULL,
  BaselineVisit = NULL,
  Confidence = 0.95,
  Relabel = TRUE,
  ReturnCombinedData = TRUE,
  visit_map = NULL
)
```

**Description:** Learn regression-based Reliable Change Index (RCI) models relative to a user-defined reference visit and calculate projected RCI values.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of canonical variable names.
- `DataFormat`: Either "wide" or "long".
- `id_var`: ID column.
- `Method`: Currently only "regression" is supported.
- `BaselineSpecifier`: Baseline visit identifier for wide data.
- `FollowupSpecifier`: Follow-up visit identifier for wide data.
- `SpecifierPosition`: Either "suffix" or "prefix".
- `VisitColumn`: Visit column for long data.
- `VisitOrder`: Optional ordering of visits.
- `BaselineVisit`: Reference visit used for RCI calculations.
- `Confidence`: Confidence interval threshold.
- `Relabel`: Logical; use variable labels when available.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `Variables`: Deprecated (since 19.15.0). Use `variables` instead.
- `ID`: Deprecated (since 19.15.0). Use `id_var` instead.
- `ReturnCombinedData`: Append scores and classifications to the original rows.
- `visit_map`: Optional named list for wide data, one entry per variable. Give exact column names by visit. For example, supply `list(CRP = c(BL = "CRP_BL", FU6 = "CRP_FU6"))` with `BaselineVisit = "BL"`. This replaces the specifiers and is saved for projection.

**Returns:** A SciDataReportR_RCI object. `RCIValues` contains scored pairs. `Scores` and optional `CombinedData` follow input order, with missing scores for baseline and excluded rows. `GeneratedVariables` lists the new columns. `RCIValues$OutsideReferenceRange` flags baseline values outside the range used to fit that visit's model. `Diagnostics` reports exclusions and model status by variable and visit. `Models` stores the fits by variable and, in `ByVisit`, by follow-up. `Variables`, `Metadata` and `Plots` contain labels, settings and figures.

**See also:** `RCI_Project()`, `FitLongitudinalMixedModels()`

## `RCI_Project`

**Purpose:** Project a trained RCI object onto new data

**Canonical usage**
```r
RCI_Project(
  data,
  object,
  id_var = NULL,
  ReturnCombinedData = TRUE
)
```

**Description:** Apply previously learned regression-based Reliable Change Index (RCI) models to a new or expanded longitudinal dataset WITHOUT refitting models.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `object`: A SciDataReportR_RCI object created with `RCI_CreateObject()`.
- `id_var`: Optional ID column override.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `ID`: Deprecated (since 19.15.0). Use `id_var` instead.
- `ReturnCombinedData`: Append results to the original data.
- `Object`: Deprecated. Use `object`.

**Returns:** See `RCI_CreateObject()`. The original models and thresholds are reused. Follow-ups without a matching reference model are listed in `Diagnostics`. An older model without visit-specific fits uses its original pooled fit.

**See also:** `RCI_CreateObject()`, `FitLongitudinalMixedModels()`

## `ReadSciData`

**Purpose:** Read a scientific data file with optional inspection

**Canonical usage**
```r
ReadSciData(
  path,
  sheet = NULL,
  header_row = NULL,
  col_names = TRUE,
  range = NULL,
  inspect = TRUE,
  print_inspection = interactive(),
  strict = FALSE,
  guess_max = 10000,
  delim = NULL,
  repair_names = TRUE,
  inspect_styles = FALSE,
  fast_delimited = TRUE,
  ...
)
```

**Description:** `ReadSciData()` imports common scientific data file formats while preserving original column names and labels as much as possible. It optionally calls `InspectFile()` before import to flag common issues such as multiple sheets, metadata rows, unnamed columns, duplicate column names, and formatting.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `path`: Path to the file.
- `sheet`: Sheet name or index for Excel files.
- `header_row`: Row containing column names for Excel files. If `NULL`, `ReadSciData()` may use the probable header row detected by `InspectFile()`.
- `col_names`: Passed to file readers where applicable. For Excel files, use `TRUE`, `FALSE`, or a character vector.
- `range`: Optional Excel range passed to `readxl::read_excel()`.
- `inspect`: Logical. If `TRUE`, inspect the file before importing.
- `print_inspection`: Logical. If `TRUE`, print compact inspection results when issues are detected. Defaults to `interactive()`.
- `strict`: Logical. If `TRUE`, stop when inspection detects potential issues.
- `guess_max`: Maximum rows used for type guessing where supported.
- `delim`: Delimiter for `.txt` files. Defaults to tab.
- `repair_names`: Logical. If `TRUE`, repair blank and duplicate column names after import.
- `inspect_styles`: Logical. If `TRUE`, inspect Excel workbook formatting. This can be slower and noisier for large workbooks.
- `fast_delimited`: Logical. If `TRUE`, use `data.table::fread()` for delimited text files when available and when no extra reader arguments are supplied through `...`. This is usually much faster than `readr` for large `.csv`, `.tsv`, and `.txt` files.
- `...`: Additional arguments passed to the underlying reader.

**Returns:** Imported data object. Inspection metadata is attached as the `scidata_inspection` attribute when `inspect = TRUE`.

**See also:** `InspectFile()` to inspect a file without importing it, `Codebook_CreateTemplate()` to build a codebook from the imported frame, and `RevalueData()` to apply it.

## `RemoveString`

**Purpose:** Edit variable lists and reverse factor levels

**Canonical usage**
```r
InsertValues(vec, values, after_value, location = "after")

RemoveString(Orig, Remove)
```

**Description:** Use `InsertValues()` and `RemoveString()` to edit a vector of variable names. Use `ReverseFactorLevels()` to change the order of factor levels in a data frame.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `InsertValues`, `ReverseFactorLevels`

**Arguments**
- `vec`: Character vector to update.
- `values`: Values to insert, in the order supplied.
- `after_value`: A single nonmissing value in `vec`. If repeated, the first match is used. A missing match raises an error.
- `location`: Insert `"before"` or `"after"` the match.
- `Orig`: Original character vector.
- `Remove`: Values to remove. Absent values are ignored.
- `data`: Data frame containing the factors.
- `variables`: Names of factor columns to reverse.
- `df`: Deprecated. Use `data`.

**Returns:** `InsertValues()` and `RemoveString()` return a vector. Removing entries preserves the order and duplicates of the remaining values. `ReverseFactorLevels()` returns a data frame with the selected factor levels reversed and the variable labels retained.

**See also:** `GetNumVars()` and `GetCatVars()` to select variables by type.

## `ReplaceMissingLabels`

**Purpose:** Fill in missing variable labels

**Canonical usage**
```r

```

**Description:** Use the column name when a variable label is missing, empty or contains only spaces. Existing labels are retained.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `df`: Deprecated (since 19.15.0). Use `data` instead.

**Returns:** The data frame with variable labels added where needed.

**See also:** `RevalueData()`

## `RevalueData`

**Purpose:** Revalue Data

**Canonical usage**
```r
RevalueData(
  data,
  codebook,
  missingVal = -999,
  splitchar = ";",
  on_error = c("stop", "warn"),
  time_types = NULL,
  time_units = NULL,
  time_formats = NULL
)
```

**Description:** Apply the codebook’s missing-value codes, recodes, variable types and labels before summarizing or modeling the data. Use `recoded$RevaluedData` for the analysis.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data.frame or tibble to be revalued.
- `codebook`: A data.frame with columns: Variable, Recode, Code, Type, Label, MissingCode, TimeUnit, TimeFormat. Only Variable is required. (Backward compatible: if MissingCode is absent/NA, will fall back to Missing.)
- `missingVal`: Fallback missing-value code, initially `-999`. The function checks `codebook$MissingCode` first, then the older `Missing` field, then `missingVal`.
- `splitchar`: Separator used in VarTypes$Code between pairs (default ";").
- `on_error`: Stop at the first conversion error (the default). With `"warn"`, keep the original column and record the error in `errors` and `warninglist`. A conversion that creates missing values beyond the declared missing codes counts as an error.
- `DatatoRevalue`: Deprecated (since 19.15.0). Use `data` instead.
- `VarTypes`: Deprecated (since 19.15.0). Use `codebook` instead.
- `time_types`: Optional named character overrides: clock or duration. Resolve before codebook Type declarations, then attached scidr_type metadata.
- `time_units`: Named input-unit overrides for numeric temporal columns: secs, mins, hours, days, weeks (usual aliases accepted). Existing typed hms/difftime objects retain their own physical values and unit attributes.
- `time_formats`: Named text-format overrides: HMS, HM or MS. Text durations require an explicit format; clock text supports HMS or HM. Fractional seconds and signed/long durations are supported. No midnight rollover is inferred.

**Returns:** `RevaluedData` contains the recoded data. Check `warninglist`, `errors` and `recodedvars` to review the conversion. `not_in_data` lists codebook entries absent from the data. Use `setdiff(names(df_All), SampleVariableTypes$Variable)` to check the other direction. `TimeMetadata` records clock and duration conversions.

**See also:** `ConvertOrdinalToNumeric()`, `CreateBinaryMapping()`, `PrepSPSS()`, `ReadSciData()`

## `ReverseFactorLevels`

**Purpose:** Edit variable lists and reverse factor levels

**Canonical usage**
```r
InsertValues(vec, values, after_value, location = "after")

RemoveString(Orig, Remove)
```

**Description:** Use `InsertValues()` and `RemoveString()` to edit a vector of variable names. Use `ReverseFactorLevels()` to change the order of factor levels in a data frame.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `InsertValues`, `RemoveString`

**Arguments**
- `vec`: Character vector to update.
- `values`: Values to insert, in the order supplied.
- `after_value`: A single nonmissing value in `vec`. If repeated, the first match is used. A missing match raises an error.
- `location`: Insert `"before"` or `"after"` the match.
- `Orig`: Original character vector.
- `Remove`: Values to remove. Absent values are ignored.
- `data`: Data frame containing the factors.
- `variables`: Names of factor columns to reverse.
- `df`: Deprecated. Use `data`.

**Returns:** `InsertValues()` and `RemoveString()` return a vector. Removing entries preserves the order and duplicates of the remaining values. `ReverseFactorLevels()` returns a data frame with the selected factor levels reversed and the variable labels retained.

**See also:** `GetNumVars()` and `GetCatVars()` to select variables by type.

## `scale_color_pvalue`

**Purpose:** Color and fill scales for p-values

**Canonical usage**
```r
scale_color_pvalue(
  palette = "inferno",
  direction = -1,
  name = "P-value",
  breaks = c(1, 0.1, 0.05, 0.01, 0.001, 1e-05, 1e-08),
  labels = .format_pvalue_labels,
  limits = c(1e-08, 1),
  na.value = "grey80",
  guide = NULL,
  ...
)

scale_fill_pvalue(
  palette = "inferno",
  direction = -1,
  name = "P-value",
  breaks = c(1, 0.1, 0.05, 0.01, 0.001, 1e-05, 1e-08),
  labels = .format_pvalue_labels,
  limits = c(1e-08, 1),
  na.value = "grey80",
  guide = NULL,
  ...
)
```

**Description:** Use `scale_color_pvalue()` for points and lines and `scale_fill_pvalue()` for bars and heatmap cells. Supply p-values on their original scale. The color scale gives more space to values near 0.05, 0.01 and 0.001. Colors become less saturated above 0.05.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `scale_fill_pvalue`

**Arguments**
- `palette`: Either `"inferno"` or `"viridis"`.
- `direction`: With `-1`, smaller p-values have darker colors. Use `1` to reverse the palette.
- `name`: Legend title.
- `breaks`: P-values to show on the legend.
- `labels`: Function or character vector for the legend labels.
- `limits`: Range of p-values. Values outside the range use the color at the nearest limit.
- `na.value`: Color for missing values.
- `guide`: Legend guide. The default is a taller color bar. Use `"colourbar"` for the standard ggplot2 color bar.
- `...`: Additional arguments to `ggplot2::continuous_scale()`.

**Returns:** A continuous ggplot2 scale.

**See also:** ColorScales, `SciDataPalette()`, `geom_starcaption()`

## `scale_color_SciData`

**Purpose:** Color scales for categorical variables

**Canonical usage**
```r
scale_color_SciData(...)

scale_fill_SciData(...)
```

**Description:** Apply `SciDataPalette()` to categorical groups in a ggplot. Use `scale_color_SciData()` for points, lines and outlines and `scale_fill_SciData()` for filled areas, bars and boxes.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `scale_fill_SciData`

**Arguments**
- `...`: Additional arguments to `ggplot2::scale_color_manual()` or `ggplot2::scale_fill_manual()`. The palette supplies `values`.

**Returns:** A discrete ggplot2 scale.

**See also:** `SciDataPalette()`, PValueScales, `geom_starcaption()`

## `scale_fill_pvalue`

**Purpose:** Color and fill scales for p-values

**Canonical usage**
```r
scale_color_pvalue(
  palette = "inferno",
  direction = -1,
  name = "P-value",
  breaks = c(1, 0.1, 0.05, 0.01, 0.001, 1e-05, 1e-08),
  labels = .format_pvalue_labels,
  limits = c(1e-08, 1),
  na.value = "grey80",
  guide = NULL,
  ...
)

scale_fill_pvalue(
  palette = "inferno",
  direction = -1,
  name = "P-value",
  breaks = c(1, 0.1, 0.05, 0.01, 0.001, 1e-05, 1e-08),
  labels = .format_pvalue_labels,
  limits = c(1e-08, 1),
  na.value = "grey80",
  guide = NULL,
  ...
)
```

**Description:** Use `scale_color_pvalue()` for points and lines and `scale_fill_pvalue()` for bars and heatmap cells. Supply p-values on their original scale. The color scale gives more space to values near 0.05, 0.01 and 0.001. Colors become less saturated above 0.05.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `scale_color_pvalue`

**Arguments**
- `palette`: Either `"inferno"` or `"viridis"`.
- `direction`: With `-1`, smaller p-values have darker colors. Use `1` to reverse the palette.
- `name`: Legend title.
- `breaks`: P-values to show on the legend.
- `labels`: Function or character vector for the legend labels.
- `limits`: Range of p-values. Values outside the range use the color at the nearest limit.
- `na.value`: Color for missing values.
- `guide`: Legend guide. The default is a taller color bar. Use `"colourbar"` for the standard ggplot2 color bar.
- `...`: Additional arguments to `ggplot2::continuous_scale()`.

**Returns:** A continuous ggplot2 scale.

**See also:** ColorScales, `SciDataPalette()`, `geom_starcaption()`

## `scale_fill_SciData`

**Purpose:** Color scales for categorical variables

**Canonical usage**
```r
scale_color_SciData(...)

scale_fill_SciData(...)
```

**Description:** Apply `SciDataPalette()` to categorical groups in a ggplot. Use `scale_color_SciData()` for points, lines and outlines and `scale_fill_SciData()` for filled areas, bars and boxes.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `scale_color_SciData`

**Arguments**
- `...`: Additional arguments to `ggplot2::scale_color_manual()` or `ggplot2::scale_fill_manual()`. The palette supplies `values`.

**Returns:** A discrete ggplot2 scale.

**See also:** `SciDataPalette()`, PValueScales, `geom_starcaption()`

## `SciDataPalette`

**Purpose:** SciDataReportR qualitative color palette

**Canonical usage**
```r
SciDataPalette(n = NULL, names = TRUE)
```

**Description:** Return colors from the SciDataReportR qualitative color system. The palette is designed for categorical scientific graphics and begins with the package anchor colors, Navy and Orange.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `n`: Number of colors to return. If `NULL`, return the full palette.
- `names`: Logical indicating whether to preserve the color names.

**Returns:** A character vector of hexadecimal color values.

**See also:** ColorScales, PValueScales, `geom_starcaption()`

## `SOM_CheckResiduals`

**Purpose:** Per-variable misfit to the SOM map

**Canonical usage**
```r
SOM_CheckResiduals(object, cutoff = 3)
```

**Description:** NoveltyP asks how far a person is from their best-matching node overall. A person can be close overall yet badly fitted on one test (typical on five tests, extreme on one). This splits each person's misfit by variable: the absolute residual (z-score minus the node prototype) divided by that variable's cross-fitted training root-mean-square residual, so 1 is a typical misfit on that test for a person the map was not trained on. Parameter-only projections use aggregate training mean squared residuals; individual training residuals are not required or reconstructed.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A finalized SOM pipeline fit (training people, cross-fitted residuals) or a `Cluster_Project()` result of one (projected people).
- `cutoff`: Flag a person when any scaled residual exceeds this (default 3).

**Returns:** Tibble, one row per person with residuals: `.row_id`, `Resid_<variable>` (scaled), `MaxResidual`, `WorstVariable` and `Flag_VariableMisfit`.

**See also:** `SOM_ExplainAssignment()`, `SOM_PlotMap()`

## `SOM_ExplainAssignment`

**Purpose:** Explain participants' SOM + Mclust assignments

**Canonical usage**
```r
SOM_ExplainAssignment(object, row, data = NULL)
```

**Description:** Shows how a participant's cluster is reached: their best-matching SOM node (hard assignment), the nearest nodes used by soft assignment with their distances and weights, each of those nodes' Mclust cluster probabilities, and the blended soft probabilities. Everything is computed with the model's own settings, so the results reproduce the model's `Cluster_Hard`, `Cluster_Soft`, verbSoftProb_* and boundary flags.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A model from `CreateClusterModel_SOM_MClust()`.
- `row`: Row number(s) to explain: rows of `data`, or of the training data (`object$DataWithClusters`) when `data` is `NULL`.
- `data`: Optional new data. Rows are scaled with the frozen training preprocessing, as `Cluster_Project()` does. `NULL` explains training participants.

**Returns:** An object of class `SOMAssignmentExplanation`: a list with personOne row per explained row: `Row`, best-matching node (`SOM_Node`, `SOM_Distance`, `NodeN` training participants on it), `Cluster_Hard`, `Cluster_Soft`, `SoftMargin`, `SoftEntropy`, `Flag_BoundaryParticipant`, `BoundaryReason`, verbSoftProb_*, and `Cluster` under the model's `assignment` rule. nodesOne row per explained row and nearest node: `Row`, `Rank`, `NodeID`, `Distance`, `Weight`, the node's cluster (`NodeCluster`), `NodeN`, and the node's Mclust probabilities verbNodeProb_*. settingsThe assignment settings used. Printing it writes the explanation out. Pass `nodes$NodeID` to `SOM_PlotMap()`'s `highlight_nodes` to show the nodes on the map.

**See also:** `SOM_CheckResiduals()`, `SOM_PlotMap()`

## `SOM_GridDecisionTable`

**Purpose:** Formatted decision table for a SOM grid screen

**Canonical usage**
```r
SOM_GridDecisionTable(x)
```

**Description:** Review the candidate map sizes from `SOM_ScreenGrid()`. Check how many nodes are empty or contain only one participant before selecting a grid.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: A `SOMGridScreen` object.

**Returns:** A data frame with one row per screened side: map measures and pass/fail on selection criteria and a descriptive noise comparison.

**See also:** `SOM_ScreenGrid()`, `SOM_SelectGrid()`

## `SOM_PlotMap`

**Purpose:** Plot the SOM of a SOM + Mclust model

**Canonical usage**
```r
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

**Description:** Draws the trained self-organizing map as its grid of nodes, coloured by cluster, by the number of participants on each node, by the share of boundary participants, by the U-matrix, or by one clustering variable. Black lines mark cluster borders: the edges between neighbouring nodes that belong to different clusters.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A model from `CreateClusterModel_SOM_MClust()` or a `Cluster_Project()` result using its frozen training map.
- `fill`: What to colour nodes by: `"Cluster"` (each node's Mclust cluster), `"People"` (training participants whose best-matching node it is), `"Boundary"` (the share of those participants flagged as boundary participants under soft assignment), `"UMatrix"` (the mean distance from the node's prototype to its neighbours' prototypes), or the name of a clustering variable (the node prototypes' values for that variable, on the scale the SOM was trained on). `"None"` draws light-grey nodes with white outlines and no background-fill legend.
- `borders`: Logical; draw cluster borders.
- `highlight_nodes`: Optional node IDs to outline, for example `SOM_ExplainAssignment(model, row)$nodes$NodeID`.
- `title`: Plot title. `NULL` names the point layer, radar layer, or `fill`, in that priority order.
- `glyph`: Optional node glyph: `"None"` (default) or `"Radar"`, a circular glyph with one variable-coloured wedge per clustering variable.
- `glyph_variables`: Clustering variables to show as wedges, using raw or `Z_` names. `NULL` uses all variables in model order.
- `glyph_colour`: Wedge outline colour; default `"white"`. Use `"Cluster"` (or the model's cluster-column name) for node phenotype colours from SciDataPalette, or a literal colour such as `"black"`. Wedge fills always identify variables.
- `glyph_alpha`: Wedge fill and outline opacity, between 0 and 1; default 0.8.
- `glyph_linewidth`: Wedge outline width; default 0.3.
- `points`: Logical; draw individuals inside their best-matching nodes.
- `data`: Optional point data containing `SOM_Node`, or the model's `id_var` to join to `object$DataWithClusters`. Defaults to `object$DataWithClusters`. Missing node assignments are dropped with a count message. Joins preserve input rows and report unmatched/missing IDs, duplicate input keys, and added columns; duplicate model IDs cause an error.
- `point_colour`: A column name (checked first) or literal colour. Cluster columns always use the discrete cluster palette, including numeric IDs. Character, factor and logical columns use SciDataPalette; numeric columns use viridis.
- `point_alpha`: Constant opacity (default 0.6), or a numeric column name mapped through an alpha scale with range `c(0.1, 1)`.
- `point_size`: Point size; default 0.3.
- `seed`: Local jitter seed; default 23492L. The global RNG state is preserved.

**Returns:** A `ggplot` object.

**See also:** `SOM_CheckResiduals()`, `SOM_ExplainAssignment()`, `SOM_PlotMap3D()`, `SOM_PlotSoftMembership()`

## `SOM_PlotMap3D`

**Purpose:** View a SOM and its people in three training principal components

**Canonical usage**
```r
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

**Description:** Projects frozen node vectors and mapped people into the first three principal components of the matrix used to train the SOM. Lines connect adjacent grid nodes, making folds and stretches visible. This diagnostic does not refit or reassign the model.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A fitted SOM + Mclust, k-means, hierarchical or HDBSCAN pipeline, or a Cluster_Project result retaining its frozen training map and residuals.
- `color_by`: Colour people by numbered Cluster (default) or NoveltyP, using `scale_color_pvalue()` for the latter. Nodes always use their saved cluster colours.
- `show_training`: For projections, show mapped training people as a small grey translucent reference cloud (default TRUE). Ignored for fits.
- `show_links`: For projections, add one dark line from each mapped person to their saved best-matching node (default FALSE). Ignored for fits; links do not recompute nodes or distances. A link shows only the part of the person's distance that lies in PC1-PC3, so a short link can still belong to a person far from the map; hover the person for the full distance.
- `shape_by`: DistanceFit or none. Omitted: DistanceFit for projections, none for fits. Typical uses circle, Unusual diamond, Outlier x. These are fixed marker symbols, independent of cluster colours or p-value colours.
- `show_grid`: Draw the light grey lines joining adjacent grid nodes (default TRUE). Set FALSE to see links without the grid.
- `max_people`: Optional maximum number of people to draw (default NULL, everyone). Larger cohorts are randomly thinned after residuals are aligned; node sizes still reflect every mapped person.
- `seed`: Seed for the thinning draw, default 23492L. The global random stream is restored afterwards.

**Returns:** A titled plotly htmlwidget with grid edges, cluster-coloured nodes sized by the displayed cohort's occupancy, and smaller translucent people. Node hover text reports node number, people and cluster; person hover text reports ID, cluster, MembershipProbability and NoveltyP (NA if unavailable). PC axes include training explained variance. Unmapped people are excluded with a message. Legend entries are Grid, Nodes, the grey Training people reference and Links where applicable, plus separate cluster/shape keys. The person colour bar describes the selected variable. Projected people are drawn last. Cluster-colour and DistanceFit-shape keys are separate legend groups and do not multiply by cluster. Three independent training components are required.

**See also:** `SOM_PlotMap()`, `SOM_PlotSoftMembership()`

## `SOM_PlotSoftMembership`

**Purpose:** Inspect person-level SOM soft membership

**Canonical usage**
```r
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

**Description:** Compare the membership probabilities for each participant across clusters. Similar probabilities in several clusters indicate an uncertain assignment.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `object`: A fitted Pipeline_SOM_MClust model or its Cluster_Project result.
- `clusters`: Optional subset of at least two cluster numbers, in vertex order. NULL shows every cluster in numerical order. Subsets condition on their retained probability, shown by opacity; RemainingProbability records the omitted mass.
- `color_by`: Name of a person-level or input-data column to color points by. Default Cluster; numeric columns use a continuous SciDataReportR palette. "BoundaryRule" colours people by which rule flagged them: Clear, Margin, Entropy or Both (margin below and entropy above the saved cut-offs).
- `margin_thresholds`: Optional finite preview margin cut-offs in between zero and one. Curves default to 101 cut-offs from 0 to 0.5 and always include the saved setting and supplied values. The legacy grid also uses supplied previews.
- `entropy_thresholds`: Optional finite entropy preview cut-offs in between zero and one. Curves default to 0.4, 0.5, 0.6, 0.7, 0.8 and 0.9, plus the saved setting and an entropy-rule-off curve. The legacy grid retains its existing defaults.
- `shading_n`: Maximum hit-and-run draws per unresolved fibre (default 500L). Stop when both clear and flagged witnesses are found; certified cells need no draws. Sampling never certifies absence of a flag or clear membership.
- `seed`: Isolated fibre-sampling seed, default 23492L; caller RNG restored.
- `shading`: rule (default) certifies fibre rules; none omits shading. Rule needs all clusters shown; a cluster subset is drawn without shading.
- `shading_bins`: Bins per polygon axis (default 150L).

**Returns:** A list with the following elements: plotsPolygon, MarginEntropy, ThresholdCurves, and deprecated ThresholdGrid ggplots. ThresholdGrid remains available for one release. datapeople (mapped rows), polygon (PolygonX/Y, retained and RemainingProbability), vertices (Cluster, PolygonX/Y), shading (bin centres, BinX/BinY/Bin, Rule/Certified/WitnessFlagged/WitnessClear/SampleN and conservative MinimumMarginLower/MaximumEntropyUpper), threshold_curves, threshold_grid, and settings. BoundaryPct and all returned shares are 0-1; curves display percentages. Entropy is NA for the entropy-rule-off curve. excluded_nNumber of unmapped input people excluded from the plots. notesExclusion notes, including mapped people with zero probability in selected clusters, omitted from Polygon only; and unresolved rule-cell counts.

**See also:** `SOM_PlotMap()`, `SOM_PlotMap3D()`

## `SOM_RefitSensitivity`

**Purpose:** Refit an explicit participant-exclusion SOM sensitivity model

**Canonical usage**
```r
SOM_RefitSensitivity(
  object,
  data,
  exclude_row_ids,
  exclusion_reason,
  stability_resamples = 30L,
  seed = 23492L,
  ...
)
```

**Description:** Creates a separately labelled sensitivity model after a reviewer-specified exclusion. It never changes the source model and records the excluded row IDs and stated reason in the returned object.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A confirmed or ordinary `Pipeline_SOM_MClust` object.
- `data`: The original analysis data.
- `exclude_row_ids`: Explicit `.row_id` values to exclude.
- `exclusion_reason`: Human-readable reason recorded in provenance.
- `stability_resamples`: Sensitivity-model refits, default 30.
- `seed`: Root random seed for the refits, default 23492L.
- `...`: Additional arguments passed to `CreateClusterModel_SOM_MClust()`.

**Returns:** A separate `Pipeline_SOM_MClust` sensitivity model.

**See also:** `SOM_ScreenGridStability()`, `CreateClusterModel_SOM_MClust()`

## `SOM_ScreenGrid`

**Purpose:** Screen SOM grid sizes from the map alone

**Canonical usage**
```r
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

**Description:** Trains self-organizing maps over a range of square grid sizes and measures each map before any clustering model is fitted. No value of `k` and no Mclust covariance model enters the screen, so the chosen map is fixed before candidate cluster solutions are compared on it. `CreateClusterModel_SOM_MClust()` runs this screen automatically when no grid size is supplied. For every side the screen reports: resolution: variance captured and quantization error (mean distance from each person to their node); map error: topographic error (share of people whose two closest nodes are not adjacent); neighbourhood preservation: trustworthiness and continuity on a sample of people (Venna and Kaski, 2001); sparse nodes: empty, one-person and low-density nodes; stability: Cohen's kappa for "same or adjacent node" between pairs of maps, both across seeds and across seeds plus jitter (small normal noise added to every z-score; Hennig, 2007). Every participant is kept in every refit: subsamples overstate sparse nodes because the final map is trained on everyone. Trustworthiness measures whether the map's k = 10 nearest neighbours are also neighbours in the data (Venna and Kaski; k is reduced for tiny samples). Continuity measures whether the data's k = 10 nearest neighbours remain neighbours on the map (Venna and Kaski; the same small-sample reduction applies). Low-density nodes are occupied nodes with fewer than `low_density_n` people, reported only, alongside empty nodes. Neighbour kappa is agreement beyond chance between two refitted maps on whether sampled pairs share or neighbour a node; it is reported only and typically falls as map size grows. The grid is then chosen by `SOM_SelectGrid()`.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Numeric clustering variables. Defaults to all numeric columns.
- `ZScoreType, ZScoreObject, ZScoreVars`: Preprocessing, as in `CreateClusterModel_SOM_MClust()`, so the screen sees the same matrix as the pipeline.
- `sides`: Optional integer vector of square grid sides to screen. By default the screen covers two sides below the smaller of the variable floor and the 5 * sqrt(n) target, up to two sides above the larger of the two, and never more than one side past the cap. Wide ranges are screened every other side, always keeping the floor, target and cap.
- `refits`: Map refits per side for each perturbation (seed, and seed plus jitter). Default `5`, or `3` when there are more than 5,000 participants.
- `jitter_sd`: Stability-perturbation SD in z-score units, one value or one per variable (default 0.25). Independent of measurement noise: changing reliability or noise_sd alone does not change the refitted maps.
- `seed`: SOM seed, default 23492L. The first seed refit of each side is exactly the map `CreateClusterModel_SOM_MClust()` trains with the same seed.
- `som_topo, som_neigh, som_epochs`: SOM topology, neighbourhood function and batch epochs, matching the pipeline defaults.
- `min_nodes_per_variable, max_nodes_per_variable, max_nodes, max_one_person_prop, max_empty_prop, select`: Selection settings passed to `SOM_SelectGrid()`.
- `low_density_n`: Nodes holding fewer than this many people are counted as low-density (reported, not used for selection). Default `3`.
- `pair_sample`: Number of person pairs sampled for neighbour kappa.
- `trust_sample, trust_k`: Sample size and neighbourhood size for trustworthiness and continuity.
- `progress`: Print one line per screened side.
- `cores`: Workers for per-side refits, using the clustering stability backend. Default 1. Seeds are fixed per fit; serial and parallel metrics match. refit_status records failures and table reports seed/jitter success rates. If all seed fits fail for a side, screening stops with the cause.
- `reliability`: Optional measurement reliability in between zero and one, one value or one per fitting variable, in fitting-variable order. The noise diagnostic uses noise_sd = sqrt(1 - reliability), in z-score units. Cannot be combined with noise_sd. Values of 1 imply zero measurement noise.
- `noise_sd`: Optional nonnegative measurement noise SD in z-score units, one value or one per variable. If neither noise_sd nor reliability is supplied, assume 0.25 per variable, independently of jitter_sd. Settings retain noise_sd, reliability, noise_source, noise_description and the Euclidean noise_distance = sqrt(sum(noise_sd^2)); the source is described in settings and this help page. table$FinerThanNoise records whether mean quantization error is below this level; despite its historical name, it does not establish noise fitting.

**Returns:** A `SOMGridScreen` object with `table` (one row per side), `refit_status` (Side, Refit, Type, Status, Error for seed and jitter fits), `table$SuccessRate_seed` and `table$SuccessRate_jitter` (shares fitted), `refits` (one row per seed refit), `pairs` (one row per pair of refits), `selection` (chosen side, floor, ceilings, reason, warnings) and `settings` and `plots$screen`. The screening figure uses one column of panels with a shared x axis and in-panel labels; its `recommended_height` attribute gives a suggested height in inches (9 inches for five panels). `plot()` returns the same figure. Use `SOM_GridDecisionTable()` for a formatted table.

**See also:** `SOM_SelectGrid()`, `SOM_GridDecisionTable()`

## `SOM_ScreenGridStability`

**Purpose:** Screen fixed SOM map designs before selecting cluster count

**Canonical usage**
```r
SOM_ScreenGridStability(
  data,
  variables = NULL,
  k_range = 2:10,
  models = c(1, 2, 3),
  grid_candidates = NULL,
  topologies = c("hexagonal", "rectangular"),
  node_weighting = c("uniform", "occupancy"),
  screen_scope = c("map", "joint"),
  screen_resamples = 3L,
  seed = 23492L,
  seed_som = seed,
  seed_stability = as.integer((as.double(seed) + 1)\%\%.Machine$integer.max),
  stability_cores = NULL,
  pair_sample = 10000L,
  neighborhood_sample = 500L,
  neighborhood_k = 10L,
  ...
)
```

**Description:** In its default `"map"` scope, this function refits only SOM preprocessing and map training. It selects a representation for later, fixed-map Mclust comparisons without fitting a mixture or varying `k`. The legacy joint SOM + Mclust screen remains available with `screen_scope = "joint"`. The `"map"` scope is superseded by `SOM_ScreenGrid()`, which keeps every participant (seed and jitter refits instead of 90% subsamples), does not use k or Mclust parameter counts, and selects a grid automatically.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame supplied to `CreateClusterModel_SOM_MClust()`.
- `variables`: Numeric clustering variables.
- `k_range`: Requested profile counts. In `"map"` scope, the largest requested value defines the automatic candidate-resolution ladder but Mclust is not fitted and no k is selected.
- `models`: Mclust covariance-model families. In `"map"` scope they are not fitted, but their largest requested parameter count supplies a candidate-map support floor.
- `grid_candidates`: Optional square side lengths or a data frame with `som_xdim` and `som_ydim`. The map-scope default includes approximately 10, 20, and 30 nodes per maximum requested profile, plus 3x3 and 10x10 anchors and a parameter-support floor for the largest requested Mclust family. User-supplied candidates are retained unchanged.
- `topologies`: SOM topologies to screen.
- `node_weighting`: Node-mixture definitions. Ignored in `"map"` scope.
- `screen_scope`: `"map"` (default) for k-informed, Mclust-free SOM screening or `"joint"` for the earlier grid-by-k Mclust workflow.
- `screen_resamples`: Map refits per candidate. The map default is 3; the explicit joint workflow retains its prior default of 10.
- `seed`: Root random seed, default 23492L.
- `seed_som`: Fixed SOM initialization seed used for every refit of a candidate design.
- `seed_stability`: Seed for participant subsampling and metric sampling.
- `stability_cores`: Optional parallel workers for joint-screen refits; map-screen refits are intentionally lightweight and serial.
- `pair_sample`: Number of complete-cohort participant pairs used for orientation-invariant grid-distance preservation.
- `neighborhood_sample`: Number of participants used for local-neighbor overlap; sampling is deterministic from `seed_stability`.
- `neighborhood_k`: Number of local grid neighbors per sampled participant.
- `stability_seed`: Deprecated alias for `seed_stability`.
- `...`: Additional arguments passed to `CreateClusterModel_SOM_MClust()`.

**Returns:** A `SOMGridStabilityScreen` object. Map scope returns a decision table and per-refit `map_replicates`; joint scope returns the prior grid-by-k Mclust decision table. Fit the selected grid and k with `CreateClusterModel_SOM_MClust()`.

**See also:** `SOM_RefitSensitivity()`, `CreateClusterModel_SOM_MClust()`

## `SOM_SelectGrid`

**Purpose:** Choose a SOM grid size from a grid screen

**Canonical usage**
```r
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

**Description:** Applies the map-only selection rule to a `SOM_ScreenGrid()` result. Thresholds can be changed and the choice redone without refitting any maps. Floor: `min_nodes_per_variable` nodes per clustering variable (default 3), so the mixture step has enough nodes to estimate spread in every dimension. Ceiling: the smallest of the sparsity ceiling: the largest side before the smoothed one-person share exceeds `max_one_person_prop` or the smoothed empty share exceeds `max_empty_prop`; the effective cap: the larger of `max_nodes_per_variable * p` (default 30 nodes per variable) and the rounded target grid's node count, limited by `max_nodes` only when explicitly supplied. The per-variable cap can never block the 5 * sqrt(n) target. Choice: the 5 * sqrt(n) target (Vesanto et al., 2000), moved into the allowed range. A floor above the ceiling errors; supply explicit dimensions or revise the screen settings. The chosen map is also checked: a warning is given if its topographic error is high compared with the other sides screened (a folded map), or if its trustworthiness is below 0.80.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: A `SOMGridScreen` object.
- `min_nodes_per_variable`: Floor, in nodes per clustering variable.
- `max_nodes_per_variable`: Nominal cap in nodes per variable (default 30). The effective cap is max(max_nodes_per_variable * p, target grid nodes), so it never blocks the rounded 5 * sqrt(n) target. For n = 18000 and p = 15, the 26 by 26 target is allowed despite 30 * 15 = 450. An explicit max_nodes may still reduce that cap.
- `max_nodes`: Optional absolute cap on the number of nodes.
- `max_one_person_prop`: Largest allowed smoothed share of one-person nodes.
- `max_empty_prop`: Largest allowed smoothed share of empty nodes.
- `noise_sd`: Measurement noise SD in z-score units (scalar or one per variable). Mutually exclusive with reliability. NULL retains a screen's resolved measurement noise, or assumes 0.25 per variable for older screens.
- `select`: Selection rule; only `"target"` is supported.
- `seed`: Default 23492L; accepted for a consistent screen interface. Selection uses the already fitted screen and is deterministic.
- `reliability`: Optional reliability in between zero and one, scalar or one per variable. Uses noise_sd = sqrt(1 - reliability) for the diagnostic, not refit jitter. The source is recorded in settings; plot reference lines are described below.

**Returns:** The screen with updated `table` pass/fail columns and `selection`.

**See also:** `SOM_ScreenGrid()`, `SOM_GridDecisionTable()`

## `SummarizeTransitions`

**Purpose:** Summarize participant transitions for a binary longitudinal condition

**Canonical usage**
```r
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

**Description:** Create participant-level and condition-level summary tables for a binary condition observed across repeated visits. The summary uses the same transition logic and data preparation workflow as `PlotSwimmerTransitions()` so that plotting and summary outputs remain aligned.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing repeated observations per participant.
- `id_var`: Unquoted column name identifying the participant.
- `time_var`: Unquoted column name representing visit order, visit number, or time index.
- `status_var`: Unquoted column name representing the binary condition status.
- `date_var`: Optional unquoted visit date column. This is required when `x_axis_type = "date"` or `x_axis_type = "time_from_baseline"`.
- `participant_subset`: Optional vector of participant IDs to include.
- `max_participants`: Optional maximum number of participants to retain after ordering is applied.
- `order_participants_by`: Character string controlling participant order. Options are `"first_positive"`, `"first_transition"`, `"ever_positive"`, `"ever_positive_then_burden"`, `"input_order"`, `"n_visits"`, `"n_positive"`, and `"pct_positive"`.
- `x_axis_type`: Character string indicating whether longitudinal ordering should follow aligned visit number (`"visit"`), actual date (`"date"`), or elapsed time from baseline (`"time_from_baseline"`).
- `time_from_baseline_unit`: Character string specifying the unit for `x_axis_type = "time_from_baseline"`. Options are `"days"`, `"months"`, and `"years"`.

**Returns:** A list with: `participant_summary`: participant-level summary table `condition_summary`: one-row tibble with overall counts `Plots`: figures for the two summaries, described below

**See also:** `PlotSwimmerTransitions()` for the participant-level swimmer plot.

## `Survival_Analyze`

**Purpose:** Survival analysis with Cox regression or Kaplan-Meier curves

**Canonical usage**
```r
Survival_Analyze(
  data,
  time_var,
  event_vars,
  predictor_vars = NULL,
  covariates = NULL,
  design = NULL,
  reference_levels = NULL,
  standardize = FALSE,
  FDR = TRUE,
  FDRAlpha = 0.05,
  IncludeTrendSymbol = FALSE,
  CheckPH = TRUE,
  return_models = FALSE,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  Pthresh = 0.05,
  PVar = "PValue",
  method = c("cox", "kaplan_meier"),
  group_var = NULL,
  log_rank = FALSE
)
```

**Description:** Use Cox regression to estimate hazard ratios for one predictor at a time with optional covariates. Use Kaplan-Meier to estimate the probability of remaining event-free over time, overall or by group.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the time, event, predictor, and covariate variables. When `design` is supplied, `data` provides the variable-label contract and the design variables provide the modeling data.
- `time_var`: Character scalar naming the follow-up-time variable.
- `event_vars`: Character vector naming event indicators.
- `predictor_vars`: Character vector naming predictors.
- `covariates`: Optional character vector naming adjustment variables.
- `design`: Optional `survey.design` whose variables contain all model variables. Models are fit with `survey::svycoxph()` when supplied.
- `reference_levels`: Optional named list or named character vector giving the reference level for categorical predictors. Unspecified predictors retain their first factor level.
- `standardize`: Logical. If `TRUE`, standardize numeric predictors and covariates within each model's complete-case analysis set.
- `FDR`: Logical. If `TRUE`, add `FDR`, adjusted across all returned rows using `ApplyFDRCorrection()`.
- `FDRAlpha`: Legacy significance-threshold alias, retained in metadata. An explicitly supplied `Pthresh` takes precedence; `PVar` selects the p-value source.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `CheckPH`: Logical. If `TRUE`, calculate the global `survival::cox.zph()` p-value for ordinary Cox models. Survey models return `NA`.
- `return_models`: Logical. If `TRUE`, retain fitted models in `ModelSummaries`.
- `Relabel`: Logical. If `TRUE`, use attached variable labels.
- `TreatOrdinalAs`: How ordered predictors and covariates are handled.
- `Pthresh`: Significance threshold, default `0.05`. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-values used to determine significance. Use `"PValue"` for raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
- `Standardize`: Deprecated. Use `standardize`.
- `ReturnModels`: Deprecated. Use `return_models`.
- `method`: `"cox"` (default) or `"kaplan_meier"`.
- `group_var`: Optional categorical grouping variable for Kaplan-Meier. Supply one event and omit `predictor_vars` and `covariates` for this method.
- `log_rank`: Compare the groups with an unadjusted log-rank test. Requires at least two observed groups and events with overlapping follow-up.

**Returns:** For Kaplan-Meier, `Results` contains time, group, number at risk, events, censored observations, survival estimates and 95% confidence limits. `Summary` and `FormattedTable` report group sizes, events and median survival time. `LogRank` contains the requested test or NULL. `ModelSummaries` optionally retains the fitted curve. Both methods include `Diagnostics` for coverage and `Metadata` for settings. Cox regression returns the following components. `FormattedTable`: a report-facing `gt` table. `LargeTable`: a detailed `gt` table. `Results`: one row per predictor coefficient, with the tidy regression fields used by `MakeUnivariateRegressionTable()` plus `Events`, `Concordance`, `PH_PValue`, and (when requested) `FDR`. `ModelSummaries`: fitted models when `return_models = TRUE`, otherwise `NULL`. `Metadata`: event coding, modeling engine, and analysis settings.

**See also:** `MakeUnivariateRegressionTable()`, `PlotForestFromTable()`, `ApplyFDRCorrection()`

## `Survival_Plot`

**Purpose:** Plot survival curves or hazard ratios

**Canonical usage**
```r
Survival_Plot(fit, conf_int = TRUE, censor = TRUE, show_log_rank = FALSE, ...)
```

**Description:** Plot a fitted `Survival_Analyze()` result without refitting. Each step down represents an event. A tick marks a time with one or more censored observations. Check `fit$Results$AtRisk` before interpreting a late drop. A Cox forest plot shows the hazard ratio and its 95% confidence interval.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `fit`: Result of `Survival_Analyze()`.
- `conf_int`: Show pointwise 95% confidence bands for Kaplan-Meier curves.
- `censor`: Show censoring marks on the curves.
- `show_log_rank`: Display the previously calculated log-rank p-value.
- `...`: Additional arguments for `PlotForestFromTable()` for Cox models.

**Returns:** A ggplot object. The time axis and group legend use the labels attached to the data when the model was fit.

**See also:** `Survival_Analyze()`, `PlotForestFromTable()`

## `TransformFeatureMatrix`

**Purpose:** Transform selected features in a wide data frame

**Canonical usage**
```r
TransformFeatureMatrix(
  data,
  variables = NULL,
  method = c("none", "log1p", "log2", "log10", "glog"),
  pseudocount = 1,
  glog_lambda = 1
)
```

**Description:** Apply the same transformation to selected numeric measurements. Compare skewness before and after transformation to decide whether to use the transformed values.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with samples in rows.
- `variables`: Character vector of numeric feature columns. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `method`: One of `"none"`, `"log1p"`, `"log2"`, `"log10"`, or `"glog"`.
- `pseudocount`: Numeric value added before plain-log transformations.
- `glog_lambda`: Positive stabilization value. glog uses base 2 and `log2((x + sqrt(x^2 + glog_lambda^2)) / 2)`. log1p uses the natural log, log2 uses base 2 and log10 uses base 10.

**Returns:** A list with transformed `data`, a feature-level `summary`, and a before/after skewness `plot`.

**See also:** `AssessFeatureMissingness()`, `PlotMissingData()`

## `TSNE_CreateObject`

**Purpose:** Fit UMAP or t-SNE to a wide feature matrix

**Canonical usage**
```r
UMAP_CreateObject(
  data,
  variables,
  n_neighbors = 15L,
  min_dist = 0.1,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop"),
  ReturnCombinedData = TRUE
)

TSNE_CreateObject(
  data,
  variables,
  perplexity = NULL,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop"),
  ReturnCombinedData = TRUE
)
```

**Description:** Only the selected measurements determine inclusion. Excluded rows retain missing coordinates. Use `UMAP_Project()` only with a fitted UMAP model. For persistent UMAP models follow uwot's save_uwot/load_uwot instructions. t-SNE is exploratory and does not provide independent projection.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `UMAP_CreateObject`

**Arguments**
- `data`: Wide data frame.
- `variables`: Numeric feature names. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `n_neighbors, min_dist`: UMAP neighborhood size and minimum distance.
- `scale`: Standardize measurements before fitting.
- `seed`: Integer random seed.
- `MissingDataStrategy`: Exclude incomplete measurements or stop.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Excluded rows retain NA scores. Existing columns are preserved. New names receive suffixes such as verb_2 on conflict. See `ScoreNames` for the final names. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
- `VarsToReduce`: Deprecated. Use `variables`.
- `perplexity`: t-SNE perplexity. Defaults to at most 30, adapted to sample size.

**Returns:** Scores, CombinedData, Plot, Model, VarsUsed, ScaleParams and Preprocessing.

**See also:** `UMAP_Project()`, `PlotEmbedding()`

## `UMAP_CreateObject`

**Purpose:** Fit UMAP or t-SNE to a wide feature matrix

**Canonical usage**
```r
UMAP_CreateObject(
  data,
  variables,
  n_neighbors = 15L,
  min_dist = 0.1,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop"),
  ReturnCombinedData = TRUE
)

TSNE_CreateObject(
  data,
  variables,
  perplexity = NULL,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop"),
  ReturnCombinedData = TRUE
)
```

**Description:** Only the selected measurements determine inclusion. Excluded rows retain missing coordinates. Use `UMAP_Project()` only with a fitted UMAP model. For persistent UMAP models follow uwot's save_uwot/load_uwot instructions. t-SNE is exploratory and does not provide independent projection.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `TSNE_CreateObject`

**Arguments**
- `data`: Wide data frame.
- `variables`: Numeric feature names. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `n_neighbors, min_dist`: UMAP neighborhood size and minimum distance.
- `scale`: Standardize measurements before fitting.
- `seed`: Integer random seed.
- `MissingDataStrategy`: Exclude incomplete measurements or stop.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Excluded rows retain NA scores. Existing columns are preserved. New names receive suffixes such as verb_2 on conflict. See `ScoreNames` for the final names. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.
- `VarsToReduce`: Deprecated. Use `variables`.
- `perplexity`: t-SNE perplexity. Defaults to at most 30, adapted to sample size.

**Returns:** Scores, CombinedData, Plot, Model, VarsUsed, ScaleParams and Preprocessing.

**See also:** `UMAP_Project()`, `PlotEmbedding()`

## `UMAP_Project`

**Purpose:** Project observations into a fitted UMAP embedding

**Canonical usage**
```r
UMAP_Project(data, UMAPInput, ReturnCombinedData = TRUE)
```

**Description:** Place new observations on a previously fitted UMAP. Use the same measurements and units as in the training data.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: New wide data frame containing all fitted measurements.
- `UMAPInput`: Fitted `UMAP_CreateObject()` result.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Projections use the fitted score names. Excluded rows retain NA scores. If a column already exists, the score gets a suffix such as verb_2. See `ScoreNames`. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.

**Returns:** Aligned scores, plot, preprocessing and original model.

**See also:** `UMAP_CreateObject()`, `PlotEmbedding()`

## `use_EDATemplate`

**Purpose:** Create a Quarto report for exploratory data analysis

**Canonical usage**
```r
use_EDATemplate(filename = "Reports/EDA_Report.qmd")
```

**Description:** Start with a CSV or Excel file in Data/Raw and an edited codebook in Data/Clean. Set `codebook: null` in the YAML for manual recoding. Set `id` to exclude participant IDs, `group` to compare groups, and `run_pca: true` after choosing the continuous measures. Missing folders are created. Existing files are never overwritten.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `filename`: The name to save the Quarto file as (default: "Reports/EDA_Report.qmd").

**Returns:** Invisibly returns `filename` after copying the template. Called for its side effect of creating the report file.

**See also:** `CreateProjectFolders()`, `use_GetStartedScript()`

## `use_GetStartedScript`

**Purpose:** Use the Get Started Script Template

**Canonical usage**
```r
use_GetStartedScript(filename = "Scripts/script_GetStarted.R")
```

**Description:** Copy the R script for setting up a project and creating a codebook. Run the copied script from the project root. Put StudyData.csv in Data/Raw. Review VariableTypesUnedited.csv and save the edited copy as Data/Clean/VariableTypes.csv. The script also creates Reports/EDA_Report.qmd. Missing folders are created. Existing files are never overwritten.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `filename`: The name to save the R script as (default: "Scripts/script_GetStarted.R").

**Returns:** Invisibly returns `filename` after copying the template. Called for its side effect of creating the script file.

**See also:** `CreateProjectFolders()`, `use_EDATemplate()`, `KeepEnv()`

## `WGCNA_ComputeModuleFeatureSetEnrichment`

**Purpose:** Interpret parent or child WGCNA modules using feature sets

**Canonical usage**
```r
WGCNA_ComputeModuleFeatureSetEnrichment(
  wgcna_obj,
  collections,
  level = c("module", "submodule"),
  background = wgcna_obj$modules$Variable,
  mapped_only = FALSE,
  hub_n = 5,
  effects = NULL,
  codebook = NULL,
  ...
)
```

**Description:** Grey assignments remain in the panel but are never selected as groups. Hubs are ranked by connectivity when available and absolute membership otherwise.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `wgcna_obj`: A fitted WGCNA_CreateObject result.
- `collections`: Named sets accepted by FeatureSet_AnalyzeORA.
- `level`: Parent modules or submodules.
- `background`: Assay universe including grey by default.
- `mapped_only`: Restrict background to the union of input sets before size filtering.
- `hub_n`: Number of candidate hubs per group.
- `effects`: Optional feature effects named by assay.
- `codebook`: Optional feature labels.
- `...`: Additional FeatureSet_AnalyzeORA settings.

**Returns:** Feature enrichment with Membership for assignments, SetMembership for tested sets, Hubs and Plots. Missing splits return Status and no tests.

**See also:** `WGCNA_PlotModuleTraitHeatmap()`, `WGCNA_CreateObject()`, `FeatureSet_AnalyzeORA()`

## `WGCNA_CreateObject`

**Purpose:** Build a weighted feature correlation network

**Canonical usage**
```r
WGCNA_CreateObject(
  data,
  variables,
  sample_id = NULL,
  network_type = c("signed", "unsigned", "signed_hybrid"),
  soft_power = NULL,
  sft_rsq = 0.85,
  min_module_size = 30,
  deep_split = 2,
  merge_cut_height = 0.25,
  keep_tom = FALSE,
  seed = 23492L,
  n_modules = NULL,
  AssessResolution = FALSE,
  ResolutionSettings = NULL,
  AnalyzeSubmodules = FALSE,
  SubmoduleSelection = "largest",
  SubmoduleMinSize = NULL,
  SubmoduleMinProportion = NULL,
  ReturnCombinedData = TRUE
)
```

**Description:** Group correlated features into modules using weighted gene co-expression network analysis (WGCNA). Each module eigengene summarizes the measurements for that module across samples.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with samples in rows and features in columns.
- `variables`: Explicit feature columns to include. Ordered factors selected here use level ranks (1, 2, 3, ...).
- `sample_id`: Optional unique sample ID column. Supply it to join eigengenes to clinical data.
- `network_type`: One of `"signed"`, `"unsigned"`, or `"signed_hybrid"`.
- `soft_power`: Optional soft-thresholding power.
- `sft_rsq`: Target scale-free topology fit for automatic power selection.
- `min_module_size`: Minimum dynamic-tree-cut module size.
- `deep_split`: Dynamic tree-cut sensitivity from 0 through 4.
- `merge_cut_height`: Eigengene dissimilarity for module merging when `n_modules = NULL`.
- `keep_tom`: Store the topological-overlap matrix.
- `seed`: Optional random seed.
- `n_modules`: Optional positive whole number of non-grey modules to return. `NULL` retains height-based merging. Otherwise, the dynamic tree cut runs first, then its non-grey eigengenes are clustered using Pearson dissimilarity (`1 - cor`) and average linkage and cut into `n_modules` groups. Grey remains unassigned and is not counted. If too few modules are detected, raise `deep_split` or lower `min_module_size`. Final groups use the standard WGCNA colors in decreasing size order (largest turquoise, second blue), with ties ordered by their alphabetically first original module color. `merge_cut_height` is ignored for this merging procedure.
- `AssessResolution, ResolutionSettings`: Compare dynamic cuts on the same participants. Supply rows of soft_power, min_module_size, deep_split and merge_cut_height. Omitted columns inherit primary values. ARI includes grey. No fixed module count is imposed on alternatives.
- `AnalyzeSubmodules, SubmoduleSelection`: Recompute topology within largest or named non-grey modules at the original power. Keep splits only with two or more assigned children.
- `SubmoduleMinSize, SubmoduleMinProportion`: Optional parent thresholds replacing largest selection.
- `ReturnCombinedData`: If TRUE, append scores to the original data in input order. Excluded rows retain NA scores. Existing columns are preserved. New names receive suffixes such as verb_2 on conflict. See `ScoreNames` for the final names. FALSE leaves `CombinedData` NULL and keeps the scores and fitted model.

**Returns:** A `feature_wgcna_obj`. Use `fit$EigengeneData` for regression and plots. It contains one row per input sample and one column per non-grey module. `Scores` contains just those module values. `CombinedData` appends them to the input once. Submodule scores are available separately. If supplied, the sample ID is the first column with its original name and type. Otherwise rows follow input order and no ID is added. The original `fit$eigengenes` includes MEgrey when grey features are present. `fit$Submodules$EigengeneData` has the same layout for supported splits and is NULL when there are none. The object also contains module assignments, diagnostics, hub statistics, and the matrix used for fitting. `params$n_modules` stores the requested count (or `NULL`), and `n_modules` stores the final non-grey module count. Eigengenes and memberships reflect the final assignments. Plots contains SoftThreshold, Dendrogram, ModuleSummary, TOMHeatmap and Network. The heatmap shows up to 200 features ranked by absolute membership in tree order. The network shows up to 40 top features and their strongest positive TOM edges. Plotting limits do not change fitting. The full TOM is retained only on request.

**See also:** `WGCNA_PlotSoftThreshold()`, `WGCNA_PlotDendrogram()`, `WGCNA_PlotModuleTraitHeatmap()`, `WGCNA_ComputeModuleFeatureSetEnrichment()`

## `WGCNA_PlotDendrogram`

**Purpose:** Plot a feature WGCNA dendrogram

**Canonical usage**
```r
WGCNA_PlotDendrogram(wgcna_obj)
```

**Description:** Inspect how features cluster together in the network. The color below each feature identifies its assigned module. Grey indicates unassigned features.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `wgcna_obj`: A `feature_wgcna_obj`.

**Returns:** Invisibly returns `wgcna_obj` after drawing base graphics.

**See also:** `WGCNA_CreateObject()`, `WGCNA_PlotSoftThreshold()`

## `WGCNA_PlotModuleTraitHeatmap`

**Purpose:** Plot feature module-trait associations

**Canonical usage**
```r
WGCNA_PlotModuleTraitHeatmap(module_trait_obj)
```

**Description:** Compare module associations across traits using an existing table of effect estimates and adjusted p-values. Fit the models before calling this function.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `module_trait_obj`: A data frame with one row per module and trait. Supply Module, Trait, Effect and FDR. Use comparable effect estimates across cells. Previously saved `feature_module_trait_obj` objects are also accepted.

**Returns:** A ggplot. Tile colour shows Effect and text shows the supplied FDR.

**See also:** `WGCNA_CreateObject()`, `WGCNA_ComputeModuleFeatureSetEnrichment()`

## `WGCNA_PlotSoftThreshold`

**Purpose:** Plot feature WGCNA soft-threshold diagnostics

**Canonical usage**
```r
WGCNA_PlotSoftThreshold(wgcna_obj)
```

**Description:** Compare network fit and connectivity across candidate powers to help choose the soft threshold for WGCNA.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `wgcna_obj`: A fitted WGCNA object.

**Returns:** A ggplot object.

**See also:** `WGCNA_CreateObject()`, `WGCNA_PlotDendrogram()`

## `Winsorize`

**Purpose:** Winsorize a numeric vector using SD or IQR thresholds

**Canonical usage**
```r
Winsorize(
  data,
  sdlim = 2.5,
  iqrlim = 1.5,
  method = "sd",
  side = "both",
  ReturnDetailed = FALSE
)
```

**Description:** Perform winsorization on a numeric vector by capping extreme values at calculated lower and upper thresholds. Thresholds can be based on either standard deviation (assuming approximate normality) or interquartile range (robust to skewed distributions).

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A numeric vector to be winsorized.
- `sdlim`: Numeric. Number of standard deviations for the "sd" method.
- `iqrlim`: Numeric. Multiplier for the IQR when method = "iqr" (default 1.5).
- `method`: Character string specifying the method: "sd" (default) or "iqr".
- `side`: Character string specifying which tail(s) to winsorize: "both" (default), "right" for high values only, or "left" for low values only.
- `Data`: Deprecated (since 19.15.0). Use `data` instead.
- `ReturnDetailed`: Set to TRUE to review the limits and individual observations that changed. Defaults to FALSE.

**Returns:** By default, a numeric vector of the same length and in the same order. Values beyond the selected limits are capped. Missing values stay in their original positions. With `ReturnDetailed = TRUE`, the result is a list with: `Values`: the same vector returned by the default call. `Thresholds`: named lower and upper limits (`Lower`, `Upper`). An unused or undefined limit is NA. `NChanged`: number of observations capped. `Changes`: one row per change, with the original input position (`Row`, starting at 1), `Original`, `Winsorized` and `Side`. An empty data frame means no values changed. `Method` and `Side`: the settings used.

**See also:** `IQROutliers()`, `PlotContinuousDistributions()`

## `ZScore_CreateObject`

**Purpose:** Calculate z-scores and save the mean and SD for each variable

**Canonical usage**
```r
ZScore_CreateObject(
  data,
  variables = NULL,
  names_prefix = "Z_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE,
  ReturnCombinedData = TRUE
)
```

**Description:** By default, subtract the sample mean and divide by the sample SD. Missing values are excluded separately for each variable.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame with variables to standardize.
- `variables`: Character vector of variable names. If NULL, uses SciDataReportR::GetNumVars(df). Ordered factors selected here use level ranks (1, 2, 3, ...).
- `names_prefix`: Prefix to prepend to variable names (default "Z_").
- `RetainLabels`: Logical; if TRUE and Hmisc is available, copy labels.
- `RenameLabels`: Logical; if TRUE, apply the same prefix to labels.
- `center`: Logical; if TRUE, subtract the mean.
- `scale`: Logical; if TRUE, divide by the SD.
- `df`: Deprecated (since 19.15.0). Use `data` instead.
- `ReturnCombinedData`: Set to `FALSE` to omit the original data and return only the scores and their settings. The default is `TRUE`.

**Returns:** An object of class "ZScoreObj", a list with: `Scores` and `ZScores` contain the calculated scores. `ScoreNames` gives the column names in variable order. If a name is already in use, a suffix such as verb_2 or verb_3 is added. `CombinedData` and `DataWithZ` contain the original data with the scores appended. Both are `NULL` when `ReturnCombinedData = FALSE`. `NamesPrefix` records the prefix used for the scores. Parameters: data frame with Variable, N, Mean, SD Center: logical flag used Scale: logical flag used

**See also:** `ZScore_Project()` to apply stored parameters to new data, and `NormativeTScore_CreateModel()` when the reference values should also be adjusted for covariates such as age or education.

## `ZScore_Project`

**Purpose:** Project standardized scores onto new data using external parameters

**Canonical usage**
```r
ZScore_Project(
  data,
  variables = NULL,
  parameters,
  ParameterInputType = c("df_parameter", "ZScoreObj", "ExternalDataframe"),
  names_prefix = "Z_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE,
  ReturnCombinedData = TRUE
)
```

**Description:** Express new measurements relative to a reference sample. For example, fit `ZScore_CreateObject()` in controls and apply those parameters to participants with impairment. A score of 1 is one reference SD above the reference mean when centering and scaling are enabled.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame on which to project scores.
- `variables`: Character vector; if NULL, project onto all variables for which parameters exist and that are present in df.
- `parameters`: Source of parameters, interpreted by ParameterInputType: "df_parameter": a data frame with cols Variable, N, Mean, SD "ZScoreObj": output object from ZScore_CreateObject() "ExternalDataframe": a raw reference data frame; parameters are estimated via ZScore_CreateObject() on that frame.
- `ParameterInputType`: Use `"ZScoreObj"` for the complete output of `ZScore_CreateObject()`, `"df_parameter"` for a parameter table or `"ExternalDataframe"` to estimate parameters from a separate dataset.
- `names_prefix`: Supply a prefix to rename the projected scores. Otherwise, use the fitted score names when available, or `"Z_"`.
- `RetainLabels`: Logical; if TRUE and Hmisc available, copy labels from df to new variables.
- `RenameLabels`: Logical; if TRUE, prefix labels the same way as names.
- `center`: Logical; used when ParameterInputType is "df_parameter" or "ExternalDataframe". Ignored for "ZScoreObj" (it uses stored flags).
- `scale`: Logical; same logic as `center`.
- `df`: Deprecated (since 19.15.0). Use `data` instead.
- `ReturnCombinedData`: Set to `FALSE` to omit the original data and return only the scores and their settings. The default is `TRUE`.

**Returns:** List with same structure as ZScore_CreateObject(): `Scores` and `ZScores` contain the calculated scores. `ScoreNames` gives the column names in variable order. If a name is already in use, a suffix such as verb_2 or verb_3 is added. `CombinedData` and `DataWithZ` contain the original data with the scores appended. Both are `NULL` when `ReturnCombinedData = FALSE`. `NamesPrefix` records the prefix used for the scores. Parameters: parameter data frame actually used for projection Center, Scale: flags used

**See also:** `ZScore_CreateObject()`, `PlotZScore()`

## `%!in%`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `AnalyzeLongitudinalFeatures`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `BuildFeatureWGCNA`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `CalcMScore`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `CalcZScore`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `CreateMCATable`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `CreateNormativeTScores`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `CreatePCATable`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `CreateSOMClusterModel`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `CreateZScorePlot`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `Make_DataDictionary`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `MakeCoxRegressionTable`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `Pipeline_SOM_MClust`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `Pipeline_SOMClust`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `PlotClusterBoxplot`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `plotForestFromTable`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `Project_SOMClust`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `Project_ZScore`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `ProjectSOMCluster`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `UnivariateRegressionTable`

Deprecated. See [compatibility.md](compatibility.md) for the current name.

## `ZScore_Plot`

Deprecated. See [compatibility.md](compatibility.md) for the current name.
