# Plot volcano-style association effects

Screen a set of predictor variables against one outcome and visualize
the association results as volcano plots. The function supports
continuous outcomes using standardized beta values, and two-group
categorical outcomes using either Cohen-style standardized effects or
log2 fold change effects. Optional covariates are included in the model
for each predictor.

## Usage

``` r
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
  Data = lifecycle::deprecated(),
  xVars = lifecycle::deprecated(),
  yVar = lifecycle::deprecated(),
  Covariates = lifecycle::deprecated(),
  Codebook = lifecycle::deprecated(),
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
  AdjustMethod = lifecycle::deprecated(),
  TopN = lifecycle::deprecated(),
  TreatOrdinalAs = "Categorical",
  OutcomeType = lifecycle::deprecated(),
  ColorBy = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame.

- predictor_vars:

  Character vector of predictor variable names to screen.

- outcome_var:

  Character string naming the outcome variable.

- covariates:

  Optional character vector of covariate variable names.

- outcome_type:

  Outcome type. One of `"auto"`, `"continuous"`, or `"categorical"`. If
  `"auto"`, numeric outcomes are treated as continuous and nonnumeric
  two-level outcomes are treated as categorical.

- EffectMetric:

  Effect metric. One of `"auto"`, `"cohens_d"`, or `"log2fc"`. Used for
  two-group categorical outcomes. For continuous outcomes the default
  scales both variables. For two groups, `"cohens_d"` scales the
  biomarker by the overall SD of the complete model observations. With
  no covariates, the effect is the second group mean minus the first,
  divided by that SD. Factors follow their observed levels in factor
  order. Other values follow their natural sort order. Check
  `Group2Level` and `Group1Level` in `ResultsTable` to see which group
  is subtracted from which.

- adjust_method:

  Multiple-comparison correction method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) for
  `AdjustedPValue`. `FDR` and `PValueFDR` always use BH.

- Alpha:

  Significance threshold for raw and adjusted p-values. Default is
  `0.05`.

- Format:

  Color format. One of `"tiered"`, `"classic"`, `"fdr_only"`,
  `"directional"`, `"effect_gradient"`, `"minimal"`, or `"neon"`.

- LabelMode:

  Labeling mode. One of `"none"`, `"top_n"`, `"raw"`, `"significant"`,
  `"fdr"`, or `"extreme"`. `"raw"` labels variables with
  `PValue < Alpha`; `"significant"` is retained as an alias for `"raw"`.
  `"fdr"` labels variables with `FDR < Alpha`. The default is `"none"`.

- top_n:

  Number of variables to label when `LabelMode` is `"top_n"` or
  `"extreme"`. Default is `10`.

- Relabel:

  Logical. If `TRUE`, variable labels are used when available. Labels
  are pulled first from `Codebook` if supplied, then from variable label
  attributes. Default is `TRUE`.

- codebook:

  Optional codebook data frame with columns `Variable` and `Label`.

- InteractiveLabels:

  Logical. If `TRUE`, a `text` aesthetic is added for compatibility with
  `plotly::ggplotly(tooltip = "text")`. Default is `TRUE`.

- color_by:

  Optional category mapping used to color points in both `RawPPlot` and
  `FDRPlot`. Supply either a data frame with `Variable` and `Category`
  columns or a named atomic vector whose names are predictor variable
  names and whose values are categories. Tested predictors without a
  mapping are shown as `"Unmapped"` in grey. When `NULL` (the default),
  the existing significance-based `Format` colors are used unchanged.

- TooltipData:

  Optional one-row-per-variable data frame joined into the result table
  before plots are built.

- TooltipFields:

  Columns from `TooltipData` appended to interactive point tooltips.
  Defaults to every supplied annotation column.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- xVars:

  **Deprecated** (since 19.15.0). Use `predictor_vars` instead.

- yVar:

  **Deprecated** (since 19.15.0). Use `outcome_var` instead.

- Covariates:

  **Deprecated** (since 19.15.0). Use `covariates` instead.

- Codebook:

  **Deprecated** (since 19.15.0). Use `codebook` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  Select `"PValue"` for raw p-values, `"PValueFDR"` for BH or
  `"AdjustedPValue"` for the method specified by `adjust_method`. With
  `adjust_method = "none"`, `AdjustedPValue` equals `PValue`. The BH
  column is still calculated.

- label_top_n:

  Optional non-negative integer. Label every FDR-significant feature,
  then add features in ascending nominal p-value order until at least
  this many are labeled. FDR-significant labels are never capped by this
  value, including when it is zero. Uses codebook labels and requires
  `ggrepel`. NULL preserves the existing `LabelMode`/`top_n` behavior.

- outline_fdr:

  Add black rings around points with FDR below `Alpha`.

- color_values:

  Optional named vector of colors for annotation categories or
  significance groups. Names define the legend order; absent categories
  remain in the legend to support common legends across panels.

- xlim, ylim:

  Optional finite increasing numeric pairs, applied as coordinate zooms
  to both plots. `ylim` uses the displayed negative log10 scale. When
  report controls are requested, zero p-values are displayed at
  `-log10(.Machine$double.xmin)` without changing the stored statistics.

- max_labels:

  Optional non-negative integer cap. Overrides `label_top_n` and legacy
  label modes: select FDR-significant features first by nominal p-value,
  then fill with nominally significant features (p \< `Alpha`). Never
  exceeds the cap; zero disables point labels. NULL preserves existing
  behavior.

- label_strip:

  Optional regex removed from displayed point labels only. All matches
  are removed; ResultsTable (including PlotLabel), codebook labels,
  tooltips, and statistics are unchanged by this argument.

- Standardization:

  Scale both, predictor only, or neither for continuous outcomes.

- standardization_sample:

  Complete model rows (existing) or each observed column.

- AdjustMethod:

  Deprecated. Use `adjust_method`.

- TopN:

  Deprecated. Use `top_n`.

- TreatOrdinalAs:

  Use ordered levels as groups for the outcome by default. Use
  `"Continuous"` to analyze their ranks (1, 2, 3, ...). Numeric
  predictors use ranks.

- OutcomeType:

  Deprecated. Use `outcome_type`.

- ColorBy:

  Deprecated. Use `color_by`.

## Value

`$RawPPlot` uses raw p-values on the vertical axis. `$FDRPlot` uses BH
values. `$ResultsTable` contains the plotted effects, `RawSignificant`,
`FDRSignificant` and the selected `Significant` flag. Use `$Results` for
standardized result columns and `$Metadata` to review the model and
effect scaling.

## Details

Missingness is handled pairwise by model, so each predictor is analyzed
using all complete observations available for that predictor, the
outcome, and any covariates. Invalid predictor variables are removed
with a warning.

Continuous models use the original standardized fit. A positive linear
conversion of the estimate, SE and interval preserves the p-value.
Metadata contains the fitting audit and EffectScaling records the
displayed units, with zero center and unit SD for unscaled columns.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## See also

For a continuous outcome,
[`PlotForestFromTable()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotForestFromTable.md)
displays confidence intervals from the fitted models.
[`PlotBetaProfile()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBetaProfile.md)
fits separate standardized models and groups predictors by category. See
also
[`DifferentialAbundance_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/DifferentialAbundance_Analyze.md).

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

# Attach labels and factor levels for readable point labels
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

predictors <- c(
  "ACE_CD143_Angiotensin_Converti", "ACTH_Adrenocorticotropic_Hormon",
  "Adiponectin", "Alpha_1_Antichymotrypsin", "Alpha_1_Antitrypsin",
  "Alpha_2_Macroglobulin", "Apolipoprotein_A1", "Apolipoprotein_B",
  "B_Lymphocyte_Chemoattractant_BL", "C_Reactive_Protein", "Cortisol",
  "Eotaxin_3", "Ferritin", "Fibrinogen", "GRO_alpha", "IGF_BP_2", "MIF",
  "MMP10", "MMP7", "NT_proBNP", "PAI_1", "Resistin", "TRAIL_R3", "VEGF",
  "Ab_42", "p_tau", "tau"
)

# Continuous outcome, adjusted for age
cont <- PlotVolcanoEffects(
  data = df_All,
  predictor_vars = predictors,
  outcome_var = "AXL",
  covariates = "age",
  outcome_type = "continuous",
  LabelMode = "top_n",
  top_n = 3
)
# Raw and FDR-adjusted continuous-outcome volcano plots
cont$RawPPlot

cont$FDRPlot


# Categorical outcome (Diagnosis), Cohen's d effect metric
cat_res <- PlotVolcanoEffects(
  data = df_All,
  predictor_vars = predictors,
  outcome_var = "Diagnosis",
  outcome_type = "categorical",
  EffectMetric = "cohens_d",
  LabelMode = "top_n",
  top_n = 3
)
# Raw and FDR-adjusted categorical-outcome volcano plots
cat_res$RawPPlot

cat_res$FDRPlot


# Color analytes by categories supplied in a data frame
category_df <- data.frame(
  Variable = predictors,
  Category = rep(c("Inflammatory", "Metabolic"), length.out = length(predictors))
)
PlotVolcanoEffects(
  df_All, predictors, "AXL",
  color_by = category_df,
  LabelMode = "raw"
)$RawPPlot


# A named vector is also accepted; use FDR-adjusted labels
category_vector <- stats::setNames(category_df$Category, category_df$Variable)
PlotVolcanoEffects(
  df_All, predictors, "AXL",
  color_by = category_vector,
  LabelMode = "fdr"
)$FDRPlot

screen <- PlotVolcanoEffects(mtcars, c("wt", "hp"), "mpg", Standardization = "predictor")
PlotForestFromTable(screen, top_n = 1)
```
