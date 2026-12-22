# SciDataReportR API reference

Generated from `NAMESPACE` and `man/*.Rd` for SciDataReportR 21.43.0.
Run `Rscript tools/build_scidatareportr_skill_reference.R` after changing exports or Rd documentation.

This catalog has one entry per public export. Usage blocks omit arguments explicitly marked `lifecycle::deprecated()`; consult the compatibility guide for migration help.

## `%!in%`

**Purpose:** Negated "in" Operator

**Canonical usage**
```r
x \%!in\% y

x \%notin\% y
```

**Description:** This custom operator returns TRUE if the element on the left-hand side of the operator is not found in the vector on the right-hand side when using the %in% operator. Otherwise, it returns FALSE.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `%notin%`

**Arguments**
- `x`: The element to be tested for absence in the vector.
- `y`: The vector in which to search for the element.

**Returns:** TRUE if the element is not found in the vector, otherwise FALSE.

**See also:** None documented.

## `%notin%`

**Purpose:** Negated "in" Operator

**Canonical usage**
```r
x \%!in\% y

x \%notin\% y
```

**Description:** This custom operator returns TRUE if the element on the left-hand side of the operator is not found in the vector on the right-hand side when using the %in% operator. Otherwise, it returns FALSE.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `%!in%`

**Arguments**
- `x`: The element to be tested for absence in the vector.
- `y`: The vector in which to search for the element.

**Returns:** TRUE if the element is not found in the vector, otherwise FALSE.

**See also:** None documented.

## `add_biomarker_values`

**Purpose:** Add values to a biomarker performance heatmap

**Canonical usage**
```r
add_biomarker_values(
  plot,
  value_var = "HeatmapValue",
  digits = 2,
  size = 3,
  color = "black"
)
```

**Description:** Adds numeric cell labels to the heatmap returned by codelink[=ScreenBiomarkerPerformance]ScreenBiomarkerPerformance(). This helper is intended for downstream annotation of SciDataReportR biomarker heatmaps while keeping the default heatmap uncluttered and hover-friendly.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `plot`: A biomarker heatmap ggplot, typically codeScreenBiomarkerPerformance(...)$Plots$Heatmap.
- `value_var`: Column in codeplot$data used for labels. Default is code"HeatmapValue".
- `digits`: Number of decimal places. Default is code2.
- `size`: Text size. Default is code3.
- `color`: Text color. Default is code"black".

**Returns:** A ggplot with numeric values added to each non-missing heatmap cell.

**See also:** None documented.

## `add_delta_r_and_stars`

**Purpose:** Add DeltaR values and significance stars to a correlation comparison heatmap

**Canonical usage**
```r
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
```

**Description:** Adds correlation differences and significance stars to a heatmap returned by codelink[=PlotCorrelationComparisons]PlotCorrelationComparisons(). This is the correlation-comparison counterpart to codelink[=add_r_and_stars]add_r_and_stars().

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `res`: An object returned by codelink[=PlotCorrelationComparisons]PlotCorrelationComparisons().
- `star_from`: Whether stars should use code"fdr" or code"raw" comparison p-values.
- `delta_digits`: Number of decimal places used for DeltaR.
- `delta_size`: Text size for DeltaR labels.
- `star_size`: Text size for significance stars.
- `delta_color`: Color for DeltaR labels.
- `star_color`: Color for significance stars.
- `delta_nudge_y`: Vertical position adjustment for DeltaR.
- `star_nudge_y`: Vertical position adjustment for stars.
- `remove_existing_stars`: Logical. Remove the original star-only layer before adding the combined annotations.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.

**Returns:** A ggplot containing DeltaR values and significance stars.

**See also:** None documented.

## `add_r_and_stars`

**Purpose:** Add r-values and significance stars to a correlations heatmap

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
```

**Description:** Adds correlation coefficients and significance stars to a heatmap object returned by codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap(). This is a downstream annotation helper for SciDataReportR correlation workflows, not a general-purpose plotting function.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `res`: The list returned by codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap(). The object should contain codeUnadjusted$plot and/or codeFDRCorrected$plot ggplot objects with plot data columns such as codeR, codeP, codeP_adj, codestars, or codestars_FDR.
- `star_from`: One of: "existing" (use whatever the chosen plot already mapped as stars), "raw" (use codestars or compute from codeP), "fdr" (use codestars_FDR or compute from codeP_adj), "P","P_adj" (compute from those columns), "column" (use codestar_col).
- `star_col`: Column name to use when star_from = "column"
- `r_var`: Column name for correlation values (default "R")
- `r_digits`: Decimal places for r labels
- `r_size, star_size`: Text sizes for r and stars
- `r_color, star_color`: Colors for r and stars
- `r_nudge_y, star_nudge_y`: Vertical nudges (r down, stars up)
- `remove_existing_stars`: If TRUE, remove any pre-existing star text layers
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `p_breaks, p_labels`: Cutpoints/labels for computing stars from p

**Returns:** A ggplot with r-values and stars added.

**See also:** None documented.

## `AddToCodebook`

**Purpose:** Add a new variable to a codebook

**Canonical usage**
```r
AddToCodebook(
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

**Description:** Adds one or more variable entries to a codebook while preserving its existing schema. In addition to the standard codebook fields, named values supplied through code... populate user-defined columns. A new named code... column is added to the codebook (with codeNA for existing rows) and produces a warning.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `codebook`: A data frame representing the codebook. It must contain a codeVariable column.
- `VariableName`: One or more unique, non-missing, non-empty character names that do not already appear in codecodebook$Variable.
- `VariableLabel`: Labels; each codeNA defaults to its corresponding name.
- `VariableType`: Values for the codeType column.
- `VariableCategory`: Values for the codeCategory column.
- `VariableRecode`: Values for the codeRecode column.
- `VariableCode`: Values for the codeCode column.
- `VariableExclude`: Values for the codeExclude column.
- `VariableNotes`: Values for the codeNotes column.
- `CB`: strongDeprecated (since 19.15.0). Use codecodebook instead.
- `WarnNewValues`: Whether to warn about values not previously seen in an existing column. Type and class mismatch warnings remain enabled.
- `...`: Named atomic values for user-defined codebook columns. Names matching existing columns populate them. New names create a column and warn. Standard fields (codeVariable, codeLabel, codeType, codeCategory, codeRecode, codeCode, codeExclude, and codeNotes) must be supplied through their corresponding formal arguments.

**Returns:** A data frame representing the updated codebook with the new variable added.

**See also:** None documented.

## `AnalyzeFeatureDifferentialAbundance`

**Purpose:** Analyze differential feature abundance with moderated statistics

**Canonical usage**
```r
AnalyzeFeatureDifferentialAbundance(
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
  feature_label = "feature"
)
```

**Description:** Fits one linear model per feature with codelimma and moderates the feature-wise variances by empirical Bayes, which stabilizes inference in small samples. Feature abundance is the response: codefeature ~ predictor + covariates. This is the feature-neutral engine shared by the omics packages (proteins, metabolites, and similar wide feature matrices).

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A wide data frame with samples in rows, containing the feature columns, the predictor, and optional covariates. Abundances should be on a log (or otherwise approximately normal) scale.
- `variables`: Character vector of numeric feature columns.
- `predictor_var`: Character. Group column (character, factor, or logical) or a numeric column. Groups are compared pairwise; a numeric predictor gives the change in abundance per unit.
- `covariates`: Optional character vector of adjustment columns.
- `contrasts`: Optional group comparisons, as a list of length-two character vectors codec(numerator, denominator); for example codelist(c("Case", "Control")) estimates Case minus Control. Defaults to every other group versus codereference. Ignored for a numeric predictor.
- `reference`: Reference group for the default contrasts. Defaults to the first factor level.
- `block_var`: Optional column identifying repeated or paired samples from the same participant. The within-participant correlation is estimated with codelimma::duplicateCorrelation() (requires the codestatmod package).
- `trend`: Logical. Allow the prior variance to depend on mean abundance (codelimma::eBayes(trend = TRUE)).
- `robust`: Logical. Make the variance moderation robust to outlier features (codelimma::eBayes(robust = TRUE)).
- `adjust_method`: P-value adjustment method, applied across features within each contrast.
- `alpha`: Significance threshold for codeSignificant (P-value) and codeFDRSignificant.
- `min_samples`: Minimum non-missing samples required to test a feature.
- `feature_label`: Singular noun used in the methods text and plot labels, such as code"protein" or code"metabolite".

**Returns:** A codefeature_differential_abundance object with: describe itemcodeResultsTableOne row per contrast and feature: codeContrast, codeVariable, codeEffect/codeEstimate (difference in mean abundance, or slope), codeEffectType, codeConfLow, codeConfHigh, codeStdError, codeTStatistic, codePValue, codeFDR, codeAveAbundance, codeN, codeSignificant, codeFDRSignificant, and codeDirection. itemcodeSampleAuditSamples supplied, dropped for an incomplete design, and analyzed. itemcodeExcludedFeaturesFeatures not tested, with the reason. itemcodeDesign, codeFitThe design matrix and the codelimma fit. itemcodeMetadataSettings used, contrast names, group sizes, the within-block correlation, and a codeMethods sentence.

**See also:** None documented.

## `AnalyzeFeatureMediation`

**Purpose:** Analyze individual feature mediators

**Canonical usage**
```r
AnalyzeFeatureMediation(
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
  seed = NULL
)
```

**Description:** Fits a linear mediator model and a continuous or binary outcome model for each feature, using codelink[mediation:mediate]mediation::mediate() for causal mediation estimates. These effects require appropriate temporal ordering, consistency, overlap, correct models, and no relevant unmeasured confounding, including confounding of the mediator-outcome relation affected by exposure. Selection and testing in the same sample are exploratory. For binary outcomes, effects are average probability differences, not odds ratios.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame with one row per participant.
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

**Returns:** codeResults, per-feature codeFits with included row indices, and codeMetadata.

**See also:** None documented.

## `AnalyzeFeatureModuleTraits`

**Purpose:** Analyze feature module relationships with sample traits

**Canonical usage**
```r
AnalyzeFeatureModuleTraits(
  wgcna_obj,
  trait_data,
  sample_id,
  trait_sample_id = sample_id,
  outcome = NULL,
  covariates = NULL,
  Pthresh = 0.05,
  PVar = "PValue",
  UseSubmodules = FALSE
)
```

**Description:** Analyze feature module relationships with sample traits

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `wgcna_obj`: A codefeature_wgcna_obj.
- `trait_data`: Trait data with a unique sample identifier.
- `sample_id`: Sample-ID column shared with the input data.
- `trait_sample_id`: Sample-ID column in codetrait_data.
- `outcome`: Trait columns to analyze.
- `covariates`: Optional covariate columns.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.
- `UseSubmodules`: Test supported child eigengenes instead of primary modules.

**Returns:** A codefeature_module_trait_obj with association results and join audit.

**See also:** None documented.

## `AnalyzeFeatureSetGSEA`

**Purpose:** Ranked enrichment across feature collections

**Canonical usage**
```r
AnalyzeFeatureSetGSEA(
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
  nperm = 10000,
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

**Description:** Pass ranks and sets in the same identifier space. For identifier-level tests supply mapped identifiers and collapse repeated ranks explicitly. Ranking never implicitly restricts the background to members of eligible sets.

**Deprecation status:** Current documented interface.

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
- `nperm`: Simple permutation count.
- `score_type`: Automatic uses positive for nonnegative scores, standard otherwise.
- `gsea_param, eps`: Rank weight and multilevel precision.
- `seed`: Local seed, or NULL for caller-controlled random state.
- `BPPARAM`: Optional BiocParallel backend. Defaults to serial.
- `by_source`: Run fgsea separately per source before adjustment.
- `adjustment`: Adjust within source or across all tests.
- `method`: Adjustment method for stats::p.adjust.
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

**Returns:** A feature_enrichment with ranked statistics, long LeadingEdge, LeadingEdgeSets, Results, Raw, Sensitivity, diagnostics and plots.

**See also:** None documented.

## `AnalyzeFeatureSetORA`

**Purpose:** Test overrepresentation of selected feature groups

**Canonical usage**
```r
AnalyzeFeatureSetORA(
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

**Description:** All eligible sets including zero hits enter adjustment. The minimum hit count filters discoveries only. OddsRatio is the sample cross-product ratio unless exact is requested, which gives Fisher conditional estimates and one-sided intervals.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `collections`: Named character sets, long FeatureSet and Variable data, or list with FeatureSets and optional Coverage (FeatureSet, Source, Term).
- `selected`: Feature vector, named group list, or Group and Variable data frame.
- `background`: Explicit universe in the same identifier space.
- `min_size, max_size`: Inclusive set size limits after restriction.
- `min_hits`: Minimum hits to report a discovery.
- `adjustment`: Adjustment by group and source, group, source, or all tests.
- `method`: Adjustment method for stats::p.adjust.
- `cutoff`: Discovery threshold.
- `outside`: Error on or audit and discard selected IDs outside the universe.
- `exact`: Use slower one-sided Fisher tests with confidence intervals.
- `overlap`: Significant, all, top, explicit keys or NULL to omit.
- `overlap_members`: Use tested, input or contributing members.
- `top_n`: Display limit per collection.
- `combined`: Combine collection panels.
- `codebook`: Optional Variable and Label data.
- `size_thresholds`: Positive integer cutoffs for logical Meets columns based on distinct tested members (background for ORA, ranked universe for GSEA), including coverage. Duplicates retain first occurrence. NULL disables flags. Metadata$SizeThresholds records the cutoffs. Flags never change the testing family.

**Returns:** A feature_enrichment with Results, Significant, Coverage, Contributors, Membership, Groups, Background, Overlap, Plots, Diagnostics and Metadata.

**See also:** None documented.

## `AnalyzeFeatureSetOutcomes`

**Purpose:** Compare feature-set results across outcomes and adjustment models

**Canonical usage**
```r
AnalyzeFeatureSetOutcomes(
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

**See also:** None documented.

## `AnalyzeJointFeatureMediation`

**Purpose:** Analyze a joint set of feature mediators

**Canonical usage**
```r
AnalyzeJointFeatureMediation(
  data,
  exposure_var,
  mediator_vars,
  outcome_var,
  outcome_type = c("continuous", "binary"),
  positive = NULL,
  covariates = NULL,
  n_boot = 1000L,
  seed = NULL
)
```

**Description:** Fits an imputation-based natural effect model with codelink[medflex:neImpute]medflex::neImpute() and codelink[medflex:neModel]medflex::neModel(). The indirect effect is the joint effect through the whole mediator set, not separate feature effects. Causal interpretation requires temporal ordering, adequate overlap, correct models, and absence of relevant unmeasured exposure, mediator, and outcome confounding. The binary outcome model reports effects on the log-odds scale. Joint proportions mediated are not calculated.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame with one row per participant.
- `exposure_var, outcome_var`: Exposure and outcome variable names.
- `mediator_vars`: Numeric feature mediator names.
- `outcome_type`: Continuous or binary outcome.
- `positive`: Positive level of a binary outcome.
- `covariates`: Baseline covariate variable names used in both models.
- `n_boot`: Number of bootstrap replicates.
- `seed`: Optional reproducible seed; the prior random state is restored.

**Returns:** codeModel, codeResults, codeEffects, codeAudit, and codeMetadata; model failures are recorded in codeError. All mediators share a complete-case sample.

**See also:** None documented.

## `AnalyzeLongitudinalFeatures`

**Purpose:** Fit feature-wise longitudinal random-intercept models

**Canonical usage**
```r
AnalyzeLongitudinalFeatures(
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

**Description:** Fits one mixed model per feature using codelmerTest::lmer(). The explicit profiles reproduce the existing wide and long omics workflows: code"wide" uses observed nonmissing values, REML, and coefficient t-tests; code"long" excludes unassayed and non-finite values, uses maximum likelihood and Type III F-tests, and requires at least two observed time points. P-values are adjusted separately across features for each model term. Coverage counts describe observed values before missing model covariates are dropped; codeN reports the fitted model's sample size.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Input data frame, either one row per draw (wide) or one row per draw and feature (long).
- `participant_id, draw_id, time_var`: Names of participant, draw, and time columns.
- `profile`: code"wide" or code"long", selecting the input and model contract.
- `feature_vars`: Numeric feature columns, required for code"wide".
- `feature_var, value_var`: Feature identifier and value columns, required for code"long".
- `group_var`: Optional categorical group variable for time-by-group interaction.
- `covariates`: Optional fixed-effect covariate column names.
- `assay_status`: Optional long-format assay-status column.
- `unassayed_status`: Status identifying unassayed measurements.
- `codebook`: Optional data frame with codeVariable and codeLabel columns.
- `min_participants, min_measurements`: Minimum observed coverage.
- `adjust_method`: P-value adjustment method, applied independently per term.
- `reml`: Optional override for REML; codeNULL uses the profile default.
- `term_test`: Optional code"coefficient" or code"type3" override; codeNULL uses the profile default. Overrides may not reproduce the source package.

**Returns:** A list with codeResults, codeCoverage, codeFailures, codeModels, codeModelData, and codeMetadata. codeStatus and codeNote record model failures and singular fits.

**See also:** None documented.

## `AnalyzePCASignature`

**Purpose:** Analyze a feature-based PCA signature

**Canonical usage**
```r
AnalyzePCASignature(
  data,
  feature_vars,
  id_var,
  group_var,
  reference,
  comparison,
  outcome_var,
  component_vars,
  covariates = NULL,
  selection_ids = NULL,
  rotate = c("varimax", "none"),
  backend = c("prcomp", "irlba", "psych"),
  scale = TRUE,
  center = TRUE,
  MissingDataStrategy = c("complete_cases", "impute", "stop"),
  ImputeMethod = c("median", "missRanger"),
  numComponents = NULL,
  reference_levels = NULL
)
```

**Description:** Fits the existing omics PCA, compares component scores between groups, and fits one adjusted outcome model containing the selected component scores. PCA fitting and score testing use the same input cohort; individual analyses may use fewer rows when scores, outcomes, groups, or covariates are missing. Feature selection in the same cohort makes subsequent inference exploratory.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame, with one row per participant.
- `feature_vars`: Names of numeric features used to fit PCA.
- `id_var`: Unique, nonmissing participant identifier column.
- `group_var`: Group variable used to compare component scores.
- `reference, comparison`: Group values defining comparison minus reference.
- `outcome_var`: Outcome for the adjusted multivariable model.
- `component_vars`: Component score names, such as codec("RC1", "RC2").
- `covariates`: Optional adjustment variables.
- `selection_ids`: Optional identifiers of participants used to select features. If unknown, overlap and its interpretation are reported as unknown.
- `rotate`: PCA rotation, either code"varimax" or code"none".
- `backend`: PCA backend passed to codelink[=CreatePCAObject]CreatePCAObject().
- `scale, center`: Scaling and centering choices for PCA.
- `MissingDataStrategy, ImputeMethod`: PCA missing-data choices.
- `numComponents`: Number of components to fit.
- `reference_levels`: Optional named reference level for the outcome model.

**Returns:** A list containing codePCA, aligned codeScores, codeComponentSummary, codeVarianceExplained, codeGroupComparisons, codeOutcomeModel, and codeMetadata. Use codelink[=ProjectPCA]ProjectPCA() with the returned codePCA for independent projection.

**See also:** None documented.

## `AnnotateFeatureSignatures`

**Purpose:** Interpret component and latent factor loadings

**Canonical usage**
```r
AnnotateFeatureSignatures(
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
- `gsea_args`: Named settings for AnalyzeFeatureSetGSEA.
- `...`: Additional AnalyzeFeatureSetORA settings.

**Returns:** AllLoadings, selected Loadings, Groups, Enrichment, Ranked, SuggestedLabels, ExplainedVariance when supplied and Plots.

**See also:** None documented.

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

**Description:** Central helper used by the SciDataReportR heatmap/matrix family to apply multiple-comparison correction (FDR by default) with a selectable scope. All non-finite p-values (codeNA, codeNaN) are left untouched and excluded from the correction, matching the long-standing behavior of the plotting functions that now delegate to this helper.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `pmat`: A numeric matrix or data frame of p-values, or a plain numeric vector. Matrices and data frames keep their dimensions and dimnames.
- `fdr_scope`: Either code"matrix" (default), code"per_outcome", or code"per_predictor". code"matrix" corrects across all p-values at once (one family). code"per_outcome" corrects separately within each outcome's p-values: for matrix input, groups run along codeoutcome_margin; for vector input, groups are defined by codeoutcome_ids.
- `outcome_margin`: For matrix/data-frame input with codefdr_scope = "per_outcome": code2 (default) if outcomes are columns, code1 if outcomes are rows. Ignored for code"matrix" scope and for vector input.
- `method`: Correction method passed to codelink[stats:p.adjust]stats::p.adjust(). Default code"fdr" (Benjamini-Hochberg).
- `outcome_ids`: Optional vector (same length as codepmat) identifying the outcome each p-value belongs to. Only used - and then required - when codepmat is a vector and codefdr_scope = "per_outcome". This is how the long-format table functions (for example codelink[=PlotPhiHeatmap]PlotPhiHeatmap() or codelink[=PlotChiSqCovar]PlotChiSqCovar()) group their p-values by outcome.
- `predictor_ids`: Optional vector (same length as codepmat) identifying the predictor each p-value belongs to. Only used - and then required - when codepmat is a vector and codefdr_scope = "per_predictor".
- `symmetric`: How to treat a square matrix whose two triangles hold the same p-values. code"auto" (default) detects symmetry and corrects each pair once; codeTRUE requires it (and errors if codepmat is not symmetric); codeFALSE restores the whole-matrix behavior that counts each pair twice. Ignored for vector input. See the Symmetric matrices section.
- `include_diagonal`: Logical; for symmetric input, whether the diagonal (self-comparisons) joins the family being corrected. Default codeFALSE, which excludes it and returns codeNA on the diagonal.

**Returns:** An object of the same shape as codepmat (matrix, data frame, or vector) containing adjusted p-values. Non-finite entries remain codeNA.

**See also:** None documented.

## `ApplyNormativeTScores`

**Purpose:** Apply a normative T-score model to new data

**Canonical usage**
```r
ApplyNormativeTScores(
  data,
  normative_obj,
  score_prefix = "Norm"
)
```

**Description:** Applies a previously fitted normative regression model to new data and computes predicted values, z-scores, and T-scores using the same preprocessing settings used during model development.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the test variable, count variable, and all predictors required by the normative model.
- `normative_obj`: A list returned by codeCreateNormativeTScoreModel().
- `score_prefix`: A character string prefix used when naming output columns. Defaults to code"Norm".
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A tibble containing the original data plus scored columns, each named using the codescore_prefix string as a prefix: describe itemverbscore_prefixRawThe raw input score. itemverbscore_prefixScaledThe transformed analysis-scale score. itemverbscore_prefixPredictedThe predicted score from the normative model. itemverbscore_prefixZThe z-score. itemverbscore_prefixTThe T-score.

**See also:** None documented.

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
  ReturnMetadata = FALSE
)
```

**Description:** A SciDataReportR wrapper around codelink[cowplot:plot_grid]cowplot::plot_grid() and codelink[cowplot:get_legend]cowplot::get_legend(). Cowplot supplies the underlying grid layout, alignment, panel-label, and shared-legend tools; codeAssemblePlots() packages them into one reporting-oriented workflow.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `Plots`: A ggplot object or list of ggplot objects.
- `ncol`: Optional number of columns.
- `nrow`: Optional number of rows.
- `AutoLayout`: Logical; automatically estimate layout when codencol and codenrow are not supplied.
- `RemoveNULL`: Logical; remove NULL plots before assembly.
- `CollectLegend`: Logical; combine legends into a shared legend.
- `LegendPosition`: Position of shared legend. One of code"top", code"bottom", code"left", code"right", or code"none".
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
- `ReturnMetadata`: Logical; if codeTRUE, returns plot plus metadata.

**Returns:** If codeReturnMetadata = FALSE, returns a ggplot object. If codeReturnMetadata = TRUE, returns a list containing: describe itemPlotCombined plot object itemnrowEstimated number of rows itemncolEstimated number of columns itemSuggestedWidthSuggested figure width itemSuggestedHeightSuggested figure height itemNumPlotsNumber of plots

**See also:** None documented.

## `AssessFeatureMissingness`

**Purpose:** Assess missingness in a wide feature matrix

**Canonical usage**
```r
AssessFeatureMissingness(
  data,
  variables = NULL,
  missing_threshold = 0.5,
  intensity_heuristic = TRUE,
  intensity_cutoff = 0.3
)
```

**Description:** Assess missingness in a wide feature matrix

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with samples in rows.
- `variables`: Character vector of numeric feature columns.
- `missing_threshold`: Numeric proportion above which a feature is flagged.
- `intensity_heuristic`: Logical. Whether to calculate the exploratory missingness-versus-sample-intensity correlation.
- `intensity_cutoff`: Minimum absolute correlation for an intensity-dependent flag.

**Returns:** A list with a feature-level codesummary tibble and codeplot.

**See also:** None documented.

## `BuildFeatureWGCNA`

**Purpose:** Build a weighted feature correlation network

**Canonical usage**
```r
CreateWGCNAObj(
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
  SubmoduleMinProportion = NULL
)

BuildFeatureWGCNA(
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
  SubmoduleMinProportion = NULL
)
```

**Description:** Build a weighted feature correlation network

**Deprecation status:** Current documented interface.

**Related exported aliases:** `CreateWGCNAObj`

**Arguments**
- `data`: A data frame with samples in rows and features in columns.
- `variables`: Explicit feature columns to include.
- `sample_id`: Optional unique sample-ID column retained for trait joins.
- `network_type`: One of code"signed", code"unsigned", or code"signed_hybrid".
- `soft_power`: Optional soft-thresholding power.
- `sft_rsq`: Target scale-free topology fit for automatic power selection.
- `min_module_size`: Minimum dynamic-tree-cut module size.
- `deep_split`: Dynamic tree-cut sensitivity from 0 through 4.
- `merge_cut_height`: Eigengene dissimilarity for module merging when coden_modules = NULL.
- `keep_tom`: Store the topological-overlap matrix.
- `seed`: Optional random seed.
- `n_modules`: Optional positive whole number of non-grey modules to return. codeNULL retains height-based merging. Otherwise, the dynamic tree cut runs first, then its non-grey eigengenes are clustered using Pearson dissimilarity (code1 - cor) and average linkage and cut into coden_modules groups. Grey remains unassigned and is not counted. If too few modules are detected, raise codedeep_split or lower codemin_module_size. Final groups use the standard WGCNA colors in decreasing size order (largest turquoise, second blue), with ties ordered by their alphabetically first original module color. codemerge_cut_height is ignored for this merging procedure.
- `AssessResolution, ResolutionSettings`: Compare dynamic cuts on the same participants. Supply rows of soft_power, min_module_size, deep_split and merge_cut_height. Omitted columns inherit primary values. ARI includes grey. No fixed module count is imposed on alternatives.
- `AnalyzeSubmodules, SubmoduleSelection`: Recompute topology within largest or named non-grey modules at the original power. Keep splits only with two or more assigned children.
- `SubmoduleMinSize, SubmoduleMinProportion`: Optional parent thresholds replacing largest selection.

**Returns:** A codefeature_wgcna_obj with module assignments, eigengenes, diagnostics, hub statistics, and the matrix used for fitting. codeparams$n_modules stores the requested count (or codeNULL), and coden_modules stores the final non-grey module count. Eigengenes and memberships reflect the final assignments. Plots contains SoftThreshold, Dendrogram, ModuleSummary, TOMHeatmap and Network. The heatmap shows up to 200 features ranked by absolute membership in tree order. The network shows up to 40 top features and their strongest positive TOM edges. Plotting limits do not change fitting. The full TOM is retained only on request. BuildFeatureWGCNA is a compatibility alias.

**See also:** None documented.

## `CalcMScore`

**Purpose:** Calculate robust M-scores for numeric variables

**Canonical usage**
```r
CreateMScoreObject(
  data,
  variables = NULL,
  names_prefix = "M_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE,
  constant = 1.4826
)

CalcMScore(...)
```

**Description:** Calculate median/MAD-based M-scores for selected numeric variables and return both the transformed data and the parameters needed to review or reuse the transformation. codeCalcMScore() has been superseded by codeCreateMScoreObject(). It remains available as a backwards-compatible alias and returns the same reusable M-score object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateMScoreObject`

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of numeric variables to transform. If codeNULL, numeric variables are detected with codelink[=getNumVars]getNumVars().
- `names_prefix`: Prefix for generated M-score columns.
- `RetainLabels`: Logical; keep variable labels when possible.
- `RenameLabels`: Logical; rename generated labels when labels are retained.
- `center`: Logical; subtract the median before scaling.
- `scale`: Logical; divide by the median absolute deviation.
- `constant`: Scaling constant passed to codelink[stats:mad]stats::mad().
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreateMScoreObject]CreateMScoreObject().

**Returns:** An object of class code"MScoreObj", a list with: itemize item codeMScores: data frame of M-score variables only item codeDataWithM: original codedf plus M-score variables item codeParameters: data frame with codeVariable, codeN, codeMedian, and codeMAD item codeCenter: logical flag used item codeScale: logical flag used item codeConstant: MAD scaling constant used

**See also:** None documented.

## `CalcPEERObj`

**Purpose:** Estimate PEER factors

**Canonical usage**
```r
CalcPEERObj(
  data,
  VarsToReduce = NULL,
  numFactors = NULL,
  covariates = NULL,
  Relabel = TRUE,
  scale = TRUE,
  MissingDataStrategy = c("complete_cases", "stop")
)
```

**Description:** Fits the optional PMBio peer R package to centered numeric measurements. Use codelink[=ProjectPEER]ProjectPEER() for approximate scoring of new observations. ProjectionAgreement compares fitted and approximate scores on the training rows. Factor relevance is inverse ARD precision, not percent variance explained.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Wide data frame. Input order is retained.
- `VarsToReduce`: Distinct numeric measurement column names.
- `numFactors`: Number of hidden factors requested for fitting.
- `covariates`: Optional numeric adjustment columns. Dummy-code factors first.
- `Relabel`: Use variable labels in plots when available.
- `scale`: Standardize measurements using training standard deviations.
- `MissingDataStrategy`: Exclude incomplete rows or stop. Only measurements and explicit adjustment columns determine eligibility.

**Returns:** A list with Scores, CombinedData, VarsUsed, Preprocessing, and Mode. Training adds LoadingTable, FactorTable, ProjectionAgreement, Model, p_relevance, Lollipop, and p_convergence. No external pointer is required.

**See also:** None documented.

## `calculate_pathway_results`

**Purpose:** Calculate Pathway Results for Metabolite Comparisons

**Canonical usage**
```r
calculate_pathway_results(
  data,
  comparison_var,
  covariates = NULL,
  metabolites,
  comparison_type = "auto",
  use_point_correlation = FALSE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Calculate Pathway Results for Metabolite Comparisons

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing metabolite and comparison data
- `comparison_var`: Character string specifying the comparison variable name
- `covariates`: Character vector of covariate names (optional)
- `metabolites`: Character vector of metabolite names to analyze
- `comparison_type`: Character string: "auto", "binary", or "continuous"
- `use_point_correlation`: Logical, if TRUE uses point correlation for binary comparisons
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** Data frame with metabolite results including fold change or correlation values

**See also:** None documented.

## `CalculatePathwayLimits`

**Purpose:** Calculate common pathway plot limits across prepared result tables

**Canonical usage**
```r
CalculatePathwayLimits(
  data,
  x_var = NULL,
  y_var = NULL,
  size_var = NULL,
  color_var = NULL
)
```

**Description:** Calculate common pathway plot limits across prepared result tables

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Combined data frame of plotted results.
- `x_var, y_var, size_var, color_var`: Numeric columns to scale. NULL omits a scale.

**Returns:** A list of limits to pass to omics plotting functions.

**See also:** None documented.

## `CalculatePathwayOverlap`

**Purpose:** Calculate pairwise overlap between annotated sets

**Canonical usage**
```r
CalculatePathwayOverlap(
  data,
  pathway_var,
  member_var,
  similarity_method = c("jaccard", "overlap", "count"),
  min_shared_members = 1L,
  member_subset = NULL,
  cluster_cutoff = NULL
)
```

**Description:** Calculate pairwise overlap between annotated sets

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Long membership data. Blank and missing IDs are excluded.
- `pathway_var, member_var`: Pathway and feature identifier columns.
- `similarity_method`: Jaccard, overlap coefficient, or count.
- `min_shared_members`: Minimum shared identifiers for an edge.
- `member_subset`: Optional measured or leading-edge member IDs. Default uses all supplied memberships.
- `cluster_cutoff`: Optional complete-link similarity threshold. Returns nodes with within-cluster shared and unique members and maximum mean similarity representative, edges, similarity matrix and parameters.

**Returns:** An edge table with shared member IDs in a list column.

**See also:** None documented.

## `CalcZScore`

**Purpose:** Calculate Z-scores (or standardized scores) and return data + parameters

**Canonical usage**
```r
CreateZScoreObject(
  data,
  variables = NULL,
  names_prefix = "Z_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE
)

CalcZScore(...)
```

**Description:** Standardizes each variable to a common scale and, critically, returns the constants used to do it so the identical transformation can be replayed on other data later. codeCalcZScore() has been superseded by codeCreateZScoreObject(). It remains available as a backwards-compatible alias and returns the same reusable Z-score object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateZScoreObject`

**Arguments**
- `data`: Data frame with variables to standardize.
- `variables`: Character vector of variable names. If NULL, uses SciDataReportR::getNumVars(df).
- `names_prefix`: Prefix to prepend to variable names (default "Z_").
- `RetainLabels`: Logical; if TRUE and Hmisc is available, copy labels.
- `RenameLabels`: Logical; if TRUE, apply the same prefix to labels.
- `center`: Logical; if TRUE, subtract the mean.
- `scale`: Logical; if TRUE, divide by the SD.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreateZScoreObject]CreateZScoreObject().

**Returns:** An object of class "ZScoreObj", a list with: itemize item ZScores: data frame of standardized variables only item DataWithZ: original df + standardized variables item Parameters: data frame with Variable, N, Mean, SD item Center: logical flag used item Scale: logical flag used

**See also:** codelink[=ProjectZScore]ProjectZScore() to apply stored parameters to new data, and codelink[=CreateNormativeTScoreModel]CreateNormativeTScoreModel() when the reference values should also be adjusted for covariates such as age or education.

## `CheckNoveltyCalibration`

**Purpose:** Check empirical novelty calibration in a reference-population projection

**Canonical usage**
```r
CheckNoveltyCalibration(object, thresholds = c(0.001, 0.01, 0.05, 0.1))
```

**Description:** Supply a projection of held-out people from the training population. NoveltyP is a cross-fitted empirical novelty p-value (conformal-style). Reference distances use maps trained without each reference person, whereas projected people use the final full-data map. Split-conformal finite-sample validity is not guaranteed: calibration is empirical. Training people scored against their own reference ranks are not an independent calibration check.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A projection with codeDataWithClusters$NoveltyP.
- `thresholds`: Numeric thresholds between zero and one.

**Returns:** A tibble with codethreshold, codeobserved_share, finite-score count coden, and exact binomial 95% limits codeconf_low and codeconf_high. Missing scores are excluded; with no usable scores, shares and limits are missing.

**See also:** None documented.

## `CheckSOMResiduals`

**Purpose:** Per-variable misfit to the SOM map

**Canonical usage**
```r
CheckSOMResiduals(object, cutoff = 3)
```

**Description:** NoveltyP asks how far a person is from their best-matching node overall. A person can be close overall yet badly fitted on one test (typical on five tests, extreme on one). This splits each person's misfit by variable: the absolute residual (z-score minus the node prototype) divided by that variable's cross-fitted training root-mean-square residual, so 1 is a typical misfit on that test for a person the map was not trained on. Parameter-only projections use aggregate training mean squared residuals; individual training residuals are not required or reconstructed.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A finalized SOM pipeline fit (training people, cross-fitted residuals) or a codeProjectCluster() result of one (projected people).
- `cutoff`: Flag a person when any scaled residual exceeds this (default 3).

**Returns:** Tibble, one row per person with residuals: code.row_id, codeResid_<variable> (scaled), codeMaxResidual, codeWorstVariable and codeFlag_VariableMisfit.

**See also:** None documented.

## `ClusterModelSelectionTable`

**Purpose:** Model-selection table for clustering candidates

**Canonical usage**
```r
ClusterModelSelectionTable(object, metrics = NULL)
```

**Description:** One row per candidate model with the criteria used to choose the number of clusters, formatted for reports and slides. It shows the same metrics as codelink[=PlotClusterFitReview]PlotClusterFitReview(), in the same order and labelled with the same preferred directions, together with eligibility, the composite (AHP) recommendation and, for SOM + Mclust, the participant cluster sizes each candidate gives.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A fitted model from a verbCreateClusterModel_*() function, or its candidate fit table.
- `metrics`: Metric columns to show, in column order. When codeNULL, the pipeline's review metrics are used, as in codelink[=PlotClusterFitReview]PlotClusterFitReview().

**Returns:** A data frame with one row per candidate, sorted by number of clusters and then model.

**See also:** None documented.

## `CodebookMergeApp`

**Purpose:** Interactive codebook harmonization dashboard

**Canonical usage**
```r
CodebookMergeApp(
  codebooks,
  VariableCol = "Variable",
  auto_type_mapping = TRUE,
  ignore_columns = NULL
)
```

**Description:** Launch a Shiny dashboard for reviewing and harmonizing multiple codebooks before deterministic merging with MergeCodebooks().

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `codebooks`: Named list of codebook data frames.
- `VariableCol`: Name of variable identifier column.
- `auto_type_mapping`: Logical; normalize common type synonyms.
- `ignore_columns`: Optional metadata columns to ignore.

**Returns:** Launches a Shiny app.

**See also:** None documented.

## `CombineCodebooks`

**Purpose:** Combine Two Codebooks with Conflict Detection

**Canonical usage**
```r
CombineCodebooks(
  OldCodebook,
  NewCodebook,
  keys = "Variable"
)
```

**Description:** codeCombineCodebooks compares two codebook data frames (an old version and a new version), identifies added or removed variables and columns, detects cell-by-cell differences, and produces a combined codebook. For records without any differences, it returns a single "Combined" row; for records with differences, it returns both the "Old" and "New" rows, flagged as conflicts.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `OldCodebook`: A data.frame or tibble representing the old codebook. Each row must correspond to a single variable entry.
- `NewCodebook`: A data.frame or tibble representing the new codebook. Must have the same structure (column names) as codeOldCodebook, though extra or missing columns will be handled.
- `keys`: A string giving the name of the key column to identify variables (e.g. "Variable"). Defaults to "Variable".
- `key`: strongDeprecated (since 19.15.0). Use codekeys instead.

**Returns:** A list with elements: itemize item codeadded_variables: character vector of keys present only in codeNewCodebook. item coderemoved_variables: character vector of keys present only in codeOldCodebook. item codecolumns_added: character vector of column names present only in codeNewCodebook. item codecolumns_removed: character vector of column names present only in codeOldCodebook. item codevalue_differences: tibble of cell-level differences (codeRowID, codeField, codeOldValue, codeNewValue). item codecombined_df: tibble containing the merged codebook with versions and conflict flag.

**See also:** None documented.

## `CompareAnalysisResults`

**Purpose:** Compare aligned estimates against a reference analysis

**Canonical usage**
```r
CompareAnalysisResults(
  results,
  id_var = "Variable",
  estimate_var = "Estimate",
  low_var = "ConfLow",
  high_var = "ConfHigh",
  p_var = "PValue",
  fdr_var = "PValueFDR",
  n_var = "N",
  reference = names(results)[1],
  scales = NULL,
  null_value = 0,
  alpha = 0.05,
  codebook = NULL,
  TopN = 20
)
```

**Description:** Compare aligned estimates against a reference analysis

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `results`: Named list of data frames, one estimate per identifier.
- `id_var, estimate_var, low_var, high_var, p_var, fdr_var, n_var`: Column names. Use NULL for unavailable optional columns (intervals, probabilities, N).
- `reference`: Reference name.
- `scales`: Named effect scale declarations, otherwise read EffectScale. A single string declares a common scale for all tables.
- `null_value`: No-effect value (one for odds ratios).
- `alpha`: Significance cutoff applied to supplied values without readjustment.
- `codebook`: Optional feature labels.
- `TopN`: Number of reference-ranked features in the forest.

**Returns:** Aligned rows, missing keys, duplicate and unmatched diagnostics, changes, correlations and plots. All ambiguous duplicates are excluded. Relative change divides the signed difference by absolute distance of the reference from the null. Correlations use paired finite estimates.

**See also:** None documented.

## `CompareClusterMethodStability`

**Purpose:** Compare projectable clustering methods with common participant subsamples

**Canonical usage**
```r
CompareClusterMethodStability(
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
- `candidates`: A candidate specification data frame. codeNULL constructs the planned SOM/Mclust, Mclust, K-means, HDBSCAN, and Ward-plus-random-forest candidate set. See codeDefaultClusterBenchmarkCandidates().
- `stability_resamples`: Number of common 90% subsample refits. Defaults to 10 for screening. code0 skips refits: each candidate is fitted once and its native metrics are reported, with stability columns and ranks codeNA.
- `seed`: Root random seed, default 23492L.
- `seed_stability`: Seed used to generate the shared participant draws.
- `stability_cores`: Optional number of parallel workers.
- `subsample_fraction`: Proportion of complete reference participants retained in each refit.
- `keep_models`: Logical; retain full-data reference models in the screen result. Defaults to codeFALSE to avoid holding one large model per candidate. Confirmation always retains its selected projectable models.
- `stability_seed`: Deprecated alias for codeseed_stability.

**Returns:** A codeClusterMethodStabilityBenchmark object with codedecision_table, codereplicates, shared codesubsamples, codeparticipant_inclusion, and full-data codemodels. With codekeep_models = FALSE, codemodels is an empty list.

**See also:** None documented.

## `CompareClusterModels`

**Purpose:** Compare fitted clustering models and projected cohorts in separate tables

**Canonical usage**
```r
CompareClusterModels(..., reference = NULL, match = c("auto", "row"))
```

**Description:** Compare fitted clustering models and projected cohorts in separate tables

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `...`: Uniquely named fitted CreateClusterModel_* models or ProjectCluster results. Rows retain the supplied order; no user-side list is required.
- `reference`: Optional fitted reference model for adjusted Rand index (ARI) comparisons. NULL leaves ARI unavailable; projections never get ARI.
- `match`: Alignment mode: auto (default) uses unique explicit IDs when both fits have them, otherwise equal-N row order. row forces equal-N row order even across different variable sets. Invalid/conflicting explicit IDs in auto mode make ARI unavailable, rather than falling back silently.

**Returns:** A ClusterModelComparison list with fitted and projected tibbles. fitted has Model, N, Clusters and ARI. projected has Model, N, Clusters, Typical, Unusual, Outlier, Clear, Uncertain, NotAssessed and TopDriftVariable. Counts are integer; Clusters lists sizes in numbered order, noise 0 first. All-NA columns are dropped. Empty tables retain Model/N/Clusters schema. attr(result, "notes") contains aggregated matching methods and exceptional noise/exclusion/unavailable-ARI notes; print() displays both tables; notes remain available via attr().

**See also:** None documented.

## `CompareClusterStructure`

**Purpose:** Compare marker structure between a cluster model's training data and new data

**Canonical usage**
```r
CompareClusterStructure(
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

**Description:** Asks whether markers strongrelate to each other the same way in two groups, separately from whether their stronglevels differ. Correlations do not change when a marker is shifted or rescaled, so the result is the same whether the data are on the training scale or their own; this is why the test can catch differences that the distance-based projection diagnostics miss once marker levels are aligned.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A finalized SOM + Mclust model from codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(), or a data frame (group A).
- `data`: New data (group B): raw data for a model (projected with codelink[=ProjectCluster]ProjectCluster() when codeby includes code"cluster"), or a data frame.
- `variables`: Variables to compare when codeobject is a data frame; defaults to the model's variables.
- `by`: code"overall", code"cluster", or both. Cluster comparisons pair training people in cluster k with new people assigned to k (models only).
- `n_perm`: Number of permutations. The smallest possible Holm-adjusted edge P is (number of edges) / (coden_perm + 1); a message is shown when this cannot fall below codealpha.
- `alpha`: Significance level for Holm-adjusted edges.
- `n_splits, probs`: No-shift splits and the quantile used for codedelta.
- `min_n`: Smallest group size for a within-cluster comparison.
- `method`: Correlation method (default code"spearman").
- `seed`: Random seed.
- `labels`: Two group names for plot axes, legends, and facets.
- `variable_groups`: Optional named character vector mapping variables to groups.
- `edge_threshold`: Minimum absolute partial correlation shown in side-by-side networks.

**Returns:** Object of class codeClusterStructureComparison with codeglobal, codeedges, codeby_cluster (list), codeno_shift, codeverdict, codepolicy, and codeplots: codeHeatmap, codeAgreement, codeDifferenceNetwork, codeSideBySideNetwork, and codeVolcano. Each available cluster has the same plots.

**See also:** None documented.

## `CompareDatasets`

**Purpose:** Compare two versions of a dataset

**Canonical usage**
```r

```

**Description:** Compare an old dataset and a new dataset using one or more key variables. This function identifies record-level, variable-level, and cell-level changes between dataset versions. It is useful when reviewing updated data extracts, revised REDCap exports, cleaned spreadsheet versions, or vendor-delivered dataset updates.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `OldData`: A data frame representing the earlier dataset version.
- `NewData`: A data frame representing the newer dataset version.
- `keys`: Character vector of key variables used to align records across the two datasets. Multiple keys are supported, such as codec("study_id", "TimePoint").
- `Keys`: strongDeprecated (since 19.15.0). Use codekeys instead.

**Returns:** A list with dataset comparison results, including: describe itemSummaryTextA plain-text summary of the dataset comparison. itemSummaryOne-row tibble with core comparison metrics. itemFingerprintTibble comparing rows, columns, and unique key combinations. itemKeyTypesTibble showing key variable classes before coercion. itemChecksTibble summarizing comparison checks and pass/warning/fail status. itemStructureChangesTibble of variables added to or removed from NewData, using normalized variable names. itemAddedVariablesTibble of variables present in NewData but not OldData, using normalized variable names. itemRemovedVariablesTibble of variables present in OldData but not NewData, using normalized variable names. itemAddedRecordsTibble of key combinations present in NewData but not OldData. itemRemovedRecordsTibble of key combinations present in OldData but not NewData. itemDuplicateKeysList containing duplicated key rows from OldData and NewData. itemComparisonKeysList describing matching keys, compared keys, and keys excluded from cell comparison due to duplicate key combinations. itemNameRepairAuditTibble describing variables whose raw names differ after removing tibble-style code...number suffixes. itemComparisonVariableMapTibble mapping normalized variable names to the raw OldData and NewData names used for cell-level comparison. itemClassAuditTibble comparing variable classes for common non-key variables. itemModifiedValuesLong-format tibble of cell-level value changes. itemVariableChangeSummaryTibble summarizing changes by variable. itemTopChangedVariablesTop changed variables by number of modified values. itemSuspiciousChangesTibble of high-change-rate or class-change variables.

**See also:** None documented.

## `CompareFeatureGroups`

**Purpose:** Compare continuous features between two independent groups

**Canonical usage**
```r
CompareFeatureGroups(
  data,
  feature_vars,
  group_var,
  reference,
  comparison,
  var_equal = FALSE,
  conf_level = 0.95,
  p_adjust_method = "BH",
  family = c("requested", "valid"),
  p_threshold = NULL,
  adjusted_p_threshold = NULL,
  inclusive = TRUE,
  Relabel = TRUE
)
```

**Description:** Runs ordinary independent-sample t-tests, without the empirical Bayes moderation used by codelink[=AnalyzeFeatureDifferentialAbundance]AnalyzeFeatureDifferentialAbundance(). Effects are comparison minus reference. Untestable features remain in the results.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the group and numeric feature variables.
- `feature_vars`: Character vector of feature variable names.
- `group_var`: Name of the two-level group variable.
- `reference, comparison`: Explicit group values defining effect direction.
- `var_equal`: Use the pooled-variance test instead of Welch's test.
- `conf_level`: Confidence level passed to codelink[stats:t.test]stats::t.test().
- `p_adjust_method`: Method passed to codelink[stats:p.adjust]stats::p.adjust().
- `family`: Use all requested features or only valid tests as the family.
- `p_threshold, adjusted_p_threshold`: Optional selection thresholds. When both are supplied, both must be satisfied.
- `inclusive`: Include values exactly equal to a supplied threshold.
- `Relabel`: Use attached variable labels for display.

**Returns:** A list with codeResults and codeMetadata, including test status and the multiple-testing family. Missing values are omitted separately by group.

**See also:** None documented.

## `CompareTwoVisitChanges`

**Purpose:** Compare two-visit feature changes between independent groups

**Canonical usage**
```r
CompareTwoVisitChanges(
  data,
  id_var,
  visit_var,
  group_var,
  feature_vars,
  baseline,
  followup,
  reference,
  comparison,
  var_equal = FALSE,
  p_adjust_method = "BH",
  family = c("requested", "valid")
)
```

**Description:** Change is follow-up minus baseline; the group effect is comparison minus reference. Duplicate participant-visit keys stop the analysis because a change cannot be uniquely defined. Missing IDs, incomplete pairs, missing groups, inconsistent groups, and feature-level missingness are audited.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Long data with one row per participant and visit.
- `id_var, visit_var, group_var`: Identifier, visit, and group column names.
- `feature_vars`: Numeric feature variable names.
- `baseline, followup`: Two distinct visit values.
- `reference, comparison`: Group values defining effect direction.
- `var_equal, p_adjust_method, family`: Options passed to codelink[=CompareFeatureGroups]CompareFeatureGroups().

**Returns:** A list with codeResults, codeChanges, codeAudit, and codeMetadata.

**See also:** None documented.

## `ComputeModuleFeatureSetEnrichment`

**Purpose:** Interpret parent or child WGCNA modules using feature sets

**Canonical usage**
```r
ComputeModuleFeatureSetEnrichment(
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
- `wgcna_obj`: A fitted CreateWGCNAObj result.
- `collections`: Named sets accepted by AnalyzeFeatureSetORA.
- `level`: Parent modules or submodules.
- `background`: Assay universe including grey by default.
- `mapped_only`: Restrict background to the union of input sets before size filtering.
- `hub_n`: Number of candidate hubs per group.
- `effects`: Optional feature effects named by assay.
- `codebook`: Optional feature labels.
- `...`: Additional AnalyzeFeatureSetORA settings.

**Returns:** Feature enrichment with Membership for assignments, SetMembership for tested sets, Hubs and Plots. Missing splits return Status and no tests.

**See also:** None documented.

## `ConfirmClusterMethodStability`

**Purpose:** Confirm method-specific stability leaders

**Canonical usage**
```r
ConfirmClusterMethodStability(
  benchmark,
  candidates = NULL,
  confirm_resamples = 30L,
  seed = 23492L
)
```

**Description:** Confirm method-specific stability leaders

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `benchmark`: A codeClusterMethodStabilityBenchmark object.
- `candidates`: Optional candidate IDs or decision-table rows. If omitted, confirms the ARI-leading eligible candidate within each method variant.
- `confirm_resamples`: Number of common refits, default 30.
- `seed`: Root random seed for the refits, default 23492L.

**Returns:** A codeClusterMethodStabilityConfirmation object.

**See also:** None documented.

## `ConfirmSOMGridStability`

**Purpose:** Confirm selected SOM grid stability candidates

**Canonical usage**
```r
ConfirmSOMGridStability(
  screen,
  candidates,
  confirm_resamples = 30L,
  distance_percentile = 0.95,
  inclusion_probability = 0.6,
  seed = 23492L
)
```

**Description:** Refit exact user-shortlisted rows from codeScreenSOMGridStability(screen_scope = "joint") with more 90% subsample refits. For the default map-only screen, choose and freeze a map first, then compare k with codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(). This function does not select candidates: every requested joint-screen row is returned as a separate, projectable SOM + Mclust model.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `screen`: A codeSOMGridStabilityScreen object.
- `candidates`: Values of code.ScreenRow, or rows from the screen decision table containing that column.
- `confirm_resamples`: Number of stability refits, default 30.
- `distance_percentile`: Distance percentile threshold for participant influence flags.
- `inclusion_probability`: Inclusion-probability threshold for influence flags.
- `seed`: Root random seed for the refits, default 23492L.

**Returns:** A codeSOMGridStabilityConfirmation object with a decision table and named, projectable candidate models.

**See also:** None documented.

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

**Description:** Applies a consistent ordinal-treatment policy to selected variables. Ordinal score mappings recorded by codelink[=RevalueData]RevalueData() are used when available; otherwise ordered-factor ranks are used.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the variables.
- `variables`: Character vector of variables to consider. If codeNULL, all columns are considered.
- `TreatOrdinalAs`: How ordinal variables are handled: code"Continuous", code"Categorical", code"Both", or code"Exclude".
- `Relabel`: Logical; when codeTreatOrdinalAs = "Both", apply descriptive labels to the derived categorical and continuous variables.
- `ReturnMetadata`: Logical; if codeFALSE (default), return only the transformed data frame. If codeTRUE, return a list containing the data, selected variables, ordinal variables, variable map, and treatment.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.

**Returns:** A transformed data frame, or a metadata list when codeReturnMetadata = TRUE.

**See also:** None documented.

## `CreateAnomalyReviewQueue`

**Purpose:** Build a collaborator review queue from anomaly evidence

**Canonical usage**
```r
CreateAnomalyReviewQueue(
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
- `codebook`: Optional presentation codebook as in codelink[=DetectDataAnomalies]DetectDataAnomalies(). Overrides matching saved labels/categories across analyses. Source detection objects, issue identities and evidence remain unchanged. The resolved catalog is retained in queue metadata for exploration and Excel.
- `variables`: Optional character vector of screened column names. NULL keeps every finding. Otherwise only findings attributed to a listed column are kept, together with whole-record findings, which are raised about no one field. Detection is unchanged: the models were fitted on the full selection, so a kept finding is still conditioned on every screened column, and coverage in Summary still describes the whole screen.

**Returns:** An AnomalyReviewQueue list with Issues, Evidence, Summary, Diagnostics, Metadata, and Sources (unaltered original detection objects). Issues contain editable ReviewStatus, Priority, ProposedCorrection, SourceChecked, Reviewer, ReviewedOn and Notes. No corrections are applied automatically.

**See also:** codelink[=ExportAnomalyReviewQueue]ExportAnomalyReviewQueue(), codelink[=SummarizeAnomalyDecisions]SummarizeAnomalyDecisions() Other data anomalies: codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=DetectDataAnomalies]DetectDataAnomalies(), codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies(), codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=PlotDataAnomalyTrajectories]PlotDataAnomalyTrajectories(), codelink[=SaveDataAnomalyExplorer]SaveDataAnomalyExplorer(), codelink[=SummarizeAnomalyDecisions]SummarizeAnomalyDecisions()

## `createBinaryMapping`

**Purpose:** Create a Mapping Table for Binary Variables

**Canonical usage**
```r
createBinaryMapping(
  data,
  CatVars,
  prefer = NULL
)
```

**Description:** Identifies binary variables and returns a deterministic mapping for 0/1 coding. itemize item Factors with emphexplicit order (ordered = TRUE) do NOT use heuristics; the highest (last) level is Positive. item Logicals map to Negative = "FALSE", Positive = "TRUE". item Numeric 0/1 (or any 2-value numeric) maps Positive to the numeric maximum. item Characters / unordered factors use minimal heuristics (no race/PWH/sex terms).

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A dataframe.
- `CatVars`: Character vector of candidate binary variables.
- `prefer`: Optional named character vector of explicit positive levels, e.g., c(STATUS = "PWH", Smoker = "Yes"). This overrides other rules.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A data.frame with columns: Variable, Label, PositiveLevel, NegativeLevel.

**See also:** codelink[=getBinaryVars]getBinaryVars() to find the candidates.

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

**Description:** Best for mixed continuous, binary, ordinal, and nominal clinical measures where medoid exemplars are more interpretable than centroids.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric, logical, factor, or ordered variables.
- `variables`: Variables used for clustering.
- `method`: Either code"exploratory"/code"explore" or code"finalize".
- `k_range`: Candidate medoid counts in exploratory mode.
- `final_k`: Final medoid count in finalized mode.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed.
- `stability_resamples`: Number of 90% participant subsample refits.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A fitted PAM model with frozen medoids, numeric ranges, categorical levels, silhouette and medoid-distance metrics in codeModelInfo$fit_table, and subsample stability. Mean silhouette is higher-is-better and mean assigned-medoid Gower distance is lower-is-better (a dissimilarity, not a probability). Figures sit beside what they describe: codefit_plot reviews candidates; codeModelInfo$plots holds codesilhouette (the per-participant profile from the selected PAM solution), codesilhouette_by_k, codegower_map, codecategorical_composition, codecategorical_composition_by_cluster, codecategorical_enrichment, and codeprofiles; codeModelInfo$FitDiagnostics$plots holds the medoid-distance histogram; codeModelFit$plots holds assignment-margin figures; and codeStability$plots holds cluster-recovery and complementary stability diagnostics.

**See also:** None documented.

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

**Description:** Best for irregularly shaped numeric clusters, variable density, and data where a meaningful noise/outlier group is expected.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either code"exploratory" or code"finalize".
- `minPts_range`: Candidate minimum-points settings in exploratory mode.
- `cluster_selection_epsilon_range`: Candidate extraction epsilon values.
- `final_minPts, final_cluster_selection_epsilon`: Finalized density settings.
- `ZScoreType`: Frozen numeric preprocessing. codeScaling is a compatibility alias.
- `Scaling`: Compatibility alias for codeZScoreType.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use code0 to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `minPts`: Selected density minPts for finalize; do not also supply final_minPts.
- `epsilon`: Selected density epsilon for finalize; do not also supply final_cluster_selection_epsilon.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A fitted HDBSCAN model with cluster/noise assignments, membership probabilities, outlier scores, frozen nearest-core support thresholds, and subsample ARI/Jaccard and noise-recovery metrics. Persistence is higher-is-better, noise proportion is lower-is-better, and the extracted class count is data-derived; membership probability and outlier score are assignment diagnostics rather than candidate fit metrics. Figures sit beside what they describe: codefit_plot reviews the density grid; codeModelInfo$plots holds codedensity_review, codepersistence, codecluster_persistence, and codeprofiles; codeModelInfo$FitDiagnostics$plots holds the nearest-core-distance histogram and codeoutlier_score_by_cluster, both measured against the same frozen reference a projected case is triaged on; codeModelFit$plots holds membership-probability figures; and codeStability$plots holds subsample agreement, per-cluster recovery, and noise recovery.

**See also:** None documented.

## `CreateClusterModel_Hierarchical`

**Purpose:** Fit a hierarchical clustering model with frozen medoid projection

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

**Description:** Clusters numeric participant profiles with an agglomerative dendrogram. Exploratory mode compares fixed-k cuts of one tree; finalized models project new participants to the nearest frozen training medoid. Projection is an approximation to the training partition, not a native prediction from hierarchical clustering.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Character vector of clustering variables.
- `method`: Either code"exploratory" or code"finalize".
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Explicit cluster count in finalize mode.
- `linkage`: Agglomeration linkage: code"ward.D2" (default), code"average", code"complete", or code"single".
- `distance`: code"euclidean" (default) or code"manhattan". Ward linkage requires Euclidean distance.
- `ZScoreType`: Frozen numeric preprocessing; defaults to center and scale.
- `ClusterVariableName`: Name of the appended cluster column.
- `stability_resamples`: Number of full-pipeline 90% participant subsample refits.
- `seed`: Root seed, default 23492L. Participant subsampling uses seed + 1, modulo the largest R integer; derived seeds are in Specification$seeds.
- `stability_progress`: Whether to print stability progress.
- `stability_cores`: Worker count, or codeNULL for the shared memory-aware policy.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A codePipeline_Hierarchical object with codeModelInfo, codeModelInfo_Hierarchical, codefit_plot, codePreprocessing, codeSpecification, and codeStability. codeModelInfo contains the tree, fit table, medoids, silhouette, profile plots, dendrogram, and frozen distance diagnostics. Finalized models also contain codeDataWithClusters and codeModelFit. codeModelFit holds distances and margins, not posterior probabilities.

**See also:** None documented.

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

**Description:** Best for approximately spherical, similarly sized groups in a numeric feature space; use scaling unless all variables are commensurate.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either code"exploratory" or code"finalize".
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Number of clusters for a finalized K-means solution.
- `ZScoreType`: Frozen numeric preprocessing. codeScaling is a compatibility alias.
- `Scaling`: Compatibility alias for codeZScoreType.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `nstart`: Number of random K-means starts.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use code0 to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A fitted model with codeModelInfo$fit_table (WSS, between-cluster sum of squares, silhouette, Calinski-Harabasz index, and minimum cluster size) and subsample stability. WSS is lower-is-better; between-cluster sum of squares, silhouette, and Calinski-Harabasz are higher-is-better. Figures sit beside what they describe: codefit_plot reviews candidates; codeModelInfo$plots holds codeelbow, codesilhouette (the per-participant silhouette profile of the selected solution), codesilhouette_by_k, codecalinski_harabasz, codecentre_heatmap, codecentre_profile, and codeprofiles; codeModelInfo$FitDiagnostics$plots holds the distance-to-centroid histogram; codeModelFit$plots holds assignment-margin figures; and codeStability$plots holds cluster-recovery and complementary stability diagnostics. codeModelInfo$ReviewSpace freezes the two-dimensional review space shared by the training and projection maps; it is diagnostic only and does not affect clustering.

**See also:** None documented.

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

**Description:** Use latent class analysis when the clustering variables are nominal or ordinal questionnaire, symptom, diagnosis, or assay-call items. It estimates class-specific response probabilities and posterior membership.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing categorical variables.
- `variables`: Variables included in the latent class model.
- `method`: Either code"exploratory"/code"explore" or code"finalize".
- `k_range`: Candidate class counts.
- `final_k`: Optional class count; when supplied, fit only this solution.
- `ClusterVariableName`: Output class column name.
- `nrep`: Number of random starts per candidate.
- `seed`: Root random seed; stability uses seed + 1. Random seed controlling latent-class random starts.
- `stability_resamples`: Number of 90% participant subsample refits.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `boundary_margin_threshold`: Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
- `boundary_entropy_threshold`: Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A fitted latent-class model with BIC, AIC, log likelihood, entropy, class-size and subsample stability metrics in codeModelInfo$fit_table. Log likelihood and entropy are higher-is-better; AIC and BIC are lower-is-better. Figures sit beside what they describe: codefit_plot reviews candidates; codeModelInfo$plots holds coderesponse_probabilities, codeitem_profiles, codebic, codeentropy, codeposterior_map, and codecategorical_composition; codeModelFit$plots holds posterior-confidence figures; and codeStability$plots holds cluster-recovery and complementary recovery. codeModelInfo$StandardErrors records whether poLCA standard errors are available. If its variance calculation fails with a matrix-size error, the same seeded fit is retried without standard errors; estimates and posterior membership remain available, with the failure reason recorded.

**See also:** None documented.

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
  mca_variance_threshold = 75,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  model = NULL,
  components = NULL,
  boundary_margin_threshold = 0.2,
  boundary_entropy_threshold = 0.6,
  crossfit_folds = 5L
)
```

**Description:** Use this pipeline for many nominal categorical variables when a lower-dimensional category space is useful before mixture clustering.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either code"exploratory" or code"finalize".
- `k_range`: Candidate cluster counts in exploratory mode.
- `models`: Numeric tidyLPA mclust model IDs. The supported models are: code1 (EEI), equal variance and zero covariance; code2 (VVI), varying variance and zero covariance; code3 (EEE), equal variance and equal covariance; and code6 (VVV), varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are estimated separately for each cluster. Models 4 and 5 require OpenMx and are not supported by these pipelines.
- `final_k, final_model`: Finalized cluster count and numeric model ID.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `mca_variance_threshold`: Cumulative MCA inertia percentage retained.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use code0 to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `model`: Selected covariance-model number for finalize; do not also supply final_model.
- `components`: Number of retained reduction components for finalize; NULL retains the variance-threshold rule.
- `boundary_margin_threshold`: Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
- `boundary_entropy_threshold`: Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A fitted MCA plus Mclust model containing the frozen MCA object, mixture-model fit and subsample stability metrics, and posterior probabilities. codeModelInfo$plots leads with the reduction layer's codescree and codeloadings, followed by the mixture-model structure figures in MCA score space and codecategorical_composition restated on the original items. BIC/ICL/AIC, entropy, and uncertainty use the same interpretation as Mclust.

**See also:** None documented.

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

**Description:** Best for continuous measures when clinically meaningful groups may differ in means, variance, or covariance and posterior uncertainty is useful.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either code"exploratory" or code"finalize".
- `k_range`: Candidate cluster counts in exploratory mode.
- `models`: Numeric tidyLPA mclust model IDs. The supported models are: code1 (EEI), equal variance and zero covariance; code2 (VVI), varying variance and zero covariance; code3 (EEE), equal variance and equal covariance; and code6 (VVV), varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are estimated separately for each cluster. Models 4 and 5 require OpenMx and are not supported by these pipelines.
- `final_k, final_model`: Finalized cluster count and numeric model ID.
- `ZScoreType`: Frozen numeric preprocessing. codeScaling is a compatibility alias.
- `Scaling`: Compatibility alias for codeZScoreType.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use code0 to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `model`: Selected covariance-model number for finalize; do not also supply final_model.
- `boundary_margin_threshold`: Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
- `boundary_entropy_threshold`: Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A projectable mixture model. codeModelInfo$fit_table contains BIC, ICL, entropy, uncertainty, and subsample stability metrics. codeBIC and codeICL are reported as negative mclust criteria, where lower is better; codeAIC is reported on the conventional scale, where lower is better. With p fitted parameters and n fitted people, AIC = -2 LogLik + 2p, BIC = -2 LogLik + p log(n), and ICL = BIC + 2 times classification entropy (minus the sum of log maximum posterior probabilities). LogLik is shown higher-is-better. Backend model objects retain mclust's original signs. Entropy is higher-is-better classification separation and maximum uncertainty is lower-is-better. Shared stability fields are defined in the clustering reference vignette. codeModelInfo$AHP the advisory recommendation. Figures sit beside what they describe: codefit_plot reviews candidates; codeModelInfo$plots holds codebic, codeicl, codeentropy, codecentre_heatmap, codecentre_profile, and codeprofiles; codeModelInfo$FitDiagnostics$plots holds the Mahalanobis distance histogram; codeModelFit$plots holds posterior-confidence figures; and codeStability$plots holds cluster-recovery and complementary stability diagnostics.

**See also:** None documented.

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
  pca_variance_threshold = 0.85,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  components = NULL,
  crossfit_folds = 5L
)
```

**Description:** Best for high-dimensional correlated continuous measures with compact clusters in PCA score space.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either code"exploratory" or code"finalize".
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Number of clusters for a finalized PCA + K-means solution.
- `ZScoreType`: Frozen numeric preprocessing. codeScaling is a compatibility alias.
- `Scaling`: Compatibility alias for codeZScoreType.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `nstart`: Number of random K-means starts.
- `pca_variance_threshold`: Cumulative variance retained by the existing PCA workflow.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use code0 to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `components`: Number of retained reduction components for finalize; NULL retains the variance-threshold rule.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A frozen PCA and K-means pipeline with full-pipeline subsample stability. codeModelInfo$plots leads with the reduction layer's codescree and codeloadings, followed by the K-means structure figures in score space (including the per-participant codesilhouette profile) and codeprofiles restated in the original measurement scale. WSS/BSS, silhouette, and Calinski-Harabasz use the same interpretation as K-means.

**See also:** None documented.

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
  pca_variance_threshold = 0.85,
  stability_resamples = 0L,
  stability_progress = FALSE,
  stability_cores = NULL,
  k = NULL,
  model = NULL,
  components = NULL,
  boundary_margin_threshold = 0.2,
  boundary_entropy_threshold = 0.6,
  crossfit_folds = 5L
)
```

**Description:** Best for correlated continuous measures when clustering a lower-dimensional, frozen PCA representation is preferable to raw features.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Variables used for clustering.
- `method`: Either code"exploratory" or code"finalize".
- `k_range`: Candidate cluster counts in exploratory mode.
- `models`: Numeric tidyLPA mclust model IDs. The supported models are: code1 (EEI), equal variance and zero covariance; code2 (VVI), varying variance and zero covariance; code3 (EEE), equal variance and equal covariance; and code6 (VVV), varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are estimated separately for each cluster. Models 4 and 5 require OpenMx and are not supported by these pipelines.
- `final_k, final_model`: Finalized cluster count and numeric model ID.
- `ZScoreType`: Frozen numeric preprocessing. codeScaling is a compatibility alias.
- `Scaling`: Compatibility alias for codeZScoreType.
- `ClusterVariableName`: Output cluster column name.
- `seed`: Root random seed; stability uses seed + 1. Random seed retained for reproducibility.
- `pca_variance_threshold`: Cumulative variance retained by the existing PCA workflow.
- `stability_resamples`: Number of 90% participant subsample refits used to estimate candidate reproducibility. Subsamples are drawn without replacement. Use code0 to disable stability analysis.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `k`: Selected cluster count for finalize, accepted directly from Specification$selected; do not also supply final_k.
- `model`: Selected covariance-model number for finalize; do not also supply final_model.
- `components`: Number of retained reduction components for finalize; NULL retains the variance-threshold rule.
- `boundary_margin_threshold`: Boundary diagnostic threshold: margin below this value (default 0.2). Defines boundary membership after the cross-fitted distance-fit priority.
- `boundary_entropy_threshold`: Boundary diagnostic threshold: normalized entropy above this value (default 0.6). Defines boundary membership after the cross-fitted distance-fit priority.
- `crossfit_folds`: Balanced held-out novelty folds (default 5L). Only the selected returned model is calibrated; each fold refits the finalized specification and preprocessing without re-selection. Candidate, stability and benchmark refits do not recursively calibrate.

**Returns:** A frozen PCA and Gaussian-mixture pipeline with full-pipeline subsample stability. codeModelInfo$plots leads with the reduction layer's codescree and codeloadings, followed by the mixture-model structure figures in score space and codeprofiles restated in the original measurement scale. Candidate metrics and the advisory recommendation are in codeModelInfo$fit_table and codeModelInfo$AHP; BIC/ICL/AIC, entropy, and uncertainty use the same interpretation as Mclust.

**See also:** None documented.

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

**Description:** Trains the same frozen SOM used by codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(), then applies HDBSCAN to its node prototypes. Participants inherit the cluster (or noise) label of their best-matching node. This is a node-based phenotype model: projected participants are mapped to the original nodes and are not refit with HDBSCAN.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame used to train the SOM and node-level HDBSCAN model.
- `variables`: Numeric variables used for SOM training.
- `method`: Either code"exploratory" or code"finalize".
- `minPts_range`: Candidate HDBSCAN minimum-point settings for SOM nodes.
- `cluster_selection_epsilon_range`: Candidate HDBSCAN extraction epsilon settings.
- `final_minPts`: Optional finalized HDBSCAN minimum-point setting.
- `final_cluster_selection_epsilon`: Optional finalized extraction epsilon.
- `ClusterVariableName`: Name of the appended cluster column.
- `seed`: Root seed, default 23492L. Derived seeds preserve the previous SOM (934521), node-clustering (93421) and cross-fit (934523) streams. The derived stability seed defaults to 93422; all seeds are stored in Specification.
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no codemap_from), the grid is chosen from the map alone by codelink[=ScreenSOMGrid]ScreenSOMGrid() before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in codeModelInfo_SOM$grid_screen; review it with codeplot() and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory codePipeline_SOM_MClust object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on codedata; pass codeZScoreType = "ZScoreObj" to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `stability_resamples`: Number of 90% participant subsample refits used for the selected model's stability in either mode. Subsamples are drawn without replacement and reuse the reference model's resolved SOM grid dimensions.
- `stability_progress`: Whether to print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative CPU/memory cap: the smaller of 50% physical RAM and 75% of available RAM. Explicit values warn when their estimated memory exceeds this budget.
- `...`: SOM map and preprocessing controls passed to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(). Unknown names error. Assignment is always hard and node weighting uniform; neither can be overridden.

**Returns:** A codePipeline_SOM_HDBSCAN object containing frozen SOM and HDBSCAN node models, assignments, diagnostics, and a projection specification. Persistence and minimum node-cluster size are higher-is-better, noise proportion is lower-is-better, and extracted class count is data-derived. Mapped people inherit integer node labels, including noise as Cluster 0; only incomplete people have NA clusters. fit_table$Classes and fit_table$NoiseProportion describe nodes. ParticipantClasses and ParticipantNoiseProportion describe the mapped training people under each candidate. These additional diagnostics do not change candidate ranking. Specification$selected records minPts and lowercase epsilon, matching codelink[=CreateClusterModel_HDBSCAN]CreateClusterModel_HDBSCAN().

**See also:** None documented.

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

**Description:** Trains the shared SOM workflow and clusters all node prototype profiles with equal weight. Participants inherit their best-matching node's dendrogram label. New participants map to the frozen SOM without refitting.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Character vector of clustering variables.
- `method`: Either code"exploratory" or code"finalize".
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Explicit cluster count in finalize mode.
- `linkage`: Agglomeration linkage: code"ward.D2" (default), code"average", code"complete", or code"single".
- `distance`: code"euclidean" (default) or code"manhattan". Ward linkage requires Euclidean distance.
- `ClusterVariableName`: Name of the appended cluster column.
- `seed`: Root SOM seed (default 23492L); cross-fit and stability use seed + 2 and seed + 1. Derived seeds are stored in Specification.
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no codemap_from), the grid is chosen from the map alone by codelink[=ScreenSOMGrid]ScreenSOMGrid() before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in codeModelInfo_SOM$grid_screen; review it with codeplot() and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory codePipeline_SOM_MClust object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on codedata; pass codeZScoreType = "ZScoreObj" to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `stability_resamples`: Number of full-pipeline 90% participant subsample refits.
- `stability_progress`: Whether to print stability progress.
- `stability_cores`: Worker count, or codeNULL for the shared memory-aware policy.
- `...`: Additional SOM controls passed to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(), including codesom_xdim, codesom_ydim, codesom_epochs, codeZScoreType, and codeRelabel. Assignment is always hard and node weighting is always uniform. Unknown forwarded argument names error.

**Returns:** A codePipeline_SOM_Hierarchical object with the shared SOM outputs, codeModelInfo_Hierarchical, and codeModelInfo containing the node dendrogram, candidate fit table, medoids, profiles, silhouette, and cluster sizes. Candidate codeMinClusterN counts nodes; codeMinParticipantN counts people. codecluster_sizes reports both for the selected cut, including empty nodes. Finalized objects retain codeDataWithClusters, codeModelFit, and SOM distance diagnostics. Probability fields inherited from the SOM infrastructure are missing because hierarchical clustering has no posterior probabilities.

**See also:** None documented.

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

**Description:** Trains the established SOM, then fits K-means to equally weighted, whitened node profiles. The frozen regularized node covariance defines a shared Mahalanobis metric for node clustering. SOM training and best-matching-node assignment retain their original geometry.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing numeric clustering variables.
- `variables`: Character vector of clustering variables.
- `method`: Either code"exploratory" or code"finalize".
- `k_range`: Candidate cluster counts in exploratory mode.
- `final_k`: Explicit cluster count in finalize mode.
- `nstart`: Number of K-means random starts; defaults to 50.
- `covariance_shrinkage`: Number from zero to one, default 0.05. Covariance is shrunk toward a spherical matrix with the same average variance. Zero requires positive-definite node covariance.
- `ClusterVariableName`: Name of the appended cluster column.
- `seed`: Root seed, default 23492L. Derived seeds preserve the previous SOM (934521), node-clustering (93421) and cross-fit (934523) streams. The derived stability seed defaults to 934522; all seeds are stored in Specification.
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no codemap_from), the grid is chosen from the map alone by codelink[=ScreenSOMGrid]ScreenSOMGrid() before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in codeModelInfo_SOM$grid_screen; review it with codeplot() and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory codePipeline_SOM_MClust object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on codedata; pass codeZScoreType = "ZScoreObj" to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `stability_resamples`: Number of full-pipeline 90% participant subsample refits.
- `stability_progress`: Whether to print stability progress.
- `stability_cores`: Worker count, or codeNULL for the shared memory-aware policy.
- `...`: SOM preprocessing and map controls passed to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(), including codeZScoreType, codesom_xdim, codesom_ydim, codesom_epochs, and codeRelabel. Assignment is hard and node weighting is uniform; mixture and stability controls in code... are rejected. Unknown forwarded argument names error.

**Returns:** A codePipeline_SOM_KMeans object with codeModelInfo, codeModelInfo_KMeans, codeModelInfo_SOM, codefit_plot, codeSpecification, and codeStability. Finalized models include codeDataWithClusters and codeModelFit. codeModelInfo$Whitening freezes the node mean, raw and regularized covariance, and transforms. codeModelInfo$fit_table reports whitened-node WSS, silhouette, Calinski-Harabasz, minimum node and participant counts, and size balance. codeModelInfo$centers and profile figures use original SOM feature units; codekmeans_model$centers uses whitened coordinates. codecluster_sizes reports node and participant counts, including empty nodes.

**See also:** None documented.

## `CreateClusterModel_SOM_MClust`

**Purpose:** SOM + latent profile clustering pipeline (with AHP and distance baselines)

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

Pipeline_SOM_MClust(...)

Pipeline_SOMClust(...)

CreateSOMClusterModel(...)
```

**Description:** End-to-end pipeline to: itemize item Standardize variables using SciDataReportR::CreateZScoreObject() or a supplied Z-score object. item Fit a Self-Organizing Map (SOM; kohonen) on complete cases. item Generate aweSOM visualizations (Circular, Line, Cloud) with optional relabeling using variable labels from the original data frame. item Cluster the SOM node prototypes (each node's representative profile) with Gaussian mixtures (tidyLPA's mclust backend). item In codemethod = "exploratory", fit a grid of models and select a recommended solution with a composite index: AHP-weighted z-scores of AIC, BIC, entropy and, when stability is run, reproducibility. item In codemethod = "finalize", fit a user-specified model and number of profiles. item Map node-level clusters and posterior probabilities back to individuals. item Store training variable summaries used later to quantify whether projected cohorts fall outside the original training range. This supports a train once, project many clinical phenotyping workflow: learn phenotype structure in a training cohort, then project new cohorts into the fixed phenotype space without reclustering. Ideal use: correlated continuous clinical or biomarker measures where a topology-preserving map is clinically informative before model-based profiles. Missing data: itemize item SOM and clustering are fit only on rows with complete Z-scores. item The returned codeDataWithClusters has exactly the original rows and columns plus canonical-cluster and hard/soft confidence columns; rows not used in SOM/LPA get NA for every assignment diagnostic. item The returned codeDataWithClusters is also full length, preserving one row per input row with NA posterior probabilities for rows excluded from SOM/LPA. Z-score behavior: itemize item codeZScoreType = "Center and Scale"/"Center Only"/"Scale Only" computes Z-scores from codedf via codeCreateZScoreObject(). item codeZScoreType = "ZScoreObj" projects Z-scores using an external codeZScoreObj via codeProjectZScore(). item codeZScoreType = "PreZScored" uses existing Z-score columns in codedf as-is and does not re-zscore. Readable SOM + Mclust workflow wrapper for codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(). Compatibility wrapper for codelink[=Pipeline_SOM_MClust]Pipeline_SOM_MClust(). Deprecated alias for codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `Pipeline_SOM_MClust`, `Pipeline_SOMClust`, `CreateSOMClusterModel`

**Arguments**
- `data`: Data frame containing the variables to be used in SOM and clustering.
- `variables`: Optional character vector of variable names. If NULL, numeric variables are auto-detected using codeSciDataReportR::getNumVars(df, Ordinal = FALSE). In codeZScoreType = "PreZScored", this can also be NULL if you supply codeZScoreVars or if Z-score columns can be auto-detected by prefix.
- `method`: One of code"exploratory" (default) or code"finalize". In code"exploratory", a grid of models is fit and AHP chooses the recommended solution. In code"finalize", the user must specify codefinal_k and codefinal_model.
- `k_range`: Integer vector of numbers of clusters/profiles to consider in exploratory mode. Default code2:10.
- `models`: Case-insensitive Mclust names (EEI, VVI, EEE, VVV) or IDs. Integer vector of model specifications for tidyLPA's mclust backend. Model 1 uses equal variance and zero covariance; model 2 uses varying variance and zero covariance; model 3 uses equal variance and equal covariance; and model 6 uses varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are cluster-specific. Supported values and the default are codec(1, 2, 3, 6). Models 4 and 5 require OpenMx and are intentionally unsupported.
- `final_k`: Integer; number of profiles for codemethod = "finalize".
- `final_model`: Case-insensitive Mclust name or integer ID. Integer; model specification for codemethod = "finalize" (should be one of codemodels).
- `ClusterVariableName`: Name of the cluster column in the output. Defaults to code"Cluster". If this column already exists in codedf, it is overwritten (with a message).
- `ZScoreType`: One of: itemize item code"Center and Scale" (default) item code"Center Only" item code"Scale Only" item code"ZScoreObj" (use an existing ZScore object) item code"PreZScored" (use existing Z-score columns in df as-is)
- `ZScoreObject`: Optional ZScoreObj (from codeCreateZScoreObject() or codeProjectZScore()) to use when codeZScoreType = "ZScoreObj".
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no codemap_from), the grid is chosen from the map alone by codelink[=ScreenSOMGrid]ScreenSOMGrid() before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in codeModelInfo_SOM$grid_screen; review it with codeplot() and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory codePipeline_SOM_MClust object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on codedata; pass codeZScoreType = "ZScoreObj" to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `som_topo`: SOM topology for codekohonen::somgrid(), default code"hexagonal".
- `som_neigh`: SOM neighbourhood function, default code"gaussian".
- `som_epochs`: Positive integer batch SOM training epochs, also used for grid screening and stability refits. Default 100.
- `node_weighting`: Whether SOM nodes enter the mixture with equal map-space weight (code"uniform", default) or their training participant occupancy (code"occupancy"). Occupancy weighting supports Models 1--3 only.
- `assignment`: Participant phenotype definition: code"hard" maps the Mclust class of the best-matching SOM node; code"soft" sums the Mclust node posterior probabilities across nearby SOM nodes and chooses the largest participant-level probability. Both outputs are always retained; the default code"soft" controls the canonical codeCluster.
- `soft_n_nodes`: Number of nearest SOM nodes used by soft projection. Their inverse-squared standardized-feature distances are normalized to proximity weights. Default code3.
- `soft_kernel`: Soft assignment kernel: inverse squared distance (default) or Gaussian. Inverse is fuzzy k-nearest neighbours over prototypes with fuzzifier 2 (Keller, Gray and Givens, 1985).
- `soft_bandwidth`: Positive Gaussian bandwidth. NULL uses the median training distance to the closest node, with 1 used for a zero median. The resolved bandwidth is stored in Specification$projection and reused by projection; refits resolve their own bandwidth.
- `boundary_margin_threshold`: Minimum difference between the largest and second-largest soft class probabilities before a participant is flagged as a boundary participant. Default code0.20.
- `boundary_entropy_threshold`: Maximum normalized soft-membership entropy before a participant is flagged as a boundary participant. Default code0.60. A flag is set if either boundary criterion is met.
- `cluster_order`: How finalized clusters are numbered: code"model" (default) keeps the mixture's own order, which matches earlier versions; code"size" renumbers them largest first (by map nodes) so numbering does not depend on the mixture's arbitrary component order. Mixture parameters in codeModelInfo_MClust keep the mixture's order; codeModelInfo_MClust$cluster_order maps one to the other.
- `Relabel`: Logical; if TRUE (default), aweSOM plots are relabeled using variable labels from the emphoriginal codedf (via Hmisc or sjlabelled when available) by stripping the Z-score prefix.
- `ZScorePrefix`: Character prefix used for Z-score columns when codeZScoreType = "PreZScored". Default code"Z_".
- `ZScoreVars`: Optional character vector of Z-score column names to use when codeZScoreType = "PreZScored". If NULL, the function attempts to infer them from codevariables or by detecting columns starting with codeZScorePrefix.
- `id_var`: Optional character scalar. If provided and present in codedf, this column is carried into codeDataWithClusters for convenience.
- `model_min_nodes_per_cluster`: Optional warning threshold for average SOM nodes per requested cluster. NULL (default) disables this check.
- `model_min_nodes_per_variable`: Positive eligibility threshold in SOM nodes per clustering variable (default 3). A candidate is ineligible when the map has fewer than this many nodes per variable entering the mixture, or fewer nodes than free mixture parameters (over-parameterized).
- `mixture_min_node_people`: Minimum number of training participants a SOM node must hold to enter the node-level mixture fit. Default code0 fits every node. Use code1 to leave empty nodes out, so unoccupied map regions do not count as observations in AIC/BIC. Nodes left out are classified afterwards by the fitted mixture model, so every node still carries a phenotype and posterior probabilities for projection.
- `min_cluster_prop`: Smallest-cluster share used only for Flag_SmallCluster (default 0.05). It never affects eligibility, AHP or recommendation. Five percent can still represent many people in a large sample.
- `criteria_weights`: Composite selection weights. NULL gives equal weights over AIC, BIC and Entropy, adding Reproducibility when stability runs. Accepted criteria are AIC, BIC, Entropy, Reproducibility, Posterior and Boundary. Posterior and Boundary are opt-in; Boundary favors fewer boundary people. Supply a named non-negative vector with positive total, or a square positive reciprocal pairwise matrix with matching criterion row/column names. The matrix's principal eigenvector supplies AHP weights; Saaty's consistency ratio warns above 0.10. Reproducibility requires positive stability_resamples.
- `crossfit_folds`: Balanced distance-calibration folds (default 5). Must be an integer from 2 through the complete training count. Only the returned model is calibrated; candidate, grid-screen and stability fits are excluded. Each fold refits a map with the same grid size, topology and epochs on the remaining people, initialized from those rows only. Held-out distances calibrate NoveltyP, training novelty ranks and no-shift ranges; held-out residuals supply the variable-drift reference. Preprocessing is fitted once on full training data and held fixed within folds. Grid size is not selected again and mixtures are not refitted. NoveltyP is a cross-fitted empirical novelty p-value (conformal-style): projected people use the final full-data map, unlike held-out references. Split-conformal finite-sample validity is not guaranteed; calibration is empirical. See codelink[=CheckNoveltyCalibration]CheckNoveltyCalibration().
- `stability_resamples`: Number of 90% participant subsample refits used to assess reproducibility for every successful exploratory candidate. Subsamples are drawn without replacement and reuse the reference model's resolved SOM grid dimensions and the reference SOM seed. Each refit maps the complete reference cohort before scoring participant assignments. Defaults to code0 (disabled); use code30 for an exploratory stability screen.
- `stability_type`: codesubsample (default), codeseed, or both. Seed refits retain every participant, vary SOM and mixture seeds from seed_stability, and keep the grid fixed. With both types, AHP reproducibility is the mean of their two mean ARIs (subsampling uses the primary retained fraction). Stability tables include StabilityType; cluster_recovery_summary holds per-cluster MeanJaccard by type. Only mean ARI is summarized.
- `stability_candidates`: Which candidates receive subsample stability: code"all" (default) or code"best_per_k", the highest-ranked candidate (by the composite index without reproducibility, eligible first) at each number of profiles, so stability can inform the choice of k across the whole range. Candidates without stability keep codeNA reproducibility and are not recommended.
- `stability_top_n`: Optional integer. When supplied, stability is estimated only for the top codestability_top_n candidates ranked by the composite index without reproducibility (eligible candidates first); the others keep codeNA stability and are not recommended. Use it to screen a large candidate grid, e.g. codestability_top_n = 5.
- `stability_fractions`: Shares retained in subsample stability refits, drawn without replacement (default 0.90 retains 90% and leaves out 10%). Used only when stability_resamples > 0 and subsample stability is requested; seed-only refits retain all complete people.
- `stability_progress`: Logical; if TRUE, print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative estimate based on CPU, refit count, and memory: the smaller of 50% physical RAM and 75% currently available RAM. Explicit values are retained up to the scheduler/CPU limit and warn if their estimated memory exceeds that budget. Each worker holds a refit in memory.
- `seed`: Integer root seed (default 23492L), saved only in Specification$seed. Derived SOM, mixture, cross-fit and stability seeds are stored only in Specification$seeds: seed, seed - 841100, seed + 2, and seed + 1, reduced modulo the largest R integer. map_from retains its saved SOM seed.
- `mixture_control`: Named list of engine overrides: mixture_progress = FALSE, mixture_em_itmax = 1000L, mixture_em_tol = 1e-05, mixture_weighted_starts = 10L, mixture_bootstrap_n = 0L, mixture_timeout_seconds = 120, mixture_drop_zero_sd = TRUE, mixture_zero_sd_tol = 1e-08, skip_model_after_n_failures = 2L, slow_fit_seconds = 120. Unknown or duplicate names error. NULL timeou disables it. mixture_weighted_starts is the number of seeded random starts for occupancy-weighted mixtures; the highest log-likelihood fit is kept. The resolved list is stored in Specification$mixture_control.
- `structure_control`: List controlling the marker-structure reference stored at finalize for codelink[=ProjectCluster]ProjectCluster()'s structure test and codelink[=CompareClusterStructure]CompareClusterStructure(): codeenabled (default codeTRUE), codemethod (code"spearman"), coden_splits (no-shift splits, 200), codeprobs (0.95) and codeseed. Stored in codeModelInfo_SOM$ProjectionReference$structure.
- `...`: Arguments passed to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Returns:** A list of class code"Pipeline_SOM_MClust" with components: itemize item codemethod, codevars_used, codeZScoreType, codeZScoreObject, codeZScoreVars, codeClusterVariableName item codeDataWithClusters: original codedf with canonical cluster, hard/soft assignment, soft membership, and boundary diagnostic columns appended item codeDataWithClusters$SOM_Distance_CrossFit: held-out Euclidean distances from independent fold maps. Incomplete rows remain NA. codeSOM_Distance_Training retains in-sample distances. ProjectionReference$selected_reference identifies the training default. ProjectionReference$crossfit contains folds and seed (calibration controls), distances (.row_id, fold, SOM_Distance_CrossFit), residuals (.row_id and Resid_* columns), variable_contribution (including median_sq_residual, the median squared residual per variable), and no_shift_benchmark (Fold, N, ReferenceN, DistanceShift, DistanceDistribution): descriptive fold-versus-remainder diagnostics only, not no-shift ranges. Projection computes size-matched bootstrap ranges without map-training uncertainty. item codeModelFit$boundary_summary: BoundaryReason, N and Share among complete participants. codeModelFit$boundary_threshold_grid gives Margin, Entropy and BoundaryPct for 15 threshold combinations. BoundaryPct is a 0-1 share, displayed as percent only. The original 15 rows and order are preserved; an absent model-threshold pair is appended once. Defaults 0.20 / 0.60 are review conventions, not estimates. item codeModelInfo_SOM$diagnostics: map_quality (one-row tibble of quantization error, variance captured, topographic error and sparse node counts/shares), u_matrix (NodeID and U), and border_alignment (border/interior mean U, difference and one-sided 999-permutation p-value, conditional on permutations with both border and interior nodes; ValidPermutations reports that count). item codeModelInfo_MClust$ahp_sensitivity: weight schemes, normalized weights, top candidate and rank of the current recommendation. codeBoundaryPct in the fit table is the share of complete boundary participants (0--1). item codefit_plot: the candidate review drawn by codelink[=PlotClusterFitReview]PlotClusterFitReview(): AIC, BIC, entropy and boundary % against k by model family, plus mean ARI across refits when stability is run and the BLRT p-value when bootstraps are requested. The recommendation remains in the table and ineligible candidates are marked. item codeModelInfo_SOM: list with codesom_model, codesom_codes, codesom_grid, codesom_grid_info, codegrid_screen (the codelink[=ScreenSOMGrid]ScreenSOMGrid() result when the grid was chosen automatically, otherwise NULL), codetraining_variable_summary, codeSOMFit (distance diagnostics, baselines, and per-cluster flags), codeplots (aweSOM plots) item codeModelInfo_MClust: list with codemixture_models, codefit_table, codeAHP information, and codediagnostics for LPA warnings, failures, runtimes, and preprocessing item codeStability: subsample replicate, cluster recovery, and summary tables when codestability_resamples > 0 item codeModelFit: list with codenode (one row per SOM node: its prototype, Mclust posterior probabilities codeNodeProb_*, codeCluster, codeNodeN training participants, and codeFlag_BorderNode, TRUE when a neighbouring node on the map belongs to another cluster), and probability plots. Person-level mapping and probabilities are in DataWithClusters. codelink[=PlotSOMMap]PlotSOMMap() draws the node table on the map.

**See also:** None documented.

## `CreateDataAnomalyReport`

**Purpose:** Create shareable data anomaly review files in one call

**Canonical usage**
```r
CreateDataAnomalyReport(
  data,
  variables = NULL,
  id_var = NULL,
  stratify_by = NULL,
  file = NULL,
  output_dir = ".",
  longitudinal = NULL,
  Title = "Data anomaly review",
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

**Description:** Run anomaly detection, build the review queue, and write the two artifacts a collaborator needs: a standalone interactive HTML explorer they can open in a browser, and an Excel workbook they can work through issue by issue and send back. Source data is never modified.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with uniquely named columns.
- `variables`: Model input columns, as in codelink[=DetectDataAnomalies]DetectDataAnomalies(). NULL (default) selects all supported columns except ID and strata.
- `id_var`: Optional participant ID column name, retained for review.
- `stratify_by`: Optional character vector defining independent fits.
- `file`: Destination code.html path for the explorer, in an existing directory. NULL (default) writes verbDataAnomalyReview_<date>.html into codeoutput_dir. The workbook replaces the extension with code.xlsx.
- `output_dir`: Directory used when codefile is NULL. Default the working directory.
- `longitudinal`: NULL (default) for cross-sectional screening only, or a named list of codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies() arguments, at least codetime_var and codevariables, run on the same codedata and added to the same queue as a second analysis.
- `Title`: Dashboard title, also the report heading.
- `workbook`: Write the Excel review workbook? Default TRUE. Requires optional openxlsx and jsonlite.
- `explorer`: Write the standalone HTML explorer? Default TRUE. Requires optional DT and htmltools.
- `codebook`: Optional presentation codebook as in codelink[=DetectDataAnomalies]DetectDataAnomalies().
- `top_n`: Positive integer limit per method and stratum for unclassified score-only candidates added to the queue. Default 10.
- `overwrite`: Allow replacement of existing files? Default FALSE.
- `review_variables`: Optional character vector of screened column names limiting which findings the HTML explorer lists; whole-record findings are always listed. Detection and the Excel workbook are unaffected, so the workbook remains the complete record of findings.
- `layout`: Workbook layout. code"compact" (the default) writes one visible sheet of one-line rows carrying the columns a reviewer scans and the editable decision fields; the supporting sheets and the remaining columns are hidden rather than dropped, so decisions still import. code"full" shows every sheet and column with wrapped multi-line cells.
- `...`: Passed to codelink[=DetectDataAnomalies]DetectDataAnomalies(), for example codemethods, codethresholds, codeflag_percentile, codemethod_args, or the temporal arguments. The same code... is not forwarded to the longitudinal detector; supply those settings inside codelongitudinal.

**Returns:** Invisibly, a list with codeQueue (the codeAnomalyReviewQueue), codeResults (named list of detection results) and codeFiles (named character vector of the paths written). Each written file is also reported with a message.

**See also:** codelink[=DetectDataAnomalies]DetectDataAnomalies(), codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=SummarizeAnomalyDecisions]SummarizeAnomalyDecisions() Other data anomalies: codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue(), codelink[=DetectDataAnomalies]DetectDataAnomalies(), codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies(), codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=PlotDataAnomalyTrajectories]PlotDataAnomalyTrajectories(), codelink[=SaveDataAnomalyExplorer]SaveDataAnomalyExplorer(), codelink[=SummarizeAnomalyDecisions]SummarizeAnomalyDecisions()

## `createFacetLabels`

**Purpose:** Create facet labels for ggplot2 based on variable labels in a data frame

**Canonical usage**
```r

```

**Description:** This function takes a data frame containing variable labels and creates facet labels suitable for use with ggplot2 facet functions.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing variable labels.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A character vector containing facet labels.

**See also:** codelink[=RevalueData]RevalueData(), which attaches the labels this reads, and codelink[=PlotContinuousDistributions]PlotContinuousDistributions(), which applies the same idea internally through its codeFacetLabelStyle argument.

## `CreateFeatureEvidenceObj`

**Purpose:** Integrate complementary feature evidence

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

**Description:** Counts describe overlapping evidence, not independent replication. Use a single outcome and contrast per model. Incompatible effect scales are not assessed for agreement. Supply custom links for other evidence sources.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `primary`: Optional regression results with Variable or Predictor.
- `sensitivity`: Named list of comparable regression results.
- `gsea, ora`: Optional shared enrichment results.
- `signatures`: Named list of AnnotateFeatureSignatures results.
- `modules`: Optional module enrichment result or assignment table.
- `scores`: Optional long Variable, Term, Estimate and optional FDR table for pathway score associations, one row per supporting membership.
- `importance`: Optional uniquely named numeric feature importance.
- `membership`: Custom Variable, Term, Type evidence links.
- `variables`: Optional measured universe. Extra IDs are audited.
- `codebook`: Optional variable labels.
- `tiers`: Optional function returning one tier per evidence row.
- `cutoff`: Significance threshold for primary adjusted probabilities.
- `plot_n`: Maximum features to display, ordered by number of linked terms.

**Returns:** EvidenceTable, Membership, Summary, Agreement, Network, Plots, Diagnostics and Metadata.

**See also:** None documented.

## `CreateFeatureSetScoreObj`

**Purpose:** Fit participant feature-set scores

**Canonical usage**
```r
CreateFeatureSetScoreObj(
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
  exploratory = FALSE
)
```

**Description:** Fit participant feature-set scores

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
- `variables`: Eligible candidate panel including ssGSEA background. Defaults to the union of requested members. Never include clinical metadata.
- `alpha, normalize`: GSVA rank exponent and range normalization. Ranks use supplied measurements (including any prior transformation), without z scaling. GSVA averages ties. A targeted panel changes the rank background. Range normalization depends on the cohort and sets and prevents independent projection.
- `plot_sets`: Sets for detailed plots (first ten by default).
- `batch_size`: Optional positive integer limiting sets per fit. All batches share the panel. Normalized ssGSEA requires a single batch.
- `method_strategies`: Optional named overrides for methods, using available, complete or impute.
- `exploratory`: Flag outcome-selected sets in metadata. Automatically enabled for enrichment inputs.

**Returns:** A fitted list with Scores, CombinedData, Codebook, Membership, Coverage, ParticipantCoverage, exclusions, PCA summaries, MethodAgreement, Preprocessing, Metadata and Plots. PCA points toward positive summed loadings. Near cancellation uses the largest absolute loading as positive. Mixed signs merit inspection.

**See also:** None documented.

## `CreateMCAObject`

**Purpose:** Create a reusable MCA object and visualizations

**Canonical usage**
```r
CreateMCAObject(
  data,
  VarsToReduce,
  VariableCategories = NULL,
  minThresh = 75,
  scale = TRUE,
  center = TRUE,
  Relabel = TRUE,
  Ordinal = FALSE,
  numComponents = NULL,
  ImputeMissing = FALSE,
  seed = 23492L
)

CreateMCATable(...)
```

**Description:** This function performs Multiple Correspondence Analysis (MCA) on a set of categorical variables, imputes missing data if needed, and generates a set of visualizations and tables to interpret the results. codeCreateMCATable() has been superseded by codeCreateMCAObject(). It remains available as a backwards-compatible alias and returns the same reusable MCA object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateMCATable`

**Arguments**
- `data`: A dataframe containing the data to be analyzed.
- `VarsToReduce`: A vector of column names in codeData to be included in the MCA.
- `VariableCategories`: An optional vector to assign specific categories to the variables in codeVarsToReduce. These will be used to color the loadings plot.
- `minThresh`: A numeric value representing the minimum cumulative variance threshold to determine the number of components. Default is 75%.
- `scale`: Logical, indicating whether to scale the variables. Default is TRUE.
- `center`: Logical, indicating whether to center the variables. Default is TRUE.
- `Relabel`: Logical, if TRUE, the function will replace missing labels in the data using an external helper function codeReplaceMissingLabels. Default is TRUE.
- `Ordinal`: Logical, if TRUE, the function will treat variables as ordinal for MCA. Default is FALSE.
- `numComponents`: An optional integer specifying the number of components to retain. If NULL, the number of components will be determined based on codeminThresh.
- `ImputeMissing`: Logical, if TRUE, missing values will be imputed using codemissRanger. Default is FALSE.
- `seed`: Random seed for imputation, default 23492L.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreateMCAObject]CreateMCAObject().

**Returns:** A list with the following elements: itemp_screeA codeggplot object representing the scree plot, showing the cumulative and percentage of variance explained by each component. itempcaresultsThe MCA results object, which includes component scores and contributions. itemLoadingTableA data frame with the variable loadings for each component. itemScoresA data frame with the MCA scores for each individual in the data. itemCombinedDataThe original data combined with the MCA scores. itemLollipopA codeggplot object showing a lollipop plot of variable loadings across components.

**See also:** None documented.

## `CreateMCATable`

**Purpose:** Create a reusable MCA object and visualizations

**Canonical usage**
```r
CreateMCAObject(
  data,
  VarsToReduce,
  VariableCategories = NULL,
  minThresh = 75,
  scale = TRUE,
  center = TRUE,
  Relabel = TRUE,
  Ordinal = FALSE,
  numComponents = NULL,
  ImputeMissing = FALSE,
  seed = 23492L
)

CreateMCATable(...)
```

**Description:** This function performs Multiple Correspondence Analysis (MCA) on a set of categorical variables, imputes missing data if needed, and generates a set of visualizations and tables to interpret the results. codeCreateMCATable() has been superseded by codeCreateMCAObject(). It remains available as a backwards-compatible alias and returns the same reusable MCA object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateMCAObject`

**Arguments**
- `data`: A dataframe containing the data to be analyzed.
- `VarsToReduce`: A vector of column names in codeData to be included in the MCA.
- `VariableCategories`: An optional vector to assign specific categories to the variables in codeVarsToReduce. These will be used to color the loadings plot.
- `minThresh`: A numeric value representing the minimum cumulative variance threshold to determine the number of components. Default is 75%.
- `scale`: Logical, indicating whether to scale the variables. Default is TRUE.
- `center`: Logical, indicating whether to center the variables. Default is TRUE.
- `Relabel`: Logical, if TRUE, the function will replace missing labels in the data using an external helper function codeReplaceMissingLabels. Default is TRUE.
- `Ordinal`: Logical, if TRUE, the function will treat variables as ordinal for MCA. Default is FALSE.
- `numComponents`: An optional integer specifying the number of components to retain. If NULL, the number of components will be determined based on codeminThresh.
- `ImputeMissing`: Logical, if TRUE, missing values will be imputed using codemissRanger. Default is FALSE.
- `seed`: Random seed for imputation, default 23492L.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreateMCAObject]CreateMCAObject().

**Returns:** A list with the following elements: itemp_screeA codeggplot object representing the scree plot, showing the cumulative and percentage of variance explained by each component. itempcaresultsThe MCA results object, which includes component scores and contributions. itemLoadingTableA data frame with the variable loadings for each component. itemScoresA data frame with the MCA scores for each individual in the data. itemCombinedDataThe original data combined with the MCA scores. itemLollipopA codeggplot object showing a lollipop plot of variable loadings across components.

**See also:** None documented.

## `CreateMScoreObject`

**Purpose:** Calculate robust M-scores for numeric variables

**Canonical usage**
```r
CreateMScoreObject(
  data,
  variables = NULL,
  names_prefix = "M_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE,
  constant = 1.4826
)

CalcMScore(...)
```

**Description:** Calculate median/MAD-based M-scores for selected numeric variables and return both the transformed data and the parameters needed to review or reuse the transformation. codeCalcMScore() has been superseded by codeCreateMScoreObject(). It remains available as a backwards-compatible alias and returns the same reusable M-score object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CalcMScore`

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of numeric variables to transform. If codeNULL, numeric variables are detected with codelink[=getNumVars]getNumVars().
- `names_prefix`: Prefix for generated M-score columns.
- `RetainLabels`: Logical; keep variable labels when possible.
- `RenameLabels`: Logical; rename generated labels when labels are retained.
- `center`: Logical; subtract the median before scaling.
- `scale`: Logical; divide by the median absolute deviation.
- `constant`: Scaling constant passed to codelink[stats:mad]stats::mad().
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreateMScoreObject]CreateMScoreObject().

**Returns:** An object of class code"MScoreObj", a list with: itemize item codeMScores: data frame of M-score variables only item codeDataWithM: original codedf plus M-score variables item codeParameters: data frame with codeVariable, codeN, codeMedian, and codeMAD item codeCenter: logical flag used item codeScale: logical flag used item codeConstant: MAD scaling constant used

**See also:** None documented.

## `CreateNormativeTScoreModel`

**Purpose:** Create normative T-scores from a regression model

**Canonical usage**
```r
CreateNormativeTScoreModel(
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

CreateNormativeTScores(...)
```

**Description:** Fits a normative regression model in a user-defined reference subgroup and uses the model residual standard deviation to convert observed scores into z-scores and T-scores. This is useful for creating demographically adjusted cognitive norms with optional practice effect adjustment and optional preprocessing such as unit conversion, log transformation, and reverse scoring. codeCreateNormativeTScores() has been superseded by codeCreateNormativeTScoreModel(). It remains available as a backwards-compatible alias and returns the same reusable normative model.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateNormativeTScores`

**Arguments**
- `data`: A data frame containing the test variable, count variable, reference group variable, and covariates.
- `test_var`: A character string naming the raw test score variable.
- `count_var`: A character string naming the visit count or practice count variable.
- `covariates`: A character vector of covariate column names to include in the normative model.
- `reference_var`: A character string naming the variable used to define the normative reference group.
- `reference_value`: The value of codereference_var that defines the normative reference group.
- `include_practice_effect`: Logical. If codeTRUE, codecount_var is included as a predictor and the model is fit using all available visits in the reference group. If codeFALSE, the model is fit only on rows where codecount_var == baseline_count_value.
- `baseline_count_value`: The value of codecount_var used to define the baseline visit when codeinclude_practice_effect = FALSE. Defaults to code1.
- `reverse_score`: Logical. If codeTRUE, the analysis-scale score is multiplied by code-1 so that higher values reflect better performance.
- `convert_seconds`: Logical. If codeTRUE, the raw score is divided by codeseconds_divisor before further processing.
- `seconds_divisor`: Numeric divisor used when codeconvert_seconds = TRUE. Defaults to code1000.
- `log_transform`: Logical. If codeTRUE, applies codelog10() to the analysis score after optional unit conversion and before optional reverse scoring.
- `codebook`: Optional data frame with columns codeVariable and codeLabel. If supplied, plot labels use variable labels when available.
- `return_plots`: Logical. If codeTRUE, returns a list of diagnostic plots.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreateNormativeTScoreModel]CreateNormativeTScoreModel().

**Returns:** A list with the following elements: describe itemdataA tibble containing the original data plus codeNormRaw, codeNormScaled, codeNormPredicted, codeNormZ, and codeNormT. itemmodelThe fitted codelm object. itemmodel_summaryA tibble of coefficient estimates. itemmodel_fitA one-row tibble containing model fit statistics. itemtraining_dataThe rows used to fit the normative model. itemplotsA named list of ggplot objects when codereturn_plots = TRUE. itemsettingsA list of preprocessing and modeling settings used.

**See also:** None documented.

## `CreateNormativeTScores`

**Purpose:** Create normative T-scores from a regression model

**Canonical usage**
```r
CreateNormativeTScoreModel(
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

CreateNormativeTScores(...)
```

**Description:** Fits a normative regression model in a user-defined reference subgroup and uses the model residual standard deviation to convert observed scores into z-scores and T-scores. This is useful for creating demographically adjusted cognitive norms with optional practice effect adjustment and optional preprocessing such as unit conversion, log transformation, and reverse scoring. codeCreateNormativeTScores() has been superseded by codeCreateNormativeTScoreModel(). It remains available as a backwards-compatible alias and returns the same reusable normative model.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateNormativeTScoreModel`

**Arguments**
- `data`: A data frame containing the test variable, count variable, reference group variable, and covariates.
- `test_var`: A character string naming the raw test score variable.
- `count_var`: A character string naming the visit count or practice count variable.
- `covariates`: A character vector of covariate column names to include in the normative model.
- `reference_var`: A character string naming the variable used to define the normative reference group.
- `reference_value`: The value of codereference_var that defines the normative reference group.
- `include_practice_effect`: Logical. If codeTRUE, codecount_var is included as a predictor and the model is fit using all available visits in the reference group. If codeFALSE, the model is fit only on rows where codecount_var == baseline_count_value.
- `baseline_count_value`: The value of codecount_var used to define the baseline visit when codeinclude_practice_effect = FALSE. Defaults to code1.
- `reverse_score`: Logical. If codeTRUE, the analysis-scale score is multiplied by code-1 so that higher values reflect better performance.
- `convert_seconds`: Logical. If codeTRUE, the raw score is divided by codeseconds_divisor before further processing.
- `seconds_divisor`: Numeric divisor used when codeconvert_seconds = TRUE. Defaults to code1000.
- `log_transform`: Logical. If codeTRUE, applies codelog10() to the analysis score after optional unit conversion and before optional reverse scoring.
- `codebook`: Optional data frame with columns codeVariable and codeLabel. If supplied, plot labels use variable labels when available.
- `return_plots`: Logical. If codeTRUE, returns a list of diagnostic plots.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreateNormativeTScoreModel]CreateNormativeTScoreModel().

**Returns:** A list with the following elements: describe itemdataA tibble containing the original data plus codeNormRaw, codeNormScaled, codeNormPredicted, codeNormZ, and codeNormT. itemmodelThe fitted codelm object. itemmodel_summaryA tibble of coefficient estimates. itemmodel_fitA one-row tibble containing model fit statistics. itemtraining_dataThe rows used to fit the normative model. itemplotsA named list of ggplot objects when codereturn_plots = TRUE. itemsettingsA list of preprocessing and modeling settings used.

**See also:** None documented.

## `CreatePathwayPlot_KT`

**Purpose:** Plot the kynurenine-tryptophan pathway

**Canonical usage**
```r
PlotPathway_KT(
  results_table,
  title = "",
  value_type = "auto",
  metabolite_mapping = NULL,
  use_fdr = FALSE
)

CreatePathwayPlot_KT(...)
```

**Description:** Creates a pathway diagram for the kynurenine-tryptophan metabolic pathway with color-coded fold changes or correlations and significance indicators. codeCreatePathwayPlot_KT() has been superseded by codePlotPathway_KT(). It remains available as a backwards-compatible alias during the pathway plot's planned transition to a metabolomics-focused package.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `PlotPathway_KT`

**Arguments**
- `results_table`: Data frame with columns: Metabolite, p_value, p_adj, and either "% Change" or "correlation"
- `title`: Character string for plot title
- `value_type`: Character string: "auto", "fold_change", or "correlation"
- `metabolite_mapping`: Named character vector mapping results table names to standard names. For example: c("N'-Formylkynurenine" = "N-Formylkynurenine", "Quinolinic Acid(log10)" = "Quinolinic Acid")
- `use_fdr`: Logical: if TRUE uses FDR-adjusted p-values (p_adj) for significance, if FALSE uses raw p-values. Default is FALSE.
- `...`: Arguments passed to codelink[=PlotPathway_KT]PlotPathway_KT().

**Returns:** A ggplot2 object

**See also:** None documented.

## `CreatePCAObject`

**Purpose:** Create a reusable PCA object and visualizations

**Canonical usage**
```r
CreatePCAObject(
  data,
  VarsToReduce,
  VariableCategories = NULL,
  Relabel = TRUE,
  minThresh = 0.85,
  scale = TRUE,
  center = TRUE,
  Ordinal = FALSE,
  numComponents = NULL,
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
  SuppressWarnings = FALSE,
  seed = 23492L
)

CreatePCATable(...)
```

**Description:** Perform principal component analysis (PCA) on specified variables and return reusable PCA results, scores, loading tables, combined data, and plots. codeCreatePCATable() has been superseded by codeCreatePCAObject(). It remains available as a backwards-compatible alias and returns the same reusable PCA object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreatePCATable`

**Arguments**
- `data`: A data frame containing the variables for PCA.
- `VarsToReduce`: Character vector of raw variable names to include in PCA.
- `VariableCategories`: Optional vector used to color variables in the lollipop loading plot. If supplied, it should be the same length and order as codeVarsToReduce.
- `Relabel`: Logical. If codeTRUE, variable labels are used in output tables and plots when available. If codeFALSE, raw variable names are used. Default is codeTRUE.
- `minThresh`: Numeric threshold for cumulative variance used to select the number of components when codenumComponents = NULL. Default is code0.85.
- `scale`: Logical. If codeTRUE, variables are scaled by their standard deviation before PCA. Default is codeTRUE.
- `center`: Logical. If codeTRUE, variables are centered before PCA. Default is codeTRUE.
- `Ordinal`: Logical. Placeholder retained for backward compatibility. Currently not used inside this function.
- `numComponents`: Optional integer number of components to retain. If codeNULL, the number is selected using codeminThresh.
- `Mode`: Character. Either code"classic" or code"omics". code"classic" preserves the original codepsych::principal() behavior. code"omics" uses capped PCA logic for higher-dimensional data.
- `backend`: Character. PCA backend to use. Options are code"psych", code"prcomp", and code"irlba". Default is code"psych" for compatibility.
- `rotate`: Character. Rotation method. Options are code"varimax" and code"none". Default is code"varimax".
- `maxComponents`: Integer. Maximum number of final components to retain in code"omics" mode when codenumComponents = NULL. Default is code20.
- `maxScreeComponents`: Integer. Maximum number of components used to estimate and plot the scree curve in code"omics" mode. Default is code20.
- `VarianceFilter`: Optional numeric value for variance filtering before PCA in code"omics" mode. If codeVarianceFilterMethod = "top_n", keeps the top codeVarianceFilter most variable variables. If codeVarianceFilterMethod = "variance_quantile", keeps variables with variance at or above the specified quantile.
- `VarianceFilterMethod`: Character. Either code"top_n" or code"variance_quantile". Default is code"top_n".
- `MissingnessWarningThreshold`: Numeric threshold for warning about variable-level missingness. Default is code0.20.
- `ParticipantMissingnessWarningThreshold`: Numeric threshold for warning about participant-level missingness. Default is code0.20.
- `MissingDataStrategy`: Character. Missing-data handling strategy. Options are code"complete_cases", code"impute", and code"stop". Default is code"complete_cases", which fits PCA only on rows complete across the final PCA variables and returns codeNA PCA scores for incomplete rows.
- `ImputeMethod`: Character. Missing-data imputation method used only when codeMissingDataStrategy = "impute". Options are code"missRanger" and code"median". Default is code"missRanger".
- `MaxMissingForImputation`: Numeric value between 0 and 1. When codeMissingDataStrategy = "impute", rows with missingness greater than this value across the final PCA variables are excluded from PCA scoring and receive codeNA component scores. Default is code0.20, meaning rows can be imputed if at least 80 percent of PCA variables are observed.
- `ImputeRowsWithAllMissing`: Logical. If codeFALSE, rows with 100 percent missingness across PCA variables are not imputed even if codeMaxMissingForImputation = 1. Default is codeFALSE.
- `SuppressWarnings`: Logical. If codeTRUE, suppresses PCA-specific warning messages from this function. Default is codeFALSE.
- `imputeMethod`: strongDeprecated (since 19.15.0). Use codeImputeMethod instead. If supplied, it sets codeImputeMethod and uses codeMissingDataStrategy = "impute" unless codeMissingDataStrategy was explicitly set.
- `seed`: Random seed for imputation, default 23492L.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreatePCAObject]CreatePCAObject().

**Returns:** A list with the following elements: describe itemp_screeA ggplot scree and cumulative variance plot. itempcaresultsThe PCA result object. In code"classic" mode this is a codepsych::principal() result after codepsych::fa.sort(). In code"omics" mode with code"prcomp" or code"irlba", this is a harmonized list containing loadings, scores, scoring weights (matching ProjectPCA), variance information, backend, mode, and rotation. itemLoadingTableA data frame of component loadings with raw variable names, labels, and duplicate-safe plot labels. itemScoresA data frame of component scores aligned to the original row order of codeData. Rows not used for PCA scoring receive codeNA scores. itemCombinedDataThe original input data with component scores appended. itemLollipopA ggplot lollipop loading plot. itemScaleParamsA list containing centering and scaling parameters. itemVarsUsedCharacter vector of variables actually used in PCA after preprocessing. itemVarianceTableA variance table used for optional omics variance filtering, or codeNULL. itemPreprocessingA list documenting variables dropped during preprocessing, missingness summaries, rows used for PCA, rows excluded from PCA, and rows imputed. itemModeThe PCA mode used. itemBackendThe PCA backend used. itemCenterLogical flag indicating whether centering was used. itemScaleLogical flag indicating whether scaling was used.

**See also:** None documented.

## `CreatePCATable`

**Purpose:** Create a reusable PCA object and visualizations

**Canonical usage**
```r
CreatePCAObject(
  data,
  VarsToReduce,
  VariableCategories = NULL,
  Relabel = TRUE,
  minThresh = 0.85,
  scale = TRUE,
  center = TRUE,
  Ordinal = FALSE,
  numComponents = NULL,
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
  SuppressWarnings = FALSE,
  seed = 23492L
)

CreatePCATable(...)
```

**Description:** Perform principal component analysis (PCA) on specified variables and return reusable PCA results, scores, loading tables, combined data, and plots. codeCreatePCATable() has been superseded by codeCreatePCAObject(). It remains available as a backwards-compatible alias and returns the same reusable PCA object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreatePCAObject`

**Arguments**
- `data`: A data frame containing the variables for PCA.
- `VarsToReduce`: Character vector of raw variable names to include in PCA.
- `VariableCategories`: Optional vector used to color variables in the lollipop loading plot. If supplied, it should be the same length and order as codeVarsToReduce.
- `Relabel`: Logical. If codeTRUE, variable labels are used in output tables and plots when available. If codeFALSE, raw variable names are used. Default is codeTRUE.
- `minThresh`: Numeric threshold for cumulative variance used to select the number of components when codenumComponents = NULL. Default is code0.85.
- `scale`: Logical. If codeTRUE, variables are scaled by their standard deviation before PCA. Default is codeTRUE.
- `center`: Logical. If codeTRUE, variables are centered before PCA. Default is codeTRUE.
- `Ordinal`: Logical. Placeholder retained for backward compatibility. Currently not used inside this function.
- `numComponents`: Optional integer number of components to retain. If codeNULL, the number is selected using codeminThresh.
- `Mode`: Character. Either code"classic" or code"omics". code"classic" preserves the original codepsych::principal() behavior. code"omics" uses capped PCA logic for higher-dimensional data.
- `backend`: Character. PCA backend to use. Options are code"psych", code"prcomp", and code"irlba". Default is code"psych" for compatibility.
- `rotate`: Character. Rotation method. Options are code"varimax" and code"none". Default is code"varimax".
- `maxComponents`: Integer. Maximum number of final components to retain in code"omics" mode when codenumComponents = NULL. Default is code20.
- `maxScreeComponents`: Integer. Maximum number of components used to estimate and plot the scree curve in code"omics" mode. Default is code20.
- `VarianceFilter`: Optional numeric value for variance filtering before PCA in code"omics" mode. If codeVarianceFilterMethod = "top_n", keeps the top codeVarianceFilter most variable variables. If codeVarianceFilterMethod = "variance_quantile", keeps variables with variance at or above the specified quantile.
- `VarianceFilterMethod`: Character. Either code"top_n" or code"variance_quantile". Default is code"top_n".
- `MissingnessWarningThreshold`: Numeric threshold for warning about variable-level missingness. Default is code0.20.
- `ParticipantMissingnessWarningThreshold`: Numeric threshold for warning about participant-level missingness. Default is code0.20.
- `MissingDataStrategy`: Character. Missing-data handling strategy. Options are code"complete_cases", code"impute", and code"stop". Default is code"complete_cases", which fits PCA only on rows complete across the final PCA variables and returns codeNA PCA scores for incomplete rows.
- `ImputeMethod`: Character. Missing-data imputation method used only when codeMissingDataStrategy = "impute". Options are code"missRanger" and code"median". Default is code"missRanger".
- `MaxMissingForImputation`: Numeric value between 0 and 1. When codeMissingDataStrategy = "impute", rows with missingness greater than this value across the final PCA variables are excluded from PCA scoring and receive codeNA component scores. Default is code0.20, meaning rows can be imputed if at least 80 percent of PCA variables are observed.
- `ImputeRowsWithAllMissing`: Logical. If codeFALSE, rows with 100 percent missingness across PCA variables are not imputed even if codeMaxMissingForImputation = 1. Default is codeFALSE.
- `SuppressWarnings`: Logical. If codeTRUE, suppresses PCA-specific warning messages from this function. Default is codeFALSE.
- `imputeMethod`: strongDeprecated (since 19.15.0). Use codeImputeMethod instead. If supplied, it sets codeImputeMethod and uses codeMissingDataStrategy = "impute" unless codeMissingDataStrategy was explicitly set.
- `seed`: Random seed for imputation, default 23492L.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreatePCAObject]CreatePCAObject().

**Returns:** A list with the following elements: describe itemp_screeA ggplot scree and cumulative variance plot. itempcaresultsThe PCA result object. In code"classic" mode this is a codepsych::principal() result after codepsych::fa.sort(). In code"omics" mode with code"prcomp" or code"irlba", this is a harmonized list containing loadings, scores, scoring weights (matching ProjectPCA), variance information, backend, mode, and rotation. itemLoadingTableA data frame of component loadings with raw variable names, labels, and duplicate-safe plot labels. itemScoresA data frame of component scores aligned to the original row order of codeData. Rows not used for PCA scoring receive codeNA scores. itemCombinedDataThe original input data with component scores appended. itemLollipopA ggplot lollipop loading plot. itemScaleParamsA list containing centering and scaling parameters. itemVarsUsedCharacter vector of variables actually used in PCA after preprocessing. itemVarianceTableA variance table used for optional omics variance filtering, or codeNULL. itemPreprocessingA list documenting variables dropped during preprocessing, missingness summaries, rows used for PCA, rows excluded from PCA, and rows imputed. itemModeThe PCA mode used. itemBackendThe PCA backend used. itemCenterLogical flag indicating whether centering was used. itemScaleLogical flag indicating whether scaling was used.

**See also:** None documented.

## `CreateProjectFolders`

**Purpose:** Create Project Folder Structure

**Canonical usage**
```r
CreateProjectFolders(base_path = ".")
```

**Description:** This function creates a project folder structure with the following directories: itemize item Data/ itemize item Raw/ item Clean/ item Scripts/ item Reports/

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `base_path`: A character string specifying the base directory where the folders should be created. Defaults to the current working directory.

**Returns:** A message indicating that the project structure has been created successfully.

**See also:** None documented.

## `CreateRCIObject`

**Purpose:** Create a Reliable Change Index (RCI) object

**Canonical usage**
```r
CreateRCIObject(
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
  Relabel = TRUE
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
- `Relabel`: Logical; use variable labels when available. #' subsectionInterpretation guide egression-based RCI values are interpreted similarly to z-scores.tabularll RCI cutoff tab Approximate confidence interval cr +/-0.50 tab ~38% cr +/-1.00 tab ~68% cr +/-1.645 tab ~90% cr +/-1.96 tab ~95% cr +/-2.58 tab ~99% cr Traditional Jacobson-Truax RCI thresholds typically use +/-1.96, corresponding to approximately 95% confidence.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `ID`: strongDeprecated (since 19.15.0). Use codeid_var instead.

**Returns:** A SciDataReportR_RCI object.

**See also:** None documented.

## `CreateSOMClusterModel`

**Purpose:** SOM + latent profile clustering pipeline (with AHP and distance baselines)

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

Pipeline_SOM_MClust(...)

Pipeline_SOMClust(...)

CreateSOMClusterModel(...)
```

**Description:** End-to-end pipeline to: itemize item Standardize variables using SciDataReportR::CreateZScoreObject() or a supplied Z-score object. item Fit a Self-Organizing Map (SOM; kohonen) on complete cases. item Generate aweSOM visualizations (Circular, Line, Cloud) with optional relabeling using variable labels from the original data frame. item Cluster the SOM node prototypes (each node's representative profile) with Gaussian mixtures (tidyLPA's mclust backend). item In codemethod = "exploratory", fit a grid of models and select a recommended solution with a composite index: AHP-weighted z-scores of AIC, BIC, entropy and, when stability is run, reproducibility. item In codemethod = "finalize", fit a user-specified model and number of profiles. item Map node-level clusters and posterior probabilities back to individuals. item Store training variable summaries used later to quantify whether projected cohorts fall outside the original training range. This supports a train once, project many clinical phenotyping workflow: learn phenotype structure in a training cohort, then project new cohorts into the fixed phenotype space without reclustering. Ideal use: correlated continuous clinical or biomarker measures where a topology-preserving map is clinically informative before model-based profiles. Missing data: itemize item SOM and clustering are fit only on rows with complete Z-scores. item The returned codeDataWithClusters has exactly the original rows and columns plus canonical-cluster and hard/soft confidence columns; rows not used in SOM/LPA get NA for every assignment diagnostic. item The returned codeDataWithClusters is also full length, preserving one row per input row with NA posterior probabilities for rows excluded from SOM/LPA. Z-score behavior: itemize item codeZScoreType = "Center and Scale"/"Center Only"/"Scale Only" computes Z-scores from codedf via codeCreateZScoreObject(). item codeZScoreType = "ZScoreObj" projects Z-scores using an external codeZScoreObj via codeProjectZScore(). item codeZScoreType = "PreZScored" uses existing Z-score columns in codedf as-is and does not re-zscore. Readable SOM + Mclust workflow wrapper for codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(). Compatibility wrapper for codelink[=Pipeline_SOM_MClust]Pipeline_SOM_MClust(). Deprecated alias for codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateClusterModel_SOM_MClust`, `Pipeline_SOM_MClust`, `Pipeline_SOMClust`

**Arguments**
- `data`: Data frame containing the variables to be used in SOM and clustering.
- `variables`: Optional character vector of variable names. If NULL, numeric variables are auto-detected using codeSciDataReportR::getNumVars(df, Ordinal = FALSE). In codeZScoreType = "PreZScored", this can also be NULL if you supply codeZScoreVars or if Z-score columns can be auto-detected by prefix.
- `method`: One of code"exploratory" (default) or code"finalize". In code"exploratory", a grid of models is fit and AHP chooses the recommended solution. In code"finalize", the user must specify codefinal_k and codefinal_model.
- `k_range`: Integer vector of numbers of clusters/profiles to consider in exploratory mode. Default code2:10.
- `models`: Case-insensitive Mclust names (EEI, VVI, EEE, VVV) or IDs. Integer vector of model specifications for tidyLPA's mclust backend. Model 1 uses equal variance and zero covariance; model 2 uses varying variance and zero covariance; model 3 uses equal variance and equal covariance; and model 6 uses varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are cluster-specific. Supported values and the default are codec(1, 2, 3, 6). Models 4 and 5 require OpenMx and are intentionally unsupported.
- `final_k`: Integer; number of profiles for codemethod = "finalize".
- `final_model`: Case-insensitive Mclust name or integer ID. Integer; model specification for codemethod = "finalize" (should be one of codemodels).
- `ClusterVariableName`: Name of the cluster column in the output. Defaults to code"Cluster". If this column already exists in codedf, it is overwritten (with a message).
- `ZScoreType`: One of: itemize item code"Center and Scale" (default) item code"Center Only" item code"Scale Only" item code"ZScoreObj" (use an existing ZScore object) item code"PreZScored" (use existing Z-score columns in df as-is)
- `ZScoreObject`: Optional ZScoreObj (from codeCreateZScoreObject() or codeProjectZScore()) to use when codeZScoreType = "ZScoreObj".
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no codemap_from), the grid is chosen from the map alone by codelink[=ScreenSOMGrid]ScreenSOMGrid() before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in codeModelInfo_SOM$grid_screen; review it with codeplot() and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory codePipeline_SOM_MClust object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on codedata; pass codeZScoreType = "ZScoreObj" to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `som_topo`: SOM topology for codekohonen::somgrid(), default code"hexagonal".
- `som_neigh`: SOM neighbourhood function, default code"gaussian".
- `som_epochs`: Positive integer batch SOM training epochs, also used for grid screening and stability refits. Default 100.
- `node_weighting`: Whether SOM nodes enter the mixture with equal map-space weight (code"uniform", default) or their training participant occupancy (code"occupancy"). Occupancy weighting supports Models 1--3 only.
- `assignment`: Participant phenotype definition: code"hard" maps the Mclust class of the best-matching SOM node; code"soft" sums the Mclust node posterior probabilities across nearby SOM nodes and chooses the largest participant-level probability. Both outputs are always retained; the default code"soft" controls the canonical codeCluster.
- `soft_n_nodes`: Number of nearest SOM nodes used by soft projection. Their inverse-squared standardized-feature distances are normalized to proximity weights. Default code3.
- `soft_kernel`: Soft assignment kernel: inverse squared distance (default) or Gaussian. Inverse is fuzzy k-nearest neighbours over prototypes with fuzzifier 2 (Keller, Gray and Givens, 1985).
- `soft_bandwidth`: Positive Gaussian bandwidth. NULL uses the median training distance to the closest node, with 1 used for a zero median. The resolved bandwidth is stored in Specification$projection and reused by projection; refits resolve their own bandwidth.
- `boundary_margin_threshold`: Minimum difference between the largest and second-largest soft class probabilities before a participant is flagged as a boundary participant. Default code0.20.
- `boundary_entropy_threshold`: Maximum normalized soft-membership entropy before a participant is flagged as a boundary participant. Default code0.60. A flag is set if either boundary criterion is met.
- `cluster_order`: How finalized clusters are numbered: code"model" (default) keeps the mixture's own order, which matches earlier versions; code"size" renumbers them largest first (by map nodes) so numbering does not depend on the mixture's arbitrary component order. Mixture parameters in codeModelInfo_MClust keep the mixture's order; codeModelInfo_MClust$cluster_order maps one to the other.
- `Relabel`: Logical; if TRUE (default), aweSOM plots are relabeled using variable labels from the emphoriginal codedf (via Hmisc or sjlabelled when available) by stripping the Z-score prefix.
- `ZScorePrefix`: Character prefix used for Z-score columns when codeZScoreType = "PreZScored". Default code"Z_".
- `ZScoreVars`: Optional character vector of Z-score column names to use when codeZScoreType = "PreZScored". If NULL, the function attempts to infer them from codevariables or by detecting columns starting with codeZScorePrefix.
- `id_var`: Optional character scalar. If provided and present in codedf, this column is carried into codeDataWithClusters for convenience.
- `model_min_nodes_per_cluster`: Optional warning threshold for average SOM nodes per requested cluster. NULL (default) disables this check.
- `model_min_nodes_per_variable`: Positive eligibility threshold in SOM nodes per clustering variable (default 3). A candidate is ineligible when the map has fewer than this many nodes per variable entering the mixture, or fewer nodes than free mixture parameters (over-parameterized).
- `mixture_min_node_people`: Minimum number of training participants a SOM node must hold to enter the node-level mixture fit. Default code0 fits every node. Use code1 to leave empty nodes out, so unoccupied map regions do not count as observations in AIC/BIC. Nodes left out are classified afterwards by the fitted mixture model, so every node still carries a phenotype and posterior probabilities for projection.
- `min_cluster_prop`: Smallest-cluster share used only for Flag_SmallCluster (default 0.05). It never affects eligibility, AHP or recommendation. Five percent can still represent many people in a large sample.
- `criteria_weights`: Composite selection weights. NULL gives equal weights over AIC, BIC and Entropy, adding Reproducibility when stability runs. Accepted criteria are AIC, BIC, Entropy, Reproducibility, Posterior and Boundary. Posterior and Boundary are opt-in; Boundary favors fewer boundary people. Supply a named non-negative vector with positive total, or a square positive reciprocal pairwise matrix with matching criterion row/column names. The matrix's principal eigenvector supplies AHP weights; Saaty's consistency ratio warns above 0.10. Reproducibility requires positive stability_resamples.
- `crossfit_folds`: Balanced distance-calibration folds (default 5). Must be an integer from 2 through the complete training count. Only the returned model is calibrated; candidate, grid-screen and stability fits are excluded. Each fold refits a map with the same grid size, topology and epochs on the remaining people, initialized from those rows only. Held-out distances calibrate NoveltyP, training novelty ranks and no-shift ranges; held-out residuals supply the variable-drift reference. Preprocessing is fitted once on full training data and held fixed within folds. Grid size is not selected again and mixtures are not refitted. NoveltyP is a cross-fitted empirical novelty p-value (conformal-style): projected people use the final full-data map, unlike held-out references. Split-conformal finite-sample validity is not guaranteed; calibration is empirical. See codelink[=CheckNoveltyCalibration]CheckNoveltyCalibration().
- `stability_resamples`: Number of 90% participant subsample refits used to assess reproducibility for every successful exploratory candidate. Subsamples are drawn without replacement and reuse the reference model's resolved SOM grid dimensions and the reference SOM seed. Each refit maps the complete reference cohort before scoring participant assignments. Defaults to code0 (disabled); use code30 for an exploratory stability screen.
- `stability_type`: codesubsample (default), codeseed, or both. Seed refits retain every participant, vary SOM and mixture seeds from seed_stability, and keep the grid fixed. With both types, AHP reproducibility is the mean of their two mean ARIs (subsampling uses the primary retained fraction). Stability tables include StabilityType; cluster_recovery_summary holds per-cluster MeanJaccard by type. Only mean ARI is summarized.
- `stability_candidates`: Which candidates receive subsample stability: code"all" (default) or code"best_per_k", the highest-ranked candidate (by the composite index without reproducibility, eligible first) at each number of profiles, so stability can inform the choice of k across the whole range. Candidates without stability keep codeNA reproducibility and are not recommended.
- `stability_top_n`: Optional integer. When supplied, stability is estimated only for the top codestability_top_n candidates ranked by the composite index without reproducibility (eligible candidates first); the others keep codeNA stability and are not recommended. Use it to screen a large candidate grid, e.g. codestability_top_n = 5.
- `stability_fractions`: Shares retained in subsample stability refits, drawn without replacement (default 0.90 retains 90% and leaves out 10%). Used only when stability_resamples > 0 and subsample stability is requested; seed-only refits retain all complete people.
- `stability_progress`: Logical; if TRUE, print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative estimate based on CPU, refit count, and memory: the smaller of 50% physical RAM and 75% currently available RAM. Explicit values are retained up to the scheduler/CPU limit and warn if their estimated memory exceeds that budget. Each worker holds a refit in memory.
- `seed`: Integer root seed (default 23492L), saved only in Specification$seed. Derived SOM, mixture, cross-fit and stability seeds are stored only in Specification$seeds: seed, seed - 841100, seed + 2, and seed + 1, reduced modulo the largest R integer. map_from retains its saved SOM seed.
- `mixture_control`: Named list of engine overrides: mixture_progress = FALSE, mixture_em_itmax = 1000L, mixture_em_tol = 1e-05, mixture_weighted_starts = 10L, mixture_bootstrap_n = 0L, mixture_timeout_seconds = 120, mixture_drop_zero_sd = TRUE, mixture_zero_sd_tol = 1e-08, skip_model_after_n_failures = 2L, slow_fit_seconds = 120. Unknown or duplicate names error. NULL timeou disables it. mixture_weighted_starts is the number of seeded random starts for occupancy-weighted mixtures; the highest log-likelihood fit is kept. The resolved list is stored in Specification$mixture_control.
- `structure_control`: List controlling the marker-structure reference stored at finalize for codelink[=ProjectCluster]ProjectCluster()'s structure test and codelink[=CompareClusterStructure]CompareClusterStructure(): codeenabled (default codeTRUE), codemethod (code"spearman"), coden_splits (no-shift splits, 200), codeprobs (0.95) and codeseed. Stored in codeModelInfo_SOM$ProjectionReference$structure.
- `...`: Arguments passed to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Returns:** A list of class code"Pipeline_SOM_MClust" with components: itemize item codemethod, codevars_used, codeZScoreType, codeZScoreObject, codeZScoreVars, codeClusterVariableName item codeDataWithClusters: original codedf with canonical cluster, hard/soft assignment, soft membership, and boundary diagnostic columns appended item codeDataWithClusters$SOM_Distance_CrossFit: held-out Euclidean distances from independent fold maps. Incomplete rows remain NA. codeSOM_Distance_Training retains in-sample distances. ProjectionReference$selected_reference identifies the training default. ProjectionReference$crossfit contains folds and seed (calibration controls), distances (.row_id, fold, SOM_Distance_CrossFit), residuals (.row_id and Resid_* columns), variable_contribution (including median_sq_residual, the median squared residual per variable), and no_shift_benchmark (Fold, N, ReferenceN, DistanceShift, DistanceDistribution): descriptive fold-versus-remainder diagnostics only, not no-shift ranges. Projection computes size-matched bootstrap ranges without map-training uncertainty. item codeModelFit$boundary_summary: BoundaryReason, N and Share among complete participants. codeModelFit$boundary_threshold_grid gives Margin, Entropy and BoundaryPct for 15 threshold combinations. BoundaryPct is a 0-1 share, displayed as percent only. The original 15 rows and order are preserved; an absent model-threshold pair is appended once. Defaults 0.20 / 0.60 are review conventions, not estimates. item codeModelInfo_SOM$diagnostics: map_quality (one-row tibble of quantization error, variance captured, topographic error and sparse node counts/shares), u_matrix (NodeID and U), and border_alignment (border/interior mean U, difference and one-sided 999-permutation p-value, conditional on permutations with both border and interior nodes; ValidPermutations reports that count). item codeModelInfo_MClust$ahp_sensitivity: weight schemes, normalized weights, top candidate and rank of the current recommendation. codeBoundaryPct in the fit table is the share of complete boundary participants (0--1). item codefit_plot: the candidate review drawn by codelink[=PlotClusterFitReview]PlotClusterFitReview(): AIC, BIC, entropy and boundary % against k by model family, plus mean ARI across refits when stability is run and the BLRT p-value when bootstraps are requested. The recommendation remains in the table and ineligible candidates are marked. item codeModelInfo_SOM: list with codesom_model, codesom_codes, codesom_grid, codesom_grid_info, codegrid_screen (the codelink[=ScreenSOMGrid]ScreenSOMGrid() result when the grid was chosen automatically, otherwise NULL), codetraining_variable_summary, codeSOMFit (distance diagnostics, baselines, and per-cluster flags), codeplots (aweSOM plots) item codeModelInfo_MClust: list with codemixture_models, codefit_table, codeAHP information, and codediagnostics for LPA warnings, failures, runtimes, and preprocessing item codeStability: subsample replicate, cluster recovery, and summary tables when codestability_resamples > 0 item codeModelFit: list with codenode (one row per SOM node: its prototype, Mclust posterior probabilities codeNodeProb_*, codeCluster, codeNodeN training participants, and codeFlag_BorderNode, TRUE when a neighbouring node on the map belongs to another cluster), and probability plots. Person-level mapping and probabilities are in DataWithClusters. codelink[=PlotSOMMap]PlotSOMMap() draws the node table on the map.

**See also:** None documented.

## `CreateStatisticsTable`

**Purpose:** Create Statistics Table

**Canonical usage**
```r
CreateStatisticsTable(
  data,
  TargetVar,
  alternative = c("two.sided", "greater", "less"),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Generate a table of statistics including means, standard deviations, counts, and p-values.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the variables of interest.
- `TargetVar`: The target variable for which statistics will be calculated.
- `alternative`: Hypothesis alternative for two-group tests. code"greater" tests whether the second target-factor level is greater than the first.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A formatted HTML table displaying statistics.

**See also:** None documented.

## `CreateSummaryTable`

**Purpose:** Create Summary Table

**Canonical usage**
```r
CreateSummaryTable(
  data,
  variables = NULL,
  digits = 2,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  ScrollBoxHeight = "700px",
  Output = c("html", "data"),
  SkewnessThreshold = 10,
  KurtosisThreshold = 10,
  MissingThreshold = 70
)
```

**Description:** Generate a descriptive summary table for specified variables in a dataset.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataset containing the variables of interest.
- `variables`: A character vector specifying the variables for which summary statistics will be calculated.
- `digits`: Number of decimal places to round the summary statistics.
- `Relabel`: Logical, indicating whether to use variable labels as column headers.
- `Ordinal`: Deprecated logical compatibility option; use codeTreatOrdinalAs instead.
- `TreatOrdinalAs`: How ordinal variables are handled. This numeric descriptive table accepts code"Continuous" or code"Exclude".
- `ScrollBoxHeight`: Height of the scroll box for displaying the table.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `numdecimals`: strongDeprecated (since 19.15.0). Use codedigits instead.
- `Output`: Return a formatted HTML table (code"html") or a plain data frame (code"data").
- `SkewnessThreshold, KurtosisThreshold`: Absolute values above these thresholds are flagged. Kurtosis is excess kurtosis from codesummarytools::descr(), with 0 as the normal reference.
- `MissingThreshold`: Valid percentages below this value are flagged.

**Returns:** A formatted HTML table, or a base data frame with one row per variable, rounded statistics, display labels, and logical diagnostic flags.

**See also:** None documented.

## `CreateTSNEObj`

**Purpose:** Fit UMAP or t-SNE to a wide feature matrix

**Canonical usage**
```r
CreateUMAPObj(
  data,
  VarsToReduce,
  n_neighbors = 15L,
  min_dist = 0.1,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop")
)

CreateTSNEObj(
  data,
  VarsToReduce,
  perplexity = NULL,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop")
)
```

**Description:** Only the selected measurements determine inclusion. Excluded rows retain missing coordinates. Use codelink[=ProjectUMAP]ProjectUMAP() only with a fitted UMAP model. For persistent UMAP models follow uwot's save_uwot/load_uwot instructions. t-SNE is exploratory and does not provide independent projection.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `CreateUMAPObj`

**Arguments**
- `data`: Wide data frame.
- `VarsToReduce`: Numeric feature names.
- `n_neighbors, min_dist`: UMAP neighborhood size and minimum distance.
- `scale`: Standardize measurements before fitting.
- `seed`: Integer random seed.
- `MissingDataStrategy`: Exclude incomplete measurements or stop.
- `perplexity`: t-SNE perplexity. Defaults to at most 30, adapted to sample size.

**Returns:** Scores, CombinedData, Plot, Model, VarsUsed, ScaleParams and Preprocessing.

**See also:** None documented.

## `CreateUMAPObj`

**Purpose:** Fit UMAP or t-SNE to a wide feature matrix

**Canonical usage**
```r
CreateUMAPObj(
  data,
  VarsToReduce,
  n_neighbors = 15L,
  min_dist = 0.1,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop")
)

CreateTSNEObj(
  data,
  VarsToReduce,
  perplexity = NULL,
  scale = TRUE,
  seed = 1L,
  MissingDataStrategy = c("complete_cases", "stop")
)
```

**Description:** Only the selected measurements determine inclusion. Excluded rows retain missing coordinates. Use codelink[=ProjectUMAP]ProjectUMAP() only with a fitted UMAP model. For persistent UMAP models follow uwot's save_uwot/load_uwot instructions. t-SNE is exploratory and does not provide independent projection.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `CreateTSNEObj`

**Arguments**
- `data`: Wide data frame.
- `VarsToReduce`: Numeric feature names.
- `n_neighbors, min_dist`: UMAP neighborhood size and minimum distance.
- `scale`: Standardize measurements before fitting.
- `seed`: Integer random seed.
- `MissingDataStrategy`: Exclude incomplete measurements or stop.
- `perplexity`: t-SNE perplexity. Defaults to at most 30, adapted to sample size.

**Returns:** Scores, CombinedData, Plot, Model, VarsUsed, ScaleParams and Preprocessing.

**See also:** None documented.

## `CreateVariableTypesTemplate`

**Purpose:** Create a Template for Variable Types

**Canonical usage**
```r
CreateVariableTypesTemplate(
  data,
  CSVFileName = NULL,
  GuessCategorical = TRUE
)
```

**Description:** Generates the variable-types table for a data frame, already in the format codelink[=RevalueData]RevalueData() expects: one row per column, with the variable's name, its label, a guessed type, and empty columns waiting to be filled in. Optionally writes it straight to CSV or Excel.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables to be summarized.
- `CSVFileName`: A string specifying the output path. Filenames ending in code.xlsx (case-insensitive) are saved as Excel workbooks using the optional codeopenxlsx package; other filenames are saved as CSV. If NULL (the default), no file is created.
- `GuessCategorical`: A logical variable specifying if the function should guess what variables are categorical based on having <= 5 unique values
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A data frame with the following columns: describe itemVariableThe names of the variables in the input data frame. itemLabelThe labels of the variables, if available; otherwise, the variable names. itemTypeThe data types of the variables, converted to more user-friendly descriptions. itemCategoryA placeholder column for categorizing variables (default is NA). itemRecodeA placeholder column for recoding information (default is NA). itemCodeA placeholder column for code information (default is NA). itemNotesA placeholder column for any additional notes (default is an empty string). itemExcludeA placeholder column for exclusion flags (default is NA).

**See also:** codelink[=RevalueData]RevalueData() to apply an edited template, codelink[=UpdateDataDictionary]UpdateDataDictionary() to add rows for new variables without losing existing edits, and codelink[=FormattedDataDictionary]FormattedDataDictionary() to render the finished codebook.

## `CreateWGCNAObj`

**Purpose:** Build a weighted feature correlation network

**Canonical usage**
```r
CreateWGCNAObj(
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
  SubmoduleMinProportion = NULL
)

BuildFeatureWGCNA(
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
  SubmoduleMinProportion = NULL
)
```

**Description:** Build a weighted feature correlation network

**Deprecation status:** Current documented interface.

**Related exported aliases:** `BuildFeatureWGCNA`

**Arguments**
- `data`: A data frame with samples in rows and features in columns.
- `variables`: Explicit feature columns to include.
- `sample_id`: Optional unique sample-ID column retained for trait joins.
- `network_type`: One of code"signed", code"unsigned", or code"signed_hybrid".
- `soft_power`: Optional soft-thresholding power.
- `sft_rsq`: Target scale-free topology fit for automatic power selection.
- `min_module_size`: Minimum dynamic-tree-cut module size.
- `deep_split`: Dynamic tree-cut sensitivity from 0 through 4.
- `merge_cut_height`: Eigengene dissimilarity for module merging when coden_modules = NULL.
- `keep_tom`: Store the topological-overlap matrix.
- `seed`: Optional random seed.
- `n_modules`: Optional positive whole number of non-grey modules to return. codeNULL retains height-based merging. Otherwise, the dynamic tree cut runs first, then its non-grey eigengenes are clustered using Pearson dissimilarity (code1 - cor) and average linkage and cut into coden_modules groups. Grey remains unassigned and is not counted. If too few modules are detected, raise codedeep_split or lower codemin_module_size. Final groups use the standard WGCNA colors in decreasing size order (largest turquoise, second blue), with ties ordered by their alphabetically first original module color. codemerge_cut_height is ignored for this merging procedure.
- `AssessResolution, ResolutionSettings`: Compare dynamic cuts on the same participants. Supply rows of soft_power, min_module_size, deep_split and merge_cut_height. Omitted columns inherit primary values. ARI includes grey. No fixed module count is imposed on alternatives.
- `AnalyzeSubmodules, SubmoduleSelection`: Recompute topology within largest or named non-grey modules at the original power. Keep splits only with two or more assigned children.
- `SubmoduleMinSize, SubmoduleMinProportion`: Optional parent thresholds replacing largest selection.

**Returns:** A codefeature_wgcna_obj with module assignments, eigengenes, diagnostics, hub statistics, and the matrix used for fitting. codeparams$n_modules stores the requested count (or codeNULL), and coden_modules stores the final non-grey module count. Eigengenes and memberships reflect the final assignments. Plots contains SoftThreshold, Dendrogram, ModuleSummary, TOMHeatmap and Network. The heatmap shows up to 200 features ranked by absolute membership in tree order. The network shows up to 40 top features and their strongest positive TOM edges. Plotting limits do not change fitting. The full TOM is retained only on request. BuildFeatureWGCNA is a compatibility alias.

**See also:** None documented.

## `CreateZScoreObject`

**Purpose:** Calculate Z-scores (or standardized scores) and return data + parameters

**Canonical usage**
```r
CreateZScoreObject(
  data,
  variables = NULL,
  names_prefix = "Z_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE
)

CalcZScore(...)
```

**Description:** Standardizes each variable to a common scale and, critically, returns the constants used to do it so the identical transformation can be replayed on other data later. codeCalcZScore() has been superseded by codeCreateZScoreObject(). It remains available as a backwards-compatible alias and returns the same reusable Z-score object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CalcZScore`

**Arguments**
- `data`: Data frame with variables to standardize.
- `variables`: Character vector of variable names. If NULL, uses SciDataReportR::getNumVars(df).
- `names_prefix`: Prefix to prepend to variable names (default "Z_").
- `RetainLabels`: Logical; if TRUE and Hmisc is available, copy labels.
- `RenameLabels`: Logical; if TRUE, apply the same prefix to labels.
- `center`: Logical; if TRUE, subtract the mean.
- `scale`: Logical; if TRUE, divide by the SD.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=CreateZScoreObject]CreateZScoreObject().

**Returns:** An object of class "ZScoreObj", a list with: itemize item ZScores: data frame of standardized variables only item DataWithZ: original df + standardized variables item Parameters: data frame with Variable, N, Mean, SD item Center: logical flag used item Scale: logical flag used

**See also:** codelink[=ProjectZScore]ProjectZScore() to apply stored parameters to new data, and codelink[=CreateNormativeTScoreModel]CreateNormativeTScoreModel() when the reference values should also be adjusted for covariates such as age or education.

## `CreateZScorePlot`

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
  TreatOrdinalAs = "Continuous",
  Parametric = TRUE,
  alternative = c("two.sided", "greater", "less"),
  SigP_YCoord = 1.5,
  SigFDR_YCoord = 1.6,
  Pthresh = 0.05,
  PVar = "PValue"
)

CreateZScorePlot(...)
```

**Description:** This function generates a Z-score plot to compare multiple variables across different groups. It offers options for parametric or non-parametric tests, ordinal treatment, and custom labeling. Significant p-values and FDR-adjusted p-values are highlighted on the plot. codeCreateZScorePlot() has been superseded by codePlotZScore(). It remains available as a backwards-compatible alias and returns the same scientific visualization.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `PlotZScore`

**Arguments**
- `data`: A dataframe containing the data to be analyzed.
- `TargetVar`: A string specifying the column name of the grouping variable.
- `variables`: A vector of strings specifying the column names of the variables to be analyzed.
- `VariableCategories`: An optional vector categorizing the variables.
- `Relabel`: Logical; if TRUE, variables will be relabeled using their labels from the dataframe.
- `sort`: Logical; if TRUE, variables will be sorted by category and p-value.
- `RemoveXAxisLabels`: Logical; if TRUE, X-axis labels will be removed.
- `Ordinal`: strongDeprecated (since 20.20.0). Use codeTreatOrdinalAs instead.
- `TreatOrdinalAs`: How ordinal variables are handled. This numeric plot accepts code"Continuous" or code"Exclude".
- `Parametric`: Logical; if TRUE, parametric tests (t-test/ANOVA) will be used; otherwise, non-parametric tests (Wilcoxon/Kruskal-Wallis) will be used.
- `alternative`: Hypothesis alternative for two-group tests. code"greater" tests whether the second group factor level is greater than the first.
- `SigP_YCoord`: Numeric; the y-coordinate for marking significant p-values.
- `SigFDR_YCoord`: Numeric; the y-coordinate for marking significant FDR-adjusted p-values.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.
- `...`: Arguments passed to codelink[=PlotZScore]PlotZScore().

**Returns:** A ggplot object representing the Z-score plot.

**See also:** None documented.

## `DefaultClusterBenchmarkCandidates`

**Purpose:** Construct default common-method benchmark candidates

**Canonical usage**
```r
DefaultClusterBenchmarkCandidates()
```

**Description:** Construct default common-method benchmark candidates

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- None documented.

**Returns:** A candidate specification tibble for codeCompareClusterMethodStability().

**See also:** None documented.

## `DeriveFreesurferVolumes`

**Purpose:** Derive Freesurfer bilateral measures and optional ICV-adjusted ratios

**Canonical usage**
```r
DeriveFreesurferVolumes(
  data,
  icv_var = NULL,
  derive_icv_ratios = TRUE,
  bilateral_method = c("sum", "mean"),
  verbose = TRUE
)
```

**Description:** Automatically derives bilateral Freesurfer measures from ASEG and DKT outputs, using either sums or means, and can create intracranial-volume-adjusted ratios.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing Freesurfer ASEG and/or DKT variables.
- `icv_var`: Optional single character string naming the intracranial volume column to use for ratios. When codeNULL and ratios are requested, codeEstimatedTotalIntraCranialVol or codeeTIV is detected automatically.
- `derive_icv_ratios`: Logical. If codeTRUE, derive ICV-adjusted ratios. Default is codeTRUE.
- `bilateral_method`: Character string specifying whether matched left/right measures are combined using a code"sum" or code"mean". Default is code"sum". Output names retain the verb_total suffix for compatibility.
- `verbose`: Logical. If codeTRUE, prints a short summary of derived variables. Default is codeTRUE.

**Returns:** A data frame containing only newly derived variables, with the same number of rows as codedata. A derivation log is stored in the attribute code"Freesurfer_derivation_log".

**See also:** None documented.

## `DetectDataAnomalies`

**Purpose:** Detect unusual combinations of recorded values

**Canonical usage**
```r
DetectDataAnomalies(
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
  flag_percentile = 0.99
)
```

**Description:** Screen explicitly selected variables without changing the input data. Flags are review candidates, not proof of entry errors. Attached variable labels (for example from codelink[=RevalueData]RevalueData()) are used for display.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with uniquely named columns.
- `variables`: Unique character vector of model input columns. NULL (default) selects all supported columns except supplied ID and strata columns, reporting unsupported columns in Diagnostics. Names that codedata does not carry are skipped with a warning and recorded in an codeabsent_columns diagnostic, so a stale entry in a long selection does not cost the run; codeid_var, codetime_var and codestratify_by must exist, since a missing one would change what every finding means. RevalueData() is not required; absent codebook labels fall back to column names. Numeric codes remain numeric; explicitly recode categorical variables before detection.
- `id_var`: Optional participant ID column name; retained for review and automatically excluded from model variables even if selected.
- `stratify_by`: Optional character vector defining independent fits and ranks.
- `methods`: Subset of codeconditional, codeisolation, codelocal, codedistance, codecellwise, codedates. Dates screening needs no optional backend package.
- `thresholds`: Named numeric cutoffs on native scores. Scores at least the cutoff are flagged. Without cutoffs score-only flags are codeNA. Conditional and date flags are native and cannot be overridden. Cellwise cutoffs use absolute residuals.
- `method_args`: Named lists of backend settings keyed by method. Only explicit backend formals are accepted, excluding wrapper-controlled data, seeds, output formats, weights, and input transformations. For cellwise supply DDC settings directly (not nested inside codeDDCpars). Dates accepts codemin_observations = 20, codeiqr_multiplier = 3, codemajority_fraction = 0.95.
- `Relabel`: Use attached labels; record missing labels and fall back to names.
- `seed`: Non-negative integer seed; the caller's RNG state is restored.
- `date_pairs`: NULL examines all unique pairs of selected date columns. Alternatively supply a two-column character matrix. Pair direction is always second minus first in selected-variable order, even if a supplied pair is reversed. Self-pairs and duplicate unordered pairs error. A zero-row, two-column matrix disables pair checks. More than 100 automatic pairs warns.
- `explain_isolation`: Automatically screen columns for selected isolation records? Default TRUE; FALSE skips this cost. Requires optional digest.
- `explanation_args`: Named list. Shared settings: method = "sensitivity" (or "shap"), top_n = 10 per stratum, rows = NULL (unique original row references override top_n), background_n = 50. Fast sensitivity settings: replacements = 3 reference rows, batch_size = 64 features (automatically reduced to bound wide input batches). SHAP-only settings: nsim = 64, repeats = 3; requires optional fastshap >= 0.1.1. All counts are positive integers; nsim and background_n must be >= 2. Every actual model input is screened. No model is refit or saved; computation is serial and reproducible.
- `codebook`: Optional dataframe with exact raw names in Variable and optional Label and Category columns. Nonblank explicit labels override attached labels; categories default to Uncategorized. Explicit Type = clock/duration plus TimeUnit/TimeFormat control temporal modeling copies; other Type values do not trigger recoding or conversion. Original inputs remain unchanged. Identical duplicate entries collapse; conflicting duplicates error. Missing/unmatched metadata and unused entries are diagnosed. Resolved metadata is retained in Metadata$VariableMetadata, outside detection and explanation fingerprints.
- `time_types`: Optional named clock/duration overrides, resolved before codebook declarations then attached scidr_type attributes. Plain difftime defaults to duration; unclassified hms requires a declaration. Names must identify selected model columns. No temporal meaning is inferred from names.
- `time_units`: Named input units for untyped numeric temporal columns: secs, mins, hours, days or weeks (usual aliases accepted). Typed difftime/hms objects use their own physical unit attributes.
- `time_formats`: Named HMS, HM or MS parsing formats for text. Clock values support HMS/HM; durations support all three. See codelink[=RevalueData]RevalueData().
- `flag_percentile`: Default cutoff for score-only methods, as a fraction strictly between 0 and 1; default 0.99 flags the top 1 percent of scores within each method and stratum. Applied only where a method produced scores but no flags at all, so native conditional, date and cellwise flags and any explicit codethresholds entry always take precedence. Small strata can legitimately yield no flags. NULL leaves score-only methods unflagged, in which case ranks are the only ordering. A percentile cutoff is a review budget chosen for convenience, not an estimated error rate.

**Returns:** A codeDataAnomalyResult list with codeResults (one record per method), codeCellResults, codeIntervalResults, codeParticipantSummary, codeSummary, codeDiagnostics, codeReviewData, codeDateResults, codeMetadata, codeFeatureSensitivity, codeFeatureContributions, codeExplanationSummary, and codeExplanationMetadata. Larger scores are more unusual; ranks are within method and stratum. Unscored rows are not treated as normal.

**See also:** codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue(), codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies(); codevignette("data-anomalies") for the workflow. Other data anomalies: codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue(), codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies(), codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=PlotDataAnomalyTrajectories]PlotDataAnomalyTrajectories(), codelink[=SaveDataAnomalyExplorer]SaveDataAnomalyExplorer(), codelink[=SummarizeAnomalyDecisions]SummarizeAnomalyDecisions()

## `DetectLongitudinalAnomalies`

**Purpose:** Detect unusual longitudinal changes and trajectories

**Canonical usage**
```r
DetectLongitudinalAnomalies(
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
  flag_percentile = 0.99
)
```

**Description:** Screen long-format repeated observations using empirical change rates, leave-one-participant-out categorical transitions, or in-sample mixed-model residuals. These diagnostics do not establish that either endpoint is wrong.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with uniquely named columns.
- `variables`: Unique character vector of model input columns. NULL (default) selects all supported columns except supplied ID and strata columns, reporting unsupported columns in Diagnostics. Names that codedata does not carry are skipped with a warning and recorded in an codeabsent_columns diagnostic, so a stale entry in a long selection does not cost the run; codeid_var, codetime_var and codestratify_by must exist, since a missing one would change what every finding means. RevalueData() is not required; absent codebook labels fall back to column names. Numeric codes remain numeric; explicitly recode categorical variables before detection.
- `id_var`: Required participant identifier column name.
- `time_var`: Required numeric, Date, or POSIXct time column. Dates and timestamps are converted to elapsed days; numeric times keep their units.
- `stratify_by`: Optional character vector defining independent fits and ranks.
- `methods`: Subset of codechange, codetransition, and codetrajectory.
- `covariates`: Optional character vector of fixed-effect covariates for trajectory models. Time is included automatically.
- `thresholds`: Optional named cutoffs for change, trajectory, or transition scores. Values at least the cutoff are flagged; otherwise flags are codeNA.
- `method_args`: Named lists keyed by method. Change and transition have no tunable settings. Trajectory accepts codecontrol for codelink[nlme:lmeControl]nlme::lmeControl().
- `Relabel`: Use attached labels; record missing labels and fall back to names.
- `seed`: Non-negative integer seed; the caller's RNG state is restored.
- `codebook`: Optional labels/categories for presentation. Temporal modeling declarations apply to DetectDataAnomalies(), not this longitudinal detector. Circular longitudinal outcomes and clock-only ordering are not supported.
- `flag_percentile`: Default cutoff for score-only methods, as in codelink[=DetectDataAnomalies]DetectDataAnomalies(); default 0.99. NULL leaves change, trajectory and transition scores unflagged.

**Returns:** A codeDataAnomalyResult with the same components as codelink[=DetectDataAnomalies]DetectDataAnomalies(). codeIntervalResults links both original endpoint rows. codeCellResults contains trajectory fitted values and residuals.

**See also:** codelink[=DetectDataAnomalies]DetectDataAnomalies(), codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=PlotDataAnomalyTrajectories]PlotDataAnomalyTrajectories() Other data anomalies: codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue(), codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=DetectDataAnomalies]DetectDataAnomalies(), codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=PlotDataAnomalyTrajectories]PlotDataAnomalyTrajectories(), codelink[=SaveDataAnomalyExplorer]SaveDataAnomalyExplorer(), codelink[=SummarizeAnomalyDecisions]SummarizeAnomalyDecisions()

## `DiagnosticLikelihoodRatioTable`

**Purpose:** Calculate diagnostic likelihood ratios

**Canonical usage**
```r
DiagnosticLikelihoodRatioTable(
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
- `positive_level`: Optional outcome-positive level specification: codeNULL, one level for all outcomes, or a named vector keyed by outcome variable.
- `predictor_positive_level`: Optional positive-result specification for binary predictors: codeNULL, one level for all predictors, or a named vector.
- `stratify_by`: Optional character vector of variables defining strata.
- `confidence_level`: Confidence level for log-scale LR confidence intervals.
- `continuity_correction`: Optional positive value added to all four calculation cells only if a zero cell occurs. codeNULL preserves zero and infinite estimates.
- `Relabel`: Logical; use attached variable labels when available.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list containing codeResults, codeBinarySummary, compact and expanded codegt tables (codeFormattedTable, codeLargeTable, codeBinaryFormattedTable, and codeBinaryLargeTable), and codeMetadata.

**See also:** codelink[=PlotDiagnosticLRHeatmap]PlotDiagnosticLRHeatmap() for matrix views and codelink[=PlotDiagnosticLRForest]PlotDiagnosticLRForest() for estimate-and-interval views.

## `EvaluateBiomarkerPerformance`

**Purpose:** Evaluate biomarker performance

**Canonical usage**
```r
EvaluateBiomarkerPerformance(
  data,
  outcome_var,
  biomarker_var,
  covariates = NULL,
  PositiveLevel = NULL,
  OutcomeType = c("auto", "binary", "continuous"),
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
  Verbose = TRUE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Evaluates a continuous or categorical biomarker against a binary or continuous outcome. Binary analyses use ordinary logistic regression. Models with separation, non-convergence, or aliased coefficients return stable unavailable metrics.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `outcome_var`: One outcome variable name.
- `biomarker_var`: One biomarker variable name.
- `covariates`: Optional covariate variable names.
- `PositiveLevel`: Positive binary outcome level, or codeNULL to use the second observed level.
- `OutcomeType`: One of code"auto", code"binary", or code"continuous".
- `ThresholdMethod`: One of code"youden", code"sensitivity", code"specificity", or code"custom".
- `ThresholdValue`: Target sensitivity or specificity.
- `RawThresholdValue`: Custom raw-biomarker threshold.
- `ProbabilityThresholdValue`: Custom predicted-probability threshold.
- `Validation`: One of code"none", code"bootstrap", or code"cross_validation".
- `BootstrapR`: Number of bootstrap optimism-correction resamples.
- `CVFolds`: Number of cross-validation folds.
- `CIBootstrapR`: Number of bootstrap confidence-interval resamples.
- `CILevel`: Confidence level.
- `CalibrationGroups`: Maximum grouped-calibration bins.
- `seed`: Random seed.
- `Relabel`: Use codebook labels, then label attributes, for presentation.
- `codebook`: Optional data frame with codeVariable and codeLabel.
- `Verbose`: Print positive-level information.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A stable named list containing models, performance, thresholds, predictions, calibration, validation, plots, and metadata.

**See also:** None documented.

## `ExplainSOMAssignment`

**Purpose:** Explain participants' SOM + Mclust assignments

**Canonical usage**
```r
ExplainSOMAssignment(object, row, data = NULL)
```

**Description:** Shows how a participant's cluster is reached: their best-matching SOM node (hard assignment), the nearest nodes used by soft assignment with their distances and weights, each of those nodes' Mclust cluster probabilities, and the blended soft probabilities. Everything is computed with the model's own settings, so the results reproduce the model's codeCluster_Hard, codeCluster_Soft, verbSoftProb_* and boundary flags.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A model from codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().
- `row`: Row number(s) to explain: rows of codedata, or of the training data (codeobject$DataWithClusters) when codedata is codeNULL.
- `data`: Optional new data. Rows are scaled with the frozen training preprocessing, as codelink[=ProjectCluster]ProjectCluster() does. codeNULL explains training participants.

**Returns:** An object of class codeSOMAssignmentExplanation: a list with describe itempersonOne row per explained row: codeRow, best-matching node (codeSOM_Node, codeSOM_Distance, codeNodeN training participants on it), codeCluster_Hard, codeCluster_Soft, codeSoftMargin, codeSoftEntropy, codeFlag_BoundaryParticipant, codeBoundaryReason, verbSoftProb_*, and codeCluster under the model's codeassignment rule. itemnodesOne row per explained row and nearest node: codeRow, codeRank, codeNodeID, codeDistance, codeWeight, the node's cluster (codeNodeCluster), codeNodeN, and the node's Mclust probabilities verbNodeProb_*. itemsettingsThe assignment settings used. Printing it writes the explanation out. Pass codenodes$NodeID to codelink[=PlotSOMMap]PlotSOMMap()'s codehighlight_nodes to show the nodes on the map.

**See also:** None documented.

## `ExploreDataAnomalies`

**Purpose:** Explore data anomaly results interactively

**Canonical usage**
```r
ExploreDataAnomalies(
  AnomalyObj,
  Title = "Data anomaly explorer",
  TopN = 10,
  TableHeight = 500,
  Detail = c("Compact", "Full"),
  IncludePlots = TRUE,
  codebook = NULL,
  variables = NULL
)
```

**Description:** Display coverage, scores, flags, explanations, and longitudinal histories.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `AnomalyObj`: A result from codelink[=DetectDataAnomalies]DetectDataAnomalies() or codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies(), or an AnomalyReviewQueue from codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue(). Detection results are converted automatically; the issue worklist appears before the original technical views.
- `Title`: Dashboard title.
- `TopN`: Positive integer retained for compatibility with earlier history previews. Interactive plots are selected individually; all rows are accessible.
- `TableHeight`: Positive scrolling table height in pixels, default 500. NULL also uses 500 pixels for compatibility.
- `Detail`: codeCompact for collapsed detail sections, or codeFull to open them.
- `IncludePlots`: Logical; enable interactive distributions, date intervals and histories, drawn only when an issue is selected. Requires optional plotly; default TRUE selects and plots the first issue automatically when plotly is installed. Set FALSE for smaller HTML. Use codelink[=PlotDataAnomalyTrajectories]PlotDataAnomalyTrajectories() separately for selected histories.
- `codebook`: Optional presentation codebook as in codelink[=DetectDataAnomalies]DetectDataAnomalies(). Overrides matching saved labels/categories for this view only, including older results. Does not refit models or change decisions and fingerprints.
- `variables`: Optional character vector of screened column names. NULL shows every finding. Otherwise the page lists only findings attributed to a listed column, together with whole-record findings, which are raised about no one field. This narrows the display only: detection is unchanged, the models were fitted on the full selection, so a shown finding is still conditioned on every screened column, and the coverage summary still describes the whole screen.

**Returns:** An codehtmltools::tagList() for Quarto, RStudio Viewer, or standalone HTML. No files are saved. Requires DT and htmltools; interactive plots use the locally bundled Plotly JavaScript, with no external services. Requires digest for queue identity. Scores retain their native scales and are not error probabilities.

**See also:** codelink[=SaveDataAnomalyExplorer]SaveDataAnomalyExplorer(), codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport() Other data anomalies: codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue(), codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=DetectDataAnomalies]DetectDataAnomalies(), codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies(), codelink[=PlotDataAnomalyTrajectories]PlotDataAnomalyTrajectories(), codelink[=SaveDataAnomalyExplorer]SaveDataAnomalyExplorer(), codelink[=SummarizeAnomalyDecisions]SummarizeAnomalyDecisions()

## `ExploreDatasetComparison`

**Purpose:** Explore dataset comparison results interactively

**Canonical usage**
```r
ExploreDatasetComparison(
  CompareObj,
  Title = "Dataset comparison explorer",
  TopN = 10
)
```

**Description:** Create an interactive HTML dashboard from a codeCompareDatasets() result object. This function is designed for data review and quality-control workflows. It displays high-level summary cards, a traffic-light checks table, and an expandable variable-change explorer that shows side-by-side old and new values for modified cells.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `CompareObj`: A list returned by codeCompareDatasets().
- `Title`: Character title shown at the top of the dashboard. Default is code"Dataset comparison explorer".
- `TopN`: Integer number of example variables or records to show in previews and expanded sections. Default is code10.

**Returns:** An codehtmltools::tagList() object containing an interactive dashboard.

**See also:** None documented.

## `ExploreMergeValidation`

**Purpose:** Explore merge validation results interactively

**Canonical usage**
```r
ExploreMergeValidation(
  MergeObj,
  Title = "Merge validation explorer",
  TopN = 10,
  TableHeight = 350,
  Detail = c("Compact", "Full")
)
```

**Description:** Create an interactive HTML dashboard from a codeValidateMerge() result object. This function is designed for merge quality-control workflows. It displays a traffic-light checks table (with rows/columns/unique-key context folded in as informational rows), a coverage explorer, an expandable duplicate-variable conflict explorer, and suggested actions.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `MergeObj`: A list returned by codeValidateMerge().
- `Title`: Character title shown at the top of the dashboard. Default is code"Merge validation explorer".
- `TopN`: Integer number of example variables or records to show in previews and expanded sections. Default is code10.
- `TableHeight`: Height in pixels for scrollable reactable tables. Default is code350.
- `Detail`: Either code"Compact" (default) or code"Full". In code"Compact" mode, the coverage explorer and conflicts explorer render as collapsed click-to-expand accordion sections labeled with their item counts. In code"Full" mode, the same sections are expanded by default. In both modes, sections with nothing to show (no unmatched keys, no duplicated variables, no suggested actions) are omitted entirely.

**Returns:** An codehtmltools::tagList() object containing an interactive dashboard.

**See also:** None documented.

## `ExportAnomalyReviewQueue`

**Purpose:** Export an anomaly review queue for collaborator decisions

**Canonical usage**
```r
ExportAnomalyReviewQueue(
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
- `ReviewObj`: An AnomalyReviewQueue from codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue().
- `file`: Destination .xlsx path in an existing directory.
- `overwrite`: Allow replacement of an existing workbook? Default FALSE.
- `layout`: code"compact" (the default) or code"full". Compact is built for scanning a queue: strongone sheet and nothing else, one line per finding, and only the columns a reviewer reads (order, record, measure, value, anomaly type, tier, codebook category, extreme value, why flagged) followed by the editable decision fields. A column empty for every finding is dropped, and the codebook category is dropped unless a codebook assigned a category to at least one screened column -- supply codecodebook to codelink[=DetectDataAnomalies]DetectDataAnomalies() or codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue() to sort and filter the sheet by category. The long explanations, the Evidence sheet and the snapshot manifest are strongnot written, so a compact workbook cannot be read back by codelink[=ImportAnomalyReviewDecisions]ImportAnomalyReviewDecisions() -- it is a deliverable, not a round trip. Use code"full" when decisions must be imported: every sheet, every column, cells wrapped over as many lines as their text needs.

**Returns:** The destination path, invisibly. Requires optional openxlsx and jsonlite.

**See also:** None documented.

## `ExportClusterProbabilities`

**Purpose:** Export person-level cluster membership weights

**Canonical usage**
```r
ExportClusterProbabilities(
  object,
  format = c("wide", "long"),
  include = c("id", "cluster", "fit")
)
```

**Description:** Export person-level cluster membership weights

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A fitted SciDataReportR clustering model or ProjectCluster result.
- `format`: wide (default) returns one row per input person; long returns one row per mapped person and candidate cluster, in person/cluster order.
- `include`: Optional columns: id (the saved id_var, otherwise .row_id), cluster (the assigned Cluster in wide format), and fit (Membership, DistanceFit, NoveltyP, FitClass, when available, in either format). Long format always includes candidate Cluster, Probability and Assigned.

**Returns:** A tibble. Wide has Prob_1, ..., Prob_k and MembershipProbability (the person-level probability of the reported Cluster); SOM mixture weights come from verbSoftProb_*, native mixture/class weights from verbProb_*. Long has integer candidate Cluster, Probability and logical Assigned. Unmapped people have NA weights in wide and no long rows. Noise has assigned Cluster 0 and NA weights; long represents each noise person by one Cluster 0, Probability NA, Assigned TRUE row. All defined probability rows sum to one within 1e-8; malformed weights error. Probability columns have labels and the identifier retains its label. attr(result, "hard_assignments") identifies one-hot hard-method exports; attr(result, "unmapped_n") counts unmapped people. Both cases message.

**See also:** None documented.

## `ExtractPCAComponentSummary`

**Purpose:** Extract PCA component summaries

**Canonical usage**
```r
ExtractPCAComponentSummary(
  PCAObject,
  loading_threshold = 0.4,
  top_n = NULL,
  use_labels = TRUE,
  html_format = TRUE
)
```

**Description:** Extract variables contributing to each PCA component based on an absolute loading threshold. Returns both a tidy long-format table and compact summary tables suitable for reporting.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `PCAObject`: Output object from CreatePCAObject().
- `loading_threshold`: Minimum absolute loading required for inclusion. Default is 0.4.
- `top_n`: Optional maximum number of contributors per component. If NULL, all contributors above threshold are retained.
- `use_labels`: Logical indicating whether variable labels should be used when available. Default TRUE.
- `html_format`: Logical indicating whether negative contributors should be formatted using red HTML text. Default TRUE.

**Returns:** A list containing: itemLongTable A tidy tibble with one row per contributor. itemSummaryTable A compact tibble with one row per component and comma-separated contributor summaries. itemSummaryTableLines A compact tibble with one row per component and line-separated contributor summaries. itemFormattedSummaryTable A formatted gt table with comma-separated contributors. itemFormattedSummaryTableLines A formatted gt table with line-separated contributors.

**See also:** codelink[=CreatePCAObject]CreatePCAObject() to fit the PCA, codelink[=CreatePCATable]CreatePCATable() for the variance-explained table, and codelink[=ProjectPCA]ProjectPCA() to score new data on the components once they have been interpreted.

## `FitFeatureRegressions`

**Purpose:** Fit parallel univariate linear models by missingness pattern

**Canonical usage**
```r
FitFeatureRegressions(
  features,
  outcome,
  design = NULL,
  rows = NULL,
  Standardization = c("predictor", "both", "none"),
  adjust_method = "BH"
)
```

**Description:** Estimates a separate slope for each numeric feature using model-complete observations. The QR decomposition is shared only among identical samples. Intervals are pointwise. Adjusted probabilities use the successful fits.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `features`: Numeric matrix or data frame with named columns.
- `outcome`: Numeric response vector in the same row order.
- `design`: Numeric adjustment matrix including the intercept. Defaults to an intercept.
- `rows`: Logical inclusion mask applied before complete-case selection.
- `Standardization`: Standardize predictors only, both predictors and outcome, or neither.
- `adjust_method`: Multiple testing method passed to stats::p.adjust.

**Returns:** A table of coefficients, standard errors, 95 percent intervals, sample counts, significance, scaling and failure status in input column order.

**See also:** None documented.

## `FormatLeadingEdgeMembers`

**Purpose:** Format leading-edge member identifiers

**Canonical usage**
```r
FormatLeadingEdgeMembers(members)
```

**Description:** Format leading-edge member identifiers

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `members`: List of character vectors, one per pathway.

**Returns:** Unique identifiers in input order separated by semicolons.

**See also:** None documented.

## `FormatProjectionP`

**Purpose:** Format p-values at their reporting resolution

**Canonical usage**
```r
FormatProjectionP(P, PResolution = NA_real_)
```

**Description:** Keeps numerical p-values separate from presentation. Monte Carlo and permutation values at or below their resolution print as verb< resolution; analytic zeros print as verb< 1e-16. Missing values print as codeNA.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `P`: Numeric p-values.
- `PResolution`: Smallest reportable value, recycled when scalar; codeNA for analytic tests or tests without an applicable sampling resolution.

**Returns:** A character vector. Input p-values are not changed.

**See also:** None documented.

## `FormattedDataDictionary`

**Purpose:** Create a formatted data dictionary table

**Canonical usage**
```r
FormattedDataDictionary(
  data,
  digits = 2
)
```

**Description:** This function generates a formatted data dictionary table using the specified data frame. The table includes variable names, labels, types, and additional formatting based on variable types.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame for which the data dictionary is to be created.
- `digits`: Number of decimals to display for numeric variables (default: 2).
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `numdecimals`: strongDeprecated (since 19.15.0). Use codedigits instead.

**Returns:** A formatted data dictionary table (gt object).

**See also:** None documented.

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

**Description:** Render a table with a "sticky" header row that stays visible while the reader scrolls, so the column meanings are never lost in a long table. This is handy for the tall tables produced by codelink[=MakeComparisonTable]MakeComparisonTable() and other codegtsummary helpers when they are knit into HTML Quarto or R Markdown documents.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: A codegtsummary object (such as the output of codelink[=MakeComparisonTable]MakeComparisonTable()), a data frame or tibble, or an existing pkgkableExtra / codeknitr_kable object.
- `height`: Optional CSS height for a scroll box, for example code"400px" or code"60vh". When supplied, the table scrolls within a box of this height with the header frozen. When codeNULL (default), the header sticks during page-level scrolling instead.
- `width`: Optional CSS width for the scroll box, for example code"100%". Only used when codeheight is supplied.
- `header_background`: Background color for the frozen header row. Defaults to code"white" so the header cleanly covers rows scrolling underneath it.
- `bootstrap_options`: Character vector of pkgkableExtra bootstrap styling options passed to codekableExtra::kable_styling(). Defaults to codec("striped", "hover", "condensed").
- `full_width`: Logical; passed to codekableExtra::kable_styling(). Default codeFALSE.
- `font_size`: Optional numeric font size passed to codekableExtra::kable_styling().
- `...`: Additional arguments passed to codekableExtra::kable_styling().
- `filters`: NULL preserves static output. For HTML data frames use TRUE for all columns or supply column names. Numeric ranges are inclusive, factors and logicals have selectors, and text and collapsed list columns support literal searches. Convert categorical strings to factors first. Filters combine locally and leave statistics unchanged. Interactive tables use DT with no pagination, default width 100 percent and height 60vh. Static styling options apply only to static tables.
- `digits`: Optional number of decimal places for interactive numeric display. Sorting and filtering use the underlying numbers.

**Returns:** A pkgkableExtra HTML table object with a frozen header, suitable for printing in a Quarto or R Markdown chunk, or a DT widget when filters are requested.

**See also:** codelink[=MakeComparisonTable]MakeComparisonTable()

## `geom_starcaption`

**Purpose:** Add a Caption Explaining Star Annotations

**Canonical usage**
```r
geom_starcaption(IncludeTrendSymbol = FALSE)
```

**Description:** This function adds a caption to a ggplot explaining the meaning of star annotations (*, **, ***). It is most commonly added to correlation heatmaps produced by codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap() or to downstream plots derived from that function with codelink[=add_r_and_stars]add_r_and_stars().

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `IncludeTrendSymbol`: Logical; include the nominal-trend plus sign in the caption.

**Returns:** A codelabs() object that can be added to a ggplot, especially SciDataReportR heatmaps that use star annotations.

**See also:** None documented.

## `getBinaryVars`

**Purpose:** Identify Binary Variables

**Canonical usage**
```r
getBinaryVars(
  data,
  Ordinal = TRUE,
  Revalued = TRUE
)
```

**Description:** This function identifies and returns a list of binary variables in a dataframe. Binary variables are defined as having exactly two unique values or levels. The function supports options for handling ordinal factors and revalued data.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A dataframe to analyze for binary variables.
- `Ordinal`: Logical. If TRUE, ordinal factors are included in the search for binary variables. Default is TRUE.
- `Revalued`: Logical. If TRUE, the function checks factors and their levels; otherwise, it checks for variables with two unique values.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A character vector containing the names of binary variables.

**See also:** codelink[=createBinaryMapping]createBinaryMapping() to fix which level counts as positive, and codelink[=getCatVars]getCatVars() / codelink[=getNumVars]getNumVars() for the other partitions.

## `getCatVars`

**Purpose:** Get Categorical Variables

**Canonical usage**
```r

```

**Description:** Extracts categorical variables from a data frame.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame from which to extract categorical variables.
- `Ordinal`: Logical, indicating whether to include ordinal variables.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A character vector containing the names of categorical variables.

**See also:** codelink[=getNumVars]getNumVars() and codelink[=getBinaryVars]getBinaryVars() for the other partitions.

## `getNumVars`

**Purpose:** Get Numeric Variables

**Canonical usage**
```r

```

**Description:** Extracts numeric variables from a data frame.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame from which to extract numeric variables.
- `Ordinal`: Logical, indicating whether to include ordinal variables.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A character vector containing the names of numeric variables.

**See also:** codelink[=getCatVars]getCatVars(), codelink[=getBinaryVars]getBinaryVars(), and codelink[=ConvertOrdinalToNumeric]ConvertOrdinalToNumeric() for the ordinal policy these share.

## `ImportAnomalyReviewDecisions`

**Purpose:** Import collaborator decisions into an existing anomaly review snapshot

**Canonical usage**
```r
ImportAnomalyReviewDecisions(ReviewObj, file)
```

**Description:** Validate a review workbook and copy only editable review fields into a queue. Original source data and detection evidence are never changed.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `ReviewObj`: An AnomalyReviewQueue from codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue().
- `file`: Destination .xlsx path in an existing directory.

**Returns:** An updated AnomalyReviewQueue. The input object is unchanged. Omitted issues and blank reviewer cells preserve existing decisions; an explicit Unreviewed resets status. ReviewedOn must be a valid YYYY-MM-DD string.

**See also:** None documented.

## `InsertValues`

**Purpose:** Insert Values into a String Array

**Canonical usage**
```r
InsertValues(vec, values, after_value, location = "after")
```

**Description:** This function inserts one or more strings into an array of strings at specified locations.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `vec`: A character vector in which values will be inserted.
- `values`: A character vector or a single string to insert into the original vector.
- `after_value`: A character string indicating the element in codevec before or after which the values will be inserted. Should have a length of one
- `location`: A character string specifying whether to insert codevalues "before" or "after" the codeafter_value. Defaults to "after".

**Returns:** A character vector with the values inserted.

**See also:** None documented.

## `InspectCategoricalSummary`

**Purpose:** Inspect categorical variables

**Canonical usage**
```r
InspectCategoricalSummary(
  data,
  variables = NULL,
  codebook = NULL,
  IncludeMissing = TRUE,
  MissingLabel = "(Missing)",
  RetainLabels = TRUE,
  SortLevelsBy = c("Frequency", "Value", "None"),
  SortVariablesBy = c("Input", "Label", "MissingPercent", "UniqueLevels", "TotalN"),
  Descending = TRUE,
  MaxLevels = 30,
  Plot = TRUE,
  PlotType = c("bar", "lollipop"),
  FacetScales = c("free_y", "fixed"),
  UsePercent = TRUE,
  LabelBars = TRUE,
  WrapLabels = 35,
  BaseSize = 11
)
```

**Description:** Provides a SciDataReportR-native categorical inspection summary and plot inspired by codeinspectdf::inspect_cat(), created because inspectdf is archived and no longer available on CRAN.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Optional character vector of categorical variables to summarize. If codeNULL, character, factor, logical, labelled, and haven-labelled columns are detected automatically.
- `codebook`: Optional data frame with codeVariable and codeLabel columns.
- `IncludeMissing`: Logical. If codeTRUE, missing values are included as a level and in percentages.
- `MissingLabel`: Character label to display for missing values.
- `RetainLabels`: Logical. If codeTRUE, use variable labels from codeCodebook and value labels from labelled variables when available.
- `SortLevelsBy`: One of code"Frequency", code"Value", or code"None".
- `SortVariablesBy`: One of code"Input", code"Label", code"MissingPercent", code"UniqueLevels", or code"TotalN".
- `Descending`: Logical. If codeTRUE, sort selected summaries in descending order.
- `MaxLevels`: Positive integer giving the maximum number of levels to display per variable in the plot before collapsing lower-ranked levels to code"(Other)".
- `Plot`: Logical. If codeTRUE, return a ggplot object.
- `PlotType`: One of code"bar" or code"lollipop".
- `FacetScales`: One of code"free_y" or code"fixed".
- `UsePercent`: Logical. If codeTRUE, plot percentages; otherwise plot counts.
- `LabelBars`: Logical. If codeTRUE, add readable labels to bars or points.
- `WrapLabels`: Integer number of characters used to wrap displayed level and facet labels.
- `BaseSize`: Base font size passed to codetheme_minimal().
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `Codebook`: strongDeprecated (since 19.15.0). Use codecodebook instead.

**Returns:** A named list with codeSummary, a tibble containing categorical counts and percentages, and codePlot, a ggplot object when codePlot = TRUE or codeNULL when codePlot = FALSE.

**See also:** None documented.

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

**Description:** codeInspectFile() checks common import risks before a file is read into an analysis workflow. It is especially useful for Excel workbooks, where multiple sheets, metadata rows, unnamed columns, duplicate column names, and workbook formatting can change how the data should be interpreted.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `path`: Path to the file.
- `sheet`: Sheet name or index for Excel files. If codeNULL, the first sheet is inspected.
- `preview_rows`: Number of rows to preview when checking header and column name issues.
- `check_styles`: Logical. For code.xlsx files, check whether workbook styles or formatting exist. This can be slower for large workbooks.
- `check_sheets`: Logical. For Excel files, check whether the workbook has multiple sheets.
- `check_header`: Logical. For Excel files, attempt to detect whether the header row is not row 1.
- `quiet`: Logical. If codeFALSE, print a compact inspection summary.

**Returns:** Invisibly returns a list containing file inspection metadata.

**See also:** None documented.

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
- `target_times`: Unique finite numeric target times. Default codec(3, 6, 9).
- `time_unit`: Character scalar describing the supplied time unit. Default code"months". No conversion is performed.
- `method`: One of code"monoH.FC" (default), code"natural", code"fmm", or code"linear".
- `max_gap`: Optional positive finite maximum bracketing interval width.
- `max_distance`: Optional positive finite maximum distance from a target to each of its two supporting observations.
- `duplicate_times`: Duplicate participant/time policy: code"error" (default), code"mean", or code"median". Aggregation uses nonmissing values per variable.
- `bounds`: Optional data frame with unique codeVariable entries and numeric codeLower and codeUpper columns. Infinite limits are allowed, missing limits are not. Omitted variables are unrestricted.
- `overshoot_action`: One of code"missing" (default), code"flag", or code"clamp". Applies to estimated values when the supporting cubic segment exceeds its endpoint range or the target estimate violates supplied bounds. Observed values are only flagged, never changed. Clamping uses the intersection of the local endpoint range and variable bounds; an empty intersection returns missing. Segment violations can be flagged even when the target is in range.
- `plots`: Logical; return built-in QC plots. No plots are saved.
- `plot_variables`: Optional unique subset of codevariables for trajectories.
- `plot_participants`: Optional unique participant IDs for trajectories. Both selectors must be supplied to generate trajectory pages.

**Returns:** A list containing: describe itemInterpolatedDataOne row per participant/target, preserving participant first-appearance and target input order. Contains the original ID column, codeTargetTime, codeClosestVisitTime, codeVisitTimeDiff, and measurement columns. itemDiagnosticsOne row per participant/target/variable. codeValue is the returned estimate; codeRawEstimate precedes bounds handling; codeAdjustment is Value minus RawEstimate. Status is observed, interpolated, or missing. Includes reasons, actual method, usable observation count, closest usable observation, supporting times/values, distances, gap, segment extrema, codeLocalBoundsViolation, and codeVariableBoundsViolation. Missing reasons are no_observations, insufficient_observations, outside_range, max_gap, max_distance, numerical_failure, bounds_violation, or incompatible_bounds. Observed bound violations use reason observed_bounds_violation. itemVariableSummaryCounts and percentages by variable/target, explicit participant denominators, missing-reason counts, flags, and gap summaries. itemMetadataSettings, labels, input dimensions, participant count, missing-time count, duplicate-key audit, and referent convention. itemPlotsEstimationStatus, VariableCoverage, GapDistribution, FlagSummary, and Trajectories (a named list of pages of six panels). Trajectory curves show only supported portions and are generated only for selected cases. Empty list when plots is FALSE.

**See also:** None documented.

## `IQROutliers`

**Purpose:** Detect outliers using the Tukey IQR rule and visualize results

**Canonical usage**
```r
IQROutliers(
  data,
  Variable,
  id_var = NULL,
  group = NULL
)
```

**Description:** This function identifies potential outliers in a numeric variable using the Tukey interquartile range (IQR) rule (Tukey, 1977). It returns a tibble of the detected outlier rows and a ggplot visualization showing the variable across groups with outlier points highlighted.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame or tibble containing the variable to evaluate.
- `Variable`: A string specifying the name of the numeric variable to test.
- `id_var`: A string specifying the identifier column to include in the returned outlier table. If codeNULL, no ID column is included in the returned table. Defaults to codeNULL.
- `group`: A string specifying the grouping or batch column to use on the x-axis of the diagnostic plot. If codeNULL, the function will produce a single combined boxplot across all rows. Defaults to codeNULL.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `id`: strongDeprecated (since 19.15.0). Use codeid_var instead.

**Returns:** A list with two elements: itemize item codeoutlierdf: a tibble containing only rows flagged as outliers, including the ID (when requested), variable, group (when requested), and outlier flag. item codep: a ggplot2 object showing a boxplot and jittered points colored by outlier status.

**See also:** None documented.

## `KeepEnv`

**Purpose:** Keep selected objects in an environment and remove everything else

**Canonical usage**
```r
KeepEnv(
  Keep,
  Env = parent.frame(),
  DryRun = FALSE,
  Invert = FALSE,
  Quiet = FALSE
)
```

**Description:** Keeps only the objects specified in codeKeep within codeEnv and removes all other objects in that environment. Optionally returns a summary of what was removed.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `Keep`: Character vector of object names to keep.
- `Env`: Environment to clean. Defaults to the calling environment.
- `DryRun`: If TRUE, does not remove anything and only reports what would be removed.
- `Invert`: If TRUE, removes only codeKeep and keeps everything else.
- `Quiet`: If TRUE, suppresses messages.

**Returns:** Invisible list with codekept and coderemoved vectors.

**See also:** None documented.

## `Make_DataDictionary`

**Purpose:** Create a data dictionary for a data frame

**Canonical usage**
```r
MakeDataDictionary(
  data,
  digits = 2
)

Make_DataDictionary(...)
```

**Description:** This function generates a stable data dictionary for a data frame using codecodebook::skim_codebook(). It is designed to work even when skim output omits type-specific summary columns, such as numeric summaries for data frames without numeric variables. codeMake_DataDictionary() has been superseded by codeMakeDataDictionary(). It remains available as a backwards-compatible alias and returns the same data dictionary.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `MakeDataDictionary`

**Arguments**
- `data`: A data frame.
- `digits`: Number of decimals to display for numeric variables.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `numdecimals`: strongDeprecated (since 19.15.0). Use codedigits instead.
- `...`: Arguments passed to codelink[=MakeDataDictionary]MakeDataDictionary().

**Returns:** A data frame with one row per variable and stable summary columns.

**See also:** None documented.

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
  PVar = "PValue"
)
```

**Description:** Create a label-aware comparison table using codegtsummary::tbl_summary() with optional global hypothesis tests, covariate-adjusted tests, effect sizes, and pairwise comparisons.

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
- `AddEffectSize`: Logical; add effect-size columns.
- `effect_size_digits`: Number of digits for effect sizes.
- `AddPairwise`: Logical; add pairwise comparison columns.
- `PairwiseMethod`: P-value adjustment method. Use code"none" for no adjustment.
- `Parametric`: Logical; use parametric tests for continuous outcomes.
- `alternative`: Hypothesis alternative. Defaults to code"two.sided". For a two-level group factor, code"greater" tests whether the second factor level is greater than the first; code"less" tests the reverse. Directional hypotheses should be chosen before inspecting the data.
- `ParametricDisplay`: Logical; display continuous summaries as mean (SD). If codeFALSE, display median linkIQR. Defaults to codeParametric.
- `IncludeOverallN`: Logical; add N column.
- `IncludeMissing`: Logical; include missing rows in summaries.
- `suppress_warnings`: Logical; suppress selected gtsummary warnings.
- `Referent`: Optional reference group for pairwise comparisons.
- `IncludeOverallStats`: Logical; add overall summary column.
- `ShowPositiveBinaryOnLabel`: Logical; for binary variables, show only the positive level where identifiable.
- `CatMethod`: Categorical test method. One of code"auto", code"chisq", code"fisher".
- `MultiCatAdjusted`: Adjusted multicategory method. Currently code"multinomial_LR" or code"none".
- `ShowNotes`: Whether to show the Analysis notes column. One of code"auto", code"always", or code"never".
- `NotesPosition`: Analysis notes column position. One of code"last", code"after_test", or code"before_pairwise".
- `Relabel`: Logical; if TRUE (default), use attached variable labels.
- `TreatOrdinalAs`: How ordinal variables are treated: code"Categorical", code"Continuous", code"Both", or code"Exclude".
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `CompVariable`: strongDeprecated (since 19.15.0). Use codegroup_var instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `Covariates`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `ValueDigits`: strongDeprecated (since 19.15.0). Use codevalue_digits instead.
- `pDigits`: strongDeprecated (since 19.15.0). Use codep_digits instead.
- `EffectSizeDigits`: strongDeprecated (since 19.15.0). Use codeeffect_size_digits instead.
- `addQ`: Logical; add Benjamini-Hochberg FDR q-values across valid main outcome tests. Defaults to codeFALSE. Uses the reported main p-values, including covariate adjustment when applicable. Missing tests are excluded. Q-values appear only on main outcome rows, with values <= 0.05 bolded independently of p-values. Pairwise columns are unchanged. Summary-only tables omit q-values.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A codegtsummary object.

**See also:** None documented.

## `MakeCoxRegressionTable`

**Purpose:** Cox Proportional Hazards Regression Table

**Canonical usage**
```r
MakeCoxRegressionTable(
  data,
  time_var,
  event_vars,
  predictor_vars,
  covariates = NULL,
  design = NULL,
  reference_levels = NULL,
  Standardize = FALSE,
  FDR = TRUE,
  FDRAlpha = 0.05,
  IncludeTrendSymbol = FALSE,
  CheckPH = TRUE,
  ReturnModels = FALSE,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Fits one Cox proportional hazards model per event-predictor pair and returns report-ready tables plus a tidy results dataframe compatible with codelink[=PlotForestFromTable]PlotForestFromTable().

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the time, event, predictor, and covariate variables. When codedesign is supplied, codedata provides the variable-label contract and the design variables provide the modeling data.
- `time_var`: Character scalar naming the follow-up-time variable.
- `event_vars`: Character vector naming event indicators.
- `predictor_vars`: Character vector naming predictors.
- `covariates`: Optional character vector naming adjustment variables.
- `design`: Optional codesurvey.design whose variables contain all model variables. Models are fit with codelink[survey:svycoxph]survey::svycoxph() when supplied.
- `reference_levels`: Optional named list or named character vector giving the reference level for categorical predictors. Unspecified predictors retain their first factor level.
- `Standardize`: Logical. If codeTRUE, standardize numeric predictors and covariates within each model's complete-case analysis set.
- `FDR`: Logical. If codeTRUE, add codeFDR, adjusted across all returned rows using codelink[=ApplyFDRCorrection]ApplyFDRCorrection().
- `FDRAlpha`: Legacy significance-threshold alias, retained in metadata. An explicitly supplied codePthresh takes precedence; codePVar selects the p-value source.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `CheckPH`: Logical. If codeTRUE, calculate the global codelink[survival:cox.zph]survival::cox.zph() p-value for ordinary Cox models. Survey models return codeNA.
- `ReturnModels`: Logical. If codeTRUE, retain fitted models in codeModelSummaries.
- `Relabel`: Logical. If codeTRUE, use attached variable labels.
- `TreatOrdinalAs`: How ordered predictors and covariates are handled.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list containing: itemize item codeFormattedTable: a report-facing codegt table. item codeLargeTable: a detailed codegt table. item codeResults: one row per predictor coefficient, with the tidy regression fields used by codelink[=MakeUnivariateRegressionTable]MakeUnivariateRegressionTable() plus codeEvents, codeConcordance, codePH_PValue, and (when requested) codeFDR. item codeModelSummaries: fitted models when codeReturnModels = TRUE, otherwise codeNULL. item codeMetadata: event coding, modeling engine, and analysis settings.

**See also:** codelink[=MakeUnivariateRegressionTable]MakeUnivariateRegressionTable(), codelink[=PlotForestFromTable]PlotForestFromTable(), codelink[=ApplyFDRCorrection]ApplyFDRCorrection()

## `MakeDataDictionary`

**Purpose:** Create a data dictionary for a data frame

**Canonical usage**
```r
MakeDataDictionary(
  data,
  digits = 2
)

Make_DataDictionary(...)
```

**Description:** This function generates a stable data dictionary for a data frame using codecodebook::skim_codebook(). It is designed to work even when skim output omits type-specific summary columns, such as numeric summaries for data frames without numeric variables. codeMake_DataDictionary() has been superseded by codeMakeDataDictionary(). It remains available as a backwards-compatible alias and returns the same data dictionary.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `Make_DataDictionary`

**Arguments**
- `data`: A data frame.
- `digits`: Number of decimals to display for numeric variables.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `numdecimals`: strongDeprecated (since 19.15.0). Use codedigits instead.
- `...`: Arguments passed to codelink[=MakeDataDictionary]MakeDataDictionary().

**Returns:** A data frame with one row per variable and stable summary columns.

**See also:** None documented.

## `MakeFacetCatComparisonTable`

**Purpose:** Create a merged gtsummary table by faceting comparisons across multiple categorical variables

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

**Description:** Generates a series of comparison tables using codeMakeComparisonTable() for each categorical variable (facet) in the provided list and merges them side-by-side using codegtsummary::tbl_merge(). This function extends the functionality of codeMakeComparisonTable() by automatically detecting which facet variables are categorical (factor or character) and producing a faceted summary of how the main comparison variable (e.g., Cluster, TreatmentArm) differs across multiple categorical dimensions such as Race, Sex, or HIV status.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing all variables to be analyzed.
- `FacetVariables`: A character vector of variable names to facet by. The function automatically selects those that are categorical (codefactor or codecharacter).
- `variables`: A character string naming the variable(s) being compared (e.g., "Cluster").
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
- `CompFun`: Comparison function to apply; defaults to codeMakeComparisonTable.
- `Relabel`: Logical; if TRUE (default), use attached variable labels.
- `TreatOrdinalAs`: How ordinal variables are treated in each table.
- `...`: Additional arguments passed to the comparison function. With the default codeCompFun, codeaddQ = TRUE adds BH/FDR q-values across main outcomes separately within each facet's table; pairwise p-values are unchanged.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `Covariates`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `ValueDigits`: strongDeprecated (since 19.15.0). Use codevalue_digits instead.
- `pDigits`: strongDeprecated (since 19.15.0). Use codep_digits instead.
- `EffectSizeDigits`: strongDeprecated (since 19.15.0). Use codeeffect_size_digits instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A codegtsummary table created by merging each facet's codeMakeComparisonTable() output side-by-side using codegtsummary::tbl_merge(). Each facet variable is labeled with its own tab spanner header for clarity.

**See also:** codelink[=MakeComparisonTable]MakeComparisonTable() for a single grouping, and codelink[=MakeTable1]MakeTable1() for a plain descriptive table with no grouping at all.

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
  adjust_scope = c("per_group", "per_variable", "matrix", "none"),
  p_adjust_method = c("fdr", "bonferroni", "holm", "none"),
  star_p = c("raw", "adjusted", "none"),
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
  PVar = "PValue"
)
```

**Description:** Build a heatmap of pairwise group contrasts against a required referent group. Continuous outcomes are always transformed using the referent group before modeling: Z-scores when codeParametric = TRUE, and M-scores when codeParametric = FALSE.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `group_var`: Character scalar naming the grouping variable.
- `variables`: Character vector of continuous outcome variables.
- `Referent`: Character scalar naming the referent level of codegroup_var.
- `covariates`: Optional character vector of covariates.
- `Parametric`: Logical. If codeTRUE, outcomes are Z-scored before modeling.
- `alternative`: Hypothesis alternative for an exact two-group contrast. code"greater" tests the second factor level against the first. With a one-sided test, codeReferent must be the first factor level. If codeFALSE, outcomes are M-scored and HC3 robust covariance is used for estimated marginal mean contrasts.
- `adjust_scope`: Multiple-comparison correction scope. code"per_group" adjusts across variables within each group-vs-referent contrast; code"per_variable" adjusts across group contrasts within each variable; code"matrix" adjusts across all displayed cells; code"none" applies no correction.
- `p_adjust_method`: Method passed to codelink[stats:p.adjust]stats::p.adjust(). Use code"none" for no correction.
- `star_p`: Which p-values should drive cell stars: raw, adjusted, or none.
- `adjusted_outline`: Logical; outline cells significant after adjustment.
- `adjusted_significance_threshold`: Threshold for adjusted-significant outlines.
- `adjusted_outline_color, adjusted_outline_linewidth`: Appearance of the adjusted-significant outline.
- `low_color, mid_color, high_color`: Diverging heatmap colors.
- `fill_midpoint`: Numeric midpoint for the fill scale.
- `fill_limits`: Optional numeric vector of length 2. If codeNULL, symmetric limits are computed from the observed estimated mean differences.
- `fill_oob`: Out-of-bounds handler for the fill scale.
- `cluster_rows, cluster_columns`: Logical; optionally cluster rows or columns based on estimated mean differences.
- `show_caption`: Logical; add an explanatory caption to the plot.
- `x_axis_text_angle`: Numeric angle for x-axis labels. Defaults to code0.
- `return_models`: Logical; include fitted model objects in the return.
- `star_color, star_size`: Appearance of p-value stars.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** An object of class code"SciDataReportRPairwiseHeatmap" with codePlot, codeResults, codeModels, codeSettings, codeScalingParameters, and codeWarnings. codeResults includes readable audit columns such as codeTest, codeContrast, codeAdjustment, and codeModelFormula.

**See also:** None documented.

## `MakeTable1`

**Purpose:** Create Summary Table using gtsummary

**Canonical usage**
```r
MakeTable1(
  data,
  variables = NULL,
  TreatOrdinalAs = "Categorical",
  Relabel = TRUE,
  AutoDetectDistribution = FALSE,
  IncludeMissing = "ifany"
)
```

**Description:** This function is a wrapper around codegtsummary::tbl_summary that ensures continuous variables are treated as continuous.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataframe to create the summary table from.
- `variables`: Optional. A character vector specifying the names of variables to include in the summary table. If NULL, all variables are included.
- `TreatOrdinalAs`: Character. Specifies how ordinal variables should be treated. Can be "Continuous", "Categorical", or "Both".
- `Relabel`: Logical; if TRUE (default), use attached variable labels.
- `AutoDetectDistribution`: Logical. If TRUE, the function will attempt to automatically detect the distribution of variables. Default is FALSE.
- `IncludeMissing`: Character matching gtsummary criteria. Can be "no", "ifany", or "always". Default is "ifany"
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.

**Returns:** A summary table created using gtsummary.

**See also:** None documented.

## `MakeUnivariateRegressionTable`

**Purpose:** Univariate Regression Table

**Canonical usage**
```r
MakeUnivariateRegressionTable(
  data,
  outcome_vars,
  predictor_vars,
  covariates = NULL,
  Standardize = FALSE,
  Method = c("auto", "lm", "logistic"),
  LogisticExponentiate = TRUE,
  ReturnModels = FALSE,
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

UnivariateRegressionTable(
  data,
  outcome_vars,
  predictor_vars,
  covariates = NULL,
  Standardize = FALSE,
  Method = c("auto", "lm", "logistic"),
  LogisticExponentiate = TRUE,
  ReturnModels = FALSE
)
```

**Description:** Creates a list of univariate regression tables with variable labels and standardized coefficients (if specified). codeUnivariateRegressionTable() was renamed to codeMakeUnivariateRegressionTable() in SciDataReportR 20.5.0 to match the package's verbMake* naming convention. It remains available as a backwards-compatible synonym.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `UnivariateRegressionTable`

**Arguments**
- `data`: Dataframe containing the variables
- `outcome_vars`: Character vector of outcome variable names
- `predictor_vars`: Character vector of predictor variable names
- `covariates`: Character vector of covariate variable names (default: NULL)
- `Standardize`: Logical indicating whether to standardize numeric variables (default: FALSE)
- `Method`: Character. Regression method to use. code"auto" detects linear regression for numeric outcomes and logistic regression for two-level outcomes. code"lm" and code"logistic" force one model family for all outcomes.
- `LogisticExponentiate`: Logical. If codeTRUE, logistic regression estimates are exponentiated and reported as odds ratios.
- `ReturnModels`: Logical. If codeTRUE, return fitted model objects in codeModelSummaries. Default is codeFALSE to keep large screening runs lighter.
- `Relabel`: Logical; if TRUE (default), display attached variable labels.
- `TreatOrdinalAs`: How ordinal outcomes and predictors are handled.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `OutcomeVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `PredictorVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `Covars`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.
- `group_var`: Optional categorical stratification variable. Fits each observed level separately, excluding missing group values. Group is NA without stratification. The name "Pooled" is reserved.
- `include_pooled`: Include a pooled model adjusted for group_var (TRUE).
- `fdr_scope`: BH correction family: "none" (default, no adjustment), "per_predictor" (across outcomes), "per_outcome" (across predictors), or "matrix" (all tests). Each Group is corrected separately.
- `standardization_sample`: Which observations define scaling parameters: code"existing" preserves the current behavior, code"model_complete" uses the complete observations in each fitted model, and code"feature_observed" uses available values for each variable in the current group. Logistic outcomes are never standardized. Scaling parameters and sample counts are returned in codeMetadata$Scaling. codeMetadata$ModelDiagnostics records failures, warnings, convergence, rank deficiency, sparse outcomes (fewer than five observations in an outcome category), and possible separation. The separation flag is a heuristic based on extreme fitted probabilities or fitting warnings; it does not prove or rule out separation.
- `Standardization`: Optional both, predictor or none. Overrides the default legacy flag. Binary outcomes remain unchanged. Odds ratio SE is on the log scale.
- `codebook`: Optional Variable, Label and Units columns.

**Returns:** A list containing: itemize item FormattedTable: A codegt table with formatted regression results item LargeTable: A codegt table with unformatted regression results item Results: A tidy dataframe with one row per estimated term. Columns: codeOutcome, codeOutcomeLabel, codeOutcomeFamily, codeEffectType, codePredictor, codePredictorLabel, codeTerm, codeLevel, codeTermLabel, codeN, codeEstimate, codeStdError, codeConfLow, codeConfHigh, codePValue, codeSignificant, and codeReferenceValue. This dataframe can be filtered and passed directly to codelink[=PlotForestFromTable]PlotForestFromTable(). item ModelSummaries: A list of fitted model objects when codeReturnModels = TRUE, otherwise codeNULL item Metadata: Outcome families and analysis settings

**See also:** codelink[=PlotForestFromTable]PlotForestFromTable() to visualize codeResults, codelink[=MultivariableRegressionTable]MultivariableRegressionTable() for mutually adjusted models, and codelink[=ApplyFDRCorrection]ApplyFDRCorrection() for multiple-comparison correction.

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
  is_date = FALSE
)
```

**Description:** This function merges two data frames based on the closest time in the specified time columns. It optionally merges using one or more matching variables (e.g., IDs). The resulting merged data frame contains the closest time matches and time differences.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `DataFrame1`: A data frame containing the first set of data.
- `DataFrame2`: A data frame containing the second set of data.
- `TimeVar1`: The name of the time variable in DataFrame1 (as a string).
- `TimeVar2`: The name of the time variable in DataFrame2 (as a string).
- `keys`: Optional. Character vector of variable(s) to merge by. Must exist in BOTH data frames and be in the same order.
- `is_date`: Logical. Indicates whether the time variables are dates (TRUE) or POSIXct (FALSE).
- `MergeBy`: strongDeprecated (since 19.15.0). Use codekeys instead.

**Returns:** A list with: itemmerged_dataframeData frame with closest time matches itemtime_differencesVector of time differences

**See also:** None documented.

## `merge_detail`

**Purpose:** Print a plain-text detail report for one safe_merge result

**Canonical usage**
```r
merge_detail(m, TopN = 10)
```

**Description:** Print static codeknitr::kable() tables (no plots, no htmlwidgets) for the key diagnostic sections of a codelink[=safe_merge]safe_merge() result: the validation checks, unmatched key combinations on each side, overlapping non-key variables, and suspicious duplicate-variable conflicts. Sections with nothing to show are skipped entirely.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `m`: A list returned by codelink[=safe_merge]safe_merge() (must contain a codevalidation element from codelink[=ValidateMerge]ValidateMerge() and a codelog tibble).
- `TopN`: Integer. Maximum number of rows shown for the left-only and right-only unmatched-key previews. Default is code10.

**Returns:** codem, invisibly. Called for its printed output.

**See also:** codelink[=safe_merge]safe_merge(), codelink[=merge_summary_table]merge_summary_table(), codelink[=ExploreMergeValidation]ExploreMergeValidation()

## `merge_summary_table`

**Purpose:** Combine safe_merge logs into a single summary table

**Canonical usage**
```r
merge_summary_table(merge_log, flagged_only = FALSE)
```

**Description:** Bind the one-row verb$log tibbles produced by codelink[=safe_merge]safe_merge() into a single table, one row per merge, optionally filtered to merges that did not pass cleanly. Useful as an end-of-pipeline rollup after a sequence of merges.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `merge_log`: A list of verb$log tibbles from codelink[=safe_merge]safe_merge() results. Full codelink[=safe_merge]safe_merge() result objects are also accepted (the verb$log element is extracted automatically), as is a single log tibble.
- `flagged_only`: Logical. If codeTRUE, only rows with codeStatus != "PASS" are returned. Default is codeFALSE.

**Returns:** A tibble with one row per merge and the same columns as a codelink[=safe_merge]safe_merge() verb$log tibble.

**See also:** codelink[=safe_merge]safe_merge()

## `MergeCodebooks`

**Purpose:** Merge multiple codebooks using harmonization rules

**Canonical usage**
```r
MergeCodebooks(
  codebooks,
  Rules = NULL,
  VariableCol = "Variable",
  warn = TRUE,
  strict = FALSE
)
```

**Description:** Deterministically merge multiple codebooks using optional harmonization rules generated from codeCodebookMergeApp().

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `codebooks`: Named list of codebook data frames.
- `Rules`: Optional harmonization rules generated from codeCodebookMergeApp().
- `VariableCol`: Name of variable identifier column.
- `warn`: Logical; emit warnings.
- `strict`: Logical; stop on unresolved conflicts.

**Returns:** A list containing: describe itemCodebookMerged harmonized codebook itemConflictReportDetected conflicts itemAppliedRulesApplied rules

**See also:** None documented.

## `MergeFragmentedRecords`

**Purpose:** Merge fragmented records into a single observation

**Canonical usage**
```r
MergeFragmentedRecords(
  data,
  id_var = "subject",
  date_var = "date",
  session_var = "session",
  keep_session = TRUE,
  session_name = "first_session",
  n_rows_name = "n_rows_collapsed",
  arrange_desc_session = FALSE,
  empty_strings_to_na = TRUE
)
```

**Description:** Merges multiple rows representing fragments of the same observation (e.g., participant visit, assessment session, study encounter, or questionnaire administration) into a single row by selecting the first non-missing value within each variable.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing fragmented records.
- `id_var`: Character string specifying the participant identifier variable. Default is code"subject".
- `date_var`: Character string specifying the visit or assessment date variable. Default is code"date".
- `session_var`: Character string specifying the session identifier variable used to order fragmented records. Default is code"session".
- `keep_session`: Logical. If codeTRUE, the first session value encountered within each group is retained. Default is codeTRUE.
- `session_name`: Character string specifying the name of the retained session variable. Default is code"first_session".
- `n_rows_name`: Character string specifying the name of the variable recording the number of rows merged. Default is code"n_rows_collapsed".
- `arrange_desc_session`: Logical. If codeTRUE, records are ordered by descending session number before merging. Default is codeFALSE.
- `empty_strings_to_na`: Logical. If codeTRUE, empty character strings are converted to missing values prior to merging. Default is codeTRUE.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A data frame containing one row per unique combination of codeid_var and codedate_var. Additional variables may include: describe itemn_rows_collapsedNumber of fragmented rows merged. itemfirst_sessionFirst session value retained, if codekeep_session = TRUE.

**See also:** None documented.

## `MultivariableRegressionTable`

**Purpose:** Multivariable regression table

**Canonical usage**
```r
MultivariableRegressionTable(
  data,
  outcome_vars,
  predictor_vars,
  covariates = NULL,
  Standardize = TRUE,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  FDR = TRUE,
  FDRAlpha = 0.05,
  IncludeTrendSymbol = FALSE,
  Method = c("lm", "ridge", "lasso", "elasticnet"),
  CVFolds = 10,
  Lambda = c("lambda.min", "lambda.1se"),
  seed = 23492L,
  MissingDataStrategy = c("drop_sparse_impute", "impute", "complete_cases",
    "drop_sparse_complete_cases"),
  MaxMissingPredictor = 0.3,
  ImputeMethod = c("median_mode"),
  MinCompleteCases = NULL,
  outcome_modes = "auto",
  reference_levels = NULL,
  binary_subsets = NULL,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Fit one multivariable regression model per outcome and return a stable, label-aware regression object for downstream tables, diagnostics, and plots.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing outcomes, predictors, and covariates.
- `outcome_vars`: Character vector of outcome variable names.
- `predictor_vars`: Character vector of predictor variable names.
- `covariates`: Optional character vector of covariate variable names. Covariates are treated as mandatory adjustments: for penalized methods (code"ridge", code"lasso", code"elasticnet") they are exempted from the penalty (codepenalty.factor = 0), so they are never shrunk or selected out of the model.
- `Standardize`: Logical. If codeTRUE, ordinary models are fit on standardized continuous variables for the primary estimate. Standardized coefficients are always calculated separately regardless of this setting.
- `Relabel`: Logical. If codeTRUE, use variable labels from codesjlabelled when available.
- `TreatOrdinalAs`: How ordinal outcomes and predictors are handled.
- `FDR`: Logical. If codeTRUE, calculate FDR-adjusted p-values for ordinary regression terms.
- `FDRAlpha`: Legacy significance-threshold alias, retained in metadata. An explicitly supplied codePthresh takes precedence; codePVar selects the p-value source.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Method`: Regression method. One of code"lm", code"ridge", code"lasso", or code"elasticnet".
- `CVFolds`: Number of cross-validation folds for penalized models.
- `Lambda`: Lambda selection rule for penalized models. One of code"lambda.min" or code"lambda.1se".
- `seed`: Random seed used for deterministic cross-validation folds.
- `MissingDataStrategy`: Missing-data handling strategy. The default, code"drop_sparse_impute", drops sparse predictors and covariates, then imputes remaining predictor missingness.
- `MaxMissingPredictor`: Maximum allowed missingness proportion for predictors and covariates before they are dropped by sparse-drop strategies. Default is code0.30.
- `ImputeMethod`: Imputation method for predictor/covariate missingness. Currently code"median_mode": median for numeric variables and mode for factor, character, and logical variables.
- `MinCompleteCases`: Optional minimum number of modeling rows required after missing-data handling.
- `outcome_modes`: Multi-category outcome strategy. Supply a single code"auto" or a named character vector whose values are code"auto", code"multinomial", code"ordinal", code"one_vs_rest", code"binary_subset", or code"skip". In automatic mode, ordered factors use proportional-odds regression and unordered factors use multinomial regression.
- `reference_levels`: Optional named character vector giving reference levels for categorical outcomes. Unspecified outcomes use their first retained factor level.
- `binary_subsets`: Optional named list. Each outcome assigned code"binary_subset" must have exactly two level names here, ordered as reference then event.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `OutcomeVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `PredictorVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `Covars`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A named list with stable components: codeModels, codeFormattedTable, codeLargeTable, codeRegressionMatrix, codeVariableImportanceMatrix, codePredictions, codeDiagnostics, codeModelSummary, codeMulticollinearity, codePlots, and codeMetadata. codeFormattedTable is a report-facing codegt table grouped by outcome, matching the style of codelink[=MakeUnivariateRegressionTable]MakeUnivariateRegressionTable(): predictor rows only, a combined verbEstimate (95% CI) cell, and bold significant p-values. codeLargeTable is a data frame holding the full per-term detail (including covariate rows) for programmatic use, plus an codeAliased flag marking perfectly collinear terms the model dropped. codeModelSummary reports per-outcome codeConverged, codeSeparationDetected, and codeAliasedTermCount. For ordinary (code"lm") logistic fits, quasi-complete separation is detected (fitted probabilities pinned at 0/1, exploded standardized coefficients, or non-convergence); the affected model's estimates are blanked (codeNA) and codeConverged is set to codeFALSE so unreliable coefficients do not propagate into tables or plots. codeModelSummary also carries an omnibus model test per outcome (codeModelStat, codeModelStatType, codeModelPValue): an F-test for linear models and a likelihood-ratio test for logistic models (codeNA for penalized fits, which have no valid classical omnibus test). codePlots contains ggplot objects built from the stored result tables and predictions without refitting models; the coefficient heatmap uses robust, clamped fill limits so a single extreme value cannot dominate the scale, and each outcome column is annotated at the top with its omnibus p-value (ordinary models) or cross-validated deviance explained (penalized models) to discourage interpreting coefficients from a model that is not significant overall. Multi-category outcomes add explicit codeOutcomeLevel, codeReferenceLevel, codeContrast, codeComparisonLabel, and codeOutcomeMode fields. Unordered factors use nominal multinomial models by default. Ordered factors use proportional-odds models; their odds ratios describe movement toward a higher category, conditional on the predictors. One-vs-rest models are available for level-specific scientific questions, but their overlapping comparisons should be interpreted with multiplicity in mind. Binary subsets change both the analysis population and estimand. The resolved strategy, reference, engine, class counts, and concise scientific advice are recorded under codeMetadata$Outcomes and codeMetadata$ModelingAdvice.

**See also:** None documented.

## `Pipeline_SOM_MClust`

**Purpose:** SOM + latent profile clustering pipeline (with AHP and distance baselines)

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

Pipeline_SOM_MClust(...)

Pipeline_SOMClust(...)

CreateSOMClusterModel(...)
```

**Description:** End-to-end pipeline to: itemize item Standardize variables using SciDataReportR::CreateZScoreObject() or a supplied Z-score object. item Fit a Self-Organizing Map (SOM; kohonen) on complete cases. item Generate aweSOM visualizations (Circular, Line, Cloud) with optional relabeling using variable labels from the original data frame. item Cluster the SOM node prototypes (each node's representative profile) with Gaussian mixtures (tidyLPA's mclust backend). item In codemethod = "exploratory", fit a grid of models and select a recommended solution with a composite index: AHP-weighted z-scores of AIC, BIC, entropy and, when stability is run, reproducibility. item In codemethod = "finalize", fit a user-specified model and number of profiles. item Map node-level clusters and posterior probabilities back to individuals. item Store training variable summaries used later to quantify whether projected cohorts fall outside the original training range. This supports a train once, project many clinical phenotyping workflow: learn phenotype structure in a training cohort, then project new cohorts into the fixed phenotype space without reclustering. Ideal use: correlated continuous clinical or biomarker measures where a topology-preserving map is clinically informative before model-based profiles. Missing data: itemize item SOM and clustering are fit only on rows with complete Z-scores. item The returned codeDataWithClusters has exactly the original rows and columns plus canonical-cluster and hard/soft confidence columns; rows not used in SOM/LPA get NA for every assignment diagnostic. item The returned codeDataWithClusters is also full length, preserving one row per input row with NA posterior probabilities for rows excluded from SOM/LPA. Z-score behavior: itemize item codeZScoreType = "Center and Scale"/"Center Only"/"Scale Only" computes Z-scores from codedf via codeCreateZScoreObject(). item codeZScoreType = "ZScoreObj" projects Z-scores using an external codeZScoreObj via codeProjectZScore(). item codeZScoreType = "PreZScored" uses existing Z-score columns in codedf as-is and does not re-zscore. Readable SOM + Mclust workflow wrapper for codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(). Compatibility wrapper for codelink[=Pipeline_SOM_MClust]Pipeline_SOM_MClust(). Deprecated alias for codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateClusterModel_SOM_MClust`, `Pipeline_SOMClust`, `CreateSOMClusterModel`

**Arguments**
- `data`: Data frame containing the variables to be used in SOM and clustering.
- `variables`: Optional character vector of variable names. If NULL, numeric variables are auto-detected using codeSciDataReportR::getNumVars(df, Ordinal = FALSE). In codeZScoreType = "PreZScored", this can also be NULL if you supply codeZScoreVars or if Z-score columns can be auto-detected by prefix.
- `method`: One of code"exploratory" (default) or code"finalize". In code"exploratory", a grid of models is fit and AHP chooses the recommended solution. In code"finalize", the user must specify codefinal_k and codefinal_model.
- `k_range`: Integer vector of numbers of clusters/profiles to consider in exploratory mode. Default code2:10.
- `models`: Case-insensitive Mclust names (EEI, VVI, EEE, VVV) or IDs. Integer vector of model specifications for tidyLPA's mclust backend. Model 1 uses equal variance and zero covariance; model 2 uses varying variance and zero covariance; model 3 uses equal variance and equal covariance; and model 6 uses varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are cluster-specific. Supported values and the default are codec(1, 2, 3, 6). Models 4 and 5 require OpenMx and are intentionally unsupported.
- `final_k`: Integer; number of profiles for codemethod = "finalize".
- `final_model`: Case-insensitive Mclust name or integer ID. Integer; model specification for codemethod = "finalize" (should be one of codemodels).
- `ClusterVariableName`: Name of the cluster column in the output. Defaults to code"Cluster". If this column already exists in codedf, it is overwritten (with a message).
- `ZScoreType`: One of: itemize item code"Center and Scale" (default) item code"Center Only" item code"Scale Only" item code"ZScoreObj" (use an existing ZScore object) item code"PreZScored" (use existing Z-score columns in df as-is)
- `ZScoreObject`: Optional ZScoreObj (from codeCreateZScoreObject() or codeProjectZScore()) to use when codeZScoreType = "ZScoreObj".
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no codemap_from), the grid is chosen from the map alone by codelink[=ScreenSOMGrid]ScreenSOMGrid() before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in codeModelInfo_SOM$grid_screen; review it with codeplot() and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory codePipeline_SOM_MClust object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on codedata; pass codeZScoreType = "ZScoreObj" to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `som_topo`: SOM topology for codekohonen::somgrid(), default code"hexagonal".
- `som_neigh`: SOM neighbourhood function, default code"gaussian".
- `som_epochs`: Positive integer batch SOM training epochs, also used for grid screening and stability refits. Default 100.
- `node_weighting`: Whether SOM nodes enter the mixture with equal map-space weight (code"uniform", default) or their training participant occupancy (code"occupancy"). Occupancy weighting supports Models 1--3 only.
- `assignment`: Participant phenotype definition: code"hard" maps the Mclust class of the best-matching SOM node; code"soft" sums the Mclust node posterior probabilities across nearby SOM nodes and chooses the largest participant-level probability. Both outputs are always retained; the default code"soft" controls the canonical codeCluster.
- `soft_n_nodes`: Number of nearest SOM nodes used by soft projection. Their inverse-squared standardized-feature distances are normalized to proximity weights. Default code3.
- `soft_kernel`: Soft assignment kernel: inverse squared distance (default) or Gaussian. Inverse is fuzzy k-nearest neighbours over prototypes with fuzzifier 2 (Keller, Gray and Givens, 1985).
- `soft_bandwidth`: Positive Gaussian bandwidth. NULL uses the median training distance to the closest node, with 1 used for a zero median. The resolved bandwidth is stored in Specification$projection and reused by projection; refits resolve their own bandwidth.
- `boundary_margin_threshold`: Minimum difference between the largest and second-largest soft class probabilities before a participant is flagged as a boundary participant. Default code0.20.
- `boundary_entropy_threshold`: Maximum normalized soft-membership entropy before a participant is flagged as a boundary participant. Default code0.60. A flag is set if either boundary criterion is met.
- `cluster_order`: How finalized clusters are numbered: code"model" (default) keeps the mixture's own order, which matches earlier versions; code"size" renumbers them largest first (by map nodes) so numbering does not depend on the mixture's arbitrary component order. Mixture parameters in codeModelInfo_MClust keep the mixture's order; codeModelInfo_MClust$cluster_order maps one to the other.
- `Relabel`: Logical; if TRUE (default), aweSOM plots are relabeled using variable labels from the emphoriginal codedf (via Hmisc or sjlabelled when available) by stripping the Z-score prefix.
- `ZScorePrefix`: Character prefix used for Z-score columns when codeZScoreType = "PreZScored". Default code"Z_".
- `ZScoreVars`: Optional character vector of Z-score column names to use when codeZScoreType = "PreZScored". If NULL, the function attempts to infer them from codevariables or by detecting columns starting with codeZScorePrefix.
- `id_var`: Optional character scalar. If provided and present in codedf, this column is carried into codeDataWithClusters for convenience.
- `model_min_nodes_per_cluster`: Optional warning threshold for average SOM nodes per requested cluster. NULL (default) disables this check.
- `model_min_nodes_per_variable`: Positive eligibility threshold in SOM nodes per clustering variable (default 3). A candidate is ineligible when the map has fewer than this many nodes per variable entering the mixture, or fewer nodes than free mixture parameters (over-parameterized).
- `mixture_min_node_people`: Minimum number of training participants a SOM node must hold to enter the node-level mixture fit. Default code0 fits every node. Use code1 to leave empty nodes out, so unoccupied map regions do not count as observations in AIC/BIC. Nodes left out are classified afterwards by the fitted mixture model, so every node still carries a phenotype and posterior probabilities for projection.
- `min_cluster_prop`: Smallest-cluster share used only for Flag_SmallCluster (default 0.05). It never affects eligibility, AHP or recommendation. Five percent can still represent many people in a large sample.
- `criteria_weights`: Composite selection weights. NULL gives equal weights over AIC, BIC and Entropy, adding Reproducibility when stability runs. Accepted criteria are AIC, BIC, Entropy, Reproducibility, Posterior and Boundary. Posterior and Boundary are opt-in; Boundary favors fewer boundary people. Supply a named non-negative vector with positive total, or a square positive reciprocal pairwise matrix with matching criterion row/column names. The matrix's principal eigenvector supplies AHP weights; Saaty's consistency ratio warns above 0.10. Reproducibility requires positive stability_resamples.
- `crossfit_folds`: Balanced distance-calibration folds (default 5). Must be an integer from 2 through the complete training count. Only the returned model is calibrated; candidate, grid-screen and stability fits are excluded. Each fold refits a map with the same grid size, topology and epochs on the remaining people, initialized from those rows only. Held-out distances calibrate NoveltyP, training novelty ranks and no-shift ranges; held-out residuals supply the variable-drift reference. Preprocessing is fitted once on full training data and held fixed within folds. Grid size is not selected again and mixtures are not refitted. NoveltyP is a cross-fitted empirical novelty p-value (conformal-style): projected people use the final full-data map, unlike held-out references. Split-conformal finite-sample validity is not guaranteed; calibration is empirical. See codelink[=CheckNoveltyCalibration]CheckNoveltyCalibration().
- `stability_resamples`: Number of 90% participant subsample refits used to assess reproducibility for every successful exploratory candidate. Subsamples are drawn without replacement and reuse the reference model's resolved SOM grid dimensions and the reference SOM seed. Each refit maps the complete reference cohort before scoring participant assignments. Defaults to code0 (disabled); use code30 for an exploratory stability screen.
- `stability_type`: codesubsample (default), codeseed, or both. Seed refits retain every participant, vary SOM and mixture seeds from seed_stability, and keep the grid fixed. With both types, AHP reproducibility is the mean of their two mean ARIs (subsampling uses the primary retained fraction). Stability tables include StabilityType; cluster_recovery_summary holds per-cluster MeanJaccard by type. Only mean ARI is summarized.
- `stability_candidates`: Which candidates receive subsample stability: code"all" (default) or code"best_per_k", the highest-ranked candidate (by the composite index without reproducibility, eligible first) at each number of profiles, so stability can inform the choice of k across the whole range. Candidates without stability keep codeNA reproducibility and are not recommended.
- `stability_top_n`: Optional integer. When supplied, stability is estimated only for the top codestability_top_n candidates ranked by the composite index without reproducibility (eligible candidates first); the others keep codeNA stability and are not recommended. Use it to screen a large candidate grid, e.g. codestability_top_n = 5.
- `stability_fractions`: Shares retained in subsample stability refits, drawn without replacement (default 0.90 retains 90% and leaves out 10%). Used only when stability_resamples > 0 and subsample stability is requested; seed-only refits retain all complete people.
- `stability_progress`: Logical; if TRUE, print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative estimate based on CPU, refit count, and memory: the smaller of 50% physical RAM and 75% currently available RAM. Explicit values are retained up to the scheduler/CPU limit and warn if their estimated memory exceeds that budget. Each worker holds a refit in memory.
- `seed`: Integer root seed (default 23492L), saved only in Specification$seed. Derived SOM, mixture, cross-fit and stability seeds are stored only in Specification$seeds: seed, seed - 841100, seed + 2, and seed + 1, reduced modulo the largest R integer. map_from retains its saved SOM seed.
- `mixture_control`: Named list of engine overrides: mixture_progress = FALSE, mixture_em_itmax = 1000L, mixture_em_tol = 1e-05, mixture_weighted_starts = 10L, mixture_bootstrap_n = 0L, mixture_timeout_seconds = 120, mixture_drop_zero_sd = TRUE, mixture_zero_sd_tol = 1e-08, skip_model_after_n_failures = 2L, slow_fit_seconds = 120. Unknown or duplicate names error. NULL timeou disables it. mixture_weighted_starts is the number of seeded random starts for occupancy-weighted mixtures; the highest log-likelihood fit is kept. The resolved list is stored in Specification$mixture_control.
- `structure_control`: List controlling the marker-structure reference stored at finalize for codelink[=ProjectCluster]ProjectCluster()'s structure test and codelink[=CompareClusterStructure]CompareClusterStructure(): codeenabled (default codeTRUE), codemethod (code"spearman"), coden_splits (no-shift splits, 200), codeprobs (0.95) and codeseed. Stored in codeModelInfo_SOM$ProjectionReference$structure.
- `...`: Arguments passed to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Returns:** A list of class code"Pipeline_SOM_MClust" with components: itemize item codemethod, codevars_used, codeZScoreType, codeZScoreObject, codeZScoreVars, codeClusterVariableName item codeDataWithClusters: original codedf with canonical cluster, hard/soft assignment, soft membership, and boundary diagnostic columns appended item codeDataWithClusters$SOM_Distance_CrossFit: held-out Euclidean distances from independent fold maps. Incomplete rows remain NA. codeSOM_Distance_Training retains in-sample distances. ProjectionReference$selected_reference identifies the training default. ProjectionReference$crossfit contains folds and seed (calibration controls), distances (.row_id, fold, SOM_Distance_CrossFit), residuals (.row_id and Resid_* columns), variable_contribution (including median_sq_residual, the median squared residual per variable), and no_shift_benchmark (Fold, N, ReferenceN, DistanceShift, DistanceDistribution): descriptive fold-versus-remainder diagnostics only, not no-shift ranges. Projection computes size-matched bootstrap ranges without map-training uncertainty. item codeModelFit$boundary_summary: BoundaryReason, N and Share among complete participants. codeModelFit$boundary_threshold_grid gives Margin, Entropy and BoundaryPct for 15 threshold combinations. BoundaryPct is a 0-1 share, displayed as percent only. The original 15 rows and order are preserved; an absent model-threshold pair is appended once. Defaults 0.20 / 0.60 are review conventions, not estimates. item codeModelInfo_SOM$diagnostics: map_quality (one-row tibble of quantization error, variance captured, topographic error and sparse node counts/shares), u_matrix (NodeID and U), and border_alignment (border/interior mean U, difference and one-sided 999-permutation p-value, conditional on permutations with both border and interior nodes; ValidPermutations reports that count). item codeModelInfo_MClust$ahp_sensitivity: weight schemes, normalized weights, top candidate and rank of the current recommendation. codeBoundaryPct in the fit table is the share of complete boundary participants (0--1). item codefit_plot: the candidate review drawn by codelink[=PlotClusterFitReview]PlotClusterFitReview(): AIC, BIC, entropy and boundary % against k by model family, plus mean ARI across refits when stability is run and the BLRT p-value when bootstraps are requested. The recommendation remains in the table and ineligible candidates are marked. item codeModelInfo_SOM: list with codesom_model, codesom_codes, codesom_grid, codesom_grid_info, codegrid_screen (the codelink[=ScreenSOMGrid]ScreenSOMGrid() result when the grid was chosen automatically, otherwise NULL), codetraining_variable_summary, codeSOMFit (distance diagnostics, baselines, and per-cluster flags), codeplots (aweSOM plots) item codeModelInfo_MClust: list with codemixture_models, codefit_table, codeAHP information, and codediagnostics for LPA warnings, failures, runtimes, and preprocessing item codeStability: subsample replicate, cluster recovery, and summary tables when codestability_resamples > 0 item codeModelFit: list with codenode (one row per SOM node: its prototype, Mclust posterior probabilities codeNodeProb_*, codeCluster, codeNodeN training participants, and codeFlag_BorderNode, TRUE when a neighbouring node on the map belongs to another cluster), and probability plots. Person-level mapping and probabilities are in DataWithClusters. codelink[=PlotSOMMap]PlotSOMMap() draws the node table on the map.

**See also:** None documented.

## `Pipeline_SOMClust`

**Purpose:** SOM + latent profile clustering pipeline (with AHP and distance baselines)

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

Pipeline_SOM_MClust(...)

Pipeline_SOMClust(...)

CreateSOMClusterModel(...)
```

**Description:** End-to-end pipeline to: itemize item Standardize variables using SciDataReportR::CreateZScoreObject() or a supplied Z-score object. item Fit a Self-Organizing Map (SOM; kohonen) on complete cases. item Generate aweSOM visualizations (Circular, Line, Cloud) with optional relabeling using variable labels from the original data frame. item Cluster the SOM node prototypes (each node's representative profile) with Gaussian mixtures (tidyLPA's mclust backend). item In codemethod = "exploratory", fit a grid of models and select a recommended solution with a composite index: AHP-weighted z-scores of AIC, BIC, entropy and, when stability is run, reproducibility. item In codemethod = "finalize", fit a user-specified model and number of profiles. item Map node-level clusters and posterior probabilities back to individuals. item Store training variable summaries used later to quantify whether projected cohorts fall outside the original training range. This supports a train once, project many clinical phenotyping workflow: learn phenotype structure in a training cohort, then project new cohorts into the fixed phenotype space without reclustering. Ideal use: correlated continuous clinical or biomarker measures where a topology-preserving map is clinically informative before model-based profiles. Missing data: itemize item SOM and clustering are fit only on rows with complete Z-scores. item The returned codeDataWithClusters has exactly the original rows and columns plus canonical-cluster and hard/soft confidence columns; rows not used in SOM/LPA get NA for every assignment diagnostic. item The returned codeDataWithClusters is also full length, preserving one row per input row with NA posterior probabilities for rows excluded from SOM/LPA. Z-score behavior: itemize item codeZScoreType = "Center and Scale"/"Center Only"/"Scale Only" computes Z-scores from codedf via codeCreateZScoreObject(). item codeZScoreType = "ZScoreObj" projects Z-scores using an external codeZScoreObj via codeProjectZScore(). item codeZScoreType = "PreZScored" uses existing Z-score columns in codedf as-is and does not re-zscore. Readable SOM + Mclust workflow wrapper for codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(). Compatibility wrapper for codelink[=Pipeline_SOM_MClust]Pipeline_SOM_MClust(). Deprecated alias for codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateClusterModel_SOM_MClust`, `Pipeline_SOM_MClust`, `CreateSOMClusterModel`

**Arguments**
- `data`: Data frame containing the variables to be used in SOM and clustering.
- `variables`: Optional character vector of variable names. If NULL, numeric variables are auto-detected using codeSciDataReportR::getNumVars(df, Ordinal = FALSE). In codeZScoreType = "PreZScored", this can also be NULL if you supply codeZScoreVars or if Z-score columns can be auto-detected by prefix.
- `method`: One of code"exploratory" (default) or code"finalize". In code"exploratory", a grid of models is fit and AHP chooses the recommended solution. In code"finalize", the user must specify codefinal_k and codefinal_model.
- `k_range`: Integer vector of numbers of clusters/profiles to consider in exploratory mode. Default code2:10.
- `models`: Case-insensitive Mclust names (EEI, VVI, EEE, VVV) or IDs. Integer vector of model specifications for tidyLPA's mclust backend. Model 1 uses equal variance and zero covariance; model 2 uses varying variance and zero covariance; model 3 uses equal variance and equal covariance; and model 6 uses varying variance and varying covariance. Zero-covariance models assume conditional independence between variables within each cluster. Equal parameters are shared across clusters; varying parameters are cluster-specific. Supported values and the default are codec(1, 2, 3, 6). Models 4 and 5 require OpenMx and are intentionally unsupported.
- `final_k`: Integer; number of profiles for codemethod = "finalize".
- `final_model`: Case-insensitive Mclust name or integer ID. Integer; model specification for codemethod = "finalize" (should be one of codemodels).
- `ClusterVariableName`: Name of the cluster column in the output. Defaults to code"Cluster". If this column already exists in codedf, it is overwritten (with a message).
- `ZScoreType`: One of: itemize item code"Center and Scale" (default) item code"Center Only" item code"Scale Only" item code"ZScoreObj" (use an existing ZScore object) item code"PreZScored" (use existing Z-score columns in df as-is)
- `ZScoreObject`: Optional ZScoreObj (from codeCreateZScoreObject() or codeProjectZScore()) to use when codeZScoreType = "ZScoreObj".
- `som_xdim, som_ydim`: Optional integers for SOM grid dimensions. If NULL (and no codemap_from), the grid is chosen from the map alone by codelink[=ScreenSOMGrid]ScreenSOMGrid() before any mixture is fitted, so no value of k and no covariance model influences it: a floor of 3 nodes per clustering variable and a ceiling from sparse nodes, measurement noise and the node cap. The nominal 30-nodes-per-variable cap is raised to include the target; only an explicit max_nodes can reduce it below the target. The 5 * sqrt(n) target is moved into that range. The screen is returned in codeModelInfo_SOM$grid_screen; review it with codeplot() and override the choice by supplying both dimensions. Explicit dimensions are never resized; a warning is given when they fall below the 3-nodes-per-variable floor.
- `map_from`: Optional exploratory codePipeline_SOM_MClust object. In a finalized fit, reuse only its resolved dimensions, topology, neighbourhood, and SOM seed. Clustering-variable names and order must match. Training preprocessing is deliberately recomputed on codedata; pass codeZScoreType = "ZScoreObj" to reuse scaling explicitly.
- `grid_screen_args`: Named automatic-screen overrides: sides = NULL; refits = NULL (5, or 3 above 5000 complete people); jitter_sd = 0.25; reliability = NULL; noise_sd = NULL (measurement noise defaults to 0.25 independently of jitter; reliability gives sqrt(1 - reliability)); min_nodes_per_variable = 3; max_nodes_per_variable = 30; max_nodes = NULL; max_one_person_prop = 0.10; max_empty_prop = 0.05; low_density_n = 3L; pair_sample = 20000L; trust_sample = 1000L; trust_k = 10L; select = "target"; progress = FALSE; cores = 1L (inherits stability_cores when supplied). Seed, topology, neighbourhood and epochs come from the model. Ignored with explicit dimensions or map_from.
- `som_topo`: SOM topology for codekohonen::somgrid(), default code"hexagonal".
- `som_neigh`: SOM neighbourhood function, default code"gaussian".
- `som_epochs`: Positive integer batch SOM training epochs, also used for grid screening and stability refits. Default 100.
- `node_weighting`: Whether SOM nodes enter the mixture with equal map-space weight (code"uniform", default) or their training participant occupancy (code"occupancy"). Occupancy weighting supports Models 1--3 only.
- `assignment`: Participant phenotype definition: code"hard" maps the Mclust class of the best-matching SOM node; code"soft" sums the Mclust node posterior probabilities across nearby SOM nodes and chooses the largest participant-level probability. Both outputs are always retained; the default code"soft" controls the canonical codeCluster.
- `soft_n_nodes`: Number of nearest SOM nodes used by soft projection. Their inverse-squared standardized-feature distances are normalized to proximity weights. Default code3.
- `soft_kernel`: Soft assignment kernel: inverse squared distance (default) or Gaussian. Inverse is fuzzy k-nearest neighbours over prototypes with fuzzifier 2 (Keller, Gray and Givens, 1985).
- `soft_bandwidth`: Positive Gaussian bandwidth. NULL uses the median training distance to the closest node, with 1 used for a zero median. The resolved bandwidth is stored in Specification$projection and reused by projection; refits resolve their own bandwidth.
- `boundary_margin_threshold`: Minimum difference between the largest and second-largest soft class probabilities before a participant is flagged as a boundary participant. Default code0.20.
- `boundary_entropy_threshold`: Maximum normalized soft-membership entropy before a participant is flagged as a boundary participant. Default code0.60. A flag is set if either boundary criterion is met.
- `cluster_order`: How finalized clusters are numbered: code"model" (default) keeps the mixture's own order, which matches earlier versions; code"size" renumbers them largest first (by map nodes) so numbering does not depend on the mixture's arbitrary component order. Mixture parameters in codeModelInfo_MClust keep the mixture's order; codeModelInfo_MClust$cluster_order maps one to the other.
- `Relabel`: Logical; if TRUE (default), aweSOM plots are relabeled using variable labels from the emphoriginal codedf (via Hmisc or sjlabelled when available) by stripping the Z-score prefix.
- `ZScorePrefix`: Character prefix used for Z-score columns when codeZScoreType = "PreZScored". Default code"Z_".
- `ZScoreVars`: Optional character vector of Z-score column names to use when codeZScoreType = "PreZScored". If NULL, the function attempts to infer them from codevariables or by detecting columns starting with codeZScorePrefix.
- `id_var`: Optional character scalar. If provided and present in codedf, this column is carried into codeDataWithClusters for convenience.
- `model_min_nodes_per_cluster`: Optional warning threshold for average SOM nodes per requested cluster. NULL (default) disables this check.
- `model_min_nodes_per_variable`: Positive eligibility threshold in SOM nodes per clustering variable (default 3). A candidate is ineligible when the map has fewer than this many nodes per variable entering the mixture, or fewer nodes than free mixture parameters (over-parameterized).
- `mixture_min_node_people`: Minimum number of training participants a SOM node must hold to enter the node-level mixture fit. Default code0 fits every node. Use code1 to leave empty nodes out, so unoccupied map regions do not count as observations in AIC/BIC. Nodes left out are classified afterwards by the fitted mixture model, so every node still carries a phenotype and posterior probabilities for projection.
- `min_cluster_prop`: Smallest-cluster share used only for Flag_SmallCluster (default 0.05). It never affects eligibility, AHP or recommendation. Five percent can still represent many people in a large sample.
- `criteria_weights`: Composite selection weights. NULL gives equal weights over AIC, BIC and Entropy, adding Reproducibility when stability runs. Accepted criteria are AIC, BIC, Entropy, Reproducibility, Posterior and Boundary. Posterior and Boundary are opt-in; Boundary favors fewer boundary people. Supply a named non-negative vector with positive total, or a square positive reciprocal pairwise matrix with matching criterion row/column names. The matrix's principal eigenvector supplies AHP weights; Saaty's consistency ratio warns above 0.10. Reproducibility requires positive stability_resamples.
- `crossfit_folds`: Balanced distance-calibration folds (default 5). Must be an integer from 2 through the complete training count. Only the returned model is calibrated; candidate, grid-screen and stability fits are excluded. Each fold refits a map with the same grid size, topology and epochs on the remaining people, initialized from those rows only. Held-out distances calibrate NoveltyP, training novelty ranks and no-shift ranges; held-out residuals supply the variable-drift reference. Preprocessing is fitted once on full training data and held fixed within folds. Grid size is not selected again and mixtures are not refitted. NoveltyP is a cross-fitted empirical novelty p-value (conformal-style): projected people use the final full-data map, unlike held-out references. Split-conformal finite-sample validity is not guaranteed; calibration is empirical. See codelink[=CheckNoveltyCalibration]CheckNoveltyCalibration().
- `stability_resamples`: Number of 90% participant subsample refits used to assess reproducibility for every successful exploratory candidate. Subsamples are drawn without replacement and reuse the reference model's resolved SOM grid dimensions and the reference SOM seed. Each refit maps the complete reference cohort before scoring participant assignments. Defaults to code0 (disabled); use code30 for an exploratory stability screen.
- `stability_type`: codesubsample (default), codeseed, or both. Seed refits retain every participant, vary SOM and mixture seeds from seed_stability, and keep the grid fixed. With both types, AHP reproducibility is the mean of their two mean ARIs (subsampling uses the primary retained fraction). Stability tables include StabilityType; cluster_recovery_summary holds per-cluster MeanJaccard by type. Only mean ARI is summarized.
- `stability_candidates`: Which candidates receive subsample stability: code"all" (default) or code"best_per_k", the highest-ranked candidate (by the composite index without reproducibility, eligible first) at each number of profiles, so stability can inform the choice of k across the whole range. Candidates without stability keep codeNA reproducibility and are not recommended.
- `stability_top_n`: Optional integer. When supplied, stability is estimated only for the top codestability_top_n candidates ranked by the composite index without reproducibility (eligible candidates first); the others keep codeNA stability and are not recommended. Use it to screen a large candidate grid, e.g. codestability_top_n = 5.
- `stability_fractions`: Shares retained in subsample stability refits, drawn without replacement (default 0.90 retains 90% and leaves out 10%). Used only when stability_resamples > 0 and subsample stability is requested; seed-only refits retain all complete people.
- `stability_progress`: Logical; if TRUE, print subsample progress messages.
- `stability_cores`: Number of workers for stability refits. codeNULL uses a conservative estimate based on CPU, refit count, and memory: the smaller of 50% physical RAM and 75% currently available RAM. Explicit values are retained up to the scheduler/CPU limit and warn if their estimated memory exceeds that budget. Each worker holds a refit in memory.
- `seed`: Integer root seed (default 23492L), saved only in Specification$seed. Derived SOM, mixture, cross-fit and stability seeds are stored only in Specification$seeds: seed, seed - 841100, seed + 2, and seed + 1, reduced modulo the largest R integer. map_from retains its saved SOM seed.
- `mixture_control`: Named list of engine overrides: mixture_progress = FALSE, mixture_em_itmax = 1000L, mixture_em_tol = 1e-05, mixture_weighted_starts = 10L, mixture_bootstrap_n = 0L, mixture_timeout_seconds = 120, mixture_drop_zero_sd = TRUE, mixture_zero_sd_tol = 1e-08, skip_model_after_n_failures = 2L, slow_fit_seconds = 120. Unknown or duplicate names error. NULL timeou disables it. mixture_weighted_starts is the number of seeded random starts for occupancy-weighted mixtures; the highest log-likelihood fit is kept. The resolved list is stored in Specification$mixture_control.
- `structure_control`: List controlling the marker-structure reference stored at finalize for codelink[=ProjectCluster]ProjectCluster()'s structure test and codelink[=CompareClusterStructure]CompareClusterStructure(): codeenabled (default codeTRUE), codemethod (code"spearman"), coden_splits (no-shift splits, 200), codeprobs (0.95) and codeseed. Stored in codeModelInfo_SOM$ProjectionReference$structure.
- `...`: Arguments passed to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Returns:** A list of class code"Pipeline_SOM_MClust" with components: itemize item codemethod, codevars_used, codeZScoreType, codeZScoreObject, codeZScoreVars, codeClusterVariableName item codeDataWithClusters: original codedf with canonical cluster, hard/soft assignment, soft membership, and boundary diagnostic columns appended item codeDataWithClusters$SOM_Distance_CrossFit: held-out Euclidean distances from independent fold maps. Incomplete rows remain NA. codeSOM_Distance_Training retains in-sample distances. ProjectionReference$selected_reference identifies the training default. ProjectionReference$crossfit contains folds and seed (calibration controls), distances (.row_id, fold, SOM_Distance_CrossFit), residuals (.row_id and Resid_* columns), variable_contribution (including median_sq_residual, the median squared residual per variable), and no_shift_benchmark (Fold, N, ReferenceN, DistanceShift, DistanceDistribution): descriptive fold-versus-remainder diagnostics only, not no-shift ranges. Projection computes size-matched bootstrap ranges without map-training uncertainty. item codeModelFit$boundary_summary: BoundaryReason, N and Share among complete participants. codeModelFit$boundary_threshold_grid gives Margin, Entropy and BoundaryPct for 15 threshold combinations. BoundaryPct is a 0-1 share, displayed as percent only. The original 15 rows and order are preserved; an absent model-threshold pair is appended once. Defaults 0.20 / 0.60 are review conventions, not estimates. item codeModelInfo_SOM$diagnostics: map_quality (one-row tibble of quantization error, variance captured, topographic error and sparse node counts/shares), u_matrix (NodeID and U), and border_alignment (border/interior mean U, difference and one-sided 999-permutation p-value, conditional on permutations with both border and interior nodes; ValidPermutations reports that count). item codeModelInfo_MClust$ahp_sensitivity: weight schemes, normalized weights, top candidate and rank of the current recommendation. codeBoundaryPct in the fit table is the share of complete boundary participants (0--1). item codefit_plot: the candidate review drawn by codelink[=PlotClusterFitReview]PlotClusterFitReview(): AIC, BIC, entropy and boundary % against k by model family, plus mean ARI across refits when stability is run and the BLRT p-value when bootstraps are requested. The recommendation remains in the table and ineligible candidates are marked. item codeModelInfo_SOM: list with codesom_model, codesom_codes, codesom_grid, codesom_grid_info, codegrid_screen (the codelink[=ScreenSOMGrid]ScreenSOMGrid() result when the grid was chosen automatically, otherwise NULL), codetraining_variable_summary, codeSOMFit (distance diagnostics, baselines, and per-cluster flags), codeplots (aweSOM plots) item codeModelInfo_MClust: list with codemixture_models, codefit_table, codeAHP information, and codediagnostics for LPA warnings, failures, runtimes, and preprocessing item codeStability: subsample replicate, cluster recovery, and summary tables when codestability_resamples > 0 item codeModelFit: list with codenode (one row per SOM node: its prototype, Mclust posterior probabilities codeNodeProb_*, codeCluster, codeNodeN training participants, and codeFlag_BorderNode, TRUE when a neighbouring node on the map belongs to another cluster), and probability plots. Person-level mapping and probabilities are in DataWithClusters. codelink[=PlotSOMMap]PlotSOMMap() draws the node table on the map.

**See also:** None documented.

## `Plot2GroupStats`

**Purpose:** Plot & Summarize Group Stats via MakeComparisonTable (BH q from p; SHAPE by p; COLOR by Category (vector or data frame); stable point size; palette via paletteer)

**Canonical usage**
```r
Plot2GroupStats(
  data,
  variables,
  VariableCategories = NULL,
  impClust,
  normalClust,
  group_var,
  missing_threshold = 0.8,
  max_levels = 10,
  label_q = 0.05,
  x_axis = c("signed_logp", "signed_effect", "effect", "logp"),
  sort_by = c("q", "p", "effect", "signed_logp", "signed_effect", "none"),
  mct_args = list(),
  palette = NULL,
  point_size = 3.5,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Plot & Summarize Group Stats via MakeComparisonTable (BH q from p; SHAPE by p; COLOR by Category (vector or data frame); stable point size; palette via paletteer)

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: data.frame
- `variables`: character vector of variables to analyze
- `VariableCategories`: optional: itemize item data frame with columns Variable, Category; OR item vector of categories (named by variable OR unnamed aligned to codeVariables)
- `impClust, normalClust`: labels for the two groups (impClust plotted to the RIGHT for signed axes)
- `group_var`: column name in codeData holding the group labels
- `missing_threshold`: drop vars with > this fraction missing (default 0.80)
- `max_levels`: drop factors with > this many levels (default 10)
- `label_q`: label threshold using q (default 0.05)
- `x_axis`: one of c("signed_logp","signed_effect","effect","logp")
- `sort_by`: one of c("q","p","effect","signed_logp","signed_effect","none")
- `mct_args`: list of extra args to SciDataReportR::MakeComparisonTable(); e.g., AddEffectSize=TRUE
- `palette`: Optional paletteer palette string for category colors. When codeNULL (the default), the SciDataReportR palette is used. Passing a paletteer string such as code"pals::alphabet" still works as before.
- `point_size`: numeric constant for point size (default 3.5)
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `GroupVar`: strongDeprecated (since 19.15.0). Use codegroup_var instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** list(plot=ggplot, table=gtsummary, pvaltable=data.frame, data_used=tibble)

**See also:** None documented.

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
  Ordinal = FALSE,
  min_n = 4,
  eps = 1e-08,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** This function plots the relationship between continuous and categorical variables using ANOVA or Kruskal-Wallis tests. It generates a "heatmap" with points colored and shaped based on statistical significance and effect size. When generalized eta-squared is unavailable, raw p-values are colored with codelink[=scale_color_pvalue]scale_color_pvalue(); the FDR-corrected plot uses adjusted p-values.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the variables of interest.
- `CatVars`: Character vector of categorical variable names.
- `ContVars`: Character vector of continuous variable names.
- `covariates`: Optional character vector of covariate names for ANCOVA analysis.
- `Relabel`: Logical indicating whether to relabel variables with their labels (default is TRUE).
- `Parametric`: Logical indicating whether to use parametric (ANOVA) or non-parametric (Kruskal-Wallis) tests (default is TRUE).
- `Ordinal`: Logical, indicating whether ordinal variables should be considered.
- `min_n`: Minimum number of complete observations required for a tested relationship.
- `eps`: Small positive value used to avoid zero-size plotting artifacts.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `fdr_scope`: Either code"matrix" (default) or code"per_outcome", passed to codelink[=ApplyFDRCorrection]ApplyFDRCorrection(). code"matrix" corrects across all p-values at once (historical behavior). code"per_outcome" corrects separately within each outcome: outcomes are the continuous variables (codeContVars).
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Covariates`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list containing three ggplot objects: p (scatter plot without multiple comparison correction), p_FDR (scatter plot with FDR correction), and pvaltable (data frame of p-values and significance).

**See also:** None documented.

## `PlotAssociations`

**Purpose:** Plot Associations

**Canonical usage**
```r
PlotAssociations(
  data,
  Var1,
  Var2,
  Ordinal = FALSE,
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** This function generates scatter plots or box plots to visualize the relationship between two variables.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the variables of interest.
- `Var1`: The name of the first variable.
- `Var2`: The name of the second variable.
- `Ordinal`: Logical, indicating whether ordinal variables should be included.
- `IncludeTrendSymbol`: Logical; append a plus sign to a nominal-trend subtitle.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A ggplot object representing the relationship between the variables.

**See also:** None documented.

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
  AdjustMethod = "fdr",
  Alpha = 0.05,
  Relabel = TRUE,
  codebook = NULL,
  RemoveXAxisLabels = TRUE,
  InteractiveLabels = TRUE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Fits a separate linear model for every predictor and displays the resulting standardized regression coefficients with 95% confidence intervals. This is the continuous-outcome companion to codelink[=PlotZScore]PlotZScore(): use it to compare the direction and magnitude of associations across a panel of predictors.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the outcome, predictors, and covariates.
- `predictor_vars`: Nonempty character vector of numeric predictor names.
- `outcome_var`: Character string naming a numeric continuous outcome.
- `covariates`: Optional character vector of covariate names. Covariates are included without automatic standardization.
- `VariableCategories`: Optional categories for the predictors. Supply a vector corresponding to codepredictor_vars, a named vector keyed by predictor name, or a data frame with codeVariable and codeCategory columns.
- `Sort`: Variable ordering. One of code"original", code"pvalue", code"fdr", code"effect", code"within_category_pvalue", or code"within_category_effect".
- `AdjustMethod`: Multiple-testing method passed to codelink[stats:p.adjust]stats::p.adjust().
- `Alpha`: Numeric significance threshold recorded in the returned metadata. Significance does not control plot color.
- `Relabel`: Logical. If codeTRUE, display labels are resolved from the supplied codebook, then variable label attributes, with variable names as the fallback.
- `codebook`: Optional data frame containing codeVariable and codeLabel.
- `RemoveXAxisLabels`: Logical. If codeTRUE, x-axis labels are hidden.
- `InteractiveLabels`: Logical. If codeTRUE, the point layer contains a codetext aesthetic for codeplotly::ggplotly(..., tooltip = "text").
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A named list with three elements: describe itemcodePlotA ggplot object showing standardized betas and 95% CIs. itemcodeResultsTableA tibble with one successfully analyzed predictor per row and columns codeVariable, codeLabel, codeCategory, codeBeta, codeSE, codeCILow, codeCIHigh, codePValue, codeFDR, codeN, codeR, codeAdjustedR, and codeTooltip. itemcodeMetadataA named list describing the outcome, requested and analyzed predictors, covariates, adjustment method, alpha threshold, sorting mode, confidence level, and number of fitted models.

**See also:** None documented.

## `PlotBlandAltman`

**Purpose:** Plot Bland-Altman Agreement Plot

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

**Description:** Generates a Bland-Altman plot to visualize the agreement between two variables.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables to compare.
- `Variable1`: The name of the first variable (as a string) to compare.
- `Variable2`: The name of the second variable (as a string) to compare.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list containing: itemplotA ggplot2 object of the Bland-Altman plot. itemstatsA list of Bland-Altman statistics from the BlandAltmanLeh package.

**See also:** None documented.

## `PlotCategoricalDistributions`

**Purpose:** Plot categorical distributions

**Canonical usage**
```r
PlotCategoricalDistributions(
  data,
  variables = NULL,
  Relabel = TRUE,
  TreatOrdinalAs = "Categorical",
  LabelType = "percent",
  MissingLabel = "Missing"
)
```

**Description:** This function creates plots to visualize the distributions of categorical variables in a dataframe.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataframe containing the variables to be plotted.
- `variables`: Optional. A character vector specifying the names of the categorical variables to be plotted. If NULL, categorical variables are automatically detected.
- `Relabel`: Logical. If TRUE, missing labels in the dataframe are replaced with column names as labels for plotting.
- `Ordinal`: Deprecated logical compatibility option; use codeTreatOrdinalAs instead.
- `TreatOrdinalAs`: How ordinal variables are handled. This categorical plot accepts code"Categorical" or code"Exclude".
- `LabelType`: Character. Either "percent" or "count", indicating what should be shown on the x-axis and inside the bars.
- `MissingLabel`: Character label to use for missing values.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.

**Returns:** A ggplot object visualizing the distributions of categorical variables.

**See also:** None documented.

## `PlotCatInteractionEffectsMatrix`

**Purpose:** Plot Categorical Interaction Effects Matrix

**Canonical usage**
```r
PlotCatInteractionEffectsMatrix(
  data,
  predictor_vars,
  outcome_vars = NULL,
  xVarLabels = NULL,
  yVarLabels = NULL,
  interVar,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** This function calculates and visualizes the interaction effects between categorical variables.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataset containing the variables.
- `predictor_vars`: A character vector of the names of the x-axis categorical variables.
- `outcome_vars`: A character vector of the names of the y-axis categorical variables. Defaults to NULL, in which case it takes the same values as xVars.
- `xVarLabels`: A character vector of labels for the x-axis variables. Defaults to NULL, in which case it takes the same values as xVars.
- `yVarLabels`: A character vector of labels for the y-axis variables. Defaults to NULL, in which case it takes the same values as yVars.
- `interVar`: The name of the interaction variable.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `xVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `fdr_scope`: Either code"matrix" (default) or code"per_outcome", passed to codelink[=ApplyFDRCorrection]ApplyFDRCorrection(). code"matrix" corrects across all interaction p-values at once (historical behavior). code"per_outcome" corrects separately within each y-axis variable (codeoutcome_vars).
- `yVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list containing matrices of interaction coefficients, p-values, ggplot objects for visualizations, and tables of FDR-corrected p-values.

**See also:** None documented.

## `PlotChiSqCovar`

**Purpose:** Plot Chi-Square Tests for Categorical Associations (optionally stratified by covariates)

**Canonical usage**
```r
PlotChiSqCovar(
  data,
  predictor_vars,
  outcome_vars,
  covariates = NULL,
  Relabel = TRUE,
  Ordinal = TRUE,
  min_n = 4,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Conducts Chi-square tests between sets of categorical variables and visualizes the results. NOTE: Chi-square tests do not natively "adjust" for covariates. If codecovars are provided, this function can (optionally) run tests emphwithin strata (each combination of covariate levels), and combine p-values across strata (Fisher's method) for a single summary p-value per pair. If you need true covariate adjustment, use regression-based models (logistic/multinomial).

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data.frame containing the dataset.
- `predictor_vars`: Character vector of x-axis categorical variables.
- `outcome_vars`: Character vector of y-axis categorical variables. If NULL, uses xVars.
- `covariates`: Optional character vector of covariate variables used for stratification (not adjustment).
- `Relabel`: Logical; whether to use variable labels (sjlabelled) in the plot.
- `Ordinal`: Logical; included for backward compatibility (currently unused here).
- `min_n`: Minimum number of complete observations required for a tested association.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `xVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `yVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `fdr_scope`: Either code"matrix" (default) or code"per_outcome", passed to codelink[=ApplyFDRCorrection]ApplyFDRCorrection(). code"matrix" corrects across all p-values at once (historical behavior). code"per_outcome" corrects separately within each outcome: outcomes are the y-axis variables (codeoutcome_vars).
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `covars`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list with: itempggplot for unadjusted p-values itempvaltablewide table of unadjusted p-values itemp_FDRggplot for FDR-adjusted p-values itempvaltable_FDRwide table of FDR-adjusted p-values itemdetailslong table with diagnostics (n, warnings, strata info)

**See also:** None documented.

## `PlotClusterBoxplot`

**Purpose:** Plot cluster boxplots by variable

**Canonical usage**
```r
PlotClusterBoxplot(
  data,
  ClusterVar,
  variables,
  codebook = NULL,
  Scale = FALSE,
  ScoreType = c("auto", "z", "t", "raw"),
  ReferenceLines = c("auto", "z", "t", "none"),
  ClusterLabel = c("n_percent", "n", "none"),
  Relabel = TRUE,
  FillTitle = "Test",
  Palette = NULL,
  YLabel = NULL,
  BoxplotWidth = 0.75,
  OutlierSize = 0.8,
  BaseSize = 14
)
```

**Description:** Create grouped cluster boxplots where clusters are shown on the x-axis and selected variables are shown as filled boxplots within each cluster. This is useful for visualizing cognitive, clinical, biomarker, or domain profiles across discovered clusters or subgroup solutions.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `ClusterVar`: Character string naming the cluster/grouping variable.
- `variables`: Character vector of variable names to plot.
- `codebook`: Optional codebook data frame with columns codeVariable and codeLabel.
- `Scale`: Logical. If codeTRUE, variables are z-scored across all participants before plotting. Default is codeFALSE.
- `ScoreType`: Character. One of code"auto", code"z", code"t", or code"raw". Used for axis labeling and reference-line defaults.
- `ReferenceLines`: Character. One of code"auto", code"z", code"t", or code"none". If code"auto", z-score reference lines are added only when codeScale = TRUE. If code"z", lines are added at code-1, code-0.5, code0, code0.5, and code1. If code"t", lines are added at code40, code45, code50, code55, and code60. If code"none", no reference lines are added so users can customize overlays manually using additional ggplot layers.
- `ClusterLabel`: Character. One of code"n_percent", code"n", or code"none". code"n_percent" adds cluster sample size and percent to the x-axis label. code"n" adds only sample size. code"none" uses only the cluster name/value.
- `Relabel`: Logical. If codeTRUE, variable labels are used when available. Labels are pulled first from codeCodebook, then from variable label attributes. Default is codeTRUE.
- `FillTitle`: Character string used as the fill legend title. Default is code"Test".
- `Palette`: Optional character vector of colors used for the fill scale. If codeNULL, a stable 20-color default palette is used. If more than 20 variables are plotted, colors are interpolated from the default palette so the function does not fail.
- `YLabel`: Optional y-axis label. If codeNULL, an appropriate label is chosen automatically from codeScale and codeScoreType.
- `BoxplotWidth`: Numeric width passed to codeggplot2::geom_boxplot(). Default is code0.75.
- `OutlierSize`: Numeric size of outlier points. Default is code0.8.
- `BaseSize`: Base font size for the plot theme. Default is code14.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `Codebook`: strongDeprecated (since 19.15.0). Use codecodebook instead.

**Returns:** A codeggplot object.

**See also:** None documented.

## `PlotClusterCentreHeatmap`

**Purpose:** Plot cluster centre profiles as a heatmap

**Canonical usage**
```r
PlotClusterCentreHeatmap(
  centers,
  variable_labels = NULL,
  title = "Cluster centre profiles",
  value_label = "Centre",
  cluster_rows = FALSE,
  cluster_columns = FALSE
)

PlotClusterCentreProfile(
  centers,
  variable_labels = NULL,
  title = "Cluster centre profiles",
  value_label = "Centre"
)
```

**Description:** Cluster centres across clustering variables. Values are the centres in the frozen analysis scale, so a centred and scaled model reads directly as standard deviations from the cohort mean. codePlotClusterCentreProfile() shows the same centres as connected lines, which reads more like the SOM line map when variables have a meaningful order.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `PlotClusterCentreProfile`

**Arguments**
- `centers`: Matrix or data frame of cluster centres, one row per cluster.
- `variable_labels`: Optional display labels for the columns.
- `title`: Plot title.
- `value_label`: Legend title describing the centre scale.
- `cluster_rows, cluster_columns`: Logical; cluster heatmap rows and columns.

**Returns:** A codeggplot object, or codeNULL when centres are unavailable.

**See also:** None documented.

## `PlotClusterCentreProfile`

**Purpose:** Plot cluster centre profiles as a heatmap

**Canonical usage**
```r
PlotClusterCentreHeatmap(
  centers,
  variable_labels = NULL,
  title = "Cluster centre profiles",
  value_label = "Centre",
  cluster_rows = FALSE,
  cluster_columns = FALSE
)

PlotClusterCentreProfile(
  centers,
  variable_labels = NULL,
  title = "Cluster centre profiles",
  value_label = "Centre"
)
```

**Description:** Cluster centres across clustering variables. Values are the centres in the frozen analysis scale, so a centred and scaled model reads directly as standard deviations from the cohort mean. codePlotClusterCentreProfile() shows the same centres as connected lines, which reads more like the SOM line map when variables have a meaningful order.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `PlotClusterCentreHeatmap`

**Arguments**
- `centers`: Matrix or data frame of cluster centres, one row per cluster.
- `variable_labels`: Optional display labels for the columns.
- `title`: Plot title.
- `value_label`: Legend title describing the centre scale.
- `cluster_rows, cluster_columns`: Logical; cluster heatmap rows and columns.

**Returns:** A codeggplot object, or codeNULL when centres are unavailable.

**See also:** None documented.

## `PlotClusterComposition`

**Purpose:** Plot categorical composition by cluster

**Canonical usage**
```r
PlotClusterComposition(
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

**Description:** Plot categorical composition by cluster

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the categorical variables.
- `variables`: Categorical variable names.
- `cluster`: Cluster assignment vector aligned to codedata.
- `facet_by`: Whether stacked-bar facets represent categorical variables (the default) or clusters.
- `style`: Either code"stacked" for composition bars or code"enrichment" for a cluster-first heatmap of percentage-point differences from the cohort, or "heatmap" for category prevalence (including a cohort reference).
- `positive`: For heatmap only, retain one category (for example "Yes", TRUE or 1); logical and binary numeric variables always use TRUE and 1 when selecting positive categories. NULL shows every observed category.
- `show_cohort`: For heatmap, include the whole clustered cohort (default TRUE).
- `digits`: Decimal places for heatmap percentages (default 0).

**Returns:** A codeggplot object, or codeNULL when no categorical variables are given.

**See also:** None documented.

## `PlotClusterDiagnostic`

**Purpose:** Plot a per-cluster diagnostic value

**Canonical usage**
```r
PlotClusterDiagnostic(individual, value, title = NULL, noise_label = 0L)
```

**Description:** Boxplot of any per-participant diagnostic (posterior probability, distance to centroid, outlier score) split by cluster.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `individual`: Per-participant diagnostic table containing codeCluster.
- `value`: Diagnostic column name.
- `title`: Optional plot title.
- `noise_label`: Cluster value treated as noise, or codeNULL to disable.

**Returns:** A codeggplot object.

**See also:** None documented.

## `PlotClusterFitReview`

**Purpose:** Plot cluster fit-review metrics

**Canonical usage**
```r
PlotClusterFitReview(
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

**Description:** The candidate-model review used to choose the number of clusters: one panel per criterion, one line per model family, with each panel labelled by its preferred direction. A clustering model's own codefit_plot is this figure, so codePlotClusterFitReview(model) and codemodel$plots$fit_plot show the same thing.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `fit_table`: Candidate-model fit table, or a fitted model from a verbCreateClusterModel_*() function (its candidate fit table is used).
- `x`: Candidate-count column name. Defaults to code"Classes", or to code"MinPts" for density-based tables that have no codeClasses column.
- `metrics`: Numeric metric columns to display, in panel order. When codeNULL, the pipeline's review metrics are used (see Details).
- `group`: Optional candidate-family column, such as code"ModelLabel" for Mclust or code"Epsilon" for HDBSCAN. When codeNULL, it is inferred when possible.
- `title`: Plot title.
- `metric_direction`: Optional named character vector giving the preferred direction (code"higher" or code"lower") of metrics, for example codec(BIC = "lower"). It overrides the directions recorded by the clustering pipeline in codeattr(fit_table, "MetricDirection") and the package defaults.
- `ncol`: Number of panel columns (default 1, one metric per row). Use 2 for slides or other wide, short spaces.
- `base_size`: Base font size passed to codelink[ggplot2:theme_bw]ggplot2::theme_bw() (default 11).

**Returns:** A codeggplot object.

**See also:** None documented.

## `PlotClusterMap`

**Purpose:** Plot a two-dimensional cluster review map

**Canonical usage**
```r
PlotClusterMap(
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
- `noise_label`: Cluster value treated as noise, or codeNULL to disable.

**Returns:** A codeggplot object.

**See also:** None documented.

## `PlotClusterSilhouette`

**Purpose:** Plot a silhouette profile

**Canonical usage**
```r
PlotClusterSilhouette(
  silhouette,
  title = "Silhouette profile",
  observation_unit = "Participant"
)
```

**Description:** The classic silhouette profile: one bar per observation, sorted within cluster, with the average silhouette width marked. Bars near zero or below sit closer to a neighbouring cluster than their own.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `silhouette`: A codecluster::silhouette() object or a matrix with codecluster, codeneighbor, and codesil_width columns.
- `title`: Plot title.
- `observation_unit`: Label for the observations represented by bars; defaults to code"Participant". Use code"SOM node" for node clustering.

**Returns:** A codeggplot object, or codeNULL when silhouette widths are unavailable.

**See also:** None documented.

## `PlotClusterSplits`

**Purpose:** Show how participants move between clusters as k increases

**Canonical usage**
```r
PlotClusterSplits(
  object,
  models = NULL,
  k_range = NULL,
  title = "Where participants go as clusters are added"
)
```

**Description:** Answers "as clusters are added, is an existing cluster being split, or are participants reshuffled?" For each model family, participants are followed from the solution with k clusters to the solution with k + 1 clusters and shown as an alluvial plot, with a transition table summarizing each step.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: An exploratory model from codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(), or a data frame whose columns are cluster assignments for the same participants at increasing k (column names such as code"k2", code"k3"; one row per participant; treated as a single model family).
- `models`: Optional integer vector of model families to show (SOM + Mclust objects only). Defaults to every family with at least two consecutive k.
- `k_range`: Optional integer vector restricting the k shown.
- `title`: Plot title.

**Returns:** A list with codeplot (a ggplot) and codetransitions (a tibble with one row per model and step).

**See also:** None documented.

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
  TreatOrdinalAs = "Categorical"
)
```

**Description:** Creates rain-cloud plots (half-violin + box/median + scatter) for one or more continuous variables, with optional group-wise colouring.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables to be plotted.
- `variables`: Character vector of column names to plot.
- `Fill`: Optional column name for grouping.
- `Relabel`: Logical; use variable labels when available.
- `FacetLabelStyle`: One of "auto" (default: the label when the variable has one, otherwise the name), "both", "label_only", "variable_only".
- `ncol`: Number of columns in the facet grid.
- `Ordinal`: Deprecated logical compatibility option; use codeTreatOrdinalAs instead.
- `TreatOrdinalAs`: How ordinal variables are handled. code"Continuous" includes their numeric score; code"Exclude" omits them. code"Both" is not meaningful for this plot and errors.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.

**Returns:** A ggplot object.

**See also:** None documented.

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

**Description:** Computes correlations or partial correlations separately within two independent groups, compares corresponding correlations, and visualizes the between-group difference as a heatmap. Tile color represents codeDeltaR = r_comparison - r_reference, significance stars represent the statistical test comparing the two correlations, and striped tiles indicate correlations with opposite signs between groups.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `predictor_vars`: Character vector of predictor variables. If codeNULL, variable selection is inherited from codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap().
- `outcome_vars`: Optional character vector of outcome variables. If codeNULL, the same variables are used on both axes.
- `group_var`: Character string naming the grouping variable.
- `comparison_group`: Optional level of codegroup_var used as the comparison group. Positive DeltaR values indicate a more positive correlation in this group relative to the reference group.
- `reference_group`: Optional level of codegroup_var used as the reference group.
- `covariates`: Optional character vector of covariates used to calculate partial correlations within each group.
- `method`: Correlation method. Either code"pearson" or code"spearman".
- `Relabel`: Logical indicating whether variable labels should be used when available.
- `TreatOrdinalAs`: Passed to codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap().
- `min_n`: Minimum number of complete observations required for an individual correlation.
- `eps`: Variance tolerance passed to codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap().
- `fdr_scope`: Scope for FDR correction of correlation-comparison tests. One of code"matrix", code"per_outcome", or code"per_predictor".
- `reversal_style`: How correlations with opposite signs should be shown. One of code"outline" (default), code"stripe", or code"none". Stripes are a static-only display option and require codeggpattern.
- `interactive`: Optional interactive output. One of code"none" (default), code"plotly", code"girafe", or code"both". Static ggplots are always retained in codeUnadjusted$plot and codeFDRCorrected$plot; requested widgets are added under codeInteractive.
- `low_color`: Color representing negative DeltaR values.
- `mid_color`: Color representing DeltaR = 0.
- `high_color`: Color representing positive DeltaR values.
- `color_limits`: Limits for the DeltaR color scale. The theoretical range is -2 to 2.
- `cluster_rows, cluster_columns`: Logical; cluster heatmap rows and columns.
- `triangle`: Display "full" (default), "upper", or "lower" half of a symmetric comparison matrix. This affects plots only; returned matrices and Results remain complete.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list containing: describe itemCorrelationsThe original codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap() objects for the comparison and reference groups. itemUnadjustedMatrices and heatmap using raw comparison p-values. itemFDRCorrectedMatrices and heatmap using FDR-adjusted comparison p-values. itemResultsA tibble with one row per correlation pair. itemDirectionReversalLogical matrix indicating opposite correlation signs between groups. itemMetadataComparison settings, group information, and the inferential approximation used. itemInteractiveOptional Plotly and/or ggiraph widgets.

**See also:** None documented.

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

**Description:** Computes correlations or partial correlations and plots a heatmap. Handles: itemize item continuous + categorical covariates item labelled data item non-syntactic names item sparse real-world datasets item ordinal variables item partial correlations via residualization

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: data.frame
- `predictor_vars`: character vector
- `outcome_vars`: character vector
- `covariates`: Optional numeric or categorical covariates. Pearson partial correlations use pair-specific complete cases and residual degrees of freedom coden - rank(design) - 1 (design includes the intercept).
- `method`: pearson/spearman/kendall
- `Relabel`: use labels
- `Ordinal`: Deprecated logical compatibility option; use codeTreatOrdinalAs instead.
- `TreatOrdinalAs`: How ordinal variables are handled. code"Continuous" includes ordinal scores and code"Exclude" omits them.
- `min_n`: minimum complete rows
- `eps`: variance tolerance
- `fdr_scope`: Either code"matrix" (default) or code"per_outcome", passed to codelink[=ApplyFDRCorrection]ApplyFDRCorrection(). With code"matrix", FDR correction is applied across the whole p-value matrix at once (historical behavior). With code"per_outcome", correction is applied separately within each outcome: in this function outcomes are the columns of the p-value matrix, i.e. codeoutcome_vars (codeoutcome_margin = 2).
- `cluster_rows, cluster_columns`: Logical; cluster predictor rows and/or outcome columns from their displayed correlation profiles. Defaults retain the caller-supplied variable order.
- `triangle`: Display code"full" (default), code"upper", or code"lower" half of a symmetric correlation matrix. This affects the plot only; returned matrices remain complete. Triangle display is applied only when the same variables occur on both axes.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `xVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `yVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `covars`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list. codeUnadjusted and codeFDRCorrected each contain coder, codep, codenpairs, and codeplot. The standardized aliases codep (same as codeUnadjusted) and codep_fdr (same as codeFDRCorrected) are also included.

**See also:** None documented.

## `PlotDataAnomalyTrajectories`

**Purpose:** Plot retained histories for longitudinal anomaly review

**Canonical usage**
```r
PlotDataAnomalyTrajectories(
  AnomalyObj,
  participants = NULL,
  variables = NULL,
  TopN = 10
)
```

**Description:** Create ordinary ggplot objects without Plotly or a browser runtime. Highlighted records are review candidates, not confirmed incorrect values. Full retained histories are shown, with separate lines for strata.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `AnomalyObj`: A result from codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies().
- `participants`: Optional vector of participant IDs. NULL selects participants represented by the top-ranked evaluated records (native flags first).
- `variables`: Optional character vector of retained model variable names. NULL uses all model variables.
- `TopN`: Positive integer limiting automatic selection to the first TopN unique candidate records, not the number of visits in each plotted history.

**Returns:** A named list of ggplot objects, one per participant and variable. No plots are saved. Names use participant IDs and codebook-derived labels.

**See also:** codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies() Other data anomalies: codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue(), codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=DetectDataAnomalies]DetectDataAnomalies(), codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies(), codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=SaveDataAnomalyExplorer]SaveDataAnomalyExplorer(), codelink[=SummarizeAnomalyDecisions]SummarizeAnomalyDecisions()

## `PlotDatasetComparison`

**Purpose:** Plot dataset comparison diagnostics

**Canonical usage**
```r
PlotDatasetComparison(
  CompareObj,
  Plot = c("All", "Checks", "SummaryMetrics", "StructureChanges", "VariableChanges",
    "TopChangedVariables"),
  interactive = TRUE,
  TopN = 10
)
```

**Description:** Create diagnostic plots from a codeCompareDatasets() result object. This function visualizes dataset-version changes, including check status, summary metrics, structure changes, and variable-level value changes.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `CompareObj`: A list returned by codeCompareDatasets().
- `Plot`: Character value specifying which plot to return. Options are code"All", code"Checks", code"SummaryMetrics", code"StructureChanges", code"VariableChanges", and code"TopChangedVariables". Default is code"All".
- `interactive`: Logical; if codeTRUE, plots are converted to interactive codeplotly objects using codeplotly::ggplotly(). Default is codeTRUE.
- `TopN`: Integer number of variables or records to preview in plots and hover text. Default is code10.
- `Interactive`: strongDeprecated (since 19.15.0). Use codeinteractive instead.

**Returns:** If codePlot = "All", a named list of plots. Otherwise, a single plot object. Plot objects are either codeggplot objects or codeplotly htmlwidgets, depending on codeInteractive.

**See also:** None documented.

## `PlotDiagnosticLRForest`

**Purpose:** Plot diagnostic likelihood ratios as a forest plot

**Canonical usage**
```r
PlotDiagnosticLRForest(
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

**Description:** Visualizes likelihood ratios calculated by codelink[=DiagnosticLikelihoodRatioTable]DiagnosticLikelihoodRatioTable() without recalculating diagnostic statistics. Each point is a diagnostic test result and its horizontal interval is the likelihood-ratio confidence interval. The logarithmic scale makes reciprocal likelihood ratios equally distant from the neutral value of one.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: An object returned by codelink[=DiagnosticLikelihoodRatioTable]DiagnosticLikelihoodRatioTable(), or a tidy data frame compatible with its codeResults element.
- `result`: Diagnostic result levels to display: code"all", code"positive", or code"negative". Positive and negative selections require the result object.
- `predictor_order`: Predictor ordering: code"original", code"alphabetical", or code"strength". Strength orders predictors by their largest finite absolute log2 likelihood ratio.
- `outcome_order`: Outcome ordering with the same choices.
- `facet_by`: Plot panels by code"outcome" (the default) or code"predictor".
- `facet_strata`: Logical; add strata as facet row groups when present.
- `limits`: Optional numeric vector of two positive, increasing likelihood ratio limits. By default, limits are chosen from finite estimates and confidence intervals while always including one.
- `p_size`: Numeric point size.

**Returns:** A ggplot object. Its codeDiagnosticLRForestData, codeDiagnosticLRForestLimits, and codeDiagnosticLRForestFacetBy attributes retain the prepared data and resolved plotting settings.

**See also:** codelink[=DiagnosticLikelihoodRatioTable]DiagnosticLikelihoodRatioTable() to calculate diagnostic LRs, and codelink[=PlotDiagnosticLRHeatmap]PlotDiagnosticLRHeatmap() for matrix and count-matrix views.

## `PlotDiagnosticLRHeatmap`

**Purpose:** Plot a diagnostic likelihood-ratio heatmap

**Canonical usage**
```r
PlotDiagnosticLRHeatmap(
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

**Description:** Visualizes results created by codelink[=DiagnosticLikelihoodRatioTable]DiagnosticLikelihoodRatioTable() without recomputing statistics. Tile fill is log2(LR), so reciprocal evidence is equally distant from LR 1. Multi-outcome input can return a compact screening overview alongside outcome-specific diagnostic panels.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: An object returned by codelink[=DiagnosticLikelihoodRatioTable]DiagnosticLikelihoodRatioTable(), or a tidy data frame compatible with its codeResults element.
- `result`: Diagnostic result levels to display: code"all", code"positive", or code"negative". Positive and negative selections require the result object.
- `predictor_order`: Predictor ordering: code"original", code"alphabetical", code"strength", or code"cluster".
- `outcome_order`: Outcome ordering with the same choices.
- `orientation`: Tile orientation: code"auto", code"predictors_rows", or code"outcomes_rows".
- `show_values`: code"auto", codeTRUE, or codeFALSE; auto labels at most 150 tiles.
- `show_ci_marker`: Logical; append code* when the unadjusted LR CI excludes 1.
- `facet_strata`: Logical; facet separate diagnostic strata when present.
- `cap`: Optional positive maximum absolute log2(LR) for color scaling.
- `na_color`: Fill color for unavailable LR values.
- `multi_outcome`: Multi-outcome display: code"auto" returns a split overview/panel list for multiple outcomes, code"combined" returns one all-results matrix, and code"split" always returns the linked plot list.

**Returns:** A named list. Single-outcome and combined displays contain codeDiagnosticLR, codeDiagnosticMatrices, codeDiagnosticLRData, and codeDiagnosticMatrixData. Split multi-outcome displays contain codeOverview, codeByOutcome, codeDiagnosticMatrices, and their corresponding tidy data.

**See also:** codelink[=DiagnosticLikelihoodRatioTable]DiagnosticLikelihoodRatioTable() to calculate displayed LRs.

## `PlotDirectionalHeatmaps`

**Purpose:** Create directional heatmaps across continuous & binary variables

**Canonical usage**
```r
PlotDirectionalHeatmaps(
  data,
  variables = NULL,
  Relabel = TRUE,
  Ordinal = TRUE,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  triangle = c("full", "upper", "lower"),
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue",
  predictor_vars = NULL,
  outcome_vars = NULL,
  covariates = NULL
)
```

**Description:** Combines: itemize item Continuous~Continuous (Pearson/Spearman) item Binary~Binary (Phi; 1 == PositiveLevel) item Binary~Continuous (r_pb; 1 == PositiveLevel) into a square or rectangular heatmap with raw and FDR-star overlays.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A dataframe.
- `variables`: Character vector of variables to include (subset of codedata columns). The analysis is symmetric: every variable is related to every other, so a single variable set defines both axes. If NULL, uses all detected continuous + binary vars.
- `Relabel`: Logical; use sjlabelled variable labels if present.
- `Ordinal`: Logical; passed to codelink[=PlotPointCorrelationsHeatmap]PlotPointCorrelationsHeatmap() for the binary~continuous block, where it controls whether ordinal variables are treated as continuous. Defaults to codeTRUE.
- `fdr_scope`: One of code"matrix" (default), code"per_outcome", or code"per_predictor", threaded through to the three sub-analyses (codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap(), codelink[=PlotPhiHeatmap]PlotPhiHeatmap(), codelink[=PlotPointCorrelationsHeatmap]PlotPointCorrelationsHeatmap()). Correction is applied within each sub-analysis block (continuous~continuous, binary~binary, binary~continuous), matching historical behavior; each sub-function's documented outcome orientation applies within its block. In two-set mode only requested pairs enter these families; point-biserial outcomes remain the continuous variables regardless of display axis.
- `cluster_rows, cluster_columns`: Logical; cluster heatmap rows and columns.
- `triangle`: Ignored in two-set mode. Display code"full" (default), code"upper", or code"lower" half of a symmetric directional matrix. This affects plots only and is applied only when the same variables occur on both axes.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.
- `predictor_vars, outcome_vars`: Optional column (x-axis) and row (y-axis) variable sets, respectively, matching historical codexVars and codeyVars. Supply both for rectangular mode; codevariables (with a warning) and codetriangle are ignored. Self-pairs are blank. A single set uses both axes. Legacy positional character vectors in arguments two and three mean columns and rows; a logical third argument still means codeRelabel.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `xVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `yVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `covariates`: Optional character vector naming numeric or categorical adjustment variables. Covariates are excluded from the heatmap axes; explicitly requesting them on an axis produces a warning. Binary variables retain their positive-level 0/1 coding. Adjusted estimates are partial Pearson correlations, using pair-specific complete cases and residual test degrees of freedom coden - rank(design) - 1 (including the intercept). Failed adjustments warn and are marked failed in codeResults and codeMetadata; fallback estimates do not carry adjusted significance. codeUnadjusted refers to raw p-values, including when estimates adjust for covariates. Without covariates, existing estimates and tests are unchanged.

**Returns:** list(Unadjusted, FDRCorrected, Relabel, BinaryMapping, Excluded)

**See also:** None documented.

## `PlotEmbedding`

**Purpose:** Plot two components of an embedding

**Canonical usage**
```r
PlotEmbedding(object, group_var = NULL, Components = 1:2)
```

**Description:** Plot two components of an embedding

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: PCA, PEER, UMAP or t-SNE result with Scores and CombinedData.
- `group_var`: Optional numeric or categorical color column.
- `Components`: Two distinct score names or positions.

**Returns:** A ggplot. Missing group values never alter the fitted embedding.

**See also:** None documented.

## `PlotFeatureDifferentialAbundance`

**Purpose:** Plot differential feature abundance as a volcano plot

**Canonical usage**
```r
PlotFeatureDifferentialAbundance(
  x,
  contrast = NULL,
  significance_metric = c("FDR", "PValue"),
  alpha = NULL,
  min_effect = 0,
  label_top_n = 10,
  label_by = "Variable"
)
```

**Description:** Plot differential feature abundance as a volcano plot

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: A codefeature_differential_abundance object, as returned by codelink[=AnalyzeFeatureDifferentialAbundance]AnalyzeFeatureDifferentialAbundance() or one of its omics wrappers.
- `contrast`: Contrast to plot. Defaults to the first.
- `significance_metric`: Metric used for coloring and the threshold line: code"FDR" (default) or code"PValue". The y-axis always shows the P-value.
- `alpha`: Significance threshold. Defaults to the value used in the analysis.
- `min_effect`: Optional minimum absolute effect for a feature to be colored as significant.
- `label_top_n`: Number of most significant features to label.
- `label_by`: Column of the results used for labels. Defaults to code"Variable".

**Returns:** A ggplot object.

**See also:** None documented.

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

**Description:** Connect features to typed evidence in a two-column plot

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Long data frame of memberships. Duplicate links count once.
- `feature_var, term_var, type_var`: Names of feature, term and evidence type columns.
- `codebook`: Optional feature codebook with Variable and Label.
- `variables`: Optional ordered subset of feature names.

**Returns:** A list containing Plot, Links, Summary and Unmatched. No evidence weights or biological significance thresholds are assigned.

**See also:** None documented.

## `PlotFeatureGroupComparisons`

**Purpose:** Plot feature group comparisons

**Canonical usage**
```r
PlotFeatureGroupComparisons(data, variables, group_var, codebook = NULL)
```

**Description:** Plot feature group comparisons

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Wide sample-by-feature data frame.
- `variables`: Feature columns.
- `group_var`: Grouping column.
- `codebook`: Optional codebook.

**Returns:** A faceted ggplot.

**See also:** None documented.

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

**Description:** Plot a clustered feature-expression heatmap

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Wide sample-by-feature data frame.
- `variables`: Feature columns.
- `scale_rows`: Whether to z-score each feature across samples. (The name follows the heatmap convention in which features are the scaled features.) Features with no variance are shown as zero.
- `codebook`: Optional codebook.
- `sample_id`: Optional column of unique sample labels. Defaults to the row names of codedata.

**Returns:** A ggplot heatmap with samples and features in hierarchical-clustering order.

**See also:** None documented.

## `PlotFeatureModuleTraitHeatmap`

**Purpose:** Plot feature module-trait associations

**Canonical usage**
```r
PlotFeatureModuleTraitHeatmap(module_trait_obj)
```

**Description:** Plot feature module-trait associations

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `module_trait_obj`: A codefeature_module_trait_obj.

**Returns:** A ggplot heatmap.

**See also:** None documented.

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

**Description:** Plot repeated feature measurements or a sampling schedule

**Deprecation status:** Current documented interface.

**Related exported aliases:** `PlotSamplingSchedule`

**Arguments**
- `data`: One row per sample.
- `variables`: Numeric features to display in separate panels.
- `id_var, time_var`: Participant and time column names.
- `group_var`: Optional group column.
- `codebook`: Optional Variable and Label table.

**Returns:** A trajectory ggplot or a list of sampling and density plots.

**See also:** None documented.

## `PlotFeatureWGCNADendrogram`

**Purpose:** Plot a feature WGCNA dendrogram

**Canonical usage**
```r
PlotFeatureWGCNADendrogram(wgcna_obj)
```

**Description:** Plot a feature WGCNA dendrogram

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `wgcna_obj`: A codefeature_wgcna_obj.

**Returns:** Invisibly returns codewgcna_obj after drawing base graphics.

**See also:** None documented.

## `PlotFeatureWGCNASoftThreshold`

**Purpose:** Plot feature WGCNA soft-threshold diagnostics

**Canonical usage**
```r
PlotFeatureWGCNASoftThreshold(wgcna_obj)
```

**Description:** Plot feature WGCNA soft-threshold diagnostics

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `wgcna_obj`: A fitted WGCNA object.

**Returns:** A ggplot object.

**See also:** None documented.

## `plotForestFromTable`

**Purpose:** Create a Forest Plot from Univariate Regression Tables

**Canonical usage**
```r
PlotForestFromTable(
  UnivariateRegressionTables,
  pSize = 2,
  Flip = FALSE,
  PVar = "PValue",
  Pthresh = 0.05,
  show_interaction_p = FALSE,
  facet_scales = c("fixed", "free", "free_x", "free_y"),
  xlim = NULL,
  simple = FALSE,
  codebook = NULL,
  TopN = NULL,
  SignificantOnly = FALSE,
  variables = NULL
)

plotForestFromTable(UnivariateRegressionTables, pSize = 2, Flip = FALSE)
```

**Description:** This function generates a forest plot from the results of codelink[=MakeUnivariateRegressionTable]MakeUnivariateRegressionTable(). codeplotForestFromTable() was renamed to codePlotForestFromTable() in SciDataReportR 20.5.0 to match the package's verbPlot* naming convention. It remains available as a backwards-compatible synonym.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `PlotForestFromTable`

**Arguments**
- `UnivariateRegressionTables`: Either the full list returned by codelink[=MakeUnivariateRegressionTable]MakeUnivariateRegressionTable() (its codeResults dataframe is used directly), or a dataframe with the codeResults columns. Passing a dataframe lets you filter, reorder, or relabel codeResults before plotting; required columns are codeOutcomeLabel, codeTermLabel, codeEstimate, codeConfLow, codeConfHigh, and codePValue (codeSignificant and codeReferenceValue are recomputed if absent). Lists created by older package versions (without a codeResults element) are still supported.
- `pSize`: Numeric. Size of the points in the plot. Default is 2.
- `Flip`: Logical. If codeFALSE, outcomes are facets and predictors/terms are rows. If codeTRUE, predictors/terms are facets and outcomes are rows.
- `PVar`: Significance column: "PValue" (default) or "PValueFDR".
- `Pthresh`: Significance cutoff, default 0.05, applied per estimate.
- `show_interaction_p`: Annotate interaction p-values when Interaction rows are present; simple slopes are displayed side by side by level.
- `facet_scales`: Facet scales: "fixed", "free", "free_x", or "free_y".
- `xlim`: Optional two-element x-axis display range; estimates are retained.
- `simple`: Logical. Plot a flat table with Variable, Estimate, ConfLow and ConfHigh around zero.
- `codebook`: Optional labels for simple effects.
- `TopN, SignificantOnly, variables`: Select by smallest PVar, significance or predictor names. Continuous volcano objects and ResultsTable are accepted directly.

**Returns:** A ggplot object representing the forest plot.

**See also:** None documented.

## `PlotForestFromTable`

**Purpose:** Create a Forest Plot from Univariate Regression Tables

**Canonical usage**
```r
PlotForestFromTable(
  UnivariateRegressionTables,
  pSize = 2,
  Flip = FALSE,
  PVar = "PValue",
  Pthresh = 0.05,
  show_interaction_p = FALSE,
  facet_scales = c("fixed", "free", "free_x", "free_y"),
  xlim = NULL,
  simple = FALSE,
  codebook = NULL,
  TopN = NULL,
  SignificantOnly = FALSE,
  variables = NULL
)

plotForestFromTable(UnivariateRegressionTables, pSize = 2, Flip = FALSE)
```

**Description:** This function generates a forest plot from the results of codelink[=MakeUnivariateRegressionTable]MakeUnivariateRegressionTable(). codeplotForestFromTable() was renamed to codePlotForestFromTable() in SciDataReportR 20.5.0 to match the package's verbPlot* naming convention. It remains available as a backwards-compatible synonym.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `plotForestFromTable`

**Arguments**
- `UnivariateRegressionTables`: Either the full list returned by codelink[=MakeUnivariateRegressionTable]MakeUnivariateRegressionTable() (its codeResults dataframe is used directly), or a dataframe with the codeResults columns. Passing a dataframe lets you filter, reorder, or relabel codeResults before plotting; required columns are codeOutcomeLabel, codeTermLabel, codeEstimate, codeConfLow, codeConfHigh, and codePValue (codeSignificant and codeReferenceValue are recomputed if absent). Lists created by older package versions (without a codeResults element) are still supported.
- `pSize`: Numeric. Size of the points in the plot. Default is 2.
- `Flip`: Logical. If codeFALSE, outcomes are facets and predictors/terms are rows. If codeTRUE, predictors/terms are facets and outcomes are rows.
- `PVar`: Significance column: "PValue" (default) or "PValueFDR".
- `Pthresh`: Significance cutoff, default 0.05, applied per estimate.
- `show_interaction_p`: Annotate interaction p-values when Interaction rows are present; simple slopes are displayed side by side by level.
- `facet_scales`: Facet scales: "fixed", "free", "free_x", or "free_y".
- `xlim`: Optional two-element x-axis display range; estimates are retained.
- `simple`: Logical. Plot a flat table with Variable, Estimate, ConfLow and ConfHigh around zero.
- `codebook`: Optional labels for simple effects.
- `TopN, SignificantOnly, variables`: Select by smallest PVar, significance or predictor names. Continuous volcano objects and ResultsTable are accepted directly.

**Returns:** A ggplot object representing the forest plot.

**See also:** None documented.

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
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `outcomeVar`: strongDeprecated (since 19.15.0). Use codeoutcome_var instead.
- `predictorVar`: strongDeprecated (since 19.15.0). Use codepredictor_var instead.
- `covars`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.
- `adjust`: Display model-based covariate-adjusted partial residuals.
- `standardize`: Use pooled model-sample SD units for both axes.
- `covariate_interactions`: Allow moderator-specific covariate effects.
- `TreatOrdinalAs`: Ordinal treatment passed to PlotInteractionEffectsMatrix.
- `interaction_results`: Optional source interaction row, retaining its original multiple-testing q-value in the annotation.
- `source_formula`: Optional stored matrix formula; validated against the supplied model specification and used for adjusted displays.

**Returns:** A ggplot object showing the interaction effect

**See also:** None documented.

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
  TreatOrdinalAs = "Exclude",
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  Pthresh = 0.05,
  PVar = "PValue",
  covariate_interactions = FALSE
)
```

**Description:** Creates a heatmap visualization of interaction effects between continuous variables, showing whether interactions result in slope reversals or maintain the same direction.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the variables to be analyzed
- `interVar`: Character string specifying the interaction variable (moderator). Can be categorical or continuous.
- `outcome_vars`: Character vector of outcome variable names (displayed on rows)
- `predictor_vars`: Character vector of predictor variable names (displayed on columns)
- `covariates`: Character vector of covariate names to include in the models
- `Relabel`: Logical indicating whether to use variable labels if available (default: TRUE)
- `Ordinal`: strongDeprecated (since 20.20.0). Use codeTreatOrdinalAs instead.
- `TreatOrdinalAs`: How ordinal variables are handled. This interaction matrix accepts code"Exclude", code"Continuous", or code"Categorical". Categorical ordinal outcomes are not supported by the linear models.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `outcomeVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `predictorVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `fdr_scope`: One of code"matrix" (default), code"per_outcome", or code"per_predictor", passed to codelink[=ApplyFDRCorrection]ApplyFDRCorrection(). code"matrix" adjusts all interaction p-values together. code"per_outcome" adjusts across predictor columns separately within each outcome row. code"per_predictor" adjusts across outcome rows separately within each predictor column.
- `covars`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Interaction significance cutoff, default 0.05. Cells are displayed when their raw (unadjusted plot) or BH-adjusted (FDR plot) interaction p-value is less than or equal to this cutoff.
- `PVar`: P-value column used for codeResults$Significant, default code"PValue". code"PValueFDR" uses BH-adjusted values. The named raw and FDR matrix plots always use their respective p-value columns.
- `covariate_interactions`: Logical, default FALSE. Interact every covariate with the moderator, allowing moderator-specific covariate effects.

**Returns:** A list containing: describe itemUnadjustedList with unadjusted results including: itemize item C: Matrix of interaction coefficients item S: Matrix of slope direction indicators (1 = same, -1 = reversed) item P: Matrix of p-values item D: Matrix of interaction coefficient signs item Slope1: Matrix of slopes at low values of interVar (mean - 1SD for continuous, reference group for categorical) item Slope2: Matrix of slopes at high values of interVar (mean + 1SD for continuous, comparison group for categorical) item Slope1Std, Slope2Std, SlopeDeltaStd: Common-scale standardized slope matrices item plot: ggplot object of the heatmap item pvaltable: P-value table in wide format itemFDRCorrectedList with FDR-corrected results (same structure as Unadjusted) itemRelabelLogical indicating whether relabeling was applied itemCovariatesCharacter vector of covariates used iteminterVarThe interaction variable name itemraw_dataProcessed data frame with all calculated values itemResultsLong-form interaction and simple-slope inference itemMetadataModel provenance, failures, scaling, and analysis choices itemSlopeDifferenceLimitsShared symmetric plot limits

**See also:** None documented.

## `PlotMaskRecovery`

**Purpose:** Plot training cluster recovery after masking variables

**Canonical usage**
```r
PlotMaskRecovery(object)
```

**Description:** Plot training cluster recovery after masking variables

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A projection with one or more missingness patterns, or a model with exactly one prepared mask.

**Returns:** A ggplot showing per-cluster recall and precision, with the recovery threshold, faceted by pattern when needed. Values are reference agreement diagnostics, not validation against an external outcome. Works with shareable aggregate summaries.

**See also:** None documented.

## `PlotMembershipNovelty`

**Purpose:** Plot cluster membership against distance from the map

**Canonical usage**
```r
PlotMembershipNovelty(object, unusual_alpha = 0.01, outlier_alpha = 0.001)
```

**Description:** Shows the two person-level questions together: how clearly a person belongs to their cluster (x, codeMembershipProbability) and how far they are from the training data (y, code-log10(NoveltyP)). Dashed lines mark the Unusual and Outlier NoveltyP cut-offs. Corners read as: bottom right = clear member, typical; top right = clear member but far from the map (an extreme version of the cluster); bottom left = between clusters, typical; top left = between clusters and far from the map.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A fitted clustering pipeline or a ProjectCluster result whose codeDataWithClusters has codeMembershipProbability and codeNoveltyP.
- `unusual_alpha, outlier_alpha`: NoveltyP cut-offs drawn as dashed lines (defaults 0.01 and 0.001, as in the pipelines). With n reference people NoveltyP cannot fall below 1 / (n + 1); when an alpha is smaller than that, the line is drawn at the minimum the labels actually use (Outlier then means farther than every training person), as for codeDistanceFit.

**Returns:** A ggplot. Points are coloured by Cluster; triangles are boundary people (codeFlag_BoundaryParticipant), circles are not. Unmapped people are dropped. Hover text (codeaes(text)) gives ID, cluster and codeFitSummary for codelink[plotly:ggplotly]plotly::ggplotly() with codetooltip = "text".

**See also:** None documented.

## `PlotMergeValidation`

**Purpose:** Plot merge validation diagnostics

**Canonical usage**
```r
PlotMergeValidation(
  MergeObj,
  Plot = c("All", "Checks", "Coverage", "JoinAudit", "Agreement", "Conflicts"),
  interactive = TRUE
)
```

**Description:** Create diagnostic plots from a codeValidateMerge() result object. This function visualizes key merge-audit outputs, including validation check status, key coverage, join-variable auditing, duplicate-variable agreement, and duplicate-variable conflict counts. Use this after running codeValidateMerge() to quickly inspect whether a merged dataset appears trustworthy.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `MergeObj`: A list returned by codeValidateMerge().
- `Plot`: Character value specifying which plot to return. Options are code"All", code"Checks", code"Coverage", code"JoinAudit", code"Agreement", and code"Conflicts". Default is code"All".
- `interactive`: Logical; if codeTRUE, plots are converted to interactive codeplotly objects using codeplotly::ggplotly(). Default is codeTRUE.
- `Interactive`: strongDeprecated (since 19.15.0). Use codeinteractive instead.

**Returns:** If codePlot = "All", a named list of plots. Otherwise, a single plot object. Plot objects are either codeggplot objects or codeplotly htmlwidgets, depending on codeInteractive.

**See also:** None documented.

## `PlotMiningMatrix`

**Purpose:** PlotMiningMatrix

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

**Description:** Generate a matrix of statistical relationships between variables.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `outcome_vars`: Outcome variables.
- `predictor_vars`: Predictor variables. If NULL, uses OutcomeVars.
- `covariates`: Optional variables to exclude from the tested axes.
- `Relabel`: Use labels instead of names.
- `TreatOrdinalAs`: How ordinal variables are handled: code"Categorical", code"Continuous", code"Both", or code"Exclude".
- `Parametric`: Use parametric tests.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `OutcomeVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `PredictorVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `fdr_scope`: One of code"matrix", code"per_outcome", or code"per_predictor". Correction uses the symmetrized table before selecting the displayed grid. code"matrix" corrects all p-values together (historical behavior). code"per_outcome" groups by x-axis outcome (codeXVar), correcting over predictors; code"per_predictor" groups by y-axis predictor (codeYVar), correcting over outcomes.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10. Defaults to FALSE; the trend legend entry is omitted when disabled.
- `Covariates`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** List with tables and plots.

**See also:** None documented.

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

**Description:** Visualize missing data patterns with variables as rows and observations as columns. Optional hover variables can be included to facilitate quality control workflows when converting the plot to an interactive Plotly figure.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of variables to visualize. If NULL, all columns except codeHoverVars, codex_var, and codefacet_by are used.
- `HoverVars`: Optional character vector of columns to include in hover text. Useful for participant IDs, visit names, dates, sites, etc.
- `x_var`: Optional single column name to use for the x-axis. Numeric and date variables retain their original scale; categorical variables use a discrete axis. Missing x values are displayed as code"Missing".
- `facet_by`: Optional single column name used to create missingness panels. Missing facet values are displayed in a code"Missing" panel.
- `Relabel`: Logical. If TRUE, variable labels are used when available.
- `show_perc`: Logical. If TRUE, overall missingness percentages are shown in the legend.
- `show_perc_var`: Logical. If TRUE, variable-specific missingness percentages are appended to y-axis labels.
- `cluster`: Logical. If TRUE, variables are clustered by missingness pattern.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.

**Returns:** A ggplot object.

**See also:** None documented.

## `PlotNoveltyCalibration`

**Purpose:** Plot empirical novelty calibration

**Canonical usage**
```r
PlotNoveltyCalibration(object)
```

**Description:** The diagonal shows a uniform reference, not a guaranteed calibration law. Discreteness and conservative ties can place the ECDF below the diagonal.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: A projection with codeDataWithClusters$NoveltyP.

**Returns:** A ggplot of the empirical CDF of finite NoveltyP values and the diagonal.

**See also:** codelink[=CheckNoveltyCalibration]CheckNoveltyCalibration()

## `PlotNumInteractionEffectsMatrix`

**Purpose:** Plot Numerical Interaction Effects Matrix

**Canonical usage**
```r
PlotNumInteractionEffectsMatrix(
  data,
  predictor_vars,
  outcome_vars = NULL,
  xVarLabels = NULL,
  yVarLabels = NULL,
  interVar = NULL,
  covariates = NULL,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** This function calculates interaction effects between numerical variables and plots them as matrices.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataset containing the variables.
- `predictor_vars`: A character vector of the names of the x-axis numerical variables.
- `outcome_vars`: A character vector of the names of the y-axis numerical variables. Defaults to NULL.
- `xVarLabels`: A character vector of labels for the x-axis variables. Defaults to NULL.
- `yVarLabels`: A character vector of labels for the y-axis variables. Defaults to NULL.
- `interVar`: The interaction variable. Defaults to NULL.
- `covariates`: A character vector of the names of covariate variables. Defaults to NULL.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `xVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `yVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `fdr_scope`: Either code"matrix" (default) or code"per_outcome", passed to codelink[=ApplyFDRCorrection]ApplyFDRCorrection(). code"matrix" corrects across all interaction p-values at once (historical behavior). code"per_outcome" corrects separately within each y-axis variable (codeoutcome_vars).
- `covars`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list containing matrices, ggplot objects for visualizations, and tables of p-values.

**See also:** None documented.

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
  p_adjust_method = c("fdr", "bonferroni", "holm", "none"),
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
  PVar = "PValue"
)
```

**Description:** Builds referent-centred phenotype screening matrices that show the magnitude of pairwise separation only. Signed continuous contrasts and category-level prevalence contrasts are retained in returned audit objects for follow-up, but are deliberately not displayed in the mining matrices.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with labelled variables.
- `group_var`: Character scalar naming the grouping variable.
- `variables`: Character vector of continuous or categorical variables.
- `Referent`: Character scalar naming the referent level of codegroup_var.
- `covariates`: Optional character vector of covariates. Continuous contrasts use these covariates; Cramer's V screening remains unadjusted.
- `adjust_scope`: Multiple-comparison correction scope: code"per_group", code"per_variable", code"matrix", or code"none".
- `p_adjust_method`: Method passed to codelink[stats:p.adjust]stats::p.adjust().
- `star_p`: Which p-values drive cell stars: code"raw", code"adjusted", or code"none".
- `adjusted_outline`: Logical; outline cells significant after adjustment.
- `adjusted_significance_threshold`: Threshold for adjusted-significant outlines.
- `adjusted_outline_color, adjusted_outline_linewidth`: Appearance of the adjusted-significant outline.
- `variable_metadata`: Optional data frame with codeVariable and optional codeAnchorN, codeAlignedN, codeFilledPrior, codeFilledFuture, and codeTimeExtended.
- `max_levels`: Maximum categorical levels allowed for one variable.
- `continuous_fill_limits, categorical_fill_limits`: Optional non-negative plotting limits for the continuous and categorical magnitude matrices.
- `x_axis_text_angle`: Numeric angle for phenotype labels.
- `row_label_width`: Approximate character width used to wrap row labels.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** An object of class code"SciDataReportRPairwiseMiningMatrix" with codePlots, codeResults, codeContinuousAudit, codeCategoryLevelResults, codeSettings, codeModels, and codeWarnings. codePlots$Continuous displays absolute referent-SD mean differences and codePlots$Categorical displays pairwise Cramer's V. Both use an independent pale-gray-to-navy magnitude scale.

**See also:** None documented.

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
- `IndepVar`: A string specifying the independent variable.
- `DepVar`: A string specifying the dependent variable.
- `covariates`: A character vector of covariate names for adjustment. Defaults to NULL.
- `Relabel`: Logical indicating whether to use labelled names from the data (using sjlabelled::get_label). Defaults to TRUE.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Covariates`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list containing: itemplotA ggplot2 object representing the partial regression plot. itemmethodThe correlation method (as provided). itemRelabelLogical; whether relabeling was applied. itemCovariatesThe vector of covariates. itemr2The R-squared of the partial regression model. itemp_valueThe p-value for the independent variable coefficient. itemnThe sample size (number of complete cases). itemequationThe regression equation string.

**See also:** None documented.

## `PlotPathway_KT`

**Purpose:** Plot the kynurenine-tryptophan pathway

**Canonical usage**
```r
PlotPathway_KT(
  results_table,
  title = "",
  value_type = "auto",
  metabolite_mapping = NULL,
  use_fdr = FALSE
)

CreatePathwayPlot_KT(...)
```

**Description:** Creates a pathway diagram for the kynurenine-tryptophan metabolic pathway with color-coded fold changes or correlations and significance indicators. codeCreatePathwayPlot_KT() has been superseded by codePlotPathway_KT(). It remains available as a backwards-compatible alias during the pathway plot's planned transition to a metabolomics-focused package.

**Deprecation status:** Current documented interface.

**Related exported aliases:** `CreatePathwayPlot_KT`

**Arguments**
- `results_table`: Data frame with columns: Metabolite, p_value, p_adj, and either "% Change" or "correlation"
- `title`: Character string for plot title
- `value_type`: Character string: "auto", "fold_change", or "correlation"
- `metabolite_mapping`: Named character vector mapping results table names to standard names. For example: c("N'-Formylkynurenine" = "N-Formylkynurenine", "Quinolinic Acid(log10)" = "Quinolinic Acid")
- `use_fdr`: Logical: if TRUE uses FDR-adjusted p-values (p_adj) for significance, if FALSE uses raw p-values. Default is FALSE.
- `...`: Arguments passed to codelink[=PlotPathway_KT]PlotPathway_KT().

**Returns:** A ggplot2 object

**See also:** None documented.

## `PlotPathwayEnrichment`

**Purpose:** Plot pathway enrichment from a standardized results table

**Canonical usage**
```r
PlotPathwayEnrichment(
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

**Description:** Plot pathway enrichment from a standardized results table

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
- `limits`: Shared numeric limits from CalculatePathwayLimits.

**Returns:** A ggplot without filtering the supplied results.

**See also:** None documented.

## `PlotPathwayOverlapNetwork`

**Purpose:** Plot pathway overlap from either omics network

**Canonical usage**
```r
PlotPathwayOverlapNetwork(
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

**Description:** Plot pathway overlap from either omics network

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `network_data`: List of nodes and edges with pathway IDs and similarity weights.
- `seed`: Local layout seed.
- `color_var, size_var`: Node columns for colour (numeric centered at zero or discrete) and size.
- `layout, edge_width, wrap_width`: Force-directed fr or circle, optional edge width range and label width.
- `include, keep_isolates, representatives_only`: Optional node IDs, retain isolated nodes, or restrict to cluster representatives.
- `return_data`: Return Plot, included nodes and edges and excluded IDs.

**Returns:** A static ggplot retaining isolated nodes.

**See also:** None documented.

## `plotPCA`

**Purpose:** Plot PCA scores

**Canonical usage**
```r
plotPCA(
  PCAObj,
  Var = NULL,
  t = "NULL",
  HoverVar = NULL,
  HoverVars = NULL,
  Components = NULL,
  Mode = c("auto", "3D", "2D"),
  ColorType = c("auto", "factor", "continuous"),
  Relabel = TRUE,
  Title = NULL
)
```

**Description:** Create an interactive 2D or 3D Plotly scatter plot from a PCA object created by codeCreatePCAObject().

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `PCAObj`: A PCA object returned by codeCreatePCAObject(). Must contain codeScores and codeCombinedData.
- `Var`: Optional character string naming a variable in codePCAObj$CombinedData used to color points. Default is codeNULL.
- `t`: Deprecated compatibility argument for color type. Use codeColorType instead. If set to code"Factor", codeVar is treated as categorical. Any other value treats codeVar as continuous. Default is code"NULL".
- `HoverVar`: Optional character string naming one variable in codePCAObj$CombinedData to display in hover text. Retained for backward compatibility. Prefer codeHoverVars for new code. Default is codeNULL.
- `HoverVars`: Optional character vector naming one or more variables in codePCAObj$CombinedData to display in hover text. If codeNULL, row number is shown. Default is codeNULL.
- `Components`: Optional character or numeric vector specifying which score columns to plot. Supply two components for 2D or three components for 3D. If codeNULL, the first three score columns are used.
- `Mode`: Character. Either code"auto", code"3D", or code"2D". If code"auto", the plot dimension is inferred from codeComponents. If codeComponents = NULL, code"auto" defaults to 3D. Default is code"auto".
- `ColorType`: Character. Either code"auto", code"factor", or code"continuous". code"auto" treats character, factor, logical, and labelled variables as categorical and numeric variables as continuous. Default is code"auto".
- `Relabel`: Logical. If codeTRUE, labels attached to hover variables are used in hover text when available. If codeFALSE, raw variable names are used. Default is codeTRUE.
- `Title`: Optional plot title. Default is codeNULL, which produces no title.

**Returns:** A Plotly htmlwidget.

**See also:** None documented.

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

**Description:** Computes pairwise phi coefficients between binary categorical variables with explicit 0/1 coding (1 == PositiveLevel from codecreateBinaryMapping()), then renders heatmap-style plots with raw and FDR-adjusted significance.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A dataframe.
- `CatVars`: Character vector of binary categorical variable names.
- `Relabel`: Logical; if TRUE, uses sjlabelled variable labels for axes.
- `binary_map`: Optional mapping as returned by codecreateBinaryMapping(). If NULL, a mapping is created internally for codeCatVars.
- `fdr_scope`: Either code"matrix" (default) or code"per_outcome", passed to codelink[=ApplyFDRCorrection]ApplyFDRCorrection(). code"matrix" corrects across all p-values at once (historical behavior). code"per_outcome" corrects separately within each y-axis variable (codeYVar); the Phi matrix is symmetric, so this treats each variable's row of tiles as one family.
- `cluster_rows, cluster_columns`: Logical; cluster y-axis rows and/or x-axis columns using displayed Phi-coefficient profiles.
- `triangle`: Display code"full" (default), code"upper", or code"lower" half of the symmetric Phi matrix. This affects the plot only; returned results remain complete.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.
- `covariates`: Optional character vector naming numeric or categorical adjustment variables. Covariates are excluded from the heatmap axes; explicitly requesting them on an axis produces a warning. Binary variables retain their positive-level 0/1 coding. Adjusted estimates are partial Pearson correlations, using pair-specific complete cases and residual test degrees of freedom coden - rank(design) - 1 (including the intercept). Failed adjustments warn and are marked failed in codeResults and codeMetadata; fallback estimates do not carry adjusted significance. codeUnadjusted refers to raw p-values, including when estimates adjust for covariates. Without covariates, existing estimates and tests are unchanged.

**Returns:** A list with: itemize item codeUnadjusted: list(PvalTable, plot) item codeFDRCorrected: list(PvalTable, plot) item codemethod: "Phi", or "Partial correlation" with covariates item codeCovariates: adjustment variable names item The legacy codePhi column also holds partial correlations when adjusted item codeRelabel item codeBinaryMapping (used)

**See also:** None documented.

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
  Ordinal = TRUE,
  binary_map = NULL,
  fdr_scope = c("matrix", "per_outcome", "per_predictor"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  IncludeTrendSymbol = FALSE,
  Pthresh = 0.05,
  PVar = "PValue"
)
```

**Description:** Calculates point-biserial correlations (binary vs continuous) with explicit 0/1 coding where 1 == PositiveLevel from codecreateBinaryMapping(), and renders heatmap-style tiles.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A dataframe.
- `CatVars`: Character vector of binary categorical variables.
- `ContVars`: Character vector of continuous variables.
- `covariates`: Optional numeric or categorical covariates. After binary-map coding, partial Pearson correlations use the same pairwise engine as codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap(). Tests use residual degrees of freedom coden - rank(design) - 1, including the intercept in the design rank. Complete cases are selected separately for each pair and its covariates. Collapsed or unestimable designs follow the general heatmap fallback rules.
- `Relabel`: Logical; use sjlabelled variable labels for axes.
- `Ordinal`: Logical; reserved for future use.
- `binary_map`: Optional mapping as returned by codecreateBinaryMapping(). If NULL, a mapping is created internally for codeCatVars.
- `fdr_scope`: Either code"matrix" (default) or code"per_outcome", passed to codelink[=ApplyFDRCorrection]ApplyFDRCorrection(). code"matrix" corrects across all p-values at once (historical behavior). code"per_outcome" corrects separately within each continuous variable: outcomes are the continuous variables (codeContVars).
- `cluster_rows, cluster_columns`: Logical; cluster continuous y-axis rows and/or binary x-axis columns using displayed correlation profiles.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Covariates`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list with Unadjusted, FDRCorrected, method ("R_pb"), Relabel, Covariates, BinaryMapping.

**See also:** None documented.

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
  PVar = "PValue"
)
```

**Description:** This function generates a plot comparing p-values for different variables across two or more groups.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame containing the variables to compare.
- `group_var`: Character string specifying the name of the column in codeData that contains the group labels.
- `variables`: Character vector specifying the names of the columns in codeData to include in the comparison. If codeNULL, all columns except codeGroupVariable are included.
- `VariableCategories`: Character vector specifying the categories for each variable. If codeNULL, no categories are used.
- `Relabel`: Logical indicating whether to replace missing labels with the column names.
- `alternative`: Hypothesis alternative for two-group tests. code"greater" tests whether the second group factor level is greater than the first.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `GroupVariable`: strongDeprecated (since 19.15.0). Use codegroup_var instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A ggplot object displaying the p-value comparisons.

**See also:** None documented.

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

**Description:** Plot repeated feature measurements or a sampling schedule

**Deprecation status:** Current documented interface.

**Related exported aliases:** `PlotFeatureTrajectories`

**Arguments**
- `data`: One row per sample.
- `variables`: Numeric features to display in separate panels.
- `id_var, time_var`: Participant and time column names.
- `group_var`: Optional group column.
- `codebook`: Optional Variable and Label table.

**Returns:** A trajectory ggplot or a list of sampling and density plots.

**See also:** None documented.

## `plotSigAssociations`

**Purpose:** Plot Significant Associations

**Canonical usage**
```r
plotSigAssociations(
  data,
  AnovaMatrixObject,
  PVar = "PValue",
  Pthresh = 0.05
)
```

**Description:** Generate ggbetweenstats for significant correlations based on a previously generated anova matrix

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataset used to generate the scatterplots.
- `AnovaMatrixObject`: The output of the PlotAnovaRelationshipsMatrix function.
- `PVar`: P-value column used to filter significance. Defaults to raw code"PValue"; use code"PValueFDR" for BH-adjusted selection.
- `Pthresh`: The significance threshold (default is 0.05).
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A list of scatterplot objects for significant correlations.

**See also:** None documented.

## `plotSigCorrelations`

**Purpose:** Plot Significant Correlations

**Canonical usage**
```r
plotSigCorrelations(
  data,
  CorrelationHeatmapObject,
  PVar = "PValue",
  Pthresh = 0.05,
  selected_pairs = NULL,
  group_var = NULL
)
```

**Description:** Generate scatterplots for significant correlations based on a previously generated correlation heatmap.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataset used to generate the scatterplots.
- `CorrelationHeatmapObject`: The output of the PlotCorrelationsHeatmap function.
- `PVar`: P-value column used to filter significance. Defaults to raw code"PValue"; use code"PValueFDR" for BH-adjusted selection.
- `Pthresh`: The significance threshold (default is 0.05).
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `selected_pairs`: Optional data frame with codeXVar and codeYVar columns; restricts plots to those pairs that also meet the P-value threshold.
- `group_var`: Optional categorical variable for point colors. In this mode the line is a pooled ordinary least-squares fit, and the displayed association remains the one calculated in the supplied heatmap object.

**Returns:** A list of scatterplot objects for significant correlations.

**See also:** None documented.

## `plotSigInteractions`

**Purpose:** Plot significant interaction pairs

**Canonical usage**
```r
plotSigInteractions(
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

**Description:** Select interaction rows from a matrix result and reuse codelink[=PlotInteractionEffectsContinuous]PlotInteractionEffectsContinuous() for each single-pair display.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data used to fit the source matrix.
- `InteractionObject`: Output of codelink[=PlotInteractionEffectsMatrix]PlotInteractionEffectsMatrix() with Results and Metadata. Plot layer data is never used for selection.
- `PVar`: Selection column: "PValue" or "PValueFDR".
- `Pthresh`: Select p-values strictly below this cutoff.
- `adjust`: Display model-based covariate-adjusted partial residuals. The predictor is residualized on nuisance covariates and moderator terms; the outcome partial residual is the full-model residual plus the fitted predictor contribution on that residualized predictor. Independent covariate-only residualization of both axes would not preserve interaction slopes in general. FALSE displays raw values and an unadjusted model.
- `standardize`: Scale axes using full fitted-sample SDs, pooled over groups.
- `ncol`: Optional positive integer requesting a patchwork layout.
- `max_plots`: Maximum number of plots, ordered by selected p-value.

**Returns:** Named list of ggplots, with selected interaction rows in attribute Results. When ncol is supplied, attribute Layout holds a patchwork. Empty selections return an empty list with a message.

**See also:** None documented.

## `PlotSoftMembership`

**Purpose:** Inspect person-level SOM soft membership

**Canonical usage**
```r
PlotSoftMembership(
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

**Description:** Inspect person-level SOM soft membership

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `object`: A fitted Pipeline_SOM_MClust model or its ProjectCluster result.
- `clusters`: Optional subset of at least two cluster numbers, in vertex order. NULL shows every cluster in numerical order. Subsets condition on their retained probability, shown by opacity; RemainingProbability records the omitted mass.
- `color_by`: Name of a person-level or input-data column to color points by. Default Cluster; numeric columns use a continuous SciDataReportR palette. "BoundaryRule" colours people by which rule flagged them: Clear, Margin, Entropy or Both (margin below and entropy above the saved cut-offs).
- `margin_thresholds`: Optional finite preview margin cut-offs in between zero and one. Curves default to 101 cut-offs from 0 to 0.5 and always include the saved setting and supplied values. The legacy grid also uses supplied previews.
- `entropy_thresholds`: Optional finite entropy preview cut-offs in between zero and one. Curves default to 0.4, 0.5, 0.6, 0.7, 0.8 and 0.9, plus the saved setting and an entropy-rule-off curve. The legacy grid retains its existing defaults.
- `shading_n`: Maximum hit-and-run draws per unresolved fibre (default 500L). Stop when both clear and flagged witnesses are found; certified cells need no draws. Sampling never certifies absence of a flag or clear membership.
- `seed`: Isolated fibre-sampling seed, default 23492L; caller RNG restored.
- `shading`: rule (default) certifies fibre rules; none omits shading. Rule needs all clusters shown; a cluster subset is drawn without shading.
- `shading_bins`: Bins per polygon axis (default 150L).

**Returns:** A list with the following elements: itemplotsPolygon, MarginEntropy, ThresholdCurves, and deprecated ThresholdGrid ggplots. ThresholdGrid remains available for one release. itemdatapeople (mapped rows), polygon (PolygonX/Y, retained and RemainingProbability), vertices (Cluster, PolygonX/Y), shading (bin centres, BinX/BinY/Bin, Rule/Certified/WitnessFlagged/WitnessClear/SampleN and conservative MinimumMarginLower/MaximumEntropyUpper), threshold_curves, threshold_grid, and settings. BoundaryPct and all returned shares are 0-1; curves display percentages. Entropy is NA for the entropy-rule-off curve. itemexcluded_nNumber of unmapped input people excluded from the plots. itemnotesExclusion notes, including mapped people with zero probability in selected clusters, omitted from Polygon only; and unresolved rule-cell counts.

**See also:** None documented.

## `PlotSOMMap`

**Purpose:** Plot the SOM of a SOM + Mclust model

**Canonical usage**
```r
PlotSOMMap(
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
- `object`: A model from codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust() or a codelink[=ProjectCluster]ProjectCluster() result using its frozen training map.
- `fill`: What to colour nodes by: code"Cluster" (each node's Mclust cluster), code"People" (training participants whose best-matching node it is), code"Boundary" (the share of those participants flagged as boundary participants under soft assignment), code"UMatrix" (the mean distance from the node's prototype to its neighbours' prototypes), or the name of a clustering variable (the node prototypes' values for that variable, on the scale the SOM was trained on). code"None" draws light-grey nodes with white outlines and no background-fill legend.
- `borders`: Logical; draw cluster borders.
- `highlight_nodes`: Optional node IDs to outline, for example codeExplainSOMAssignment(model, row)$nodes$NodeID.
- `title`: Plot title. codeNULL names the point layer, radar layer, or codefill, in that priority order.
- `glyph`: Optional node glyph: code"None" (default) or code"Radar", a circular glyph with one variable-coloured wedge per clustering variable.
- `glyph_variables`: Clustering variables to show as wedges, using raw or codeZ_ names. codeNULL uses all variables in model order.
- `glyph_colour`: Wedge outline colour; default code"white". Use code"Cluster" (or the model's cluster-column name) for node phenotype colours from SciDataPalette, or a literal colour such as code"black". Wedge fills always identify variables.
- `glyph_alpha`: Wedge fill and outline opacity, between 0 and 1; default 0.8.
- `glyph_linewidth`: Wedge outline width; default 0.3.
- `points`: Logical; draw individuals inside their best-matching nodes.
- `data`: Optional point data containing codeSOM_Node, or the model's codeid_var to join to codeobject$DataWithClusters. Defaults to codeobject$DataWithClusters. Missing node assignments are dropped with a count message. Joins preserve input rows and report unmatched/missing IDs, duplicate input keys, and added columns; duplicate model IDs cause an error.
- `point_colour`: A column name (checked first) or literal colour. Cluster columns always use the discrete cluster palette, including numeric IDs. Character, factor and logical columns use SciDataPalette; numeric columns use viridis.
- `point_alpha`: Constant opacity (default 0.6), or a numeric column name mapped through an alpha scale with range codec(0.1, 1).
- `point_size`: Point size; default 0.3.
- `seed`: Local jitter seed; default 23492L. The global RNG state is preserved.

**Returns:** A codeggplot object.

**See also:** None documented.

## `PlotSOMMap3D`

**Purpose:** View a SOM and its people in three training principal components

**Canonical usage**
```r
PlotSOMMap3D(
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
- `object`: A fitted SOM + Mclust, k-means, hierarchical or HDBSCAN pipeline, or a ProjectCluster result retaining its frozen training map and residuals.
- `color_by`: Colour people by numbered Cluster (default) or NoveltyP, using codelink[=scale_color_pvalue]scale_color_pvalue() for the latter. Nodes always use their saved cluster colours.
- `show_training`: For projections, show mapped training people as a small grey translucent reference cloud (default TRUE). Ignored for fits.
- `show_links`: For projections, add one dark line from each mapped person to their saved best-matching node (default FALSE). Ignored for fits; links do not recompute nodes or distances. A link shows only the part of the person's distance that lies in PC1-PC3, so a short link can still belong to a person far from the map; hover the person for the full distance.
- `shape_by`: DistanceFit or none. Omitted: DistanceFit for projections, none for fits. Typical uses circle, Unusual diamond, Outlier x. These are fixed marker symbols, independent of cluster colours or p-value colours.
- `show_grid`: Draw the light grey lines joining adjacent grid nodes (default TRUE). Set FALSE to see links without the grid.
- `max_people`: Optional maximum number of people to draw (default NULL, everyone). Larger cohorts are randomly thinned after residuals are aligned; node sizes still reflect every mapped person.
- `seed`: Seed for the thinning draw, default 23492L. The global random stream is restored afterwards.

**Returns:** A titled plotly htmlwidget with grid edges, cluster-coloured nodes sized by the displayed cohort's occupancy, and smaller translucent people. Node hover text reports node number, people and cluster; person hover text reports ID, cluster, MembershipProbability and NoveltyP (NA if unavailable). PC axes include training explained variance. Unmapped people are excluded with a message. Legend entries are Grid, Nodes, the grey Training people reference and Links where applicable, plus separate cluster/shape keys. The person colour bar describes the selected variable. Projected people are drawn last. Cluster-colour and DistanceFit-shape keys are separate legend groups and do not multiply by cluster. Three independent training components are required.

**See also:** None documented.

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
  Palette = NULL,
  LineSize = 1,
  PointSize = 2,
  ShowPoints = FALSE,
  LegendTitle = NULL,
  PlotTitle = NULL,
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

**Description:** This function summarizes a set of variables and displays them on a spider chart. Continuous variables are plotted as mean z-scores by default using codeCreateZScoreObject(), while binary variables are plotted as percentages. It can overlay groups on one spider chart or facet by group, optionally fill the polygons, relabel spokes using variable labels, wrap long labels, reorder variables to visually emphasize between-group differences, and optionally return an interactive radar chart using plotly.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of variable names to plot.
- `group_var`: Optional grouping variable name. If NULL, one overall summary profile is plotted.
- `Relabel`: Logical; if TRUE, use variable labels when available.
- `ContinuousSummary`: Character; one of code"mean" or code"median".
- `ContinuousScaling`: Character; one of code"zscore", code"none", or code"minmax".
- `Fill`: Logical; if TRUE, add transparent polygon fills in the static ggplot version and filled polygons in the interactive version.
- `FillAlpha`: Numeric transparency for fills.
- `Facet`: Logical; if TRUE and codeGroupVariable is supplied, facet by group instead of overlaying all groups on one spider chart. Ignored when codeinteractive = TRUE.
- `VariableOrder`: Character; one of code"input", code"discrimination", code"hierarchical", code"greedy", or code"category_discrimination".
- `VariableCategories`: Optional character vector of categories for codeVariables. Must be the same length as codeVariables when supplied.
- `BinaryPositiveValue`: Optional positive value to use for non-factor binary variables. Defaults to code1. For factor variables, the second factor level is used.
- `Palette`: Optional character name of an codehcl.colors() palette. When codeNULL (the default), the SciDataReportR palette is used. Passing a name such as code"Dark 3" still works exactly as before.
- `LineSize`: Numeric line width for the static ggplot version.
- `PointSize`: Numeric point size for the static ggplot version.
- `ShowPoints`: Logical; if TRUE, show points at each spoke in the static ggplot version.
- `LegendTitle`: Optional legend title. Defaults to codeGroupVariable.
- `PlotTitle`: Optional plot title.
- `Subtitle`: Optional plot subtitle.
- `Caption`: Optional plot caption.
- `AxisLabelSize`: Numeric axis text size for spoke labels in the static ggplot version.
- `AxisTextSize`: Numeric text size for radial axis labels in the static ggplot version.
- `StripTextSize`: Numeric facet strip text size in the static ggplot version.
- `WrapLabels`: Logical; if TRUE, wrap long spoke labels.
- `LabelWrapWidth`: Numeric wrap width passed to codestringr::str_wrap().
- `LabelRadiusMultiplier`: Numeric multiplier controlling how far labels sit outside the spider in the static ggplot version.
- `PlotMarginTop`: Numeric top plot margin for the static ggplot version.
- `PlotMarginRight`: Numeric right plot margin for the static ggplot version.
- `PlotMarginBottom`: Numeric bottom plot margin for the static ggplot version.
- `PlotMarginLeft`: Numeric left plot margin for the static ggplot version.
- `interactive`: Logical; if TRUE, return an interactive plotly radar chart instead of a static ggplot. Default is codeFALSE.
- `InteractiveHeight`: Numeric height in pixels for the interactive widget.
- `InteractiveWidth`: Optional width passed to plotly layout. Defaults to NULL.
- `InteractiveAxisMin`: Optional numeric minimum for the interactive radial axis. If NULL, auto-detected from the summarized values.
- `InteractiveAxisMax`: Optional numeric maximum for the interactive radial axis. If NULL, auto-detected from the summarized values.
- `tooltip_digits`: Integer number of digits to show in interactive tooltips.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `GroupVariable`: strongDeprecated (since 19.15.0). Use codegroup_var instead.
- `TooltipDigits`: strongDeprecated (since 19.15.0). Use codetooltip_digits instead.
- `MakeInteractive`: strongDeprecated (since 19.15.0). Use codeinteractive instead.

**Returns:** A ggplot object when codeinteractive = FALSE, otherwise a plotly htmlwidget.

**See also:** None documented.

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

**Description:** Each cell represents the same predictor-outcome pair in two strata of long data. The first selected stratum occupies the top-left triangle and the second occupies the bottom-right triangle. Correlations are calculated by codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap() independently within each stratum, including covariate adjustment and FDR correction.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A long data frame with one column per measured variable and a column identifying the stratum of each record.
- `predictor_vars, outcome_vars`: Character vectors passed to codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap(). Predictors are rows and outcomes are columns. Defaults use numeric predictors (excluding codesplit_var) and the same variables as outcomes.
- `split_var`: Name of the column identifying strata.
- `split_levels`: Two observed values of codesplit_var, in triangle order. If omitted, exactly two observed values are required; factor order is respected, otherwise first-observed order is used.
- `covariates, method, Relabel, TreatOrdinalAs, min_n, eps, fdr_scope, IncludeTrendSymbol`: Passed to codelink[=PlotCorrelationsHeatmap]PlotCorrelationsHeatmap(). FDR correction is performed separately within each stratum, before any display alignment.
- `interactive`: Either code"none" (default) or code"plotly". Static plots are always returned; Plotly widgets require the suggested plotly package.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A list with codeUnadjusted and codeFDRCorrected, each containing a static codeplot and named lists of matrices coder, codep, and codenpairs, indexed by split level. codep and codep_fdr alias these branches. codeCorrelations holds the source results; codeResults contains one row per stratum and cell; codeMetadata records settings, axis order, counts, and unavailable results. Optional widgets are in codeInteractive$Plotly$Unadjusted and codeInteractive$Plotly$FDRCorrected.

**See also:** None documented.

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
- `data`: A data frame containing codeVar, codeGroup, and optional covariates.
- `Var`: Numeric outcome variable (tidy-eval).
- `group_var`: Grouping variable (<= 2 unique values).
- `covariates`: Character vector of covariates (default codeNULL).
- `nonparametric`: Logical. If codeFALSE, uses linear model + emmeans contrast. If codeTRUE, uses Wilcoxon (with residualization if covariates are present).
- `alternative`: Hypothesis alternative. For two groups, code"greater" tests whether the second factor level is greater than the first; defaults to code"two.sided".
- `annotation_text`: Optional manual annotation (e.g., "*", "ns").
- `show_ns`: Logical; if codeTRUE, display "ns" for non-significant results.
- `plot_title`: Optional custom plot title.
- `use_var_label_as_title`: Logical; if codeTRUE, uses variable label as title.
- `show_n`: Logical; if codeTRUE, display sample size per group.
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
- `p_label`: P-value annotation style: significance code"stars" (default), exact code"p_value", or code"both".
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `...`: Additional arguments reserved for future extensions.
- `Group`: strongDeprecated (since 19.15.0). Use codegroup_var instead.
- `covars`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A ggplot2 object. The exact test result is available from codeattr(plot, "comparison").

**See also:** None documented.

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
- `status_var`: Unquoted column name representing the binary condition status. Accepted encodings include numeric 0/1, logical TRUE/FALSE, factor values such as code"Yes" and code"No", and character values such as code"1" and code"0".
- `date_var`: Optional unquoted visit date column. This is required when codex_axis_type = "date" or codex_axis_type = "time_from_baseline".
- `participant_subset`: Optional vector of participant IDs to include.
- `max_participants`: Optional maximum number of participants to display after ordering is applied.
- `order_participants_by`: Character string controlling participant order in the plot. Options are code"first_positive", code"first_transition", code"ever_positive", code"ever_positive_then_burden", code"input_order", code"n_visits", code"n_positive", and code"pct_positive".
- `x_axis_type`: Character string indicating whether the x-axis should use aligned visit number (code"visit"), actual calendar date (code"date"), or elapsed time from each participant's baseline date (code"time_from_baseline").
- `time_from_baseline_unit`: Character string specifying the unit for codex_axis_type = "time_from_baseline". Options are code"days", code"months", and code"years".
- `show_transition_points`: Logical. If codeTRUE, transition visits are highlighted.
- `show_lines`: Logical. If codeTRUE, a swimmer line is drawn across visits within each participant.
- `show_y_axis_labels`: Logical. If codeTRUE, show participant labels on the y-axis. Defaults to codeFALSE.
- `interactive`: Logical. If codeTRUE, return an interactive plotly object. Defaults to codeFALSE.
- `plot_title`: Optional custom plot title.
- `x_label`: Optional x-axis label.
- `y_label`: Optional y-axis label. Defaults to codeNULL.
- `return_data`: Logical. If codeTRUE, return both the plot and the processed data.
- `make_interactive`: strongDeprecated (since 19.15.0). Use codeinteractive instead.

**Returns:** A codeggplot object by default. If codeinteractive = TRUE, returns a codeplotly object. If codereturn_data = TRUE, returns a list with: itemize item codeplot: the codeggplot or codeplotly object item codeplot_data: the processed visit-level plotting data item codeparticipant_summary: the participant-level summary table

**See also:** None documented.

## `PlotTimeDistribution`

**Purpose:** Plot Time Distribution

**Canonical usage**
```r
PlotTimeDistribution(
  data,
  DateVariable = "Date"
)
```

**Description:** This function plots the distribution of time-based data.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The data frame containing the time-based data.
- `DateVariable`: The name of the column in the data frame containing the date information. Default is "Date".
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A ggplot object displaying the distribution of time-based data.

**See also:** None documented.

## `PlotTimeSwimmer`

**Purpose:** Plot longitudinal swimmer timelines

**Canonical usage**
```r
PlotTimeSwimmer(
  data,
  id_var,
  Time,
  State = NULL,
  Event = NULL,
  EventType = NULL,
  TimeScale = c("from_first", "observed", "from_event"),
  EventReference = NULL,
  StateInterval = c("forward", "point"),
  Format = c("state_path", "visit_points", "event_rug", "minimal"),
  SortBy = c("duration", "last_time", "first_time", "state", "id"),
  TimeUnit = c("auto", "days", "weeks", "months", "years", "visits"),
  Relabel = TRUE,
  codebook = NULL,
  LineWidth = 5,
  PointSize = 2.5,
  Alpha = 0.9,
  BaseSize = 13
)
```

**Description:** Create swimmer-style longitudinal timeline plots from long-format visit data. Each row in the input data represents a subject visit or observation. The function can visualize longitudinal state trajectories, visit timing, and events over time.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame in long format with one row per visit or observation.
- `id_var`: Character string naming the participant ID column.
- `Time`: Character string naming the time variable.
- `State`: Optional character string naming a state/group variable used for coloring timelines or visit points.
- `Event`: Optional character string naming a logical or binary event indicator variable.
- `EventType`: Optional character string naming an event category variable. Used for event point shapes/colors.
- `TimeScale`: Character. One of code"from_first", code"observed", or code"from_event". code"observed" uses raw observed time values. code"from_first" normalizes each subject relative to their first observed timepoint. code"from_event" normalizes each subject relative to the first occurrence of codeEventReference.
- `EventReference`: Optional event value used when codeTimeScale = "from_event".
- `StateInterval`: Character. One of code"forward" or code"point". code"forward" extends the current state forward until the next visit. code"point" only colors visit points without extending intervals.
- `Format`: Character. One of code"state_path", code"visit_points", code"event_rug", or code"minimal".
- `SortBy`: Character. One of code"duration", code"last_time", code"first_time", code"state", or code"id".
- `TimeUnit`: Character. One of code"auto", code"days", code"weeks", code"months", code"years", or code"visits".
- `Relabel`: Logical. If codeTRUE, use labels from codeCodebook or variable attributes when available.
- `codebook`: Optional codebook data frame with columns codeVariable and codeLabel.
- `LineWidth`: Numeric line width for swimmer segments. Default is code5.
- `PointSize`: Numeric point size for visit/event points. Default is code2.5.
- `Alpha`: Numeric alpha transparency for swimmer segments. Default is code0.9.
- `BaseSize`: Base font size for the plot theme. Default is code13.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `ID`: strongDeprecated (since 19.15.0). Use codeid_var instead.
- `Codebook`: strongDeprecated (since 19.15.0). Use codecodebook instead.

**Returns:** A codeggplot object.

**See also:** None documented.

## `PlotVolcanoEffects`

**Purpose:** Plot volcano-style association effects

**Canonical usage**
```r
PlotVolcanoEffects(
  data,
  predictor_vars,
  outcome_var,
  covariates = NULL,
  OutcomeType = c("auto", "continuous", "categorical"),
  EffectMetric = c("auto", "cohens_d", "log2fc"),
  AdjustMethod = "fdr",
  Alpha = 0.05,
  Format = c("tiered", "classic", "fdr_only", "directional", "effect_gradient",
    "minimal", "neon"),
  LabelMode = c("none", "top_n", "raw", "significant", "fdr", "extreme"),
  TopN = 10,
  Relabel = TRUE,
  codebook = NULL,
  InteractiveLabels = TRUE,
  ColorBy = NULL,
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
  standardization_sample = c("model_complete", "feature_observed", "existing")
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
- `OutcomeType`: Outcome type. One of code"auto", code"continuous", or code"categorical". If code"auto", numeric outcomes are treated as continuous and nonnumeric two-level outcomes are treated as categorical.
- `EffectMetric`: Effect metric. One of code"auto", code"cohens_d", or code"log2fc". Used for two-group categorical outcomes. For continuous outcomes the default scales both variables.
- `AdjustMethod`: Multiple-comparison correction method passed to codestats::p.adjust(). Default is code"fdr".
- `Alpha`: Significance threshold for raw and adjusted p-values. Default is code0.05.
- `Format`: Color format. One of code"tiered", code"classic", code"fdr_only", code"directional", code"effect_gradient", code"minimal", or code"neon".
- `LabelMode`: Labeling mode. One of code"none", code"top_n", code"raw", code"significant", code"fdr", or code"extreme". code"raw" labels variables with codePValue < Alpha; code"significant" is retained as an alias for code"raw". code"fdr" labels variables with codeFDR < Alpha. The default is code"none".
- `TopN`: Number of variables to label when codeLabelMode is code"top_n" or code"extreme". Default is code10.
- `Relabel`: Logical. If codeTRUE, variable labels are used when available. Labels are pulled first from codeCodebook if supplied, then from variable label attributes. Default is codeTRUE.
- `codebook`: Optional codebook data frame with columns codeVariable and codeLabel.
- `InteractiveLabels`: Logical. If codeTRUE, a codetext aesthetic is added for compatibility with codeplotly::ggplotly(tooltip = "text"). Default is codeTRUE.
- `ColorBy`: Optional category mapping used to color points in both codeRawPPlot and codeFDRPlot. Supply either a data frame with codeVariable and codeCategory columns or a named atomic vector whose names are predictor variable names and whose values are categories. Tested predictors without a mapping are shown as code"Unmapped" in grey. When codeNULL (the default), the existing significance-based codeFormat colors are used unchanged.
- `TooltipData`: Optional one-row-per-variable data frame joined into the result table before plots are built.
- `TooltipFields`: Columns from codeTooltipData appended to interactive point tooltips. Defaults to every supplied annotation column.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `xVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `yVar`: strongDeprecated (since 19.15.0). Use codeoutcome_var instead.
- `Covariates`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Codebook`: strongDeprecated (since 19.15.0). Use codecodebook instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.
- `label_top_n`: Optional non-negative integer. Label every FDR-significant feature, then add features in ascending nominal p-value order until at least this many are labeled. FDR-significant labels are never capped by this value, including when it is zero. Uses codebook labels and requires codeggrepel. NULL preserves the existing codeLabelMode/codeTopN behavior.
- `outline_fdr`: Add black rings around points with FDR below codeAlpha.
- `color_values`: Optional named vector of colors for annotation categories or significance groups. Names define the legend order; absent categories remain in the legend to support common legends across panels.
- `xlim, ylim`: Optional finite increasing numeric pairs, applied as coordinate zooms to both plots. codeylim uses the displayed negative log10 scale. When report controls are requested, zero p-values are displayed at code-log10(.Machine$double.xmin) without changing the stored statistics.
- `max_labels`: Optional non-negative integer cap. Overrides codelabel_top_n and legacy label modes: select FDR-significant features first by nominal p-value, then fill with nominally significant features (p < codeAlpha). Never exceeds the cap; zero disables point labels. NULL preserves existing behavior.
- `label_strip`: Optional regex removed from displayed point labels only. All matches are removed; ResultsTable (including PlotLabel), codebook labels, tooltips, and statistics are unchanged by this argument.
- `Standardization`: Scale both, predictor only, or neither for continuous outcomes.
- `standardization_sample`: Complete model rows (existing) or each observed column.

**Returns:** A named list with codeRawPPlot, codeFDRPlot, and codeResultsTable. codeRawPPlot uses code-log10(PValue) on the y-axis. codeFDRPlot uses code-log10(FDR) on the y-axis. codeResultsTable is a tibble with one row per analyzed predictor. For continuous outcomes it includes codeR (the zero-order Pearson correlation between the predictor and outcome) and codeAdjustedR (the covariate-adjusted partial correlation, codeNA when no covariates are given). For two-group categorical outcomes it includes codeGroup1Level, codeGroup2Level, codeGroup1Mean, and codeGroup2Mean (the raw predictor means within each outcome group). These values are also surfaced in the codeTooltip column used by codeplotly::ggplotly(tooltip = "text").

**See also:** None documented.

## `PlotVolcanoPanels`

**Purpose:** Arrange feature volcano plots for multiple outcomes

**Canonical usage**
```r
PlotVolcanoPanels(fits, ncol, shared_axes = TRUE, collect_legend = TRUE)
```

**Description:** Arrange feature volcano plots for multiple outcomes

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `fits`: A non-empty named list of volcano results.
- `ncol`: Positive integer number of columns.
- `shared_axes`: Use the union of the displayed x/y ranges for every panel. FALSE retains each fit's coordinate limits.
- `collect_legend`: Collect compatible legends using patchwork.

**Returns:** A patchwork of raw-p-value volcano plots. Panel titles use codebook outcome labels stored by codelink[=PlotVolcanoEffects]PlotVolcanoEffects(), falling back to outcome names for older objects. Requires optional package codepatchwork. No files are saved.

**See also:** None documented.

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
  TreatOrdinalAs = "Continuous",
  Parametric = TRUE,
  alternative = c("two.sided", "greater", "less"),
  SigP_YCoord = 1.5,
  SigFDR_YCoord = 1.6,
  Pthresh = 0.05,
  PVar = "PValue"
)

CreateZScorePlot(...)
```

**Description:** This function generates a Z-score plot to compare multiple variables across different groups. It offers options for parametric or non-parametric tests, ordinal treatment, and custom labeling. Significant p-values and FDR-adjusted p-values are highlighted on the plot. codeCreateZScorePlot() has been superseded by codePlotZScore(). It remains available as a backwards-compatible alias and returns the same scientific visualization.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `CreateZScorePlot`

**Arguments**
- `data`: A dataframe containing the data to be analyzed.
- `TargetVar`: A string specifying the column name of the grouping variable.
- `variables`: A vector of strings specifying the column names of the variables to be analyzed.
- `VariableCategories`: An optional vector categorizing the variables.
- `Relabel`: Logical; if TRUE, variables will be relabeled using their labels from the dataframe.
- `sort`: Logical; if TRUE, variables will be sorted by category and p-value.
- `RemoveXAxisLabels`: Logical; if TRUE, X-axis labels will be removed.
- `Ordinal`: strongDeprecated (since 20.20.0). Use codeTreatOrdinalAs instead.
- `TreatOrdinalAs`: How ordinal variables are handled. This numeric plot accepts code"Continuous" or code"Exclude".
- `Parametric`: Logical; if TRUE, parametric tests (t-test/ANOVA) will be used; otherwise, non-parametric tests (Wilcoxon/Kruskal-Wallis) will be used.
- `alternative`: Hypothesis alternative for two-group tests. code"greater" tests whether the second group factor level is greater than the first.
- `SigP_YCoord`: Numeric; the y-coordinate for marking significant p-values.
- `SigFDR_YCoord`: Numeric; the y-coordinate for marking significant FDR-adjusted p-values.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Variables`: strongDeprecated (since 19.15.0). Use codevariables instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.
- `...`: Arguments passed to codelink[=PlotZScore]PlotZScore().

**Returns:** A ggplot object representing the Z-score plot.

**See also:** None documented.

## `PrepareMaskedProjection`

**Purpose:** Prepare reusable calibration for a missing-variable projection

**Canonical usage**
```r
PrepareMaskedProjection(model, mask, gaussian_bandwidth = NULL)
```

**Description:** Prepare reusable calibration for a missing-variable projection

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `model`: A full fitted clustering model with training data and folds.
- `mask`: Character vector of training variables to omit.
- `gaussian_bandwidth`: codeNULL follows saved provenance. code"auto" recalculates the Gaussian SOM bandwidth from masked cross-fitted training distances; code"stored" preserves its saved value. Legacy Gaussian models without provenance require an explicit choice.

**Returns:** A copy of the fitted model with a reusable masked-reference cache. Assign the return value to retain it across calls and serialization.

**See also:** None documented.

## `PrepNumericData`

**Purpose:** Prepare numeric data safely for analysis

**Canonical usage**
```r

```

**Description:** Safely coerces selected variables in a data frame to numeric format while preserving column names and replacing non-finite values (codeInf, code-Inf, codeNaN) with codeNA.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Character vector of variable names to process. Defaults to all columns.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A data frame with selected variables converted to numeric and non-finite values replaced with codeNA.

**See also:** None documented.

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

**Description:** codePrepSPSS() converts column names to SPSS-safe variable names while preserving the original column names as variable labels. It also returns and optionally writes a name map so users can track original and exported names.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame or tibble.
- `path`: Optional file path ending in code.sav. If supplied, the prepared data are written using codehaven::write_sav().
- `name_map_path`: Optional file path for saving the name map as a CSV.
- `label_map_path`: Optional file path for saving the label map (all truncated labels alongside their original text) as a CSV.
- `return`: One of code"list", code"data", or code"map".
- `quiet`: Logical. If codeFALSE, prints a compact summary.
- `show_map`: Logical. If codeTRUE, prints the full original-to-SPSS name map. The default is codeFALSE because large scientific datasets can have thousands of renamed variables.
- `max_length`: Maximum SPSS variable-name length. Defaults to 64.
- `max_label_length`: Maximum value-label length in bytes. Defaults to 120, the SPSS limit enforced by codehaven::write_sav(). Factor levels and value labels longer than this are truncated and recorded in the label map.
- `compress`: Compression type passed to codehaven::write_sav().
- `...`: Additional arguments passed to codehaven::write_sav() if codepath is supplied.

**Returns:** Depending on codereturn, either a list (with elements codedata, codename_map, and codelabel_map), the prepared data frame, or the name map.

**See also:** None documented.

## `Project_SOMClust`

**Purpose:** Project cases through a fitted clustering model

**Canonical usage**
```r
ProjectCluster(object, data, ..., vars_cluster = NULL, min_observed = 0.5)

\method{ProjectCluster}{Pipeline_SOM_MClust}(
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

Project_SOMClust(...)

ProjectSOMCluster(...)
```

**Description:** Projects codedata through the frozen preprocessing, reduction, and clustering layers stored in codeobject. Dispatch is determined by the fitted model's verbPipeline_* class; callers do not select a method-specific projector. Train once, project many: a reusable unsupervised clinical phenotyping framework that learns phenotype structure in a training cohort and projects new participants into the fixed phenotype space while quantifying membership Uncertainty and projection fit. Given a fitted codeCreateClusterModel_SOM_MClust() object, project a new data frame onto: itemize item The same Z-score scaling (via SciDataReportR::ProjectZScore()) when the training object used computed or projected Z-scores. item The same SOM (kohonen), using codekohonen::map(). item The same node-level latent profiles and posterior probabilities. If the training object used codeZScoreType = "PreZScored", this function expects the new data already contains the same Z-score columns (by name) stored in codeobject$ZScoreVars. No re-zscoring is performed. For each projected case, the function: itemize item Assigns a SOM node and distance to BMU. item Maps node-level cluster/posterior probabilities to the individual. item Scores novelty at three levels (see Details of codelink[=ProjectCluster]ProjectCluster()): itemize item person: codeNoveltyP, a cross-fitted empirical novelty p-value (conformal-style; the share of training people at least as far from the map), codeNoveltyQ (Benjamini-Hochberg across the projected cohort) and codeFlag_Outlier (codeNoveltyP <= outlier_alpha, with the minimum-tail resolution fallback); item cohort: codeProjectionFit$cohort_shift (including marker structure) and codeProjectionFit$structure; item group: codeNoveltyGroups, people who are unusual together. item Combines these with membership into codeFitClass. Person tables retain input order and the supplied ID column. DataWithClusters includes .row_id only when id_var is absent; residual/reference tables keep internal row keys for joins. Missing data: itemize item Only rows with complete Z-scores are mapped to the SOM. item Rows with missing Z-scores receive NA for SOM_Node, SOM_Distance, and the cluster label. Compatibility wrapper for codelink[=ProjectCluster]ProjectCluster(). Deprecated alias for codelink[=ProjectCluster]ProjectCluster().

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `ProjectCluster`, `ProjectSOMCluster`

**Arguments**
- `object`: A fitted SOM cluster model.
- `data`: Data frame of new cases to project.
- `...`: Arguments passed to codelink[=ProjectCluster]ProjectCluster().
- `vars_cluster`: NULL uses training variable names. An unnamed character vector supplies data column names in training order. A named vector maps model variable names to data columns; unspecified variables retain their training names. Absent columns are detected automatically. Mapping is saved in Specification$projection$vars_cluster. Model-named scoring columns in the result contain the mapped values, including when names are swapped.
- `min_observed`: Minimum proportion of model variables observed per person (default 0.5). At least two variables are also required. People below either threshold remain verbNot mapped (incomplete data).
- `ClusterVariableName`: Optional name for the cluster column; defaults to codeobject$ClusterVariableName. If that column already exists in codedata it is overwritten (with a message).
- `unusual_alpha`: Person-level distance-fit threshold (default 0.01). DistanceFit is Typical above this cutoff, Unusual up to it, or Outlier below outlier_alpha. Independent of the new-group screen.
- `outlier_alpha`: Person-level outlier threshold (default 0.001), no larger than unusual_alpha. Below empirical resolution, uses the minimum NoveltyP tail instead, with a message and an explicit Specification rule.
- `group_screen_alpha`: Per-person screen that feeds the group search (default 0.05): people with codeNoveltyP <= group_screen_alpha are codeFlag_Unusual. Pooling weakly unusual people is how a group can be detected even when no member is an individual outlier.
- `novel_group_min_n`: Minimum unusual people in a group for it to be a candidate new phenotype (default 10).
- `novel_group_min_screens`: Positive integer number of qualifying screen levels required for a candidate group, including its own (default 2).
- `novel_group_min_overlap`: Overlap required between qualifying groups: intersection divided by the smaller membership, in (0, 1] (default 0.5).
- `benchmark_resamples`: Positive integer replacement draws for size-matched no-shift effect ranges (default 500); no maps or mixtures are refitted.
- `structure_test`: Logical; test whether markers relate to each other as in training (default codeTRUE). See codelink[=CompareClusterStructure]CompareClusterStructure(). Adds codeProjectionFit$structure (overall and within-cluster network comparisons) and a "Marker structure" row to codecohort_shift, whose no-shift range is 0 to the 95th percentile of the largest edge difference across size-ratio-matched training splits. Rank correlations ignore marker level and scale, so this test can flag cohorts the distance tests pass.
- `structure_n_perm`: Permutations for the structure test (default 2000).
- `seed`: Root projection seed (default 23492L). Novelty uses this seed and benchmark uses seed + 934523 (modulo the largest R integer). The caller's random stream is restored. Stored only in Specification$seed; derived seeds are only in Specification$seeds.
- `missing_variables`: Deprecated in 21.38.0. Retained for one version; supplying it emits a message and does not change automatic masking.
- `mask_recovery_threshold`: Per-cluster reference recall required for recovery (default 0.8). Failed clusters set codeFlag_UnreliableCluster.

**Returns:** A method-specific projection result with the common codeProjectionFit contract. Projected node probabilities, probability plots and groups are in ProjectionFit. DataWithClusters is the only person-level table and retains every input row and all mapping diagnostics. There is no ProjectionFit$individual duplicate. ProjectionFit$summary is retained. id_var retains the model's identifier for probability exports. A list of class code"Project_SOMClust" with components: itemize item codevars_used, codeClusterVariableName item codeDataWithClusters: codedata with only the requested cluster and projection-fit columns appended. item codeProjectionFit: full-length map-fit diagnostics, cohort and cluster summaries, node probabilities, groups, training-support violations, policy, and plots. item codeModelInfo_SOM, codeModelInfo_MClust: references to the original model objects for convenience.

**See also:** None documented.

## `Project_ZScore`

**Purpose:** Project standardized scores onto new data using external parameters

**Canonical usage**
```r
ProjectZScore(
  data,
  variables = NULL,
  parameters,
  ParameterInputType = c("df_parameter", "ZScoreObj", "ExternalDataframe"),
  names_prefix = "Z_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE
)

Project_ZScore(...)
```

**Description:** codeProject_ZScore() has been superseded by codeProjectZScore(). It remains available as a backwards-compatible alias and returns the same projected Z-score object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `ProjectZScore`

**Arguments**
- `data`: Data frame on which to project scores.
- `variables`: Character vector; if NULL, project onto all variables for which parameters exist and that are present in df.
- `parameters`: Source of parameters, interpreted by ParameterInputType: itemize item "df_parameter": a data frame with cols Variable, N, Mean, SD item "ZScoreObj": output object from CreateZScoreObject() item "ExternalDataframe": a raw reference data frame; parameters are estimated via CreateZScoreObject() on that frame.
- `ParameterInputType`: One of "df_parameter", "ZScoreObj", "ExternalDataframe".
- `names_prefix`: Prefix for projected variable names.
- `RetainLabels`: Logical; if TRUE and Hmisc available, copy labels from df to new variables.
- `RenameLabels`: Logical; if TRUE, prefix labels the same way as names.
- `center`: Logical; used when ParameterInputType is "df_parameter" or "ExternalDataframe". Ignored for "ZScoreObj" (it uses stored flags).
- `scale`: Logical; same logic as codecenter.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=ProjectZScore]ProjectZScore().

**Returns:** List with same structure as CreateZScoreObject(): itemize item ZScores: projected standardized variables only item DataWithZ: df with projected scores appended item Parameters: parameter data frame actually used for projection item Center, Scale: flags used

**See also:** None documented.

## `ProjectCluster`

**Purpose:** Project cases through a fitted clustering model

**Canonical usage**
```r
ProjectCluster(object, data, ..., vars_cluster = NULL, min_observed = 0.5)

\method{ProjectCluster}{Pipeline_SOM_MClust}(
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

Project_SOMClust(...)

ProjectSOMCluster(...)
```

**Description:** Projects codedata through the frozen preprocessing, reduction, and clustering layers stored in codeobject. Dispatch is determined by the fitted model's verbPipeline_* class; callers do not select a method-specific projector. Train once, project many: a reusable unsupervised clinical phenotyping framework that learns phenotype structure in a training cohort and projects new participants into the fixed phenotype space while quantifying membership Uncertainty and projection fit. Given a fitted codeCreateClusterModel_SOM_MClust() object, project a new data frame onto: itemize item The same Z-score scaling (via SciDataReportR::ProjectZScore()) when the training object used computed or projected Z-scores. item The same SOM (kohonen), using codekohonen::map(). item The same node-level latent profiles and posterior probabilities. If the training object used codeZScoreType = "PreZScored", this function expects the new data already contains the same Z-score columns (by name) stored in codeobject$ZScoreVars. No re-zscoring is performed. For each projected case, the function: itemize item Assigns a SOM node and distance to BMU. item Maps node-level cluster/posterior probabilities to the individual. item Scores novelty at three levels (see Details of codelink[=ProjectCluster]ProjectCluster()): itemize item person: codeNoveltyP, a cross-fitted empirical novelty p-value (conformal-style; the share of training people at least as far from the map), codeNoveltyQ (Benjamini-Hochberg across the projected cohort) and codeFlag_Outlier (codeNoveltyP <= outlier_alpha, with the minimum-tail resolution fallback); item cohort: codeProjectionFit$cohort_shift (including marker structure) and codeProjectionFit$structure; item group: codeNoveltyGroups, people who are unusual together. item Combines these with membership into codeFitClass. Person tables retain input order and the supplied ID column. DataWithClusters includes .row_id only when id_var is absent; residual/reference tables keep internal row keys for joins. Missing data: itemize item Only rows with complete Z-scores are mapped to the SOM. item Rows with missing Z-scores receive NA for SOM_Node, SOM_Distance, and the cluster label. Compatibility wrapper for codelink[=ProjectCluster]ProjectCluster(). Deprecated alias for codelink[=ProjectCluster]ProjectCluster().

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `Project_SOMClust`, `ProjectSOMCluster`

**Arguments**
- `object`: A fitted SOM cluster model.
- `data`: Data frame of new cases to project.
- `...`: Arguments passed to codelink[=ProjectCluster]ProjectCluster().
- `vars_cluster`: NULL uses training variable names. An unnamed character vector supplies data column names in training order. A named vector maps model variable names to data columns; unspecified variables retain their training names. Absent columns are detected automatically. Mapping is saved in Specification$projection$vars_cluster. Model-named scoring columns in the result contain the mapped values, including when names are swapped.
- `min_observed`: Minimum proportion of model variables observed per person (default 0.5). At least two variables are also required. People below either threshold remain verbNot mapped (incomplete data).
- `ClusterVariableName`: Optional name for the cluster column; defaults to codeobject$ClusterVariableName. If that column already exists in codedata it is overwritten (with a message).
- `unusual_alpha`: Person-level distance-fit threshold (default 0.01). DistanceFit is Typical above this cutoff, Unusual up to it, or Outlier below outlier_alpha. Independent of the new-group screen.
- `outlier_alpha`: Person-level outlier threshold (default 0.001), no larger than unusual_alpha. Below empirical resolution, uses the minimum NoveltyP tail instead, with a message and an explicit Specification rule.
- `group_screen_alpha`: Per-person screen that feeds the group search (default 0.05): people with codeNoveltyP <= group_screen_alpha are codeFlag_Unusual. Pooling weakly unusual people is how a group can be detected even when no member is an individual outlier.
- `novel_group_min_n`: Minimum unusual people in a group for it to be a candidate new phenotype (default 10).
- `novel_group_min_screens`: Positive integer number of qualifying screen levels required for a candidate group, including its own (default 2).
- `novel_group_min_overlap`: Overlap required between qualifying groups: intersection divided by the smaller membership, in (0, 1] (default 0.5).
- `benchmark_resamples`: Positive integer replacement draws for size-matched no-shift effect ranges (default 500); no maps or mixtures are refitted.
- `structure_test`: Logical; test whether markers relate to each other as in training (default codeTRUE). See codelink[=CompareClusterStructure]CompareClusterStructure(). Adds codeProjectionFit$structure (overall and within-cluster network comparisons) and a "Marker structure" row to codecohort_shift, whose no-shift range is 0 to the 95th percentile of the largest edge difference across size-ratio-matched training splits. Rank correlations ignore marker level and scale, so this test can flag cohorts the distance tests pass.
- `structure_n_perm`: Permutations for the structure test (default 2000).
- `seed`: Root projection seed (default 23492L). Novelty uses this seed and benchmark uses seed + 934523 (modulo the largest R integer). The caller's random stream is restored. Stored only in Specification$seed; derived seeds are only in Specification$seeds.
- `missing_variables`: Deprecated in 21.38.0. Retained for one version; supplying it emits a message and does not change automatic masking.
- `mask_recovery_threshold`: Per-cluster reference recall required for recovery (default 0.8). Failed clusters set codeFlag_UnreliableCluster.

**Returns:** A method-specific projection result with the common codeProjectionFit contract. Projected node probabilities, probability plots and groups are in ProjectionFit. DataWithClusters is the only person-level table and retains every input row and all mapping diagnostics. There is no ProjectionFit$individual duplicate. ProjectionFit$summary is retained. id_var retains the model's identifier for probability exports. A list of class code"Project_SOMClust" with components: itemize item codevars_used, codeClusterVariableName item codeDataWithClusters: codedata with only the requested cluster and projection-fit columns appended. item codeProjectionFit: full-length map-fit diagnostics, cohort and cluster summaries, node probabilities, groups, training-support violations, policy, and plots. item codeModelInfo_SOM, codeModelInfo_MClust: references to the original model objects for convenience.

**See also:** None documented.

## `ProjectFeatureSetScores`

**Purpose:** Apply fitted feature-set transformations without refitting

**Canonical usage**
```r
ProjectFeatureSetScores(object, data)
```

**Description:** Apply fitted feature-set transformations without refitting

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `object`: Object from codelink[=CreateFeatureSetScoreObj]CreateFeatureSetScoreObj().
- `data`: New participant rows with training feature names.

**Returns:** Updated scoring object with new scores and coverage.

**See also:** None documented.

## `ProjectPCA`

**Purpose:** Project PCA scores onto new data

**Canonical usage**
```r
ProjectPCA(
  data,
  VarsToReduce = NULL,
  PCAInput,
  InputType = c("PCAObj", "LoadingTable"),
  center = TRUE,
  scale = TRUE,
  require_all_vars = FALSE
)
```

**Description:** Use an existing PCA solution (either a PCA object from CreatePCAObject or a loading table) to compute principal component scores on a new dataset.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame on which to project PCA scores.
- `VarsToReduce`: Optional character vector of variable names to use. If NULL, uses all variables that appear in both Data and the PCA solution.
- `PCAInput`: Either: itemize item the full object returned by CreatePCAObject (when InputType = "PCAObj"), or item a loading table like CreatePCAObject()$LoadingTable (when InputType = "LoadingTable").
- `InputType`: One of "PCAObj" or "LoadingTable".
- `center`: Logical; only used when InputType is "LoadingTable". For "PCAObj", the centering choice is taken from PCAInput$ScaleParams$center and this argument is ignored (with a warning if it conflicts).
- `scale`: Logical; only used when InputType is "LoadingTable". For "PCAObj", the scaling choice is taken from PCAInput$ScaleParams$scale and this argument is ignored (with a warning if it conflicts).
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `require_all_vars`: If codeTRUE, require every fitted PCA variable for projection and reject nonnumeric variables. The default codeFALSE retains the historical partial-variable behavior.

**Returns:** A list with: itemScoresData frame of projected PCA scores. itemCombinedDataOriginal Data with scores appended as new columns. itemLoadingsUsedMatrix of loadings used for projection. itemPCAObjPCA object used (if InputType is "PCAObj"), otherwise NULL. itemVarsUsedVariables used from Data for projection. itemCenterLogical flag indicating whether centering was applied for projection. itemScaleLogical flag indicating whether scaling was applied for projection.

**See also:** None documented.

## `ProjectPEER`

**Purpose:** Project PEER scores onto new data

**Canonical usage**
```r
ProjectPEER(data, PEERInput)
```

**Description:** Uses the fitted feature order, scaling and missing-data policy without refitting. All training features and adjustment columns are required. The peer package is only needed for fitting. Review the training ProjectionAgreement before use. Projection uses a unit normal factor prior and fixed training posterior mean weights and noise precisions. It ignores weight uncertainty and holds known covariates fixed. Scores are approximate and may differ from fitted scores.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: Data frame of new observations.
- `PEERInput`: Full fitted object from codelink[=CalcPEERObj]CalcPEERObj().

**Returns:** A ProjectPEERObj with Scores, CombinedData, LoadingsUsed, PEERObj, VarsUsed, Center, Scale, Preprocessing and Mode. Excluded rows retain NA scores.

**See also:** None documented.

## `ProjectRCI`

**Purpose:** Project a trained RCI object onto new data

**Canonical usage**
```r
ProjectRCI(
  data,
  Object,
  id_var = NULL
)
```

**Description:** Apply previously learned regression-based Reliable Change Index (RCI) models to a new or expanded longitudinal dataset WITHOUT refitting models.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `Object`: A SciDataReportR_RCI object created with codeCreateRCIObject().
- `id_var`: Optional ID column override.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `ID`: strongDeprecated (since 19.15.0). Use codeid_var instead.

**Returns:** A projected SciDataReportR_RCI object.

**See also:** None documented.

## `ProjectSOMCluster`

**Purpose:** Project cases through a fitted clustering model

**Canonical usage**
```r
ProjectCluster(object, data, ..., vars_cluster = NULL, min_observed = 0.5)

\method{ProjectCluster}{Pipeline_SOM_MClust}(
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

Project_SOMClust(...)

ProjectSOMCluster(...)
```

**Description:** Projects codedata through the frozen preprocessing, reduction, and clustering layers stored in codeobject. Dispatch is determined by the fitted model's verbPipeline_* class; callers do not select a method-specific projector. Train once, project many: a reusable unsupervised clinical phenotyping framework that learns phenotype structure in a training cohort and projects new participants into the fixed phenotype space while quantifying membership Uncertainty and projection fit. Given a fitted codeCreateClusterModel_SOM_MClust() object, project a new data frame onto: itemize item The same Z-score scaling (via SciDataReportR::ProjectZScore()) when the training object used computed or projected Z-scores. item The same SOM (kohonen), using codekohonen::map(). item The same node-level latent profiles and posterior probabilities. If the training object used codeZScoreType = "PreZScored", this function expects the new data already contains the same Z-score columns (by name) stored in codeobject$ZScoreVars. No re-zscoring is performed. For each projected case, the function: itemize item Assigns a SOM node and distance to BMU. item Maps node-level cluster/posterior probabilities to the individual. item Scores novelty at three levels (see Details of codelink[=ProjectCluster]ProjectCluster()): itemize item person: codeNoveltyP, a cross-fitted empirical novelty p-value (conformal-style; the share of training people at least as far from the map), codeNoveltyQ (Benjamini-Hochberg across the projected cohort) and codeFlag_Outlier (codeNoveltyP <= outlier_alpha, with the minimum-tail resolution fallback); item cohort: codeProjectionFit$cohort_shift (including marker structure) and codeProjectionFit$structure; item group: codeNoveltyGroups, people who are unusual together. item Combines these with membership into codeFitClass. Person tables retain input order and the supplied ID column. DataWithClusters includes .row_id only when id_var is absent; residual/reference tables keep internal row keys for joins. Missing data: itemize item Only rows with complete Z-scores are mapped to the SOM. item Rows with missing Z-scores receive NA for SOM_Node, SOM_Distance, and the cluster label. Compatibility wrapper for codelink[=ProjectCluster]ProjectCluster(). Deprecated alias for codelink[=ProjectCluster]ProjectCluster().

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `ProjectCluster`, `Project_SOMClust`

**Arguments**
- `object`: A fitted SOM cluster model.
- `data`: Data frame of new cases to project.
- `...`: Arguments passed to codelink[=ProjectCluster]ProjectCluster().
- `vars_cluster`: NULL uses training variable names. An unnamed character vector supplies data column names in training order. A named vector maps model variable names to data columns; unspecified variables retain their training names. Absent columns are detected automatically. Mapping is saved in Specification$projection$vars_cluster. Model-named scoring columns in the result contain the mapped values, including when names are swapped.
- `min_observed`: Minimum proportion of model variables observed per person (default 0.5). At least two variables are also required. People below either threshold remain verbNot mapped (incomplete data).
- `ClusterVariableName`: Optional name for the cluster column; defaults to codeobject$ClusterVariableName. If that column already exists in codedata it is overwritten (with a message).
- `unusual_alpha`: Person-level distance-fit threshold (default 0.01). DistanceFit is Typical above this cutoff, Unusual up to it, or Outlier below outlier_alpha. Independent of the new-group screen.
- `outlier_alpha`: Person-level outlier threshold (default 0.001), no larger than unusual_alpha. Below empirical resolution, uses the minimum NoveltyP tail instead, with a message and an explicit Specification rule.
- `group_screen_alpha`: Per-person screen that feeds the group search (default 0.05): people with codeNoveltyP <= group_screen_alpha are codeFlag_Unusual. Pooling weakly unusual people is how a group can be detected even when no member is an individual outlier.
- `novel_group_min_n`: Minimum unusual people in a group for it to be a candidate new phenotype (default 10).
- `novel_group_min_screens`: Positive integer number of qualifying screen levels required for a candidate group, including its own (default 2).
- `novel_group_min_overlap`: Overlap required between qualifying groups: intersection divided by the smaller membership, in (0, 1] (default 0.5).
- `benchmark_resamples`: Positive integer replacement draws for size-matched no-shift effect ranges (default 500); no maps or mixtures are refitted.
- `structure_test`: Logical; test whether markers relate to each other as in training (default codeTRUE). See codelink[=CompareClusterStructure]CompareClusterStructure(). Adds codeProjectionFit$structure (overall and within-cluster network comparisons) and a "Marker structure" row to codecohort_shift, whose no-shift range is 0 to the 95th percentile of the largest edge difference across size-ratio-matched training splits. Rank correlations ignore marker level and scale, so this test can flag cohorts the distance tests pass.
- `structure_n_perm`: Permutations for the structure test (default 2000).
- `seed`: Root projection seed (default 23492L). Novelty uses this seed and benchmark uses seed + 934523 (modulo the largest R integer). The caller's random stream is restored. Stored only in Specification$seed; derived seeds are only in Specification$seeds.
- `missing_variables`: Deprecated in 21.38.0. Retained for one version; supplying it emits a message and does not change automatic masking.
- `mask_recovery_threshold`: Per-cluster reference recall required for recovery (default 0.8). Failed clusters set codeFlag_UnreliableCluster.

**Returns:** A method-specific projection result with the common codeProjectionFit contract. Projected node probabilities, probability plots and groups are in ProjectionFit. DataWithClusters is the only person-level table and retains every input row and all mapping diagnostics. There is no ProjectionFit$individual duplicate. ProjectionFit$summary is retained. id_var retains the model's identifier for probability exports. A list of class code"Project_SOMClust" with components: itemize item codevars_used, codeClusterVariableName item codeDataWithClusters: codedata with only the requested cluster and projection-fit columns appended. item codeProjectionFit: full-length map-fit diagnostics, cohort and cluster summaries, node probabilities, groups, training-support violations, policy, and plots. item codeModelInfo_SOM, codeModelInfo_MClust: references to the original model objects for convenience.

**See also:** None documented.

## `ProjectUMAP`

**Purpose:** Project observations into a fitted UMAP embedding

**Canonical usage**
```r
ProjectUMAP(data, UMAPInput)
```

**Description:** Project observations into a fitted UMAP embedding

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: New wide data frame containing all fitted measurements.
- `UMAPInput`: Fitted codelink[=CreateUMAPObj]CreateUMAPObj() result.

**Returns:** Aligned scores, plot, preprocessing and original model.

**See also:** None documented.

## `ProjectZScore`

**Purpose:** Project standardized scores onto new data using external parameters

**Canonical usage**
```r
ProjectZScore(
  data,
  variables = NULL,
  parameters,
  ParameterInputType = c("df_parameter", "ZScoreObj", "ExternalDataframe"),
  names_prefix = "Z_",
  RetainLabels = TRUE,
  RenameLabels = TRUE,
  center = TRUE,
  scale = TRUE
)

Project_ZScore(...)
```

**Description:** codeProject_ZScore() has been superseded by codeProjectZScore(). It remains available as a backwards-compatible alias and returns the same projected Z-score object.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `Project_ZScore`

**Arguments**
- `data`: Data frame on which to project scores.
- `variables`: Character vector; if NULL, project onto all variables for which parameters exist and that are present in df.
- `parameters`: Source of parameters, interpreted by ParameterInputType: itemize item "df_parameter": a data frame with cols Variable, N, Mean, SD item "ZScoreObj": output object from CreateZScoreObject() item "ExternalDataframe": a raw reference data frame; parameters are estimated via CreateZScoreObject() on that frame.
- `ParameterInputType`: One of "df_parameter", "ZScoreObj", "ExternalDataframe".
- `names_prefix`: Prefix for projected variable names.
- `RetainLabels`: Logical; if TRUE and Hmisc available, copy labels from df to new variables.
- `RenameLabels`: Logical; if TRUE, prefix labels the same way as names.
- `center`: Logical; used when ParameterInputType is "df_parameter" or "ExternalDataframe". Ignored for "ZScoreObj" (it uses stored flags).
- `scale`: Logical; same logic as codecenter.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.
- `...`: Arguments passed to codelink[=ProjectZScore]ProjectZScore().

**Returns:** List with same structure as CreateZScoreObject(): itemize item ZScores: projected standardized variables only item DataWithZ: df with projected scores appended item Parameters: parameter data frame actually used for projection item Center, Scale: flags used

**See also:** None documented.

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

**Description:** codeReadSciData() imports common scientific data file formats while preserving original column names and labels as much as possible. It optionally calls codeInspectFile() before import to flag common issues such as multiple sheets, metadata rows, unnamed columns, duplicate column names, and formatting.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `path`: Path to the file.
- `sheet`: Sheet name or index for Excel files.
- `header_row`: Row containing column names for Excel files. If codeNULL, codeReadSciData() may use the probable header row detected by codeInspectFile().
- `col_names`: Passed to file readers where applicable. For Excel files, use codeTRUE, codeFALSE, or a character vector.
- `range`: Optional Excel range passed to codereadxl::read_excel().
- `inspect`: Logical. If codeTRUE, inspect the file before importing.
- `print_inspection`: Logical. If codeTRUE, print compact inspection results when issues are detected. Defaults to codeinteractive().
- `strict`: Logical. If codeTRUE, stop when inspection detects potential issues.
- `guess_max`: Maximum rows used for type guessing where supported.
- `delim`: Delimiter for code.txt files. Defaults to tab.
- `repair_names`: Logical. If codeTRUE, repair blank and duplicate column names after import.
- `inspect_styles`: Logical. If codeTRUE, inspect Excel workbook formatting. This can be slower and noisier for large workbooks.
- `fast_delimited`: Logical. If codeTRUE, use codedata.table::fread() for delimited text files when available and when no extra reader arguments are supplied through code.... This is usually much faster than codereadr for large code.csv, code.tsv, and code.txt files.
- `...`: Additional arguments passed to the underlying reader.

**Returns:** Imported data object. Inspection metadata is attached as the codescidata_inspection attribute when codeinspect = TRUE.

**See also:** codelink[=InspectFile]InspectFile() to inspect a file without importing it, codelink[=CreateVariableTypesTemplate]CreateVariableTypesTemplate() to build a codebook from the imported frame, and codelink[=RevalueData]RevalueData() to apply it.

## `RefitSOMSensitivity`

**Purpose:** Refit an explicit participant-exclusion SOM sensitivity model

**Canonical usage**
```r
RefitSOMSensitivity(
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
- `object`: A confirmed or ordinary codePipeline_SOM_MClust object.
- `data`: The original analysis data.
- `exclude_row_ids`: Explicit code.row_id values to exclude.
- `exclusion_reason`: Human-readable reason recorded in provenance.
- `stability_resamples`: Sensitivity-model refits, default 30.
- `seed`: Root random seed for the refits, default 23492L.
- `...`: Additional arguments passed to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Returns:** A separate codePipeline_SOM_MClust sensitivity model.

**See also:** None documented.

## `removeString`

**Purpose:** Remove Strings from a Vector

**Canonical usage**
```r
removeString(Orig, Remove)
```

**Description:** This function removes strings from a vector that are present in another vector.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `Orig`: The original vector containing strings.
- `Remove`: The vector of strings to be removed from the original vector.

**Returns:** A vector containing the strings from the original vector that were not present in the removal vector.

**See also:** codelink[=getNumVars]getNumVars(), codelink[=getCatVars]getCatVars(), and codelink[=getBinaryVars]getBinaryVars(), which produce the vectors this usually trims.

## `ReplaceMissingCode`

**Purpose:** Replace Missing Codes with NA

**Canonical usage**
```r
ReplaceMissingCode(
  data,
  codebook
)
```

**Description:** This function replaces specified missing codes in a data frame with codeNA values based on a given variable codebook.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing the data.
- `codebook`: A data frame containing the variable codebook. It must have columns codeVariable and codeMissingCode. codeVariable names the column in codedata; codeMissingCode holds the code, or several codes separated by commas or semicolons, to replace with codeNA. Rows with a missing or blank codeMissingCode are skipped.
- `DataFrame`: strongDeprecated (since 19.15.0). Use codedata instead.
- `VariableCodebook`: strongDeprecated (since 19.15.0). Use codecodebook instead.

**Returns:** A data frame with specified missing codes replaced by codeNA.

**See also:** codelink[=CreateVariableTypesTemplate]CreateVariableTypesTemplate(), which generates a codebook with a codeMissingCode column ready to fill in, and codelink[=RevalueData]RevalueData(), which applies missing codes as part of the full relabelling workflow.

## `ReplaceMissingLabels`

**Purpose:** Replace Missing Labels in Dataframe Columns

**Canonical usage**
```r

```

**Description:** This function iterates through the columns of a dataframe and assigns the column name as the label to any column that does not have a label.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A dataframe.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** The input dataframe with missing labels replaced.

**See also:** None documented.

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

**Description:** Revalues variables in a dataset using a VarTypes codebook.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data.frame or tibble to be revalued.
- `codebook`: A data.frame with columns: Variable, Recode, Code, Type, Label, MissingCode, TimeUnit, TimeFormat. Only Variable is required. (Backward compatible: if MissingCode is absent/NA, will fall back to Missing.)
- `missingVal`: Default value to treat as missing when VarTypes$MissingCode is absent or NA.
- `splitchar`: Separator used in VarTypes$Code between pairs (default ";").
- `on_error`: Whether to stop at the first variable-level error (the default) or continue and record errors in the returned object.
- `DatatoRevalue`: strongDeprecated (since 19.15.0). Use codedata instead.
- `VarTypes`: strongDeprecated (since 19.15.0). Use codecodebook instead.
- `time_types`: Optional named character overrides: clock or duration. Resolve before codebook Type declarations, then attached scidr_type metadata.
- `time_units`: Named input-unit overrides for numeric temporal columns: secs, mins, hours, days, weeks (usual aliases accepted). Existing typed hms/difftime objects retain their own physical values and unit attributes.
- `time_formats`: Named text-format overrides: HMS, HM or MS. Text durations require an explicit format; clock text supports HMS or HM. Fractional seconds and signed/long durations are supported. No midnight rollover is inferred.

**Returns:** A list with: RevaluedData (data), warninglist (character), recodedvars (character), not_in_data (character), and errors (data frame with codeVariable and codeError columns). In the default codeon_error = "stop" mode, an error names the offending variable and preserves the underlying message.

**See also:** None documented.

## `ReValueFactors`

**Purpose:** Revalue Factors

**Canonical usage**
```r
ReValueFactors(
  data,
  codebook
)
```

**Description:** This function revalues factor variables in a dataset according to the specifications provided in a codebook.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: The dataset to be revalued.
- `codebook`: A data frame containing information about the variables and how they should be revalued. It should have columns: Variable (variable names), Recode (yes/no for recoding), and Code (the revalue codes separated by "=" and ","). DO NOT USE COMMAS ANYWHERE ELSE IN THIS COLUMN.
- `DatatoRevalue`: strongDeprecated (since 19.15.0). Use codedata instead.
- `VarTypes`: strongDeprecated (since 19.15.0). Use codecodebook instead.

**Returns:** The revalued dataset.

**See also:** None documented.

## `reverseFactorLevels`

**Purpose:** Reverse Levels of Categorical Factors

**Canonical usage**
```r

```

**Description:** This function reverses the levels of specified categorical variables in a given dataframe.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A dataframe containing the categorical variables to be reversed.
- `variables`: A character vector of column names in the dataframe to reverse levels. These columns must be categorical factors.
- `df`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A dataframe with the levels of the specified factors reversed. Columns not specified in codevariables remain unchanged.

**See also:** None documented.

## `safe_merge`

**Purpose:** Safely merge two data frames with relationship-aware validation

**Canonical usage**
```r
safe_merge(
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

**Description:** codesafe_merge() performs a merge, validates its structure, logs merge metrics, and returns the merged data plus validation results. It is designed for reproducible database construction pipelines where row count, column count, key coverage, duplicate keys, expected merge relationships, and unresolved duplicate variables need to be audited every time the merge is run.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `df_before`: Data frame on the left side of the merge.
- `df_add`: Data frame to add to codedf_before.
- `by`: Character vector of merge key column names.
- `name`: Single character label used in the merge log and summary table.
- `method`: Merge method. code"exact" uses codedplyr::left_join(). code"closest_time" uses codeMerge_ByClosestTime().
- `time_var_before`: Required when codemethod = "closest_time". Time variable in codedf_before.
- `time_var_add`: Required when codemethod = "closest_time". Time variable in codedf_add.
- `min_match_rate`: Numeric between 0 and 1. Merges below this left-key match rate are marked as code"WARNING" unless another structural blocker makes them code"FAIL".
- `harmonize_keys`: Logical. If codeTRUE, keys are harmonized using codeHarmonizeMergeKeys() before merging.
- `key_parser`: Optional parser passed to codeHarmonizeMergeKeys().
- `stop_on_failed_numeric`: Logical passed to codeHarmonizeMergeKeys().
- `expected_relationship`: Character. Expected relationship between codedf_before and codedf_add under codeby. Defaults to code"one-to-one" to preserve strict historical behavior. One of: itemize item code"one-to-one": both sides should be unique by codeby. item code"many-to-one": left side may repeat keys, right side should be unique. item code"one-to-many": left side should be unique, right side may repeat. item code"many-to-many": both sides may repeat. item code"auto": infer and report relationship, but do not enforce it.
- `fail_on_new_duplicate_variables`: Logical. If codeTRUE, unresolved duplicate variable pairs introduced by the current merge cause the merge status to be code"FAIL". Default is codeTRUE.
- `fail_on_inherited_duplicate_variables`: Logical. If codeTRUE, unresolved duplicate variable pairs already present in codedf_before cause the merge status to be code"FAIL". Default is codeFALSE.
- `...`: Additional arguments passed to codeMerge_ByClosestTime() when codemethod = "closest_time".

**Returns:** A list with: itemize item codedata: Merged data frame. item codevalidation: Full validation object from codeValidateMerge(), with additional current-merge-aware duplicate-variable diagnostics. item codelog: One-row tibble containing merge log metrics. item codesummary: A codeknitr::kable() summary table.

**See also:** None documented.

## `SaveDataAnomalyExplorer`

**Purpose:** Save an anomaly explorer as a standalone HTML file

**Canonical usage**
```r
SaveDataAnomalyExplorer(
  AnomalyObj,
  file,
  overwrite = FALSE,
  self_contained = TRUE,
  ...
)
```

**Description:** Write the codelink[=ExploreDataAnomalies]ExploreDataAnomalies() dashboard to a single HTML file that a collaborator can open in any browser without R, Quarto, or a network connection. Interactive dependencies are inlined when pandoc is available.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `AnomalyObj`: A detection result or an codeAnomalyReviewQueue, as in codelink[=ExploreDataAnomalies]ExploreDataAnomalies().
- `file`: Destination code.html path in an existing directory.
- `overwrite`: Allow replacement of an existing file? Default FALSE.
- `self_contained`: Inline scripts, styles and data into one file using pandoc? Default TRUE. Without pandoc, a sidecar verb_files directory of dependencies is kept beside the HTML and a message says so; both must then be sent together.
- `...`: Passed to codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), for example codeTitle, codeIncludePlots, codeDetail or codecodebook.

**Returns:** The destination path, invisibly. No input data is modified.

**See also:** codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=ExportAnomalyReviewQueue]ExportAnomalyReviewQueue() Other data anomalies: codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue(), codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=DetectDataAnomalies]DetectDataAnomalies(), codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies(), codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=PlotDataAnomalyTrajectories]PlotDataAnomalyTrajectories(), codelink[=SummarizeAnomalyDecisions]SummarizeAnomalyDecisions()

## `scale_color_pvalue`

**Purpose:** Apply an evidence-aware p-value color scale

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
```

**Description:** Maps raw p-values to either the Inferno or Viridis color palette using a threshold-aware transformation. The transformation allocates additional visual resolution around commonly interpreted p-value thresholds of 0.05, 0.01, and 0.001. Values above 0.05 are progressively desaturated to reduce their visual emphasis while retaining a continuous representation of the underlying p-values. The colorbar uses the same warped coordinates, so its raw p-value labels remain separated around these thresholds. Use this scale when p-values are mapped to the codecolor aesthetic.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `palette`: A character value specifying the color palette. Must be code"inferno" or code"viridis". Defaults to code"inferno".
- `direction`: A numeric value controlling the direction of the palette. Use code-1, the default, for darker colors to indicate smaller p-values and stronger statistical evidence. Use code1 to reverse the palette.
- `name`: The legend title. Defaults to code"P-value".
- `breaks`: A numeric vector of raw p-values to display as legend breaks. Defaults to commonly interpreted statistical thresholds and reference values.
- `labels`: A function or character vector used to label the legend breaks. By default, the legend displays raw p-values rather than transformed values.
- `limits`: A numeric vector containing the minimum and maximum p-values represented by the scale. Values outside these limits are squished to the nearest limit. Defaults to codec(1e-8, 1).
- `na.value`: The color assigned to missing p-values. Defaults to code"grey80".
- `guide`: A guide function or guide name. The default, codeNULL, uses a taller colorbar so the threshold-aware breaks remain legible. Supply code"colourbar" for ggplot2's standard-sized colorbar or another guide to override this behavior.
- `...`: Additional arguments passed to codelink[ggplot2:continuous_scale]ggplot2::continuous_scale().

**Returns:** A continuous ggplot2 color scale.

**See also:** None documented.

## `scale_color_SciData`

**Purpose:** SciDataReportR discrete color scale

**Canonical usage**
```r
scale_color_SciData(...)
```

**Description:** Apply the SciDataReportR qualitative palette to the codecolor aesthetic in a ggplot. Use this scale for categorical groups represented by points, lines, outlines, or other color-mapped geometries.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `...`: Additional arguments passed to codeggplot2::scale_color_manual().

**Returns:** A ggplot2 discrete color scale.

**See also:** None documented.

## `scale_fill_pvalue`

**Purpose:** Apply an evidence-aware p-value fill scale

**Canonical usage**
```r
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

**Description:** Maps raw p-values to either the Inferno or Viridis color palette using a threshold-aware transformation. The transformation allocates additional visual resolution around commonly interpreted p-value thresholds of 0.05, 0.01, and 0.001. Values above 0.05 are progressively desaturated to reduce their visual emphasis while retaining a continuous representation of the underlying p-values. The colorbar uses the same warped coordinates, so its raw p-value labels remain separated around these thresholds. Use this scale when p-values are mapped to the codefill aesthetic.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `palette`: A character value specifying the color palette. Must be code"inferno" or code"viridis". Defaults to code"inferno".
- `direction`: A numeric value controlling the direction of the palette. Use code-1, the default, for darker colors to indicate smaller p-values and stronger statistical evidence. Use code1 to reverse the palette.
- `name`: The legend title. Defaults to code"P-value".
- `breaks`: A numeric vector of raw p-values to display as legend breaks. Defaults to commonly interpreted statistical thresholds and reference values.
- `labels`: A function or character vector used to label the legend breaks. By default, the legend displays raw p-values rather than transformed values.
- `limits`: A numeric vector containing the minimum and maximum p-values represented by the scale. Values outside these limits are squished to the nearest limit. Defaults to codec(1e-8, 1).
- `na.value`: The fill color assigned to missing p-values. Defaults to code"grey80".
- `guide`: A guide function or guide name. The default, codeNULL, uses a taller colorbar so the threshold-aware breaks remain legible. Supply code"colourbar" for ggplot2's standard-sized colorbar or another guide to override this behavior.
- `...`: Additional arguments passed to codelink[ggplot2:continuous_scale]ggplot2::continuous_scale().

**Returns:** A continuous ggplot2 fill scale.

**See also:** None documented.

## `scale_fill_SciData`

**Purpose:** SciDataReportR discrete fill scale

**Canonical usage**
```r
scale_fill_SciData(...)
```

**Description:** Apply the SciDataReportR qualitative palette to the codefill aesthetic in a ggplot. Use this scale for categorical groups represented by bars, boxes, violins, areas, or other filled geometries.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `...`: Additional arguments passed to codeggplot2::scale_fill_manual().

**Returns:** A ggplot2 discrete fill scale.

**See also:** None documented.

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
- `n`: Number of colors to return. If codeNULL, return the full palette.
- `names`: Logical indicating whether to preserve the color names.

**Returns:** A character vector of hexadecimal color values.

**See also:** None documented.

## `ScreenBiomarkerPerformance`

**Purpose:** Screen biomarker performance across outcomes

**Canonical usage**
```r
ScreenBiomarkerPerformance(
  data,
  outcome_vars,
  biomarker_vars,
  covariates = NULL,
  PositiveLevel = NULL,
  OutcomeType = c("auto", "binary", "continuous"),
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
  PVar = "PValue"
)
```

**Description:** Applies codelink[=EvaluateBiomarkerPerformance]EvaluateBiomarkerPerformance() across many candidate biomarkers and one or more binary or continuous outcomes. Each biomarker-outcome pair uses all complete observations available for that pair and the requested covariates. The function returns comparison tables and screening plots, including an interactive-ready heatmap whose cells contain hover text.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `outcome_vars`: Character vector of outcome variable names.
- `biomarker_vars`: Character vector of biomarker variable names.
- `covariates`: Optional character vector of covariate variable names.
- `PositiveLevel`: Optional positive level. Supply one value for all binary outcomes or a named character vector with names matching codeoutcome_vars.
- `OutcomeType`: One of code"auto", code"binary", or code"continuous", applied to all outcomes unless auto-detection is used.
- `Validation`: One of code"none", code"bootstrap", or code"cross_validation".
- `BootstrapR`: Number of bootstrap resamples for internal validation.
- `CVFolds`: Number of cross-validation folds.
- `CIBootstrapR`: Number of bootstrap resamples for performance confidence intervals.
- `CILevel`: Confidence level. Default is code0.95.
- `HeatmapMetric`: Performance metric shown by the heatmap fill. Default is code"AdjustedAUC". Common alternatives are code"AUC", code"DeltaAUC", code"AdjustedR2", and code"DeltaR2".
- `seed`: Random seed used for resampling.
- `Relabel`: Logical indicating whether labels should be used when available.
- `codebook`: Optional data frame with columns codeVariable and codeLabel.
- `cluster_rows, cluster_columns`: Logical; cluster heatmap rows and columns.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.

**Returns:** A named list with codePerformanceTable, codeRegressionTable, codeThresholdTable, codeFailureTable, codeEvaluations, codePlots, and codeMetadata. For binary outcomes, codePlots also includes codeBiomarkerPanels (raw outcome-stratified distributions for continuous biomarkers) and codeROCFacets (adjusted ROC curves), each annotated with pair-specific performance.

**See also:** None documented.

## `ScreenSOMGrid`

**Purpose:** Screen SOM grid sizes from the map alone

**Canonical usage**
```r
ScreenSOMGrid(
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

**Description:** Trains self-organizing maps over a range of square grid sizes and measures each map before any clustering model is fitted. No value of codek and no Mclust covariance model enters the screen, so the chosen map is fixed before candidate cluster solutions are compared on it. codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust() runs this screen automatically when no grid size is supplied. For every side the screen reports: itemize item resolution: variance captured and quantization error (mean distance from each person to their node); item map error: topographic error (share of people whose two closest nodes are not adjacent); item neighbourhood preservation: trustworthiness and continuity on a sample of people (Venna and Kaski, 2001); item sparse nodes: empty, one-person and low-density nodes; item stability: Cohen's kappa for "same or adjacent node" between pairs of maps, both across seeds and across seeds plus jitter (small normal noise added to every z-score; Hennig, 2007). Every participant is kept in every refit: subsamples overstate sparse nodes because the final map is trained on everyone. Trustworthiness measures whether the map's k = 10 nearest neighbours are also neighbours in the data (Venna and Kaski; k is reduced for tiny samples). Continuity measures whether the data's k = 10 nearest neighbours remain neighbours on the map (Venna and Kaski; the same small-sample reduction applies). Low-density nodes are occupied nodes with fewer than codelow_density_n people, reported only, alongside empty nodes. Neighbour kappa is agreement beyond chance between two refitted maps on whether sampled pairs share or neighbour a node; it is reported only and typically falls as map size grows. The grid is then chosen by codelink[=SelectSOMGrid]SelectSOMGrid().

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame.
- `variables`: Numeric clustering variables. Defaults to all numeric columns.
- `ZScoreType, ZScoreObject, ZScoreVars`: Preprocessing, as in codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(), so the screen sees the same matrix as the pipeline.
- `sides`: Optional integer vector of square grid sides to screen. By default the screen covers two sides below the smaller of the variable floor and the 5 * sqrt(n) target, up to two sides above the larger of the two, and never more than one side past the cap. Wide ranges are screened every other side, always keeping the floor, target and cap.
- `refits`: Map refits per side for each perturbation (seed, and seed plus jitter). Default code5, or code3 when there are more than 5,000 participants.
- `jitter_sd`: Stability-perturbation SD in z-score units, one value or one per variable (default 0.25). Independent of measurement noise: changing reliability or noise_sd alone does not change the refitted maps.
- `seed`: SOM seed, default 23492L. The first seed refit of each side is exactly the map codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust() trains with the same seed.
- `som_topo, som_neigh, som_epochs`: SOM topology, neighbourhood function and batch epochs, matching the pipeline defaults.
- `min_nodes_per_variable, max_nodes_per_variable, max_nodes, max_one_person_prop, max_empty_prop, select`: Selection settings passed to codelink[=SelectSOMGrid]SelectSOMGrid().
- `low_density_n`: Nodes holding fewer than this many people are counted as low-density (reported, not used for selection). Default code3.
- `pair_sample`: Number of person pairs sampled for neighbour kappa.
- `trust_sample, trust_k`: Sample size and neighbourhood size for trustworthiness and continuity.
- `progress`: Print one line per screened side.
- `cores`: Workers for per-side refits, using the clustering stability backend. Default 1. Seeds are fixed per fit; serial and parallel metrics match. refit_status records failures and table reports seed/jitter success rates. If all seed fits fail for a side, screening stops with the cause.
- `reliability`: Optional measurement reliability in between zero and one, one value or one per fitting variable, in fitting-variable order. The noise diagnostic uses noise_sd = sqrt(1 - reliability), in z-score units. Cannot be combined with noise_sd. Values of 1 imply zero measurement noise.
- `noise_sd`: Optional nonnegative measurement noise SD in z-score units, one value or one per variable. If neither noise_sd nor reliability is supplied, assume 0.25 per variable, independently of jitter_sd. Settings retain noise_sd, reliability, noise_source, noise_description and the Euclidean noise_distance = sqrt(sum(noise_sd^2)); the source is described in settings and this help page. table$FinerThanNoise records whether mean quantization error is below this level; despite its historical name, it does not establish noise fitting.

**Returns:** A codeSOMGridScreen object with codetable (one row per side), coderefit_status (Side, Refit, Type, Status, Error for seed and jitter fits), codetable$SuccessRate_seed and codetable$SuccessRate_jitter (shares fitted), coderefits (one row per seed refit), codepairs (one row per pair of refits), codeselection (chosen side, floor, ceilings, reason, warnings) and codesettings and codeplots$screen. The screening figure uses one column of panels with a shared x axis and in-panel labels; its coderecommended_height attribute gives a suggested height in inches (9 inches for five panels). codeplot() returns the same figure. Use codelink[=SOMGridDecisionTable]SOMGridDecisionTable() for a formatted table.

**See also:** None documented.

## `ScreenSOMGridStability`

**Purpose:** Screen fixed SOM map designs before selecting cluster count

**Canonical usage**
```r
ScreenSOMGridStability(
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

**Description:** In its default code"map" scope, this function refits only SOM preprocessing and map training. It selects a representation for later, fixed-map Mclust comparisons without fitting a mixture or varying codek. The legacy joint SOM + Mclust screen remains available with codescreen_scope = "joint". The code"map" scope is superseded by codelink[=ScreenSOMGrid]ScreenSOMGrid(), which keeps every participant (seed and jitter refits instead of 90% subsamples), does not use k or Mclust parameter counts, and selects a grid automatically.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame supplied to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().
- `variables`: Numeric clustering variables.
- `k_range`: Requested profile counts. In code"map" scope, the largest requested value defines the automatic candidate-resolution ladder but Mclust is not fitted and no k is selected.
- `models`: Mclust covariance-model families. In code"map" scope they are not fitted, but their largest requested parameter count supplies a candidate-map support floor.
- `grid_candidates`: Optional square side lengths or a data frame with codesom_xdim and codesom_ydim. The map-scope default includes approximately 10, 20, and 30 nodes per maximum requested profile, plus 3x3 and 10x10 anchors and a parameter-support floor for the largest requested Mclust family. User-supplied candidates are retained unchanged.
- `topologies`: SOM topologies to screen.
- `node_weighting`: Node-mixture definitions. Ignored in code"map" scope.
- `screen_scope`: code"map" (default) for k-informed, Mclust-free SOM screening or code"joint" for the earlier grid-by-k Mclust workflow.
- `screen_resamples`: Map refits per candidate. The map default is 3; the explicit joint workflow retains its prior default of 10.
- `seed`: Root random seed, default 23492L.
- `seed_som`: Fixed SOM initialization seed used for every refit of a candidate design.
- `seed_stability`: Seed for participant subsampling and metric sampling.
- `stability_cores`: Optional parallel workers for joint-screen refits; map-screen refits are intentionally lightweight and serial.
- `pair_sample`: Number of complete-cohort participant pairs used for orientation-invariant grid-distance preservation.
- `neighborhood_sample`: Number of participants used for local-neighbor overlap; sampling is deterministic from codeseed_stability.
- `neighborhood_k`: Number of local grid neighbors per sampled participant.
- `stability_seed`: Deprecated alias for codeseed_stability.
- `...`: Additional arguments passed to codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust().

**Returns:** A codeSOMGridStabilityScreen object. Map scope returns a decision table and per-refit codemap_replicates; joint scope returns the prior grid-by-k Mclust decision table for codelink[=ConfirmSOMGridStability]ConfirmSOMGridStability().

**See also:** None documented.

## `SelectSOMGrid`

**Purpose:** Choose a SOM grid size from a grid screen

**Canonical usage**
```r
SelectSOMGrid(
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

**Description:** Applies the map-only selection rule to a codelink[=ScreenSOMGrid]ScreenSOMGrid() result. Thresholds can be changed and the choice redone without refitting any maps. enumerate item Floor: codemin_nodes_per_variable nodes per clustering variable (default 3), so the mixture step has enough nodes to estimate spread in every dimension. item Ceiling: the smallest of itemize item the sparsity ceiling: the largest side before the smoothed one-person share exceeds codemax_one_person_prop or the smoothed empty share exceeds codemax_empty_prop; item the effective cap: the larger of codemax_nodes_per_variable * p (default 30 nodes per variable) and the rounded target grid's node count, limited by codemax_nodes only when explicitly supplied. The per-variable cap can never block the 5 * sqrt(n) target. item Choice: the 5 * sqrt(n) target (Vesanto et al., 2000), moved into the allowed range. A floor above the ceiling errors; supply explicit dimensions or revise the screen settings. The chosen map is also checked: a warning is given if its topographic error is high compared with the other sides screened (a folded map), or if its trustworthiness is below 0.80.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: A codeSOMGridScreen object.
- `min_nodes_per_variable`: Floor, in nodes per clustering variable.
- `max_nodes_per_variable`: Nominal cap in nodes per variable (default 30). The effective cap is max(max_nodes_per_variable * p, target grid nodes), so it never blocks the rounded 5 * sqrt(n) target. For n = 18000 and p = 15, the 26 by 26 target is allowed despite 30 * 15 = 450. An explicit max_nodes may still reduce that cap.
- `max_nodes`: Optional absolute cap on the number of nodes.
- `max_one_person_prop`: Largest allowed smoothed share of one-person nodes.
- `max_empty_prop`: Largest allowed smoothed share of empty nodes.
- `noise_sd`: Measurement noise SD in z-score units (scalar or one per variable). Mutually exclusive with reliability. NULL retains a screen's resolved measurement noise, or assumes 0.25 per variable for older screens.
- `select`: Selection rule; only code"target" is supported.
- `seed`: Default 23492L; accepted for a consistent screen interface. Selection uses the already fitted screen and is deterministic.
- `reliability`: Optional reliability in between zero and one, scalar or one per variable. Uses noise_sd = sqrt(1 - reliability) for the diagnostic, not refit jitter. The source is recorded in settings; plot reference lines are described below.

**Returns:** The screen with updated codetable pass/fail columns and codeselection.

**See also:** None documented.

## `ShareableClusterModel`

**Purpose:** Export a parameter-based clustering model for sharing

**Canonical usage**
```r
ShareableClusterModel(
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

**Description:** Returns a copy containing projection parameters and aggregate references, without training tables, identifiers, residual rows, raw engine fits, training assignments or plots. This is not an anonymization guarantee.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `model`: An original full finalized model with training rows. Existing shareable models cannot be re-exported: use the full model.
- `prepare_masks`: Optional list of character vectors naming variables to omit. Masks are prepared on the full model before training rows are removed.
- `reference_quantiles`: Number of empirical quantile knots per reference distribution (at least 2; default 1000). Novelty p-values interpolate ranks between knots; exact exported decision cutoffs are retained separately.
- `min_cell`: Warn for recovery confusion cells or cluster counts below this positive integer (default 10), including zero cells.
- `suppress_counts`: Suppress recovery counts and export within-cluster confusion percentages instead. This does not provide formal privacy.
- `sparse_nodes`: code"shrink" replaces occupied nodes with fewer than codesparse_min people, or codes coinciding with one person's profile, by averages of at least codesparse_min nearest training profiles. This applies to every exported codebook. Labels stay fixed. code"warn" retains codes with a disclosure warning, so exact projections can be compared explicitly.
- `sparse_min`: Minimum distinct-person support for exported SOM codes, native HDBSCAN exemplars, pooled medoids and synthetic summaries (default 5), independent of codemin_cell, which controls aggregate warnings.
- `medoids`: code"pooled" (default) replaces native hierarchical and Gower medoids with nearest-member means/modes supported by codesparse_min people. code"keep" warns and exempts only exact medoid coordinates from the scan.
- `allow_individual_values`: Logical; default FALSE errors on privacy-scan findings. TRUE also skips collision-only pooling repairs and warns instead; minimum aggregate support is still required.

**Returns:** A model with class codec("ShareableClusterModel", class(model)).

**See also:** None documented.

## `ShareSensitivity`

**Purpose:** Compare pooled export thresholds

**Canonical usage**
```r
ShareSensitivity(model, sparse_min = c(2, 3, 5, 10))
```

**Description:** Compare pooled export thresholds

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `model`: A full finalized model with training rows. Shareable models cannot recover the training sensitivity and must be evaluated before export.
- `sparse_min`: Positive integer thresholds to evaluate.

**Returns:** A table with one row per threshold, training and synthetic agreement, mean ARI, boundary-status changes, NoveltyP shifts and tail-rate changes.

**See also:** None documented.

## `SOMGridDecisionTable`

**Purpose:** Formatted decision table for a SOM grid screen

**Canonical usage**
```r
SOMGridDecisionTable(x)
```

**Description:** Formatted decision table for a SOM grid screen

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `x`: A codeSOMGridScreen object.

**Returns:** A data frame with one row per screened side: map measures and pass/fail on selection criteria and a descriptive noise comparison.

**See also:** None documented.

## `SOMMapSupport`

**Purpose:** Review SOM map support before fitting a SOM + Mclust model

**Canonical usage**
```r
SOMMapSupport(n, p, k_range, models, model_min_nodes_per_variable = 3)
```

**Description:** ifelsehtmlhrefhttps://lifecycle.r-lib.org/articles/stages.html#supersededfigurelifecycle-superseded.svgoptions: alt='[Superseded]'strong[Superseded] Calculates the competing SOM-node support and participant diagnostics for a planned SOM + Mclust search. Mclust is fit to SOM node prototypes, so its effective sample size is the number of nodes; participant counts are descriptive and no longer impose an occupancy cap. This k- and model-informed sizing is no longer used by codelink[=CreateClusterModel_SOM_MClust]CreateClusterModel_SOM_MClust(), which now chooses the grid from the map alone with codelink[=ScreenSOMGrid]ScreenSOMGrid(). Parameter support is still reported in the fit table, where candidates with fewer nodes than parameters are marked ineligible.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `n`: Number of complete training participants.
- `p`: Number of post-preprocessing clustering variables entering Mclust.
- `k_range`: Requested profile counts.
- `models`: TidyLPA Mclust model IDs (1, 2, 3, or 6).
- `model_min_nodes_per_variable`: Minimum SOM nodes per clustering variable. Default code3.

**Returns:** A tibble with one row per model/k candidate and common map-sizing diagnostics. codeSupportStatus is code"supported", code"under-supported", or code"over-parameterized" at the recommended automatic map size.

**See also:** None documented.

## `SummarizeAnomalyDecisions`

**Purpose:** Summarize collaborator review decisions

**Canonical usage**
```r
SummarizeAnomalyDecisions(
  ReviewObj,
  by = c("status", "variable", "analysis", "priority", "reviewer")
)
```

**Description:** Report what reviewers decided, after codelink[=ImportAnomalyReviewDecisions]ImportAnomalyReviewDecisions() has copied a returned workbook into a queue. Read-only: source data is never modified and no corrections are applied, so acting on the decisions remains the analyst's judgement.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `ReviewObj`: An codeAnomalyReviewQueue, normally one returned by codelink[=ImportAnomalyReviewDecisions]ImportAnomalyReviewDecisions().
- `by`: Grouping for the counts: codestatus (default), codevariable, codeanalysis, codepriority, or codereviewer.

**Returns:** A list with codeCounts (a tibble of issue counts by the requested grouping and review status), codeCorrections (one row per issue with a proposed correction, with its record, field, recorded value, proposed value, reviewer and notes), and codeProgress (issues reviewed, outstanding and the reviewed fraction). Unreviewed issues are counted, never dropped.

**See also:** codelink[=ImportAnomalyReviewDecisions]ImportAnomalyReviewDecisions(), codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue() Other data anomalies: codelink[=CreateAnomalyReviewQueue]CreateAnomalyReviewQueue(), codelink[=CreateDataAnomalyReport]CreateDataAnomalyReport(), codelink[=DetectDataAnomalies]DetectDataAnomalies(), codelink[=DetectLongitudinalAnomalies]DetectLongitudinalAnomalies(), codelink[=ExploreDataAnomalies]ExploreDataAnomalies(), codelink[=PlotDataAnomalyTrajectories]PlotDataAnomalyTrajectories(), codelink[=SaveDataAnomalyExplorer]SaveDataAnomalyExplorer()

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

**Description:** Create participant-level and condition-level summary tables for a binary condition observed across repeated visits. This function uses the same transition logic and data preparation workflow as codePlotSwimmerTransitions() so that plotting and summary outputs remain aligned.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame containing repeated observations per participant.
- `id_var`: Unquoted column name identifying the participant.
- `time_var`: Unquoted column name representing visit order, visit number, or time index.
- `status_var`: Unquoted column name representing the binary condition status.
- `date_var`: Optional unquoted visit date column. This is required when codex_axis_type = "date" or codex_axis_type = "time_from_baseline".
- `participant_subset`: Optional vector of participant IDs to include.
- `max_participants`: Optional maximum number of participants to retain after ordering is applied.
- `order_participants_by`: Character string controlling participant order. Options are code"first_positive", code"first_transition", code"ever_positive", code"ever_positive_then_burden", code"input_order", code"n_visits", code"n_positive", and code"pct_positive".
- `x_axis_type`: Character string indicating whether longitudinal ordering should follow aligned visit number (code"visit"), actual date (code"date"), or elapsed time from baseline (code"time_from_baseline").
- `time_from_baseline_unit`: Character string specifying the unit for codex_axis_type = "time_from_baseline". Options are code"days", code"months", and code"years".

**Returns:** A list with: itemize item codeparticipant_summary: participant-level summary table item codecondition_summary: one-row tibble with overall counts item codePlots: figures for the two summaries, described below

**See also:** codelink[=PlotSwimmerTransitions]PlotSwimmerTransitions() for the participant-level swimmer plot.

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

**Description:** Transform selected features in a wide data frame

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `data`: A data frame with samples in rows.
- `variables`: Character vector of numeric feature columns.
- `method`: One of code"none", code"log1p", code"log2", code"log10", or code"glog".
- `pseudocount`: Numeric value added before plain-log transformations.
- `glog_lambda`: Positive stabilization value. glog uses base 2 and codelog2((x + sqrt(x^2 + glog_lambda^2)) / 2). log1p uses the natural log, log2 uses base 2 and log10 uses base 10.

**Returns:** A list with transformed codedata, a feature-level codesummary, and a before/after skewness codeplot.

**See also:** None documented.

## `UnivariateRegressionTable`

**Purpose:** Univariate Regression Table

**Canonical usage**
```r
MakeUnivariateRegressionTable(
  data,
  outcome_vars,
  predictor_vars,
  covariates = NULL,
  Standardize = FALSE,
  Method = c("auto", "lm", "logistic"),
  LogisticExponentiate = TRUE,
  ReturnModels = FALSE,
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

UnivariateRegressionTable(
  data,
  outcome_vars,
  predictor_vars,
  covariates = NULL,
  Standardize = FALSE,
  Method = c("auto", "lm", "logistic"),
  LogisticExponentiate = TRUE,
  ReturnModels = FALSE
)
```

**Description:** Creates a list of univariate regression tables with variable labels and standardized coefficients (if specified). codeUnivariateRegressionTable() was renamed to codeMakeUnivariateRegressionTable() in SciDataReportR 20.5.0 to match the package's verbMake* naming convention. It remains available as a backwards-compatible synonym.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** `MakeUnivariateRegressionTable`

**Arguments**
- `data`: Dataframe containing the variables
- `outcome_vars`: Character vector of outcome variable names
- `predictor_vars`: Character vector of predictor variable names
- `covariates`: Character vector of covariate variable names (default: NULL)
- `Standardize`: Logical indicating whether to standardize numeric variables (default: FALSE)
- `Method`: Character. Regression method to use. code"auto" detects linear regression for numeric outcomes and logistic regression for two-level outcomes. code"lm" and code"logistic" force one model family for all outcomes.
- `LogisticExponentiate`: Logical. If codeTRUE, logistic regression estimates are exponentiated and reported as odds ratios.
- `ReturnModels`: Logical. If codeTRUE, return fitted model objects in codeModelSummaries. Default is codeFALSE to keep large screening runs lighter.
- `Relabel`: Logical; if TRUE (default), display attached variable labels.
- `TreatOrdinalAs`: How ordinal outcomes and predictors are handled.
- `IncludeTrendSymbol`: Logical; add a plus sign for verb0.05 < p <= 0.10.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.
- `OutcomeVars`: strongDeprecated (since 19.15.0). Use codeoutcome_vars instead.
- `PredictorVars`: strongDeprecated (since 19.15.0). Use codepredictor_vars instead.
- `Covars`: strongDeprecated (since 19.15.0). Use codecovariates instead.
- `Pthresh`: Significance threshold, default code0.05. An explicitly supplied value takes precedence over a legacy significance threshold argument.
- `PVar`: P-value column used for significance decisions. Defaults to raw code"PValue"; select code"PValueFDR" to use Benjamini-Hochberg adjusted values. Explicit legacy p-column names remain accepted. Existing, explicitly named FDR plots and adjusted-value columns are retained. Explicit codePthresh takes precedence over codeAlpha, codeFDRAlpha, codelabel_q, or codeadjusted_significance_threshold. Pairwise codestar_p = "adjusted" retains its legacy adjustment method unless codePVar is supplied; codePVar = "PValueFDR" always selects BH. codestar_p = "none" suppresses legacy pairwise stars. Stars retain conventional p-value tiers within the requested cutoff.
- `group_var`: Optional categorical stratification variable. Fits each observed level separately, excluding missing group values. Group is NA without stratification. The name "Pooled" is reserved.
- `include_pooled`: Include a pooled model adjusted for group_var (TRUE).
- `fdr_scope`: BH correction family: "none" (default, no adjustment), "per_predictor" (across outcomes), "per_outcome" (across predictors), or "matrix" (all tests). Each Group is corrected separately.
- `standardization_sample`: Which observations define scaling parameters: code"existing" preserves the current behavior, code"model_complete" uses the complete observations in each fitted model, and code"feature_observed" uses available values for each variable in the current group. Logistic outcomes are never standardized. Scaling parameters and sample counts are returned in codeMetadata$Scaling. codeMetadata$ModelDiagnostics records failures, warnings, convergence, rank deficiency, sparse outcomes (fewer than five observations in an outcome category), and possible separation. The separation flag is a heuristic based on extreme fitted probabilities or fitting warnings; it does not prove or rule out separation.
- `Standardization`: Optional both, predictor or none. Overrides the default legacy flag. Binary outcomes remain unchanged. Odds ratio SE is on the log scale.
- `codebook`: Optional Variable, Label and Units columns.

**Returns:** A list containing: itemize item FormattedTable: A codegt table with formatted regression results item LargeTable: A codegt table with unformatted regression results item Results: A tidy dataframe with one row per estimated term. Columns: codeOutcome, codeOutcomeLabel, codeOutcomeFamily, codeEffectType, codePredictor, codePredictorLabel, codeTerm, codeLevel, codeTermLabel, codeN, codeEstimate, codeStdError, codeConfLow, codeConfHigh, codePValue, codeSignificant, and codeReferenceValue. This dataframe can be filtered and passed directly to codelink[=PlotForestFromTable]PlotForestFromTable(). item ModelSummaries: A list of fitted model objects when codeReturnModels = TRUE, otherwise codeNULL item Metadata: Outcome families and analysis settings

**See also:** codelink[=PlotForestFromTable]PlotForestFromTable() to visualize codeResults, codelink[=MultivariableRegressionTable]MultivariableRegressionTable() for mutually adjusted models, and codelink[=ApplyFDRCorrection]ApplyFDRCorrection() for multiple-comparison correction.

## `UpdateCodebook`

**Purpose:** Update an existing codebook based on a given dataframe

**Canonical usage**
```r
UpdateCodebook(
  data,
  codebook,
  RemoveMissing = TRUE,
  ReplaceLabels = FALSE
)
```

**Description:** This function updates a codebook by adding missing variables, removing variables that no longer exist in the dataframe (if specified), and optionally replacing outdated labels.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A dataframe for which the codebook needs to be updated.
- `codebook`: A dataframe representing the existing codebook with at least a 'Variable' column.
- `RemoveMissing`: Logical; if TRUE, removes variables from the codebook that are not in the dataframe.
- `ReplaceLabels`: Logical; if TRUE, replaces outdated labels in the codebook with new ones from the dataframe.
- `Dataframe`: strongDeprecated (since 19.15.0). Use codedata instead.
- `Codebook`: strongDeprecated (since 19.15.0). Use codecodebook instead.

**Returns:** A list containing: itemize item codeUpdatedCodebook: The updated codebook dataframe. item codeNewVariables: Variables present in the dataframe but missing from the original codebook. item codeNotExistingVariables: Variables in the codebook that are not present in the dataframe. item codeMismatchedLabels: A dataframe of variables with mismatched labels between the codebook and the dataframe.

**See also:** None documented.

## `UpdateDataDictionary`

**Purpose:** Update an existing data dictionary with new variables and types

**Canonical usage**
```r
UpdateDataDictionary(OldDataDictionary, NewDataFrame)
```

**Description:** This function updates an existing data dictionary with new variables and their corresponding types.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `OldDataDictionary`: The existing data dictionary to be updated.
- `NewDataFrame`: The new data frame containing additional variables.

**Returns:** A list containing the new variables and the updated data dictionary.

**See also:** None documented.

## `use_EDATemplate`

**Purpose:** Use the EDATemplate Quarto Template

**Canonical usage**
```r
use_EDATemplate(filename = "Reports/EDA_Report.qmd")
```

**Description:** Copies the EDATemplate template to the working directory.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `filename`: The name to save the Quarto file as (default: "Reports/EDA_Report.qmd").

**Returns:** Invisibly returns codefilename after copying the template. Called for its side effect of creating the report file.

**See also:** None documented.

## `use_GetStartedScript`

**Purpose:** Use the Get Started Script Template

**Canonical usage**
```r
use_GetStartedScript(filename = "Scripts/script_GetStarted.R")
```

**Description:** Copies the get-started R script template to the working directory.

**Deprecation status:** Current documented interface.

**Related exported aliases:** None.

**Arguments**
- `filename`: The name to save the R script as (default: "Scripts/script_GetStarted.R").

**Returns:** Invisibly returns codefilename after copying the template. Called for its side effect of creating the script file.

**See also:** None documented.

## `ValidateMerge`

**Purpose:** Validate a merge between two source data frames and a merged result

**Canonical usage**
```r
ValidateMerge(
  LeftData,
  RightData,
  MergedData,
  keys,
  expected_relationship = c("one-to-one", "many-to-one", "one-to-many", "many-to-many",
    "auto")
)
```

**Description:** codeValidateMerge() audits a completed merge by comparing the left/source data, right/add-on data, and merged result. It checks key coverage, key uniqueness, expected merge relationship, row inflation, overlapping non-key variables, unresolved code.x/code.y or verb_x/verb_y columns, and duplicated-variable conflicts.

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `LeftData`: A data frame used as the left side of the merge.
- `RightData`: A data frame used as the right side of the merge.
- `MergedData`: A data frame produced by merging codeLeftData and codeRightData.
- `keys`: Character vector of merge key column names.
- `Keys`: Deprecated. Use codekeys.
- `expected_relationship`: Character. Expected relationship between codeLeftData and codeRightData under codekeys. Defaults to code"one-to-one" to preserve strict historical behavior. One of: itemize item code"one-to-one": left keys and right keys should both be unique. item code"many-to-one": left keys may repeat, right keys should be unique. This is common when merging participant-level data into a longitudinal participant-visit master table by coderecord_id. item code"one-to-many": left keys should be unique, right keys may repeat. item code"many-to-many": both sides may repeat. This is allowed only when explicitly expected. item code"auto": infer and report relationship, but do not fail solely because of duplicate keys or relationship type.

**Returns:** A list containing merge validation summaries, checks, relationship audits, duplicate-key audits, coverage tables, overlap audits, duplicated variable audits, conflict tables, and suggested actions.

**See also:** None documented.

## `windsorize`

**Purpose:** Winsorize a numeric vector using SD or IQR thresholds

**Canonical usage**
```r
windsorize(
  data,
  sdlim = 2.5,
  iqrlim = 1.5,
  method = "sd",
  side = "both"
)
```

**Description:** This function performs winsorization on a numeric vector by capping extreme values at calculated lower and upper thresholds. Thresholds can be based on either standard deviation (assuming approximate normality) or interquartile range (robust to skewed distributions).

**Deprecation status:** Contains deprecated compatibility interface(s); use the current usage below.

**Related exported aliases:** None.

**Arguments**
- `data`: A numeric vector to be winsorized.
- `sdlim`: Numeric. Number of standard deviations for the "sd" method.
- `iqrlim`: Numeric. Multiplier for the IQR when method = "iqr" (default 1.5).
- `method`: Character string specifying the method: "sd" (default) or "iqr".
- `side`: Character string specifying which tail(s) to winsorize: "both" (default), "right" for high values only, or "left" for low values only.
- `Data`: strongDeprecated (since 19.15.0). Use codedata instead.

**Returns:** A numeric vector with values winsorized to the specified thresholds.

**See also:** None documented.
