# Create a reusable PCA object and visualizations

Perform principal component analysis (PCA) on specified variables and
return reusable PCA results, scores, loading tables, combined data, and
plots.

## Usage

``` r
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
  imputeMethod = lifecycle::deprecated(),
  seed = 23492L,
  Data = lifecycle::deprecated(),
  ReturnCombinedData = TRUE,
  VarsToReduce = lifecycle::deprecated(),
  minThresh = lifecycle::deprecated(),
  numComponents = lifecycle::deprecated(),
  TreatOrdinalAs = "Continuous",
  SuppressWarnings = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame containing the variables for PCA.

- variables:

  Character vector of raw variable names to include in PCA.

- VariableCategories:

  Optional vector used to color variables in the lollipop plot and mark
  rows in the loading heatmap. If supplied, it should be the same length
  and order as `variables`.

- Relabel:

  Logical. If `TRUE`, variable labels are used in output tables and
  plots when available. If `FALSE`, raw variable names are used. Default
  is `TRUE`.

- variance_threshold:

  Numeric threshold for cumulative variance used to select the number of
  components when `n_components = NULL`. Default is `0.85`.

- scale:

  Logical. If `TRUE`, variables are scaled by their standard deviation
  before PCA. Default is `TRUE`.

- center:

  Logical. If `TRUE`, variables are centered before PCA. Default is
  `TRUE`.

- Ordinal:

  Set to TRUE to include ordered factors or FALSE to exclude them.

- n_components:

  Optional integer number of components to retain. If `NULL`, the number
  is selected using `variance_threshold`.

- Mode:

  Character. Either `"classic"` or `"omics"`. `"classic"` preserves the
  original
  [`psych::principal()`](https://rdrr.io/pkg/psych/man/principal.html)
  behavior. `"omics"` uses capped PCA logic for higher-dimensional data.

- backend:

  Character. PCA backend to use. Options are `"psych"`, `"prcomp"`, and
  `"irlba"`. Default is `"psych"` for compatibility.

- rotate:

  Character. Rotation method. Options are `"varimax"` and `"none"`.
  Default is `"varimax"`.

- maxComponents:

  Integer. Maximum number of final components to retain in `"omics"`
  mode when `n_components = NULL`. Default is `20`.

- maxScreeComponents:

  Integer. Maximum number of components used to estimate and plot the
  scree curve in `"omics"` mode. Default is `20`.

- VarianceFilter:

  Optional numeric value for variance filtering before PCA in `"omics"`
  mode. If `VarianceFilterMethod = "top_n"`, keeps the top
  `VarianceFilter` measurements with the largest variances. If
  `VarianceFilterMethod = "variance_quantile"`, keeps variables with
  variance at or above the specified quantile.

- VarianceFilterMethod:

  Character. Either `"top_n"` or `"variance_quantile"`. Default is
  `"top_n"`.

- MissingnessWarningThreshold:

  Numeric threshold for warning about variable-level missingness.
  Default is `0.20`.

- ParticipantMissingnessWarningThreshold:

  Numeric threshold for warning about participant-level missingness.
  Default is `0.20`.

- MissingDataStrategy:

  Character. Missing-data handling strategy. Options are
  `"complete_cases"`, `"impute"`, and `"stop"`. Default is
  `"complete_cases"`, which fits PCA only on rows complete across the
  final PCA variables and returns `NA` PCA scores for incomplete rows.

- ImputeMethod:

  Character. Missing-data imputation method used only when
  `MissingDataStrategy = "impute"`. Options are `"missRanger"` and
  `"median"`. Default is `"missRanger"`.

- MaxMissingForImputation:

  Numeric value between 0 and 1. When `MissingDataStrategy = "impute"`,
  rows with missingness greater than this value across the final PCA
  variables are excluded from PCA scoring and receive `NA` component
  scores. Default is `0.20`, meaning rows can be imputed if at least 80
  percent of PCA variables are observed.

- ImputeRowsWithAllMissing:

  Logical. If `FALSE`, rows with 100 percent missingness across PCA
  variables are not imputed even if `MaxMissingForImputation = 1`.
  Default is `FALSE`.

- suppress_warnings:

  Logical. If `TRUE`, suppresses PCA-specific warning messages from this
  function. Default is `FALSE`.

- imputeMethod:

  **Deprecated** (since 19.15.0). Use `ImputeMethod` instead. If
  supplied, it sets `ImputeMethod` and uses
  `MissingDataStrategy = "impute"` unless `MissingDataStrategy` was
  explicitly set.

- seed:

  Random seed for imputation, default 23492L.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- ReturnCombinedData:

  If TRUE, append scores to the original data in input order. Excluded
  rows retain NA scores. Existing columns are preserved. New names
  receive suffixes such as `_2` on conflict. See `ScoreNames` for the
  final names. FALSE leaves `CombinedData` NULL and keeps the scores and
  fitted model.

- VarsToReduce:

  Deprecated. Use `variables`.

- minThresh:

  Deprecated. Use `variance_threshold`.

- numComponents:

  Deprecated. Use `n_components`.

- TreatOrdinalAs:

  Use ordered level ranks. The fitted object stores these scores for
  [`PCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Project.md).
  Options are `"Continuous"`, `"Exclude"`. Supply only one ordinal
  option.

- SuppressWarnings:

  Deprecated. Use `suppress_warnings`.

## Value

A list with the following elements:

- p_scree:

  A ggplot scree and cumulative variance plot.

- pcaresults:

  The PCA result object. In `"classic"` mode this is a
  [`psych::principal()`](https://rdrr.io/pkg/psych/man/principal.html)
  result after
  [`psych::fa.sort()`](https://rdrr.io/pkg/psych/man/fa.sort.html). In
  `"omics"` mode with `"prcomp"` or `"irlba"`, this is a harmonized list
  containing loadings, scores, scoring weights (matching PCA_Project),
  variance information, backend, mode, and rotation.

- LoadingTable:

  A data frame of component loadings with raw variable names, labels,
  and duplicate-safe plot labels.

- Scores:

  A data frame of component scores aligned to the original row order of
  `Data`. Rows not used for PCA scoring receive `NA` scores.

- CombinedData:

  The original input data with component scores appended.

- LoadingHeatmap:

  A ggplot of all retained loadings. Color indicates direction and
  magnitude. Optional dots show variable categories.

- Lollipop:

  A ggplot lollipop loading plot.

- ScaleParams:

  A list containing centering and scaling parameters.

- VarsUsed:

  Character vector of variables actually used in PCA after
  preprocessing.

- VarianceTable:

  A variance table used for optional omics variance filtering, or
  `NULL`.

- Preprocessing:

  A list documenting variables dropped during preprocessing, missingness
  summaries, rows used for PCA, rows excluded from PCA, and rows
  imputed.

- Mode:

  The PCA mode used.

- Backend:

  The PCA backend used.

- Center:

  Logical flag indicating whether centering was used.

- Scale:

  Logical flag indicating whether scaling was used.

## Details

Missing data are not imputed by default. With the default
`MissingDataStrategy = "complete_cases"`, PCA is fit using only rows
that are complete across the final PCA variables, and rows with missing
PCA inputs receive `NA` component scores in `Scores` and `CombinedData`.
To impute missing values, set `MissingDataStrategy = "impute"`
explicitly and choose an imputation method with `ImputeMethod`.

The function uses raw variable names internally, but by default uses
variable labels in human-facing outputs when labels are available.
Variables with zero or undefined standard deviation after preprocessing
are dropped automatically with a warning so PCA can continue without
manual preprocessing.

## Choosing a PCA method

The default uses William Revelle's
[`psych::principal()`](https://rdrr.io/pkg/psych/man/principal.html). It
keeps enough components to account for at least 85% of the variance
before rotation. Varimax redistributes this variance across orthogonal
axes. This can make it easier to see which measurements load together.
Use `rotate = "none"` to keep the axes in decreasing order of variance.

Compare `LoadingHeatmap` and `Lollipop` to see the same loadings by
variable and component. The heatmap works well for larger panels.
`CombinedData` includes the original columns and the scores identified
by `ScoreNames`. Use
[`PCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Project.md)
to score another cohort.

## References

PCA uses
[`psych::principal()`](https://rdrr.io/pkg/psych/man/principal.html),
[`stats::prcomp()`](https://rdrr.io/r/stats/prcomp.html) or
[`irlba::prcomp_irlba()`](https://rdrr.io/pkg/irlba/man/prcomp_irlba.html),
depending on the selected backend. Random forest imputation uses
`missRanger`.

Revelle W (2026). psych: Procedures for Psychological, Psychometric, and
Personality Research. Northwestern University, Evanston, Illinois. R
package version 2.6.4.
[doi:10.32614/CRAN.package.psych](https://doi.org/10.32614/CRAN.package.psych)

Baglama J, Reichel L, Lewis B (2026). irlba: Fast Truncated Singular
Value Decomposition and Principal Components Analysis for Large Dense
and Sparse Matrices. R package version 2.3.7.
[doi:10.32614/CRAN.package.irlba](https://doi.org/10.32614/CRAN.package.irlba)

Mayer M (2024). missRanger: Fast Imputation of Missing Values. R package
version 2.6.1.
[doi:10.32614/CRAN.package.missRanger](https://doi.org/10.32614/CRAN.package.missRanger)

R Core Team (2026). R: A Language and Environment for Statistical
Computing. R Foundation for Statistical Computing, Vienna, Austria.

## See also

[`FeatureSet_AnnotateSignatures()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnnotateSignatures.md),
[`FeatureSet_AnalyzeORA()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnalyzeORA.md),
[`MCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/MCA_CreateObject.md),
[`CreateClusterModel_MCA_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_MCA_MClust.md)

## Examples

``` r
# Do the ten lipoproteins all vary together?
data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Lipids <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
PCA <- PCA_CreateObject(df_All, variables = vars_Lipids, rotate = "varimax")

# Read across each row. Which lipoproteins have a large loading on RC1?
# Compare apolipoprotein E with apolipoprotein A-1.
PCA$p_scree

PCA$LoadingHeatmap

PCA$Lollipop

PCA$LoadingTable[c("Labels", PCA$ScoreNames)]
#>                  Labels       RC1        RC4         RC3         RC5
#> 1    Apolipoprotein C-I 0.8716733 0.16134229  0.14196151  0.19323406
#> 2  Apolipoprotein C-III 0.8598535 0.15212557  0.12325447  0.17705545
#> 3    Apolipoprotein A-1 0.8516585 0.18636892  0.16303211  0.19707335
#> 4    Apolipoprotein A-2 0.8133511 0.30968255  0.18369410  0.26521109
#> 5   Apolipoprotein A-IV 0.7427801 0.34622567  0.07727501  0.10558755
#> 6      Apolipoprotein H 0.6220259 0.57432942  0.18525469  0.11419050
#> 7      Apolipoprotein D 0.3202308 0.86192357  0.02493546  0.11059723
#> 8        Lipoprotein(a) 0.2371790 0.06847597  0.95689120  0.13636160
#> 9      Apolipoprotein B 0.3709997 0.13419840  0.15804408  0.90195341
#> 10     Apolipoprotein E 0.1088018 0.12373735 -0.02848193 -0.01630183
#>             RC2
#> 1   0.133681911
#> 2   0.071712467
#> 3   0.146244193
#> 4   0.022183821
#> 5  -0.006188279
#> 6  -0.044407092
#> 7   0.203813846
#> 8  -0.030855507
#> 9  -0.022931848
#> 10  0.975939554

# Each row still represents the same participant.
head(PCA$CombinedData[c("Diagnosis", PCA$ScoreNames)])
#>   Diagnosis         RC1        RC4         RC3        RC5        RC2
#> 1   Control  0.05688818  1.6016547 -0.08880979  0.5244936  1.0610062
#> 2   Control  1.05982514 -1.0538374 -0.57441318 -1.0783618  0.5456413
#> 3   Control -0.29733163  0.0568585 -1.53177844  1.5404568 -0.1989722
#> 4   Control -1.26919391  0.5840469 -0.26946997 -0.2635410 -0.4619233
#> 5   Control  2.01502866  0.3334599  0.92583677  0.5061810 -0.0547612
#> 6  Impaired -0.05412497  2.0583446 -0.60320711  1.7219491 -3.0640094
```
