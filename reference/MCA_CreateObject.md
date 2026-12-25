# Create a reusable MCA object and visualizations

Use multiple correspondence analysis (MCA) to summarize patterns across
categorical variables. Each participant receives a score on each
retained dimension. Categories are treated as nominal, even for ordered
factors.

## Usage

``` r
MCA_CreateObject(
  data,
  variables,
  VariableCategories = NULL,
  minThresh = lifecycle::deprecated(),
  scale = lifecycle::deprecated(),
  center = lifecycle::deprecated(),
  Relabel = TRUE,
  Ordinal = NULL,
  n_components = NULL,
  ImputeMissing = FALSE,
  seed = 23492L,
  Data = lifecycle::deprecated(),
  ReturnCombinedData = TRUE,
  VarsToReduce = lifecycle::deprecated(),
  variance_threshold = 0.75,
  numComponents = lifecycle::deprecated(),
  TreatOrdinalAs = "Categorical"
)
```

## Arguments

- data:

  A data frame containing the data to be analyzed.

- variables:

  A vector of column names in `data` to be included in the MCA.

- VariableCategories:

  An optional vector to assign specific categories to the variables in
  `variables`. These will be used to color the loadings plot.

- minThresh:

  Deprecated. Use `variance_threshold` as a proportion. The old value is
  a percentage.

- scale:

  Deprecated. This argument has no effect.

- center:

  Deprecated. This argument has no effect.

- Relabel:

  Use variable labels in the category plot when available.

- Ordinal:

  Set to TRUE to include ordered factors or FALSE to exclude them.

- n_components:

  An optional integer specifying the number of components to retain. If
  NULL, the number of components will be determined based on
  `variance_threshold`.

- ImputeMissing:

  Logical, if TRUE, missing values will be imputed using `missRanger`.
  Default is FALSE.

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

- variance_threshold:

  A numeric value representing the minimum cumulative variance threshold
  to determine the number of components. Use 0.75 for 75%.

- numComponents:

  Deprecated. Use `n_components`.

- TreatOrdinalAs:

  Use the levels as categories. MCA does not use the distance between
  levels. Options are `"Categorical"`, `"Exclude"`. Supply only one
  ordinal option.

## Value

A list with the following elements:

- p_scree:

  A `ggplot` object representing the scree plot, showing the cumulative
  and percentage of variance explained by each component.

- mcaresults:

  The fitted FactoMineR model.

- LoadingTable:

  Category coordinates for each dimension.

- CategoryMap:

  Observed values and their fitted category names for
  [`MCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/MCA_Project.md).

- Scores:

  Individual results. Use `Scores$coord` for participant coordinates.

- ScoreNames:

  Names of the coordinates appended to the original data.

- CombinedData:

  The original data combined with the MCA scores.

- Lollipop:

  A `ggplot` object showing a lollipop plot of category coordinates
  across components.

## Details

With the default settings, FactoMineR treats missing values as a
separate category. Use `ImputeMissing = TRUE` to impute values with
missRanger before fitting the model. Original values are preserved in
`CombinedData`. Use `variance_threshold = 0.75` to retain at least 75%
of the inertia.

## References

Lê S, Josse J, Husson F (2008). FactoMineR: A Package for Multivariate
Analysis. Journal of Statistical Software, 25(1), 1-18.
[doi:10.18637/jss.v025.i01](https://doi.org/10.18637/jss.v025.i01)

Mayer M (2024). missRanger: Fast Imputation of Missing Values. R package
version 2.6.1.
[doi:10.32614/CRAN.package.missRanger](https://doi.org/10.32614/CRAN.package.missRanger)

## See also

[`MCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/MCA_Project.md),
[`CreateClusterModel_MCA_MClust()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateClusterModel_MCA_MClust.md),
[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md)

## Examples

``` r
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

mca <- MCA_CreateObject(
  df_All,
  variables = c("Diagnosis", "Genotype")
)

# Variance explained by MCA dimensions
mca$p_scree


head(mca$Scores$coord)
#>        Dim 1      Dim 2
#> 1 -0.6137351 -0.2773766
#> 2  0.1937457  0.1636689
#> 3  0.1937457  0.1636689
#> 4  0.1937457  0.1636689
#> 5 -0.6137351 -0.2773766
#> 6  2.3232831 -0.3902233
head(mca$CombinedData[mca$ScoreNames])
#>        Dim 1      Dim 2
#> 1 -0.6137351 -0.2773766
#> 2  0.1937457  0.1636689
#> 3  0.1937457  0.1636689
#> 4  0.1937457  0.1636689
#> 5 -0.6137351 -0.2773766
#> 6  2.3232831 -0.3902233
# Category coordinates across MCA dimensions
mca$Lollipop
```
