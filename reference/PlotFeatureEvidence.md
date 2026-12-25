# Connect features to typed evidence in a two-column plot

Show which pathways, modules or other terms are linked to each feature.
A line indicates membership in a set.

## Usage

``` r
PlotFeatureEvidence(
  data,
  feature_var,
  term_var,
  type_var,
  codebook = NULL,
  variables = NULL
)
```

## Arguments

- data:

  Long data frame of memberships. Duplicate links count once.

- feature_var, term_var, type_var:

  Names of feature, term and evidence type columns.

- codebook:

  Optional feature codebook with Variable and Label.

- variables:

  Optional ordered subset of feature names.

## Value

A list containing Plot, Links, Summary and Unmatched. No evidence
weights or biological significance thresholds are assigned.

## See also

[`CreateFeatureEvidenceObj()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateFeatureEvidenceObj.md),
[`FeatureSet_AnnotateSignatures()`](https://rdastgh1.github.io/SciDataReportR/reference/FeatureSet_AnnotateSignatures.md)

## Examples

``` r
df_Links <- data.frame(Variable = c("IL6", "CRP", "IL6"),
  Term = c("Inflammation", "Inflammation", "Module 1"),
  Type = c("Pathway", "Pathway", "Module"))
fit <- PlotFeatureEvidence(df_Links, "Variable", "Term", "Type")
fit$Plot
```
