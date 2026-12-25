# Interactive codebook harmonization dashboard

Compare two or more codebooks and review differences in variable names,
labels, data types and other metadata. Choose how to resolve conflicts
and generate rules for
[`Codebook_Merge()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Merge.md).

## Usage

``` r
Codebook_MergeApp(
  codebooks,
  VariableCol = "Variable",
  auto_type_mapping = TRUE,
  ignore_columns = NULL
)
```

## Arguments

- codebooks:

  Named list of codebook data frames.

- VariableCol:

  Name of variable identifier column.

- auto_type_mapping:

  Logical; normalize common type synonyms.

- ignore_columns:

  Optional metadata columns to ignore.

## Value

Launches a Shiny app.

## Details

Within each source, compatible recoding rows are combined in their
original order. Conflicting entries identify the source and rows to
correct before opening the app. The preview and CSV use the saved
choices. Check unresolved differences on the Harmonization tab.

## Dashboard walkthrough

Changes made in the app do not modify the original codebooks. After
reviewing the differences, use the Export tab to generate merge rules or
download the merged codebook.

### 1. Overview

Start on the Overview tab. Variable Presence shows whether each variable
is available in every source codebook; Structure Comparison shows the
columns supplied by each source. Use these tables to distinguish
expected cohort-specific variables from schema differences that need
review.

![Overview tab showing variable presence and structure
comparison](figures/CodebookMergeApp.png)

### 2. Harmonization

The Harmonization tab lists each conflicting variable-column pair and
its source values. Select a conflict, choose one observed value or enter
a custom value, then select Save Resolution. Saved choices appear below
the resolution controls and are used when rules are generated; they do
not alter the source codebooks.

![Harmonization tab showing the conflict browser and resolution
controls](figures/CodebookMergeApp-harmonization.png)

### 3. Export and merge

On Export, select Generate Rules to create reproducible `MergeRules`
code and inspect the merged-codebook preview. Copy the rules or download
the preview, then pass the generated object to
[`Codebook_Merge()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Merge.md)
through its `Rules` argument to repeat the reviewed merge
deterministically.

![Export tab showing generated merge rules and merged codebook
preview](figures/CodebookMergeApp-export.png)

## See also

[`Codebook_Merge()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_Merge.md),
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)

## Examples

``` r
if (FALSE) { # \dontrun{
data(SampleVariableTypes)

# Two overlapping codebooks to harmonize before a deterministic merge
cb_a <- SampleVariableTypes[1:12, c("Variable", "Label", "Type")]
cb_b <- cb_a[-(1:2), ]
cb_b$Type[cb_b$Type == "Double"] <- "numeric"

# Launch the interactive harmonization dashboard
Codebook_MergeApp(
  codebooks = list(CohortA = cb_a, CohortB = cb_b),
  VariableCol = "Variable"
)
} # }
```
