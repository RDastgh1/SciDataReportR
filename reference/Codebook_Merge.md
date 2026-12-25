# Merge multiple codebooks using harmonization rules

Merge metadata by variable name. Use
[`Codebook_MergeApp()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_MergeApp.md)
to review differences across sources and save your choices as rules.

## Usage

``` r
Codebook_Merge(
  codebooks,
  Rules = NULL,
  VariableCol = "Variable",
  warn = TRUE,
  strict = FALSE
)
```

## Arguments

- codebooks:

  Named list of codebook data frames.

- Rules:

  Optional harmonization rules generated from
  [`Codebook_MergeApp()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_MergeApp.md).

- VariableCol:

  Name of variable identifier column.

- warn:

  Logical; emit warnings.

- strict:

  Logical; stop on unresolved conflicts.

## Value

A list containing:

- Codebook:

  Merged harmonized codebook

- ConflictReport:

  Detected conflicts

- AppliedRules:

  Applied rules

## Details

Within one source, separate rows for `0=None` and `1=Mild` become
`0=None;1=Mild`. The order determines ordinal levels in
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md).
A conflicting label, level order or other metadata within a source stops
the merge and identifies the rows to review.

Across sources, review `ConflictReport`. Without a rule the first
nonblank value in source order is used. Set `strict = TRUE` to stop on
any unresolved difference. Rules exported by the app retain its type
mapping setting.

## See also

[`Codebook_MergeApp()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_MergeApp.md),
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)

## Examples

``` r
df_A <- data.frame(Variable = c("Severity", "Severity"), Type = "Ordinal",
  Code = c("0=None", "1=Mild"))
df_B <- data.frame(Variable = "Severity", Type = "Ordinal", Code = "0=None;1=Mild")
merged <- Codebook_Merge(list(A = df_A, B = df_B), strict = TRUE)
merged$Codebook
#> # A tibble: 1 × 3
#>   Variable Type    Code         
#>   <chr>    <chr>   <chr>        
#> 1 Severity Ordinal 0=None;1=Mild
merged$ConflictReport
#> # A tibble: 0 × 4
#> # ℹ 4 variables: Variable <chr>, Column <chr>, Values <chr>, n_unique <int>
```
