# Create Statistics Table

Generate a table of statistics including means, standard deviations,
counts, and p-values.

## Usage

``` r
CreateStatisticsTable(
  data,
  TargetVar,
  alternative = c("two.sided", "greater", "less"),
  Data = lifecycle::deprecated(),
  Pthresh = 0.05,
  PVar = "PValue",
  TreatOrdinalAs = "Categorical",
  continuity_correction = FALSE
)
```

## Arguments

- data:

  The data frame containing the variables of interest.

- TargetVar:

  The target variable for which statistics will be calculated.

- alternative:

  Hypothesis alternative for two-group tests. `"greater"` tests whether
  the second target-factor level is greater than the first.

- Data:

  **Deprecated** (since 19.15.0). Use `data` instead.

- Pthresh:

  Significance threshold, default `0.05`. An explicitly supplied value
  takes precedence over a legacy significance threshold argument.

- PVar:

  P-values used to determine significance. Use `"PValue"` for raw
  p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted
  p-values.

- TreatOrdinalAs:

  Compare ordered measurements as groups or use `"Continuous"` for their
  level ranks.

- continuity_correction:

  Apply Yates' correction to two-by-two chi-squared p-values (default
  `FALSE`). This does not affect Cramer's V or Fisher's exact test. Use
  the same setting when comparing functions.

## Value

An HTML table. Use `$Results` for unrounded statistics and `$Metadata`
for the analysis settings. The highlighted p-values use `PVar` and
`Pthresh`. Only the main row of each variable has a p-value.

## Details

Categorical input safeguards apply to `TargetVar`. Numeric columns are
converted locally to factors, with a warning, only when all observed
values are finite whole-number codes and there are at most 10 distinct
non-missing values. Other numeric inputs error: explicitly convert the
column to a factor first if categorical treatment is intended (for
example, `df_All$cohort <- factor(df_All$cohort)`). Few unique values
alone do not establish categorical meaning. Factors, character columns,
and logical columns are accepted; more than 10 observed categories warn
and continue. Entirely missing columns produce unavailable statistical
requests; unsupported types error. Caller data are unchanged, and
existing restrictions on the required number of groups still apply.

## Statistical results and provenance

See
[inference-results](https://rdastgh1.github.io/SciDataReportR/reference/inference-results.md)
for the columns in `Results` and the model settings in `Metadata`.

## References

[`arsenal::tableby()`](https://mayoverse.github.io/arsenal/reference/tableby.html)
supplies descriptive summaries.
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
calculates the p-values. `kableExtra` formats the HTML table.

Heinzen E, Sinnwell J, Atkinson E, Gunderson T, Dougherty G (2021).
arsenal: An Arsenal of 'R' Functions for Large-Scale Statistical
Summaries. R package version 3.6.3.
[doi:10.32614/CRAN.package.arsenal](https://doi.org/10.32614/CRAN.package.arsenal)

Zhu H (2024). kableExtra: Construct Complex Table with 'kable' and Pipe
Syntax. R package version 1.4.0.
[doi:10.32614/CRAN.package.kableExtra](https://doi.org/10.32614/CRAN.package.kableExtra)

## See also

[`CreateSummaryTable()`](https://rdastgh1.github.io/SciDataReportR/reference/CreateSummaryTable.md),
[`MakeTable1()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeTable1.md),
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)

## Examples

``` r
# \donttest{
data(SampleData)
data(SampleVariableTypes)

df_Labelled <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
df_Statistics <- df_Labelled[, c("Diagnosis", "age", "AXL", "Ab_42", "p_tau")]

# Group means (SD), missing counts, and a p-value for every variable
statistics_table <- CreateStatisticsTable(
  data = df_Statistics,
  TargetVar = "Diagnosis"
)

# The returned kableExtra table prints directly in Quarto, R Markdown, and
# the reference page. Do not wrap it in `browsable()` a second time.
statistics_table
#> <div style="border: 1px solid #ddd; padding: 0px; overflow-y: scroll; height:500px; overflow-x: scroll; width:100%; "><table class="table table-striped table-hover table-condensed table-responsive" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> Variable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> Control (N=242) </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> Impaired (N=91) </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> Total (N=333) </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> p-value </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> <strong>Age</strong> </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.553</span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> -  N-Miss </td>
#>    <td style="text-align:left;"> 10.0 </td>
#>    <td style="text-align:left;"> 1.0 </td>
#>    <td style="text-align:left;"> 11.0 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;"></span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> -  Mean (SD) </td>
#>    <td style="text-align:left;"> 72.750 (13.261) </td>
#>    <td style="text-align:left;"> 71.778 (13.116) </td>
#>    <td style="text-align:left;"> 72.478 (13.207) </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;"></span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> <strong>AXL receptor tyrosine kinase</strong> </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.238</span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> -  N-Miss </td>
#>    <td style="text-align:left;"> 0.0 </td>
#>    <td style="text-align:left;"> 0.0 </td>
#>    <td style="text-align:left;"> 0.0 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;"></span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> -  Mean (SD) </td>
#>    <td style="text-align:left;"> 0.281 (0.461) </td>
#>    <td style="text-align:left;"> 0.343 (0.413) </td>
#>    <td style="text-align:left;"> 0.298 (0.449) </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;"></span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> <strong>Amyloid beta 42</strong> </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color: yellow !important;">&lt;0.001</span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> -  N-Miss </td>
#>    <td style="text-align:left;"> 76.0 </td>
#>    <td style="text-align:left;"> 24.0 </td>
#>    <td style="text-align:left;"> 100.0 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;"></span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> -  Mean (SD) </td>
#>    <td style="text-align:left;"> 12.802 (1.409) </td>
#>    <td style="text-align:left;"> 11.274 (1.335) </td>
#>    <td style="text-align:left;"> 12.363 (1.549) </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;"></span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> <strong>Phosphorylated tau protein</strong> </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color: yellow !important;">&lt;0.001</span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> -  N-Miss </td>
#>    <td style="text-align:left;"> 0.0 </td>
#>    <td style="text-align:left;"> 0.0 </td>
#>    <td style="text-align:left;"> 0.0 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;"></span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> -  Mean (SD) </td>
#>    <td style="text-align:left;"> 3.942 (0.419) </td>
#>    <td style="text-align:left;"> 4.303 (0.480) </td>
#>    <td style="text-align:left;"> 4.040 (0.465) </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;"></span> </td>
#>   </tr>
#> </tbody>
#> </table></div>
# }
```
