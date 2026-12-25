# SampleData for practicing SciDataReportR functions

A sample dataset adapted from the `AppliedPredictiveModeling` package
with additional simulated variables, noise and missingness added. The
original dataset Craig-Schapiro et al. (2011) describes a clinical study
of 333 patients where laboratory measurements were used to study
Alzheimer's disease.

## Usage

``` r
SampleData
```

## Format

### `SampleData`

A data frame with 333 rows and 131 columns:

- Diagnosis:

  Control or impaired

- age:

  Age in years

- sex:

  Coded 0 = Female, 1 = Male, left uncoded until
  [`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
  is applied

- Genotype:

  APOE genotype, one of E2E2, E2E3, E2E4, E3E3, E3E4, E4E4

- ...:

  127 further columns, almost all continuous protein and biomarker
  measurements

## Source

<http://appliedpredictivemodeling.com/data>

## Details

Use
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
with
[SampleVariableTypes](https://rdastgh1.github.io/SciDataReportR/reference/SampleVariableTypes.md)
to attach variable labels and recode `sex` before summarizing the data.
Several biomarkers have missing values. Check the sample size for each
analysis.

## References

Kuhn M, Johnson K (2026). AppliedPredictiveModeling: Functions and Data
Sets for 'Applied Predictive Modeling'. R package version 1.2.0.
[doi:10.32614/CRAN.package.AppliedPredictiveModeling](https://doi.org/10.32614/CRAN.package.AppliedPredictiveModeling)

## See also

[SampleVariableTypes](https://rdastgh1.github.io/SciDataReportR/reference/SampleVariableTypes.md)
for the companion codebook, and
[SimulatedPhenotypeData](https://rdastgh1.github.io/SciDataReportR/reference/SimulatedPhenotypeData.md)
for simulated measurements.

## Examples

``` r
data(SampleData)

# 333 participants, 131 columns, two diagnosis groups.
dim(SampleData)
#> [1] 333 131
table(SampleData$Diagnosis)
#> 
#>  Control Impaired 
#>      242       91 

# The first columns are demographics; the rest are biomarkers.
names(SampleData)[1:10]
#>  [1] "Diagnosis"                       "age"                            
#>  [3] "sex"                             "Genotype"                       
#>  [5] "ACE_CD143_Angiotensin_Converti"  "ACTH_Adrenocorticotropic_Hormon"
#>  [7] "AXL"                             "Adiponectin"                    
#>  [9] "Alpha_1_Antichymotrypsin"        "Alpha_1_Antitrypsin"            

# As shipped, it is unlabelled and `sex` is still a bare numeric code.
str(SampleData[, c("Diagnosis", "age", "sex", "Genotype", "AXL")])
#> 'data.frame':    333 obs. of  5 variables:
#>  $ Diagnosis: chr  "Control" "Control" "Control" "Control" ...
#>  $ age      : num  52 61 77 97 73 87 82 56 69 89 ...
#>  $ sex      : int  0 0 1 0 0 1 1 1 0 0 ...
#>  $ Genotype : chr  "E3E3" "E3E4" "E3E4" "E3E4" ...
#>  $ AXL      : num  1.098 0.683 -0.145 0.683 0.191 ...
sjlabelled::get_label(SampleData$age)
#> NULL

# \donttest{
data(SampleVariableTypes)

# The codebook turns it into the labelled frame the other examples use.
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData

FreezeTableHeader(
  utils::head(
    df_All[, c("Diagnosis", "age", "sex", "Genotype", "AXL", "tau", "p_tau")],
    8
  ),
  full_width = TRUE
)
#> <style>.cell-output-display:has(> table[data-sdr-sticky]) {overflow:visible !important;}table[data-sdr-sticky] {overflow-wrap:anywhere;}table[data-sdr-sticky] thead th {z-index:2;}</style>
#> <table data-sdr-sticky="page" class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Diagnosis </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> age </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> sex </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Genotype </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> AXL </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> tau </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> p_tau </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 52 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> E3E3 </td>
#>    <td style="text-align:right;"> 1.0983867 </td>
#>    <td style="text-align:right;"> 6.297754 </td>
#>    <td style="text-align:right;"> 4.348108 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 61 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> E3E4 </td>
#>    <td style="text-align:right;"> 0.6832816 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> 4.859967 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 77 </td>
#>    <td style="text-align:left;"> Male </td>
#>    <td style="text-align:left;"> E3E4 </td>
#>    <td style="text-align:right;"> -0.1452763 </td>
#>    <td style="text-align:right;"> 6.270988 </td>
#>    <td style="text-align:right;"> 4.400247 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 97 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> E3E4 </td>
#>    <td style="text-align:right;"> 0.6832816 </td>
#>    <td style="text-align:right;"> 6.152733 </td>
#>    <td style="text-align:right;"> 4.494886 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 73 </td>
#>    <td style="text-align:left;"> Female </td>
#>    <td style="text-align:left;"> E3E3 </td>
#>    <td style="text-align:right;"> 0.1908902 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> 4.524589 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Impaired </td>
#>    <td style="text-align:right;"> 87 </td>
#>    <td style="text-align:left;"> Male </td>
#>    <td style="text-align:left;"> E4E4 </td>
#>    <td style="text-align:right;"> -0.2223611 </td>
#>    <td style="text-align:right;"> 5.361292 </td>
#>    <td style="text-align:right;"> 3.465736 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 82 </td>
#>    <td style="text-align:left;"> Male </td>
#>    <td style="text-align:left;"> E2E3 </td>
#>    <td style="text-align:right;"> 0.5298221 </td>
#>    <td style="text-align:right;"> 5.740789 </td>
#>    <td style="text-align:right;"> 3.747667 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Control </td>
#>    <td style="text-align:right;"> 56 </td>
#>    <td style="text-align:left;"> Male </td>
#>    <td style="text-align:left;"> E2E3 </td>
#>    <td style="text-align:right;"> -0.3266799 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> 3.200630 </td>
#>   </tr>
#> </tbody>
#> </table>

# Missingness is real and uneven, which is what makes it useful for
# demonstrating the QC functions.
missing_by_var <- sort(colMeans(is.na(SampleData)), decreasing = TRUE)
round(utils::head(missing_by_var[missing_by_var > 0], 10), 3)
#>                  Angiotensinogen                            BMP_6 
#>                              0.3                              0.3 
#>                           ENA_78                         Fetuin_A 
#>                              0.3                              0.3 
#>                             IL_6                        NT_proBNP 
#>                              0.3                              0.3 
#>                            NrCAM Pulmonary_and_Activation_Regulat 
#>                              0.3                              0.3 
#>                   TTR_prealbumin        Tamm_Horsfall_Protein_THP 
#>                              0.3                              0.3 

# A descriptive overview of a handful of the biomarkers.
CreateSummaryTable(
  data = df_All,
  variables = c("AXL", "Adiponectin", "Ferritin", "tau", "p_tau"),
  ScrollBoxHeight = "260px"
)
#> <div style="border: 1px solid #ddd; padding: 0px; overflow-y: scroll; height:260px; overflow-x: scroll; width:100%; "><table class="table table-striped table-hover table-condensed table-responsive" style="margin-left: auto; margin-right: auto;">
#> <caption>Descriptive Summary Table. IQR, Skewness, and Kurtosis are highlighted in yellow if they are indicative of a non-normal distribution. Pct.Valid is highlighted in red if over 30% of data is missing</caption>
#>  <thead>
#>   <tr>
#>    <th style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;">   </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> Variable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> label </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: #FFFFFF;"> Mean </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: #FFFFFF;"> Std.Dev </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: #FFFFFF;"> Median </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> IQR </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: #FFFFFF;"> Min </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: #FFFFFF;"> Max </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> Skewness </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> Kurtosis </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: #FFFFFF;"> N.Valid </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: #FFFFFF;"> Pct.Valid </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> 1 </td>
#>    <td style="text-align:left;"> AXL </td>
#>    <td style="text-align:left;"> AXL receptor tyrosine kinase </td>
#>    <td style="text-align:right;"> 0.30 </td>
#>    <td style="text-align:right;"> 0.45 </td>
#>    <td style="text-align:right;"> 0.28 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.62</span> </td>
#>    <td style="text-align:right;"> -0.92 </td>
#>    <td style="text-align:right;"> 1.52 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.01</span> </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">-0.24</span> </td>
#>    <td style="text-align:right;"> 333 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">100</span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 2 </td>
#>    <td style="text-align:left;"> Adiponectin </td>
#>    <td style="text-align:left;"> Adiponectin </td>
#>    <td style="text-align:right;"> -5.22 </td>
#>    <td style="text-align:right;"> 0.67 </td>
#>    <td style="text-align:right;"> -5.22 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.86</span> </td>
#>    <td style="text-align:right;"> -7.06 </td>
#>    <td style="text-align:right;"> -3.47 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.14</span> </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">-0.21</span> </td>
#>    <td style="text-align:right;"> 333 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">100</span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 3 </td>
#>    <td style="text-align:left;"> Ferritin </td>
#>    <td style="text-align:left;"> Ferritin </td>
#>    <td style="text-align:right;"> 2.75 </td>
#>    <td style="text-align:right;"> 0.78 </td>
#>    <td style="text-align:right;"> 2.73 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">1.01</span> </td>
#>    <td style="text-align:right;"> 0.61 </td>
#>    <td style="text-align:right;"> 4.93 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.02</span> </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.03</span> </td>
#>    <td style="text-align:right;"> 333 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">100</span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 4 </td>
#>    <td style="text-align:left;"> tau </td>
#>    <td style="text-align:left;"> Tau protein </td>
#>    <td style="text-align:right;"> 5.74 </td>
#>    <td style="text-align:right;"> 0.56 </td>
#>    <td style="text-align:right;"> 5.74 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.8</span> </td>
#>    <td style="text-align:right;"> 4.60 </td>
#>    <td style="text-align:right;"> 7.17 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.22</span> </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">-0.52</span> </td>
#>    <td style="text-align:right;"> 233 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color: red !important;">69.97</span> </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 5 </td>
#>    <td style="text-align:left;"> p_tau </td>
#>    <td style="text-align:left;"> Phosphorylated tau protein </td>
#>    <td style="text-align:right;"> 4.04 </td>
#>    <td style="text-align:right;"> 0.46 </td>
#>    <td style="text-align:right;"> 4.04 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.63</span> </td>
#>    <td style="text-align:right;"> 2.96 </td>
#>    <td style="text-align:right;"> 5.47 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">0.28</span> </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">-0.11</span> </td>
#>    <td style="text-align:right;"> 333 </td>
#>    <td style="text-align:left;"> <span style="border-radius: 4px; padding-right: 4px; padding-left: 4px; background-color:  !important;">100</span> </td>
#>   </tr>
#> </tbody>
#> </table></div>
# }
```
