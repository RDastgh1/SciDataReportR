# Example Dataset: SampleVariableTypes

An example of a modified VariableTypes file to be used to Revalue
SampleData.

## Usage

``` r
SampleVariableTypes
```

## Format

A data frame with 12 columns and 138 rows:

- Variable:

  Variable name, as listed in column name of data file.

- Label:

  Variable label, as desired in tables and figures.

- Type:

  How the variable should be treated, e.g., continuous (double) or
  categorical.

- Category:

  Research category for selecting variables. Age and sex belong to
  Demographics. Biomarkers belong to Lab Measures.

- Recode:

  0 or 1, indicating whether or not this variable should be recoded.

- Code:

  If the variable should be recoded, how it should be recoded.

- Notes:

  Optional notes for the variable.

- Exclude:

  Optional for filtering: whether or not this variable should be
  excluded.

- Subcategory:

  Optional additional categories for the variable.

- Include:

  Optional for filtering: whether or not this variable should be
  included.

- MissingCode:

  Optional: if a value should be considered NA.

- MarkerGroup:

  Broad group for coloring biomarker plots. Missing for non-lab
  variables.

## Source

Exported from CreateVariableTypes(SampleData, "SampleData.csv") and
modified in Excel.

## Details

Use
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
to apply the labels, variable types, recoding rules and missing-value
codes to
[SampleData](https://rdastgh1.github.io/SciDataReportR/reference/SampleData.md).
Use `Category`, `Subcategory` and `Include` to select variables for
analysis. The PCA example uses `MarkerGroup` to keep the legend short.
The 19 lab subcategories map to seven groups before fitting the PCA. For
example, receptors and adhesion molecules share a color, but you can
still select just the receptors using `Subcategory`.

## See also

[SampleData](https://rdastgh1.github.io/SciDataReportR/reference/SampleData.md)
for the data it describes,
[`Codebook_CreateTemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_CreateTemplate.md)
to generate one for your own data, and
[`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
to apply it.

## Examples

``` r
data(SampleVariableTypes)

dim(SampleVariableTypes)
#> [1] 138  12
table(SampleVariableTypes$Type)
#> 
#> Categorical      Double 
#>           8         130 
table(SampleVariableTypes$MarkerGroup)
#> 
#>         Chemokines and cytokines              Coagulation factors 
#>                               27                                4 
#>           Enzymes and inhibitors      Hormones and growth factors 
#>                               16                               25 
#>                     Lipoproteins                    Other markers 
#>                               10                               31 
#> Receptors and adhesion molecules 
#>                               14 

# \donttest{
# Check which codebook entries are in SampleData.
FreezeTableHeader(
  SampleVariableTypes,
  height = "420px", full_width = TRUE
)
#> <div style="border: 1px solid #ddd; padding: 0;overflow-y: scroll; height:420px; "><table class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Variable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Label </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Type </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Category </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Recode </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Code </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Notes </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Exclude </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Subcategory </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> Include </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> MissingCode </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> MarkerGroup </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> Diagnosis </td>
#>    <td style="text-align:left;"> Diagnosis </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> Age </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Demographics </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> 999 </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> sex </td>
#>    <td style="text-align:left;"> Sex </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> Demographics </td>
#>    <td style="text-align:left;"> yes </td>
#>    <td style="text-align:left;"> 0 = Female; 1 = Male </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Group </td>
#>    <td style="text-align:left;"> Group </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Race </td>
#>    <td style="text-align:left;"> Race </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Marital </td>
#>    <td style="text-align:left;"> Marital Status </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Height </td>
#>    <td style="text-align:left;"> Height </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Income </td>
#>    <td style="text-align:left;"> Income </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Smokes </td>
#>    <td style="text-align:left;"> Smokes </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Smoker </td>
#>    <td style="text-align:left;"> Smoker </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Genotype </td>
#>    <td style="text-align:left;"> Genotype </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;">  </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ACE_CD143_Angiotensin_Converti </td>
#>    <td style="text-align:left;"> Angiotensin-converting enzyme </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Proteolytic enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ACTH_Adrenocorticotropic_Hormon </td>
#>    <td style="text-align:left;"> Adrenocorticotropic hormone </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> AXL </td>
#>    <td style="text-align:left;"> AXL receptor tyrosine kinase </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Adiponectin </td>
#>    <td style="text-align:left;"> Adiponectin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Alpha_1_Antichymotrypsin </td>
#>    <td style="text-align:left;"> Alpha-1-antichymotrypsin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protease inhibitor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Alpha_1_Antitrypsin </td>
#>    <td style="text-align:left;"> Alpha-1-antitrypsin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protease inhibitor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Alpha_1_Microglobulin </td>
#>    <td style="text-align:left;"> Alpha-1-microglobulin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Alpha_2_Macroglobulin </td>
#>    <td style="text-align:left;"> Alpha-2-macroglobulin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protease inhibitor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Angiopoietin_2_ANG_2 </td>
#>    <td style="text-align:left;"> Angiopoietin-2 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Angiotensinogen </td>
#>    <td style="text-align:left;"> Angiotensinogen </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein_A_IV </td>
#>    <td style="text-align:left;"> Apolipoprotein A-IV </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein_A1 </td>
#>    <td style="text-align:left;"> Apolipoprotein A-1 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein_A2 </td>
#>    <td style="text-align:left;"> Apolipoprotein A-2 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein_B </td>
#>    <td style="text-align:left;"> Apolipoprotein B </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein_CI </td>
#>    <td style="text-align:left;"> Apolipoprotein C-I </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein_CIII </td>
#>    <td style="text-align:left;"> Apolipoprotein C-III </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein_D </td>
#>    <td style="text-align:left;"> Apolipoprotein D </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein_E </td>
#>    <td style="text-align:left;"> Apolipoprotein E </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Apolipoprotein_H </td>
#>    <td style="text-align:left;"> Apolipoprotein H </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> B_Lymphocyte_Chemoattractant_BL </td>
#>    <td style="text-align:left;"> B-lymphocyte chemoattractant </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> BMP_6 </td>
#>    <td style="text-align:left;"> Bone morphogenetic protein 6 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Beta_2_Microglobulin </td>
#>    <td style="text-align:left;"> Beta-2-microglobulin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Betacellulin </td>
#>    <td style="text-align:left;"> Betacellulin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> C_Reactive_Protein </td>
#>    <td style="text-align:left;"> C-reactive protein </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Inflammatory marker </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> CD40 </td>
#>    <td style="text-align:left;"> CD40 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> CD5L </td>
#>    <td style="text-align:left;"> CD5L </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Calbindin </td>
#>    <td style="text-align:left;"> Calbindin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Calcitonin </td>
#>    <td style="text-align:left;"> Calcitonin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> CgA </td>
#>    <td style="text-align:left;"> Chromogranin A </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Clusterin_Apo_J </td>
#>    <td style="text-align:left;"> Clusterin (ApoJ) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Complement_3 </td>
#>    <td style="text-align:left;"> Complement component 3 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Immune protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Complement_Factor_H </td>
#>    <td style="text-align:left;"> Complement factor H </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Immune protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Connective_Tissue_Growth_Factor </td>
#>    <td style="text-align:left;"> Connective tissue growth factor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Cortisol </td>
#>    <td style="text-align:left;"> Cortisol </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Creatine_Kinase_MB </td>
#>    <td style="text-align:left;"> Creatine kinase-MB </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Cystatin_C </td>
#>    <td style="text-align:left;"> Cystatin C </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protease inhibitor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> EGF_R </td>
#>    <td style="text-align:left;"> Epidermal growth factor receptor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> EN_RAGE </td>
#>    <td style="text-align:left;"> EN-RAGE (extracellular newly identified RAGE-binding protein) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ENA_78 </td>
#>    <td style="text-align:left;"> ENA-78 (epithelial-derived neutrophil-activating protein 78) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Eotaxin_3 </td>
#>    <td style="text-align:left;"> Eotaxin-3 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> FAS </td>
#>    <td style="text-align:left;"> Fas (tumor necrosis factor receptor superfamily member 6) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> FSH_Follicle_Stimulation_Hormon </td>
#>    <td style="text-align:left;"> Follicle-stimulating hormone </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Fas_Ligand </td>
#>    <td style="text-align:left;"> Fas ligand </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Fatty_Acid_Binding_Protein </td>
#>    <td style="text-align:left;"> Fatty acid-binding protein </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Ferritin </td>
#>    <td style="text-align:left;"> Ferritin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Fetuin_A </td>
#>    <td style="text-align:left;"> Fetuin-A </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Fibrinogen </td>
#>    <td style="text-align:left;"> Fibrinogen </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Coagulation factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Coagulation factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> GRO_alpha </td>
#>    <td style="text-align:left;"> Growth-regulated alpha protein </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Gamma_Interferon_induced_Monokin </td>
#>    <td style="text-align:left;"> Gamma interferon-induced monokine </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Glutathione_S_Transferase_alpha </td>
#>    <td style="text-align:left;"> Glutathione S-transferase alpha </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> HB_EGF </td>
#>    <td style="text-align:left;"> Heparin-binding epidermal growth factor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> HCC_4 </td>
#>    <td style="text-align:left;"> HCC-4 (hemofiltrate CC chemokine-4) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Hepatocyte_Growth_Factor_HGF </td>
#>    <td style="text-align:left;"> Hepatocyte growth factor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> I_309 </td>
#>    <td style="text-align:left;"> I-309 (TCA-3) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> ICAM_1 </td>
#>    <td style="text-align:left;"> Intercellular adhesion molecule 1 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Adhesion molecule </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IGF_BP_2 </td>
#>    <td style="text-align:left;"> Insulin-like growth factor-binding protein 2 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Binding protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_11 </td>
#>    <td style="text-align:left;"> Interleukin 11 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_13 </td>
#>    <td style="text-align:left;"> Interleukin 13 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_16 </td>
#>    <td style="text-align:left;"> Interleukin 16 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_17E </td>
#>    <td style="text-align:left;"> Interleukin 17E </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_1alpha </td>
#>    <td style="text-align:left;"> Interleukin 1 alpha </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_3 </td>
#>    <td style="text-align:left;"> Interleukin 3 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_4 </td>
#>    <td style="text-align:left;"> Interleukin 4 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_5 </td>
#>    <td style="text-align:left;"> Interleukin 5 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_6 </td>
#>    <td style="text-align:left;"> Interleukin 6 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_6_Receptor </td>
#>    <td style="text-align:left;"> Interleukin 6 receptor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_7 </td>
#>    <td style="text-align:left;"> Interleukin 7 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IL_8 </td>
#>    <td style="text-align:left;"> Interleukin 8 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IP_10_Inducible_Protein_10 </td>
#>    <td style="text-align:left;"> Inducible protein 10 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> IgA </td>
#>    <td style="text-align:left;"> Immunoglobulin A </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Antibody </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Insulin </td>
#>    <td style="text-align:left;"> Insulin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Kidney_Injury_Molecule_1_KIM_1 </td>
#>    <td style="text-align:left;"> Kidney injury molecule 1 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Biomarker </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> LOX_1 </td>
#>    <td style="text-align:left;"> Lectin-like oxidized LDL receptor 1 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Leptin </td>
#>    <td style="text-align:left;"> Leptin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Lipoprotein_a </td>
#>    <td style="text-align:left;"> Lipoprotein(a) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Lipoprotein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Lipoproteins </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MCP_1 </td>
#>    <td style="text-align:left;"> Monocyte chemoattractant protein 1 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MCP_2 </td>
#>    <td style="text-align:left;"> Monocyte chemoattractant protein 2 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MIF </td>
#>    <td style="text-align:left;"> Macrophage migration inhibitory factor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Cytokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MIP_1alpha </td>
#>    <td style="text-align:left;"> Macrophage inflammatory protein 1 alpha </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MIP_1beta </td>
#>    <td style="text-align:left;"> Macrophage inflammatory protein 1 beta </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MMP_2 </td>
#>    <td style="text-align:left;"> Matrix metalloproteinase 2 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MMP_3 </td>
#>    <td style="text-align:left;"> Matrix metalloproteinase 3 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MMP10 </td>
#>    <td style="text-align:left;"> Matrix metalloproteinase 10 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> MMP7 </td>
#>    <td style="text-align:left;"> Matrix metalloproteinase 7 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Myoglobin </td>
#>    <td style="text-align:left;"> Myoglobin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> NT_proBNP </td>
#>    <td style="text-align:left;"> N-terminal pro b-type natriuretic peptide </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> NrCAM </td>
#>    <td style="text-align:left;"> Neuron-glia cell adhesion molecule </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Adhesion molecule </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Osteopontin </td>
#>    <td style="text-align:left;"> Osteopontin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> PAI_1 </td>
#>    <td style="text-align:left;"> Plasminogen activator inhibitor 1 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Inhibitor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> PAPP_A </td>
#>    <td style="text-align:left;"> Pregnancy-associated plasma protein A </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> PLGF </td>
#>    <td style="text-align:left;"> Placental growth factor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> PYY </td>
#>    <td style="text-align:left;"> Peptide YY </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Pancreatic_polypeptide </td>
#>    <td style="text-align:left;"> Pancreatic polypeptide </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Prolactin </td>
#>    <td style="text-align:left;"> Prolactin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Prostatic_Acid_Phosphatase </td>
#>    <td style="text-align:left;"> Prostatic acid phosphatase </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Protein_S </td>
#>    <td style="text-align:left;"> Protein S </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Coagulation factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Coagulation factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Pulmonary_and_Activation_Regulat </td>
#>    <td style="text-align:left;"> Pulmonary and activation-regulated chemokine </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> RANTES </td>
#>    <td style="text-align:left;"> Regulated on activation, normal T cell expressed and secreted </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Resistin </td>
#>    <td style="text-align:left;"> Resistin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> S100b </td>
#>    <td style="text-align:left;"> S100 calcium-binding protein B </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> SGOT </td>
#>    <td style="text-align:left;"> Serum glutamic-oxaloacetic transaminase </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> SHBG </td>
#>    <td style="text-align:left;"> Sex hormone-binding globulin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Binding protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> SOD </td>
#>    <td style="text-align:left;"> Superoxide dismutase </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Enzyme </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Serum_Amyloid_P </td>
#>    <td style="text-align:left;"> Serum amyloid P component </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Sortilin </td>
#>    <td style="text-align:left;"> Sortilin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Stem_Cell_Factor </td>
#>    <td style="text-align:left;"> Stem cell factor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> TGF_alpha </td>
#>    <td style="text-align:left;"> Transforming growth factor alpha </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> TIMP_1 </td>
#>    <td style="text-align:left;"> Tissue inhibitor of metalloproteinases 1 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Inhibitor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Enzymes and inhibitors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> TNF_RII </td>
#>    <td style="text-align:left;"> Tumor necrosis factor receptor II </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> TRAIL_R3 </td>
#>    <td style="text-align:left;"> TNF-related apoptosis-inducing ligand receptor 3 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> TTR_prealbumin </td>
#>    <td style="text-align:left;"> Transthyretin (prealbumin) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Tamm_Horsfall_Protein_THP </td>
#>    <td style="text-align:left;"> Tamm-Horsfall protein </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thrombomodulin </td>
#>    <td style="text-align:left;"> Thrombomodulin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Receptor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thrombopoietin </td>
#>    <td style="text-align:left;"> Thrombopoietin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thymus_Expressed_Chemokine_TECK </td>
#>    <td style="text-align:left;"> Thymus-expressed chemokine (TECK) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Chemokine </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Chemokines and cytokines </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thyroid_Stimulating_Hormone </td>
#>    <td style="text-align:left;"> Thyroid-stimulating hormone </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Hormone </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Thyroxine_Binding_Globulin </td>
#>    <td style="text-align:left;"> Thyroxine-binding globulin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Binding protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Tissue_Factor </td>
#>    <td style="text-align:left;"> Tissue factor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Coagulation factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Coagulation factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Transferrin </td>
#>    <td style="text-align:left;"> Transferrin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Transport protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Trefoil_Factor_3_TFF3 </td>
#>    <td style="text-align:left;"> Trefoil factor 3 (TFF3) </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> VCAM_1 </td>
#>    <td style="text-align:left;"> Vascular cell adhesion molecule 1 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Adhesion molecule </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Receptors and adhesion molecules </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> VEGF </td>
#>    <td style="text-align:left;"> Vascular endothelial growth factor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Growth factor </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Hormones and growth factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Vitronectin </td>
#>    <td style="text-align:left;"> Vitronectin </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> von_Willebrand_Factor </td>
#>    <td style="text-align:left;"> von Willebrand factor </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Coagulation factor </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Coagulation factors </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> tau </td>
#>    <td style="text-align:left;"> Tau protein </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> p_tau </td>
#>    <td style="text-align:left;"> Phosphorylated tau protein </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> Ab_42 </td>
#>    <td style="text-align:left;"> Amyloid beta 42 </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> Lab Measures </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> Protein </td>
#>    <td style="text-align:right;"> 1 </td>
#>    <td style="text-align:right;"> NA </td>
#>    <td style="text-align:left;"> Other markers </td>
#>   </tr>
#> </tbody>
#> </table></div>

# Only the rows carrying an instruction
rows_WithRules <- !is.na(SampleVariableTypes$Code) |
  (!is.na(SampleVariableTypes$MissingCode) & SampleVariableTypes$MissingCode != "")

FreezeTableHeader(
  SampleVariableTypes[
    rows_WithRules,
    c("Variable", "Label", "Type", "Recode", "Code", "MissingCode")
  ],
  full_width = TRUE
)
#> <style>.cell-output-display:has(> table[data-sdr-sticky]) {overflow:visible !important;}table[data-sdr-sticky] {overflow-wrap:anywhere;}table[data-sdr-sticky] thead th {z-index:2;}</style>
#> <table data-sdr-sticky="page" class="table table-striped table-hover table-condensed" style="margin-left: auto; margin-right: auto;">
#>  <thead>
#>   <tr>
#>    <th style="text-align:left;position: sticky; top:0; background-color: white;">   </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Variable </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Label </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Type </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Recode </th>
#>    <th scope="col" style="text-align:left;position: sticky; top:0; background-color: white;"> Code </th>
#>    <th scope="col" style="text-align:right;position: sticky; top:0; background-color: white;"> MissingCode </th>
#>   </tr>
#>  </thead>
#> <tbody>
#>   <tr>
#>    <td style="text-align:left;"> 2 </td>
#>    <td style="text-align:left;"> age </td>
#>    <td style="text-align:left;"> Age </td>
#>    <td style="text-align:left;"> Double </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:left;"> NA </td>
#>    <td style="text-align:right;"> 999 </td>
#>   </tr>
#>   <tr>
#>    <td style="text-align:left;"> 3 </td>
#>    <td style="text-align:left;"> sex </td>
#>    <td style="text-align:left;"> Sex </td>
#>    <td style="text-align:left;"> Categorical </td>
#>    <td style="text-align:left;"> yes </td>
#>    <td style="text-align:left;"> 0 = Female; 1 = Male </td>
#>    <td style="text-align:right;"> NA </td>
#>   </tr>
#> </tbody>
#> </table>

# The grouping columns define variable sets
vars_Labs <- SampleVariableTypes$Variable[
  !is.na(SampleVariableTypes$Category) &
    SampleVariableTypes$Category == "Lab Measures"
]
length(vars_Labs)
#> [1] 127
utils::head(vars_Labs)
#> [1] "ACE_CD143_Angiotensin_Converti"  "ACTH_Adrenocorticotropic_Hormon"
#> [3] "AXL"                             "Adiponectin"                    
#> [5] "Alpha_1_Antichymotrypsin"        "Alpha_1_Antitrypsin"            
# }
```
