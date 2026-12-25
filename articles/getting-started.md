# Getting started with SciDataReportR

Load `SampleData` and its codebook to compare biomarkers by diagnosis.
Which measurements differ between groups? Are the same markers
associated with age? There are 333 participants, 127 biomarkers and one
row per person.

## Load the data and codebook

``` r

library(SciDataReportR)
library(dplyr)
```

``` r

data("SampleData")
data("SampleVariableTypes")

df_Raw <- SampleData
df_VariableTypes <- SampleVariableTypes
```

> **Note**
>
> `SampleData` and its codebook, `SampleVariableTypes`, come with
> SciDataReportR. The data were modified for teaching. See
> [`?SampleData`](https://rdastgh1.github.io/SciDataReportR/reference/SampleData.md)
> for the original study and the changes made to the data.

``` r

df_Revalued <- RevalueData(df_Raw, df_VariableTypes)$RevaluedData
```

### What’s in the codebook?

Keep `von_Willebrand_Factor` as the column name and use “von Willebrand
factor” on a figure. More importantly, flag 999 as a missing age before
calculating a mean. Both instructions belong in the codebook.

``` r

df_VariableTypes %>%
  filter(Variable %in% c("age", "sex", "von_Willebrand_Factor", "VCAM_1")) %>%
  select(Variable, Label, Type, Recode, Code, MissingCode, Category, Subcategory) %>%
  gt::gt() %>%
  gt::sub_missing(missing_text = "")
```

[TABLE]

- `Variable` matches the column name. `Label` is the text that appears
  in the tables and figures.
- `Type` tells
  [`RevalueData()`](https://rdastgh1.github.io/SciDataReportR/reference/RevalueData.md)
  how to treat the variable. Sex came in as numbers. `Recode` tells the
  function to use `Code` to convert 0 and 1 to the corresponding
  categories.
- `MissingCode` is specific to the variable. Eleven people have 999
  entered for age. Only their ages change to `NA`. Their other
  measurements are still available.
- `Category` and `Subcategory` let you select related variables. Add
  columns that are useful for the study. Here `Include` flags a smaller
  panel and `MarkerGroup` groups related biomarkers for the PCA plot.
  Use flags such as `Include` and `Exclude` explicitly when selecting
  variables.

### If you don’t have a codebook

[`Codebook_CreateTemplate()`](https://rdastgh1.github.io/SciDataReportR/reference/Codebook_CreateTemplate.md)
gives you a starting point. You can try this with `df_Raw` from above or
with your own data. Save the template directly to Excel so the study
team can edit it. The argument is called `CSVFileName`, but a filename
ending in `.xlsx` tells the function to write an Excel workbook using
`openxlsx`.

``` r

fn_Codebook <- here::here("StudyCodebook.xlsx")

if (!file.exists(fn_Codebook)) {
  Codebook_CreateTemplate(df_Raw, CSVFileName = fn_Codebook)
}
```

Open the workbook and check the suggested types. For example, find the
`age` row and enter `999` under `MissingCode`. For `sex`, enter `yes`
under `Recode` and `0 = Female; 1 = Male` under `Code`. Fill in the
labels and categories and add any columns you need, like `Subcategory`.
Save the workbook. The file check above prevents the next run from
overwriting those edits.

Load the edited workbook with the data at the top of the analysis file.

``` r

data("SampleData")
df_Raw <- SampleData
df_VariableTypes <- readxl::read_excel(here::here("StudyCodebook.xlsx"))
df_Revalued <- RevalueData(df_Raw, df_VariableTypes)$RevaluedData
```

### Which biomarkers are in the panel?

The rest of this example uses the supplied `SampleVariableTypes`.
Filtering on `Lab Measures` gives you all 127 biomarker names.

``` r

vars_Biomarkers <- df_VariableTypes %>%
  filter(Category == "Lab Measures") %>%
  arrange(Subcategory, Label) %>%
  pull(Variable)

stopifnot(!anyDuplicated(vars_Biomarkers),
          all(vars_Biomarkers %in% names(df_Revalued)))
```

When the next export includes three more biomarkers, add them to the
codebook once. Every plot that uses `vars_Biomarkers` will pick them up.
Hardcoded lists can easily get out of sync. The check above also flags
duplicate names and measurements that are missing from the export.

For the smaller tables and plots, use the five proteins marked for
inclusion in the codebook.

``` r

vars_Panel <- df_VariableTypes %>%
  filter(Subcategory == "Protein", Include == 1) %>%
  pull(Variable)
```

### Share the data dictionary with collaborators

Include the dictionary in the report so collaborators can check a
variable’s definition, see the categories and look up missing counts
without opening R. Build it from the recoded data. Scroll down to age
and check the maximum and the number missing. What would those values
have been if 999 had been left in?

``` r

Codebook_FormattedDictionary(df_Revalued) %>%
  gt::tab_options(container.height = gt::px(420), container.overflow.y = "auto")
```

| Variable^(1,2) | Label | Type | Ordered Factor | n_missing | complete_rate | n_unique | Top Counts | Mean | Median | SD | Min | Max | Histogram |
|----|----|----|----|----|----|----|----|----|----|----|----|----|----|
| Diagnosis | Diagnosis | factor | FALSE | 0 | 1 | 2 | Con: 242, Imp: 91 |  |  |  |  |  |  |
| age | Age | numeric |  | 11 | 0.97 | 65 |  | 72.48 | 73.5 | 13.21 | 36 | 115 | ▂▅▇▃▁ |
| sex | Sex | factor | FALSE | 0 | 1 | 2 | Fem: 204, Mal: 129 |  |  |  |  |  |  |
| Genotype | Genotype | factor | FALSE | 0 | 1 | 6 | E3E: 167, E3E: 106, E2E: 37, E4E: 13 |  |  |  |  |  |  |
| ACE_CD143_Angiotensin_Converti | Angiotensin-converting enzyme | numeric |  | 0 | 1 | 56 |  | 1.32 | 1.3 | 0.55 | -0.68 | 3.09 | ▁▃▇▅▁ |
| ACTH_Adrenocorticotropic_Hormon | Adrenocorticotropic hormone | numeric |  | 0 | 1 | 33 |  | -1.54 | -1.56 | 0.27 | -2.21 | -0.8 | ▂▆▇▅▁ |
| AXL | AXL receptor tyrosine kinase | numeric |  | 0 | 1 | 64 |  | 0.3 | 0.28 | 0.45 | -0.92 | 1.52 | ▁▅▇▃▁ |
| Adiponectin | Adiponectin | numeric |  | 0 | 1 | 96 |  | -5.22 | -5.22 | 0.67 | -7.06 | -3.47 | ▁▅▇▅▁ |
| Alpha_1_Antichymotrypsin | Alpha-1-antichymotrypsin | numeric |  | 0 | 1 | 70 |  | 1.35 | 1.36 | 0.36 | 0.18 | 2.3 | ▁▃▇▆▂ |
| Alpha_1_Antitrypsin | Alpha-1-antitrypsin | numeric |  | 0 | 1 | 69 |  | -13.14 | -13.1 | 1.55 | -18.17 | -8.19 | ▁▃▇▃▁ |
| Alpha_1_Microglobulin | Alpha-1-microglobulin | numeric |  | 0 | 1 | 87 |  | -2.94 | -2.96 | 0.48 | -4.34 | -1.77 | ▁▅▇▇▂ |
| Alpha_2_Macroglobulin | Alpha-2-macroglobulin | numeric |  | 0 | 1 | 49 |  | -159.46 | -160.01 | 40.92 | -289.68 | -50.17 | ▁▃▇▅▂ |
| Angiopoietin_2_ANG_2 | Angiopoietin-2 | numeric |  | 0 | 1 | 38 |  | 0.66 | 0.64 | 0.33 | -0.54 | 1.77 | ▁▂▇▃▁ |
| Angiotensinogen | Angiotensinogen | numeric |  | 100 | 0.7 | 128 |  | 2.33 | 2.33 | 0.25 | 1.71 | 2.88 | ▂▆▇▇▃ |
| Apolipoprotein_A_IV | Apolipoprotein A-IV | numeric |  | 0 | 1 | 58 |  | -1.86 | -1.83 | 0.38 | -2.96 | -0.78 | ▁▅▇▅▁ |
| Apolipoprotein_A1 | Apolipoprotein A-1 | numeric |  | 0 | 1 | 86 |  | -7.48 | -7.47 | 0.44 | -8.68 | -6.17 | ▁▅▇▃▁ |
| Apolipoprotein_A2 | Apolipoprotein A-2 | numeric |  | 0 | 1 | 88 |  | -0.65 | -0.69 | 0.49 | -1.97 | 0.96 | ▁▇▇▃▁ |
| Apolipoprotein_B | Apolipoprotein B | numeric |  | 0 | 1 | 88 |  | -5.59 | -5.7 | 1.45 | -9.94 | -2.15 | ▁▅▇▇▂ |
| Apolipoprotein_CI | Apolipoprotein C-I | numeric |  | 0 | 1 | 56 |  | -1.59 | -1.61 | 0.42 | -3.32 | -0.27 | ▁▁▇▅▁ |
| Apolipoprotein_CIII | Apolipoprotein C-III | numeric |  | 0 | 1 | 85 |  | -2.5 | -2.54 | 0.44 | -3.86 | -1.24 | ▁▃▇▃▁ |
| Apolipoprotein_D | Apolipoprotein D | numeric |  | 0 | 1 | 70 |  | 1.43 | 1.41 | 0.35 | 0.26 | 2.64 | ▁▅▇▃▁ |
| Apolipoprotein_E | Apolipoprotein E | numeric |  | 0 | 1 | 84 |  | 2.79 | 2.82 | 0.8 | 0.59 | 5.44 | ▁▅▇▂▁ |
| Apolipoprotein_H | Apolipoprotein H | numeric |  | 0 | 1 | 85 |  | -0.32 | -0.36 | 0.38 | -2.23 | 0.93 | ▁▁▇▆▁ |
| B_Lymphocyte_Chemoattractant_BL | B-lymphocyte chemoattractant | numeric |  | 0 | 1 | 37 |  | 1.99 | 1.98 | 0.57 | 0.73 | 4.02 | ▃▇▇▁▁ |
| BMP_6 | Bone morphogenetic protein 6 | numeric |  | 100 | 0.7 | 42 |  | -1.9 | -1.88 | 0.3 | -2.76 | -0.82 | ▁▅▇▂▁ |
| Beta_2_Microglobulin | Beta-2-microglobulin | numeric |  | 0 | 1 | 55 |  | 0.17 | 0.18 | 0.3 | -0.54 | 0.99 | ▂▅▇▃▁ |
| Betacellulin | Betacellulin | numeric |  | 0 | 1 | 38 |  | 51.35 | 51 | 10.82 | 10 | 82 | ▁▁▇▅▁ |
| C_Reactive_Protein | C-reactive protein | numeric |  | 0 | 1 | 143 |  | -5.9 | -5.91 | 1.19 | -8.52 | -2.94 | ▃▆▇▅▂ |
| CD40 | CD40 | numeric |  | 0 | 1 | 39 |  | -1.26 | -1.27 | 0.22 | -1.94 | -0.55 | ▁▃▇▃▁ |
| CD5L | CD5L | numeric |  | 0 | 1 | 85 |  | -0.06 | -0.06 | 0.46 | -1.97 | 1.16 | ▁▁▇▇▂ |
| Calbindin | Calbindin | numeric |  | 0 | 1 | 158 |  | 22.25 | 22.08 | 4.2 | 10.81 | 35.36 | ▁▅▇▃▁ |
| Calcitonin | Calcitonin | numeric |  | 0 | 1 | 99 |  | 1.69 | 1.65 | 0.88 | -0.71 | 4.11 | ▁▆▇▅▁ |
| CgA | Chromogranin A | numeric |  | 0 | 1 | 109 |  | 330.71 | 328.81 | 82.13 | 135.6 | 535.4 | ▂▅▇▅▂ |
| Clusterin_Apo_J | Clusterin (ApoJ) | numeric |  | 0 | 1 | 37 |  | 2.88 | 2.89 | 0.3 | 1.87 | 3.76 | ▁▂▇▃▁ |
| Complement_3 | Complement component 3 | numeric |  | 0 | 1 | 68 |  | -15.67 | -15.71 | 2.49 | -23.39 | -9.56 | ▁▆▇▇▂ |
| Complement_Factor_H | Complement factor H | numeric |  | 0 | 1 | 93 |  | 3.52 | 3.57 | 1.25 | -0.84 | 7.62 | ▁▃▇▅▁ |
| Connective_Tissue_Growth_Factor | Connective tissue growth factor | numeric |  | 0 | 1 | 27 |  | 0.77 | 0.79 | 0.21 | 0.1 | 1.41 | ▁▃▇▃▁ |
| Cortisol | Cortisol | numeric |  | 0 | 1 | 62 |  | 11.68 | 12 | 3.97 | 0.1 | 29 | ▁▇▇▁▁ |
| Creatine_Kinase_MB | Creatine kinase-MB | numeric |  | 0 | 1 | 36 |  | -1.67 | -1.67 | 0.09 | -1.87 | -1.38 | ▂▅▇▂▁ |
| Cystatin_C | Cystatin C | numeric |  | 0 | 1 | 253 |  | 8.58 | 8.56 | 0.4 | 7.43 | 9.69 | ▁▅▇▅▁ |
| EGF_R | Epidermal growth factor receptor | numeric |  | 0 | 1 | 62 |  | -0.7 | -0.68 | 0.23 | -1.36 | 0.19 | ▁▆▇▂▁ |
| EN_RAGE | EN-RAGE (extracellular newly identified RAGE-binding protein) | numeric |  | 0 | 1 | 102 |  | -3.63 | -3.65 | 0.9 | -8.38 | -0.39 | ▁▁▇▆▁ |
| ENA_78 | ENA-78 (epithelial-derived neutrophil-activating protein 78) | numeric |  | 100 | 0.7 | 37 |  | -1.37 | -1.37 | 0.01 | -1.41 | -1.34 | ▁▅▇▅▁ |
| Eotaxin_3 | Eotaxin-3 | numeric |  | 0 | 1 | 44 |  | 57.65 | 57 | 16.36 | 7 | 107 | ▁▆▇▅▁ |
| FAS | Fas (tumor necrosis factor receptor superfamily member 6) | numeric |  | 0 | 1 | 54 |  | -0.53 | -0.53 | 0.3 | -1.51 | 0.34 | ▁▃▇▆▁ |
| FSH_Follicle_Stimulation_Hormon | Follicle-stimulating hormone | numeric |  | 0 | 1 | 102 |  | -1.13 | -1.11 | 0.4 | -2.12 | 0.1 | ▂▆▇▃▁ |
| Fas_Ligand | Fas ligand | numeric |  | 0 | 1 | 63 |  | 2.9 | 2.85 | 1.08 | -0.15 | 7.63 | ▂▇▇▁▁ |
| Fatty_Acid_Binding_Protein | Fatty acid-binding protein | numeric |  | 0 | 1 | 92 |  | 1.34 | 1.31 | 0.78 | -1.04 | 3.71 | ▁▅▇▅▁ |
| Ferritin | Ferritin | numeric |  | 0 | 1 | 79 |  | 2.75 | 2.73 | 0.78 | 0.61 | 4.93 | ▁▃▇▅▁ |
| Fetuin_A | Fetuin-A | numeric |  | 100 | 0.7 | 67 |  | 1.36 | 1.34 | 0.38 | 0.47 | 2.25 | ▂▆▇▅▂ |
| Fibrinogen | Fibrinogen | numeric |  | 0 | 1 | 97 |  | -7.36 | -7.32 | 0.58 | -9.37 | -5.84 | ▁▂▇▆▂ |
| GRO_alpha | Growth-regulated alpha protein | numeric |  | 0 | 1 | 27 |  | 1.38 | 1.38 | 0.04 | 1.27 | 1.51 | ▂▆▇▂▁ |
| Gamma_Interferon_induced_Monokin | Gamma interferon-induced monokine | numeric |  | 0 | 1 | 246 |  | 2.78 | 2.78 | 0.11 | 2.39 | 3.07 | ▁▂▇▆▂ |
| Glutathione_S_Transferase_alpha | Glutathione S-transferase alpha | numeric |  | 0 | 1 | 43 |  | 0.95 | 0.97 | 0.16 | 0.52 | 1.32 | ▁▃▇▆▂ |
| HB_EGF | Heparin-binding epidermal growth factor | numeric |  | 0 | 1 | 56 |  | 6.84 | 6.7 | 1.49 | 2.1 | 10.7 | ▁▃▇▆▂ |
| HCC_4 | HCC-4 (hemofiltrate CC chemokine-4) | numeric |  | 0 | 1 | 56 |  | -3.51 | -3.54 | 0.36 | -4.51 | -2.12 | ▁▇▇▂▁ |
| Hepatocyte_Growth_Factor_HGF | Hepatocyte growth factor | numeric |  | 0 | 1 | 53 |  | 0.19 | 0.18 | 0.3 | -0.63 | 1.1 | ▁▅▇▅▁ |
| I_309 | I-309 (TCA-3) | numeric |  | 0 | 1 | 48 |  | 2.95 | 2.94 | 0.37 | 1.76 | 4.14 | ▁▅▇▃▁ |
| ICAM_1 | Intercellular adhesion molecule 1 | numeric |  | 0 | 1 | 70 |  | -0.59 | -0.59 | 0.33 | -1.53 | 0.52 | ▁▅▇▃▁ |
| IGF_BP_2 | Insulin-like growth factor-binding protein 2 | numeric |  | 0 | 1 | 141 |  | 5.31 | 5.3 | 0.21 | 4.63 | 5.95 | ▁▅▇▅▁ |
| IL_11 | Interleukin 11 | numeric |  | 0 | 1 | 78 |  | 4.71 | 4.81 | 1.42 | 1.75 | 8.69 | ▃▆▇▃▁ |
| IL_13 | Interleukin 13 | numeric |  | 0 | 1 | 20 |  | 1.28 | 1.28 | 0.01 | 1.23 | 1.32 | ▁▁▇▆▁ |
| IL_16 | Interleukin 16 | numeric |  | 0 | 1 | 59 |  | 2.91 | 2.88 | 0.67 | 0.96 | 4.94 | ▁▅▇▅▁ |
| IL_17E | Interleukin 17E | numeric |  | 0 | 1 | 47 |  | 4.84 | 4.75 | 1.33 | 1.05 | 8.95 | ▁▆▇▃▁ |
| IL_1alpha | Interleukin 1 alpha | numeric |  | 0 | 1 | 65 |  | -7.52 | -7.54 | 0.4 | -8.52 | -5.95 | ▂▇▇▂▁ |
| IL_3 | Interleukin 3 | numeric |  | 0 | 1 | 64 |  | -3.95 | -3.91 | 0.51 | -5.91 | -2.45 | ▁▂▇▆▁ |
| IL_4 | Interleukin 4 | numeric |  | 0 | 1 | 49 |  | 1.77 | 1.81 | 0.51 | 0.53 | 3.04 | ▂▆▇▅▂ |
| IL_5 | Interleukin 5 | numeric |  | 0 | 1 | 50 |  | 0.19 | 0.18 | 0.45 | -1.43 | 1.95 | ▁▃▇▂▁ |
| IL_6 | Interleukin 6 | numeric |  | 100 | 0.7 | 52 |  | -0.15 | -0.16 | 0.54 | -1.53 | 1.53 | ▂▃▇▂▁ |
| IL_6_Receptor | Interleukin 6 receptor | numeric |  | 0 | 1 | 58 |  | 0.09 | 0.1 | 0.32 | -0.75 | 0.83 | ▁▅▇▆▂ |
| IL_7 | Interleukin 7 | numeric |  | 0 | 1 | 48 |  | 2.9 | 2.92 | 1.02 | 0.56 | 5.71 | ▃▇▇▆▁ |
| IL_8 | Interleukin 8 | numeric |  | 0 | 1 | 59 |  | 1.7 | 1.71 | 0.04 | 1.57 | 1.84 | ▁▃▇▃▁ |
| IP_10_Inducible_Protein_10 | Inducible protein 10 | numeric |  | 0 | 1 | 249 |  | 5.73 | 5.72 | 0.51 | 4.26 | 7.5 | ▁▆▇▂▁ |
| IgA | Immunoglobulin A | numeric |  | 0 | 1 | 101 |  | -6.11 | -6.12 | 0.74 | -10.52 | -4.2 | ▁▁▂▇▂ |
| Insulin | Insulin | numeric |  | 0 | 1 | 58 |  | -1.23 | -1.25 | 0.34 | -2.17 | -0.16 | ▁▃▇▂▁ |
| Kidney_Injury_Molecule_1_KIM_1 | Kidney injury molecule 1 | numeric |  | 0 | 1 | 51 |  | -1.19 | -1.18 | 0.03 | -1.26 | -1.1 | ▂▆▇▅▁ |
| LOX_1 | Lectin-like oxidized LDL receptor 1 | numeric |  | 0 | 1 | 72 |  | 1.27 | 1.25 | 0.41 | 0 | 2.4 | ▁▃▇▃▁ |
| Leptin | Leptin | numeric |  | 0 | 1 | 91 |  | -1.49 | -1.47 | 0.27 | -2.15 | -0.62 | ▂▇▇▂▁ |
| Lipoprotein_a | Lipoprotein(a) | numeric |  | 0 | 1 | 138 |  | -4.44 | -4.63 | 1.07 | -6.81 | -1.39 | ▂▇▅▅▁ |
| MCP_1 | Monocyte chemoattractant protein 1 | numeric |  | 0 | 1 | 258 |  | 6.49 | 6.49 | 0.26 | 5.83 | 7.23 | ▂▅▇▅▁ |
| MCP_2 | Monocyte chemoattractant protein 2 | numeric |  | 0 | 1 | 43 |  | 1.86 | 1.85 | 0.64 | 0.4 | 4.02 | ▂▆▇▂▁ |
| MIF | Macrophage migration inhibitory factor | numeric |  | 0 | 1 | 47 |  | -1.88 | -1.9 | 0.33 | -2.85 | -0.84 | ▁▃▇▃▁ |
| MIP_1alpha | Macrophage inflammatory protein 1 alpha | numeric |  | 0 | 1 | 53 |  | 4.02 | 3.96 | 1.01 | 0.93 | 6.8 | ▁▅▇▅▂ |
| MIP_1beta | Macrophage inflammatory protein 1 beta | numeric |  | 0 | 1 | 53 |  | 2.81 | 2.83 | 0.38 | 1.92 | 4.01 | ▂▆▇▃▁ |
| MMP_2 | Matrix metalloproteinase 2 | numeric |  | 0 | 1 | 50 |  | 2.91 | 2.97 | 0.94 | 0.1 | 6.1 | ▁▅▇▃▁ |
| MMP_3 | Matrix metalloproteinase 3 | numeric |  | 0 | 1 | 83 |  | -2.45 | -2.48 | 0.58 | -4.42 | -0.53 | ▁▂▇▃▁ |
| MMP10 | Matrix metalloproteinase 10 | numeric |  | 0 | 1 | 58 |  | -3.64 | -3.61 | 0.43 | -4.95 | -2.21 | ▁▆▇▃▁ |
| MMP7 | Matrix metalloproteinase 7 | numeric |  | 0 | 1 | 95 |  | -3.83 | -3.77 | 1.55 | -8.4 | -0.2 | ▁▃▇▅▂ |
| Myoglobin | Myoglobin | numeric |  | 0 | 1 | 129 |  | -1.38 | -1.47 | 0.94 | -3.3 | 1.77 | ▃▇▆▂▁ |
| NT_proBNP | N-terminal pro b-type natriuretic peptide | numeric |  | 100 | 0.7 | 114 |  | 4.53 | 4.54 | 0.37 | 3.18 | 5.89 | ▁▂▇▃▁ |
| NrCAM | Neuron-glia cell adhesion molecule | numeric |  | 100 | 0.7 | 120 |  | 4.37 | 4.38 | 0.55 | 2.83 | 6.01 | ▁▅▇▃▁ |
| Osteopontin | Osteopontin | numeric |  | 0 | 1 | 186 |  | 5.2 | 5.19 | 0.39 | 4.08 | 6.32 | ▁▅▇▃▁ |
| PAI_1 | Plasminogen activator inhibitor 1 | numeric |  | 0 | 1 | 75 |  | 0.06 | 0.09 | 0.42 | -0.99 | 1.17 | ▂▅▇▅▁ |
| PAPP_A | Pregnancy-associated plasma protein A | numeric |  | 0 | 1 | 36 |  | -2.85 | -2.87 | 0.14 | -3.31 | -2.49 | ▁▂▇▆▂ |
| PLGF | Placental growth factor | numeric |  | 0 | 1 | 91 |  | 3.91 | 3.87 | 0.4 | 2.48 | 5.17 | ▁▃▇▅▁ |
| PYY | Peptide YY | numeric |  | 0 | 1 | 35 |  | 3.01 | 3 | 0.29 | 2.19 | 3.93 | ▁▅▇▂▁ |
| Pancreatic_polypeptide | Pancreatic polypeptide | numeric |  | 0 | 1 | 90 |  | -0.01 | -0.01 | 0.72 | -2.12 | 1.93 | ▁▅▇▆▁ |
| Prolactin | Prolactin | numeric |  | 0 | 1 | 61 |  | 0.05 | 0 | 0.3 | -1.31 | 0.99 | ▁▁▇▇▁ |
| Prostatic_Acid_Phosphatase | Prostatic acid phosphatase | numeric |  | 0 | 1 | 45 |  | -1.69 | -1.69 | 0.06 | -1.93 | -1.42 | ▁▂▇▂▁ |
| Protein_S | Protein S | numeric |  | 0 | 1 | 24 |  | -2.25 | -2.26 | 0.36 | -3.34 | -1.22 | ▁▃▇▃▁ |
| Pulmonary_and_Activation_Regulat | Pulmonary and activation-regulated chemokine | numeric |  | 100 | 0.7 | 51 |  | -1.54 | -1.56 | 0.44 | -2.51 | -0.27 | ▂▇▇▃▁ |
| RANTES | Regulated on activation, normal T cell expressed and secreted | numeric |  | 0 | 1 | 44 |  | -6.52 | -6.5 | 0.32 | -7.24 | -5.55 | ▃▇▇▃▁ |
| Resistin | Resistin | numeric |  | 0 | 1 | 63 |  | -17.76 | -17.47 | 5.69 | -34.97 | -2.24 | ▁▃▇▆▁ |
| S100b | S100 calcium-binding protein B | numeric |  | 0 | 1 | 36 |  | 1.24 | 1.21 | 0.35 | 0.19 | 2.37 | ▁▆▇▅▁ |
| SGOT | Serum glutamic-oxaloacetic transaminase | numeric |  | 0 | 1 | 79 |  | -0.42 | -0.4 | 0.35 | -1.9 | 0.74 | ▁▂▇▅▁ |
| SHBG | Sex hormone-binding globulin | numeric |  | 0 | 1 | 99 |  | -2.52 | -2.51 | 0.57 | -4.14 | -1.11 | ▁▃▇▆▂ |
| SOD | Superoxide dismutase | numeric |  | 0 | 1 | 187 |  | 5.33 | 5.35 | 0.38 | 4.32 | 6.46 | ▁▅▇▃▁ |
| Serum_Amyloid_P | Serum amyloid P component | numeric |  | 0 | 1 | 77 |  | -6.03 | -6.03 | 0.55 | -7.51 | -4.65 | ▁▅▇▅▂ |
| Sortilin | Sortilin | numeric |  | 0 | 1 | 67 |  | 3.84 | 3.87 | 0.87 | 1.51 | 6.23 | ▁▅▇▃▁ |
| Stem_Cell_Factor | Stem cell factor | numeric |  | 0 | 1 | 47 |  | 3.29 | 3.3 | 0.36 | 2.22 | 4.28 | ▁▃▇▅▁ |
| TGF_alpha | Transforming growth factor alpha | numeric |  | 0 | 1 | 64 |  | 9.8 | 9.83 | 1.28 | 6.84 | 13.83 | ▂▆▇▂▁ |
| TIMP_1 | Tissue inhibitor of metalloproteinases 1 | numeric |  | 0 | 1 | 57 |  | 11.7 | 11.56 | 1.85 | 1.74 | 18.88 | ▁▁▇▅▁ |
| TNF_RII | Tumor necrosis factor receptor II | numeric |  | 0 | 1 | 79 |  | -0.6 | -0.6 | 0.34 | -1.66 | 0.47 | ▁▅▇▃▁ |
| TRAIL_R3 | TNF-related apoptosis-inducing ligand receptor 3 | numeric |  | 0 | 1 | 63 |  | -0.55 | -0.55 | 0.24 | -1.31 | 0.27 | ▁▅▇▃▁ |
| TTR_prealbumin | Transthyretin (prealbumin) | numeric |  | 100 | 0.7 | 16 |  | 2.85 | 2.89 | 0.14 | 2.48 | 3.33 | ▂▅▇▃▁ |
| Tamm_Horsfall_Protein_THP | Tamm-Horsfall protein | numeric |  | 100 | 0.7 | 55 |  | -3.12 | -3.12 | 0.03 | -3.21 | -3.04 | ▁▅▇▆▂ |
| Thrombomodulin | Thrombomodulin | numeric |  | 0 | 1 | 38 |  | -1.51 | -1.49 | 0.23 | -2.05 | -0.82 | ▂▇▇▅▁ |
| Thrombopoietin | Thrombopoietin | numeric |  | 100 | 0.7 | 53 |  | -0.76 | -0.75 | 0.24 | -1.54 | 0.1 | ▁▅▇▂▁ |
| Thymus_Expressed_Chemokine_TECK | Thymus-expressed chemokine (TECK) | numeric |  | 0 | 1 | 41 |  | 3.83 | 3.81 | 0.79 | 1.51 | 6.23 | ▁▅▇▃▁ |
| Thyroid_Stimulating_Hormone | Thyroid-stimulating hormone | numeric |  | 0 | 1 | 72 |  | -4.44 | -4.42 | 0.77 | -6.19 | -1.71 | ▂▇▇▂▁ |
| Thyroxine_Binding_Globulin | Thyroxine-binding globulin | numeric |  | 0 | 1 | 51 |  | -1.48 | -1.51 | 0.4 | -2.48 | -0.21 | ▂▆▇▃▁ |
| Tissue_Factor | Tissue factor | numeric |  | 0 | 1 | 71 |  | 1.16 | 1.19 | 0.51 | -0.21 | 2.71 | ▁▅▇▃▁ |
| Transferrin | Transferrin | numeric |  | 0 | 1 | 31 |  | 2.91 | 2.89 | 0.28 | 1.93 | 3.76 | ▁▃▇▅▁ |
| Trefoil_Factor_3_TFF3 | Trefoil factor 3 (TFF3) | numeric |  | 0 | 1 | 40 |  | -3.89 | -3.91 | 0.34 | -4.91 | -2.96 | ▁▅▇▆▁ |
| VCAM_1 | Vascular cell adhesion molecule 1 | numeric |  | 0 | 1 | 45 |  | 2.68 | 2.71 | 0.32 | 1.72 | 3.69 | ▁▃▇▃▁ |
| VEGF | Vascular endothelial growth factor | numeric |  | 0 | 1 | 238 |  | 16.93 | 17.08 | 1.87 | 11.83 | 22.38 | ▁▅▇▃▁ |
| Vitronectin | Vitronectin | numeric |  | 0 | 1 | 75 |  | -0.28 | -0.29 | 0.33 | -1.43 | 0.53 | ▁▂▇▇▂ |
| von_Willebrand_Factor | von Willebrand factor | numeric |  | 0 | 1 | 46 |  | -3.93 | -3.91 | 0.38 | -4.99 | -2.96 | ▁▅▇▆▂ |
| tau | Tau protein | numeric |  | 100 | 0.7 | 234 |  | 5.74 | 5.74 | 0.56 | 4.6 | 7.17 | ▃▇▇▅▂ |
| p_tau | Phosphorylated tau protein | numeric |  | 0 | 1 | 331 |  | 4.04 | 4.04 | 0.46 | 2.96 | 5.47 | ▂▇▇▃▁ |
| Ab_42 | Amyloid beta 42 | numeric |  | 100 | 0.7 | 234 |  | 12.36 | 12.38 | 1.55 | 9.45 | 15.96 | ▅▇▇▇▂ |
| ¹ Data Frame has 333 rows and 131 columns |  |  |  |  |  |  |  |  |  |  |  |  |  |
| ² Color indicates type of variable |  |  |  |  |  |  |  |  |  |  |  |  |  |

## Review the data

### What’s missing?

Check the whole panel, then plot only the biomarkers with missing
measurements. This leaves out 114 rows with no missing values.

``` r

has_missing <- vapply(df_Revalued[vars_Biomarkers], anyNA, logical(1))
PlotMissingData(df_Revalued, variables = vars_Biomarkers[has_missing])
```

![Missing values for the 13 biomarkers with incomplete data, across 333
participants.](getting-started_files/figure-html/OverallMissingness-1.png)

Each of these 13 biomarkers is missing for 100 participants. Are they
the same 100 people? Only two participants have measurements for all 127
biomarkers. Dropping incomplete rows here would leave just two people
for every analysis, even those that use a single biomarker.

### How are the measurements distributed?

``` r

PlotContinuousDistributions(df_Revalued, variables = vars_Panel, ncol = 2)
```

![Distributions of the five proteins marked for inclusion in the
codebook.](getting-started_files/figure-html/ProfileDistributions-1.png)

``` r

PlotCategoricalDistributions(df_Revalued, c("Diagnosis", "sex"))
```

![Frequencies of the observed diagnosis and sex
categories.](getting-started_files/figure-html/ClinicalDistributions-1.png)

## Does amyloid beta 42 differ by diagnosis?

[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
wraps Daniel Sjoberg and colleagues’
[gtsummary](https://www.danieldsjoberg.com/gtsummary/) package. It
selects tests based on the variables and number of groups. The same call
can include effect sizes and **adjust for covariates** such as age or
sex.
[`gtsummary::as_gt()`](https://www.danieldsjoberg.com/gtsummary/reference/as_gt.html)
displays the result as a `gt` table.

Start with the observed group means for the five proteins.

``` r

MakeComparisonTable(
  data = df_Revalued, group_var = "Diagnosis",
  variables = vars_Panel, AddEffectSize = TRUE
) %>%
  gtsummary::as_gt()
```

[TABLE]

Comparison by Diagnosis (values: mean (SD)). {.table .gt_table
.caption-top quarto-bootstrap="false"}

Mean amyloid beta 42 is lower in the impaired group (11.27) than in
controls (12.80). The difference is about 1.10 pooled standard
deviations. The table shows the absolute effect size, so check the means
for direction.

To compare groups at the same age, add `covariates = "age"`. The test
changes to an adjusted model. The table still shows the observed means.
Of the 233 people with an amyloid beta 42 measurement, seven are missing
age, leaving 226 for that model.

For an unadjusted comparison of ranks, set `Parametric = FALSE`. With
two groups this gives a Wilcoxon rank-sum test and a rank-biserial
effect size. See [Which test does the table
use?](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#test-selection)
for the full set of choices.

### How much do the groups overlap?

``` r

PlotSplitViolin(df_Revalued, Var = "Ab_42", group_var = "Diagnosis")
```

![Amyloid beta 42 values for 166 controls and 67 participants with
impairment.](getting-started_files/figure-html/AmyloidByDiagnosis-1.png)

The distributions overlap. A difference between group means doesn’t tell
you how accurately a single value identifies someone’s diagnosis.

## Which measurements are correlated?

Compare the five proteins with age and phosphorylated tau. Each cell
uses participants with both measurements. A missing age doesn’t prevent
someone from contributing to a correlation between two biomarkers.

``` r

correlations <- PlotCorrelationsHeatmap(
  data = df_Revalued, predictor_vars = vars_Panel,
  outcome_vars = c("age", "p_tau"), method = "pearson",
  fdr_scope = "matrix"
)
correlations$FDRCorrected$plot
```

![Correlations of five proteins with age and phosphorylated
tau.](getting-started_files/figure-html/CompareBiomarkerCorrelations-1.png)

### How closely do amyloid beta 42 and phosphorylated tau track together?

The correlation is −0.23 across 233 participants. Higher amyloid beta 42
tends to go with lower phosphorylated tau, but there’s considerable
scatter. Check whether a few observations account for the pattern.

``` r

PlotAssociations(df_Revalued, Var1 = "Ab_42", Var2 = "p_tau")
```

![Amyloid beta 42 and phosphorylated tau show a weak negative
correlation.](getting-started_files/figure-html/AmyloidTauAssociation-1.png)

[`PlotAssociations()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotAssociations.md)
wraps Indrajeet Patil’s
[ggstatsplot](https://indrajeetpatil.github.io/ggstatsplot/) functions.
With two continuous variables it returns a scatterplot and a Pearson
correlation. The p-value on this plot is for this pair. The matrix
adjusts for all ten comparisons.

## All 127 biomarkers

### Where are the group differences?

With 127 biomarkers, a table makes it hard to see where the largest
differences are.
[`PlotZScore()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotZScore.md)
puts the measurements on a common scale. Color identifies the type of
biomarker. The positions of the two points show the size and direction
of the difference.

``` r

p_Zscore <- PlotZScore(
  df_Revalued, TargetVar = "Diagnosis", variables = vars_Biomarkers,
  VariableCategories = df_VariableTypes, CategoryColumn = "Subcategory",
  RemoveXAxisLabels = TRUE, sort = FALSE, SigFDR_YCoord = 1.75
) +
  ggplot2::labs(shape = "Diagnosis") +
  ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
p_Zscore
```

![Mean Z-scores and standard errors by diagnosis for all 127 biomarkers,
colored by
subcategory.](getting-started_files/figure-html/AllGroupMeans-1.png)

Each biomarker has two points. Circles are controls and triangles are
the impaired group. Zero is the mean for everyone with that measurement.
If the triangle is above the circle, the impaired group has the higher
mean. The distance between them is in standard deviations of the full
sample. The bars are standard errors.

Blue stars mark raw p-values below 0.05. Green stars mark p-values below
0.05 after Benjamini-Hochberg adjustment across all 127 biomarkers. The
tests use the original measurements. The earlier table only included
five biomarkers. A different set of comparisons changes the adjustment.

### Make the figure interactive

There’s no room for 127 readable labels across the bottom of the plot.
Set `RemoveXAxisLabels = TRUE` and pass the plot to
[`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).
Hover over a point for the label, group, sample size and mean. Look for
amyloid beta 42 in the protein group and compare the triangle with the
circle.

``` r

plotly::ggplotly(p_Zscore, tooltip = "text") %>%
  plotly::layout(showlegend = FALSE, hovermode = "closest")
```

### Which biomarkers are associated with age?

Keep the colors and order the same.
[`PlotBetaProfile()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotBetaProfile.md)
fits a separate regression for each biomarker, with age as the outcome
and sex as a covariate.

``` r

beta_profile <- PlotBetaProfile(
  df_Revalued, predictor_vars = vars_Biomarkers,
  outcome_var = "age", covariates = "sex",
  VariableCategories = df_VariableTypes, CategoryColumn = "Subcategory",
  Sort = "original", RemoveXAxisLabels = TRUE
)
p_Beta <- beta_profile$Plot +
  ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
p_Beta
```

![Standardized regression coefficients and 95% confidence intervals for
age, adjusted for
sex.](getting-started_files/figure-html/AllAgeModels-1.png)

A positive coefficient means that higher values of that biomarker are
associated with older age after accounting for sex. Both variables are
standardized. The bars here are 95% confidence intervals. Hover over the
estimates below to check how many participants contributed to each
model.

``` r

plotly::ggplotly(p_Beta, tooltip = "text") %>%
  plotly::layout(showlegend = FALSE, hovermode = "closest")
```

## What do the biomarkers have in common?

Principal component analysis (PCA) summarizes variation across
correlated biomarkers. Using the 114 biomarkers measured in all 333
participants keeps everyone in the analysis without imputing missing
measurements.

``` r

complete <- vapply(df_Revalued[vars_Biomarkers],
  function(x) all(is.finite(x)) && sd(x) > 0, logical(1))
vars_Complete <- vars_Biomarkers[complete]
```

How much does that choice matter? If you require a measurement for every
one of the 127 biomarkers, only two participants have complete data.
Using the 114 complete biomarkers keeps all 333 participants. It also
leaves out amyloid beta 42. This PCA can’t tell you which component it
would have loaded on.

### How many components should you keep?

[`PCA_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_CreateObject.md)
uses William Revelle’s
[`psych::principal()`](https://rdrr.io/pkg/psych/man/principal.html) by
default. The biomarkers are standardized so that the units of
measurement don’t determine which ones contribute the most. The codebook
supplies the group for each marker.
[`match()`](https://rdrr.io/r/base/match.html) puts those groups in the
same order as the variables going into the PCA.

``` r

index <- match(vars_Complete, df_VariableTypes$Variable)
stopifnot(!anyDuplicated(df_VariableTypes$Variable), !anyNA(index),
          !anyNA(df_VariableTypes$MarkerGroup[index]))

PCA <- PCA_CreateObject(
  df_Revalued, variables = vars_Complete,
  VariableCategories = df_VariableTypes$MarkerGroup[index],
  variance_threshold = 0.85, rotate = "varimax"
)
```

``` r

PCA$p_scree +
  ggplot2::scale_x_discrete(breaks = paste0("PC", c(1, 20, 39, 60, 80, 100, 114))) +
  ggplot2::scale_y_continuous(labels = scales::label_percent()) +
  ggplot2::labs(x = "Component before rotation", y = "Variance explained")
```

![The cumulative variance reaches the dashed 85% line at component
39.](getting-started_files/figure-html/ScreePlot-1.png)

Each bar shows how much variance one component explains before rotation.
Follow the line to see how much the components explain together. The
first two account for 40.5%. It takes **39 components to reach 85%**.
That’s the default cutoff. There’s no reason to expect 39 distinct
biological processes in this sample.

### Why rotate the components?

Take apolipoprotein A-2. Before rotation it loads on both PC1 (0.55) and
PC2 (0.69). If you’re trying to figure out which other biomarkers it
tracks with, where do you start?

Varimax rotates the axes so that the loadings on each component tend to
be more distinct. The axes remain perpendicular, and the 39 components
still account for 85.4% of the variance. Apolipoprotein A-2 now has a
loading of 0.92 on RC2 and close to zero on RC1.

Try it with the same participants and biomarkers. How many markers have
a loading of at least 0.40 in absolute value on more than one component?

``` r

unrotated <- PCA_CreateObject(df_Revalued, variables = vars_Complete,
                               variance_threshold = 0.85, rotate = "none")
CountCrossLoadings <- function(fit) {
  loadings <- as.matrix(fit$LoadingTable[fit$ScoreNames])
  sum(rowSums(abs(loadings) >= 0.40) > 1)
}
c(Unrotated = CountCrossLoadings(unrotated), Varimax = CountCrossLoadings(PCA))
```

    Unrotated   Varimax
           42        26 

The count drops from 42 to 26. The cutoff is just a way to describe what
changed. The figure below includes every loading.

### Which biomarkers contribute to each component?

Each column is a component. The line starts at zero and ends at the
loading. Positive loadings extend to the right and negative loadings to
the left. Color identifies the marker group in the codebook. Loadings
greater than 0.40 in absolute value are darker.

Read down RC2. Several lipoproteins have large positive loadings. Now
find vitronectin and apolipoprotein E. Vitronectin also loads strongly
on RC2, and apolipoprotein E loads more strongly on RC1. Calling RC2
“lipoproteins” would miss both details.

``` r

PCA$Lollipop +
  ggplot2::theme(legend.position = "bottom", panel.spacing = grid::unit(2, "pt")) +
  ggplot2::labs(color = NULL) +
  ggplot2::guides(color = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::scale_y_continuous(breaks = 0)
```

![Lollipop plot of 114 biomarkers across 39 rotated components. Several
lipoproteins load strongly on RC2, while apolipoprotein E loads more
strongly on RC1.](getting-started_files/figure-html/LoadingPlot-1.png)

Read across a row to see whether a biomarker loads on several
components. For exact values, use `PCA$LoadingTable`. The columns follow
the fitted order, so the component numbers can appear out of sequence
after rotation.

### How much do the diagnostic groups overlap?

Each point is one person. Rotate the plot and hover over a point to see
age and sex. Diagnosis determines the colors. Only the biomarker
measurements went into the PCA. A 3D plot shows three components at a
time. Change `component_indices` to look at a different combination.

``` r

PCA_Plot(PCA, component_indices = c("RC1", "RC2", "RC3"),
         Var = "Diagnosis", ColorType = "factor", HoverVars = c("age", "sex"))
```

### Are the components associated with diagnosis, age or sex?

`PCA$CombinedData` contains all 131 original columns and 39 scores in
the same row order. There’s no need to merge the scores back in.
`PCA$ScoreNames` identifies the columns to use in the next analysis.

``` r

df_Scored <- PCA$CombinedData
vars_Components <- PCA$ScoreNames
dim(df_Scored)
```

    [1] 333 170

``` r

vars_Components
```

     [1] "RC1"  "RC2"  "RC3"  "RC14" "RC6"  "RC5"  "RC4"  "RC30" "RC9"  "RC21"
    [11] "RC7"  "RC23" "RC8"  "RC13" "RC18" "RC25" "RC39" "RC12" "RC26" "RC11"
    [21] "RC37" "RC33" "RC17" "RC31" "RC34" "RC22" "RC16" "RC20" "RC10" "RC15"
    [31] "RC24" "RC19" "RC28" "RC32" "RC27" "RC29" "RC36" "RC38" "RC35"

Add the score labels to the codebook. Use the component names from the
fit so that RC14 still reads “Biomarker component 14” even when it’s the
fourth column.

``` r

df_VariableTypes <- Codebook_AddVariable(
  df_VariableTypes, VariableName = vars_Components,
  VariableLabel = paste("Biomarker component", sub("^RC", "", vars_Components)),
  VariableType = "Double", VariableCategory = "PCA", WarnNewValues = FALSE
)
df_Components <- df_VariableTypes %>%
  filter(Variable %in% vars_Components)
df_Scored <- RevalueData(df_Scored, df_Components)$RevaluedData
```

[`PlotMiningMatrix()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotMiningMatrix.md)
uses correlations for age and one-way ANOVA for diagnosis and sex. The
Benjamini–Hochberg adjustment covers all 117 tests.

``` r

component_matrix <- PlotMiningMatrix(
  df_Scored, predictor_vars = vars_Components,
  outcome_vars = c("Diagnosis", "age", "sex"),
  fdr_scope = "matrix", PVar = "PValueFDR"
)
component_matrix$Unadjusted$plot
```

![Associations with all 39 components. Component 15 has the largest
difference by
diagnosis.](getting-started_files/figure-html/ComponentAssociations-1.png)

`Unadjusted` means the models have no covariates. The symbols use
p-values adjusted for multiple testing. Compare colors within the
diagnosis column. The largest group difference is on RC15, a component
you couldn’t see in the 3D plot. Which group has higher scores?

``` r

PlotSplitViolin(df_Scored, Var = "RC15", group_var = "Diagnosis")
```

![Component 15 scores overlap, with a higher mean in
controls.](getting-started_files/figure-html/ComponentByDiagnosis-1.png)

The mean is 0.17 in controls and −0.46 in the impaired group. Look back
at RC15. Matrix metalloproteinase 2 has the largest absolute loading
(0.59). It also loads on RC1. A difference in RC15 doesn’t isolate the
effect of that one protein. The sign of a component can flip, so always
read the scores and loadings from the same fit together.

### When is projection useful?

For repeated visits,
[`PCA_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PCA_Project.md)
lets you score follow-up measurements using the components defined at
baseline. Another use is to define the components in controls and see
where the other participants fall. In either case, check that the
biomarkers, units and preprocessing match.

## UMAP of biomarker measurements

UMAP places participants with similar biomarker profiles near one
another. The fit uses `uwot` with all 333 participants and the same 114
biomarkers. Look at local neighborhoods. The axes don’t represent
percentages of variance.
[`PlotEmbedding()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotEmbedding.md)
uses the two fitted coordinates and the codebook label for the grouping
variable.

``` r

embedding <- UMAP_CreateObject(df_Revalued, variables = vars_Complete)
PlotEmbedding(embedding, group_var = "Diagnosis")
```

![UMAP of 333 participants using 114 biomarkers, colored by
diagnosis.](getting-started_files/figure-html/BiomarkerUMAP-1.png)

## Keep the original measurements and their Z-scores

To put measurements on the same scale and keep each one separate, use
[`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md).
The original values and the new Z-scores are already together in
`CombinedData`.

``` r

z_obj <- ZScore_CreateObject(df_Revalued, variables = vars_Panel)
df_Standardized <- z_obj$CombinedData
head(df_Standardized[c("Diagnosis", "Ab_42", "Z_Ab_42")])
```

      Diagnosis    Ab_42     Z_Ab_42
    1   Control 12.01968 -0.22137124
    2   Control 11.01576 -0.86928855
    3   Control 12.30227 -0.03898938
    4   Control 12.39814  0.02288211
    5   Control       NA          NA
    6  Impaired 11.22671 -0.73314246

For more examples, see [Comparing
groups](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.md),
[Biomarker
correlations](https://rdastgh1.github.io/SciDataReportR/articles/PlotCorrelationsHeatmap.md)
and [Screening
associations](https://rdastgh1.github.io/SciDataReportR/articles/PlotMiningMatrix.md).

## Reproducibility

``` r

# save.image(here::here("results", "getting-started.RData"))
print(sessionInfo())
```

    R version 4.6.2 (2026-10-29)
    Platform: x86_64-pc-linux-gnu
    Running under: Ubuntu 26.04.1 LTS

    Matrix products: default
    BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3
    LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0

    locale:
     [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8
     [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8
     [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C
    [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C

    time zone: UTC
    tzcode source: system (glibc)

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base

    other attached packages:
    [1] dplyr_1.2.1           SciDataReportR_23.0.0

    loaded via a namespace (and not attached):
      [1] mnormt_2.1.2           polynom_1.4-1          gridExtra_2.3.1
      [4] rematch2_2.1.2         sandwich_3.1-3         rlang_1.3.0
      [7] magrittr_2.0.5         multcomp_1.4-32        snakecase_0.11.1
     [10] RcppAnnoy_0.0.23       otel_0.3.0             compiler_4.6.2
     [13] statsExpressions_2.2.2 mgcv_1.9-4             vctrs_0.7.4
     [16] stringr_1.6.0          pkgconfig_2.0.3        fastmap_1.2.0
     [19] backports_1.5.1        labeling_0.4.3         effectsize_1.0.3
     [22] rmarkdown_2.33         markdown_2.1           ggrain_0.1.2
     [25] haven_2.6.1            purrr_1.3.0            xfun_0.64
     [28] labelled_2.16.1        litedown_1.1           jsonlite_2.1.0
     [31] psych_2.6.9            cluster_2.1.8.3        broom_1.0.13
     [34] parallel_4.6.2         R6_2.6.1               stringi_1.8.9
     [37] RColorBrewer_1.1-3     rpart_4.1.27           car_3.1-5
     [40] estimability_2.0.0     Rcpp_1.1.2             knitr_1.53
     [43] zoo_1.9-1              base64enc_0.1-6        parameters_0.32.0
     [46] correlation_0.8.8      nnet_7.3-21            Matrix_1.7-6
     [49] splines_4.6.2          tidyselect_1.2.1       rstudioapi_0.19.0
     [52] dichromat_2.0-1        abind_1.4-8            yaml_2.3.12
     [55] codetools_0.2-20       sjlabelled_1.2.0       lattice_0.23-1
     [58] tibble_3.3.1           plyr_1.8.9             ggstatsplot_1.1.4
     [61] withr_3.0.3            bayestestR_0.20.0      S7_1.0.1
     [64] coda_0.19-4.1          evaluate_1.0.5         foreign_0.8-92
     [67] survival_3.8-13        ggpp_0.6.1             RcppParallel_6.2.2
     [70] xml2_1.6.0             pillar_1.11.1          carData_3.0-6
     [73] checkmate_2.3.4        insight_1.8.0          plotly_4.12.1
     [76] generics_0.1.4         paletteer_1.7.1        hms_1.1.4
     [79] ggplot2_4.0.5          rstantools_2.7.1       scales_1.4.0
     [82] xtable_1.8-8           glue_1.8.1             Hmisc_5.3-2
     [85] emmeans_2.0.5          tools_4.6.2            data.table_1.18.6.1
     [88] forcats_1.0.1          ggside_0.4.1           fs_2.1.0
     [91] mvtnorm_1.5-0          grid_4.6.2             tidyr_1.3.2
     [94] crosstalk_1.2.2        cards_0.9.0            datawizard_1.5.0
     [97] colorspace_2.1-4       nlme_3.1-173           repr_1.1.7
    [100] htmlTable_2.5.0        Formula_1.2-6          cli_3.6.6
    [103] gtsummary_2.7.0        viridisLite_0.4.3      gt_1.4.0
    [106] uwot_0.2.5             gtable_0.3.6           codebook_0.10.1
    [109] rstatix_1.1.0          sass_0.5.0             digest_0.6.39
    [112] TH.data_1.1-5          htmlwidgets_1.6.4      skimr_2.2.2
    [115] farver_2.1.2           htmltools_0.5.9        lifecycle_1.0.5
    [118] httr_1.4.9             MASS_7.3-66           
