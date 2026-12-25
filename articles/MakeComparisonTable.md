# Creating comparison tables with MakeComparisonTable()

## 1 Compare groups by diagnosis

Does amyloid beta 42 differ by diagnosis? Does the difference persist
after accounting for age?
[`MakeComparisonTable()`](https://rdastgh1.github.io/SciDataReportR/reference/MakeComparisonTable.md)
handles both questions in the same table format. Add
`covariates = "age"` to change the model or
`covariates = c("age", "sex")` to account for both.

The function wraps Daniel Sjoberg and colleagues’
[gtsummary](https://www.danieldsjoberg.com/gtsummary/) package. It uses
the codebook labels, selects a test for each row, and can add effect
sizes and pairwise comparisons. The table shows which test ran. These
examples assume one observation per participant and independent groups.

### 1.1 Which test does the table use?

Start with the type of variable on the **row**. The **groups** are the
levels of `group_var` across the columns. The defaults below are for
two-sided tests. A table without `group_var` is descriptive.

| Variable on the row | Groups | Without covariates | With covariates |
|:---|:---|:---|:---|
| Continuous, compare means | 2 | Welch’s t-test | HC3 ANCOVA with Satterthwaite degrees of freedom |
| Continuous, compare means | 3 or more | Welch’s ANOVA | HC3 ANCOVA with an approximate Hotelling F test |
| Continuous, `Parametric = FALSE` | 2 | Wilcoxon rank-sum | Same adjusted mean comparison as above |
| Continuous, `Parametric = FALSE` | 3 or more | Kruskal–Wallis | Same adjusted joint test as above |
| Binary | 2 or more | Pearson’s chi-squared or Fisher’s test | Logistic regression likelihood-ratio test |
| More than two categories | 2 or more | Pearson’s chi-squared or Fisher’s test | Multinomial logistic regression likelihood-ratio test |

**What gets selected automatically?** For a categorical outcome,
`CatMethod = "auto"` uses Fisher’s test if any expected count is below
five. This is exact for a two-by-two table and simulated for larger
tables. Otherwise the function uses Pearson’s chi-squared test. Ordered
factors are categorical by default. A numeric variable with only two
observed values is treated as binary unless listed in `continuous_vars`.

**What do you decide?** Decide whether the question is about means or
ranks before looking at the p-values. The function doesn’t run a
normality test to choose between them. `ParametricDisplay = FALSE`
changes the summary to median and quartiles. With covariates,
`Parametric = FALSE` also changes the display, but the continuous model
still compares adjusted means. HC3 allows the residual variance to
differ across observations.

### 1.2 Compare the observed values

``` r

library(dplyr)
library(SciDataReportR)
```

``` r

data("SampleData")
data("SampleVariableTypes")
```

> **Note**
>
> `SampleVariableTypes` is the codebook for `SampleData`. It identifies
> 999 as a missing age and supplies the labels used in the table.

``` r

df_Revalued <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Biomarkers <- SampleVariableTypes %>%
  filter(Subcategory == "Protein", Include == 1) %>%
  pull(Variable)
```

``` r

comparison <- MakeComparisonTable(
  data = df_Revalued,
  group_var = "Diagnosis",
  variables = c("age", "sex", "Genotype", vars_Biomarkers),
  AddEffectSize = TRUE
)
comparison
```

[TABLE]

Comparison by Diagnosis (values: mean (SD)). {.table .gt_table
.caption-top quarto-bootstrap="false"}

The same call selected Welch’s t-test for amyloid beta 42, Pearson’s
chi-squared test for sex and a simulated Fisher test for APOE genotype.
Some genotypes have very few observations.

Mean amyloid beta 42 was 12.80 in controls and 11.27 in the impaired
group. The table reports the absolute value of Cohen’s `d` (1.10). Check
the group means to see which group is higher.

## 2 Check sample sizes and missing values

``` r

comparison$Results %>%
  select(OutcomeLabel, N, Test, PValue, Status)
```

    # A tibble: 8 × 5
      OutcomeLabel              N Test                  PValue Status
      <chr>                 <dbl> <chr>                  <dbl> <chr>
    1 Age                     322 Welch t-test        5.53e- 1 ok
    2 Sex                     333 Pearson chi-squared 2.72e- 2 ok
    3 Genotype                333 Fisher (sim.)       5.00e- 4 ok
    4 Alpha-1-microglobulin   333 Welch t-test        3.04e- 3 ok
    5 Chromogranin A          333 Welch t-test        7.35e- 1 ok
    6 Osteopontin             333 Welch t-test        2.21e- 3 ok
    7 Tau protein             233 Welch t-test        5.23e- 9 ok
    8 Amyloid beta 42         233 Welch t-test        2.06e-12 ok    

Of 333 participants, 233 had an amyloid beta 42 measurement. The
comparison uses those 233 people. Each row has its own sample size. A
missing value for one biomarker doesn’t exclude that person from the
rest of the table.

## 3 Adjust for age

``` r

adjusted <- MakeComparisonTable(
  data = df_Revalued,
  group_var = "Diagnosis",
  variables = vars_Biomarkers,
  covariates = "age",
  AddEffectSize = TRUE
)
adjusted
```

[TABLE]

Comparison by Diagnosis (values: mean (SD)). p-values adjusted for Age.
{.table .gt_table .caption-top quarto-bootstrap="false"}

**The group summaries are still the observed values.** The p-value and
effect size now come from a model comparing groups at the same age.

Eleven participants are missing age. Four of them were already missing
amyloid beta 42. That leaves 226 people in the adjusted model, including
160 controls and 66 participants in the impaired group. The adjusted
difference is about 1.13 residual standard deviations, with lower values
in the impaired group. Both the sample and the model changed. To isolate
the effect of adjustment, repeat the unadjusted comparison on those same
226 people.

### 3.1 How much did adjusting for age change the estimate?

Keep the same 226 participants in both models and compare the difference
in the original measurement units. In each model the coefficient for
diagnosis is the impaired group mean minus the control group mean at the
same value of any covariates.

``` r

df_Amyloid <- df_Revalued %>%
  filter(complete.cases(Ab_42, Diagnosis, age))
unadjusted_model <- lm(Ab_42 ~ Diagnosis, data = df_Amyloid)
age_model <- lm(Ab_42 ~ Diagnosis + age, data = df_Amyloid)
round(c(Unadjusted = unname(coef(unadjusted_model)["DiagnosisImpaired"]),
        AgeAdjusted = unname(coef(age_model)["DiagnosisImpaired"])), 3)
```

     Unadjusted AgeAdjusted
         -1.560      -1.561 

The difference is −1.560 before adjustment and −1.561 after adjustment.
Accounting for age makes very little difference in this sample. These
are the model coefficients. Use the table above for the HC3 tests.

For two groups, adjusted Cohen’s `d` is the absolute difference between
estimated marginal means divided by the model residual standard
deviation. For three or more groups, the table reports Cohen’s `f`.
Check the effect size label before comparing estimates across analyses.

## 4 Plot the adjusted results

``` r

adjusted$Results %>%
  dplyr::select(OutcomeLabel, Group1, Group2, N, signed_effect_size, PValue, PValueFDR)
```

    # A tibble: 5 × 7
      OutcomeLabel         Group1 Group2     N signed_effect_size   PValue PValueFDR
      <chr>                <chr>  <chr>  <dbl>              <dbl>    <dbl>     <dbl>
    1 Alpha-1-microglobul… Contr… Impai…   322             0.349  4.44e- 3  5.55e- 3
    2 Chromogranin A       Contr… Impai…   322             0.0429 7.29e- 1  7.29e- 1
    3 Osteopontin          Contr… Impai…   322             0.388  2.73e- 3  4.54e- 3
    4 Tau protein          Contr… Impai…   223             1.02   1.49e- 8  3.73e- 8
    5 Amyloid beta 42      Contr… Impai…   226            -1.13   2.43e-12  1.21e-11

``` r

Plot2GroupStats(
  adjusted, x_axis = "signed_effect",
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory"
)$plot
```

![Biomarker differences after age adjustment, followed by selected
adjusted
p-values.](MakeComparisonTable_files/figure-html/PlotAdjustedComparison-1.png)

``` r

PlotPValueComparisons(
  adjusted, variables = c("Ab_42", "tau"), PVar = "PValueFDR",
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory"
)
```

![Biomarker differences after age adjustment, followed by selected
adjusted
p-values.](MakeComparisonTable_files/figure-html/PlotAdjustedComparison-2.png)

The signed effect compares the second group with the first. If Control
is first and Impaired is second, a negative value means the adjusted
mean is lower in the Impaired group. Set `SignedEffectSize = TRUE` with
`AddEffectSize = TRUE` to show the signed values in the table.

The second plot shows only amyloid beta 42 and tau. Their p-values still
account for all five biomarkers in the adjusted table. Adjustment for
age changes the model. Adjustment for multiple testing accounts for the
number of comparisons.

### 4.1 Biomarker subcategories

Use a larger panel to see which subcategories account for the group
differences. Both plots use the same unadjusted group comparisons and
the same BH correction across the 12 biomarkers.

``` r

vars_Panel <- c("Ferritin", "Calbindin", "Cortisol", "Insulin",
                "Adiponectin", "Leptin", "Fibrinogen", "MMP7",
                "MCP_1", "Resistin", "IL_6", "IL_8")
comparison <- MakeComparisonTable(df_Revalued, "Diagnosis", vars_Panel)
```

``` r

Plot2GroupStats(
  comparison, x_axis = "signed_effect", PVar = "PValueFDR",
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory"
)$plot
```

![Signed group differences for 12 biomarkers with subcategories
indicated by
color.](MakeComparisonTable_files/figure-html/SignedCategories-1.png)

``` r

PlotPValueComparisons(
  comparison, PVar = "PValueFDR",
  VariableCategories = SampleVariableTypes, CategoryColumn = "Subcategory"
)
```

![Adjusted p-values for the same 12 biomarkers by
subcategory.](MakeComparisonTable_files/figure-html/SignificanceCategories-1.png)

## 5 Optional comparisons

### 5.1 Compare ranks

``` r

rank_comparison <- MakeComparisonTable(
  data = df_Revalued,
  group_var = "Diagnosis",
  variables = vars_Biomarkers,
  Parametric = FALSE,
  AddEffectSize = TRUE
)
rank_comparison
```

[TABLE]

Comparison by Diagnosis (values: median \[IQR\]). {.table .gt_table
.caption-top quarto-bootstrap="false"}

For two groups, the Wilcoxon rank-sum test compares the distributions
and the effect size is the absolute rank-biserial correlation. With more
groups, the table reports a Kruskal-Wallis test and Cohen’s `f` on
ranks. A difference in ranks can reflect a change in the shape of the
distribution. Look at the distributions before interpreting it as a
difference in medians.

### 5.2 Compare genotypes

Only two participants have E2E2. The example excludes that group from
the genotype comparisons. E2E4 and E4E4 are also small groups (8 and 13
participants).

``` r

table(df_Revalued$Genotype, useNA = "ifany")
```


    E2E2 E2E3 E2E4 E3E3 E3E4 E4E4
       2   37    8  167  106   13 

``` r

df_Genotypes <- dplyr::filter(df_Revalued, Genotype != "E2E2")
```

The overall test asks whether biomarker levels differ across genotypes.
`AddPairwise = TRUE` compares each pair of genotypes. The default
Bonferroni correction applies to the pairwise tests for each biomarker
separately.

``` r

genotypes <- MakeComparisonTable(
  data = df_Genotypes,
  group_var = "Genotype",
  variables = vars_Biomarkers,
  AddPairwise = TRUE
)
genotypes
```

[TABLE]

Comparison by Genotype (values: mean (SD)). Pairwise p-values are
bonferroni-adjusted within outcome. {.table .gt_table .caption-top
style="width:100%;" quarto-bootstrap="false"}

Use E3E3, the most common genotype, as the reference. With five
genotypes this gives four comparisons per biomarker instead of ten.

``` r

reference <- MakeComparisonTable(
  data = df_Genotypes,
  group_var = "Genotype",
  variables = vars_Biomarkers,
  AddPairwise = TRUE,
  Referent = "E3E3"
)
reference
```

[TABLE]

Comparison by Genotype (values: mean (SD)). Pairwise p-values are
bonferroni-adjusted within outcome. {.table .gt_table .caption-top
style="width:100%;" quarto-bootstrap="false"}

### 5.3 Biomarkers by APOE genotype

Compare the 10 lipoproteins, amyloid beta 42, tau and phosphorylated tau
with E3E3. The heatmap shows the difference in group means divided by
the SD in E3E3. Positive values indicate higher levels than in E3E3.

``` r

vars_Lipoproteins <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
vars_Panel <- c(vars_Lipoproteins, "Ab_42", "tau", "p_tau")
```

``` r

heatmap <- MakePairwiseHeatmap(
  df_Genotypes, group_var = "Genotype", variables = vars_Panel,
  Referent = "E3E3", adjust_method = "fdr", adjust_scope = "matrix"
)
heatmap$Plot +
  ggplot2::labs(x = "APOE genotype compared with E3E3") +
  ggplot2::theme(axis.title.x = ggplot2::element_text())
```

![Signed biomarker differences from E3E3 in reference standard
deviations.](MakeComparisonTable_files/figure-html/PlotGenotypeDifferences-1.png)

### 5.4 Continuous and categorical comparisons

Add diagnosis and sex to the same panel. Check the counts first. Only
one of the eight participants with E2E4 is in the impaired group. For
each genotype comparison, the matrix uses Fisher’s exact test if any
expected count is below five. Otherwise it uses a chi-squared test.

``` r

table(df_Genotypes$Genotype, df_Genotypes$Diagnosis)
```


           Control Impaired
      E2E2       0        0
      E2E3      30        7
      E2E4       7        1
      E3E3     133       34
      E3E4      65       41
      E4E4       5        8

``` r

table(df_Genotypes$Genotype, df_Genotypes$sex)
```


           Female Male
      E2E2      0    0
      E2E3     22   15
      E2E4      4    4
      E3E3    100   67
      E3E4     70   36
      E4E4      8    5

``` r

screen <- PlotPairwiseMiningMatrix(
  data = df_Genotypes, group_var = "Genotype",
  variables = c(vars_Panel, "Diagnosis", "sex"),
  Referent = "E3E3", adjust_scope = "matrix", star_p = "adjusted"
)
patchwork::wrap_plots(
  screen$Plots$Continuous +
    ggplot2::guides(fill = ggplot2::guide_colourbar(title = "Difference\n(E3E3 SD, absolute)")),
  screen$Plots$Categorical +
    ggplot2::guides(fill = ggplot2::guide_colourbar(title = "Cramer's V")),
  ncol = 1, heights = c(3, 1)
)
```

![Absolute biomarker differences and categorical associations for four
genotypes compared with
E3E3.](MakeComparisonTable_files/figure-html/PlotGenotypeMatrix-1.png)

Read across the apolipoprotein E row. Darker cells indicate larger
differences in either direction. The lower panel shows Cramér’s V for
diagnosis and sex. Each panel has its own color scale.

The stars use Benjamini–Hochberg adjustment across all 60 comparisons.
The heatmap above uses 52 Welch tests. The mining matrix fits one linear
model per biomarker using all five genotypes, so the p-values can
differ. Check the signed estimates and sample sizes for each contrast.

``` r

screen$Results %>%
  filter(Type == "Categorical") %>%
  select(VariableLabel, Group, MinExpected, Test, AdjustedPValue)
```

    # A tibble: 8 × 5
      VariableLabel Group MinExpected Test                        AdjustedPValue
      <chr>         <chr>       <dbl> <chr>                                <dbl>
    1 Diagnosis     E2E3         7.44 Pearson chi-squared (Yates)         1
    2 Diagnosis     E2E4         1.6  Fisher exact                        1
    3 Diagnosis     E3E4        29.1  Pearson chi-squared (Yates)         0.0155
    4 Diagnosis     E4E4         3.03 Fisher exact                        0.0211
    5 Sex           E2E3        14.9  Pearson chi-squared (Yates)         1
    6 Sex           E2E4         3.25 Fisher exact                        0.890
    7 Sex           E3E4        40.0  Pearson chi-squared (Yates)         0.636
    8 Sex           E4E4         5.2  Pearson chi-squared (Yates)         1     

``` r

screen$Results %>%
  filter(Variable %in% c("Apolipoprotein_E", "Ab_42")) %>%
  select(Biomarker = VariableLabel, Genotype = Group, NGroup, NReferent,
         SignedEstimatedMeanDifference, AdjustedPValue)
```

    # A tibble: 8 × 6
      Biomarker      Genotype NGroup NReferent SignedEstimatedMeanD…¹ AdjustedPValue
      <chr>          <chr>     <dbl>     <int>                  <dbl>          <dbl>
    1 Apolipoprotei… E2E3         37       167                 0.633        0.00478
    2 Apolipoprotei… E2E4          8       167                 0.0375       1
    3 Apolipoprotei… E3E4        106       167                -0.478        0.00145
    4 Apolipoprotei… E4E4         13       167                -1.29         0.000259
    5 Amyloid beta … E2E3         26       119                 0.601        0.0252
    6 Amyloid beta … E2E4          7       119                -0.737        0.177
    7 Amyloid beta … E3E4         69       119                -0.475        0.0111
    8 Amyloid beta … E4E4         10       119                -1.36         0.000475
    # ℹ abbreviated name: ¹​SignedEstimatedMeanDifference

In this sample, mean apolipoprotein E is 0.63 standard deviations higher
in E2E3 and 0.48 standard deviations lower in E3E4 than in E3E3. Both
differences use the E3E3 standard deviation. Check `NReferent` as well.
Among the 167 participants with E3E3, all have an apolipoprotein E
measurement and 119 have an amyloid beta 42 measurement.

### 5.5 Biomarker distributions by diagnosis

These six examples were selected after inspecting the group means. Tau
and phosphorylated tau were higher in the impaired group. Amyloid beta
42 and creatine kinase-MB were lower. IL-16 and vitronectin had similar
means. Use the full panel below to see how these examples compare with
the other biomarkers. Tau and amyloid beta 42 each have 233
measurements. The other four biomarkers have 333 each.

``` r

vars_Selected <- c("tau", "p_tau", "IL_16", "Vitronectin", "Ab_42", "Creatine_Kinase_MB")
```

``` r

PlotGroupBoxplot(
  df_Revalued, group_var = "Diagnosis", variables = vars_Selected,
  Scale = TRUE, FillTitle = "Biomarker", group_label = "none"
)
```

![Six standardized biomarker distributions in control and impaired
groups.](MakeComparisonTable_files/figure-html/CompareDistributions-1.png)

Use the same six biomarkers to compare the group means. Each spoke
represents one biomarker. A point farther from the center indicates a
higher standardized mean. The boxplots also show the spread within each
group.

``` r

PlotSpiderChart(
  df_Revalued, variables = vars_Selected, group_var = "Diagnosis",
  ShowPoints = TRUE, AxisLabelSize = 10
)
```

![Mean Z-scores for the same six biomarkers in each diagnostic
group.](MakeComparisonTable_files/figure-html/CompareGroupMeans-1.png)

### 5.6 Mean Z-scores by APOE genotype

Standardize each biomarker across all participants, then calculate the
mean Z-score for each of the six APOE genotypes. Clustering puts similar
genotype profiles and similar biomarkers next to each other.

The counts next to the genotypes include everyone in the group. Each
mean uses the available measurements for that biomarker. Only two
participants have the E2E2 genotype, so either participant can have a
large effect on that row.

``` r

vars_Lipoproteins <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
vars_Heatmap <- c(
  vars_Lipoproteins, "tau", "p_tau", "CgA", "Osteopontin",
  "Ab_42", "Ferritin", "IL_16", "Cortisol"
)
df_Heatmap <- df_Revalued
df_Heatmap[vars_Heatmap] <- lapply(df_Heatmap[vars_Heatmap], function(x) as.numeric(scale(x)))
group_n <- table(df_Heatmap$Genotype)

genotype_plot <- PlotGroupHeatmap(
  df_Heatmap, group_var = "Genotype", variables = vars_Heatmap,
  codebook = SampleVariableTypes, value_label = "Mean Z-score",
  cluster_rows = TRUE, cluster_columns = TRUE
)
genotype_plot +
  ggplot2::scale_y_discrete(labels = function(x) paste0(x, " (n = ", group_n[x], ")"))
```

![Mean Z-scores for 18 biomarkers across six APOE genotypes. Rows and
columns are clustered by
similarity.](MakeComparisonTable_files/figure-html/PlotGenotypeMeans-1.png)

### 5.7 Volcano plot by diagnosis

Include all lab measures, even those with little difference between
groups. Each model uses participants with a diagnosis and a value for
that biomarker. The second factor level is compared with the first.
Here, positive effects indicate higher values in the impaired group.
Check `Group2Level` and `Group1Level` to confirm the order.

``` r

vars_Labs <- subset(SampleVariableTypes, Category == "Lab Measures")$Variable
volcano <- PlotVolcanoEffects(
  data = df_Revalued, predictor_vars = vars_Labs, outcome_var = "Diagnosis",
  outcome_type = "categorical", Format = "directional", PVar = "PValueFDR",
  LabelMode = "top_n", top_n = 4, codebook = SampleVariableTypes
)
unique(volcano$ResultsTable[c("Group2Level", "Group1Level")])
```

    # A tibble: 1 × 2
      Group2Level Group1Level
      <chr>       <chr>
    1 Impaired    Control    

``` r

volcano$RawPPlot +
  ggplot2::labs(title = NULL, x = "Impaired minus control (overall SD)",
                y = "-log10(raw p-value)", colour = "BH-adjusted p < 0.05")
```

![Impaired minus control for 127 biomarkers. Color marks BH-adjusted
significance.](MakeComparisonTable_files/figure-html/DiagnosisVolcano-1.png)

The dashed line marks raw p = 0.05. Color indicates which differences
remain significant after correcting for all 127 tests. The x-axis uses
the overall SD for each biomarker. Positive values indicate higher
levels in the impaired group.

``` r

with(volcano$ResultsTable, table(Direction, FDRSignificant, useNA = "ifany"))
```

              FDRSignificant
    Direction  FALSE TRUE
      Negative    24    6
      Positive    50   47

## 6 Two group distributions

To see how much the groups overlap, look at the distribution of amyloid
beta 42 in each group. The width of each half shows where the
measurements are concentrated.

``` r

PlotSplitViolin(df_Revalued, Var = "Ab_42", group_var = "Diagnosis")
```

![Amyloid beta 42 distributions for control and impaired
participants.](MakeComparisonTable_files/figure-html/Violin-1.png)

## 7 Agreement between measurements

For two measurements on the same participant, look at the differences
within pairs. These simulated devices have a small systematic offset.
One result is missing, leaving 79 pairs. Missing site information has no
bearing on this comparison.

``` r

set.seed(41)
# Device B reads about 2 units higher than device A.
truth <- rnorm(80, mean = 100, sd = 15)
df_Methods <- data.frame(
  DeviceA = truth + rnorm(80, sd = 3),
  DeviceB = truth + 2 + rnorm(80, sd = 3),
  Site = rep(c("East", "West", NA, "West"), 20)
)
df_Methods$DeviceB[1] <- NA
result <- PlotBlandAltman(df_Methods, "DeviceA", "DeviceB")
result$plot
```

![Device differences against pair means with a bias line and limits of
agreement.](MakeComparisonTable_files/figure-html/Agreement-1.png)

``` r

# All 79 pairs contribute, including those with missing site information.
result$Results[c("Term", "Estimate", "ConfLow", "ConfHigh", "N")]
```

    # A tibble: 3 × 5
      Term                     Estimate ConfLow ConfHigh     N
      <chr>                       <dbl>   <dbl>    <dbl> <int>
    1 Lower limit of agreement    -9.63  -11.1     -8.12    79
    2 Bias                        -2.02   -2.89    -1.16    79
    3 Upper limit of agreement     5.58    4.07     7.08    79

The two devices correlate at 0.97. Would you use them interchangeably?
Subtracting B from A gives a mean difference of −2.02 units. The limits
of agreement extend from −9.63 to 5.58. If measurements have to agree
within 5 units, even that high correlation isn’t enough.

## 8 Reproducibility

``` r

# save.image()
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
    [1] SciDataReportR_23.0.0 dplyr_1.2.1

    loaded via a namespace (and not attached):
     [1] ggstatsplot_1.1.4      tidyselect_1.2.1       sjlabelled_1.2.0
     [4] farver_2.1.2           statsExpressions_2.2.2 S7_1.0.1
     [7] fastmap_1.2.0          TH.data_1.1-5          bayestestR_0.20.0
    [10] labelled_2.16.1        digest_0.6.39          estimability_2.0.0
    [13] lifecycle_1.0.5        survival_3.8-13        magrittr_2.0.5
    [16] compiler_4.6.2         rlang_1.3.0            sass_0.5.0
    [19] tools_4.6.2            utf8_1.2.6             yaml_2.3.12
    [22] gt_1.4.0               knitr_1.53             labeling_0.4.3
    [25] xml2_1.6.0             RColorBrewer_1.1-3     multcomp_1.4-32
    [28] abind_1.4-8            withr_3.0.3            purrr_1.3.0
    [31] grid_4.6.2             datawizard_1.5.0       xtable_1.8-8
    [34] gtsummary_2.7.0        paletteer_1.7.1        ggplot2_4.0.5
    [37] emmeans_2.0.5          scales_1.4.0           MASS_7.3-66
    [40] dichromat_2.0-1        insight_1.8.0          cli_3.6.6
    [43] mvtnorm_1.5-0          rmarkdown_2.33         generics_0.1.4
    [46] otel_0.3.0             RcppParallel_6.2.2     parameters_0.32.0
    [49] stringr_1.6.0          splines_4.6.2          base64enc_0.1-6
    [52] vctrs_0.7.4            Matrix_1.7-6           sandwich_3.1-3
    [55] jsonlite_2.1.0         carData_3.0-6          car_3.1-5
    [58] litedown_1.1           patchwork_1.3.2        hms_1.1.4
    [61] rstatix_1.1.0          ggrepel_0.9.8          Formula_1.2-6
    [64] tidyr_1.3.2            BlandAltmanLeh_0.3.1   glue_1.8.1
    [67] rematch2_2.1.2         codetools_0.2-20       stringi_1.8.9
    [70] gtable_0.3.6           tibble_3.3.1           pillar_1.11.1
    [73] htmltools_0.5.9        R6_2.6.1               evaluate_1.0.5
    [76] lattice_0.23-1         markdown_2.1           haven_2.6.1
    [79] backports_1.5.1        cards_0.9.0            broom_1.0.13
    [82] snakecase_0.11.1       rstantools_2.7.1       Rcpp_1.1.2
    [85] coda_0.19-4.1          xfun_0.64              fs_2.1.0
    [88] zoo_1.9-1              forcats_1.0.1          pkgconfig_2.0.3       
