# Survival analysis

How many participants were alive at one year? Counting the number of
deaths in each group sounds reasonable until you look at follow-up. Some
participants were last seen well before a year. Their status at one year
is unknown.

``` r

library(SciDataReportR)
library(dplyr)
knitr::opts_chunk$set(eval = requireNamespace("survival", quietly = TRUE))
```

``` r

df_Lung <- survival::lung
table(df_Lung$status, useNA = "always")
```

    ## 
    ##    1    2 <NA> 
    ##   63  165    0

The North Central Cancer Treatment Group lung cancer data come with
Terry Therneau’s [survival
package](https://cran.r-project.org/package=survival). Each row
represents one participant. Follow-up is in days. In this dataset a
status of 1 means censored and 2 means death. Check those codes before
creating the event indicator. A censored participant contributes
follow-up through the last day their status was known.

``` r

df_Lung <- df_Lung %>%
  mutate(
    event = status == 2,
    sex = factor(sex, levels = c(1, 2), labels = c("Male", "Female"))
  )
attr(df_Lung$time, "label") <- "Follow-up (days)"
attr(df_Lung$sex, "label") <- "Sex"
attr(df_Lung$event, "label") <- "Death"
df_Lung %>% count(sex, event)
```

    ##      sex event   n
    ## 1   Male FALSE  26
    ## 2   Male  TRUE 112
    ## 3 Female FALSE  37
    ## 4 Female  TRUE  53

## Survival by group

Use Kaplan-Meier to estimate survival over time. Leave out `group_var`
for a single curve. Here the question is whether survival differs by
sex, so include both groups and request the log-rank test.

``` r

km <- Survival_Analyze(
  data = df_Lung,
  time_var = "time",
  event_vars = "event",
  method = "kaplan_meier",
  group_var = "sex",
  log_rank = TRUE
)
km$FormattedTable
```

[TABLE]

``` r

p_Survival <- Survival_Plot(km, show_log_rank = TRUE)
p_Survival
```

![](survival-analysis_files/figure-html/SurvivalCurves-1.png)

Follow the 50% line across the plot. Estimated median survival was 270
days for men and 426 days for women. A plus sign marks censoring. The
shaded areas are pointwise 95% confidence intervals. The log-rank test
compares the curves over follow-up. Its p-value does not tell you how
far apart the groups were at one year.

For a collaborator who wants to explore the curves, use the same fit and
pass the plot to Plotly. Hide the confidence bands to make it easier to
follow an individual curve.

``` r

p_Curves <- Survival_Plot(km, conf_int = FALSE)
plotly::ggplotly(p_Curves)
```

## Survival at one year

Each row of `km$Results` gives the estimate just after an observed time
and the number at risk just before it. The curve stays flat until the
next event. Both groups have follow-up beyond day 365, so the last
estimate on or before that day gives the one-year estimate.

``` r

km$Results %>%
  group_by(Group) %>%
  filter(Time <= 365) %>%
  slice_tail(n = 1) %>%
  select(Group, Time, Estimate, ConfLow, ConfHigh)
```

    ## # A tibble: 2 × 5
    ## # Groups:   Group [2]
    ##   Group   Time Estimate ConfLow ConfHigh
    ##   <fct>  <dbl>    <dbl>   <dbl>    <dbl>
    ## 1 Male     364    0.336   0.261    0.433
    ## 2 Female   364    0.526   0.421    0.658

Estimated one-year survival was about 34% for men and 53% for women.
Look at the number still at risk before interpreting a large drop near
the end of either curve. A single event can make a big difference late
in follow-up.

``` r

km$Results %>%
  group_by(Group) %>%
  slice_tail(n = 3) %>%
  select(Group, Time, AtRisk, Events, Censored, Estimate)
```

    ## # A tibble: 6 × 6
    ## # Groups:   Group [2]
    ##   Group   Time AtRisk Events Censored Estimate
    ##   <fct>  <dbl>  <dbl>  <dbl>    <dbl>    <dbl>
    ## 1 Male     883      3      1        0   0.0357
    ## 2 Male    1010      2      0        1   0.0357
    ## 3 Male    1022      1      0        1   0.0357
    ## 4 Female   765      3      1        0   0.0832
    ## 5 Female   821      2      0        1   0.0832
    ## 6 Female   965      1      0        1   0.0832

## How does the comparison change after adjusting for age?

[`Survival_Analyze()`](https://rdastgh1.github.io/SciDataReportR/reference/Survival_Analyze.md)
fits one Cox model per predictor and event. Put age in `covariates` to
adjust the comparison by sex. Putting both age and sex in
`predictor_vars` would fit two separate models.

``` r

cox <- Survival_Analyze(
  data = df_Lung,
  time_var = "time",
  event_vars = "event",
  method = "cox",
  predictor_vars = "sex",
  covariates = "age"
)
cox$FormattedTable
```

[TABLE]

``` r

Survival_Plot(cox)
```

![](survival-analysis_files/figure-html/AgeAdjustedCox-1.png)

``` r

cox$Results %>% select(N, Events, Estimate, ConfLow, ConfHigh, PH_PValue)
```

    ## # A tibble: 1 × 6
    ##       N Events Estimate ConfLow ConfHigh PH_PValue
    ##   <int>  <int>    <dbl>   <dbl>    <dbl>     <dbl>
    ## 1   228    165    0.599   0.431    0.831     0.250

Among participants of the same age still alive at a given time, the
estimated hazard of death for women was about 40% lower than for men (HR
0.60, 95% CI 0.43 to 0.83). This is a relative hazard over follow-up.
The one-year survival probabilities answer a different question.

The Cox model assumes that the hazard ratio is constant over time.
`PH_PValue` gives the global proportional hazards test for the model. If
the curves cross or the estimated effect appears to change over time,
inspect the fitted model before summarizing that association with a
single hazard ratio. Use `return_models = TRUE` to keep the fits.

## Reproducibility

    ## R version 4.6.2 (2026-10-29)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] dplyr_1.2.1           SciDataReportR_23.0.0
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] ggstatsplot_1.1.4      tidyselect_1.2.1       sjlabelled_1.2.0      
    ##  [4] farver_2.1.2           statsExpressions_2.2.2 S7_1.0.1              
    ##  [7] fastmap_1.2.0          TH.data_1.1-5          bayestestR_0.20.0     
    ## [10] labelled_2.16.1        digest_0.6.39          estimability_2.0.0    
    ## [13] lifecycle_1.0.5        survival_3.8-13        magrittr_2.0.5        
    ## [16] compiler_4.6.2         rlang_1.3.0            sass_0.5.0            
    ## [19] tools_4.6.2            utf8_1.2.6             yaml_2.3.12           
    ## [22] gt_1.4.0               knitr_1.53             labeling_0.4.3        
    ## [25] htmlwidgets_1.6.4      xml2_1.6.0             RColorBrewer_1.1-3    
    ## [28] multcomp_1.4-32        abind_1.4-8            withr_3.0.3           
    ## [31] purrr_1.3.0            desc_1.4.3             grid_4.6.2            
    ## [34] datawizard_1.5.0       xtable_1.8-8           gtsummary_2.7.0       
    ## [37] paletteer_1.7.1        ggplot2_4.0.5          emmeans_2.0.5         
    ## [40] scales_1.4.0           MASS_7.3-66            dichromat_2.0-1       
    ## [43] insight_1.8.0          cli_3.6.6              mvtnorm_1.5-0         
    ## [46] rmarkdown_2.33         ragg_1.6.0             generics_0.1.4        
    ## [49] otel_0.3.0             RcppParallel_6.2.2     parameters_0.32.0     
    ## [52] cachem_1.1.0           splines_4.6.2          vctrs_0.7.4           
    ## [55] Matrix_1.7-6           sandwich_3.1-3         jsonlite_2.1.0        
    ## [58] carData_3.0-6          car_3.1-5              hms_1.1.4             
    ## [61] rstatix_1.1.0          Formula_1.2-6          systemfonts_1.3.6     
    ## [64] tidyr_1.3.2            jquerylib_0.1.4        glue_1.8.1            
    ## [67] rematch2_2.1.2         pkgdown_2.2.1          codetools_0.2-20      
    ## [70] gtable_0.3.6           tibble_3.3.1           pillar_1.11.1         
    ## [73] htmltools_0.5.9        R6_2.6.1               textshaping_1.1.0     
    ## [76] evaluate_1.0.5         lattice_0.23-1         haven_2.6.1           
    ## [79] backports_1.5.1        broom_1.0.13           snakecase_0.11.1      
    ## [82] bslib_0.12.0           rstantools_2.7.1       coda_0.19-4.1         
    ## [85] xfun_0.64              fs_2.1.0               zoo_1.9-1             
    ## [88] forcats_1.0.1          pkgconfig_2.0.3
