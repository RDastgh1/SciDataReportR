# Longitudinal analysis

A participant comes in late for a follow-up and misses the next blood
draw. Did the measurement change between scheduled visits? How quickly
did it change? The first question needs the visit number. The second
needs the actual collection dates. Keep both.

``` r

library(SciDataReportR)
library(dplyr)
```

## Repeated measurements

Each row is one visit. The example includes pulse, a biomarker
measurement and whether the participant reported fatigue. The seed
ensures the same interval is flagged each time.

Code

``` r

set.seed(2024)
df_Visits <- expand.grid(ID = 1:30, Visit = 0:3)
n <- nrow(df_Visits)
baseline <- rnorm(30, 72, 6)
trend <- rnorm(30, 0, 1.5)
df_Visits <- df_Visits %>%
  mutate(
    Day = 90 * Visit + ifelse(Visit == 0, 0, sample(-18:18, n, replace = TRUE)),
    VisitDate = as.Date("2024-01-01") + 2 * ID + Day,
    Pulse = round(baseline[ID] + trend[ID] * Visit + rnorm(n, sd = 3)),
    Ferritin = round(exp(4 + rnorm(30, sd = 0.25)[ID] + rnorm(n, sd = 0.1))),
    Fatigue = as.integer(rnorm(30)[ID] + rnorm(n) > 0.5),
    Symptoms = factor(Fatigue, labels = c("No fatigue", "Fatigue"))
  ) %>%
  filter(!(Visit == 2 & ID %% 7 == 0))
df_Visits$Ferritin[df_Visits$ID == 5 & df_Visits$Visit == 1] <- 450
df_Visits$Ferritin[df_Visits$ID == 8 & df_Visits$Visit == 2] <- NA
df_Visits$Pulse[df_Visits$ID == 10 & df_Visits$Visit == 2] <- 108
df_Visits$Pulse[df_Visits$ID == 18 & df_Visits$Visit == 3] <- 48
attr(df_Visits$Day, "label") <- "Days since baseline"
attr(df_Visits$Pulse, "label") <- "Resting pulse (beats/min)"
attr(df_Visits$Ferritin, "label") <- "Ferritin (ng/mL)"
```

> **Note**
>
> The data are simulated. The scheduled visits are baseline and months
> 3, 6 and 9. There is no external codebook.

``` r

df_Visits %>% filter(ID %in% c(7, 8)) %>% arrange(ID, Visit)
```

      ID Visit Day  VisitDate Pulse Ferritin Fatigue   Symptoms
    1  7     0   0 2024-01-15    74       85       0 No fatigue
    2  7     1  92 2024-04-16    80       68       0 No fatigue
    3  7     3 261 2024-10-02    78       70       1    Fatigue
    4  8     0   0 2024-01-17    69       47       1    Fatigue
    5  8     1  89 2024-04-15    72       58       1    Fatigue
    6  8     2 186 2024-07-21    70       NA       1    Fatigue
    7  8     3 270 2024-10-13    64       40       1    Fatigue

Participant 7 missed the six-month visit. Participant 8 attended, but
the ferritin result is missing. Use the visit records for the schedule
and the measured values for the trajectories.

## Visit dates and sampling schedule

``` r

PlotTimeDistribution(df_Visits, DateVariable = "VisitDate")
```

![Distribution of actual visit dates across the four scheduled
visits.](longitudinal-analysis_files/figure-html/VisitDates-1.png)

``` r

schedule <- PlotSamplingSchedule(df_Visits, "ID", "Day")
schedule$sampling
```

![Days from baseline for each participant. Four participants missed the
six-month
visit.](longitudinal-analysis_files/figure-html/Schedule-1.png)

## Individual trajectories

``` r

PlotFeatureTrajectories(df_Visits, "Pulse", "ID", "Day")
```

![Individual pulse measurements plotted against elapsed days, including
a rise at month six and a drop at month
nine.](longitudinal-analysis_files/figure-html/Trajectories-1.png)

## Review an unusual change

Use elapsed days to compare changes over intervals of different lengths.
A jump over a few days can be more unusual than the same change over
several months. Check the dates and both results before excluding a
value.

``` r

longitudinal <- Anomaly_DetectLongitudinal(
  df_Visits, "Ferritin", "ID", "Day", methods = "change"
)
df_Flagged <- subset(longitudinal$Results, Flag & Method == "change")
df_Flagged[c("ID", "Day", "Score")]
```

    # A tibble: 2 × 3
         ID   Day Score
      <int> <dbl> <dbl>
    1     5   102  54.5
    2     5   190  54.5

``` r

plots <- Anomaly_PlotTrajectories(
  longitudinal, participants = 5, variables = "Ferritin",
  top_n = length(unique(df_Flagged$.Row))
)
plots[[1]]
```

![Ferritin measurements for participant 5 with the unusually high result
at the first
follow-up.](longitudinal-analysis_files/figure-html/ReviewChanges-1.png)

Participant 5 has a ferritin value of 450 at the first follow-up. The
change between days 102 and 190 flags both measurements. The flag
identifies an interval for review. It cannot identify which measurement,
if either, is incorrect.

## Reliable change in resting pulse

Use visit number to compare each follow-up with baseline. The reliable
change index (RCI) compares each participant’s pulse with the value
predicted from their baseline measurement. Fit a separate model for each
follow-up using the first 24 participants.

``` r

rci <- RCI_CreateObject(
  data = subset(df_Visits, ID <= 24), variables = "Pulse", DataFormat = "long",
  id_var = "ID", VisitColumn = "Visit", BaselineVisit = 0
)
rci$Plots$Spaghetti$Pulse
```

![Pulse trajectories for the reference participants, with reliable
increases and decreases
highlighted.](longitudinal-analysis_files/figure-html/FitChange-1.png)

Use those models to assess the six remaining participants. Check the
number of observed pairs at each follow-up before interpreting the
counts.

``` r

projected <- RCI_Project(subset(df_Visits, ID > 24), object = rci, id_var = "ID")
table(projected$RCIValues$Classification)
```


     Reliable Decline            Stable Reliable Increase
                    1                16                 0 

## Fatigue over time

The first plot uses elapsed time. Each segment carries the last recorded
state forward to the next visit. The exact date symptoms changed is
unknown.

``` r

PlotTimeSwimmer(df_Visits, id_var = "ID", time_var = "Day",
  State = "Symptoms", Format = "state_path", sort_by = "duration", time_unit = "days")
```

![Fatigue status over time for each participant, ordered by length of
follow-up.](longitudinal-analysis_files/figure-html/Swimmer-1.png)

Align the same records by scheduled visit to see who changed between
consecutive observations. A gap can span more than one scheduled visit.

``` r

PlotSwimmerTransitions(df_Visits, id_var = ID, time_var = Visit,
  status_var = Fatigue, order_participants_by = "first_transition")
```

![Visits aligned by visit number with transitions between fatigue
present and
absent.](longitudinal-analysis_files/figure-html/TransitionPlot-1.png)

``` r

transitions <- SummarizeTransitions(df_Visits, id_var = ID, time_var = Visit,
  status_var = Fatigue)
transitions$condition_summary
```

    # A tibble: 1 × 6
      n_participants n_ever_positive n_developed_condition n_resolved_condition
               <int>           <int>                 <int>                <int>
    1             30              21                    16                   13
    # ℹ 2 more variables: n_sustained_after_development <int>,
    #   n_sustained_after_resolution <int>

``` r

transitions$Plots$ConditionCascade
```

![Participant counts for fatigue at baseline, onset and resolution
during
follow-up.](longitudinal-analysis_files/figure-html/CountTransitions-1.png)

## Optional interpolation

To display pulse at a common time point, estimate the value at day 135
between two observed visits. Leave the estimate missing if those visits
are more than 130 days apart. The earlier analyses use observed data
only.

``` r

result <- InterpolateLongitudinalData(
  df_Visits, id_var = "ID", time_var = "Day", variables = "Pulse",
  target_times = 135, time_unit = "days", method = "linear", max_gap = 130,
  plot_variables = "Pulse", plot_participants = "1"
)
result$Plots$Trajectories[[1]]
```

![Observed resting pulse and a linear interpolation at day 135 for
participant
1.](longitudinal-analysis_files/figure-html/Interpolation-1.png)

## Reproducibility

Code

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
    [1] dplyr_1.2.1           SciDataReportR_23.0.0

    loaded via a namespace (and not attached):
      [1] ggstatsplot_1.1.4      tidyselect_1.2.1       sjlabelled_1.2.0
      [4] farver_2.1.2           statsExpressions_2.2.2 S7_1.0.1
      [7] fastmap_1.2.0          TH.data_1.1-5          bayestestR_0.20.0
     [10] labelled_2.16.1        digest_0.6.39          estimability_2.0.0
     [13] timechange_0.4.0       lifecycle_1.0.5        cluster_2.1.8.3
     [16] survival_3.8-13        magrittr_2.0.5         dbscan_1.3.1
     [19] compiler_4.6.2         rlang_1.3.0            tools_4.6.2
     [22] yaml_2.3.12            rrcov_1.7-7            knitr_1.53
     [25] labeling_0.4.3         plyr_1.8.9             RColorBrewer_1.1-3
     [28] multcomp_1.4-32        abind_1.4-8            withr_3.0.3
     [31] purrr_1.3.0            pcaPP_2.0-7            stats4_4.6.2
     [34] grid_4.6.2             datawizard_1.5.0       xtable_1.8-8
     [37] gtsummary_2.7.0        paletteer_1.7.1        ggplot2_4.0.5
     [40] emmeans_2.0.5          scales_1.4.0           MASS_7.3-66
     [43] dichromat_2.0-1        insight_1.8.0          cli_3.6.6
     [46] mvtnorm_1.5-0          rmarkdown_2.33         generics_0.1.4
     [49] otel_0.3.0             RcppParallel_6.2.2     robustbase_0.99-7
     [52] reshape2_1.4.5         parameters_0.32.0      stringr_1.6.0
     [55] splines_4.6.2          parallel_4.6.2         matrixStats_1.6.0
     [58] vctrs_0.7.4            Matrix_1.7-6           sandwich_3.1-3
     [61] jsonlite_2.1.0         carData_3.0-6          car_3.1-5
     [64] hms_1.1.4              svd_0.5.8              rstatix_1.1.0
     [67] cellWise_2.5.7         Formula_1.2-6          ggdist_3.3.3
     [70] tidyr_1.3.2            glue_1.8.1             outliertree_1.10.0-2
     [73] DEoptimR_1.2-2         rematch2_2.1.2         codetools_0.2-20
     [76] distributional_0.9.0   stringi_1.8.9          shape_1.4.6.1
     [79] lubridate_1.9.5        gtable_0.3.6           quadprog_1.5-8
     [82] tibble_3.3.1           pillar_1.11.1          htmltools_0.5.9
     [85] R6_2.6.1               evaluate_1.0.5         isotree_0.6.1-5
     [88] lattice_0.23-1         haven_2.6.1            backports_1.5.1
     [91] RhpcBLASctl_0.23-42    broom_1.0.13           snakecase_0.11.1
     [94] rstantools_2.7.1       Rcpp_1.1.2             nlme_3.1-173
     [97] gridExtra_2.3.1        coda_0.19-4.1          xfun_0.64
    [100] zoo_1.9-1              forcats_1.0.1          pkgconfig_2.0.3       
