# Apply a normative T-score model to new data

Calculate predicted scores, z-scores and T-scores using the model and
transformations saved by
[`NormativeTScore_CreateModel()`](https://rdastgh1.github.io/SciDataReportR/reference/NormativeTScore_CreateModel.md).

## Usage

``` r
NormativeTScore_Apply(
  data,
  normative_obj,
  score_prefix = "Norm",
  df = lifecycle::deprecated()
)
```

## Arguments

- data:

  A data frame containing the test variable, count variable, and all
  predictors required by the normative model.

- normative_obj:

  A list returned by
  [`NormativeTScore_CreateModel()`](https://rdastgh1.github.io/SciDataReportR/reference/NormativeTScore_CreateModel.md).

- score_prefix:

  A character string prefix used when naming output columns. Defaults to
  `"Norm"`.

- df:

  **Deprecated** (since 19.15.0). Use `data` instead.

## Value

A tibble containing the original data plus scored columns, each named
using the `score_prefix` string as a prefix:

- `{score_prefix}Raw`:

  The raw input score.

- `{score_prefix}Scaled`:

  The transformed analysis-scale score.

- `{score_prefix}Predicted`:

  The predicted score from the normative model.

- `{score_prefix}Z`:

  The z-score.

- `{score_prefix}T`:

  The T-score.

Existing columns are preserved. Use `attr(result, "ScoreNames")` for the
generated names and `attr(result, "Diagnostics")` to identify
extrapolation, missing predictors or categories absent from the
reference sample. `attr(result, "Diagnostics")` also distinguishes
missing measurements from invalid transformations. `Scored` indicates
whether the T-score is finite. Predictions outside a numeric reference
range are retained. Unseen categories receive missing predictions and
scores.

## Details

The z-score is the observed minus predicted score on the model scale,
divided by the residual SD in the reference sample. The T-score is
`50 + 10 * z`. A T-score of 40 is one residual SD below the predicted
score.

In the Trail Making A example, the model adjusts for age, education, sex
and visit number. With `reverse_score = TRUE`, longer completion times
correspond to lower T-scores.

## See also

[`NormativeTScore_CreateModel()`](https://rdastgh1.github.io/SciDataReportR/reference/NormativeTScore_CreateModel.md),
[`ZScore_CreateObject()`](https://rdastgh1.github.io/SciDataReportR/reference/ZScore_CreateObject.md)

## Examples

``` r
# A reference group and a clinical group tested on Trail Making A
set.seed(206)
n_reference <- 220
n_clinical <- 80

df_All <- tibble::tibble(
  Group = c(rep("Reference", n_reference), rep("Clinical", n_clinical)),
  Age = round(c(
    stats::rnorm(n_reference, 52, 12),
    stats::rnorm(n_clinical, 58, 12)
  )),
  Education = factor(sample(
    c("HighSchool", "College", "Graduate"), n_reference + n_clinical,
    replace = TRUE
  )),
  Sex = factor(sample(c("F", "M"), n_reference + n_clinical, replace = TRUE)),
  Visit = sample(1:3, n_reference + n_clinical, replace = TRUE)
)
df_All$TrailsA <- round(1000 * exp(stats::rnorm(
  nrow(df_All),
  mean = log(28) + 0.011 * (df_All$Age - 52) - 0.05 * (df_All$Visit - 1) +
    ifelse(df_All$Group == "Clinical", 0.35, 0),
  sd = 0.22
)))

# Fit the norms on the reference group only
norm_obj <- NormativeTScore_CreateModel(
  data = df_All,
  test_var = "TrailsA",
  count_var = "Visit",
  covariates = c("Age", "Education", "Sex"),
  reference_var = "Group",
  reference_value = "Reference",
  include_practice_effect = TRUE,
  reverse_score = TRUE,
  convert_seconds = TRUE,
  log_transform = TRUE,
  return_plots = FALSE
)

# Apply the reference model to both groups
df_Scored <- NormativeTScore_Apply(
  data = df_All,
  normative_obj = norm_obj
)

# Completion times by group
attr(df_Scored$NormRaw, "label") <- "Trail Making A completion time (ms)"
PlotContinuousDistributions(
  df_Scored, variables = "NormRaw", Fill = "Group", ncol = 1
)
#> Registered S3 methods overwritten by 'ggpp':
#>   method                  from   
#>   heightDetails.titleGrob ggplot2
#>   widthDetails.titleGrob  ggplot2


# T-scores by group

attr(df_Scored$NormT, "label") <- "Demographically adjusted Trail Making A T-score"
PlotContinuousDistributions(
  df_Scored, variables = "NormT", Fill = "Group", ncol = 1
)

```
