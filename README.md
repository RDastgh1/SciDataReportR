
<!-- README.md is generated from README.Rmd. Please edit that file -->

# SciDataReportR <img src="man/figures/logo.png" align="right" height="88"/>

<!-- badges: start -->

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19617868.svg)](https://doi.org/10.5281/zenodo.19617868)
[![R-CMD-check](https://github.com/RDastgh1/SciDataReportR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/RDastgh1/SciDataReportR/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/RDastgh1/SciDataReportR/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/RDastgh1/SciDataReportR/actions/workflows/pkgdown.yaml)
[![Lifecycle:
maturing](https://img.shields.io/badge/lifecycle-maturing-blue.svg)](https://lifecycle.r-lib.org/articles/stages.html)
[![License:
MIT](https://img.shields.io/badge/license-MIT-green.svg)](https://github.com/RDastgh1/SciDataReportR/blob/master/LICENSE.md)
[![GitHub
release](https://img.shields.io/github/v/release/RDastgh1/SciDataReportR)](https://github.com/RDastgh1/SciDataReportR/releases)
[![GitHub
issues](https://img.shields.io/github/issues/RDastgh1/SciDataReportR)](https://github.com/RDastgh1/SciDataReportR/issues)
<!-- badges: end -->

Does amyloid beta 42 differ by diagnosis? Does the difference persist
after accounting for age? Which other biomarkers show a similar pattern?

SciDataReportR uses one codebook to recode the data, select groups of
variables and label the tables and figures in a clinical report. The
[Getting started
vignette](https://rdastgh1.github.io/SciDataReportR/articles/getting-started.html)
follows 333 participants from a missing data check through interactive
profiles of 127 biomarkers. It also shows how to interpret PCA loadings
by biomarker group and use the component scores in the next analysis.

## Installation

Install SciDataReportR from
[GitHub](https://github.com/RDastgh1/SciDataReportR).

``` r
install.packages("remotes")
remotes::install_github("RDastgh1/SciDataReportR")
```

To run the Getting started article, including the Excel codebook,
interactive figures, PCA and UMAP, also install these packages.

``` r
install.packages(c(
  "here", "readxl", "openxlsx", "gt", "plotly", "emmeans",
  "ggrain", "ggrepel", "psych", "uwot", "codebook", "Hmisc", "xtable", "sandwich"
))
```

## Compare biomarkers by diagnosis

Select the five proteins flagged in the sample codebook. Changing that
flag updates the panel everywhere `vars_Panel` is used.

``` r
library(SciDataReportR)
library(dplyr)
data(SampleData)
data(SampleVariableTypes)

df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
vars_Panel <- SampleVariableTypes %>%
  filter(Subcategory == "Protein", Include == 1) %>%
  pull(Variable)

MakeComparisonTable(
  data = df_All, group_var = "Diagnosis",
  variables = vars_Panel, AddEffectSize = TRUE
) %>%
  gtsummary::as_gt()
```

Mean amyloid beta 42 was 12.80 in controls and 11.27 in the impaired
group. Add `covariates = "age"` to compare the groups at the same age.
The table still shows the observed means. The adjusted model uses 226 of
the 233 participants with an amyloid beta 42 measurement.

`MakeComparisonTable()` wraps Daniel Sjoberg and colleagues’
[gtsummary](https://www.danieldsjoberg.com/gtsummary/) package. It
selects tests from the variable types, number of groups and covariates.
For an unadjusted rank comparison, set `Parametric = FALSE`. The
[comparison
vignette](https://rdastgh1.github.io/SciDataReportR/articles/MakeComparisonTable.html#test-selection)
shows which test and effect size to interpret.

## Explore the package

- [Browse the visualization
  gallery](https://rdastgh1.github.io/SciDataReportR/#visualization-gallery)
- [Find a worked
  example](https://rdastgh1.github.io/SciDataReportR/articles/)
- [Look up a
  function](https://rdastgh1.github.io/SciDataReportR/reference/)
- [Update an older
  analysis](https://rdastgh1.github.io/SciDataReportR/articles/argument-renaming.html)

## Citation, License, and Contributing

SciDataReportR is released under the [MIT license](LICENSE.md). Please
cite the package when using it in scientific reports, presentations, or
manuscripts:

> Dastgheyb R. *SciDataReportR: Workflow Infrastructure for Reproducible
> Scientific Data Reporting*. <https://doi.org/10.5281/zenodo.19617868>.

This DOI identifies the package across releases. For reproducibility,
also report the version used. To obtain a formatted citation and BibTeX
for your installed version, run:

``` r
citation("SciDataReportR")
```

For example, the archive DOI for version 19.2.0 is
[10.5281/zenodo.20512885](https://doi.org/10.5281/zenodo.20512885). Use
a version-specific DOI only when citing that release.

Contributions, bug reports, and workflow ideas are welcome through
[GitHub issues](https://github.com/RDastgh1/SciDataReportR/issues).
