# Estimate PEER factors

Fits the optional PMBio peer R package to centered numeric measurements.
Use
[`PEER_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PEER_Project.md)
for approximate scoring of new observations. ProjectionAgreement
compares fitted and approximate scores on the training rows. Factor
relevance is inverse ARD precision, not percent variance explained.

## Usage

``` r
PEER_CreateObject(
  data,
  variables = NULL,
  numFactors = NULL,
  covariates = NULL,
  Relabel = TRUE,
  scale = TRUE,
  MissingDataStrategy = c("complete_cases", "stop"),
  ReturnCombinedData = TRUE,
  VarsToReduce = lifecycle::deprecated()
)
```

## Arguments

- data:

  Wide data frame. Input order is retained.

- variables:

  Distinct numeric measurement column names. Ordered factors selected
  here use level ranks (1, 2, 3, ...).

- numFactors:

  Number of hidden factors requested for fitting.

- covariates:

  Optional numeric adjustment columns. Dummy-code factors first.

- Relabel:

  Use variable labels in plots when available.

- scale:

  Standardize measurements using training standard deviations.

- MissingDataStrategy:

  Exclude incomplete rows or stop. Only measurements and explicit
  adjustment columns determine eligibility.

- ReturnCombinedData:

  If TRUE, append scores to the original data in input order. Excluded
  rows retain NA scores. Existing columns are preserved. New names
  receive suffixes such as `_2` on conflict. See `ScoreNames` for the
  final names. FALSE leaves `CombinedData` NULL and keeps the scores and
  fitted model.

- VarsToReduce:

  Deprecated. Use `variables`.

## Value

A list with Scores, CombinedData, VarsUsed, Preprocessing, and Mode.
Training adds LoadingTable, FactorTable, ProjectionAgreement, Model,
p_relevance, Lollipop, and p_convergence. No external pointer is
required.

## References

The `peer` package estimates the hidden factors.

Stegle O, Piipari M, Parts L (2011). peer: PEER is a collection of
Bayesian approaches to infer hidden determinants and their effects from
gene expression profiles using factor analysis methods. R package
version 1.0.

Stegle O, Parts L, Piipari M, Winn J, Durbin R (2012). Using
probabilistic estimation of expression residuals (PEER) to obtain
increased power and interpretability of gene expression analyses. Nature
Protocols, 7, 500-507.
[doi:10.1038/nprot.2011.457](https://doi.org/10.1038/nprot.2011.457)

<https://github.com/PMBio/peer/wiki/Tutorial>

## See also

[`PEER_Project()`](https://rdastgh1.github.io/SciDataReportR/reference/PEER_Project.md),
[`PlotEmbedding()`](https://rdastgh1.github.io/SciDataReportR/reference/PlotEmbedding.md)

## Examples

``` r
# \donttest{
data(SimulatedPhenotypeData)
df_Training <- subset(SimulatedPhenotypeData, Cohort == "Training")
vars_Panel <- paste0("Var", 1:6)
fit <- PEER_CreateObject(df_Training, variables = vars_Panel, numFactors = 2)
head(fit$Scores)
#>        PEER1     PEER2
#> 1  0.1946499 1.8102453
#> 2 -0.1504340 1.7369730
#> 3 -0.1923901 0.9029799
#> 4  0.1143042 1.3111520
#> 5 -0.1633204 1.0152267
#> 6  0.1624193 1.0628923
fit$LoadingTable
#>      Variable Label      PEER1     PEER2
#> Var1     Var1  Var1 -0.6628849 0.6523160
#> Var2     Var2  Var2 -0.6723606 0.6461014
#> Var3     Var3  Var3 -0.6568069 0.6563951
#> Var4     Var4  Var4  0.6599357 0.6545498
#> Var5     Var5  Var5  0.6652182 0.6497132
#> Var6     Var6  Var6  0.6788279 0.6393282
# }
```
