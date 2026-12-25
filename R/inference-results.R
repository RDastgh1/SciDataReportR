#' Reading Results and Metadata
#'
#' This help topic describes the fields shared by several functions.
#' Use `x$Results` for estimates and tests and `x$Metadata` for model settings,
#' reference levels and adjustment methods. Plots and tables retain their
#' usual print methods.
#'
#' @param Pthresh Significance threshold, default `0.05`. An explicitly supplied
#'   value takes precedence over a legacy significance threshold argument.
#' @param PVar P-values used to determine significance. Use `"PValue"` for
#'   raw p-values or `"PValueFDR"` for Benjamini-Hochberg (BH) adjusted p-values.
#'
#' @section Diagnostics:
#' Use `x$Diagnostics` to inspect one analysis. For a comparison the rows are
#' groups and outcomes, for a regression they describe models, and for a
#' score object they count the rows scored for each variable. The table
#' keeps its original columns. Use `x$Diagnostics$Coverage` for a plain table.
#' `x$Diagnostics$Overview` reports input rows, participants when known, and
#' the number of rows excluded from all outcomes. A participant can contribute
#' to one outcome and have another outcome missing. Do not sum exclusions
#' across outcomes. `x$Diagnostics$ExcludedRows` gives the original positions.
#'
#' Use `$Tests`, `$Adjustment`, `$Failures` and `$ModelWarnings` on the
#' diagnostics table for the available model details. These describe the
#' original fit. A missing field means the analysis did not record it.
#' For [NormativeTScore_Apply()] use `attr(x, "Diagnostics")` on the returned
#' data frame. For [MakeComparisonTable()], `diagnostics = FALSE` skips the table.
#'
#' @section Significance thresholds:
#' An explicit `Pthresh` overrides `Alpha`, `FDRAlpha`, `label_q` or
#' `adjusted_significance_threshold`. For pairwise plots, see the individual
#' function for the interaction between `star_p` and `PVar`.
#'
#' @section Results:
#' Standard columns are `Outcome`, `Predictor`, `OutcomeLabel`, `PredictorLabel`,
#' `Group`, `Term`, `Estimate`, `ConfLow`, `ConfHigh`, `PValue`, `PValueFDR`, and
#' `N`. Labels come from the supplied codebook or attached variable labels.
#' Additional columns include `TermLabel`, `EffectType`, `ReferenceValue`,
#' `Significant`, `Status`, and `Reason`, plus function-specific statistics.
#' Unsupported quantities are typed missing values, not fabricated estimates.
#' Diagnostic likelihood ratios retain legitimate zero and infinite estimates.
#' Failed requested relationships remain visible with unavailable estimates and
#' a reason. Empty requests return the same column schema with zero rows.
#'
#' A legacy unadjusted correlation fallback is unavailable as an adjusted
#' estimate: `FallbackEstimate` and `FallbackPValue` retain that alternative,
#' while legacy matrices and plots remain accessible and the failed adjustment
#' is recorded explicitly.
#' @section Metadata:
#' `Function`, `PackageVersion`, `Call`, and `Arguments` identify the resolved
#' analysis. `FormulaTemplate`, `Models`, `ReferenceLevels`, and `Standardization`
#' describe formulas, engines, reference/comparison levels, and actual scaling
#' values. `FDRFamily` describes correction membership in words. `ModelCounts`
#' counts primary analyses independently of coefficient rows; auxiliary fits are
#' recorded separately. `Failed` identifies unavailable requests and their
#' reasons. Existing metadata fields are preserved.
#'
#' @section Compatibility:
#' Standardization and statistical methods retain their existing interpretation.
#' Legacy reporting columns keep their original scales and names. Canonical
#' estimates and confidence limits use the same scale, with reference value one
#' for ratios and zero for signed differences. `PlotForestFromTable(x$Results)`
#' can display supported interval estimates. Missing intervals do not imply a
#' precise estimate. FDR calculation remains available independently of the
#' default raw-p significance decision.
#'
#' @examples
#' comparison <- MakeComparisonTable(iris, "Species", "Sepal.Length")
#' comparison$Diagnostics$Overview
#' comparison$Diagnostics$Coverage
#'
#' set.seed(42)
#' df_Example <- data.frame(outcome = rnorm(40), predictor = rnorm(40))
#' analysis <- MakeUnivariateRegressionTable(df_Example, "outcome", "predictor")
#' analysis$Results
#' analysis$Metadata$Models
#'
#' @name inference-results
#' @seealso [ApplyFDRCorrection()],
#'   [MakeComparisonTable()]
NULL
