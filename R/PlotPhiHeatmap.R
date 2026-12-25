#' Plot Phi Correlations Between Binary Variables
#'
#' Computes pairwise phi coefficients between binary categorical variables
#' with explicit 0/1 coding (1 == PositiveLevel from `CreateBinaryMapping()`),
#' then renders heatmap-style plots with raw and FDR-adjusted significance.
#'
#' @param data A data frame.
#' @param covariates Optional character vector naming numeric or categorical
#'   adjustment variables. Covariates are excluded from the heatmap axes;
#'   explicitly requesting them on an axis produces a warning. Binary variables
#'   retain their positive-level 0/1 coding. Adjusted estimates are partial
#'   Pearson correlations, using pair-specific complete cases and residual test
#'   degrees of freedom `n - rank(design) - 1` (including the intercept).
#'   Failed adjustments warn and are marked failed in `Results` and `Metadata`;
#'   fallback estimates do not carry adjusted significance.
#'   `Unadjusted` refers to raw p-values, including when estimates adjust for
#'   covariates. Without covariates, existing estimates and tests are unchanged.
#' @param CatVars Character vector of binary categorical variable names.
#' @param Relabel Logical; if TRUE, uses sjlabelled variable labels for axes.
#' @param binary_map Optional mapping as returned by `CreateBinaryMapping()`.
#'   If NULL, a mapping is created internally for `CatVars`.
#' @return A list with:
#'   - `Unadjusted`: list(PvalTable, plot)
#'   - `FDRCorrected`: list(PvalTable, plot)
#'   - `method`: "Phi", or "Partial correlation" with covariates
#'   - `Covariates`: adjustment variable names
#'   - The legacy `Phi` column also holds partial correlations when adjusted
#'   - `Relabel`
#'   - `BinaryMapping` (used)
#' @param fdr_scope Use `"matrix"` to adjust across the matrix, `"per_outcome"` for
#'   a separate family within each y-axis variable, or `"per_predictor"` for a
#'   separate family within each x-axis variable. `triangle` controls which cells
#'   are drawn.
#' @param cluster_rows,cluster_columns Logical; cluster y-axis rows and/or
#'   x-axis columns using displayed Phi-coefficient profiles.
#' @param triangle Display `"full"` (default), `"upper"`, or `"lower"` half of
#'   the symmetric Phi matrix. This affects the plot only; returned results
#'   remain complete.
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @examples
#' # Simulate symptoms recorded at a single visit
#' set.seed(42)
#' severity <- rnorm(180)
#' df_Symptoms <- data.frame(
#'   Fatigue = severity + rnorm(180) > 0,
#'   Dizziness = severity + rnorm(180) > 0.4,
#'   Headache = rnorm(180) > 0.5,
#'   Palpitations = severity + rnorm(180) > 0.8,
#'   Nausea = rnorm(180) > 1,
#'   Breathlessness = severity + rnorm(180) > 0.7
#' )
#' df_Symptoms[] <- lapply(df_Symptoms, factor, levels = c(FALSE, TRUE),
#'                         labels = c("Absent", "Present"))
#' fit <- PlotPhiHeatmap(df_Symptoms, CatVars = names(df_Symptoms), triangle = "upper")
#' fit$BinaryMapping
#' fit$FDRCorrected$plot
#' @param IncludeTrendSymbol Logical; add a plus sign for `0.05 < p <= 0.10`.
#' @export
#' @inheritParams inference-results
#' @section Statistical results and provenance:
#' See [inference-results] for the columns in `Results` and the model settings in `Metadata`.
#'
#' @section Reading the plot:
#' * **Rows** show binary outcomes.
#' * **Columns** show binary predictors.
#' * **Color** shows the phi coefficient. Reversing the coding of one variable
#'   changes the sign.
#' * **Shape and size** are fixed for the tiles. Stars indicate significance.
#' * **Missing cells**. A correlation cannot be estimated if a variable is constant
#'   or too few paired observations remain. Check whether the display hides one
#'   triangle of a symmetric matrix.
#' @seealso [PlotDirectionalHeatmaps()],
#'   [PlotPointCorrelationsHeatmap()]
PlotPhiHeatmap <- function(data,
    CatVars,
    Relabel = TRUE,
    binary_map = NULL,
    fdr_scope = c("matrix", "per_outcome", "per_predictor"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    triangle = c("full", "upper", "lower"),
    IncludeTrendSymbol = FALSE,
    Data = lifecycle::deprecated(),
    Pthresh = 0.05,
    PVar = "PValue",
    covariates = NULL) {
  .scidr_inference <- ScidrStartInference("PlotPhiHeatmap", match.call(), environment())
  on.exit({
    if (!is.null(returnValue())) {
      return(ScidrFinishInference(returnValue(), .scidr_inference, environment()))
    }
  }, add = TRUE)

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotPhiHeatmap(Data)", "PlotPhiHeatmap(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  fdr_scope <- match.arg(fdr_scope)
  triangle <- match.arg(triangle)
  if (!is.logical(cluster_rows) || length(cluster_rows) != 1 || is.na(cluster_rows)) {
    stop("cluster_rows must be TRUE or FALSE.")
  }
  if (!is.logical(cluster_columns) || length(cluster_columns) != 1 || is.na(cluster_columns)) {
    stop("cluster_columns must be TRUE or FALSE.")
  }


  # ---- helpers -------------------------------------------------------------
  # encode a binary vector to {0,1} using mapping (1 == PositiveLevel)
  .to01 <- function(x, var, map) {
    # strip haven labels; then coerce to character for matching
    if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
    pos <- map$PositiveLevel[match(var, map$Variable)]
    if (is.na(pos)) {
      stop("No PositiveLevel found in mapping for variable: ", var)
    }
    as.integer(as.character(x) == pos)
  }

  # is a vector truly binary (2 unique non-NA values)?
  .is_binary <- function(x) length(unique(stats::na.omit(x))) == 2

  # safe chisq p-value for 2x2; fallback to cor.test if needed
  .pval_binbin <- function(x01, y01) {
    keep <- stats::complete.cases(x01, y01)
    x <- x01[keep]; y <- y01[keep]
    if (length(x) < 3L) return(NA_real_)
    tbl <- table(x, y)
    if (all(dim(tbl) == c(2, 2))) {
      # chisq test without continuity correction to match correlation-style tests
      suppressWarnings(ScidrObserveInference(stats::chisq.test(tbl, correct = FALSE))$p.value)
    } else {
      # degenerate (one level missing) -> NA
      NA_real_
    }
  }

  # ---- data prep -----------------------------------------------------------
  # Checked before subsetting, which otherwise fails with base R's
  # "undefined columns selected" and never names the offending variable.
  CatVars <- ScidrValidateVariables(Data, CatVars, "CatVars")
  covariates <- ScidrValidateVariables(Data, covariates, "covariates")
  if (length(intersect(CatVars, covariates))) {
    warning("Excluding covariates from heatmap axes: ",
      paste(intersect(CatVars, covariates), collapse = ", "), call. = FALSE)
  }
  CatVars <- setdiff(CatVars, covariates)

  if (length(CatVars) < 2) {
    stop("Need at least two binary variables for a Phi heatmap.")
  }

  # keep only requested vars, preserve labels
  DataSubset <- Data[unique(c(CatVars, covariates))]
  DataSubset <- ReplaceMissingLabels(DataSubset)

  vars_Degenerate <- CatVars[vapply(DataSubset[CatVars], function(x) length(unique(stats::na.omit(x))) < 2L, logical(1))]
  CatVars <- setdiff(CatVars, vars_Degenerate)
  DataSubset <- DataSubset[unique(c(CatVars, covariates))]
  if (length(CatVars) < 2L) return(ScidrEmptyLegacyInference("PlotPhiHeatmap"))

  # check all are binary
  non_binary <- vapply(DataSubset[CatVars], .is_binary, logical(1))
  if (!all(non_binary)) {
    bad <- names(non_binary)[!non_binary]
    stop("The following variables are not binary (exactly 2 unique non-NA values required): ",
         paste(bad, collapse = ", "))
  }

  # mapping: use supplied or create
  if (is.null(binary_map)) {
    binary_map <- CreateBinaryMapping(DataSubset, CatVars)
  }

  # pre-encode each variable once to 0/1 with 1 == PositiveLevel
  encoded <- lapply(CatVars, function(v) .to01(DataSubset[[v]], v, binary_map))
  names(encoded) <- CatVars

  # ---- pairwise phi and p-values ------------------------------------------
  pairs <- expand.grid(X = CatVars, Y = CatVars, stringsAsFactors = FALSE)

  stat.list <- lapply(seq_len(nrow(pairs)), function(i) {
    vx <- pairs$X[i]; vy <- pairs$Y[i]
    x01 <- encoded[[vx]]
    y01 <- encoded[[vy]]

    keep <- stats::complete.cases(x01, y01)
    if (length(covariates)) {
      keep <- keep & stats::complete.cases(DataSubset[, covariates, drop = FALSE])
    }
    x <- x01[keep]; y <- y01[keep]
    nPairs <- length(x)

    if (length(covariates) && !identical(vx, vy)) {
      pair <- ScidrCorrelationPair(
        data.frame(x = x01, y = y01, DataSubset[, covariates, drop = FALSE],
          check.names = FALSE),
        method = "pearson", min_n = 3, eps = 1e-12, yname = vy, xname = vx
      )
      Phi <- pair$r
      p <- pair$p
      nPairs <- pair$n
    } else if (identical(vx, vy)) {
      # A variable is trivially associated with itself (Phi = 1). Leaving the
      # diagonal in saturates the colour scale and flattens every real
      # off-diagonal value, so it is masked out.
      Phi <- NA_real_
      p   <- NA_real_
    } else if (nPairs < 3L || length(unique(x)) < 2L || length(unique(y)) < 2L) {
      Phi <- NA_real_
      p   <- NA_real_
    } else {
      # Pearson correlation of 0/1 vectors equals Phi
      Phi <- suppressWarnings(stats::cor(x, y))
      # Use chi-squared-based p-value; fallback if necessary
      p <- .pval_binbin(x, y)
      if (is.na(p)) {
        p <- suppressWarnings(ScidrObserveInference(stats::cor.test(x, y))$p.value)
      }
    }

    data.frame(
      XVar   = vx,
      YVar   = vy,
      Phi    = Phi,
      p_value = p,
      nPairs = nPairs,
      stringsAsFactors = FALSE
    )
  })

  stat.test <- do.call(rbind, stat.list)

  # Fallback estimates remain inspectable, but do not carry adjusted inference.
  if (length(covariates) && length(.scidr_inference$Failures)) {
    df_Failed <- dplyr::bind_rows(.scidr_inference$Failures)
    for (i in seq_len(nrow(df_Failed))) {
      failed <- (stat.test$XVar == df_Failed$Predictor[i] & stat.test$YVar == df_Failed$Outcome[i]) |
        (stat.test$YVar == df_Failed$Predictor[i] & stat.test$XVar == df_Failed$Outcome[i])
      stat.test$p_value[failed] <- NA_real_
    }
  }

  # multiple testing (FDR); keep NA as NA
  # The matrix is symmetric; for "per_outcome", p-values are grouped by the
  # y-axis variable (YVar), i.e. each y-variable's row of tiles is one family.
  stat.test$p.adj <- ApplyFDRCorrection(
    stat.test$p_value,
    fdr_scope = fdr_scope,
    outcome_ids = stat.test$YVar, predictor_ids = stat.test$XVar
  )

  stat.test$`p<.05` <- .FormatPValueStars(
    ScidrInferenceP(stat.test$p_value, stat.test$p.adj),
    IncludeTrendSymbol = IncludeTrendSymbol
  )
  stat.test$p.adj.signif <- .FormatPValueStars(
    stat.test$p.adj,
    IncludeTrendSymbol = IncludeTrendSymbol
  )

  stat.test$test <- if (length(covariates)) "Partial correlation" else "Phi"

  # ---- labels --------------------------------------------------------------
  if (Relabel) {
    XLabel <- vapply(stat.test$XVar, function(v) {
      lab <- sjlabelled::get_label(DataSubset[[v]])
      if (is.null(lab) || is.na(lab) || lab == "") v else lab
    }, character(1))
    YLabel <- vapply(stat.test$YVar, function(v) {
      lab <- sjlabelled::get_label(DataSubset[[v]])
      if (is.null(lab) || is.na(lab) || lab == "") v else lab
    }, character(1))
  } else {
    XLabel <- stat.test$XVar
    YLabel <- stat.test$YVar
  }
  stat.test$XLabel <- XLabel
  stat.test$YLabel <- YLabel

  triangle_display <- .ResolveHeatmapTriangle(
    data = stat.test, row_id = "YVar", column_id = "XVar", value = "Phi",
    row_order = CatVars, column_order = CatVars,
    cluster_rows = cluster_rows, cluster_columns = cluster_columns,
    triangle = triangle
  )
  AxisOrder <- triangle_display$AxisOrder
  stat.test_display <- triangle_display$PlotData
  x_axis_labels <- stats::setNames(
    XLabel[match(AxisOrder$columns, stat.test$XVar)], AxisOrder$columns
  )
  y_axis_labels <- stats::setNames(
    YLabel[match(AxisOrder$rows, stat.test$YVar)], AxisOrder$rows
  )
  stat.test$XOrder <- factor(stat.test$XVar, levels = AxisOrder$columns)
  stat.test$YOrder <- factor(stat.test$YVar, levels = rev(AxisOrder$rows))

  # tooltip
  PlotText <- paste0(
    "</br>X Label: ", stat.test$XLabel,
    "</br>X Var: ",   stat.test$XVar,
    "</br>Y Label: ", stat.test$YLabel,
    "</br>Y Var: ",   stat.test$YVar,
    "</br> ", if (length(covariates)) "Partial correlation: " else "Phi: ",      signif(stat.test$Phi, 3),
    "</br> P-Value: ", signif(stat.test$p_value, 3), " ", stat.test$`p<.05`,
    "</br> FDR P: ",   signif(stat.test$p.adj, 3),   " ", stat.test$p.adj.signif,
    "</br> nPairs: ",  stat.test$nPairs
  )
  stat.test_display$XOrder <- factor(
    stat.test_display$XVar,
    levels = AxisOrder$columns
  )
  stat.test_display$YOrder <- factor(
    stat.test_display$YVar,
    levels = rev(AxisOrder$rows)
  )
  stat.test_display$PlotText <- PlotText[
    match(rownames(stat.test_display), rownames(stat.test))
  ]

  # ---- plots ---------------------------------------------------------------
  p <- ggplot2::ggplot(
    stat.test_display,
    ggplot2::aes(x = XOrder, y = YOrder, fill = Phi, text = PlotText)
  ) +
    ggplot2::geom_tile() +
    ggplot2::geom_text(ggplot2::aes(label = `p<.05`), color = "black") +
    ggplot2::scale_fill_gradient2(
      limits = c(-1, 1),
      name = if (length(covariates)) "Partial correlation" else expression(Phi),                # Phi (plotmath: portable under C locale)
      low  = scales::muted("purple"),
      high = scales::muted("green"),
      na.value = "grey85"
    ) +
    ggplot2::scale_x_discrete(labels = x_axis_labels) +
    ggplot2::scale_y_discrete(labels = y_axis_labels) +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_text(size = 7),
      legend.text  = ggplot2::element_text(size = 15),
      axis.text.x  = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)
    )

  p_FDR <- ggplot2::ggplot(
    stat.test_display,
    ggplot2::aes(x = XOrder, y = YOrder, fill = Phi, text = PlotText)
  ) +
    ggplot2::geom_tile() +
    ggplot2::geom_text(ggplot2::aes(label = p.adj.signif), color = "black") +
    ggplot2::scale_fill_gradient2(
      limits = c(-1, 1),
      name = if (length(covariates)) "Partial correlation" else expression(Phi),                # Phi (plotmath: portable under C locale)
      low  = scales::muted("purple"),
      high = scales::muted("green"),
      na.value = "grey85"
    ) +
    ggplot2::scale_x_discrete(labels = x_axis_labels) +
    ggplot2::scale_y_discrete(labels = y_axis_labels) +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey40"),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_text(size = 7),
      legend.text  = ggplot2::element_text(size = 15),
      axis.text.x  = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)
    )

  # ---- return --------------------------------------------------------------
  p <- p + ggplot2::labs(subtitle = "Significance: raw p-values (no multiple-comparison correction)")
  p_FDR <- p_FDR + ggplot2::labs(subtitle = ScidrAdjustedSignificanceSubtitle(fdr_scope))

  M     <- list(PvalTable = stat.test, plot = p)
  M_FDR <- list(PvalTable = stat.test, plot = p_FDR)

  out <- list(
    Unadjusted    = M,
    FDRCorrected  = M_FDR,
    method        = if (length(covariates)) "Partial correlation" else "Phi",
    Covariates    = covariates,
    Relabel       = Relabel,
    AxisOrder     = AxisOrder,
    Triangle      = triangle,
    BinaryMapping = binary_map
  )
  # Standardized p-value element aliases (old names kept)
  out$p <- out$Unadjusted
  out$p_fdr <- out$FDRCorrected
  out
}
