#' Plot PCA scores
#'
#' Create an interactive 2D or 3D Plotly scatter plot from a PCA object created
#' by `PCA_CreateObject()`.
#'
#' By default, the function plots the first three score columns in
#' `PCAObj$Scores` using a 3D plot. These are not assumed to be named `RC1`,
#' `RC2`, and `RC3`; the function uses the current column order in
#' `PCAObj$Scores`. Users may manually specify which components to plot using
#' `component_indices`.
#'
#' If `Mode = "auto"`, the function chooses 2D when two components are supplied
#' and 3D when three components are supplied. If `component_indices = NULL`, it defaults
#' to the first three score columns and creates a 3D plot.
#'
#' The function can optionally color points by a variable in
#' `PCAObj$CombinedData` and customize hover text using one or more variables.
#' When `Relabel = TRUE`, labels attached to hover variables are used in the
#' hover display when available.
#'
#' @param Title Deprecated. Use `title`.
#' @param PCAObj A PCA object returned by `PCA_CreateObject()`. Must contain
#'   `Scores`. Grouping and hover labels require `CombinedData`.
#' @param Var Optional character string naming a variable in
#'   `PCAObj$CombinedData` used to color points. Default is `NULL`.
#' @param t Deprecated compatibility argument for color type. Use `ColorType`
#'   instead. If set to `"Factor"`, `Var` is treated as categorical. Any other
#'   value treats `Var` as continuous. Default is `"NULL"`.
#' @param HoverVar Optional character string naming one variable in
#'   `PCAObj$CombinedData` to display in hover text. Retained for backward
#'   compatibility. Prefer `HoverVars` for new code. Default is `NULL`.
#' @param HoverVars Optional character vector naming one or more variables in
#'   `PCAObj$CombinedData` to display in hover text. If `NULL`, row number is
#'   shown. Default is `NULL`.
#' @param component_indices Optional character or numeric vector specifying which score
#'   columns to plot. Supply two components for 2D or three components for 3D.
#'   If `NULL`, the first three score columns are used.
#' @param Mode Character. Either `"auto"`, `"3D"`, or `"2D"`. If `"auto"`,
#'   the plot dimension is inferred from `component_indices`. If `component_indices = NULL`,
#'   `"auto"` defaults to 3D. Default is `"auto"`.
#' @param ColorType Character. Either `"auto"`, `"factor"`, or `"continuous"`.
#'   `"auto"` treats character, factor, logical, and labelled variables as
#'   categorical and numeric variables as continuous. Default is `"auto"`.
#' @param Relabel Logical. If `TRUE`, labels attached to hover variables are
#'   used in hover text when available. If `FALSE`, raw variable names are used.
#'   Default is `TRUE`.
#' @param title Optional plot title. Default is `NULL`, which produces no title.
#'
#' @section Interactive visualization:
#' This view already produces an interactive Plotly widget. Use the widget directly.
#'
#' @return A Plotly htmlwidget.
#'
#' @references
#' The interactive PCA plot uses `plotly::plot_ly()`.
#'
#' Sievert C (2020). Interactive Web-Based Data Visualization with R,
#' plotly, and shiny. Chapman and Hall/CRC. ISBN 9781138331457.
#' \doi{10.1201/9780429447273}
#'
#' @examples
#' \donttest{
#' data(SampleData)
#' data(SampleVariableTypes)
#' df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData
#' vars_Lipids <- subset(SampleVariableTypes, Subcategory == "Lipoprotein")$Variable
#' PCA <- PCA_CreateObject(df_All, variables = vars_Lipids, rotate = "varimax")
#'
#' # Do participants with different diagnoses overlap?
#' # Hover over a point to check age and genotype.
#' PCA_Plot(PCA, Var = "Diagnosis", ColorType = "factor",
#'          HoverVars = c("age", "Genotype"))
#'
#' # Look at the same scores by age. The fitted components stay fixed.
#' PCA_Plot(PCA, Var = "age", ColorType = "continuous",
#'          HoverVars = c("Diagnosis", "Genotype"))
#' }
#'
#' @details
#' Continuous colour modes are unchanged. Categorical colour modes use the
#' package categorical-input safeguards. Explicit `ColorType = "factor"`
#' authorizes categorical treatment of numeric values, including decimals;
#' more than 10 observed categories warn and continue. In automatic categorical
#' mode, numeric codes must be finite whole numbers with at most 10 observed
#' values, or must be explicitly prepared as factors.
#' @export
#' @seealso [PCA_CreateObject()],
#'   [PCA_Project()],
#'   [PCA_ExtractComponentSummary()]
#' @param Components Deprecated. Use `component_indices`.
PCA_Plot <- function(PCAObj,
                    Var = NULL,
                    t = "NULL",
                    HoverVar = NULL,
                    HoverVars = NULL,
                    component_indices = NULL,
                    Mode = c("auto", "3D", "2D"),
                    ColorType = c("auto", "factor", "continuous"),
                    Relabel = TRUE,
                    title = NULL,
    Components = lifecycle::deprecated(),
    Title = lifecycle::deprecated()) {
  if (lifecycle::is_present(Title)) {
    if (!missing(title)) stop("Supply only one of Title and title.")
    lifecycle::deprecate_warn("23.0.0", "PCA_Plot(Title)", "PCA_Plot(title)")
    title <- Title
  }
  Title <- title
  if (!missing(Components)) {
    if (!missing(component_indices)) stop("Supply only one of component_indices and Components.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "PCA_Plot(Components)", "PCA_Plot(component_indices)")
    component_indices <- Components
  }


  Mode <- match.arg(Mode)
  ColorType <- match.arg(ColorType)

  # Validate inputs

  if (!is.list(PCAObj)) {
    stop("PCAObj must be a list returned by PCA_CreateObject().")
  }

  if (!"Scores" %in% names(PCAObj)) {
    stop("PCAObj must contain a Scores element.")
  }

  if (!"CombinedData" %in% names(PCAObj)) {
    stop("PCAObj must contain a CombinedData element.")
  }

  if (!is.logical(Relabel) || length(Relabel) != 1) {
    stop("Relabel must be a single logical value: TRUE or FALSE.")
  }

  Scores <- as.data.frame(PCAObj$Scores, check.names = FALSE)
  if (is.null(PCAObj$CombinedData) && length(c(Var, HoverVar, HoverVars))) {
    stop("For grouping or hover labels, rerun PCA with ReturnCombinedData = TRUE.")
  }
  CombinedData <- if (is.null(PCAObj$CombinedData)) Scores else as.data.frame(PCAObj$CombinedData, check.names = FALSE)

  if (is.null(colnames(Scores)) || any(colnames(Scores) == "")) {
    stop("PCAObj$Scores must have valid column names.")
  }

  if (anyDuplicated(colnames(Scores)) > 0) {
    stop(
      "PCAObj$Scores has duplicated column names: ",
      paste(unique(colnames(Scores)[duplicated(colnames(Scores))]), collapse = ", "),
      ". Score column names must be unique."
    )
  }

  if (nrow(Scores) != nrow(CombinedData)) {
    stop(
      "PCAObj$Scores and PCAObj$CombinedData must have the same number of rows. ",
      "Received ", nrow(Scores), " score rows and ",
      nrow(CombinedData), " combined data rows."
    )
  }

  if (!is.null(Var) && !Var %in% colnames(CombinedData)) {
    stop(
      "Var must be NULL or a column in PCAObj$CombinedData. ",
      "Missing column: ", Var
    )
  }

  if (!is.null(HoverVar)) {
    if (!is.character(HoverVar) || length(HoverVar) != 1) {
      stop("HoverVar must be NULL or a single column name in PCAObj$CombinedData.")
    }

    if (!HoverVar %in% colnames(CombinedData)) {
      stop(
        "HoverVar must be NULL or a column in PCAObj$CombinedData. ",
        "Missing column: ", HoverVar
      )
    }
  }

  if (!is.null(HoverVars)) {
    if (!is.character(HoverVars)) {
      stop("HoverVars must be NULL or a character vector of column names in PCAObj$CombinedData.")
    }

    missing_hover_vars <- setdiff(HoverVars, colnames(CombinedData))

    if (length(missing_hover_vars) > 0) {
      stop(
        "Some HoverVars are not columns in PCAObj$CombinedData: ",
        paste(missing_hover_vars, collapse = ", ")
      )
    }
  }

  if (!is.null(HoverVar) && is.null(HoverVars)) {
    HoverVars <- HoverVar
  }

  # Select components

  if (is.null(component_indices)) {
    if (ncol(Scores) < 3) {
      stop(
        "component_indices = NULL defaults to a 3D plot and requires at least 3 score columns. ",
        "PCAObj$Scores has ", ncol(Scores), ". Supply two components or use Mode = '2D'."
      )
    }

    component_indices <- colnames(Scores)[seq_len(3)]
  }

  if (is.numeric(component_indices)) {
    if (any(!is.finite(component_indices)) || any(component_indices != floor(component_indices)) || any(component_indices < 1) || any(component_indices > ncol(Scores))) {
      stop(
        "Numeric component_indices must be valid column positions in PCAObj$Scores. ",
        "PCAObj$Scores has ", ncol(Scores), " columns."
      )
    }

    component_indices <- colnames(Scores)[component_indices]
  }

  if (!is.character(component_indices)) {
    stop("component_indices must be NULL, a numeric vector, or a character vector.")
  }

  if (!length(component_indices) %in% c(2, 3)) {
    stop(
      "component_indices must contain exactly 2 components for a 2D plot or 3 components for a 3D plot. ",
      "Received ", length(component_indices), "."
    )
  }

  if (anyDuplicated(component_indices)) stop("Select distinct components.")
  missing_components <- setdiff(component_indices, colnames(Scores))

  if (length(missing_components) > 0) {
    stop(
      "Some component_indices are not columns in PCAObj$Scores: ",
      paste(missing_components, collapse = ", ")
    )
  }

  if (Mode == "auto") {
    Mode <- if (length(component_indices) == 2) {
      "2D"
    } else {
      "3D"
    }
  }

  required_components <- if (Mode == "3D") {
    3
  } else {
    2
  }

  if (length(component_indices) != required_components) {
    stop(
      "Mode = '", Mode, "' requires exactly ",
      required_components, " components. Received ",
      length(component_indices), "."
    )
  }

  selected_scores <- Scores[, component_indices, drop = FALSE]

  score_is_numeric <- vapply(selected_scores, is.numeric, logical(1))

  if (!all(score_is_numeric)) {
    stop(
      "Selected PCA score columns must be numeric. Non-numeric selected columns: ",
      paste(component_indices[!score_is_numeric], collapse = ", ")
    )
  }

  # Prepare hover variable labels

  hover_var_labels <- HoverVars

  if (!is.null(HoverVars) && Relabel) {
    hover_var_labels <- vapply(
      HoverVars,
      function(x) {
        this_label <- sjlabelled::get_label(CombinedData[[x]])

        if (is.null(this_label) ||
            length(this_label) == 0 ||
            is.na(this_label) ||
            this_label == "") {
          x
        } else {
          as.character(this_label)
        }
      },
      character(1)
    )
  }

  if (!is.null(HoverVars) && !Relabel) {
    hover_var_labels <- HoverVars
  }

  # Build plotting data with internal names to avoid duplicate column issues

  PlotData <- data.frame(
    .pca_x = selected_scores[[1]],
    .pca_y = selected_scores[[2]],
    stringsAsFactors = FALSE
  )

  if (Mode == "3D") {
    PlotData$.pca_z <- selected_scores[[3]]
  }

  # Build hover text

  if (is.null(HoverVars)) {
    hover_text <- paste0("Row: ", seq_len(nrow(Scores)))
  } else {
    hover_text <- purrr::map_chr(
      seq_len(nrow(CombinedData)),
      function(i) {
        paste(
          paste0(
            hover_var_labels,
            ": ",
            vapply(
              HoverVars,
              function(x) {
                as.character(CombinedData[[x]][i])
              },
              character(1)
            )
          ),
          collapse = "<br>"
        )
      }
    )
  }

  hover_text <- paste0(
    hover_text,
    "<br>",
    component_indices[1], ": ", round(selected_scores[[1]], 3),
    "<br>",
    component_indices[2], ": ", round(selected_scores[[2]], 3)
  )

  if (Mode == "3D") {
    hover_text <- paste0(
      hover_text,
      "<br>",
      component_indices[3], ": ", round(selected_scores[[3]], 3)
    )
  }

  PlotData$.hover_text <- hover_text

  # Decide color type

  colour_vec <- NULL

  if (!is.null(Var)) {
    colour_vec <- CombinedData[[Var]]
    categorical_requested <- identical(ColorType, "factor") || identical(t, "Factor")

    if (!identical(t, "NULL")) {
      if (identical(t, "Factor")) {
        ColorType <- "factor"
      } else {
        ColorType <- "continuous"
      }
    }

    if (ColorType == "auto") {
      if (is.factor(colour_vec) ||
          is.character(colour_vec) ||
          is.logical(colour_vec) ||
          inherits(colour_vec, "labelled")) {
        ColorType <- "factor"
      } else {
        ColorType <- "continuous"
      }
    }

    if (ColorType == "factor") {
      df_Colour <- CombinedData[Var]
      # An explicit colour-type choice authorizes categorical treatment even
      # for decimal or high-cardinality numeric values.
      if (categorical_requested) df_Colour[[Var]] <- as.factor(colour_vec)
      df_Colour <- ScidrPrepareCategorical(df_Colour, Var, "Var")
      colour_vec <- as.factor(df_Colour[[Var]])
    }
  }

  # Discrete colours for a factor grouping only. The vector is sized to the
  # exact number of levels on purpose: plotly silently *interpolates* a
  # `colors` vector shorter than the level count, which would quietly produce
  # a ramp through the palette instead of the palette itself. A continuous
  # colour variable keeps plotly's own scale.
  plot_colors <- if (!is.null(colour_vec) && is.factor(colour_vec)) {
    .SciDataColorValues(nlevels(colour_vec))
  } else {
    NULL
  }

  # Build plot

  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop(
      "Package 'plotly' is required for interactive PCA plots. ",
      "Install it with install.packages('plotly')."
    )
  }

  if (Mode == "3D") {
    p <- plotly::plot_ly(
      data = PlotData,
      x = ~.pca_x,
      y = ~.pca_y,
      z = ~.pca_z,
      text = ~.hover_text,
      color = colour_vec,
      colors = plot_colors,
      type = "scatter3d",
      mode = "markers",
      marker = list(size = 5),
      hovertemplate = "%{text}<extra></extra>"
    ) %>%
      plotly::layout(
        title = Title,
        scene = list(
          xaxis = list(title = component_indices[1]),
          yaxis = list(title = component_indices[2]),
          zaxis = list(title = component_indices[3])
        )
      )
  }

  if (Mode == "2D") {
    p <- plotly::plot_ly(
      data = PlotData,
      x = ~.pca_x,
      y = ~.pca_y,
      text = ~.hover_text,
      color = colour_vec,
      colors = plot_colors,
      type = "scatter",
      mode = "markers",
      hovertemplate = "%{text}<extra></extra>"
    ) %>%
      plotly::layout(
        title = Title,
        xaxis = list(title = component_indices[1]),
        yaxis = list(title = component_indices[2])
      )
  }

  return(p)
}
