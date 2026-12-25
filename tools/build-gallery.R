# Run from the package root after regenerating help and installing the local package.
# Pass function names to refresh selected figures. No arguments rebuilds all figures.
library(SciDataReportR)
options(browser = function(...) invisible(NULL), viewer = function(...) invisible(NULL),
        shiny.launch.browser = FALSE)
stopifnot(as.character(packageVersion("SciDataReportR")) == read.dcf("DESCRIPTION")[1, "Version"])
df_Gallery <- read.delim("tools/gallery.tsv", stringsAsFactors = FALSE)
df_Gallery$Topic <- df_Gallery$Function
df_Gallery$Topic[df_Gallery$Function == "PlotSamplingSchedule"] <- "PlotFeatureTrajectories"
df_Gallery$Topic[startsWith(df_Gallery$Function, "add_")] <- "PlotAnnotations"
df_Gallery$Name <- make.unique(df_Gallery$Function, sep = "-")
dir.create("pkgdown/assets/gallery", recursive = TRUE, showWarnings = FALSE)

# The two help topics shared by multiple functions need separate gallery examples.
ReadExample <- function(topic) {
  x <- capture.output(tools::Rd2ex(file.path("man", paste0(topic, ".Rd"))))
  x <- x[!grepl("^###|^## (No test|End|Not run)", x)]
  # End the short examples at the displayed figure. Other options stay in the help file.
  last <- c(MakePairwiseHeatmap = "res$Plot",
            MCA_CreateObject = "mca$p_scree",
            PlotForestFromTable = "PlotForestFromTable(urt)",
            Dataset_Compare = "comparison$Plots$StructureChanges",
            Merge_PlotValidation = "diagnostics$Coverage")
  if (topic %in% names(last)) {
    end <- match(last[[topic]], x)
    if (is.na(end)) stop("Check the example for ", topic)
    x <- x[seq_len(end)]
  }
  # Map older example names to the same conventions used in the articles.
  replacements <- c(df = "df_Study", lab_data = "df_Labs", method_data = "df_Methods",
                    rci_data = "df_Visits", toy_df = "df_Visits", swimmer_df = "df_Visits",
                    subjects = "df_Participants", left = "df_Left", right = "df_Right",
                    merged = "df_Merged", predictors = "vars_Predictors", outcomes = "vars_Outcomes")
  for (old in names(replacements)) {
    if (!any(grepl(paste0("^\\s*", old, " <-"), x))) next
    x <- gsub(paste0("\\b", old, "\\b"), replacements[[old]], x)
  }
  trimws(paste(x, collapse = "\n"))
}

sample_data <- 'data(SampleData)
data(SampleVariableTypes)
df_All <- RevalueData(SampleData, SampleVariableTypes)$RevaluedData'
panel <- 'vars_Biomarkers <- c(
  "Ab_42", "Calbindin", "Cortisol", "Insulin",
  "Adiponectin", "Leptin", "Fibrinogen", "MMP7",
  "MCP_1", "Resistin", "IL_6", "IL_8"
)'

# Reuse the article chunks so the figure and the linked example stay in sync.
ArticleCode <- function(file, labels) {
  lines <- readLines(file.path("vignettes", file))
  chunks <- vapply(labels, function(label) {
    start <- which(lines == paste0("#| label: ", label))
    if (length(start) != 1L) stop("Expected one chunk named ", label, " in ", file)
    end <- min(which(seq_along(lines) > start & lines == "```"))
    code <- lines[(start + 1):(end - 1)]
    paste(code[!startsWith(code, "#|")], collapse = "\n")
  }, character(1))
  paste(chunks, collapse = "\n")
}

SampleArticle <- function(file, labels) {
  code <- ArticleCode(file, labels)
  code <- gsub("df_Revalued", "df_All", code, fixed = TRUE)
  code <- gsub("\\bdf_Raw\\b", "SampleData", code)
  code <- gsub("\\b(df_)?VariableTypes\\b", "SampleVariableTypes", code)
  setup <- if ("SelectLabMeasures" %in% labels) paste("library(dplyr)", sample_data, sep = "\n") else sample_data
  paste(setup, code, sep = "\n")
}

# Keep the gallery focused on one figure even if a help example compares several options.
GalleryCode <- function(name, topic) {
  code <- ReadExample(topic)
  switch(name,
    PlotSigCorrelations = paste(sample_data,
      'correlations <- PlotCorrelationsHeatmap(
  df_All, predictor_vars = c("tau", "Ab_42"),
  outcome_vars = "p_tau", fdr_scope = "matrix"
)
plots <- PlotSigCorrelations(df_All, correlations, PVar = "PValueFDR")
names(plots)
if (length(plots)) plots[[1]]', sep = "\n"),
    PlotVolcanoEffects = SampleArticle("MakeComparisonTable.qmd", "DiagnosisVolcano"),
    PlotGroupBoxplot = SampleArticle("MakeComparisonTable.qmd",
      c("SelectGroupMarkers", "CompareDistributions")),
    PlotSpiderChart = SampleArticle("MakeComparisonTable.qmd",
      c("SelectGroupMarkers", "CompareGroupMeans")),
    PlotMiningMatrix = paste(sample_data, panel,
      'vars_Clinical <- c("age", "sex", "Diagnosis", "Genotype")
MiningObj <- PlotMiningMatrix(
  data = df_All, predictor_vars = vars_Biomarkers,
  outcome_vars = vars_Clinical, fdr_scope = "matrix", PVar = "PValueFDR"
)
MiningObj$Unadjusted$plot', sep = "\n"),
    PlotZScore = SampleArticle("getting-started.qmd", c("SelectLabMeasures", "AllGroupMeans")),
    PlotBetaProfile = SampleArticle("getting-started.qmd", c("SelectLabMeasures", "AllAgeModels")),
    ZScore_CreateObject = paste(sample_data,
      'vars_Selected <- c("AXL", "Adiponectin", "Ferritin", "MMP7", "tau", "p_tau")
z_obj <- ZScore_CreateObject(df_All, variables = vars_Selected)
PlotContinuousDistributions(z_obj$CombinedData, variables = z_obj$ScoreNames, ncol = 3)', sep = "\n"),
    PlotPairwiseMiningMatrix = SampleArticle("MakeComparisonTable.qmd",
      c("CheckGenotypes", "SelectGenotypePanel", "PlotGenotypeMatrix")),
    MakePairwiseHeatmap = SampleArticle("MakeComparisonTable.qmd",
      c("CheckGenotypes", "SelectGenotypePanel", "PlotGenotypeDifferences")),
    Dataset_Compare = ArticleCode("merge-qc-workflow.Rmd", c("CompareExports", "PlotExportChanges")),
    PlotCategoricalDistributions = paste(sample_data,
      'vars_Clinical <- c("Diagnosis", "Genotype", "sex")
PlotCategoricalDistributions(df_All, vars_Clinical)
PlotCategoricalDistributions(df_All, vars_Clinical, Output = "data")', sep = "\n"),
    Merge_PlotValidation = sub("diagnostics$Checks\n", "", code, fixed = TRUE),
    code)
}

ProfileLegend <- function(widget) {
  # Keep points and their intervals together when toggling a category.
  shown <- character()
  for (i in seq_along(widget$x$data)) {
    trace <- widget$x$data[[i]]
    if (identical(trace$mode, "lines")) trace$hoverinfo <- "skip"
    if (nzchar(trace$name)) {
      category <- sub("^\\((.*),[^,]+\\)$", "\\1", trace$name)
      trace$name <- trace$legendgroup <- category
      trace$showlegend <- identical(trace$mode, "markers") && !category %in% shown
      if (trace$showlegend) shown <- c(shown, category)
    }
    widget$x$data[[i]] <- trace
  }
  widget$x$layout$xaxis$showticklabels <- FALSE
  widget$x$layout$hovermode <- "closest"
  widget$x$layout$legend <- list(font = list(size = 12))
  widget
}

SaveInteractive <- function(widget, name, path) {
  item <- df_Gallery[df_Gallery$Name == name, ]
  profile <- name %in% c("PlotZScore", "PlotBetaProfile")
  if (profile) {
    widget <- ProfileLegend(widget)
    stopifnot(sum(vapply(widget$x$data, function(trace) isTRUE(trace$showlegend), logical(1))) == 19L)
    widget <- htmlwidgets::onRender(widget, "function(el) {
      const small = window.matchMedia('(max-width: 680px)');
      const adjust = () => Plotly.relayout(el, {
        showlegend: !small.matches, 'margin.r': small.matches ? 12 : 28,
        'margin.l': small.matches ? 58 : 78, 'margin.b': 30, 'margin.t': 45
      });
      adjust();
      small.addEventListener('change', adjust);
    }")
  }
  widget <- plotly::config(widget, displaylogo = FALSE, responsive = TRUE)
  hint <- if (name == "PlotZScore") {
    "Circles show controls and triangles show the impaired group. Blue stars mark raw p < 0.05. Green stars mark FDR-adjusted p < 0.05."
  } else item$Description
  tags <- htmltools::tags
  page <- htmltools::tagList(
    tags$head(tags$title(item$Title),
      tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
      tags$style(htmltools::HTML("
        body { margin: 0; color: #18354a; font: 1rem/1.45 system-ui,sans-serif; }
        header { padding: 1rem 3vw 0; }
        a { color: #146c78; } h1 { font-size: 1.4rem; margin: .4rem 0; }
        p { max-width: 86ch; margin: .25rem 0; }
        .plotly.html-widget { width: 100% !important; height: max(530px, 74vh) !important; }
      "))),
    tags$body(tags$header(
      tags$a(href = paste0("../index.html#gallery-", name), "Back to the gallery"),
      tags$h1(item$Title), tags$p(hint),
      if (profile) tags$p("Hover over a point for details. Drag to zoom and double-click to reset.")),
      widget))
  htmltools::save_html(page, sub("[.]png$", ".html", path), libdir = "widget-libs",
                       lang = "en")
}

RenderExample <- function(name, code, index, path) {
  message(name)
  env <- new.env(parent = globalenv())
  set.seed(41)
  if (name == "PCA_Plot") {
    widget <- eval(parse(text = code), env)
    SaveInteractive(widget, name, path)
    fn_widget <- tempfile(fileext = ".html")
    htmlwidgets::saveWidget(widget, fn_widget, selfcontained = FALSE)
    webshot2::webshot(fn_widget, path, vwidth = 1080, vheight = 720, delay = 3)
  } else {
    full_loadings <- name == "PCA_CreateObject" && grepl("LoadingHeatmap", code, fixed = TRUE)
    height <- if (full_loadings) 23 else if (name == "PlotPairwiseMiningMatrix") 8 else 6
    width <- if (full_loadings) 12 else 9
    grDevices::pdf(NULL, width = width, height = height)
    on.exit(grDevices::dev.off())
    grDevices::dev.control("enable")
    output <- evaluate::evaluate(code, envir = env, new_device = FALSE, stop_on_error = 2L)
    if (name %in% c("PlotZScore", "PlotBetaProfile", "IQROutliers")) {
      plot <- switch(name, PlotZScore = env$p_Zscore, PlotBetaProfile = env$p_Beta,
                     IQROutliers = env$Outliers$p)
      SaveInteractive(plotly::ggplotly(plot, tooltip = "text"), name, path)
    }
    plots <- Filter(evaluate::is.recordedplot, output)
    if (length(plots) != 1L || index != 1L) stop("Expected one figure for ", name, ", got ", length(plots))
    ragg::agg_png(path, width = width * 120, height = height * 120, res = 120, background = "white")
    on.exit(grDevices::dev.off(), add = TRUE, after = FALSE)
    grDevices::replayPlot(plots[[index]])
  }
}

selected <- commandArgs(TRUE)
stopifnot(all(selected %in% df_Gallery$Function))
for (i in seq_len(nrow(df_Gallery))) {
  item <- df_Gallery[i, ]
  name <- item$Function
  if (length(selected) && !name %in% selected) next
  if (item$Chunks == "-") {
    code <- GalleryCode(name, item$Topic)
  } else {
    labels <- strsplit(item$Chunks, " ", fixed = TRUE)[[1]]
    file <- paste0(item$Article, ".qmd")
    if (item$Article == "longitudinal-analysis") {
      code <- paste("library(dplyr)", ArticleCode(file, labels), sep = "\n")
    } else if (item$Article == "BiomarkerPerformance") {
      code <- ArticleCode(file, c("LoadData", labels))
    } else if (labels[1] %in% c("SymptomPairs", "SymptomGroups", "Agreement")) {
      code <- ArticleCode(file, labels)
    } else {
      code <- SampleArticle(file, labels)
    }
    if (name == "add_r_and_stars") code <- sub("CorrObj$FDRCorrected$plot", "", code, fixed = TRUE)
  }
  fn_base <- file.path("pkgdown/assets/gallery", item$Name)
  RenderExample(name, code, item$Figure, paste0(fn_base, ".png"))
  if (name %in% c("PlotZScore", "PlotBetaProfile")) {
    object <- if (name == "PlotZScore") "p_Zscore" else "p_Beta"
    hover <- sprintf('plotly::ggplotly(%s, tooltip = "text")', object)
    helper <- paste(c("ProfileLegend <-", trimws(deparse(ProfileLegend), which = "right")), collapse = "\n")
    code <- paste(code, helper, "if (interactive()) {",
                  paste0("  ProfileLegend(", hover, ")"), "}", sep = "\n")
  }
  writeLines(c("library(SciDataReportR)", code), paste0(fn_base, ".R"))
}
