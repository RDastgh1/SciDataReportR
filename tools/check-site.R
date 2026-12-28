# Run after building pkgdown. Supply the output directory if it differs from docs.
library(xml2)
library(magrittr)
library(SciDataReportR)
args <- commandArgs(TRUE)
site <- normalizePath(if (length(args)) args[1] else "docs", mustWork = TRUE)
df_Gallery <- read.delim("tools/gallery.tsv")
df_Gallery$Name <- make.unique(df_Gallery$Function, sep = "-")
exports <- getNamespaceExports("SciDataReportR")
aliases <- readLines("man/SciDataReportR-deprecated.Rd")
aliases <- sub("^.*\\{(.*)\\}$", "\\1", grep("^\\\\alias", aliases, value = TRUE))
active <- setdiff(grep("plot|heatmap", exports, ignore.case = TRUE, value = TRUE), aliases)
# Keep clustering and SOM documentation available during the publication hold.
held <- "^(Cluster_|CreateClusterModel_|SOM_|plot[.]Cluster|plot[.]SOM|print[.]Cluster|cluster-)"
reference_only <- c(
  "PlotSigAssociations",
  "PlotFeatureHeatmap",
  "FeatureSet_ProjectScores",
  "PlotFeatureGroupComparisons",
  "PlotFeatureEvidence",
  "Pathway_PlotEnrichment",
  "Pathway_PlotOverlapNetwork",
  "WGCNA_PlotSoftThreshold",
  "WGCNA_PlotDendrogram",
  "WGCNA_PlotModuleTraitHeatmap"
)
active <- setdiff(active[!grepl(held, active)], reference_only)
stopifnot(!any(df_Gallery$Function %in% reference_only),
          all(reference_only %in% exports),
          file.exists(file.path(site, "articles/FeatureSetInterpretation.html")))
widgets <- c("PlotZScore", "PlotBetaProfile", "IQROutliers", "PCA_Plot")
stopifnot(!any(grepl(held, df_Gallery$Function)),
          !any(c("InspectCategoricalSummary", "PlotGroupProfiles") %in% exports),
          !any(grepl("[?]$", c(df_Gallery$Title, df_Gallery$Description))))
stopifnot(all(active %in% df_Gallery$Function), all(df_Gallery$Function %in% exports),
          !any(df_Gallery$Function %in% aliases), !anyDuplicated(df_Gallery$Name))
home <- read_html(file.path(site,"index.html"))
# Check the codebook, precomputed results and browser script as a unit.
editor <- xml_find_all(home, "//*[@id='sdr-demo']")
stopifnot(length(editor) == 1L,
          length(xml_find_all(home, "//script[@src='codebook-demo.js']")) == 1L,
          unname(tools::md5sum(file.path(site, "codebook-demo.js"))) ==
            unname(tools::md5sum("pkgdown/assets/codebook-demo.js")))
demo <- jsonlite::fromJSON(xml_attr(editor, "data-study"), simplifyVector = FALSE)
buttons <- xml_attr(xml_find_all(editor, ".//button[@data-var]"), "data-var")
source("tools/build-codebook-demo.R")
expected <- jsonlite::fromJSON(jsonlite::toJSON(BuildCodebookDemo(), auto_unbox = TRUE,
                                               digits = 12, null = "null"), simplifyVector = FALSE)
stopifnot(identical(buttons, unname(vapply(demo$original, `[[`, character(1), "Variable"))),
          isTRUE(all.equal(demo, expected, tolerance = 1e-8)))
message("Checked codebook demo against SciDataReportR results")
version <- read.dcf("DESCRIPTION")[1L, "Version"]
displayed_version <- trimws(xml_text(xml_find_all(home, "//nav//*[contains(@class,'nav-text')]")))
if (!version %in% displayed_version) {
  stop("The site navigation does not show the DESCRIPTION version ", version, ".")
}
cards <- xml_find_all(home, "//*[@class='sdr-figure' or @class='sdr-merge']")
workflow <- df_Gallery$Section == "Comparing and Merging Datasets"
stopifnot(length(cards) == nrow(df_Gallery),
          all(xml_attr(cards,"class") == ifelse(workflow, "sdr-merge", "sdr-figure")),
          !grepl("Worked example|ClusteringPhenotyping", xml_text(home)))
for (i in seq_along(cards)) {
  card <- cards[[i]]
  name <- df_Gallery$Name[i]
  path <- file.path("gallery", name)
  script <- paste0(path, ".R")
  picture <- paste0(path, ".png")
  img <- xml_find_first(card, ".//img")
  target <- if (name %in% widgets) paste0(path, ".html") else picture
  stopifnot(xml_attr(xml_parent(img), "href") == target)
  if (name %in% widgets) {
    stopifnot(file.exists(file.path(site, paste0(path, ".md"))))
    doc <- read_html(file.path(site, target))
    stopifnot(length(xml_find_all(doc, "//script[@type='application/json']")) > 0,
              xml_text(xml_find_first(doc, "//h1")) == df_Gallery$Title[i])
  }
  article <- xml_find_first(card, ".//a[normalize-space()='See full example']")
  example <- if (df_Gallery$Article[i] == "-") {
    paste0("reference/", df_Gallery$Function[i])
  } else paste0("articles/", df_Gallery$Article[i])
  stopifnot(trimws(xml_text(xml_find_first(card, ".//p[@class='sdr-caption']"))) == df_Gallery$Description[i],
            xml_attr(article, "href") == paste0(example, ".html#", df_Gallery$Anchor[i]))
  stopifnot(xml_attr(card, "id") == paste0("gallery-", name),
            xml_attr(img, "src") == picture, nzchar(xml_attr(img, "alt")),
            xml_attr(img, "alt") == df_Gallery$Description[i],
            startsWith(trimws(xml_text(xml_find_first(card, ".//h4"))), df_Gallery$Title[i]),
            xml_attr(img, "loading") == "lazy",
            xml_attr(xml_find_first(card, ".//details/a"), "href") == script,
            df_Gallery$Function[i] %in% all.names(parse(file.path(site,script))))
  displayed <- trimws(xml_text(xml_find_first(card, ".//details/pre/code")))
  download <- trimws(paste(readLines(file.path(site, script)), collapse = "\n"))
  stopifnot(identical(displayed, download))
  for (asset in unique(c(script, picture, target))) {
    stopifnot(unname(tools::md5sum(file.path("pkgdown/assets",asset))) ==
                unname(tools::md5sum(file.path(site,asset))))
  }
}
message(length(active), " dedicated plotting functions, ", sum(!workflow),
        " gallery figures and ", sum(workflow), " dataset comparison and merge figures")
topics <- pkgdown::as_pkgdown(".")$topics$file_out
article_names <- tools::file_path_sans_ext(list.files("vignettes", pattern = "[.](qmd|Rmd)$"))
pages <- c(file.path("gallery", paste0(widgets, ".html")), "index.html", "articles/index.html", "reference/index.html",
           file.path("articles",paste0(article_names, ".html")), file.path("reference",topics))
files <- list.files(site,recursive=TRUE,all.files=TRUE)
stopifnot(all(pages %in% files),
          setequal(grep("^gallery/[^/]+[.]html$", files, value = TRUE),
                   file.path("gallery", paste0(widgets, ".html"))))
stopifnot(!any(grepl("ClusteringPhenotyping|^reference/(InspectCategoricalSummary|PlotGroupProfiles)[.-]", files)),
          !any(grepl(held, sub("^reference/", "", grep("^reference/.*[.]png$", files, value = TRUE)))),
          setequal(grep("^gallery/.*[.](R|png)$", files, value = TRUE),
                   paste0("gallery/", rep(df_Gallery$Name, each = 2), c(".R", ".png"))))
for (topic in topics[grepl(held, topics)]) {
  doc <- read_html(file.path(site, "reference", topic))
  stopifnot(!length(xml_find_all(doc, "//*[@id='examples']|//main//img[contains(@src, '.png') and not(@class='logo')]")))
}
for (path in c("search.json", "sitemap.xml", "llms.txt")) {
  if (file.exists(file.path(site,path))) {
    stopifnot(!any(grepl("ClusteringPhenotyping|reference/(InspectCategoricalSummary|PlotGroupProfiles)[.]html",
                         readLines(file.path(site,path),warn=FALSE))))
  }
}
# Compare paths as strings so case errors are visible even on macOS.
ReadLinks <- function(page) {
  doc <- read_html(file.path(site,page))
  if (length(xml_find_all(doc,"//meta[@http-equiv='refresh']"))) stop("Unexpected redirect on ",page)
  urls <- unique(xml_text(xml_find_all(doc,"//a/@href | //img/@src | //script/@src | //link/@href")))
  urls <- urls[!grepl("^(data:|mailto:|tel:|javascript:|//)",urls)]
  urls <- sub("^https://rdastgh1.github.io/SciDataReportR/", "/SciDataReportR/",urls)
  urls <- urls[!grepl("^https?://",urls)]
  paths <- sub("[?#].*$", "", urls)
  paths[paths==""] <- basename(page)
  paths <- sub("^/SciDataReportR/", "", xml2::url_absolute(paths, paste0("https://localhost/SciDataReportR/",page)) %>%
                 sub(pattern = "^https://localhost", replacement = ""))
  paths <- sub("(^|/)$","\\1index.html",paths)
  list(path=paths, urls=urls, ids=xml_text(xml_find_all(doc,"//*[@id]/@id")))
}
links <- setNames(lapply(pages, ReadLinks),pages)
issues <- character()
for (page in pages) {
  link <- links[[page]]
  invalid <- !link$path %in% files
  fragments <- which(grepl("#.+",link$urls) & link$path %in% pages)
  for (j in fragments) {
    anchor <- utils::URLdecode(sub("^[^#]*#", "", link$urls[j]))
    if (!anchor %in% links[[link$path[j]]]$ids) invalid[j] <- TRUE
  }
  if(any(invalid)) issues <- c(issues,paste(page,link$urls[invalid]))
}
message(length(topics)," reference pages, ",length(article_names)," articles, ",
        sum(vapply(links,function(x) length(x$urls),integer(1)))," internal links and assets")
if(length(issues)) {
  print(head(issues,30))
  stop(length(issues), " broken internal links or fragments")
}
