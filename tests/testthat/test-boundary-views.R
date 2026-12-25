BoundaryViewFixture <- function(k, n = 300L) {
  SciDataReportR:::.WithClusterSeed(608L, {
    probability <- matrix(stats::rgamma(n * k, shape = .35), n, k)
    probability <- probability / rowSums(probability)
    probability <- rbind(diag(k), probability)
    colnames(probability) <- paste0("SoftProb_", seq_len(k))
    diagnostics <- SciDataReportR:::.MembershipDiagnostics(probability)
    people <- as.data.frame(probability)
    people$Cluster <- as.integer(max.col(probability, ties.method = "first"))
    people$SOM_Node <- seq_len(nrow(people))
    people$NoveltyP <- seq_len(nrow(people)) / nrow(people)
    people$SoftMargin <- diagnostics$Margin
    people$SoftEntropy <- diagnostics$Entropy
    people$Flag_BoundaryParticipant <- people$SoftMargin < .2 | people$SoftEntropy > .6
    people$FitClass <- SciDataReportR:::.SOMFitClass(rep(TRUE, nrow(people)), rep(FALSE, nrow(people)), boundary = people$Flag_BoundaryParticipant)
    structure(list(DataWithClusters = people, Specification = list(projection = list(
      boundary_margin_threshold = .2, boundary_entropy_threshold = .6))), class = c("Pipeline_SOM_MClust", "list"))
  })
}

test_that("rule shading certifies square centre/corners and never contradicts actual people", {
  for (k in c(4L, 6L)) {
    model <- BoundaryViewFixture(k, 2000L)
    set.seed(9001L)
    rng <- .Random.seed
    result <- SOM_PlotSoftMembership(model)
    expect_identical(.Random.seed, rng)
    grid <- result$data$shading
    person <- result$data$polygon
    bin <- pmin(150L, pmax(1L, floor(person$PolygonX * 150L) + 1L)) +
      150L * (pmin(150L, pmax(1L, floor(person$PolygonY * 150L) + 1L)) - 1L)
    matched <- match(bin, grid$Bin)
    expect_false(anyNA(matched))
    expect_false(any(grid$Rule[matched][person$Flag_BoundaryParticipant] == "Never flagged"))
    expect_false(any(grid$Rule[matched][!person$Flag_BoundaryParticipant] == "Always flagged"))
    expect_true(all(person$SoftEntropy <= grid$MaximumEntropyUpper[matched] + 1e-8))
    expect_true(all(person$SoftMargin >= grid$MinimumMarginLower[matched] - 1e-8))
    expect_true(all(grid$Certified[grid$Rule != "Depends on hidden probabilities"]))
    expect_true(all(grid$SampleN <= 500L))
    expect_identical(SOM_PlotSoftMembership(model)$data$shading, grid)
    if (k == 4L) {
      expect_identical(as.character(grid$Rule[grid$Bin == 76L + 150L * 75L]), "Always flagged")
      vertices <- result$data$vertices
      for (j in seq_len(k)) {
        nearest <- which.min((grid$PolygonX - vertices$PolygonX[j])^2 + (grid$PolygonY - vertices$PolygonY[j])^2)
        expect_identical(as.character(grid$Rule[nearest]), "Never flagged")
      }
    }
    expect_s3_class(ggplot2::ggplotGrob(result$plots$Polygon), "gtable")
  }
})

test_that("shading none omits shading and BoundaryRule separates margin from entropy", {
  model <- BoundaryViewFixture(4L)
  none <- SOM_PlotSoftMembership(model, shading = "none")
  expect_equal(nrow(none$data$shading), 0L)
  expect_error(SOM_PlotSoftMembership(model, shading = "observed"), "should be one of")
  people <- none$data$people
  expect_identical(people$BoundaryRule == "Clear", !people$Flag_BoundaryParticipant)
  expect_true(all(people$BoundaryRule[people$SoftMargin < .2 & people$SoftEntropy > .6] == "Both"))
  coloured <- SOM_PlotSoftMembership(model, color_by = "BoundaryRule", shading = "none")
  expect_silent(ggplot2::ggplot_build(coloured$plots$Polygon))
  expect_true(all(grepl("Flagged by:", coloured$plots$MarginEntropy$data$HoverText)))
  widget <- plotly::ggplotly(coloured$plots$MarginEntropy, tooltip = "text")
  expect_true(any(grepl("Row:", unlist(lapply(widget$x$data, `[[`, "text")))))
})

test_that("larger polygons use conservative certificates without exponential enumeration", {
  model <- BoundaryViewFixture(8L, 300L)
  result <- SOM_PlotSoftMembership(model, shading_bins = 30L, shading_n = 30L)
  grid <- result$data$shading
  people <- result$data$polygon
  bin <- pmin(30L, pmax(1L, floor(people$PolygonX * 30L) + 1L)) +
    30L * (pmin(30L, pmax(1L, floor(people$PolygonY * 30L) + 1L)) - 1L)
  rule <- grid$Rule[match(bin, grid$Bin)]
  expect_false(anyNA(rule))
  expect_false(any(rule[people$Flag_BoundaryParticipant] == "Never flagged"))
  expect_false(any(rule[!people$Flag_BoundaryParticipant] == "Always flagged"))
  expect_s3_class(ggplot2::ggplotGrob(result$plots$Polygon), "gtable")
})
