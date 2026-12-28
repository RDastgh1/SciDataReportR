# Keep the detailed subcategories for selecting variables. Use fewer colors
# when looking at a whole panel. These groups don't depend on the PCA fit.
fn_Codebook <- here::here("data", "SampleVariableTypes.rda")
load(fn_Codebook)
vars_Demographic <- c("age", "sex")
stopifnot(all(vars_Demographic %in% SampleVariableTypes$Variable))
SampleVariableTypes$Category[SampleVariableTypes$Variable %in% vars_Demographic] <- "Demographics"
marker_groups <- list(
  "Chemokines and cytokines" = c("Chemokine", "Cytokine"),
  "Coagulation factors" = "Coagulation factor",
  "Enzymes and inhibitors" = c("Enzyme", "Proteolytic enzyme", "Inhibitor", "Protease inhibitor"),
  "Hormones and growth factors" = c("Hormone", "Growth factor"),
  "Lipoproteins" = "Lipoprotein",
  "Receptors and adhesion molecules" = c("Receptor", "Adhesion molecule"),
  "Other markers" = c("Antibody", "Binding protein", "Biomarker", "Immune protein",
                      "Inflammatory marker", "Protein", "Transport protein")
)
subcategories <- unlist(marker_groups, use.names = FALSE)
is_lab <- SampleVariableTypes$Category %in% "Lab Measures"
stopifnot(!anyDuplicated(SampleVariableTypes$Variable), !anyDuplicated(subcategories),
          setequal(subcategories, SampleVariableTypes$Subcategory[is_lab]))
index <- match(SampleVariableTypes$Subcategory, subcategories)
SampleVariableTypes$MarkerGroup <- rep(names(marker_groups), lengths(marker_groups))[index]
stopifnot(identical(!is.na(SampleVariableTypes$MarkerGroup), is_lab))
save(SampleVariableTypes, file = fn_Codebook, compress = "xz", version = 3)
