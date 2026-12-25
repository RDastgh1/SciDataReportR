# Duplicate factor labels would combine distinct variables in one panel.
.CreateFacetLabels <- function(data, variables, Relabel = TRUE, style = "auto") {
  if (!Relabel || style == "variable_only") return(variables)
  labels <- unname(ScidrDisplayLabels(data, variables))
  both <- style == "both" | duplicated(labels) | duplicated(labels, fromLast = TRUE)
  show_both <- both & labels != variables
  labels[show_both] <- paste(variables[show_both], labels[show_both], sep = "\n")
  labels
}
