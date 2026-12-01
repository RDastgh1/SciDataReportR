# Cluster renumbering used by CreateClusterModel_SOM_MClust(cluster_order = )
# cluster with the most map nodes first (ties by mean posterior mass).
.SOMClusterOrder <- function(node_posteriors, cluster_order = c("model", "size")) {
  cluster_order <- match.arg(cluster_order)
  k <- ncol(node_posteriors$prob)
  counts <- tabulate(node_posteriors$cluster, nbins = k)
  mass <- colSums(node_posteriors$prob, na.rm = TRUE)
  component <- if (cluster_order == "size") order(-counts, -mass) else seq_len(k)
  dplyr::tibble(Cluster = seq_len(k), MixtureComponent = component, Nodes = counts[component])
}
