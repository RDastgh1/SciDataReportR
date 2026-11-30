#' Check that clustering variables point the same way
#'
#' Clustering assumes each variable means the same thing in the same direction:
#' if most tests are "higher = better", one "higher = worse" test (a time, an
#' error count, a reversed scale) silently creates clusters that are high on it
#' because they are slow. This flags variables whose correlations with the
#' others are mostly negative.
#'
#' A flag is a prompt to check the codebook, not proof: some constructs are
#' genuinely negatively related. Flip a variable with e.g.
#' \code{100 - TScore} (T-scores) or \code{-x} before clustering if it is
#' mis-signed.
#'
#' @param data Data frame.
#' @param variables Numeric variables to check. Defaults to all numeric columns.
#' @param negative_share Flag a variable when at least this share of its
#'   correlations with the other variables is negative (default 0.5) and its
#'   mean correlation is negative.
#' @return Tibble with Variable, MeanCorrelation, NegativeShare and
#'   Flag_Reversed, one row per variable.
#' @examples
#' df <- data.frame(a = rnorm(100))
#' df$b <- df$a + rnorm(100); df$c <- df$a + rnorm(100); df$d <- -df$a + rnorm(100)
#' CheckVariableDirection(df)
#' @export
CheckVariableDirection <- function(data, variables = NULL, negative_share = 0.5) {
  if (is.null(variables)) variables <- names(data)[vapply(data, is.numeric, logical(1))]
  .CheckDirectionMatrix(as.matrix(data[variables]), negative_share)
}

.CheckDirectionMatrix <- function(x, negative_share = 0.5) {
  empty <- dplyr::tibble(Variable = colnames(x), MeanCorrelation = NA_real_,
    NegativeShare = NA_real_, Flag_Reversed = FALSE)
  if (is.null(colnames(x)) || ncol(x) < 3L) return(empty)
  r <- suppressWarnings(stats::cor(x, use = "pairwise.complete.obs"))
  diag(r) <- NA
  mean_r <- rowMeans(r, na.rm = TRUE)
  neg <- rowMeans(r < 0, na.rm = TRUE)
  dplyr::tibble(Variable = colnames(x), MeanCorrelation = unname(mean_r),
    NegativeShare = unname(neg),
    Flag_Reversed = unname(is.finite(mean_r) & mean_r < 0 & neg >= negative_share &
      # only meaningful when the remaining variables mostly agree with each other
      mean(r[r != 0], na.rm = TRUE) > 0))
}

# Number finalized clusters. "model" keeps mixture order; "size" puts the
# cluster with the most map nodes first (ties by mean posterior mass).
.SOMClusterOrder <- function(node_posteriors, cluster_order = c("model", "size")) {
  cluster_order <- match.arg(cluster_order)
  k <- ncol(node_posteriors$prob)
  counts <- tabulate(node_posteriors$cluster, nbins = k)
  mass <- colSums(node_posteriors$prob, na.rm = TRUE)
  component <- if (cluster_order == "size") order(-counts, -mass) else seq_len(k)
  dplyr::tibble(Cluster = seq_len(k), MixtureComponent = component, Nodes = counts[component])
}
