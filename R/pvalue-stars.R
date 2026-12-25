# Canonical significance-star formatting for the whole package.
#
# Tier upper bounds are inclusive. Supplying Pthresh also requires p < Pthresh
# for a star, matching the inference results even at a custom cutoff.
#
# `tiers` is a named numeric vector of upper bounds; names are the labels. The
# default four-tier scale is rstatix's. Pass a three-tier vector for plots that
# do not distinguish p <= 0.0001.
ScidrPValueStars <- function(p,
    tiers = c("****" = 0.0001, "***" = 0.001, "**" = 0.01, "*" = 0.05),
    ns_label = "ns",
    na_label = NA_character_,
    IncludeTrendSymbol = FALSE,
    Pthresh = NULL) {
  if (!is.logical(IncludeTrendSymbol) || length(IncludeTrendSymbol) != 1 ||
      is.na(IncludeTrendSymbol)) {
    stop("IncludeTrendSymbol must be TRUE or FALSE.", call. = FALSE)
  }
  p <- suppressWarnings(as.numeric(p))
  out <- rep(ns_label, length(p))

  # Assign least-stringent first so the most stringent tier wins the overwrite.
  for (i in order(tiers, decreasing = TRUE)) {
    out[!is.na(p) & p <= tiers[[i]]] <- names(tiers)[i]
  }

  if (IncludeTrendSymbol) {
    significance_threshold <- max(tiers)
    out[!is.na(p) & p > significance_threshold & p <= 0.10] <- "+"
  }

  # Inference plots use the same strict cutoff as Results$Significant.
  if (!is.null(Pthresh)) {
    hits <- is.finite(p) & p < Pthresh
    out[hits & p > max(tiers)] <- "*"
    out[!hits & out != "+"] <- ns_label
  }
  out[is.na(p)] <- na_label
  out
}

# Three-tier scale used by the plotting functions.
ScidrStarTiersThree <- c("***" = 0.001, "**" = 0.01, "*" = 0.05)

# Single caption string describing the scale, so plots cannot drift from the
# thresholds the code actually applies. ASCII only (CRAN).
ScidrStarCaptionText <- function(IncludeTrendSymbol = FALSE) {
  caption <- "* = p <= 0.05, ** = p <= 0.01, *** = p <= 0.001"
  if (isTRUE(IncludeTrendSymbol)) {
    caption <- paste0(caption, ", + = 0.05 < p <= 0.10")
  }
  caption
}
