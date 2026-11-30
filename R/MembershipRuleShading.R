#' Regular-polygon bin centres and their rectangular cell bounds
#' @param coordinates Vertex coordinates in the unit square.
#' @param bins Number of bins along each axis.
#' @param padding Include cells meeting the polygon half-planes within this distance.
#' @return Tibble of interior PolygonX/Y, BinX/BinY and integer Bin.
#' @noRd
.MembershipPolygonBins <- function(coordinates, bins, padding = 0) {
  df_Grid <- tibble::as_tibble(expand.grid(BinX = seq_len(bins), BinY = seq_len(bins)))
  df_Grid$PolygonX <- (df_Grid$BinX - .5) / bins
  df_Grid$PolygonY <- (df_Grid$BinY - .5) / bins
  inside_positive <- inside_negative <- rep(TRUE, nrow(df_Grid))
  for (j in seq_len(nrow(coordinates))) {
    edge <- coordinates[j %% nrow(coordinates) + 1L, ] - coordinates[j, ]
    cross <- edge[1] * (df_Grid$PolygonY - coordinates[j, 2]) - edge[2] * (df_Grid$PolygonX - coordinates[j, 1])
    tolerance <- padding * sum(abs(edge)) + 1e-12
    inside_positive <- inside_positive & cross >= -tolerance
    inside_negative <- inside_negative & cross <= tolerance
  }
  df_Grid$Bin <- as.integer(df_Grid$BinX + bins * (df_Grid$BinY - 1L))
  df_Grid[inside_positive | inside_negative, ]
}

#' Probability diagnostics in vectorized rows
#' @param probability Probability matrix.
#' @return List with Margin, Entropy, Winner and RunnerUp.
#' @noRd
.MembershipDiagnostics <- function(probability) {
  first <- second <- rep(-Inf, nrow(probability))
  winner <- rep(NA_integer_, nrow(probability))
  for (j in seq_len(ncol(probability))) {
    values <- probability[, j]
    improve <- values > first
    second <- pmax(second, pmin(first, values))
    first <- pmax(first, values)
    winner[improve] <- j
  }
  list(Margin = first - second,
    Entropy = -rowSums(probability * log(pmax(probability, .Machine$double.eps))) / log(ncol(probability)),
    Winner = winner, RunnerUp = second)
}

#' Dual upper bound on maximum fibre entropy, including the whole bin
#' @param xy Bin centres, two columns.
#' @param coordinates Polygon vertices.
#' @param half Bin half-width; zero means point fibres.
#' @return Numeric normalized entropy upper bounds. Every dual iterate is an
#'   upper bound; incomplete convergence cannot produce a false never label.
#' @noRd
.MembershipEntropyUpper <- function(xy, coordinates, half) {
  n <- nrow(xy)
  lambda <- matrix(0, n, 2L)
  best <- rep(1, n)
  k <- nrow(coordinates)
  for (iteration in seq_len(35L)) {
    linear <- lambda %*% t(coordinates)
    largest <- linear[, 1L]
    for (j in seq_len(k)) largest <- pmax(largest, linear[, j])
    exponential <- exp(linear - largest)
    total <- rowSums(exponential)
    probability <- exponential / total
    dual <- (largest + log(total) - rowSums(lambda * xy) + half * rowSums(abs(lambda))) / log(k)
    best <- pmin(best, dual + 1e-10)
    mean <- probability %*% coordinates
    xx <- as.vector(probability %*% coordinates[, 1]^2) - mean[, 1]^2 + 1e-12
    yy <- as.vector(probability %*% coordinates[, 2]^2) - mean[, 2]^2 + 1e-12
    cross <- as.vector(probability %*% (coordinates[, 1] * coordinates[, 2])) - mean[, 1] * mean[, 2]
    determinant <- pmax(xx * yy - cross^2, 1e-20)
    gradient <- mean - xy
    step <- cbind((yy * gradient[, 1] - cross * gradient[, 2]) / determinant,
      (xx * gradient[, 2] - cross * gradient[, 1]) / determinant)
    step <- step / pmax(1, sqrt(rowSums(step^2)) / 4)
    lambda <- lambda - step
  }
  pmax(0, pmin(1, best))
}

#' Enumerate active constraints of a fixed-winner, clear-margin fibre
#' @param k Cluster count.
#' @param coordinates Polygon vertices.
#' @param margin Required top-minus-second gap.
#' @return List of affine probability families with Offset, X and Y vectors.
#'   Every fibre vertex satisfying the margin condition is represented.
#' @noRd
.MembershipClearFamilies <- function(k, coordinates, margin) {
  base <- rbind(rep(1, k), t(coordinates))
  result <- list()
  for (winner in seq_len(k)) {
    other <- setdiff(seq_len(k), winner)
    sets <- utils::combn(other, k - 3L, simplify = FALSE)
    for (active in sets) for (mask in 0:(2^(k - 3L) - 1L)) {
      tie <- as.logical(intToBits(mask)[seq_along(active)])
      constraints <- diag(k)[active, , drop = FALSE]
      if (any(tie)) {
        constraints[tie, ] <- -constraints[tie, , drop = FALSE]
        constraints[tie, winner] <- 1
      }
      inverse <- tryCatch(solve(rbind(base, constraints)), error = function(e) NULL)
      if (is.null(inverse)) next
      offset <- inverse %*% c(1, 0, 0, ifelse(tie, margin, 0))
      result[[length(result) + 1L]] <- list(Offset = as.vector(offset), X = inverse[, 2], Y = inverse[, 3], Winner = winner)
    }
  }
  result
}

#' Certify boundary rules over polygon fibres
#' @param coordinates All cluster vertices, no omitted probabilities.
#' @param margin,entropy Frozen boundary cut-offs.
#' @param bins Polygon resolution per axis.
#' @param n Maximum hit-and-run steps per unresolved fibre; stop after both witnesses.
#' @param seed Isolated sampling seed.
#' @return Shading tibble with Rule, Certified, WitnessFlagged/WitnessClear,
#'   SampleN, MinimumMarginLower and MaximumEntropyUpper. Depends includes
#'   unresolved cells; only Always/Never carry whole-cell certificates for k>3.
#'   k=3 uses exact point fibres at bin centres, without a depends category.
#' @noRd
.MembershipRuleShading <- function(coordinates, margin, entropy, bins, n, seed) {
  k <- nrow(coordinates)
  if (k < 3L) return(tibble::tibble())
  grid <- .MembershipPolygonBins(coordinates, bins, if (k > 3L) .5 / bins else 0)
  xy <- as.matrix(grid[c("PolygonX", "PolygonY")])
  count <- nrow(grid)
  half <- if (k == 3L) 0 else .5 / bins
  minimum <- rep(Inf, count)
  common_winner <- rep(NA_integer_, count)
  same_winner <- rep(TRUE, count)
  start <- matrix(0, count, k)
  vertices_n <- integer(count)
  witness_flag <- witness_clear <- rep(FALSE, count)
  entropy_lower <- rep(Inf, count)
  mass_upper <- numeric(count)
  for (support in utils::combn(k, 3L, simplify = FALSE)) {
    inverse <- solve(rbind(rep(1, 3L), t(coordinates[support, , drop = FALSE])))
    p <- cbind(1, xy) %*% t(inverse)
    radius <- half * rowSums(abs(inverse[, 2:3, drop = FALSE]))
    possible <- rowSums(sweep(p, 2, -radius - 1e-10, "<")) == 0L
    valid <- rowSums(p < -1e-10) == 0L
    full <- matrix(0, count, k)
    full[, support] <- p
    diagnostics <- .MembershipDiagnostics(full)
    if (k > 6L) {
      low <- pmax(pmin(sweep(p, 2L, radius, "-"), 1), 0)
      high <- pmax(pmin(sweep(p, 2L, radius, "+"), 1), 0)
      lower <- rowSums(pmin(-low * log(pmax(low, .Machine$double.eps)),
        -high * log(pmax(high, .Machine$double.eps)))) / log(k)
      entropy_lower[possible] <- pmin(entropy_lower[possible], lower[possible])
      maximum <- pmax(high[, 1], high[, 2], high[, 3])
      mass_upper[possible] <- pmax(mass_upper[possible], maximum[possible])
    }
    winner <- diagnostics$Winner
    same_winner[possible & !is.na(common_winner)] <- same_winner[possible & !is.na(common_winner)] &
      common_winner[possible & !is.na(common_winner)] == winner[possible & !is.na(common_winner)]
    common_winner[possible & is.na(common_winner)] <- winner[possible & is.na(common_winner)]
    minimum[possible] <- pmin(minimum[possible], pmax(0, diagnostics$Margin[possible] - 2 * max(radius)))
    start[valid, ] <- start[valid, , drop = FALSE] + full[valid, , drop = FALSE]
    vertices_n[valid] <- vertices_n[valid] + 1L
    flag <- diagnostics$Margin < margin | diagnostics$Entropy > entropy
    witness_flag <- witness_flag | (valid & flag)
    witness_clear <- witness_clear | (valid & !flag)
  }
  # With one common winner, margin is concave and minimized at a vertex.
  # Different vertex winners force an interior top tie by connectedness.
  minimum[!same_winner] <- 0
  start <- start / pmax(vertices_n, 1L)
  upper <- if (k == 3L) .MembershipDiagnostics(start)$Entropy else .MembershipEntropyUpper(xy, coordinates, half)
  never <- minimum >= margin + 1e-10 & upper <= entropy - 1e-10
  if (entropy == 1) never <- minimum >= margin + 1e-10
  if (margin == 0) never <- upper <= entropy - 1e-10
  if (margin == 0 && entropy == 1) never[] <- TRUE
  if (k == 3L) {
    diagnostics <- .MembershipDiagnostics(start)
    always <- diagnostics$Margin < margin | diagnostics$Entropy > entropy
    never <- !always
    witness_flag <- always
    witness_clear <- never
  } else if (margin == 1) {
    # Only one-hot vectors can be clear; protect any cell containing a corner.
    corner_cell <- floor(coordinates * bins) + 1L
    corner_cell <- pmin(pmax(corner_cell, 1L), bins)
    always <- !grid$Bin %in% (corner_cell[, 1] + bins * (corner_cell[, 2] - 1L))
  } else if (k > 6L) {
    # Above six clusters avoid exponential clear-polytope enumeration. These
    # sufficient certificates remain valid; unproved states stay Depends.
    maximum_gap <- mass_upper - (1 - mass_upper) / (k - 1L)
    always <- entropy_lower > entropy + 1e-10 | maximum_gap < margin - 1e-10
  } else {
    possible_clear <- never
    families <- .MembershipClearFamilies(k, coordinates, margin)
    for (family in families) {
      rows <- which(!possible_clear)
      if (!length(rows)) break
      p <- outer(rep(1, length(rows)), family$Offset) + outer(xy[rows, 1], family$X) + outer(xy[rows, 2], family$Y)
      radius <- half * (abs(family$X) + abs(family$Y))
      gap <- p[, family$Winner] - p
      gap[, family$Winner] <- margin
      gap_radius <- radius[family$Winner] + radius
      possible <- rowSums(sweep(p, 2L, -radius - 1e-10, "<")) == 0L &
        rowSums(sweep(gap, 2L, margin - gap_radius - 1e-10, "<")) == 0L
      if (!any(possible)) next
      low <- pmax(pmin(sweep(p, 2L, radius, "-"), 1), 0)
      high <- pmax(pmin(sweep(p, 2L, radius, "+"), 1), 0)
      bound <- rowSums(pmin(-low * log(pmax(low, .Machine$double.eps)),
        -high * log(pmax(high, .Machine$double.eps)))) / log(k)
      possible_clear[rows[possible & bound <= entropy + 1e-10]] <- TRUE
      actual <- rowSums(p < -1e-10) == 0L & rowSums(gap < margin - 1e-10) == 0L
      diagnostics <- .MembershipDiagnostics(pmax(p, 0))
      witness_clear[rows[actual & diagnostics$Entropy <= entropy]] <- TRUE
    }
    always <- !possible_clear
  }
  sample_n <- integer(count)
  # Sampling supplies witnesses, never a proof of absence. Certified bins need no draws.
  .WithClusterSeed(seed, {
    basis <- qr.Q(qr(t(rbind(rep(1, k), t(coordinates)))), complete = TRUE)
    if (k > 3L) for (iteration in seq_len(n)) {
      rows <- which(vertices_n > 0L & !always & !never & !(witness_flag & witness_clear))
      if (!length(rows)) break
      direction <- matrix(stats::rnorm(length(rows) * (k - 3L)), length(rows)) %*% t(basis[, 4:k, drop = FALSE])
      positive <- direction > 1e-14
      negative <- direction < -1e-14
      ratio <- -start[rows, , drop = FALSE] / direction
      lower <- rep(-Inf, length(rows)); higher <- rep(Inf, length(rows))
      for (j in seq_len(k)) {
        lower <- pmax(lower, ifelse(positive[, j], ratio[, j], -Inf))
        higher <- pmin(higher, ifelse(negative[, j], ratio[, j], Inf))
      }
      step <- lower + stats::runif(length(rows)) * pmax(0, higher - lower)
      start[rows, ] <- start[rows, , drop = FALSE] + direction * step
      diagnostics <- .MembershipDiagnostics(pmax(start[rows, , drop = FALSE], 0))
      flag <- diagnostics$Margin < margin | diagnostics$Entropy > entropy
      witness_flag[rows] <- witness_flag[rows] | flag
      witness_clear[rows] <- witness_clear[rows] | !flag
      sample_n[rows] <- sample_n[rows] + 1L
    }
  })
  grid$Rule <- factor(ifelse(always, "Always flagged", ifelse(never, "Never flagged", "Depends on hidden probabilities")),
    levels = c("Always flagged", "Depends on hidden probabilities", "Never flagged"))
  grid$Certified <- always | never | (witness_flag & witness_clear)
  grid$WitnessFlagged <- witness_flag
  grid$WitnessClear <- witness_clear
  grid$SampleN <- sample_n
  grid$MinimumMarginLower <- minimum
  grid$MaximumEntropyUpper <- upper
  grid
}
