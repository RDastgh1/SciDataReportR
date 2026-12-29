#' Screen SOM grid sizes from the map alone
#'
#' @description Trains self-organizing maps over a range of square grid sizes
#'   and measures each map before any clustering model is fitted. No value of
#'   `k` and no Mclust covariance model enters the screen, so the chosen map is
#'   fixed before candidate cluster solutions are compared on it.
#'   [CreateClusterModel_SOM_MClust()] runs this screen automatically when no
#'   grid size is supplied.
#'
#'   For every side the screen reports:
#'   \itemize{
#'     \item resolution: variance captured and quantization error (mean distance
#'       from each person to their node);
#'     \item map error: topographic error (share of people whose two closest
#'       nodes are not adjacent);
#'     \item neighbourhood preservation: trustworthiness and continuity on a
#'       sample of people (Venna and Kaski, 2001);
#'     \item sparse nodes: empty, one-person and low-density nodes;
#'     \item stability: Cohen's kappa for "same or adjacent node" between pairs
#'       of maps, both across seeds and across seeds plus jitter (small normal
#'       noise added to every z-score; Hennig, 2007). Every participant is kept
#'       in every refit: subsamples overstate sparse nodes because the final
#'       map is trained on everyone.
#'   }
#'
#'   Trustworthiness measures whether the map's k = 10 nearest neighbours
#'   are also neighbours in the data (Venna and Kaski; k is reduced for tiny samples).
#'   Continuity measures whether the data's k = 10 nearest neighbours remain
#'   neighbours on the map (Venna and Kaski; the same small-sample reduction applies).
#'   Low-density nodes are occupied nodes with fewer than `low_density_n`
#'   people, reported only, alongside empty nodes.
#'   Neighbour kappa is agreement beyond chance between two refitted maps on
#'   whether sampled pairs share or neighbour a node; it is reported only and
#'   typically falls as map size grows.
#'
#'   The grid is then chosen by [SOM_SelectGrid()].
#'
#' @param data A data frame.
#' @param variables Numeric clustering variables. Defaults to all numeric
#'   columns.
#' @param ZScoreType,ZScoreObject,ZScoreVars Preprocessing, as in
#'   [CreateClusterModel_SOM_MClust()], so the screen sees the same matrix as
#'   the pipeline.
#' @param sides Optional integer vector of square grid sides to screen. By
#'   default the screen covers two sides below the smaller of the variable floor
#'   and the 5 * sqrt(n) target, up to two sides above the larger of the two,
#'   and never more than one side past the cap. Wide ranges are screened every
#'   other side, always keeping the floor, target and cap.
#' @param cores Workers for per-side refits, using the clustering stability
#'   backend. Default 1. Seeds are fixed per fit; serial and parallel metrics
#'   match. refit_status records failures and table reports seed/jitter success
#'   rates. If all seed fits fail for a side, screening stops with the cause.
#' @param refits Map refits per side for each perturbation (seed, and seed plus
#'   jitter). Default `5`, or `3` when there are more than 5,000 participants.
#' @param jitter_sd Stability-perturbation SD in z-score units, one value or
#'   one per variable (default 0.25). Independent of measurement noise: changing
#'   reliability or noise_sd alone does not change the refitted maps.
#' @param reliability Optional measurement reliability in between zero and one, one value or
#'   one per fitting variable, in fitting-variable order. The noise diagnostic
#'   uses noise_sd = sqrt(1 - reliability), in z-score units. Cannot be combined
#'   with noise_sd. Values of 1 imply zero measurement noise.
#' @param noise_sd Optional nonnegative measurement noise SD in z-score units,
#'   one value or one per variable. If neither noise_sd nor reliability is
#'   supplied, assume 0.25 per variable, independently of jitter_sd. Settings
#'   retain noise_sd, reliability, noise_source, noise_description and the
#'   Euclidean noise_distance = sqrt(sum(noise_sd^2)); the source is described in settings and this help page.
#'   table$FinerThanNoise records whether mean quantization error is below this
#'   level; despite its historical name, it does not establish noise fitting.
#' @section Reading the screen plot:
#' Grey shading marks the allowed grid interval; the dotted vertical line is
#' the 5 * sqrt(n) target and the solid line the selected side. Dashed horizontal
#' lines show the noise distance on map-error panels and sparsity limits on
#' occupancy panels. Noise from reliability uses sqrt(1 - reliability) per
#' variable, then sqrt(sum(noise_sd^2)); without supplied reliability/noise_sd,
#' the level assumes noise SD 0.25 per variable. This is an assumption, not an
#' estimated reliability. The comparison is descriptive; it does not select the
#' grid or establish that the map fits noise. The level is the root mean squared
#' length of a single error vector, not a mean retest distance.
#' settings$noise_description names the actual source.
#' Metric names are printed in their panels. No subtitles or captions are added.
#' @param seed SOM seed, default 23492L. The first seed refit of each side is exactly the
#'   map [CreateClusterModel_SOM_MClust()] trains with the same seed.
#' @param som_topo,som_neigh,som_epochs SOM topology, neighbourhood function and
#'   batch epochs, matching the pipeline defaults.
#' @param min_nodes_per_variable,max_nodes_per_variable,max_nodes,max_one_person_prop,max_empty_prop,select
#'   Selection settings passed to [SOM_SelectGrid()].
#' @param low_density_n Nodes holding fewer than this many people are counted
#'   as low-density (reported, not used for selection). Default `3`.
#' @param pair_sample Number of person pairs sampled for neighbour kappa.
#' @param trust_sample,trust_k Sample size and neighbourhood size for
#'   trustworthiness and continuity.
#' @param progress Print one line per screened side.
#'
#' @return A `SOMGridScreen` object with `table` (one row per side),
#'   `refit_status` (Side, Refit, Type, Status, Error for seed and jitter fits),
#'   `table$SuccessRate_seed` and `table$SuccessRate_jitter` (shares fitted),
#'   `refits` (one row per seed refit), `pairs` (one row per pair of refits),
#'   `selection` (chosen side, floor, ceilings, reason, warnings) and
#'   `settings` and `plots$screen`. The screening figure uses one column of
#'   panels with a shared x axis and in-panel labels; its `recommended_height`
#'   attribute gives a suggested height in inches (9 inches for five panels).
#'   `plot()` returns the same figure. Use
#'   [SOM_GridDecisionTable()] for a formatted table.
#'
#' @references
#' `kohonen::supersom()` fits each candidate map.
#'
#' Wehrens R, Kruisselbrink J (2018). Flexible Self-Organizing Maps in
#' kohonen 3.0. Journal of Statistical Software, 87(7), 1-18.
#' \doi{10.18637/jss.v087.i07}
#'
#' Vesanto J, Himberg J, Alhoniemi E, Parhankangas J (2000). SOM Toolbox for
#' Matlab 5. Helsinki University of Technology, Report A57.
#'
#' Kiviluoto K (1996). Topology preservation in self-organizing maps.
#' Proceedings of the IEEE International Conference on Neural Networks, 294-299.
#'
#' Venna J, Kaski S (2001). Neighborhood preservation in nonlinear projection
#' methods: an experimental study. ICANN 2001, 485-491.
#'
#' Hennig C (2007). Cluster-wise assessment of cluster stability.
#' Computational Statistics & Data Analysis 52, 258-271.
#'
#' @section Output shares and plots:
#' table$Nodes is integer. EmptyNodeShare, OnePersonNodeShare, LowDensityNodeShare
#' and PeopleOnLowDensityShare are mean shares across refits, with corresponding
#' _SD columns. They replace misleading *Nodes and PeopleOnLowDensity names.
#' SmoothedEmptyNodeShare and SmoothedOnePersonNodeShare are weighted
#' quasibinomial predictions of node shares versus log(people per node), with
#' node count as the weight. Small nonzero predictions are expected; selection
#' uses their full precision. SOM_GridDecisionTable displays percentages to one
#' decimal. The plot is available as $plots$screen, also at
#' model$ModelInfo_SOM$grid_screen$plots$screen. Reselecting refreshes it.
#' @export
#' @seealso [SOM_SelectGrid()],
#'   [SOM_GridDecisionTable()]
SOM_ScreenGrid <- function(data, variables = NULL,
    ZScoreType = c("Center and Scale", "Center Only", "Scale Only", "ZScoreObj", "PreZScored"),
    ZScoreObject = NULL, ZScoreVars = NULL,
    sides = NULL, refits = NULL, jitter_sd = 0.25, seed = 23492L,
    som_topo = "hexagonal", som_neigh = "gaussian", som_epochs = 100L,
    min_nodes_per_variable = 3, max_nodes_per_variable = 30, max_nodes = NULL,
    max_one_person_prop = 0.10, max_empty_prop = 0.05, low_density_n = 3L,
    pair_sample = 20000L, trust_sample = 1000L, trust_k = 10L,
    select = "target", progress = FALSE, cores = 1L, reliability = NULL, noise_sd = NULL) {
  if (!is.data.frame(data)) stop("data must be a data frame.")
  ZScoreType <- match.arg(ZScoreType)
  select <- match.arg(select, "target")
  .ValidateClusterStabilityCores(cores)
  if (is.null(variables)) variables <- names(data)[vapply(data, is.numeric, logical(1))]
  if (!is.character(variables) || !length(variables) || length(setdiff(variables, names(data)))) {
    stop("variables must name columns in data.")
  }
  zmat <- if (ZScoreType == "PreZScored") {
    as.matrix(data[, if (is.null(ZScoreVars)) variables else ZScoreVars, drop = FALSE])
  } else if (ZScoreType == "ZScoreObj") {
    if (is.null(ZScoreObject) || !"ZScoreObj" %in% class(ZScoreObject)) {
      stop("ZScoreType = 'ZScoreObj' requires a valid ZScoreObj.")
    }
    as.matrix(ZScore_Project(data = data, variables = variables, parameters = ZScoreObject,
      ParameterInputType = "ZScoreObj", names_prefix = "Z_")$ZScores)
  } else {
    as.matrix(ZScore_CreateObject(data = data, variables = variables, names_prefix = "Z_",
      center = ZScoreType %in% c("Center and Scale", "Center Only"),
      scale = ZScoreType %in% c("Center and Scale", "Scale Only"))$ZScores)
  }
  zmat <- zmat[stats::complete.cases(zmat), , drop = FALSE]
  .ScreenSOMGridMatrix(zmat, sides = sides, refits = refits, jitter_sd = jitter_sd,
    seed_som = seed, som_topo = som_topo, som_neigh = som_neigh, som_epochs = som_epochs,
    min_nodes_per_variable = min_nodes_per_variable, max_nodes_per_variable = max_nodes_per_variable,
    max_nodes = max_nodes, max_one_person_prop = max_one_person_prop, max_empty_prop = max_empty_prop,
    low_density_n = low_density_n, pair_sample = pair_sample, trust_sample = trust_sample,
    trust_k = trust_k, select = select, progress = progress, cores = cores,
    reliability = reliability, noise_sd = noise_sd)
}

# Screen on an already preprocessed, complete matrix (used by the pipeline).
.ScreenSOMGridMatrix <- function(zmat, sides = NULL, refits = NULL, jitter_sd = 0.25,
    seed_som = 23492L, som_topo = "hexagonal", som_neigh = "gaussian", som_epochs = 100L,
    min_nodes_per_variable = 3, max_nodes_per_variable = 30, max_nodes = NULL,
    max_one_person_prop = 0.10, max_empty_prop = 0.05, low_density_n = 3L,
    pair_sample = 20000L, trust_sample = 1000L, trust_k = 10L,
    select = "target", progress = FALSE, cores = 1L, reliability = NULL, noise_sd = NULL) {
  if (!requireNamespace("kohonen", quietly = TRUE)) {
    stop("Package 'kohonen' is required for SOM_ScreenGrid().")
  }
  select <- match.arg(select, "target")
  .ValidateClusterStabilityCores(cores)
  zmat <- as.matrix(zmat)
  n <- nrow(zmat)
  p <- ncol(zmat)
  if (n < 10L) stop("At least 10 complete participants are required to screen SOM grids.")
  if (!is.numeric(jitter_sd) || !length(jitter_sd) || any(!is.finite(jitter_sd)) || any(jitter_sd < 0) ||
      !length(jitter_sd) %in% c(1L, p)) {
    stop("jitter_sd must be one non-negative number or one per variable.")
  }
  noise <- .SOMGridNoise(p, reliability, noise_sd)
  jitter_sd <- rep_len(jitter_sd, p)
  if (is.null(refits)) refits <- if (n > 5000L) 3L else 5L
  if (!is.numeric(refits) || length(refits) != 1L || refits < 2L) stop("refits must be at least 2.")
  refits <- as.integer(refits)

  limits <- .SOMGridLimits(n, p, min_nodes_per_variable, max_nodes_per_variable, max_nodes)
  if (is.null(sides)) {
    lo <- max(2L, min(limits$floor, limits$target) - 2L)
    hi <- max(min(max(limits$floor, limits$target) + 2L, limits$cap + 1L), limits$floor + 1L)
    sides <- seq.int(lo, hi)
    # Wide ranges: every other side, always keeping the floor, target and cap
    if (length(sides) > 9L) {
      sides <- sort(unique(c(sides[seq(1L, length(sides), by = 2L)], limits$floor, limits$target,
        limits$cap, hi)))
      sides <- sides[sides >= lo & sides <= hi]
    }
  }
  if (!is.numeric(sides) || !length(sides) || any(sides < 2) || any(sides != as.integer(sides))) {
    stop("sides must be whole numbers of at least 2.")
  }
  sides <- sort(unique(as.integer(sides)))

  set.seed(seed_som + 1L)
  pairs <- cbind(sample.int(n, pair_sample, TRUE), sample.int(n, pair_sample, TRUE))
  pairs <- pairs[pairs[, 1] != pairs[, 2], , drop = FALSE]
  idx_Trust <- sort(sample.int(n, min(as.integer(trust_sample), n)))

  per_Refit <- vector("list", length(sides))
  per_Pair <- vector("list", length(sides))
  per_Trust <- vector("list", length(sides))
  per_Status <- vector("list", length(sides))
  fit_map <- .FitSOMGridScreen
  map_quality <- .SOMGridMapQuality
  for (i in seq_along(sides)) {
    side <- sides[[i]]
    t0 <- Sys.time()
    seed_Maps <- .ClusterParallelMap(seq_len(refits), function(r) tryCatch({
      m <- fit_map(zmat, side, seed_som + r - 1L, som_topo, som_neigh, som_epochs)
      list(quality = map_quality(m, zmat, low_density_n), pts = m$grid$pts)
    }, error = function(e) e), cores = cores)
    valid_seed <- !vapply(seed_Maps, inherits, logical(1), "error")
    if (!any(valid_seed)) stop("All SOM grid-screen refits failed for side ", side,
      ": ", conditionMessage(seed_Maps[[1]]))
    first_valid <- which(valid_seed)[1]
    pts <- seed_Maps[[first_valid]]$pts
    gd <- as.matrix(stats::dist(pts))
    set.seed(seed_som + 2L)
    per_Trust[[i]] <- dplyr::tibble(Side = side,
      !!!as.list(.SOMGridTrustContinuity(zmat, seed_Maps[[first_valid]]$quality$bmu, pts, idx_Trust, trust_k)))
    jitter_Bmu <- .ClusterParallelMap(seq_len(refits), function(r) tryCatch({
      set.seed(seed_som + 5000L + r)
      zj <- zmat + sweep(matrix(stats::rnorm(n * p), n, p), 2, jitter_sd, "*")
      m <- fit_map(zj, side, seed_som + 1000L + r, som_topo, som_neigh, som_epochs)
      map_quality(m, zmat, low_density_n)$bmu   # people placed by their real scores
    }, error = function(e) e), cores = cores)
    valid_jitter <- !vapply(jitter_Bmu, inherits, logical(1), "error")
    per_Status[[i]] <- dplyr::bind_rows(lapply(c("seed", "jitter"), function(type) {
      results <- if (type == "seed") seed_Maps else jitter_Bmu
      valid <- if (type == "seed") valid_seed else valid_jitter
      dplyr::tibble(Side = side, Refit = seq_len(refits), Type = type,
        Status = ifelse(valid, "success", "failed"),
        Error = vapply(results, function(x) if (inherits(x, "error")) conditionMessage(x) else NA_character_, character(1)))
    }))
    ij <- utils::combn(refits, 2)
    per_Refit[[i]] <- dplyr::bind_cols(dplyr::tibble(Side = side, Refit = seq_len(refits)),
      dplyr::as_tibble(do.call(rbind, lapply(seed_Maps, function(x) if (inherits(x, "error"))
        seed_Maps[[first_valid]]$quality$metrics * NA_real_ else x$quality$metrics))))
    # Seed-only refits often converge to the same arrangement (batch training starts with a map-wide
    # neighbourhood), so kappa across seeds is lumpy; jitter kappa is the smoother stability measure.
    per_Pair[[i]] <- dplyr::tibble(Side = side, PairA = ij[1, ], PairB = ij[2, ],
      KappaSeed = apply(ij, 2, function(x) if (!all(valid_seed[x])) NA_real_ else .SOMGridNeighbourKappa(seed_Maps[[x[1]]]$quality$bmu,
        seed_Maps[[x[2]]]$quality$bmu, gd, pairs)),
      KappaJitter = apply(ij, 2, function(x) if (!all(valid_jitter[x])) NA_real_ else .SOMGridNeighbourKappa(jitter_Bmu[[x[1]]],
        jitter_Bmu[[x[2]]], gd, pairs)))
    if (isTRUE(progress)) {
      message(sprintf("SOM grid screen: %d x %d done (%.1f s)", side, side,
        as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
  df_Refits <- dplyr::bind_rows(per_Refit)
  df_Pairs <- dplyr::bind_rows(per_Pair)
  df_Status <- dplyr::bind_rows(per_Status)
  success_rates <- df_Status %>% dplyr::group_by(.data$Side, .data$Type) %>%
    dplyr::summarise(SuccessRate = mean(Status == "success"), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = "Type", values_from = "SuccessRate", names_prefix = "SuccessRate_")

  df_Table <- df_Refits %>%
    dplyr::group_by(.data$Side) %>%
    dplyr::summarise(dplyr::across(-dplyr::all_of("Refit"), list(Mean = function(x) mean(x, na.rm = TRUE), SD = function(x) stats::sd(x, na.rm = TRUE))), .groups = "drop") %>%
    dplyr::left_join(df_Pairs %>% dplyr::group_by(.data$Side) %>%
      dplyr::summarise(KappaSeed_SD = stats::sd(.data$KappaSeed, na.rm = TRUE), KappaSeed = mean(.data$KappaSeed, na.rm = TRUE),
        KappaJitter_SD = stats::sd(.data$KappaJitter, na.rm = TRUE), KappaJitter = mean(.data$KappaJitter, na.rm = TRUE),
        .groups = "drop"), by = "Side") %>%
    dplyr::left_join(dplyr::bind_rows(per_Trust), by = "Side") %>%
    dplyr::left_join(success_rates, by = "Side") %>%
    dplyr::mutate(Nodes = as.integer(.data$Side^2), PeoplePerNode = n / .data$Nodes, .after = "Side") %>%
    dplyr::rename_with(~ sub("_Mean$", "", .x)) %>%
    dplyr::mutate(
      SmoothedOnePersonNodeShare = .SOMGridSmoothSparse(df_Refits, "OnePersonNodeShare", n, .data$Side),
      SmoothedEmptyNodeShare = .SOMGridSmoothSparse(df_Refits, "EmptyNodeShare", n, .data$Side))

  out <- list(table = df_Table, refits = df_Refits, pairs = df_Pairs,
    refit_status = df_Status,
    settings = list(n = n, p = p, variables = colnames(zmat), refits = refits, cores = cores, jitter_sd = jitter_sd,
      seed_som = seed_som, som_topo = som_topo, som_neigh = som_neigh, som_epochs = som_epochs,
      low_density_n = low_density_n, pair_sample = nrow(pairs), trust_sample = length(idx_Trust),
      trust_k = trust_k, noise_sd = noise$noise_sd, reliability = reliability,
      noise_source = noise$source, noise_description = noise$description))
  class(out) <- "SOMGridScreen"
  SOM_SelectGrid(out, min_nodes_per_variable = min_nodes_per_variable,
    max_nodes_per_variable = max_nodes_per_variable, max_nodes = max_nodes,
    max_one_person_prop = max_one_person_prop, max_empty_prop = max_empty_prop,
    select = select)
}

#' Choose a SOM grid size from a grid screen
#'
#' @description Applies the map-only selection rule to a [SOM_ScreenGrid()]
#'   result. Thresholds can be changed and the choice redone without refitting
#'   any maps.
#'
#'   \enumerate{
#'     \item Floor: `min_nodes_per_variable` nodes per clustering variable
#'       (default 3), so the mixture step has enough nodes to estimate spread in
#'       every dimension.
#'     \item Ceiling: the smallest of
#'       \itemize{
#'         \item the sparsity ceiling: the largest side before the smoothed
#'           one-person share exceeds `max_one_person_prop` or the smoothed empty
#'           share exceeds `max_empty_prop`;
#'         \item the effective cap: the larger of `max_nodes_per_variable * p`
#'           (default 30 nodes per variable) and the rounded target grid's node
#'           count, limited by `max_nodes` only when explicitly supplied. The
#'           per-variable cap can never block the 5 * sqrt(n) target.
#'       }
#'     \item Choice: the 5 * sqrt(n) target (Vesanto et al., 2000), moved into
#'       the allowed range. A floor above the ceiling errors; supply explicit
#'       dimensions or revise the screen settings.
#'   }
#'
#'   The chosen map is also checked: a warning is given if its topographic error
#'   is high compared with the other sides screened (a folded map), or if its
#'   trustworthiness is below 0.80.
#'
#' @param x A `SOMGridScreen` object.
#' @param min_nodes_per_variable Floor, in nodes per clustering variable.
#' @param max_nodes_per_variable Nominal cap in nodes per variable (default 30).
#'   The effective cap is max(max_nodes_per_variable * p, target grid nodes),
#'   so it never blocks the rounded 5 * sqrt(n) target. For n = 18000 and
#'   p = 15, the 26 by 26 target is allowed despite 30 * 15 = 450.
#'   An explicit max_nodes may still reduce that cap.
#' @param max_nodes Optional absolute cap on the number of nodes.
#' @param max_one_person_prop Largest allowed smoothed share of one-person nodes.
#' @param max_empty_prop Largest allowed smoothed share of empty nodes.
#' @param noise_sd Measurement noise SD in z-score units (scalar or one per
#'   variable). Mutually exclusive with reliability. NULL retains a screen's
#'   resolved measurement noise, or assumes 0.25 per variable for older screens.
#' @param reliability Optional reliability in between zero and one, scalar or one per variable.
#'   Uses noise_sd = sqrt(1 - reliability) for the diagnostic, not refit jitter.
#'   The source is recorded in settings; plot reference lines are described below.
#' @param select Selection rule; only `"target"` is supported.
#'
#' @details The 5 * sqrt(n) target is clamped to the floor and the minimum
#'   sparsity and node-cap ceiling. Stability and the comparison of mean
#'   quantization error with the noise level are descriptive only. A floor
#'   above the ceiling errors. selection$ceilings reports every limit and
#'   selection$ceiling_binding identifies the binding limit.
#' @return The screen with updated `table` pass/fail columns and `selection`.
#' @param seed Default 23492L; accepted for a consistent screen interface.
#'   Selection uses the already fitted screen and is deterministic.
#' @export
#' @seealso [SOM_ScreenGrid()],
#'   [SOM_GridDecisionTable()]
SOM_SelectGrid <- function(x, min_nodes_per_variable = 3, max_nodes_per_variable = 30,
    max_nodes = NULL, max_one_person_prop = 0.10, max_empty_prop = 0.05,
    noise_sd = NULL, select = "target", seed = 23492L, reliability = NULL) {
  if (!inherits(x, "SOMGridScreen")) stop("x must be a SOMGridScreen object from SOM_ScreenGrid().")
  select <- match.arg(select, "target")
  for (nm in c("min_nodes_per_variable", "max_nodes_per_variable", "max_one_person_prop", "max_empty_prop")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0) stop(nm, " must be one positive number.")
  }
  if (max_nodes_per_variable < min_nodes_per_variable) {
    stop("max_nodes_per_variable must be at least min_nodes_per_variable.")
  }
  n <- x$settings$n
  p <- x$settings$p
  limits <- .SOMGridLimits(n, p, min_nodes_per_variable, max_nodes_per_variable, max_nodes)
  if (is.null(reliability) && is.null(noise_sd)) {
    if (identical(x$settings$noise_source, "reliability")) reliability <- x$settings$reliability else
      if (identical(x$settings$noise_source, "explicit")) noise_sd <- x$settings$noise_sd
  }
  noise <- .SOMGridNoise(p, reliability, noise_sd)
  noise_Distance <- sqrt(sum(noise$noise_sd^2))
  df_Table <- x$table %>%
    dplyr::mutate(
      PassFloor = .data$Side >= limits$floor,
      PassSparsity = .data$SmoothedOnePersonNodeShare <= max_one_person_prop & .data$SmoothedEmptyNodeShare <= max_empty_prop,
      FinerThanNoise = .data$QuantizationError < noise_Distance,
      PassCap = .data$Side <= limits$cap)

  fail_Sparse <- df_Table$Side[!df_Table$PassSparsity]
  ceil_Sparse <- if (length(fail_Sparse)) min(fail_Sparse) - 1L else Inf
  ceilings <- c(sparsity = ceil_Sparse, cap = limits$cap)
  side_Ceiling <- as.integer(min(ceilings))
  binding <- names(ceilings)[which.min(ceilings)]
  lab <- c(sparsity = "sparsity",
    cap = sprintf("target-preserving %g-nodes-per-variable cap", max_nodes_per_variable),
    screened_range = "screened-range")[[binding]]
  if (binding == "cap" && !is.null(max_nodes) && floor(sqrt(max_nodes)) < floor(sqrt(max(max_nodes_per_variable * p, limits$target^2)))) {
    lab <- sprintf("%g-node cap", max_nodes)
  }

  warn <- character()
  if (limits$floor > side_Ceiling) {
    stop(sprintf("No feasible grid: variable floor %d exceeds the %s ceiling %d; change screen limits or supply explicit dimensions.", limits$floor, lab, side_Ceiling), call. = FALSE)
  }
  lo <- limits$floor
  hi <- side_Ceiling
  side_Chosen <- as.integer(if (select == "target") min(max(limits$target, lo), hi) else hi)
  reason <- if (select == "largest_feasible") {
    sprintf("Largest side in the allowed range (%s ceiling).", lab)
  } else if (side_Chosen == limits$target) {
    sprintf("The 5 * sqrt(n) target (%d x %d) lies inside the allowed range %d x %d to %d x %d.",
      limits$target, limits$target, lo, lo, hi, hi)
  } else if (side_Chosen < limits$target) {
    sprintf("The 5 * sqrt(n) target (%d x %d) was moved down to the %s ceiling (%d x %d).",
      limits$target, limits$target, lab, side_Chosen, side_Chosen)
  } else {
    sprintf("The 5 * sqrt(n) target (%d x %d) was moved up to the variable floor (%d x %d).",
      limits$target, limits$target, side_Chosen, side_Chosen)
  }
  if (binding == "screened_range" && side_Chosen == side_Ceiling) {
    warn <- c(warn, "The ceiling is the largest side screened; screen larger sides to find the real ceiling.")
  }
  if (!side_Chosen %in% df_Table$Side) {
    warn <- c(warn, sprintf("The chosen side (%d x %d) was not screened; its map checks are unavailable.",
      side_Chosen, side_Chosen))
  } else {
    row <- df_Table[df_Table$Side == side_Chosen, , drop = FALSE]
    te <- df_Table$TopographicError
    if (nrow(df_Table) >= 3L && row$TopographicError > 0.05 &&
        row$TopographicError > stats::median(te) + 2 * stats::mad(te, constant = 1) + 0.02) {
      warn <- c(warn, sprintf("Topographic error on the chosen map (%.2f) is high compared with the other sides screened: the map may be folded.",
        row$TopographicError))
    }
    if (is.finite(row$Trustworthiness) && row$Trustworthiness < 0.80) {
      warn <- c(warn, sprintf("Trustworthiness on the chosen map is %.2f (< 0.80): neighbours on the map are often not neighbours in the data.",
        row$Trustworthiness))
    }
  }
  x$table <- df_Table %>% dplyr::mutate(Chosen = .data$Side == side_Chosen)
  x$selection <- list(side = side_Chosen, floor = limits$floor, ceiling = side_Ceiling,
    ceiling_binding = binding, ceiling_label = lab, ceilings = ceilings, target = limits$target,
    allowed = c(lo, hi), rule = select, reason = reason, warnings = warn)
  x$settings <- utils::modifyList(x$settings, list(noise_distance = noise_Distance, noise_sd = noise$noise_sd,
    reliability = reliability, noise_source = noise$source, noise_description = noise$description,
    min_nodes_per_variable = min_nodes_per_variable, max_nodes_per_variable = max_nodes_per_variable,
    max_nodes = max_nodes, max_one_person_prop = max_one_person_prop, max_empty_prop = max_empty_prop))
  for (w in warn) warning(w, call. = FALSE)
  x$plots["screen"] <- list(tryCatch(.SOMGridScreenPlot(x), error = function(e) {
    warning("Could not build screen plot: ", conditionMessage(e), call. = FALSE)
    NULL
  }))
  x
}

#' @export
print.SOMGridScreen <- function(x, ...) {
  s <- x$selection
  cat(sprintf("SOM grid screen: n = %d, %d variables, %d refits per side (seed, and seed + jitter SD %s)\n",
    x$settings$n, x$settings$p, x$settings$refits,
    paste(unique(round(x$settings$jitter_sd, 2)), collapse = "/")))
  cat(sprintf("Allowed %d x %d to %d x %d (floor: %g nodes per variable; ceiling: %s). Chosen: %d x %d.\n%s\n",
    s$allowed[[1]], s$allowed[[1]], s$allowed[[2]], s$allowed[[2]], x$settings$min_nodes_per_variable,
    s$ceiling_label, s$side, s$side, s$reason))
  if (length(s$warnings)) cat(paste0("! ", s$warnings, collapse = "\n"), "\n")
  cat("See $plots$screen, plot() and SOM_GridDecisionTable(); change thresholds with SOM_SelectGrid().\n")
  invisible(x)
}

#' Formatted decision table for a SOM grid screen
#'
#' @description Review the candidate map sizes from [SOM_ScreenGrid()]. Check how many
#' nodes are empty or contain only one participant before selecting a grid.
#'
#' @param x A `SOMGridScreen` object.
#' @return A data frame with one row per screened side: map measures and
#'   pass/fail on selection criteria and a descriptive noise comparison.
#' @export
#' @seealso [SOM_ScreenGrid()],
#'   [SOM_SelectGrid()]
SOM_GridDecisionTable <- function(x) {
  if (!inherits(x, "SOMGridScreen")) stop("x must be a SOMGridScreen object from SOM_ScreenGrid().")
  pct <- function(v) sprintf("%.1f%%", 100 * v)
  tick <- function(v) ifelse(v, "\u2713", "\u2717")
  t <- x$table
  data.frame(
    Grid = paste0(t$Side, " x ", t$Side),
    `People per node` = round(t$PeoplePerNode, 1),
    `Variance captured` = round(t$VarianceCaptured, 3),
    `Quantization error` = round(t$QuantizationError, 2),
    `Topographic error` = round(t$TopographicError, 2),
    Trustworthiness = round(t$Trustworthiness, 3),
    Continuity = round(t$Continuity, 3),
    Empty = pct(t$SmoothedEmptyNodeShare),
    `One-person` = pct(t$SmoothedOnePersonNodeShare),
    `Low-density` = pct(t$LowDensityNodeShare),
    `Kappa jitter` = round(t$KappaJitter, 2),
    `Kappa seeds` = round(t$KappaSeed, 2),
    Floor = tick(t$PassFloor),
    Sparsity = tick(t$PassSparsity),
    `QE below noise level` = ifelse(t$FinerThanNoise, "Yes", "No"),
    `Under cap` = tick(t$PassCap),
    Chosen = ifelse(t$Chosen, "\u25c0", ""),
    check.names = FALSE)
}

#' Plot a SOM grid screen
#' @description `r lifecycle::badge("superseded")`
#'
#'   `plot()` is superseded by `x$plots$screen`.
#' @param x A `SOM_ScreenGrid()` result.
#' @param ncol Number of panel columns (default 1).
#' @param base_size Base font size; labels scale with it (default 10).
#' @param ... Unused.
#' @return A ggplot.
#' @export
#' @seealso [SOM_ScreenGrid()],
#'   [SOM_SelectGrid()]
plot.SOMGridScreen <- function(x, ncol = 1, base_size = 10, ...) {
  if (!is.null(x$plots)) return(x$plots$screen)
  .SOMGridScreenPlot(x, ncol = ncol, base_size = base_size)
}

.SOMGridScreenPlot <- function(x, ncol = 1, base_size = 10) {
  rel <- base_size / 10
  pal <- unname(SciDataPalette()[c("Navy", "Orange", "Emerald", "Cranberry", "Plum")])
  s <- x$selection
  lev <- c("Resolution: variance captured", "Map error (dashed = noise reference)",
    "Neighbourhood preservation", "Sparse nodes (dashed = caps)", "Stability (neighbour kappa)")
  long <- function(df, cols) {
    dplyr::bind_rows(lapply(names(cols), function(nm)
      dplyr::tibble(Side = df$Side, Measure = nm, Value = df[[cols[[nm]]]])))
  }
  df <- dplyr::bind_rows(
    long(x$refits, c(`Variance captured` = "VarianceCaptured", `Quantization error` = "QuantizationError",
      `Topographic error` = "TopographicError", Empty = "EmptyNodeShare", `One person` = "OnePersonNodeShare",
      `Low density` = "LowDensityNodeShare")),
    long(x$table, c(Trustworthiness = "Trustworthiness", Continuity = "Continuity")),
    long(x$pairs, c(`Across seeds` = "KappaSeed", `With jitter` = "KappaJitter"))) %>%
    dplyr::mutate(Panel = factor(dplyr::case_when(
      .data$Measure == "Variance captured" ~ lev[1],
      .data$Measure %in% c("Quantization error", "Topographic error") ~ lev[2],
      .data$Measure %in% c("Trustworthiness", "Continuity") ~ lev[3],
      .data$Measure %in% c("Empty", "One person", "Low density") ~ lev[4],
      TRUE ~ lev[5]), levels = lev))
  df_Mean <- df %>%
    dplyr::group_by(.data$Panel, .data$Measure, .data$Side) %>%
    dplyr::summarise(Mean = mean(.data$Value, na.rm = TRUE),
      Lo = stats::quantile(.data$Value, .25, na.rm = TRUE),
      Hi = stats::quantile(.data$Value, .75, na.rm = TRUE), .groups = "drop") %>%
    dplyr::group_by(.data$Panel) %>%
    dplyr::mutate(Colour = pal[as.integer(factor(.data$Measure))]) %>%
    dplyr::ungroup()
  df_Lab <- df_Mean %>% dplyr::group_by(.data$Panel, .data$Measure) %>%
    dplyr::filter(.data$Side == max(.data$Side)) %>% dplyr::ungroup()
  df_Ref <- dplyr::tibble(Panel = factor(lev[c(2, 4, 4)], levels = lev),
    y = c(x$settings$noise_distance, x$settings$max_one_person_prop, x$settings$max_empty_prop))
  rng <- range(df$Side)
  label_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(data = df_Lab, ggplot2::aes(label = .data$Measure, colour = I(.data$Colour)),
      hjust = 0, direction = "y", nudge_x = .04 * diff(rng) + .2, xlim = c(rng[2] + .2, NA),
      size = 2.7 * rel, segment.colour = NA, min.segment.length = Inf, box.padding = .1)
  } else {
    ggplot2::geom_text(data = df_Lab, ggplot2::aes(label = .data$Measure, colour = I(.data$Colour)),
      hjust = 0, nudge_x = .3, size = 2.7 * rel)
  }
  plot <- ggplot2::ggplot(df_Mean, ggplot2::aes(.data$Side, .data$Mean, group = .data$Measure,
    text = FormatPlotTooltip(Measure = .data$Measure, Side = .data$Side, Mean = .data$Mean,
      `First quartile` = .data$Lo, `Third quartile` = .data$Hi))) +
    ggplot2::annotate("rect", xmin = s$allowed[[1]] - .5, xmax = s$allowed[[2]] + .5,
      ymin = -Inf, ymax = Inf, fill = "grey93") +
    ggplot2::geom_vline(xintercept = s$target, colour = "grey60", linetype = 3) +
    ggplot2::geom_vline(xintercept = s$side, colour = "grey25", linewidth = .6) +
    ggplot2::geom_hline(data = df_Ref, ggplot2::aes(yintercept = .data$y), linetype = 2, colour = "grey55") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$Lo, ymax = .data$Hi, fill = I(.data$Colour)), alpha = .15) +
    ggplot2::geom_line(ggplot2::aes(colour = I(.data$Colour)), linewidth = .8) +
    ggplot2::geom_point(ggplot2::aes(colour = I(.data$Colour)), size = 1.2) +
    label_layer +
    ggplot2::facet_wrap(~Panel, scales = "free_y", ncol = ncol) +
    ggplot2::scale_x_continuous(
      breaks = function(l) { b <- unique(round(pretty(rng, n = 5))); b[b >= rng[1] & b <= rng[2]] },
      labels = function(b) paste0(b, " x ", b),
      expand = ggplot2::expansion(add = c(.3, .3 + diff(rng) * .55))) +
    ggplot2::labs(x = "SOM grid size", y = NULL) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(size = 7 * rel), axis.title.x = ggplot2::element_text(size = 8 * rel))
  attr(plot, "recommended_height") <- 1.5 * ceiling(length(unique(df_Mean$Panel)) / ncol) + 1.5
  plot
}

# ---- Internals ---------------------------------------------------------------------------------

.SOMGridLimits <- function(n, p, min_nodes_per_variable, max_nodes_per_variable, max_nodes) {
  target <- as.integer(max(2L, round(sqrt(5 * sqrt(n)))))
  cap <- max(floor(sqrt(max_nodes_per_variable * p)), target)
  if (!is.null(max_nodes)) {
    if (!is.numeric(max_nodes) || length(max_nodes) != 1L || !is.finite(max_nodes) || max_nodes < 4) {
      stop("max_nodes must be NULL or one number of at least 4.")
    }
    cap <- min(cap, floor(sqrt(max_nodes)))
  }
  list(target = target,
    floor = as.integer(max(2L, ceiling(sqrt(min_nodes_per_variable * p)))),
    cap = as.integer(max(2L, cap)))
}

# Same training as FitSOMForGrid() in CreateClusterModel_SOM_MClust(): seeded sample of people as the
# initial node prototypes, batch supersom.
.FitSOMGridScreen <- function(zmat, side, seed, som_topo, som_neigh, som_epochs) {
  grid <- kohonen::somgrid(xdim = side, ydim = side, topo = som_topo, neighbourhood.fct = som_neigh)
  set.seed(seed)
  init <- zmat[sample.int(nrow(zmat), nrow(grid$pts), replace = nrow(zmat) < nrow(grid$pts)), , drop = FALSE]
  kohonen::supersom(list(zmat), grid = grid, init = list(init), mode = "batch",
    rlen = som_epochs, keep.data = FALSE, cores = 1L)
}

.SOMGridMapQuality <- function(m, zmat, low_density_n) {
  C <- as.matrix(if (is.list(m$codes)) m$codes[[1]] else m$codes)
  d2 <- pmax(outer(rowSums(zmat^2), rowSums(C^2), "+") - 2 * tcrossprod(zmat, C), 0)
  ord <- t(apply(d2, 1, function(v) order(v)[1:2]))
  bmu <- ord[, 1]
  gd <- as.matrix(stats::dist(m$grid$pts))
  hits <- tabulate(bmu, nrow(C))
  d_bmu <- d2[cbind(seq_len(nrow(zmat)), bmu)]
  list(bmu = bmu, metrics = c(
    QuantizationError = mean(sqrt(d_bmu)),
    VarianceCaptured = 1 - mean(d_bmu) / sum(apply(zmat, 2, stats::var)),
    TopographicError = mean(gd[cbind(bmu, ord[, 2])] > 1.01),
    EmptyNodeShare = mean(hits == 0),
    OnePersonNodeShare = mean(hits == 1),
    LowDensityNodeShare = mean(hits > 0 & hits < low_density_n),
    PeopleOnLowDensityShare = mean(hits[bmu] < low_density_n)))
}

# Cohen's kappa on "same or adjacent node" for sampled pairs of people; kappa removes the chance agreement
# that grows on small maps.
.SOMGridNeighbourKappa <- function(bmu_a, bmu_b, gd, pairs) {
  A <- gd[cbind(bmu_a[pairs[, 1]], bmu_a[pairs[, 2]])] < 1.01
  B <- gd[cbind(bmu_b[pairs[, 1]], bmu_b[pairs[, 2]])] < 1.01
  pe <- mean(A) * mean(B) + (1 - mean(A)) * (1 - mean(B))
  if (pe >= 1) return(NA_real_)
  (mean(A == B) - pe) / (1 - pe)
}

# Trustworthiness and continuity (Venna & Kaski 2001); map position = grid coordinates of the node,
# ties within a node broken by tiny noise.
.SOMGridTrustContinuity <- function(zmat, bmu, pts, idx, k) {
  m <- length(idx)
  k <- min(as.integer(k), floor((m - 1) / 3))
  if (k < 1L) return(c(Trustworthiness = NA_real_, Continuity = NA_real_))
  Dd <- as.matrix(stats::dist(zmat[idx, , drop = FALSE]))
  Dm <- as.matrix(stats::dist(pts[bmu[idx], , drop = FALSE] + matrix(stats::rnorm(2 * m, 0, 1e-3), m)))
  diag(Dd) <- Inf
  diag(Dm) <- Inf
  Rd <- t(apply(Dd, 1, rank))
  Rm <- t(apply(Dm, 1, rank))
  Nd <- Rd <= k
  Nm <- Rm <= k
  scale <- 2 / (m * k * (2 * m - 3 * k - 1))
  c(Trustworthiness = 1 - scale * sum((Rd - k)[Nm & !Nd]),
    Continuity = 1 - scale * sum((Rm - k)[Nd & !Nm]))
}

# Sparse-node shares are noisy per side, so a hard cap would flip between neighbouring sides. One smooth
# curve across all sides and refits: logit(share) ~ log(people per node), weighted by node count.
.SOMGridSmoothSparse <- function(df_Refits, measure, n, sides_out) {
  d <- data.frame(y = df_Refits[[measure]], w = df_Refits$Side^2, x = log(n / df_Refits$Side^2))
  d <- d[is.finite(d$y), , drop = FALSE]
  if (all(d$y == 0)) return(rep(0, length(sides_out)))
  if (length(unique(d$x)) < 2L) return(rep(mean(d$y), length(sides_out)))
  fit <- suppressWarnings(stats::glm(y ~ x, family = stats::quasibinomial(), weights = d$w, data = d))
  as.numeric(stats::predict(fit, newdata = data.frame(x = log(n / sides_out^2)), type = "response"))
}

# Warning for candidate k with fewer than candidate_min_nodes_per_cluster nodes each on a fixed map
.WarnSOMNodesPerCluster <- function(n_nodes, k_values, candidate_min_nodes_per_cluster) {
  if (is.null(candidate_min_nodes_per_cluster)) return(invisible(integer()))
  low <- sort(unique(k_values[n_nodes / k_values < candidate_min_nodes_per_cluster]))
  if (length(low)) {
    warning(sprintf(paste0("The %d-node map gives fewer than %g SOM nodes per cluster for k = %s. ",
      "Interpret these candidates cautiously, or use a larger grid."),
      n_nodes, candidate_min_nodes_per_cluster, paste(low, collapse = ", ")), call. = FALSE)
  }
  invisible(low)
}


#' Resolve measurement noise independently of stability jitter
#' @param p Number of fitting variables.
#' @param reliability NULL, one reliability in between zero and one, or one per variable.
#' @param noise_sd NULL, one nonnegative measurement SD, or one per variable.
#' @return List with resolved noise_sd, source (assumed/explicit/reliability)
#'   and description for screen settings.
#' @noRd
.SOMGridNoise <- function(p, reliability = NULL, noise_sd = NULL) {
  if (!is.null(reliability) && !is.null(noise_sd)) stop("Supply reliability or noise_sd, not both.", call. = FALSE)
  Validate <- function(values, name, upper = Inf) {
    if (!is.numeric(values) || !length(values) %in% c(1L, p) || any(!is.finite(values)) ||
        any(values < 0 | values > upper)) stop(name, " must be one finite value or one per variable, in ",
          if (is.finite(upper)) "[0,1]." else "[0, Inf).", call. = FALSE)
    rep_len(values, p)
  }
  if (!is.null(reliability)) {
    sd <- sqrt(1 - Validate(reliability, "reliability", 1))
    return(list(noise_sd = sd, source = "reliability",
      description = "noise level from reliability: noise SD = sqrt(1 - reliability) per variable"))
  }
  if (!is.null(noise_sd)) return(list(noise_sd = Validate(noise_sd, "noise_sd"), source = "explicit",
    description = "noise level from supplied measurement noise SD (z-score units)"))
  list(noise_sd = rep(.25, p), source = "assumed", description = "assumed noise SD 0.25 per variable")
}
