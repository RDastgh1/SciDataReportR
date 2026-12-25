# Internal constants define the evidence-aware mapping in one place so the
# scale can be refined later without changing the public API.
.pvalue_warp_breaks <- c(1, 0.10, 0.05, 0.01, 0.001, 1e-5, 1e-8)
.pvalue_warp_positions <- c(0, 0.16, 0.32, 0.56, 0.75, 0.90, 1)


# Convert raw p-values to threshold-aware positions between zero and one.
.warp_pvalues <- function(p_values) {
  evidence <- -log10(p_values)
  evidence_breaks <- -log10(.pvalue_warp_breaks)

  stats::approx(
    x = evidence_breaks,
    y = .pvalue_warp_positions,
    xout = evidence,
    rule = 2,
    ties = "ordered"
  )$y
}


# Convert threshold-aware positions back to raw p-values. The inverse is
# required so ggplot2 can construct a guide in the same coordinate system as
# the palette while continuing to display raw p-value labels.
.unwarp_pvalues <- function(positions) {
  evidence_breaks <- -log10(.pvalue_warp_breaks)

  evidence <- stats::approx(
    x = .pvalue_warp_positions,
    y = evidence_breaks,
    xout = positions,
    rule = 2,
    ties = "ordered"
  )$y

  10^(-evidence)
}


# Use a genuine scale transformation so both the palette and colorbar use the
# threshold-aware coordinates. A rescaler alone only warps palette lookup and
# leaves guide ticks compressed in raw p-value space.
.pvalue_transform <- function() {
  scales::new_transform(
    name = "pvalue_warp",
    transform = .warp_pvalues,
    inverse = .unwarp_pvalues,
    breaks = function(limits) .pvalue_warp_breaks,
    format = .format_pvalue_labels,
    domain = c(0, 1)
  )
}


# Reduce saturation only above p = 0.05 while preserving the underlying hue
# and restoring full saturation at the significance threshold.
.desaturate_pvalue_colors <- function(colors, positions) {
  threshold_position <- .warp_pvalues(0.05)

  saturation_multiplier <- rep(1, length(positions))
  nonsignificant <- !is.na(positions) & positions < threshold_position

  saturation_multiplier[nonsignificant] <-
    0.20 +
    0.80 * (
      positions[nonsignificant] / threshold_position
    )

  rgb_values <- grDevices::col2rgb(
    colors,
    alpha = TRUE
  )

  hsv_values <- grDevices::rgb2hsv(
    rgb_values[1:3, , drop = FALSE],
    maxColorValue = 255
  )

  hsv_values["s", ] <-
    hsv_values["s", ] * saturation_multiplier

  grDevices::hsv(
    h = hsv_values["h", ],
    s = hsv_values["s", ],
    v = hsv_values["v", ],
    alpha = rgb_values["alpha", ] / 255
  )
}


# Build the palette shared by the fill and color scales.
.pvalue_palette <- function(palette, direction) {
  palette <- match.arg(
    palette,
    choices = c("inferno", "viridis")
  )

  base_colors <- switch(
    palette,
    inferno = viridisLite::inferno(
      n = 256,
      direction = direction
    ),
    viridis = viridisLite::viridis(
      n = 256,
      direction = direction
    )
  )

  color_function <- grDevices::colorRampPalette(
    colors = base_colors,
    space = "Lab"
  )

  function(x) {
    missing_positions <- is.na(x)

    x <- pmin(
      pmax(x, 0),
      1
    )

    color_index <- round(x * 255) + 1
    colors <- color_function(256)[color_index]

    colors <- .desaturate_pvalue_colors(
      colors = colors,
      positions = x
    )

    colors[missing_positions] <- NA_character_
    colors
  }
}


# Format raw p-values rather than transformed evidence values in the legend.
.format_pvalue_labels <- function(x) {
  vapply(
    x,
    FUN.VALUE = character(1),
    function(value) {
      if (is.na(value)) {
        return(NA_character_)
      }

      if (value == 0) {
        return("0")
      }

      if (value >= 0.001) {
        return(
          format(
            value,
            scientific = FALSE,
            trim = TRUE,
            digits = 3
          )
        )
      }

      format(
        value,
        scientific = TRUE,
        trim = TRUE,
        digits = 1
      )
    }
  )
}


# Shared construction prevents color and fill scales from drifting apart.
.scale_pvalue <- function(
    aesthetics,
    palette,
    direction,
    name,
    breaks,
    labels,
    limits,
    na.value,
    guide,
    ...) {

  palette <- match.arg(
    palette,
    choices = c("inferno", "viridis")
  )

  if (
    !is.numeric(direction) ||
    length(direction) != 1 ||
    is.na(direction) ||
    !direction %in% c(-1, 1)
  ) {
    stop(
      "`direction` must be either -1 or 1.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(limits) ||
    length(limits) != 2 ||
    anyNA(limits) ||
    any(!is.finite(limits)) ||
    any(limits <= 0) ||
    limits[1] >= limits[2]
  ) {
    stop(
      paste0(
        "`limits` must be a numeric vector containing two finite, ",
        "positive values in increasing order. Received: ",
        paste(limits, collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }

  if (is.null(guide)) {
    guide <- ggplot2::guide_colourbar(
      theme = ggplot2::theme(
        legend.key.height = grid::unit(70, "mm")
      )
    )
  }

  ggplot2::continuous_scale(
    aesthetics = aesthetics,
    palette = .pvalue_palette(
      palette = palette,
      direction = direction
    ),
    name = name,
    breaks = breaks,
    labels = labels,
    limits = limits,
    transform = .pvalue_transform(),
    oob = scales::squish,
    na.value = na.value,
    guide = guide,
    ...
  )
}

#' Color and fill scales for p-values
#'
#' @name PValueScales
#' @description
#' Use `scale_color_pvalue()` for points and lines and `scale_fill_pvalue()`
#' for bars and heatmap cells. Supply p-values on their original scale.
#' The color scale gives more space to values near 0.05, 0.01 and 0.001.
#' Colors become less saturated above 0.05.
#'
#' @param palette Either `"inferno"` or `"viridis"`.
#' @param direction With `-1`, smaller p-values have darker colors. Use `1`
#'   to reverse the palette.
#' @param name Legend title.
#' @param breaks P-values to show on the legend.
#' @param labels Function or character vector for the legend labels.
#' @param limits Range of p-values. Values outside the range use the color
#'   at the nearest limit.
#' @param na.value Color for missing values.
#' @param guide Legend guide. The default is a taller color bar.
#'   Use `"colourbar"` for the standard ggplot2 color bar.
#' @param ... Additional arguments to `ggplot2::continuous_scale()`.
#' @return A continuous ggplot2 scale.
#'
#' @references
#' Both scales use `ggplot2::continuous_scale()`.
#'
#' Wickham H (2016). ggplot2: Elegant Graphics for Data Analysis.
#' Springer-Verlag New York. ISBN 978-3-319-24277-4.
#' \doi{10.1007/978-3-319-24277-4}
#'
#' @examples
#' df_Results <- data.frame(
#'   Measure = c("Age", "Education", "Visit"),
#'   Estimate = c(-0.4, 0.3, 0.1),
#'   PValue = c(0.002, 0.03, 0.25)
#' )
#' ggplot2::ggplot(df_Results, ggplot2::aes(Estimate, Measure, color = PValue)) +
#'   ggplot2::geom_point(size = 3) +
#'   scale_color_pvalue()
#'
#' ggplot2::ggplot(df_Results, ggplot2::aes(Estimate, Measure, fill = PValue)) +
#'   ggplot2::geom_col() +
#'   scale_fill_pvalue()
#' @rdname PValueScales
#' @order 1
#' @export
#' @seealso [ColorScales],
#'   [SciDataPalette()],
#'   [geom_starcaption()]
scale_color_pvalue <- function(
    palette = "inferno",
    direction = -1,
    name = "P-value",
    breaks = c(
      1,
      0.1,
      0.05,
      0.01,
      0.001,
      1e-5,
      1e-8
    ),
    labels = .format_pvalue_labels,
    limits = c(1e-8, 1),
    na.value = "grey80",
    guide = NULL,
    ...) {

  .scale_pvalue(
    aesthetics = "colour",
    palette = palette,
    direction = direction,
    name = name,
    breaks = breaks,
    labels = labels,
    limits = limits,
    na.value = na.value,
    guide = guide,
    ...
  )
}

#' @rdname PValueScales
#' @order 2
#' @export
scale_fill_pvalue <- function(
    palette = "inferno",
    direction = -1,
    name = "P-value",
    breaks = c(
      1,
      0.1,
      0.05,
      0.01,
      0.001,
      1e-5,
      1e-8
    ),
    labels = .format_pvalue_labels,
    limits = c(1e-8, 1),
    na.value = "grey80",
    guide = NULL,
    ...) {

  .scale_pvalue(
    aesthetics = "fill",
    palette = palette,
    direction = direction,
    name = name,
    breaks = breaks,
    labels = labels,
    limits = limits,
    na.value = na.value,
    guide = guide,
    ...
  )
}
