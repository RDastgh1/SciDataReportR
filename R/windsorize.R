#' Winsorize a numeric vector using SD or IQR thresholds
#'
#' Perform winsorization on a numeric vector by capping extreme
#' values at calculated lower and upper thresholds. Thresholds can be based on
#' either standard deviation (assuming approximate normality) or interquartile
#' range (robust to skewed distributions).
#'
#' @param data A numeric vector to be winsorized.
#' @param method Character string specifying the method: "sd" (default) or "iqr".
#' @param sdlim Numeric. Number of standard deviations for the "sd" method.
#' @param iqrlim Numeric. Multiplier for the IQR when method = "iqr" (default 1.5).
#' @param side Character string specifying which tail(s) to winsorize: "both"
#'   (default), "right" for high values only, or "left" for low values only.
#' @param ReturnDetailed Set to TRUE to review the limits and individual
#'   observations that changed. Defaults to FALSE.
#'
#' @return By default, a numeric vector of the same length and in the same order. Values beyond
#'   the selected limits are capped. Missing values stay in their original positions.
#'   With `ReturnDetailed = TRUE`, the result is a list with:
#'   * `Values`: the same vector returned by the default call.
#'   * `Thresholds`: named lower and upper limits (`Lower`, `Upper`). An unused
#'     or undefined limit is NA.
#'   * `NChanged`: number of observations capped.
#'   * `Changes`: one row per change, with the original input position (`Row`,
#'     starting at 1), `Original`, `Winsorized` and `Side`. An empty data
#'     frame means no values changed.
#'   * `Method` and `Side`: the settings used.
#'
#' @details
#' Winsorization replaces extreme values with the nearest threshold value rather
#' than discarding them, limiting the influence of outliers while retaining the
#' sample size. The term originates with the statistician Charles P. Winsor; see
#' Dixon (1960) and Tukey (1962) for early treatments of the estimator.
#'
#' @references
#' Tukey, J. W. (1962). The future of data analysis. \emph{The Annals of
#' Mathematical Statistics}, 33(1), 1-67. \doi{10.1214/aoms/1177704711}
#'
#' Dixon, W. J. (1960). Simplified estimation from censored normal samples.
#' \emph{The Annals of Mathematical Statistics}, 31(2), 385-391.
#' \doi{10.1214/aoms/1177705900}
#'
#' @examples
#' # Keep the observed and capped values in separate columns.
#' df_Labs <- data.frame(result = c(1, 2, 3, 4, 100, NA))
#' df_Labs$capped <- Winsorize(df_Labs$result, method = "iqr")
#' df_Labs
#'
#' # Which observations changed? Row 5 went from 100 to 7.
#' review <- Winsorize(df_Labs$result, method = "iqr", ReturnDetailed = TRUE)
#' review$Thresholds
#' review$NChanged
#' review$Changes
#' identical(review$Values, df_Labs$capped)
#'
#' x <- c(rnorm(100), 10, 15, -12)
#'
#' # SD-based winsorization
#' Winsorize(x, method = "sd", sdlim = 2.5)
#'
#' # IQR-based winsorization
#' Winsorize(x, method = "iqr", iqrlim = 1.5)
#'
#' # Winsorize high-value outliers only
#' Winsorize(x, method = "iqr", iqrlim = 1.5, side = "right")
#'
#' # Compare distributions on the same x-axis scale.
#'
#' set.seed(42)
#' x <- c(rnorm(200, mean = 10, sd = 2), 30, 32, -8, -10)
#' df_Comparison <- data.frame(
#'   raw        = x,
#'   winsorized = Winsorize(x, method = "iqr", iqrlim = 1.5)
#' )
#'
#' df_Compare <- tidyr::pivot_longer(
#'   df_Comparison,
#'   cols = dplyr::everything(),
#'   names_to = "Version",
#'   values_to = "Value"
#' )
#' df_Compare$Version <- factor(
#'   df_Compare$Version,
#'   levels = c("raw", "winsorized"),
#'   labels = c("Raw", "Winsorized")
#' )
#'
#' ggplot2::ggplot(df_Compare, ggplot2::aes(x = Value)) +
#'   ggplot2::geom_histogram(bins = 40, na.rm = TRUE) +
#'   ggplot2::facet_wrap(~ Version, ncol = 1) +
#'   ggplot2::coord_cartesian(xlim = range(df_Comparison$raw, na.rm = TRUE)) +
#'   ggplot2::labs(
#'     title = "Winsorization pulls outliers to the limits",
#'     subtitle = "Both panels share the raw data's x range",
#'     x = "Value", y = "Count"
#'   ) +
#'   ggplot2::theme_bw()
#'
#' # The four extreme values are gone from the tails and have reappeared as
#' # taller bars at the winsorized limits; nothing was dropped.
#' range(df_Comparison$raw)
#' range(df_Comparison$winsorized)
#' length(df_Comparison$raw) == length(df_Comparison$winsorized)
#'
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @export
#' @seealso [IQROutliers()],
#'   [PlotContinuousDistributions()]
Winsorize <- function(data,
    sdlim = 2.5,
    iqrlim = 1.5,
    method = "sd",
    side = "both",
    Data = lifecycle::deprecated(),
    ReturnDetailed = FALSE) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "Winsorize(Data)", "Winsorize(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data


  # Validate inputs
  if (!is.logical(ReturnDetailed) || length(ReturnDetailed) != 1L ||
      !is.null(dim(ReturnDetailed)) || is.na(ReturnDetailed)) {
    stop("ReturnDetailed must be TRUE or FALSE.")
  }
  if (!is.numeric(Data)) {
    stop("Data must be a numeric vector.")
  }

  if (!method %in% c("sd", "iqr")) {
    stop("method must be either 'sd' or 'iqr'.")
  }

  if (!is.character(side) || length(side) != 1L || is.na(side) ||
      !side %in% c("both", "right", "left")) {
    stop("side must be either 'both', 'right', or 'left'.")
  }

  # Remove NA for calculations (but preserve positions)
  valid_data <- Data[!is.na(Data)]

  # Calculate thresholds
  if (method == "sd") {
    mean_d <- mean(valid_data)
    sd_d <- sd(valid_data)

    lower <- mean_d - sdlim * sd_d
    upper <- mean_d + sdlim * sd_d

  } else if (method == "iqr") {
    q1 <- stats::quantile(valid_data, 0.25, names = FALSE)
    q3 <- stats::quantile(valid_data, 0.75, names = FALSE)
    iqr <- q3 - q1

    lower <- q1 - iqrlim * iqr
    upper <- q3 + iqrlim * iqr
  }

  # Apply winsorization
  if (side %in% c("both", "left")) {
    Data[Data < lower] <- lower
  }
  if (side %in% c("both", "right")) {
    Data[Data > upper] <- upper
  }

  if (!ReturnDetailed) return(Data)

  changed <- which(data != Data)
  df_Changes <- data.frame(
    Row = unname(changed),
    Original = data[changed],
    Winsorized = Data[changed],
    Side = c("left", "right")[1L + (data[changed] > Data[changed])],
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  list(
    Values = Data,
    Thresholds = c(Lower = if (side == "right") NA_real_ else unname(lower),
                   Upper = if (side == "left") NA_real_ else unname(upper)),
    NChanged = length(changed),
    Changes = df_Changes,
    Method = method,
    Side = side
  )
}
