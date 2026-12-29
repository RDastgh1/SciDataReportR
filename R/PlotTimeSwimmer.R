#' Plot longitudinal swimmer timelines
#'
#' Create swimmer-style longitudinal timeline plots from long-format visit data.
#' Each row in the input data represents a subject visit or observation. The
#' function can visualize longitudinal state trajectories, visit timing, and
#' events over time.
#'
#' Time can be represented using dates or numeric visit values. Timelines can
#' optionally be normalized relative to each participant's first visit or the
#' first occurrence of a specified event.
#'
#' States can either be displayed as continuous intervals extending forward
#' until the next visit (`StateInterval = "forward"`) or shown only as visit
#' points (`StateInterval = "point"`).
#'
#' @param SortBy Deprecated. Use `sort_by`.
#' @param TimeUnit Deprecated. Use `time_unit`.
#' @param PointSize Deprecated. Use `point_size`.
#' @param BaseSize Deprecated. Use `base_size`.
#' @param data A data frame in long format with one row per visit or observation.
#' @param id_var Character string naming the participant ID column.
#' @param time_var Character string naming the time variable.
#' @param State Optional character string naming a state/group variable used for
#'   coloring timelines or visit points.
#' @param Event Optional character string naming a logical or binary event
#'   indicator variable.
#' @param EventType Optional character string naming an event category variable.
#'   Used for event point shapes/colors.
#' @param TimeScale Character. One of `"from_first"`, `"observed"`, or
#'   `"from_event"`.
#'
#'   `"observed"` uses raw observed time values.
#'
#'   `"from_first"` normalizes each subject relative to their first observed
#'   timepoint.
#'
#'   `"from_event"` normalizes each subject relative to the first occurrence of
#'   `EventReference`.
#' @param EventReference Value identifying an event. For a logical indicator,
#'   set this to `TRUE`. With `NULL`, every nonmissing value gets a marker,
#'   including `FALSE` and 0. Required for `TimeScale = "from_event"`.
#' @param StateInterval Character. One of `"forward"` or `"point"`.
#'
#'   `"forward"` extends the current state forward until the next visit.
#'
#'   `"point"` only colors visit points without extending intervals.
#' @param Format Character. One of `"state_path"`, `"visit_points"`,
#'   `"event_rug"`, or `"minimal"`.
#' @param sort_by Character. One of `"duration"`, `"last_time"`,
#'   `"first_time"`, `"state"`, or `"id"`.
#' @param time_unit Character. One of `"auto"`, `"days"`, `"weeks"`,
#'   `"months"`, `"years"`, or `"visits"`.
#'   With `"auto"`, dates and explicit day names such as `Day`,
#'   `DaysSinceBaseline`, `days_since_enrollment` and `StudyDay` use days.
#'   Other numeric time variables default to visits.
#' @param Relabel Logical. If `TRUE`, use labels from `Codebook` or variable
#'   attributes when available.
#' @param codebook Optional codebook data frame with columns `Variable` and
#'   `Label`.
#' @param LineWidth Numeric line width for swimmer segments. Default is `5`.
#' @param point_size Numeric point size for visit/event points. Default is `2.5`.
#' @param Alpha Numeric alpha transparency for swimmer segments. Default is
#'   `0.9`.
#' @param base_size Base font size for the plot theme. Default is `13`.
#'
#' @section Interactive visualization:
#' Pass the finished ggplot to `MakeInteractive(p)`.
#' For a list, extract one plot first.
#' Plotly supports zooming and inspection of the displayed values.
#'
#' @return A `ggplot` object.
#'
#' @section Visit order and event timing:
#' State paths extend each state to the next visit, and ordering by duration
#' puts the longest observed timelines at the top. Visit points instead retain
#' only the observed visits, and `last_time` ranks participants by their most
#' recent observed follow-up.
#'
#' Event rugs center time on each participant's first flare, so the input
#' includes only participants who experienced the selected event; ordering by
#' state then groups participants by their initial clinical state.
#'
#' @examples
#' df_swimmer <- tibble::tibble(
#'   ID = c("P01", "P01", "P01", "P02", "P02", "P03", "P03", "P03", "P04", "P04"),
#'   Day = c(0, 90, 365, 0, 270, 0, 180, 540, 0, 120),
#'   State = c("Stable", "Flare", "Recovered", "Stable", "Stable",
#'             "Flare", "Flare", "Recovered", "Stable", "Withdrawn"),
#'   Event = c(FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE),
#'   EventType = c(NA, "Flare", NA, NA, NA, "Flare", NA, NA, NA, "Withdrawal")
#' )
#'
#' # State paths, ordered by duration
#' PlotTimeSwimmer(
#'   data = df_swimmer,
#'   id_var = "ID",
#'   time_var = "Day",
#'   State = "State",
#'   Event = "Event",
#'   EventType = "EventType",
#'   EventReference = TRUE,
#'   Format = "state_path",
#'   sort_by = "duration",
#'   time_unit = "months"
#' )
#'
#' # Visit points, ordered by last observed follow-up
#' PlotTimeSwimmer(
#'   data = df_swimmer,
#'   id_var = "ID",
#'   time_var = "Day",
#'   State = "State",
#'   Format = "visit_points",
#'   sort_by = "last_time",
#'   time_unit = "months"
#' )
#'
#' # Event rugs, centered on each participant's first flare
#' PlotTimeSwimmer(
#'   data = subset(df_swimmer, ID %in% c("P01", "P03")),
#'   id_var = "ID",
#'   time_var = "Day",
#'   State = "State",
#'   Event = "Event",
#'   EventType = "EventType",
#'   TimeScale = "from_event",
#'   EventReference = TRUE,
#'   Format = "event_rug",
#'   sort_by = "state",
#'   time_unit = "months"
#' )
#'
#' @param Data \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param ID \strong{Deprecated} (since 19.15.0). Use \code{id_var} instead.
#' @param Codebook \strong{Deprecated} (since 19.15.0). Use \code{codebook} instead.
#' @export
#' @seealso [PlotSwimmerTransitions()],
#'   [SummarizeTransitions()],
#'   [PlotTimeDistribution()]
#' @param Time Deprecated. Use `time_var`.
PlotTimeSwimmer <- function(data,
    id_var,
    time_var,
    State = NULL,
    Event = NULL,
    EventType = NULL,
    TimeScale = c("from_first", "observed", "from_event"),
    EventReference = NULL,
    StateInterval = c("forward", "point"),
    Format = c("state_path", "visit_points", "event_rug", "minimal"),
    sort_by = c("duration", "last_time", "first_time", "state", "id"),
    time_unit = c("auto", "days", "weeks", "months", "years", "visits"),
    Relabel = TRUE,
    codebook = NULL,
    LineWidth = 5,
    point_size = 2.5,
    Alpha = 0.9,
    base_size = 13,
    Data = lifecycle::deprecated(),
    ID = lifecycle::deprecated(),
    Codebook = lifecycle::deprecated(),
    Time = lifecycle::deprecated(),
    SortBy = lifecycle::deprecated(),
    TimeUnit = lifecycle::deprecated(),
    PointSize = lifecycle::deprecated(),
    BaseSize = lifecycle::deprecated()) {
  if (lifecycle::is_present(SortBy)) {
    if (!missing(sort_by)) stop("Supply only one of SortBy and sort_by.")
    lifecycle::deprecate_warn("23.0.0", "PlotTimeSwimmer(SortBy)", "PlotTimeSwimmer(sort_by)")
    sort_by <- SortBy
  }
  SortBy <- sort_by
  if (lifecycle::is_present(TimeUnit)) {
    if (!missing(time_unit)) stop("Supply only one of TimeUnit and time_unit.")
    lifecycle::deprecate_warn("23.0.0", "PlotTimeSwimmer(TimeUnit)", "PlotTimeSwimmer(time_unit)")
    time_unit <- TimeUnit
  }
  TimeUnit <- time_unit
  if (lifecycle::is_present(PointSize)) {
    if (!missing(point_size)) stop("Supply only one of PointSize and point_size.")
    lifecycle::deprecate_warn("23.0.0", "PlotTimeSwimmer(PointSize)", "PlotTimeSwimmer(point_size)")
    point_size <- PointSize
  }
  PointSize <- point_size
  if (lifecycle::is_present(BaseSize)) {
    if (!missing(base_size)) stop("Supply only one of BaseSize and base_size.")
    lifecycle::deprecate_warn("23.0.0", "PlotTimeSwimmer(BaseSize)", "PlotTimeSwimmer(base_size)")
    base_size <- BaseSize
  }
  BaseSize <- base_size
  if (!missing(Time)) {
    if (!missing(time_var)) stop("Supply only one of time_var and Time.", call. = FALSE)
    lifecycle::deprecate_warn("23.0.0", "PlotTimeSwimmer(Time)", "PlotTimeSwimmer(time_var)")
    time_var <- Time
  }

  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Data)) {
    lifecycle::deprecate_warn("19.15.0", "PlotTimeSwimmer(Data)", "PlotTimeSwimmer(data)")
    data <- Data
  }
  if (!missing(data)) Data <- data
  if (lifecycle::is_present(ID)) {
    lifecycle::deprecate_warn("19.15.0", "PlotTimeSwimmer(ID)", "PlotTimeSwimmer(id_var)")
    id_var <- ID
  }
  if (!missing(id_var)) ID <- id_var
  if (lifecycle::is_present(Codebook)) {
    lifecycle::deprecate_warn("19.15.0", "PlotTimeSwimmer(Codebook)", "PlotTimeSwimmer(codebook)")
    codebook <- Codebook
  }
  Codebook <- codebook


  TimeScale <- match.arg(TimeScale)
  StateInterval <- match.arg(StateInterval)
  Format <- match.arg(Format)
  SortBy <- match.arg(sort_by)
  TimeUnit <- match.arg(time_unit)

  # Validate inputs

  if (!is.data.frame(Data)) {
    stop("Data must be a data frame.")
  }

  required_vars <- c(ID, time_var)

  if (!is.null(State)) {
    required_vars <- c(required_vars, State)
  }

  if (!is.null(Event)) {
    required_vars <- c(required_vars, Event)
  }

  if (!is.null(EventType)) {
    required_vars <- c(required_vars, EventType)
  }

  missing_vars <- setdiff(required_vars, names(Data))

  if (length(missing_vars) > 0) {
    stop(
      "The following required variables were not found in Data: ",
      paste(missing_vars, collapse = ", ")
    )
  }

  if (!is.null(Codebook)) {

    if (!is.data.frame(Codebook)) {
      stop("Codebook must be a data frame.")
    }

    required_codebook_cols <- c("Variable", "Label")

    missing_codebook_cols <- setdiff(
      required_codebook_cols,
      names(Codebook)
    )

    if (length(missing_codebook_cols) > 0) {
      stop(
        "Codebook must contain columns Variable and Label. Missing: ",
        paste(missing_codebook_cols, collapse = ", ")
      )
    }
  }

  # Prepare data

  plot_data <- Data %>%
    dplyr::mutate(
      .ID = as.character(.data[[ID]]),
      .TimeRaw = .data[[time_var]]
    )

  is_date_time <- inherits(plot_data$.TimeRaw, c("Date", "POSIXct", "POSIXt"))

  plot_data <- plot_data %>%
    dplyr::arrange(.data$.ID, .data$.TimeRaw)

  # Normalize time

  if (TimeScale == "observed") {

    plot_data <- plot_data %>%
      dplyr::mutate(
        .TimePlot = .data$.TimeRaw
      )
  }

  if (TimeScale == "from_first") {

    if (is_date_time) {

      plot_data <- plot_data %>%
        dplyr::group_by(.data$.ID) %>%
        dplyr::mutate(
          .TimePlot = as.numeric(
            difftime(
              .data$.TimeRaw,
              min(.data$.TimeRaw, na.rm = TRUE),
              units = "days"
            )
          )
        ) %>%
        dplyr::ungroup()

    } else {

      plot_data <- plot_data %>%
        dplyr::group_by(.data$.ID) %>%
        dplyr::mutate(
          .TimePlot = .data$.TimeRaw -
            min(.data$.TimeRaw, na.rm = TRUE)
        ) %>%
        dplyr::ungroup()
    }
  }

  if (TimeScale == "from_event") {

    if (is.null(Event)) {
      stop(
        "Event must be supplied when TimeScale = 'from_event'."
      )
    }

    if (is.null(EventReference)) {
      stop(
        "EventReference must be supplied when TimeScale = 'from_event'."
      )
    }

    reference_df <- plot_data %>%
      dplyr::filter(.data[[Event]] == EventReference) %>%
      dplyr::group_by(.data$.ID) %>%
      dplyr::summarise(
        .ReferenceTime = min(.data$.TimeRaw, na.rm = TRUE),
        .groups = "drop"
      )

    plot_data <- plot_data %>%
      dplyr::left_join(reference_df, by = ".ID")

    if (is_date_time) {

      plot_data <- plot_data %>%
        dplyr::mutate(
          .TimePlot = as.numeric(
            difftime(
              .data$.TimeRaw,
              .data$.ReferenceTime,
              units = "days"
            )
          )
        )

    } else {

      plot_data <- plot_data %>%
        dplyr::mutate(
          .TimePlot = .data$.TimeRaw -
            .data$.ReferenceTime
        )
    }
  }

  # Convert time units

  if (TimeUnit == "auto") {
    # Restrict the inference to elapsed days, not weekday or day-of-month codes.
    time_name <- tolower(gsub("[_. -]", "", time_var))
    day_name <- grepl("^(days?|studyday|visitday|elapsedday(s)?|followupdays?|days?(since|from|after)[a-z0-9]+)$", time_name)
    if (is_date_time || day_name) {
      TimeUnit <- "days"
    } else {
      TimeUnit <- "visits"
    }
  }

  if (TimeUnit == "weeks") {
    plot_data$.TimePlot <- plot_data$.TimePlot / 7
  }

  if (TimeUnit == "months") {
    plot_data$.TimePlot <- plot_data$.TimePlot / 30.4375
  }

  if (TimeUnit == "years") {
    plot_data$.TimePlot <- plot_data$.TimePlot / 365.25
  }

  # Create intervals

  interval_data <- plot_data %>%
    dplyr::group_by(.data$.ID) %>%
    dplyr::arrange(.data$.TimePlot, .by_group = TRUE) %>%
    dplyr::mutate(
      .Start = .data$.TimePlot,
      .End = dplyr::lead(.data$.TimePlot)
    ) %>%
    dplyr::ungroup()

  interval_data <- interval_data %>%
    dplyr::filter(!is.na(.data$.End))

  # Sorting

  ordering_df <- plot_data %>%
    dplyr::group_by(.data$.ID) %>%
    dplyr::summarise(
      FirstTime = min(.data$.TimePlot, na.rm = TRUE),
      LastTime = max(.data$.TimePlot, na.rm = TRUE),
      Duration = LastTime - FirstTime,
      FirstState = if (!is.null(State)) {
        as.character(dplyr::first(.data[[State]]))
      } else {
        NA_character_
      },
      .groups = "drop"
    )

  if (SortBy == "duration") {
    ordering_df <- ordering_df %>%
      dplyr::arrange(dplyr::desc(.data$Duration))
  }

  if (SortBy == "last_time") {
    ordering_df <- ordering_df %>%
      dplyr::arrange(dplyr::desc(.data$LastTime))
  }

  if (SortBy == "first_time") {
    ordering_df <- ordering_df %>%
      dplyr::arrange(.data$FirstTime)
  }

  if (SortBy == "state") {
    ordering_df <- ordering_df %>%
      dplyr::arrange(.data$FirstState)
  }

  if (SortBy == "id") {
    ordering_df <- ordering_df %>%
      dplyr::arrange(.data$.ID)
  }

  ordered_ids <- ordering_df$.ID

  plot_data <- plot_data %>%
    dplyr::mutate(
      .IDPlot = factor(.data$.ID, levels = rev(ordered_ids))
    )

  interval_data <- interval_data %>%
    dplyr::mutate(
      .IDPlot = factor(.data$.ID, levels = rev(ordered_ids))
    )

  # Axis label

  x_label <- dplyr::case_when(
    TimeScale == "observed" & is_date_time ~ "Observed date",
    TimeScale == "observed" ~ "Observed time",
    TimeScale == "from_first" ~ paste0("Time from first visit (", TimeUnit, ")"),
    TimeScale == "from_event" ~ paste0(
      "Time from event (",
      TimeUnit,
      ")"
    ),
    TRUE ~ "Time"
  )

  # Build plot

  plot_data$.VisitHover <- FormatPlotTooltip(Participant = plot_data$.IDPlot,
    Time = plot_data$.TimePlot, State = if (!is.null(State)) plot_data[[State]],
    Event = if (!is.null(Event)) plot_data[[Event]],
    Type = if (!is.null(EventType)) plot_data[[EventType]])
  if (StateInterval == "forward" && Format %in% c("state_path", "minimal")) {
    interval_data$.VisitHover <- FormatPlotTooltip(Participant = interval_data$.IDPlot,
      Start = interval_data$.Start, End = interval_data$.End,
      State = if (!is.null(State)) interval_data[[State]])
  }
  p <- ggplot2::ggplot(mapping = ggplot2::aes(text = .data$.VisitHover))

  # Add swimmer intervals

  if (StateInterval == "forward" &&
      Format %in% c("state_path", "minimal")) {

    if (!is.null(State)) {

      p <- p +
        ggplot2::geom_segment(
          data = interval_data,
          ggplot2::aes(
            x = .data$.Start,
            xend = .data$.End,
            y = .data$.IDPlot,
            yend = .data$.IDPlot,
            color = .data[[State]]
          ),
          linewidth = LineWidth,
          alpha = Alpha,
          lineend = "round"
        )

    } else {

      p <- p +
        ggplot2::geom_segment(
          data = interval_data,
          ggplot2::aes(
            x = .data$.Start,
            xend = .data$.End,
            y = .data$.IDPlot,
            yend = .data$.IDPlot
          ),
          linewidth = LineWidth,
          alpha = Alpha,
          color = "steelblue",
          lineend = "round"
        )
    }
  }

  # Visit points

  if (Format %in% c(
    "visit_points",
    "state_path",
    "event_rug"
  )) {

    if (!is.null(State)) {

      p <- p +
        ggplot2::geom_point(
          data = plot_data,
          ggplot2::aes(
            x = .data$.TimePlot,
            y = .data$.IDPlot,
            color = .data[[State]]
          ),
          size = PointSize,
          alpha = 0.95
        )

    } else {

      p <- p +
        ggplot2::geom_point(
          data = plot_data,
          ggplot2::aes(
            x = .data$.TimePlot,
            y = .data$.IDPlot
          ),
          size = PointSize,
          alpha = 0.95,
          color = "steelblue"
        )
    }
  }

  # Event points

  if (!is.null(Event)) {

    event_data <- plot_data %>%
      dplyr::filter(!is.na(.data[[Event]]))

    if (!is.null(EventReference)) {
      event_data <- event_data %>%
        dplyr::filter(.data[[Event]] == EventReference)
    }

    if (nrow(event_data) > 0) {

      if (!is.null(EventType)) {

        p <- p +
          ggplot2::geom_point(
            data = event_data,
            ggplot2::aes(
              x = .data$.TimePlot,
              y = .data$.IDPlot,
              shape = .data[[EventType]]
            ),
            size = PointSize + 1,
            stroke = 1.2,
            fill = "white",
            color = "black"
          )

      } else {

        p <- p +
          ggplot2::geom_point(
            data = event_data,
            ggplot2::aes(
              x = .data$.TimePlot,
              y = .data$.IDPlot
            ),
            shape = 21,
            size = PointSize + 1,
            stroke = 1.2,
            fill = "white",
            color = "black"
          )
      }
    }
  }

  # Theme

  state_label <- if (!is.null(State) && Relabel) FeatureDisplayLabel(State, data, codebook) else State
  p <- p +
    .SciDataColourScale() +
    ggplot2::labs(
      x = x_label,
      y = "Participant",
      colour = state_label
    ) +
    ggplot2::theme_bw(base_size = BaseSize) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      legend.position = "right",
      axis.text.y = ggplot2::element_text(size = BaseSize * 0.6)
    )

  return(p)
}
