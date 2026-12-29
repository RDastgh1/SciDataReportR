#' Plot merge validation diagnostics
#'
#' Create diagnostic plots from a `Merge_Validate()` result. The plots show
#' validation check status, key
#' coverage, join-variable auditing, duplicate-variable agreement, and
#' duplicate-variable conflict counts. Use this after running `Merge_Validate()`
#' to quickly inspect whether a merged dataset appears trustworthy.
#'
#' The function expects the object returned by `Merge_Validate()`. It does not
#' re-run any merge validation checks.
#'
#' @param MergeObj A list returned by `Merge_Validate()`.
#' @param Plot Character value specifying which plot to return. Options are
#'   `"All"`, `"Checks"`, `"Coverage"`, `"JoinAudit"`, `"Agreement"`, and
#'   `"Conflicts"`. Default is `"All"`.
#' @param interactive Logical; if `TRUE`, plots are converted to interactive
#'   `plotly` objects using `plotly::ggplotly()`. Default is `TRUE`.
#'
#' @return If `Plot = "All"`, a named list of plots. Otherwise, a single plot
#' object. Plot objects are either `ggplot` objects or `plotly` htmlwidgets,
#' depending on `Interactive`.
#'
#' @param Interactive \strong{Deprecated} (since 19.15.0). Use \code{interactive} instead.
#'
#' @references
#' Interactive plots use `plotly::ggplotly()`.
#'
#' Sievert C (2020). Interactive Web-Based Data Visualization with R,
#' plotly, and shiny. Chapman and Hall/CRC. ISBN 9781138331457.
#' \doi{10.1201/9780429447273}
#'
#' @examples
#' set.seed(1)
#'
#' # `site` comes from both sources and disagrees, leaving a site.x/site.y pair
#' left <- data.frame(
#'   id = 1:50,
#'   site = sample(c("A", "B"), 50, replace = TRUE),
#'   x = rnorm(50)
#' )
#' right <- data.frame(
#'   id = c(1:45, 101:105),
#'   site = sample(c("A", "B"), 50, replace = TRUE),
#'   y = rnorm(50)
#' )
#' merged <- merge(left, right, by = "id")
#'
#' validation <- Merge_Validate(left, right, merged, keys = "id")
#'
#' diagnostics <- Merge_PlotValidation(
#'   validation,
#'   Plot = "All",
#'   interactive = FALSE
#' )
#'
#' # Merge-check status, key coverage, join audit, agreement, and conflicts
#' diagnostics$Checks
#' diagnostics$Coverage
#' diagnostics$JoinAudit
#' diagnostics$Agreement
#' diagnostics$Conflicts
#' @section Interactive visualization:
#' For a single returned ggplot named `p`, use `SciDataReportR::MakeInteractive(p)`
#' to inspect validation counts, key coverage and conflicts.
#' Plotly supports zooming and inspection of individual marks.
#' For direct Plotly conversion use `plotly::ggplotly(p, tooltip = "text")`.
#' @export
#' @seealso [Merge_Validate()],
#'   [Merge_SafeMerge()],
#'   [Merge_ExploreValidation()]
Merge_PlotValidation <- function(MergeObj,
    Plot = c("All", "Checks", "Coverage", "JoinAudit", "Agreement", "Conflicts"),
    interactive = TRUE,
    Interactive = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(Interactive)) {
    lifecycle::deprecate_warn("19.15.0", "Merge_PlotValidation(Interactive)", "Merge_PlotValidation(interactive)")
    interactive <- Interactive
  }
  Interactive <- interactive


  # Validate inputs

  Plot <- match.arg(Plot)

  if (!is.list(MergeObj)) {
    stop("MergeObj must be a list returned by Merge_Validate().")
  }

  required_elements <- c(
    "Checks",
    "IDCoverage",
    "JoinAudit",
    "DuplicateVariables",
    "Summary"
  )

  missing_elements <- setdiff(
    required_elements,
    names(MergeObj)
  )

  if (length(missing_elements) > 0) {
    stop(
      "MergeObj is missing required element(s): ",
      paste(missing_elements, collapse = ", "),
      ". Please recreate the object using the latest version of Merge_Validate()."
    )
  }

  if (is.null(MergeObj$Checks)) {
    stop("MergeObj$Checks is NULL. Please recreate the object using the latest version of Merge_Validate().")
  }

  if (is.null(MergeObj$IDCoverage)) {
    stop("MergeObj$IDCoverage is NULL. Please recreate the object using the latest version of Merge_Validate().")
  }

  if (is.null(MergeObj$JoinAudit)) {
    stop("MergeObj$JoinAudit is NULL. Please recreate the object using the latest version of Merge_Validate().")
  }

  if (is.null(MergeObj$DuplicateVariables)) {
    stop("MergeObj$DuplicateVariables is NULL. Please recreate the object using the latest version of Merge_Validate().")
  }

  if (!is.logical(Interactive) || length(Interactive) != 1) {
    stop("Interactive must be TRUE or FALSE.")
  }

  if (Interactive && !requireNamespace("plotly", quietly = TRUE)) {
    stop(
      "The plotly package is required when interactive = TRUE. ",
      "Install it with install.packages('plotly') or set interactive = FALSE."
    )
  }

  # Set palette

  status_colors <- c(
  "PASS" = "#2E7D32",
  "WARNING" = "#F9A825",
  "FAIL" = "#C62828"
)

coverage_colors <- c(
  "Matching" = "#2E7D32",
  "Left Only" = "#F9A825",
  "Right Only" = "#EF6C00"
)

join_role_colors <- c(
  "Specified Key" = "#1565C0",
  "Overlap Not In Keys" = "#F9A825"
)

  # Prepare checks data

  checks_df <- MergeObj$Checks %>%
    dplyr::mutate(
      Status = factor(
        Status,
        levels = c(
          "PASS",
          "WARNING",
          "FAIL"
        )
      ),
      Check = factor(
        Check,
        levels = rev(Check)
      ),
      HoverText = paste0(
        "<b>Check: ", ScidrHoverEscape(as.character(Check)), "</b>",
        "<br>Status: ",
        Status,
        "<br>Count: ",
        Count,
        "<br>Details: ",
        Details
      )
    )

  # Prepare coverage data

  coverage_df <- tibble::tibble(
    Category = c(
      "Matching",
      "Left Only",
      "Right Only"
    ),
    Count = c(
      nrow(MergeObj$IDCoverage$Matching),
      nrow(MergeObj$IDCoverage$LeftOnly),
      nrow(MergeObj$IDCoverage$RightOnly)
    )
  ) %>%
    dplyr::mutate(
      Category = factor(
        Category,
        levels = c(
          "Matching",
          "Left Only",
          "Right Only"
        )
      ),
      Percent = if (sum(Count) > 0) {
        round(
          100 * Count / sum(Count),
          1
        )
      } else {
        rep(
          NA_real_,
          dplyr::n()
        )
      },
      Label = paste0(
        Count,
        "\n",
        Percent,
        "%"
      ),
      HoverText = paste0(
        "<b>", ScidrHoverEscape(Category), "</b>",
        "<br>Count: ",
        Count,
        "<br>Percent of displayed key groups: ",
        Percent,
        "%"
      )
    )

  # Prepare join audit data

  join_audit_df <- MergeObj$JoinAudit %>%
    dplyr::mutate(
      JoinRole = factor(
        JoinRole,
        levels = c(
          "Specified Key",
          "Overlap Not In Keys"
        )
      ),
      Variable = factor(
        Variable,
        levels = rev(Variable)
      ),
      HoverText = paste0(
        "<b>Variable: ", ScidrHoverEscape(Variable), "</b>",
        "<br>Role: ",
        JoinRole,
        "<br>Is key: ",
        IsKey
      )
    )

  # Prepare duplicate variable data

  duplicate_df <- MergeObj$DuplicateVariables

  if (nrow(duplicate_df) > 0) {
    duplicate_df <- duplicate_df %>%
      dplyr::mutate(
        HoverText = paste0(
          "<b>Variable: ", ScidrHoverEscape(Variable), "</b>",
          "<br>Agreement: ",
          Agreement,
          "%",
          "<br>Conflicts: ",
          Conflicts,
          "<br>Missingness conflicts: ",
          MissingnessConflicts,
          "<br>Both missing: ",
          BothMissing,
          "<br>Left class: ",
          LeftClass,
          "<br>Right class: ",
          RightClass
        )
      )
  }

  # Build checks plot

  checks_plot <- ggplot2::ggplot(
    checks_df,
    ggplot2::aes(
      x = Check,
      y = 1,
      fill = Status,
      text = HoverText
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Merge validation checks",
      x = NULL,
      y = NULL,
      fill = "Status"
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank()
    ) + ggplot2::scale_fill_manual(
  values = status_colors,
  drop = FALSE
)

  # Build coverage plot

 coverage_plot <- ggplot2::ggplot(
  coverage_df,
  ggplot2::aes(
    x = Category,
    y = Count,
    fill = Category,
    text = HoverText
  )
) +
  ggplot2::geom_col() +
  ggplot2::geom_text(
    ggplot2::aes(
      label = Label
    ),
    vjust = -0.25,
    size = 3.5
  ) +
  ggplot2::scale_fill_manual(
    values = coverage_colors,
    drop = FALSE
  ) +
  ggplot2::theme_minimal() +
  ggplot2::labs(
    title = "Merge coverage",
    subtitle = "Key combinations by source overlap",
    x = NULL,
    y = "Key combinations",
    fill = "Coverage"
  )

  # Build join audit plot

  join_audit_plot <- ggplot2::ggplot(
    join_audit_df,
    ggplot2::aes(
      x = Variable,
      y = 1,
      fill = JoinRole,
      text = HoverText
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Join audit",
      x = NULL,
      y = NULL,
      fill = "Join role"
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank()
    )  +ggplot2::scale_fill_manual(
  values = join_role_colors,
  drop = FALSE
)

  # Build agreement plot

  if (nrow(duplicate_df) > 0) {

    agreement_plot <- ggplot2::ggplot(
      duplicate_df,
      ggplot2::aes(
        x = stats::reorder(
          Variable,
          Agreement
        ),
        y = Agreement,
        text = HoverText
      )
    ) +
      ggplot2::geom_col(fill = "#1565C0") +
      ggplot2::coord_flip() +
      ggplot2::theme_minimal() +
      ggplot2::labs(
        title = "Duplicate-variable agreement",
        x = NULL,
        y = "Agreement (%)"
      ) +
      ggplot2::ylim(
        0,
        100
      )

  } else {

    agreement_plot <- ggplot2::ggplot(
      tibble::tibble(
        x = 1,
        y = 1,
        Label = "No unresolved duplicate variables detected"
      ),
      ggplot2::aes(
        x = x,
        y = y,
        label = Label
      )
    ) +
      ggplot2::geom_text(
        size = 4
      ) +
      ggplot2::theme_void() +
      ggplot2::labs(
        title = "Duplicate-variable agreement"
      )

  }

  # Build conflict plot

  if (nrow(duplicate_df) > 0) {

    conflict_plot <- ggplot2::ggplot(
      duplicate_df,
      ggplot2::aes(
        x = stats::reorder(
          Variable,
          Conflicts
        ),
        y = Conflicts,
        text = HoverText
      )
    ) +
      ggplot2::geom_col(fill = "#C62828") +
      ggplot2::coord_flip() +
      ggplot2::theme_minimal() +
      ggplot2::labs(
        title = "Duplicate-variable conflicts",
        x = NULL,
        y = "Conflicts"
      )

  } else {

    conflict_plot <- ggplot2::ggplot(
      tibble::tibble(
        x = 1,
        y = 1,
        Label = "No variable conflicts detected"
      ),
      ggplot2::aes(
        x = x,
        y = y,
        label = Label
      )
    ) +
      ggplot2::geom_text(
        size = 4
      ) +
      ggplot2::theme_void() +
      ggplot2::labs(
        title = "Duplicate-variable conflicts"
      )

  }

  # Convert to interactive plots when requested

  if (Interactive) {
    checks_plot <- MakeInteractive(checks_plot, engine = "plotly")

    coverage_plot <- MakeInteractive(coverage_plot, engine = "plotly")

    join_audit_plot <- MakeInteractive(join_audit_plot, engine = "plotly")

    agreement_plot <- MakeInteractive(agreement_plot, engine = "plotly")

    conflict_plot <- MakeInteractive(conflict_plot, engine = "plotly")
  }

  # Build output list

  plots <- list(
    Checks = checks_plot,
    Coverage = coverage_plot,
    JoinAudit = join_audit_plot,
    Agreement = agreement_plot,
    Conflicts = conflict_plot
  )

  # Return result

  if (Plot == "All") {
    return(plots)
  }

  return(plots[[Plot]])
}
