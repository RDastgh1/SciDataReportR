# =============================================================================
# Codebook_MergeApp
# =============================================================================

#' Interactive codebook harmonization dashboard
#'
#' Compare two or more codebooks and review differences in variable names,
#' labels, data types and other metadata. Choose how to resolve conflicts
#' and generate rules for [Codebook_Merge()].
#'
#' @param codebooks Named list of codebook data frames.
#' @param VariableCol Name of variable identifier column.
#' @param auto_type_mapping Logical; normalize common type synonyms.
#' @param ignore_columns Optional metadata columns to ignore.
#'
#' @return Launches a Shiny app.
#'
#' @section Dashboard walkthrough:
#' Changes made in the app do not modify the original codebooks. After
#' reviewing the differences, use the Export tab to generate merge rules
#' or download the merged codebook.
#'
#' \subsection{1. Overview}{
#' Start on the Overview tab. Variable Presence shows whether each variable is
#' available in every source codebook; Structure Comparison shows the columns
#' supplied by each source. Use these tables to distinguish expected
#' cohort-specific variables from schema differences that need review.
#' }
#'
#' \if{html}{\figure{CodebookMergeApp.png}{options: width="800" alt="Overview tab showing variable presence and structure comparison"}}
#' \if{latex}{\figure{CodebookMergeApp.png}{options: width=4.95in}}
#'
#' \subsection{2. Harmonization}{
#' The Harmonization tab lists each conflicting variable-column pair and its
#' source values. Select a conflict, choose one observed value or enter a custom
#' value, then select Save Resolution. Saved choices appear below the resolution
#' controls and are used when rules are generated; they do not alter the source
#' codebooks.
#' }
#'
#' \if{html}{\figure{CodebookMergeApp-harmonization.png}{options: width="800" alt="Harmonization tab showing the conflict browser and resolution controls"}}
#' \if{latex}{\figure{CodebookMergeApp-harmonization.png}{options: width=4.95in}}
#'
#' \subsection{3. Export and merge}{
#' On Export, select Generate Rules to create reproducible `MergeRules` code and
#' inspect the merged-codebook preview. Copy the rules or download the preview,
#' then pass the generated object to [Codebook_Merge()] through its `Rules`
#' argument to repeat the reviewed merge deterministically.
#' }
#'
#' \if{html}{\figure{CodebookMergeApp-export.png}{options: width="800" alt="Export tab showing generated merge rules and merged codebook preview"}}
#' \if{latex}{\figure{CodebookMergeApp-export.png}{options: width=4.95in}}
#'
#' @examples
#' \dontrun{
#' data(SampleVariableTypes)
#'
#' # Two overlapping codebooks to harmonize before a deterministic merge
#' cb_a <- SampleVariableTypes[1:12, c("Variable", "Label", "Type")]
#' cb_b <- cb_a[-(1:2), ]
#' cb_b$Type[cb_b$Type == "Double"] <- "numeric"
#'
#' # Launch the interactive harmonization dashboard
#' Codebook_MergeApp(
#'   codebooks = list(CohortA = cb_a, CohortB = cb_b),
#'   VariableCol = "Variable"
#' )
#' }
#' @export
#' @details Within each source, compatible recoding rows are combined in
#'   their original order. Conflicting entries identify the source and rows
#'   to correct before opening the app. The preview and CSV use the saved
#'   choices. Check unresolved differences on the Harmonization tab.
#' @seealso [Codebook_Merge()], [RevalueData()]

Codebook_MergeApp <- function(
    codebooks,
    VariableCol = "Variable",
    auto_type_mapping = TRUE,
    ignore_columns = NULL
) {

  codebooks <- .PrepareMergeCodebooks(codebooks, VariableCol, auto_type_mapping)

  # Structure overview -----------------------------------------------------

  structure_table <- purrr::imap_dfr(

    codebooks,

    function(cb, nm) {

      tibble::tibble(
        Source = nm,
        Column = colnames(cb)
      )
    }
  ) %>%

    dplyr::mutate(
      Present = "yes"
    ) %>%

    tidyr::pivot_wider(
      names_from = Source,
      values_from = Present
    )

  # Standardize codebooks --------------------------------------------------

  all_columns <- unique(
    unlist(
      purrr::map(
        codebooks,
        colnames
      )
    )
  )

  codebooks_std <- purrr::imap(

    codebooks,

    function(cb, source_name) {

      missing_cols <- setdiff(
        all_columns,
        colnames(cb)
      )

      if (length(missing_cols) > 0) {
        cb[missing_cols] <- NA
      }

      cb <- cb[, all_columns]

      cb <- cb %>%

        dplyr::mutate(
          dplyr::across(
            everything(),
            as.character
          )
        )

      cb$SourceCodebook <- source_name

      cb
    }
  )

  merged_long <- dplyr::bind_rows(codebooks_std)

  metadata_cols <- setdiff(
    colnames(merged_long),
    c(
      VariableCol,
      "SourceCodebook",
      ignore_columns
    )
  )

  # Long comparison --------------------------------------------------------

  long_compare <- merged_long %>%

    tidyr::pivot_longer(
      cols = dplyr::all_of(metadata_cols),
      names_to = "Column",
      values_to = "Value"
    ) %>%

    dplyr::filter(
      !is.na(Value),
      Value != ""
    )

  # Conflicts --------------------------------------------------------------

  conflicts <- long_compare %>%

    dplyr::group_by(
      .data[[VariableCol]],
      Column
    ) %>%

    dplyr::summarise(
      n_unique = dplyr::n_distinct(Value),
      .groups = "drop"
    ) %>%

    dplyr::filter(
      n_unique > 1
    )

  # Variable presence ------------------------------------------------------

  variable_presence <- merged_long %>%

    dplyr::distinct(
      .data[[VariableCol]],
      SourceCodebook
    ) %>%

    dplyr::mutate(
      Present = "yes"
    ) %>%

    tidyr::pivot_wider(
      names_from = SourceCodebook,
      values_from = Present
    )

  # UI ---------------------------------------------------------------------

  ui <- shiny::fluidPage(

    theme = bslib::bs_theme(
      version = 5,
      bootswatch = "minty",
      primary = "#1E6F5C"
    ),

    shinyjs::useShinyjs(),

    shiny::titlePanel(
      "Codebook Harmonization Dashboard"
    ),

    shiny::tabsetPanel(
      id = "codebook_merge_tabs",

      shiny::tabPanel(

        "Overview",

        shiny::br(),

        shiny::fluidRow(

          shiny::column(
            6,

            shiny::div(
              class = "cardbox",

              shiny::h3("Variable Presence"),

              DT::DTOutput(
                "presence_table"
              )
            )
          ),

          shiny::column(
            6,

            shiny::div(
              class = "cardbox",

              shiny::h3("Structure Comparison"),

              DT::DTOutput(
                "structure_table"
              )
            )
          )
        )
      ),

      shiny::tabPanel(

        "Harmonization",

        shiny::br(),

        shiny::fluidRow(

          shiny::column(

            width = 7,

            shiny::div(
              class = "cardbox",

              shiny::h3("Conflict Browser"),

              DT::DTOutput(
                "harmonization_table"
              )
            )
          ),

          shiny::column(

            width = 5,

            shiny::div(
              class = "cardbox",

              shiny::h3("Resolution"),

              shiny::uiOutput(
                "selected_conflict_ui"
              ),

              shiny::br(),

              shinyWidgets::pickerInput(
                "resolution_choice",
                "Choose Resolution",
                choices = NULL
              ),

              shiny::conditionalPanel(
                condition = "input.resolution_choice == 'Custom'",

                shiny::textInput(
                  "custom_resolution",
                  "Custom Resolution"
                )
              ),

              shiny::br(),

              shiny::actionButton(
                "save_resolution",
                "Save Resolution",
                class = "btn-success"
              ),

              shiny::br(),
              shiny::br(),

              DT::DTOutput(
                "saved_resolutions"
              )
            )
          )
        )
      ),

      shiny::tabPanel(

        "Export",

        shiny::br(),

        shiny::fluidRow(

          shiny::column(
            6,

            shiny::div(
              class = "cardbox",

              shiny::h3("Merge Rules"),

              shiny::fluidRow(

                shiny::column(
                  6,

                  shiny::actionButton(
                    "generate_rules",
                    "Generate Rules"
                  )
                ),

                shiny::column(
                  6,

                  shiny::actionButton(
                    "copy_rules",
                    "Copy To Clipboard",
                    class = "btn-primary"
                  )
                )
              ),

              shiny::br(),

              shiny::textAreaInput(
                "rules_text",
                NULL,
                width = "100%",
                height = "550px"
              )
            )
          ),

          shiny::column(
            6,

            shiny::div(
              class = "cardbox",

              shiny::h3("Merged Codebook Preview"),

              DT::DTOutput(
                "merged_preview"
              ),

              shiny::br(),

              shiny::downloadButton(
                "download_merged",
                "Download CSV"
              )
            )
          )
        )
      )
    )
  )

  # Server ----------------------------------------------------------------

  server <- function(
    input,
    output,
    session
  ) {

    resolutions <- shiny::reactiveVal(

      tibble::tibble(
        Variable = character(),
        Column = character(),
        Resolution = character()
      )
    )

    # Overview tables ------------------------------------------------------

    output$presence_table <- DT::renderDT({

      DT::datatable(

        variable_presence,

        options = list(
          scrollY = "500px",
          paging = FALSE,
          scrollX = TRUE
        ),

        rownames = FALSE
      )
    })

    output$structure_table <- DT::renderDT({

      DT::datatable(

        structure_table,

        options = list(
          scrollY = "500px",
          paging = FALSE,
          scrollX = TRUE
        ),

        rownames = FALSE
      )
    })

    # Harmonization display ------------------------------------------------

    harmonization_display <- shiny::reactive({

      conflict_rows <- long_compare %>%

        dplyr::filter(
          paste(
            .data[[VariableCol]],
            Column
          ) %in%
            paste(
              conflicts[[VariableCol]],
              conflicts$Column
            )
        )

      wide_conflicts <- conflict_rows %>%

        dplyr::select(
          dplyr::all_of(VariableCol),
          Column,
          SourceCodebook,
          Value
        ) %>%

        tidyr::pivot_wider(
          names_from = SourceCodebook,
          values_from = Value
        )

      source_order <- names(codebooks)

      for (source in setdiff(source_order, names(wide_conflicts))) {
        wide_conflicts[[source]] <- rep(NA_character_, nrow(wide_conflicts))
      }
      wide_conflicts$Resolution <- purrr::pmap_chr(

        wide_conflicts[, source_order],

        function(...) {

          vals <- list(...)

          first_nonmissing <- vals[
            !is.na(vals) &
              vals != ""
          ]

          if (length(first_nonmissing) == 0) {
            return(NA_character_)
          }

          first_nonmissing[[1]]
        }
      )

      saved_rules <- resolutions()

      if (nrow(saved_rules) > 0) {

        for (i in seq_len(nrow(saved_rules))) {

          matching_row <- which(
            wide_conflicts[[VariableCol]] ==
              saved_rules$Variable[i] &
              wide_conflicts$Column ==
              saved_rules$Column[i]
          )

          if (length(matching_row) > 0) {

            wide_conflicts$Resolution[
              matching_row
            ] <- saved_rules$Resolution[i]
          }
        }
      }

      wide_conflicts
    })

    # Harmonization table --------------------------------------------------

    output$harmonization_table <- DT::renderDT({

      df <- harmonization_display()

      dt <- DT::datatable(

        df,

        selection = "single",

        options = list(
          scrollY = "700px",
          paging = FALSE,
          scrollX = TRUE
        ),

        rownames = FALSE
      )

      if (!nrow(df)) return(dt)
      source_cols <- names(codebooks)

      mismatch_rows <- which(

        purrr::map_lgl(
          seq_len(nrow(df)),

          function(i) {

            row_vals <- unlist(
              df[i, source_cols]
            )

            row_vals <- row_vals[
              !is.na(row_vals)
            ]

            length(unique(row_vals)) > 1
          }
        )
      )

      for (col in source_cols) {

        dt <- DT::formatStyle(

          dt,

          columns = col,

          backgroundColor = DT::styleEqual(
            df[[col]][mismatch_rows],
            rep(
              "#FFF3CD",
              length(mismatch_rows)
            )
          ),

          fontWeight = "bold"
        )
      }

      auto_resolution <- purrr::pmap_chr(

        df[, source_cols],

        function(...) {

          vals <- list(...)

          first_nonmissing <- vals[
            !is.na(vals) &
              vals != ""
          ]

          if (length(first_nonmissing) == 0) {
            return(NA_character_)
          }

          first_nonmissing[[1]]
        }
      )

      resolution_colors <- ifelse(
        df$Resolution == auto_resolution,
        "#F1F3F5",
        "#D1F2E1"
      )

      dt <- DT::formatStyle(

        dt,

        columns = "Resolution",

        backgroundColor = DT::styleEqual(
          df$Resolution,
          resolution_colors
        ),

        fontWeight = "bold"
      )

      dt
    })

    # Selected conflict ----------------------------------------------------

    selected_conflict <- shiny::reactive({

      shiny::req(
        input$harmonization_table_rows_selected
      )

      harmonization_display()[
        input$harmonization_table_rows_selected,
      ]
    })

    # Resolution UI --------------------------------------------------------

    output$selected_conflict_ui <- shiny::renderUI({

      shiny::req(selected_conflict())

      row <- selected_conflict()

      selected_value <- ifelse(
        input$resolution_choice %in% c("", NA),
        row$Resolution,
        input$resolution_choice
      )

      values <- row %>%

        dplyr::select(
          -dplyr::all_of(c(
            VariableCol,
            "Column",
            "Resolution"
          ))
        ) %>%

        tidyr::pivot_longer(
          everything(),
          names_to = "Source",
          values_to = "Value"
        )

      shiny::tagList(

        shiny::h4(
          paste0(
            row[[VariableCol]],
            " : ",
            row$Column
          )
        ),

        shiny::br(),

        purrr::map(
          1:nrow(values),

          function(i) {

            is_selected <- identical(
              values$Value[i],
              selected_value
            )

            bg_color <- ifelse(
              is_selected,
              "#D1F2E1",
              "#F8F9FA"
            )

            border_color <- ifelse(
              is_selected,
              "#1E6F5C",
              "#D9D9D9"
            )

            shiny::div(

              style = paste0(
                "
                padding:12px;
                margin-bottom:12px;
                background-color:", bg_color, ";
                border-radius:12px;
                border-left:6px solid ", border_color, ";
                "
              ),

              tags$b(values$Source[i]),
              shiny::br(),
              values$Value[i]
            )
          }
        )
      )
    })

    shiny::observe({

      shiny::req(selected_conflict())

      row <- selected_conflict()

      choices <- unique(
        unlist(
          row %>%

            dplyr::select(
              -dplyr::all_of(c(
                VariableCol,
                "Column",
                "Resolution"
              ))
            )
        )
      )

      choices <- choices[
        !is.na(choices)
      ]

      shinyWidgets::updatePickerInput(

        session,

        "resolution_choice",

        choices = c(
          choices,
          "Custom"
        ),

        selected = row$Resolution
      )
    })

    shiny::observeEvent(

      input$save_resolution,

      {

        shiny::req(selected_conflict())

        row <- selected_conflict()

        resolution_value <- ifelse(
          input$resolution_choice == "Custom",
          input$custom_resolution,
          input$resolution_choice
        )

        new_rule <- tibble::tibble(
          Variable = row[[VariableCol]],
          Column = row$Column,
          Resolution = resolution_value
        )

        resolutions(

          dplyr::bind_rows(
            resolutions(),
            new_rule
          ) %>%

            dplyr::group_by(
              Variable,
              Column
            ) %>%

            dplyr::slice_tail(
              n = 1
            ) %>%

            dplyr::ungroup()
        )
      }
    )

    merge_rules <- shiny::reactive({
      list(CodebookNames = names(codebooks), AutoTypeMapping = auto_type_mapping,
        ConflictSnapshot = as.data.frame(conflicts[, c(VariableCol, "Column")]),
        VariableRules = as.data.frame(dplyr::rename(resolutions(), PreferredValue = "Resolution")))
    })

    # Export ---------------------------------------------------------------

    shiny::observeEvent(

      input$generate_rules,

      {

        # dput quotes labels and handles a rules table with zero rows.
        rules_code <- paste0("MergeRules <- ", paste(utils::capture.output(
          dput(merge_rules())), collapse = "\n"))

        shiny::updateTextAreaInput(
          session,
          "rules_text",
          value = rules_code
        )
      }
    )

    shiny::observeEvent(

      input$copy_rules,

      {

        shinyjs::runjs("

          var copyText = document.getElementById('rules_text');

          copyText.select();

          copyText.setSelectionRange(0, 99999);

          document.execCommand('copy');

        ")

        shiny::showNotification(
          "Merge rules copied to clipboard.",
          type = "message"
        )
      }
    )

    # Preview --------------------------------------------------------------

    merged_preview <- shiny::reactive({
      Codebook_Merge(codebooks, Rules = merge_rules(), VariableCol = VariableCol, warn = FALSE)$Codebook
    })

    output$merged_preview <- DT::renderDT({

      DT::datatable(

        merged_preview(),

        options = list(
          scrollY = "650px",
          paging = FALSE,
          scrollX = TRUE
        ),

        rownames = FALSE
      )
    })

    output$download_merged <- shiny::downloadHandler(

      filename = function() {
        "MergedCodebook.csv"
      },

      content = function(file) {

        utils::write.csv(
          merged_preview(),
          file,
          row.names = FALSE
        )
      }
    )
  }

  shiny::shinyApp(ui, server)
}


# =============================================================================
# Codebook_Merge
# =============================================================================

#' Merge multiple codebooks using harmonization rules
#'
#' Merge metadata by variable name. Use [Codebook_MergeApp()] to review
#' differences across sources and save your choices as rules.
#'
#' @details Within one source, separate rows for `0=None` and `1=Mild`
#' become `0=None;1=Mild`. The order determines ordinal levels in [RevalueData()].
#' A conflicting label, level order or other metadata within a source stops
#' the merge and identifies the rows to review.
#'
#' Across sources, review `ConflictReport`. Without a rule the first nonblank
#' value in source order is used. Set `strict = TRUE` to stop on any unresolved
#' difference. Rules exported by the app retain its type mapping setting.
#'
#' @param codebooks Named list of codebook data frames.
#' @param Rules Optional harmonization rules generated from
#'   `Codebook_MergeApp()`.
#' @param VariableCol Name of variable identifier column.
#' @param warn Logical; emit warnings.
#' @param strict Logical; stop on unresolved conflicts.
#'
#' @return A list containing:
#' \describe{
#'   \item{Codebook}{Merged harmonized codebook}
#'   \item{ConflictReport}{Detected conflicts}
#'   \item{AppliedRules}{Applied rules}
#' }
#'
#' @examples
#' df_A <- data.frame(Variable = c("Severity", "Severity"), Type = "Ordinal",
#'   Code = c("0=None", "1=Mild"))
#' df_B <- data.frame(Variable = "Severity", Type = "Ordinal", Code = "0=None;1=Mild")
#' merged <- Codebook_Merge(list(A = df_A, B = df_B), strict = TRUE)
#' merged$Codebook
#' merged$ConflictReport
#' @export
#' @seealso [Codebook_MergeApp()], [RevalueData()]

Codebook_Merge <- function(
    codebooks,
    Rules = NULL,
    VariableCol = "Variable",
    warn = TRUE,
    strict = FALSE
) {

  codebooks <- .PrepareMergeCodebooks(codebooks, VariableCol, isTRUE(Rules$AutoTypeMapping))

  # Standardize structure --------------------------------------------------

  all_columns <- unique(
    unlist(
      purrr::map(
        codebooks,
        colnames
      )
    )
  )

  codebooks_std <- purrr::imap(

    codebooks,

    function(cb, source_name) {

      missing_cols <- setdiff(
        all_columns,
        colnames(cb)
      )

      if (length(missing_cols) > 0) {
        cb[missing_cols] <- NA
      }

      cb <- cb[, all_columns]

      cb <- cb %>%

        dplyr::mutate(
          dplyr::across(
            everything(),
            as.character
          )
        )

      cb$SourceCodebook <- source_name
      cb
    }
  )

  merged_long <- dplyr::bind_rows(
    codebooks_std
  )

  metadata_cols <- setdiff(
    colnames(merged_long),
    c(
      VariableCol,
      "SourceCodebook"
    )
  )

  # Long comparison --------------------------------------------------------

  long_compare <- merged_long %>%

    dplyr::mutate(
      dplyr::across(
        everything(),
        as.character
      )
    ) %>%

    tidyr::pivot_longer(
      cols = dplyr::all_of(metadata_cols),
      names_to = "Column",
      values_to = "Value"
    ) %>%

    dplyr::filter(
      !is.na(Value),
      Value != ""
    )

  # Conflict report --------------------------------------------------------

  conflict_report <- long_compare %>%

    dplyr::group_by(
      .data[[VariableCol]],
      Column
    ) %>%

    dplyr::summarise(
      Values = paste(
        unique(Value),
        collapse = " | "
      ),
      n_unique = dplyr::n_distinct(Value),
      .groups = "drop"
    ) %>%

    dplyr::filter(
      n_unique > 1
    )

  # Prepare rules ----------------------------------------------------------

  if (
    !is.null(Rules) &&
    "VariableRules" %in% names(Rules)
  ) {

    rule_table <- Rules$VariableRules

  } else {

    rule_table <- tibble::tibble(
      Variable = character(),
      Column = character(),
      PreferredValue = character()
    )
  }

  if (!all(c("Variable", "Column", "PreferredValue") %in% names(rule_table)) ||
      anyDuplicated(rule_table[c("Variable", "Column")])) {
    stop("Supply one PreferredValue per Variable and Column.")
  }
  rule_table_renamed <- dplyr::rename(rule_table, !!VariableCol := "Variable")
  keys <- c(VariableCol, "Column")
  unresolved_conflicts <- dplyr::anti_join(conflict_report, rule_table_renamed, by = keys)
  if (strict && nrow(unresolved_conflicts)) stop("Unresolved conflicts detected in strict mode.")
  if (warn && nrow(unresolved_conflicts)) {
    warning(nrow(unresolved_conflicts), " unresolved conflicts detected.", call. = FALSE)
  }

  # Keep variables with empty metadata and let only the variable identify a row.
  df_Keys <- unique(merged_long[VariableCol])
  df_Values <- long_compare %>%
    dplyr::group_by(.data[[VariableCol]], .data$Column) %>%
    dplyr::summarise(Value = dplyr::first(.data$Value), .groups = "drop") %>%
    dplyr::left_join(rule_table_renamed, by = keys) %>%
    dplyr::mutate(Value = dplyr::coalesce(as.character(.data$PreferredValue), .data$Value)) %>%
    tidyr::pivot_wider(id_cols = dplyr::all_of(VariableCol), names_from = "Column", values_from = "Value")
  merged_codebook <- dplyr::left_join(df_Keys, df_Values, by = VariableCol)
  for (field in setdiff(metadata_cols, names(merged_codebook))) {
    merged_codebook[[field]] <- rep(NA_character_, nrow(merged_codebook))
  }
  merged_codebook <- merged_codebook[, c(VariableCol, metadata_cols), drop = FALSE]

  # Return result ----------------------------------------------------------

  list(

    Codebook = merged_codebook,

    ConflictReport = conflict_report,

    AppliedRules = rule_table
  )
}
