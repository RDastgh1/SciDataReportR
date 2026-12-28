# Called by tools/build-home.R. All records are fictional, one per person.
# Only the supported edits that affect the numbers need separate R results.
BuildCodebookDemo <- function() {
  stopifnot(as.character(packageVersion("SciDataReportR")) == read.dcf("DESCRIPTION")[1, "Version"])
  df_Raw <- data.frame(
    clinic = rep(c("Clinic A", "Clinic B"), each = 30),
    wait = c(12, 19, 26, 15, 22, 15, 20, 13, 24, 32, 38, 24, 18, 17, 21,
             25, 30, 27, 18, 22, 11, 17, 28, 16, 14, 999, 25, 20, 29, 19,
             24, 32, 38, 20, 34, 29, 21, 35, 31, 15, 19, 27, 26, 28, 33,
             15, 42, 28, 33, 29, 30, 20, 14, 26, 25, 27, 38, 21, 26, 39),
    visit = c(rep(1:3, c(15, 9, 6)), rep(1:3, c(8, 10, 12))),
    age = c(54, 43, 61, 55, 72, 48, 63, 47, 39, 29, 51, 67, 60, 62, 38,
            49, 44, 58, 34, 68, 56, 61, 45, 61, 50, 69, 49, 56, 41, 58,
            56, 71, 48, 57, 59, 32, 64, 75, 52, 34, 60, 49, 67, 41, 61,
            52, 45, 38, 49, 65, 57, 47, 62, 58, 63, 29, 68, 52, 55, 73),
    fatigue = c(3, 6, 8, 2, 4, 6, 4, 5, 8, 2, 3, 4, 1, 7, 3, 8, 7, 5, 4, 6,
                4, 6, 9, 2, 6, 4, 5, 1, 3, 5, 4, 6, 8, 4, 5, 6, 9, 2, 4, 6,
                5, 7, 3, 6, 5, 4, 8, 7, 6, 3, 7, 4, 2, 5, 6, 4, 5, 8, 3, 2)
  )
  df_Book <- data.frame(
    Variable = names(df_Raw),
    Label = c("Clinic", "Wait time (minutes)", "Visit type", "Age", "Fatigue score (0–10)"),
    Category = c("Study site", "Visits", "Visits", "Demographics", "Demographics"),
    Type = c("Categorical", rep("Double", 4)),
    MissingCode = NA_character_, Recode = NA_character_, Code = NA_character_
  )
  df_Study <- df_Book
  df_Study$MissingCode[df_Study$Variable == "wait"] <- "999"
  df_Study[df_Study$Variable == "visit", c("Type", "Recode", "Code")] <-
    list("Categorical", "yes", "1 = In person; 2 = Phone; 3 = Video")
  df_Study$Label[df_Study$Variable == "age"] <- "Age at visit (years)"
  df_Study$Category[df_Study$Variable == "fatigue"] <- "Symptoms"

  BuildResult <- function(codebook, variable) {
    df_Data <- SciDataReportR::RevalueData(df_Raw, codebook)$RevaluedData
    comparison <- SciDataReportR::MakeComparisonTable(
      data = df_Data, group_var = "clinic", variables = variable, AddEffectSize = TRUE
    )
    df_Result <- comparison$Results
    df_Table <- comparison$table_body
    groups <- split(df_Data[[variable]], df_Data$clinic)
    categorical <- is.factor(df_Data[[variable]])
    row_type <- if (categorical) "level" else "label"
    df_Rows <- df_Table[df_Table$row_type == row_type, ]
    stopifnot(nrow(df_Result) == 1L, df_Result$Status == "ok",
              identical(names(groups), c(df_Result$Group1, df_Result$Group2)),
              df_Result$N == sum(!is.na(df_Data[[variable]])))
    # Check each displayed comparison independently of the table formatter.
    if (categorical) {
      counts <- table(df_Data[[variable]], df_Data$clinic)
      check <- stats::chisq.test(counts)
      stopifnot(all(check$expected >= 5), identical(rownames(counts), df_Rows$label))
      points <- unname(lapply(groups, function(x) as.integer(table(x))))
    } else {
      check <- stats::t.test(groups[[1]], groups[[2]])
      points <- unname(lapply(groups, function(x) sort(as.numeric(x))))
    }
    stopifnot(isTRUE(all.equal(df_Result$PValue, unname(check$p.value), tolerance = 1e-10)))
    list(
      levels = if (categorical) df_Rows$label else NULL,
      points = points, n = unname(vapply(groups, function(x) sum(!is.na(x)), integer(1))),
      stats = list(I(df_Rows$stat_1), I(df_Rows$stat_2)),
      test = df_Result$Test, p = df_Result$PValue, effect = df_Result$effect_size,
      effectName = df_Result$ES_Method
    )
  }
  vars_Demo <- df_Book$Variable[-1]
  results <- lapply(vars_Demo, function(variable) BuildResult(df_Book, variable))
  names(results) <- vars_Demo
  results$waitClean <- BuildResult(df_Study, "wait")
  results$visitClean <- BuildResult(df_Study, "visit")
  stopifnot(identical(results$waitClean$n, c(29L, 30L)),
            identical(results$visitClean$n, c(30L, 30L)))
  list(original = df_Book[-1, ], study = df_Study[-1, ],
       groups = unique(df_Raw$clinic), totals = as.integer(table(df_Raw$clinic)),
       results = results)
}
