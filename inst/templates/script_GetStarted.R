# Open the project in RStudio and run this script from the project root.
library(SciDataReportR)
library(here)
library(readr)
library(readxl)

CreateProjectFolders(here::here())
fn_Project <- here::here(".here")
if (!file.exists(fn_Project)) file.create(fn_Project)

# Put the data in Data/Raw. Use the same filename in the report.
fn_Data <- here::here("Data", "Raw", "StudyData.csv")
fn_Draft <- here::here("Data", "Clean", "VariableTypesUnedited.csv")
fn_VarTypes <- here::here("Data", "Clean", "VariableTypes.csv")
fn_Report <- here::here("Reports", "EDA_Report.qmd")

if (!file.exists(fn_Report)) use_EDATemplate(fn_Report)
if (file.exists(fn_Data)) {
  df_Raw <- switch(tolower(tools::file_ext(fn_Data)),
    csv = readr::read_csv(fn_Data, show_col_types = FALSE),
    xlsx = readxl::read_xlsx(fn_Data),
    stop("Use a CSV or XLSX file."))
  if (!file.exists(fn_VarTypes) && !file.exists(fn_Draft)) {
    Codebook_CreateTemplate(df_Raw, fn_Draft)
    message("Review types, labels, missing codes and exclusions in ", fn_Draft,
      ". Save the edited copy as ", fn_VarTypes)
  }
} else {
  message("Copy the study data to ", fn_Data, " and rerun this script.")
}

# Set the report's codebook parameter to null for manual recoding.
# Existing files are left in place when you rerun this script.
print(sessionInfo())
# save.image(file = here::here("Data", "Clean", "ProjectSetup.RData"))
