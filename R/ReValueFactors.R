#' Recode values as factors
#'
#' Recode selected columns and convert them to factors. Values absent from
#' the mapping retain their original text.
#'
#' @param data Data frame to recode.
#' @param codebook Data frame with `Variable`, `Recode` and `Code`. Use
#'   `Recode = "yes"` and separate mappings with commas, e.g., `0=No,1=Yes`.
#'   [RevalueData()] uses semicolons by default.
#'
#' @return The revalued dataset.
#' @param DatatoRevalue \strong{Deprecated} (since 19.15.0). Use \code{data} instead.
#' @param VarTypes \strong{Deprecated} (since 19.15.0). Use \code{codebook} instead.
#' @examples
#' df_Raw <- data.frame(response = c(0, 1, 1, NA))
#' df_Codebook <- data.frame(
#'   Variable = "response", Recode = "yes", Code = "0=No,1=Yes"
#' )
#' df_Recoded <- ReValueFactors(df_Raw, df_Codebook)
#' table(df_Recoded$response, useNA = "always")
#'
#' @noRd
ReValueFactors <- function(data,
    codebook,
    DatatoRevalue = lifecycle::deprecated(),
    VarTypes = lifecycle::deprecated()) {
  # Deprecated argument shims (SciDataReportR 19.15.0)
  if (lifecycle::is_present(DatatoRevalue)) {
    lifecycle::deprecate_warn("19.15.0", "ReValueFactors(DatatoRevalue)", "ReValueFactors(data)")
    data <- DatatoRevalue
  }
  if (!missing(data)) DatatoRevalue <- data
  if (lifecycle::is_present(VarTypes)) {
    lifecycle::deprecate_warn("19.15.0", "ReValueFactors(VarTypes)", "ReValueFactors(codebook)")
    codebook <- VarTypes
  }
  if (!missing(codebook)) VarTypes <- codebook

  # Initialize the revalued data with the original data
  RevaluedData <- DatatoRevalue

  # Get variables in data that are also in VarTypes
  vars <- VarTypes$Variable[VarTypes$Variable %in% colnames(RevaluedData)]

  # Iterate over variables
  for (var in vars) {
    rc <- VarTypes$Recode[VarTypes$Variable == var]
    if (!is.na(rc) && rc == "yes") {
      # Split the code and create lookup table
      lookup <- data.frame(t(sapply(strsplit(as.character(VarTypes$Code[VarTypes$Variable == var]), ",")[[1]],
                                    function(x) strsplit(x, "=")[[1]])), row.names = NULL)
      lookup$X1 <- trimws(lookup$X1)
      lookup$X2 <- trimws(lookup$X2)

      # Match original values to revalue codes
      newvarind <- match(RevaluedData[[var]], lookup$X1, nomatch = -999)
      newvarmatch <- as.character(RevaluedData[[var]])
      newvarmatch[newvarind != -999] <- lookup$X2[newvarind[newvarind != -999]]

      # Revalue the factor variable
      RevaluedData[[var]] <- as.factor(newvarmatch)
    }
  }

  return(RevaluedData)
}
