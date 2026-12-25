# Run before setup-r-dependencies. Both workflows use the same optional
# packages. PMBio peer and the archived fastshap need separate installs.
suggests <- read.dcf("DESCRIPTION")[1L, "Suggests"]
vars_Suggested <- trimws(sub(" *[(].*", "", strsplit(suggests, ",", fixed = TRUE)[[1L]]))
vars_CI <- setdiff(vars_Suggested, c("peer", "fastshap"))
stopifnot(length(vars_CI) > 0L, all(grepl("^[A-Za-z][A-Za-z0-9.]*$", vars_CI)))
# Linux compiles BiocParallel 1.46.0 against its bundled Boost 1.87 patch.
# BH 1.93 changed construct_n(). Recheck the pin when BiocParallel updates.
if (identical(Sys.getenv("RUNNER_OS"), "Linux")) {
  vars_CI <- c(vars_CI, "BH=url::https://cran.r-project.org/src/contrib/Archive/BH/BH_1.87.0-1.tar.gz")
}
cat("optional=", paste(vars_CI, collapse = ", "), "\n", sep = "",
    file = Sys.getenv("GITHUB_OUTPUT"), append = TRUE)
