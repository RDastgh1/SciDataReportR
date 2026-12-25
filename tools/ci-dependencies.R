# Run before setup-r-dependencies. Both workflows use the same optional
# packages. PMBio peer and the archived fastshap need separate installs.
suggests <- read.dcf("DESCRIPTION")[1L, "Suggests"]
vars_Suggested <- trimws(sub(" *[(].*", "", strsplit(suggests, ",", fixed = TRUE)[[1L]]))
vars_CI <- setdiff(vars_Suggested, c("peer", "fastshap"))
stopifnot(length(vars_CI) > 0L, all(grepl("^[A-Za-z][A-Za-z0-9.]*$", vars_CI)))
cat("optional=", paste(vars_CI, collapse = ", "), "\n", sep = "",
    file = Sys.getenv("GITHUB_OUTPUT"), append = TRUE)
