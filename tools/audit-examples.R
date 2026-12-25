# Parse all executable and optional examples, including chunks skipped during rendering.
library(SciDataReportR)
exports <- getNamespaceExports("SciDataReportR")
aliases <- readLines("man/SciDataReportR-deprecated.Rd")
aliases <- sub("^.*\\{(.*)\\}$", "\\1", grep("^\\\\alias", aliases, value = TRUE))
ReadChunks <- function(file) {
  x <- readLines(file, warn = FALSE)
  chunks <- grep("^```(\\{r[ ,}]| *r$)",x)
  fences <- grep("^``` *$",x)
  unlist(lapply(chunks,function(start) {
    end <- min(fences[fences > start])
    if (!is.finite(end)) stop("Unclosed chunk in ",file)
    if(end == start + 1) return(NULL)
    x[(start+1):(end-1)]
  }))
}

FindCalls <- function(expr) {
  if (!is.call(expr)) return(NULL)
  action <- expr[[1]]
  if (is.call(action) && identical(action[[1]], as.name("::"))) action <- action[[3]]
  out <- NULL
  if (is.symbol(action) && as.character(action) %in% exports) {
    name <- as.character(action)
    args <- formals(getExportedValue("SciDataReportR",name))
    old <- names(args)[vapply(args,function(arg) "deprecated" %in% all.names(arg),logical(1))]
    used <- setdiff(names(expr),"")
    unexpected <- if(!"..." %in% names(args)) setdiff(used,names(args))
    out <- data.frame(Function = name, Deprecated = name %in% aliases,
      OldArguments = paste(intersect(used,old),collapse=", "),
      UnknownArguments = paste(unexpected,collapse=", "))
  }
  children <- lapply(as.list(expr), function(x) if(!missing(x)) FindCalls(x))
  do.call(rbind,c(list(out),children))
}

ScanFile <- function(file) {
  code <- if (grepl("[.]Rd$",file)) capture.output(tools::Rd2ex(file)) else ReadChunks(file)
  expr <- tryCatch(parse(text = code),error = function(e) stop(file, " ",conditionMessage(e)))
  df_Calls <- do.call(rbind,lapply(expr,FindCalls))
  if (is.null(df_Calls)) return(NULL)
  data.frame(Source=file, df_Calls)
}
files <- c("README.Rmd", list.files("vignettes",pattern="[.](qmd|Rmd)$",full.names=TRUE),
           list.files("man",pattern="[.]Rd$",full.names=TRUE))
df_Calls <- do.call(rbind,lapply(files,ScanFile))
dir.create("audit/website",recursive=TRUE,showWarnings=FALSE)
write.csv(df_Calls,"audit/website/example-calls.csv",row.names=FALSE)
message(length(files)," files parsed. ",nrow(df_Calls)," calls to exported functions.")
print(unique(subset(df_Calls, Deprecated | nzchar(OldArguments) | nzchar(UnknownArguments))))
