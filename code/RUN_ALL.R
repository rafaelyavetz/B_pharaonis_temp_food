# Open this file in RStudio and click Source, or use Rscript RUN_ALL.R.
# The Python launcher reads ../data relative to its own path.
(function() {
  frames <- as.character(unlist(lapply(sys.frames(), function(x) x$ofile)))
  chosen <- frames[basename(frames) == "RUN_ALL.R"]
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script <- if (length(chosen)) tail(chosen,1L) else sub("^--file=", "", file_arg[1])
  if (!length(script) || is.na(script)) stop("Open RUN_ALL.R in RStudio and click Source.")
  windows <- .Platform$OS.type == "windows"
  python <- Sys.getenv("PYTHON", unset="")
  launcher_args <- character()
  if (!nzchar(python)) {
    candidates <- if (windows) c("py","python","python3") else c("python3","python")
    found <- Sys.which(candidates)
    found <- found[nzchar(found)]
    if (!length(found)) stop("Install Python 3 and the packages in code/requirements.txt.")
    python <- unname(found[1])
    if (windows && names(found)[1] == "py") launcher_args <- "-3"
  }
  r_exec <- file.path(R.home("bin"), if (windows) "Rscript.exe" else "Rscript")
  if (!nzchar(Sys.getenv("RSCRIPT")) && file.exists(r_exec)) Sys.setenv(RSCRIPT=r_exec)
  driver <- file.path(dirname(normalizePath(script)), "run_analysis.py")
  status <- system2(python, c(launcher_args,shQuote(driver)))
  if (status != 0) stop("Analysis failed. See the reported run directory and logs.")
})()
