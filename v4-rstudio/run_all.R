# Open CaCx-v4.Rproj first. Each numbered script reads from the project root.
stopifnot(file.exists("CaCx-v4.Rproj"))
lib <- file.path(".project-library",R.version$platform,paste(R.version$major,R.version$minor,sep="."))
if (dir.exists(lib)) .libPaths(c(normalizePath(lib),.libPaths()))
needed <- c("digest","Matrix","survival","fgsea","matrixStats","msigdbr")
missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if (length(missing)) stop("Restore the packages with source('setup.R') first: ",paste(missing,collapse=", "))
source("prepare_inputs.R",local=TRUE)
for (script in sort(list.files("scripts",pattern="^[0-9]+_.*[.]R$",full.names=TRUE))) {
  message("Running ", script)
  sys.source(script,envir=new.env(parent=globalenv()))
}
capture.output(sessionInfo(),file="results/run_sessionInfo.txt")
message("Completed all 11 analyses. See results/07_figure5_revised and results/08_single_cell_supplement.")
