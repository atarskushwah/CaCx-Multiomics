# Restore the tested dependencies into a platform-specific project library.
options(repos=c(CRAN="https://cloud.r-project.org"))
if (!requireNamespace("renv",quietly=TRUE)) install.packages("renv")
lib <- file.path(".project-library",R.version$platform,paste(R.version$major,R.version$minor,sep="."))
dir.create(lib,recursive=TRUE,showWarnings=FALSE)
renv::restore(project=getwd(),lockfile="renv.lock",library=normalizePath(lib),prompt=FALSE)
.libPaths(c(normalizePath(lib),.libPaths()))
