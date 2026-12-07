# Run S6c, S7, S10 and S11 from the archived analysis inputs and R code.
local({
  project <- getwd()
  bundle <- normalizePath(file.path("inputs",
    "bulk"), mustWork=TRUE)
  work <- tempfile("secondary_bulk_")
  dir.create(work)
  for (folder in c("analysis-data", "tables")) {
    stopifnot(file.copy(file.path(bundle,folder), work, recursive=TRUE))
  }
  dir.create(file.path(work,"reproduced"))
  core <- file.path("results/10_bulk_core",paste0(c("stage","tme","survival","shared_probe"),".csv"))
  stopifnot(all(file.copy(core,file.path(work,"reproduced"))))
  run <- function() {
    old_libs <- Sys.getenv("R_LIBS",unset=NA_character_)
    Sys.setenv(R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
    on.exit(if(is.na(old_libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS=old_libs),add=TRUE)
    setwd(work)
    on.exit(setwd(project),add=TRUE)
    for (script in c("network","concordance","scan","hallmark","check")) {
      message("Running ",script," ...")
      status <- system2(file.path(R.home("bin"),"Rscript"),
                        c("--vanilla",shQuote(file.path(bundle,"scripts",paste0(script,".R")))))
      if (status != 0) stop("See messages above for ",script,".R")
    }
  }
  run()
  reproduced <- file.path(work,"reproduced")
  files <- paste0(c("S11","concordance","S7","hallmark"),".csv")
  tables <- lapply(file.path(reproduced,files),read.csv)
  counts <- vapply(tables,nrow,integer(1))
  stopifnot(all(counts == c(64,26,648,200)))
  network <- tables[[1]]
  out <- "results/11_secondary_bulk"
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  stopifnot(all(file.copy(file.path(reproduced,files),out,overwrite=TRUE)))
  cat("Verified: 26 concordance models, 648 cutpoint results and 200 Hallmark results.\n")
  cat("Full network model: ",sum(network$Histology_Stromal_Purity_Adjusted_BH_FDR < .05),
      " of 64 associations at 5% FDR.\n",sep="")
})
