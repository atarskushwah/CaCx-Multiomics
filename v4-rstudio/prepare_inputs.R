# Populate missing public inputs for a GitHub checkout. Local deliverables include them.
local({
  fetch <- function(url,path) {
    if (file.exists(path)) return(invisible())
    dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
    tmp <- tempfile(tmpdir=dirname(path))
    on.exit(unlink(tmp))
    download.file(url,tmp,mode="wb",quiet=TRUE)
    stopifnot(file.rename(tmp,path))
  }
  folder <- "inputs/single-cell"
  manifest <- read.table(file.path(folder,"input-sha256.txt"),col.names=c("hash","name"))
  for (name in manifest$name) fetch(paste0("https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/305/E-MTAB-12305/Files/",name),file.path(folder,name))
  m <- read.delim("inputs/bulk/provenance/GDC-mutations-manifest.tsv")
  for (i in seq_len(nrow(m))) fetch(paste0("https://api.gdc.cancer.gov/data/",m$id[i]),file.path("inputs/mutations",m$id[i],m$filename[i]))
})
