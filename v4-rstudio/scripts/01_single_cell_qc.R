# Run from the Cacx Multiomics v4.0 RStudio project.
local({
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("Install Matrix with install.packages('Matrix'), then rerun.")
  }
  source_dir <- "inputs"
  inputs <- file.path(source_dir, "single-cell")
  archive <- file.path(source_dir, "single-cell-archive")
  specimens <- paste0("T", 1:4)
  targets <- c("DES", "CNN1", "OGN", "LGALS7B", "LGALS7", "KRT5",
               "KRT6A", "PKP1", "S100A8", "S100A9")
  manifest <- read.table(file.path(inputs, "input-sha256.txt"),
                         col.names = c("sha256", "filename"), colClasses = "character")
  expected <- as.vector(outer(specimens, c("features.tsv.gz", "barcodes.tsv.gz",
                                          "matrix.mtx.gz"), paste0))
  stopifnot(nrow(manifest) == 12L, setequal(manifest$filename, expected))
  for (i in seq_len(nrow(manifest))) {
    path <- file.path(inputs, manifest$filename[i])
    hash <- digest::digest(file=path, algo="sha256")
    if (length(hash) != 1L || substr(hash, 1, 64) != manifest$sha256[i]) {
      stop("Checksum failed for ", path)
    }
  }
  message("SHA-256 verified for all 12 input files.")

  check_specimen <- function(sample) {
    message("Reading ", sample, " ...")
    path <- function(suffix) file.path(inputs, paste0(sample, suffix))
    features <- read.delim(path("features.tsv.gz"), header = FALSE,
                           colClasses = "character", quote = "", comment.char = "")
    barcodes <- read.delim(path("barcodes.tsv.gz"), header = FALSE, colClasses = "character")
    con <- gzfile(path("matrix.mtx.gz"), "rt")
    on.exit(close(con))
    counts <- methods::as(Matrix::readMM(con), "CsparseMatrix")
    stopifnot(nrow(counts) == nrow(features), ncol(counts) == nrow(barcodes),
              !anyDuplicated(barcodes[[1]]))
    matches <- vapply(targets, function(g) sum(features[[2]] == g), integer(1))
    availability <- data.frame(Sample = sample, Gene = targets, FeatureMatches = unname(matches))
    total <- Matrix::colSums(counts)
    detected <- diff(counts@p)
    mt <- startsWith(features[[2]], "MT-")
    stopifnot(any(mt))
    mito_counts <- Matrix::colSums(counts[mt, , drop = FALSE])
    keep <- total >= 200 & detected >= 200 & mito_counts / pmax(total, 1) <= 0.10
    list(qc = data.frame(Sample = sample, InputCells = length(keep), QCPass = sum(keep)),
         genes = availability)
  }

  results <- lapply(specimens, check_specimen)
  qc <- do.call(rbind, lapply(results, "[[", "qc"))
  genes <- do.call(rbind, lapply(results, "[[", "genes"))
  reference <- read.csv(file.path(archive, "qc.csv"))
  stopifnot(!anyDuplicated(reference$Sample), setequal(reference$Sample, specimens))
  reference <- reference[match(qc$Sample, reference$Sample), ]
  qc$ArchivedInput <- reference$InputCells
  qc$ArchivedPass <- reference$QCPass
  qc$Match <- qc$InputCells == qc$ArchivedInput & qc$QCPass == qc$ArchivedPass
  out <- file.path("results", "01_single_cell_qc")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(qc, file.path(out, "qc_comparison.csv"), row.names = FALSE)
  write.csv(genes, file.path(out, "gene_availability.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
  print(qc, row.names = FALSE)
  cat("Total retained:", sum(qc$QCPass), "of", sum(qc$InputCells), "\n")
  cat("Unique target matches:", sum(genes$FeatureMatches == 1), "of", nrow(genes), "\n")
  if (!all(qc$Match) || any(genes$FeatureMatches != 1)) {
    print(subset(genes, FeatureMatches != 1), row.names = FALSE)
    stop("Review discrepancies before continuing.")
  }
})
