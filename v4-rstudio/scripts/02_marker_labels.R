# Run from the project root after 01_single_cell_qc.R.
local({
  source_dir <- "inputs"
  inputs <- file.path(source_dir, "single-cell")
  archive <- file.path(source_dir, "single-cell-archive")
  qc <- read.csv("results/01_single_cell_qc/qc_comparison.csv")
  stopifnot(identical(qc$Sample, paste0("T", 1:4)), all(qc$Match))
  panels <- list(
    Epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT14"),
    Fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA"),
    Contractile = c("ACTA2", "TAGLN", "MYH11", "RGS5", "CSPG4"),
    Endothelial = c("PECAM1", "VWF", "KDR", "CLDN5"),
    Myeloid = c("LST1", "TYROBP", "CD68", "FCER1G"),
    Neutrophil = c("FCGR3B", "CSF3R", "CXCR2", "FPR1"),
    T_NK = c("CD3D", "CD3E", "NKG7", "TRAC"),
    B_plasma = c("MS4A1", "CD79A", "MZB1", "JCHAIN"),
    Mast = c("TPSAB1", "TPSB2", "KIT")
  )
  assign_sample <- function(sample) {
    message("Scoring ", sample, " ...")
    path <- function(suffix) file.path(inputs, paste0(sample, suffix))
    symbols <- read.delim(path("features.tsv.gz"), header = FALSE, quote = "",
                          colClasses = "character")[[2]]
    barcodes <- read.delim(path("barcodes.tsv.gz"), header = FALSE)[[1]]
    con <- gzfile(path("matrix.mtx.gz"), "rt")
    on.exit(close(con))
    counts <- methods::as(Matrix::readMM(con), "CsparseMatrix")
    stopifnot(nrow(counts) == length(symbols), ncol(counts) == length(barcodes))
    total <- Matrix::colSums(counts)
    mito <- Matrix::colSums(counts[startsWith(symbols, "MT-"), , drop = FALSE])
    keep <- total >= 200 & diff(counts@p) >= 200 & mito / pmax(total, 1) <= 0.10
    stopifnot(sum(keep) == qc$QCPass[qc$Sample == sample])
    score_panel <- function(markers) {
      # As in analyse.py, only uniquely mapped markers enter the mean.
      unique_symbols <- markers[vapply(markers, function(m) sum(symbols == m) == 1L, logical(1))]
      if (!length(unique_symbols)) stop("No usable markers for panel: ", paste(markers, collapse = ", "))
      x <- as.matrix(counts[match(unique_symbols, symbols), keep, drop = FALSE])
      colMeans(log1p(sweep(10000 * x, 2, total[keep], "/")))
    }
    scores <- vapply(panels, score_panel, numeric(sum(keep)))
    best <- max.col(scores, ties.method = "first")
    positions <- cbind(seq_len(nrow(scores)), best)
    top <- scores[positions]
    scores[positions] <- -Inf
    second <- scores[cbind(seq_len(nrow(scores)), max.col(scores, ties.method = "first"))]
    label <- names(panels)[best]
    label[top < 0.25 | top - second < 0.15] <- "Unassigned"
    data.frame(sample = sample, barcode = barcodes[keep], marker_label = label)
  }

  labels <- do.call(rbind, lapply(qc$Sample, assign_sample))
  ref <- read.csv(file.path(archive, "marker_labels.csv.gz"))
  key <- function(x) paste(x$sample, x$barcode, sep = "/")
  stopifnot(!anyDuplicated(key(labels)), !anyDuplicated(key(ref)),
            setequal(key(labels), key(ref)))
  archived <- ref$marker_label[match(key(labels), key(ref))]
  same <- labels$marker_label == archived
  counts <- with(labels, table(sample, factor(marker_label, levels = c(names(panels), "Unassigned"))))
  out <- file.path("results", "02_marker_labels")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(labels, file.path(out, "marker_labels.csv"), row.names = FALSE)
  write.csv(as.data.frame.matrix(counts), file.path(out, "population_counts.csv"))
  print(counts)
  cat("Matching archived barcode labels:", sum(same), "of", nrow(labels), "\n")
  if (!all(same)) {
    print(table(R = labels$marker_label[!same], Archive = archived[!same]))
    stop("Review label discrepancies before continuing.")
  }
})
