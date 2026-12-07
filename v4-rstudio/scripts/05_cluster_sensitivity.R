# Per-specimen R sensitivity analysis. Requires Matrix and base R.
# Exact uncentred SVD via a 2000-feature Gram matrix; Lloyd k-means with
# ten R random starts. Numerical routines and initialization differ from sklearn.
local({
  root <- "inputs"
  input <- file.path(root, "single-cell")
  archive <- file.path(root, "single-cell-archive")
  out <- "results/05_cluster_sensitivity"
  kept <- read.csv("results/02_marker_labels/marker_labels.csv")
  old <- read.csv(file.path(archive, "cluster_labels.csv.gz"))
  genes <- strsplit("DES CNN1 OGN LGALS7B LGALS7 KRT5 KRT6A PKP1 S100A8 S100A9", " ")[[1]]
  panels <- strsplit(c(Epithelial="EPCAM KRT8 KRT18 KRT19 KRT14",
    Fibroblast="COL1A1 COL1A2 DCN LUM PDGFRA", Contractile="ACTA2 TAGLN MYH11 RGS5 CSPG4",
    Endothelial="PECAM1 VWF KDR CLDN5", Myeloid="LST1 TYROBP CD68 FCER1G",
    Neutrophil="FCGR3B CSF3R CXCR2 FPR1", T_NK="CD3D CD3E NKG7 TRAC",
    B_plasma="MS4A1 CD79A MZB1 JCHAIN", Mast="TPSAB1 TPSB2 KIT"), " ")
  run <- function(s) {
    message("Preparing ", s)
    path <- function(end) file.path(input, paste0(s, end))
    sym <- read.delim(path("features.tsv.gz"), header=FALSE, quote="", colClasses="character")[[2]]
    bar <- read.delim(path("barcodes.tsv.gz"), header=FALSE)[[1]]
    con <- gzfile(path("matrix.mtx.gz"), "rt")
    on.exit(close(con))
    x <- methods::as(Matrix::readMM(con), "CsparseMatrix")
    ids <- kept$barcode[kept$sample == s]
    j <- match(ids, bar)
    stopifnot(!anyNA(j), !anyDuplicated(ids), !anyDuplicated(bar),
              length(sym) == nrow(x), length(bar) == ncol(x))
    x <- x[, j, drop=FALSE]
    x <- x %*% Matrix::Diagonal(x=10000 / Matrix::colSums(x))
    only_unique <- function(g) match(g, sym)[vapply(g, function(a) sum(sym == a) == 1, logical(1))]
    rows <- only_unique(genes)
    stopifnot(length(rows) == length(genes))
    y <- as.matrix(x[rows, , drop=FALSE])
    x@x <- log1p(x@x)
    scores <- vapply(panels, function(g) {
      i <- only_unique(g)
      stopifnot(length(i) > 0)
      Matrix::colMeans(x[i, , drop=FALSE])
    }, numeric(length(ids)))
    variance <- Matrix::rowMeans(x^2) - Matrix::rowMeans(x)^2
    eligible <- which(!(sym %in% genes) & !startsWith(sym, "MT-"))
    selected <- eligible[order(variance[eligible], decreasing=TRUE)[seq_len(2000)]]
    z <- x[selected, , drop=FALSE]
    directions <- eigen(as.matrix(Matrix::tcrossprod(z)), symmetric=TRUE)$vectors[, 1:30]
    embedding <- as.matrix(Matrix::crossprod(z, directions))
    cell_tables <- cluster_tables <- expression_tables <- list()
    for (k in c(15, 25, 35)) {
      message(s, ": fitting ", k, " clusters")
      set.seed(42)
      fit <- kmeans(embedding, centers=k, nstart=10, iter.max=300, algorithm="Lloyd")
      if (fit$iter > 300 || any(fit$size == 0)) stop("Invalid fit for ", s, ", k=", k)
      cl <- fit$cluster
      means <- rowsum(scores, cl, reorder=TRUE) / fit$size
      labels <- apply(means, 1, function(v) {
        idx <- order(v, decreasing=TRUE)
        if (v[idx[1]] >= 0.25 && v[idx[1]] - v[idx[2]] >= 0.15) names(v)[idx[1]] else "Unassigned"
      })
      pop <- unname(labels[cl])
      key <- as.character(k)
      cluster_tables[[key]] <- data.frame(Sample=s, K=k, Cluster=seq_len(k),
        CellCount=fit$size, CellType=unname(labels), means)
      cell_tables[[key]] <- data.frame(Sample=s, K=k, Barcode=ids, Cluster=cl, CellType=pop,
                                       SVD1=embedding[,1], SVD2=embedding[,2])
      expression_tables[[key]] <- do.call(rbind, lapply(unique(pop), function(p) {
        cells <- y[, pop == p, drop=FALSE]
        data.frame(Sample=s, K=k, CellType=p, Gene=genes, CellCount=ncol(cells),
                   MeanCP10K=rowMeans(cells), PercentExpressing=100 * rowMeans(cells > 0))
      }))
    }
    lapply(list(labels=cell_tables, scores=cluster_tables, expression=expression_tables),
           function(tables) do.call(rbind, tables))
  }
  fits <- lapply(paste0("T", 1:4), run)
  collect <- function(name) do.call(rbind, lapply(fits, "[[", name))
  labels <- collect("labels")
  primary <- subset(labels, K == 25)
  key <- function(x) paste(x$Sample, x$Barcode, sep="/")
  stopifnot(!anyDuplicated(key(primary)), !anyDuplicated(key(old)), setequal(key(primary), key(old)))
  primary$ArchiveType <- old$CellType[match(key(primary), key(old))]
  primary$Agreement <- primary$CellType == primary$ArchiveType
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  write.csv(labels, file.path(out, "cluster_labels.csv"), row.names=FALSE)
  write.csv(collect("scores"), file.path(out, "cluster_marker_scores.csv"), row.names=FALSE)
  write.csv(collect("expression"), file.path(out, "cluster_expression.csv"), row.names=FALSE)
  write.csv(as.data.frame(with(primary, table(Sample, CellType, ArchiveType))),
            file.path(out, "k25_population_agreement.csv"), row.names=FALSE)
  capture.output(sessionInfo(), file=file.path(out, "sessionInfo.txt"))
  cat("R-inferred population counts at k = 25\n")
  print(with(primary, table(Sample, CellType)))
  cat("Percent of barcode population labels matching archive at k = 25\n")
  print(round(100 * tapply(primary$Agreement, primary$Sample, mean), 2))
})
