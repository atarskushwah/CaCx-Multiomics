# Assemble the R-derived single-cell supplement after scripts 01 through 07.
local({
  tables <- list(
    S14 = c("01_single_cell_qc/qc_comparison", "01_single_cell_qc/gene_availability",
            "02_marker_labels/population_counts"),
    S15 = c("03_specimen_expression/sample_expression",
            paste0("03_specimen_expression/summary_min", c(10, 20, 30))),
    S16 = c("05_cluster_sensitivity/cluster_expression", "05_cluster_sensitivity/cluster_marker_scores",
            "05_cluster_sensitivity/k25_population_agreement"),
    S17 = c("06_paired_sensitivity/paired_specimen_effects", "06_paired_sensitivity/paired_sensitivity_summary",
            "06_paired_sensitivity/paired_archive_comparison"),
    S18 = c("02_marker_labels/marker_labels", "05_cluster_sensitivity/cluster_labels")
  )
  paths <- unlist(tables, use.names = FALSE)
  src <- file.path("results", paste0(paths, ".csv"))
  stopifnot(all(file.exists(src)))
  data <- setNames(lapply(src, read.csv, check.names = FALSE), basename(paths))

  qc <- data$qc_comparison
  labels <- data$marker_labels
  clusters <- data$cluster_labels
  ids <- function(s, b) paste(s, b, sep = "/")
  keys <- ids(labels$sample, labels$barcode)
  stopifnot(!anyDuplicated(keys), all(qc$Match),
            all(as.integer(table(factor(labels$sample, levels=qc$Sample))) == qc$QCPass),
            setequal(unique(clusters$K), c(15,25,35)))
  for (k in c(15,25,35)) {
    sub <- clusters[clusters$K == k, ]
    key <- ids(sub$Sample, sub$Barcode)
    stopifnot(!anyDuplicated(key), setequal(key, keys))
  }

  # Rebuild the two Figure 5 heatmaps from eligible specimen means.
  x <- subset(data$sample_expression, CellCount >= 20)
  summary <- aggregate(cbind(MeanCP10K, PercentExpressing) ~ CellType + Gene, x, mean)
  figure <- data$summary_min20
  check <- merge(summary, figure, by=c("CellType","Gene"), suffixes=c(".calc",".fig"))
  stopifnot(nrow(check)==100L, nrow(summary)==100L, nrow(figure)==100L,
            max(abs(check$MeanCP10K.calc-check$MeanCP10K.fig)) < 1e-8,
            max(abs(check$PercentExpressing.calc-check$PercentExpressing.fig)) < 1e-8)

  # Independently enumerate both eligible and unavailable pairs in panel c.
  cluster <- subset(data$cluster_expression, K==25 & CellCount>=20)
  p <- subset(data$paired_specimen_effects, MinCells==20 & Method %in% c("cell_score","cluster_k25"))
  targets <- c(DES="Contractile", CNN1="Contractile", OGN="Fibroblast",
               LGALS7="Epithelial", LGALS7B="Epithelial")
  tested <- 0L
  for (method in c("cell_score","cluster_k25")) {
    source <- if (method=="cell_score") x else cluster
    for (g in names(targets)) {
      target <- targets[[g]]
      ref <- if (target=="Epithelial") "Fibroblast" else "Epithelial"
      for (s in qc$Sample) {
        z <- source[source$Gene==g & source$Sample==s, ]
        a <- z$MeanCP10K[z$CellType==target]
        b <- z$MeanCP10K[z$CellType==ref]
        value <- p$Difference[p$Method==method & p$Gene==g & p$Sample==s]
        if (length(a) && length(b)) {
          stopifnot(length(a)==1L, length(b)==1L, length(value)==1L, abs(value-(a-b))<1e-8)
          tested <- tested+1L
        } else stopifnot(!length(value))
      }
    }
  }
  stopifnot(tested==nrow(p))
  out <- "results/08_single_cell_supplement"
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  groups <- rep(names(tables), lengths(tables))
  filenames <- paste0(groups, "_", basename(paths), ".csv")
  stopifnot(all(file.copy(src, file.path(out, filenames), overwrite=TRUE)))
  metadata <- file.path("inputs", "single-cell",
                        "E-MTAB-12305.sdrf.txt")
  sdrf <- read.delim(metadata, check.names=FALSE, quote="", colClasses="character")
  provenance <- do.call(rbind, lapply(qc$Sample, function(s) {
    rows <- apply(sdrf, 1, function(row) any(row == paste0(s,"matrix.mtx.gz"), na.rm=TRUE))
    z <- unique(sdrf[rows,c("Source Name","Characteristics[disease]","Characteristics[sampling site]")])
    stopifnot(nrow(z)==1L)
    data.frame(Accession="E-MTAB-12305", Specimen=s, z, check.names=FALSE)
  }))
  write.csv(provenance, file.path(out,"S14_specimen_provenance.csv"),row.names=FALSE)
  index <- data.frame(Supplement=c(groups,"S14"), File=c(filenames,"S14_specimen_provenance.csv"),
                      Rows=c(vapply(data,nrow,integer(1)),nrow(provenance)))
  write.csv(index, file.path(out,"Index.csv"),row.names=FALSE)
  cat("Retained barcodes verified at all three cluster settings:", length(keys),
      "\nHeatmap entries verified:", nrow(check), "per panel",
      "\nPanel c:", tested, "eligible pairs and", 40-tested, "ineligible pairs verified",
      "\nSupplement files indexed:", nrow(index), "\n")
})
