# S17: descriptive within-specimen effects under both R labelling approaches.
local({
  expr <- read.csv("results/05_cluster_sensitivity/cluster_expression.csv")
  marker <- read.csv("results/04_paired_specimen_effects/cell_score_effects.csv")
  archive <- file.path("inputs", "single-cell-archive")
  archived <- read.csv(file.path(archive, "paired_specimen_effects.csv"))
  target <- c(DES="Contractile", CNN1="Contractile", OGN="Fibroblast",
              LGALS7="Epithelial", LGALS7B="Epithelial")
  ks <- c(15, 25, 35)
  minima <- c(10, 20, 30)
  stopifnot(setequal(expr$K, ks), !anyNA(expr),
            !anyDuplicated(expr[c("K", "Sample", "CellType", "Gene")]))
  pair <- function(k, minimum, gene) {
    pop <- target[[gene]]
    ref <- if (pop == "Epithelial") "Fibroblast" else "Epithelial"
    z <- expr[expr$K == k & expr$Gene == gene & expr$CellCount >= minimum, ]
    cols <- c("Sample", "MeanCP10K", "CellCount")
    x <- merge(z[z$CellType == pop, cols], z[z$CellType == ref, cols],
               by="Sample", suffixes=c(".target", ".ref"))
    if (!nrow(x)) return(NULL)
    data.frame(Method=paste0("cluster_k", k), MinCells=minimum, Gene=gene,
               Target=pop, Reference=ref, Sample=x$Sample, TargetMean=x$MeanCP10K.target,
               ReferenceMean=x$MeanCP10K.ref, Difference=x$MeanCP10K.target-x$MeanCP10K.ref,
               TargetCells=x$CellCount.target, ReferenceCells=x$CellCount.ref)
  }
  plan <- expand.grid(k=ks, minimum=minima, gene=names(target), stringsAsFactors=FALSE)
  effects <- rbind(marker, do.call(rbind, Map(pair, plan$k, plan$minimum, plan$gene)))
  keys <- c("Method", "MinCells", "Gene", "Sample")
  stopifnot(!anyDuplicated(effects[keys]), !anyDuplicated(archived[keys]))
  comparison <- merge(effects, archived, by=keys, all=TRUE, suffixes=c("_R", "_archive"))
  comparison$SameDirection <- with(comparison, sign(Difference_R) == sign(Difference_archive))
  groups <- expand.grid(Method=c("cell_score", paste0("cluster_k", ks)),
                        MinCells=minima, Gene=names(target), stringsAsFactors=FALSE)
  describe <- function(method, minimum, gene) {
    rows <- comparison[comparison$Method == method & comparison$MinCells == minimum &
                       comparison$Gene == gene, ]
    d <- rows$Difference_R[!is.na(rows$Difference_R)]
    a <- rows$Difference_archive[!is.na(rows$Difference_archive)]
    r_ids <- rows$Sample[!is.na(rows$Difference_R)]
    a_ids <- rows$Sample[!is.na(rows$Difference_archive)]
    data.frame(Method=method, MinCells=minimum, Gene=gene, N=length(d),
               Specimens=paste(r_ids, collapse=","), MedianDifference=median(d),
               Positive=sum(d > 0), Negative=sum(d < 0), Ties=sum(d == 0),
               ArchiveN=length(a), ArchiveMedian=median(a),
               SameSpecimens=setequal(r_ids, a_ids),
               SharedPairs=sum(!is.na(rows$SameDirection)),
               DirectionChanges=sum(!rows$SameDirection, na.rm=TRUE))
  }
  summary <- do.call(rbind, Map(describe, groups$Method, groups$MinCells, groups$Gene))
  out <- "results/06_paired_sensitivity"
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  write.csv(effects, file.path(out, "paired_specimen_effects.csv"), row.names=FALSE)
  write.csv(summary, file.path(out, "paired_sensitivity_summary.csv"), row.names=FALSE)
  write.csv(comparison, file.path(out, "paired_archive_comparison.csv"), row.names=FALSE)
  cat("Primary R cluster comparisons (k=25, at least 20 cells in each population)\n")
  print(subset(effects, Method == "cluster_k25" & MinCells == 20,
               select=c(Gene, Sample, TargetCells, ReferenceCells, Difference)),
        row.names=FALSE, digits=4)
  cat("Sensitivity across cluster settings, 20-cell minimum\n")
  print(subset(summary, Method != "cell_score" & MinCells == 20,
               select=c(Method, Gene, Specimens, MedianDifference, Positive, Negative, Ties,
                        SameSpecimens, DirectionChanges)), row.names=FALSE, digits=4)
  cat("Across 45 cluster settings (gene x k x minimum), groups with different eligible specimens:",
      sum(!summary$SameSpecimens[summary$Method != "cell_score"]), "\n")
})
