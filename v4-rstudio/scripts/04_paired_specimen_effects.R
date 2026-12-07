# Marker-based contrasts from R-reproduced expression summaries (S17, cell_score rows).
local({
  expr <- read.csv("results/03_specimen_expression/sample_expression.csv")
  archive <- file.path("inputs", "single-cell-archive")
  target <- c(DES = "Contractile", CNN1 = "Contractile", OGN = "Fibroblast",
              LGALS7 = "Epithelial", LGALS7B = "Epithelial")
  stopifnot(!anyDuplicated(expr[c("Sample", "CellType", "Gene")]))
  paired_rows <- function(gene, minimum) {
    population <- target[[gene]]
    ref <- if (population == "Epithelial") "Fibroblast" else "Epithelial"
    eligible <- expr[expr$Gene == gene & expr$CellCount >= minimum, ]
    cols <- c("Sample", "MeanCP10K", "CellCount")
    pair <- merge(eligible[eligible$CellType == population, cols],
                  eligible[eligible$CellType == ref, cols],
                  by = "Sample", suffixes = c(".target", ".ref"))
    if (!nrow(pair)) return(NULL)
    data.frame(Method = "cell_score", MinCells = minimum, Gene = gene,
               Target = population, Reference = ref, Sample = pair$Sample,
               TargetMean = pair$MeanCP10K.target, ReferenceMean = pair$MeanCP10K.ref,
               Difference = pair$MeanCP10K.target - pair$MeanCP10K.ref,
               TargetCells = pair$CellCount.target, ReferenceCells = pair$CellCount.ref)
  }
  plan <- expand.grid(gene = names(target), minimum = c(10, 20, 30), stringsAsFactors = FALSE)
  effects <- do.call(rbind, Map(paired_rows, plan$gene, plan$minimum))
  groups <- split(effects, list(effects$Gene, effects$MinCells), drop = TRUE)
  summary <- do.call(rbind, lapply(groups, function(x) {
    d <- x$Difference
    data.frame(Method = "cell_score", MinCells = x$MinCells[1], Gene = x$Gene[1],
               N = length(d), MedianDifference = median(d), Positive = sum(d > 0),
               Negative = sum(d < 0), Ties = sum(d == 0))
  }))
  verify <- function(x, filename, keys) {
    archived <- read.csv(file.path(archive, filename))
    archived <- archived[archived$Method == "cell_score", ]
    key <- function(d) do.call(paste, c(d[keys], sep = "|"))
    a <- key(x)
    b <- key(archived)
    stopifnot(!anyDuplicated(a), !anyDuplicated(b), setequal(a, b),
              setequal(names(x), names(archived)))
    archived <- archived[match(a, b), ]
    for (col in names(x)) {
      ok <- if (col %in% c("TargetMean", "ReferenceMean", "Difference", "MedianDifference")) {
        all(abs(x[[col]] - archived[[col]]) <= 1e-8)
      } else all(x[[col]] == archived[[col]])
      if (!isTRUE(ok)) stop("Mismatch in ", filename, ", column ", col)
    }
    cat(nrow(x), "marker-based rows verified in", filename, "\n")
  }
  verify(effects, "paired_specimen_effects.csv", c("MinCells", "Gene", "Sample"))
  verify(summary, "paired_sensitivity_summary.csv", c("MinCells", "Gene"))
  out <- file.path("results", "04_paired_specimen_effects")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(effects, file.path(out, "cell_score_effects.csv"), row.names = FALSE)
  write.csv(summary, file.path(out, "cell_score_summary.csv"), row.names = FALSE)
  cat("Primary comparison: target minus reference, mean CP10K\n")
  print(subset(effects, MinCells == 20, select = c(Gene, Target, Reference, Sample, Difference)),
        row.names = FALSE, digits = 4)
  print(subset(summary, MinCells == 20, select = c(Gene, N, MedianDifference, Positive, Negative, Ties)),
        row.names = FALSE, digits = 4)
})
