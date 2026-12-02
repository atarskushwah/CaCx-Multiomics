# Summarise the edition recorded for each stage-eligible primary tumour.
# Rscript scripts/figo-editions.R path/to/TCGA_CESC_raw.rds FIGO-editions.csv
suppressPackageStartupMessages(library(SummarizedExperiment))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the original RDS path and an output CSV path.")

clinical <- colData(readRDS(args[1]))
primary <- clinical[clinical$sample_type == "Primary Tumor", ]
labels <- as.character(primary$figo_stage)
eligible <- !is.na(labels)
levels_stage <- c("I", "II", "III", "IV")
pattern <- "^Stage (IV|III|II|I)([ABC][0-9]?)?$"
stopifnot(nrow(primary) == 304L, sum(eligible) == 250L, all(grepl(pattern, labels[eligible])))
stage <- factor(sub(pattern, "\\1", labels[eligible]), levels = levels_stage)
edition <- as.character(primary$figo_staging_edition_year[eligible])
stopifnot(!anyNA(edition), all(edition %in% c("1988", "1995", "2009")))
counts <- as.data.frame(table(FIGO_edition = edition, Mapped_stage = stage))
names(counts)[3] <- "N"
write.csv(counts, args[2], row.names = FALSE)
