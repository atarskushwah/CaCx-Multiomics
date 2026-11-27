# R4c_CGCI_build_export.R
# Uses the cached CGCI_HTMCP_CC_flat.rds (no re-download, no GDCprepare rerun).
# The first four barcode fields identify the patient.
library(data.table); library(DESeq2); library(TCGAbiolinks)
dir.create("results/for_claude4", showWarnings = FALSE, recursive = TRUE)

df <- readRDS("CGCI_HTMCP_CC_flat.rds")
scols <- grep("^unstranded_", colnames(df), value = TRUE)
bc <- sub("^unstranded_", "", scols)
parts <- strsplit(bc, "-")
patient <- sapply(parts, function(p) paste(p[1:4], collapse = "-"))
vial    <- sapply(parts, function(p) p[5])
cat("Total sample columns:", length(scols), " | Unique patients:", length(unique(patient)), "\n")
print(table(substr(vial, 1, 2)))

# Keep one sample per patient: the one with the larger library size
cnt <- as.matrix(df[, ..scols]); rownames(cnt) <- df$gene_id
libsize <- colSums(cnt)
keep <- tapply(seq_along(scols), patient, function(i) i[which.max(libsize[i])])
cnt  <- cnt[, keep]; colnames(cnt) <- names(keep)      # colnames now = patient IDs
cat("Samples kept after 1-per-patient dedup:", ncol(cnt), "\n")

dds <- DESeqDataSetFromMatrix(round(cnt), DataFrame(row.names = colnames(cnt)), design = ~ 1)
dds <- dds[rowSums(counts(dds) >= 10) >= 10, ]
vsd <- vst(dds, blind = TRUE)
sym <- df$gene_name[match(rownames(vsd), df$gene_id)]

genes <- unique(c("DES","CNN1","OGN","LGALS7B","LGALS7",
                  "SFN","KRT5","PITX1","KRT6A","S100A8","S100A9","MYBL2","CDKN2A","CSTA","KRT15","PKP1","SERPINB5","CDC20",
                  "CALML5","ACTG2","MYH11","CHRDL1","LMOD1","PGM5","ACTA2","PLN",
                  "ATM","TP53","BRCA1","PARP1","STING1","CGAS","MKI67","CD274","VEGFA","PECAM1","CD34"))
idx <- match(genes, sym); ok <- !is.na(idx)
vst_df <- as.data.frame(t(assay(vsd)[idx[ok], , drop = FALSE])); colnames(vst_df) <- paste0("vst_", genes[ok])
vst_df$patient  <- colnames(vsd)
vst_df$lib_size <- libsize[keep]

clin <- GDCquery_clinic("CGCI-HTMCP-CC", "clinical")
clin[] <- lapply(clin, function(x) if (is.list(x)) sapply(x, function(v) paste(unlist(v), collapse = ";")) else x)
cat("\nExample clinical submitter_id values:\n"); print(head(clin$submitter_id, 5))
cat("Example expression patient IDs:\n"); print(head(vst_df$patient, 5))
cat("Overlap:", length(intersect(vst_df$patient, clin$submitter_id)), "of", nrow(vst_df), "expression patients\n")
print(grep("hiv|hpv|treat|race|gender|age|stage|histol|diagnos|vital|days", colnames(clin), value = TRUE, ignore.case = TRUE))

out <- merge(vst_df, clin, by.x = "patient", by.y = "submitter_id", all.x = TRUE)
write.csv(out, "results/for_claude4/CGCI_patient_level_export.csv", row.names = FALSE)
cat("\nFinal export dim:", dim(out), "\n")
