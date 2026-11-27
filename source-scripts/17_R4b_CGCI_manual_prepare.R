# R4b_CGCI_manual_prepare.R
# GDCprepare() has a known bug for non-TCGA GDC projects (CGCI here): the internal
# "Add clinical information to samples" step fails. That step only runs when it
# builds a full SummarizedExperiment, so asking for a plain table skips it.
# Your download already finished -- this does NOT re-download anything.
library(TCGAbiolinks)

proj <- "CGCI-HTMCP-CC"
q <- GDCquery(project = proj, data.category = "Transcriptome Profiling",
              data.type = "Gene Expression Quantification", workflow.type = "STAR - Counts")

df <- GDCprepare(q, summarizedExperiment = FALSE)     # <- the actual fix: skip the RSE/clinical step

cat("class:", class(df), "\n")
cat("dim:", dim(df), "\n")
print(colnames(df)[1:12])
print(df[1:3, 1:8])
saveRDS(df, "CGCI_HTMCP_CC_flat.rds")  # cache it so we never re-run GDCprepare again
