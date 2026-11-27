# R2_recount3_tumour_vs_normal.R
# Tumour-vs-normal WITHOUT ComBat-seq: TCGA-CESC and GTEx cervix both from recount3 (same Monorail pipeline).
# Fixes: (i) 2 metastatic samples no longer labelled "Normal"; (ii) no batch-correction of a confounded design.
library(recount3); library(DESeq2); library(SummarizedExperiment)
dir.create("results/for_claude3", showWarnings = FALSE, recursive = TRUE)
hp <- available_projects()

## TCGA-CESC
tc    <- subset(hp, file_source == "tcga" & project == "CESC")
rse_t <- create_rse(tc)
cd_t  <- colData(rse_t)
col_st <- grep("sample_type", colnames(cd_t), value = TRUE)
print(col_st)
stype <- as.character(cd_t[[ if ("tcga.gdc_cases.samples.sample_type" %in% col_st) "tcga.gdc_cases.samples.sample_type" else col_st[1] ]])
print(table(stype))

## GTEx cervix (ecto + endo)
gt    <- subset(hp, file_source == "gtex" & grepl("CERVIX", project, ignore.case = TRUE))
rse_g <- lapply(seq_len(nrow(gt)), function(i) create_rse(gt[i, ]))
cnt_g <- do.call(cbind, lapply(rse_g, transform_counts))
cnt_t <- transform_counts(rse_t)

genes <- intersect(rownames(cnt_t), rownames(cnt_g))
keep_t <- stype %in% c("Primary Tumor", "Solid Tissue Normal")          # metastatic excluded, NOT relabelled
counts <- cbind(cnt_t[genes, keep_t], cnt_g[genes, ])
meta <- data.frame(
  Group  = factor(c(ifelse(stype[keep_t] == "Primary Tumor", "Tumor", "Normal"), rep("Normal", ncol(cnt_g))),
                  levels = c("Normal", "Tumor")),
  Source = factor(c(rep("TCGA", sum(keep_t)), rep("GTEx", ncol(cnt_g)))),
  row.names = colnames(counts))
print(table(meta$Source, meta$Group))

sym <- rowData(rse_t)$gene_name[match(genes, rownames(rse_t))]
cands <- c("DES","CNN1","OGN","LGALS7B","LGALS7","KRT5")

run <- function(cnt, md, label) {
  dds <- DESeqDataSetFromMatrix(round(cnt), md, design = ~ Group)
  dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
  dds <- DESeq(dds)
  r <- as.data.frame(results(dds, contrast = c("Group", "Tumor", "Normal")))
  r$symbol <- sym[match(rownames(r), genes)]; r$model <- label
  r
}
resA <- run(counts, meta, "A_pooled_normals_TCGA+GTEx_no_ComBat")
sel  <- meta$Source == "TCGA"
resB <- run(counts[, sel], droplevels(meta[sel, ]), "B_TCGA_only_3_normals")
res  <- rbind(resA[resA$symbol %in% cands, ], resB[resB$symbol %in% cands, ])
write.csv(res, "results/for_claude3/tumour_vs_normal_candidates.csv")
print(res[, c("symbol","model","log2FoldChange","padj")])
