root <- getwd()
out_dir <- file.path(root,"reproduced","ranks"); dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
tcga <- readRDS("data/TCGA_CESC_raw.rds")
pt <- as.data.frame(SummarizedExperiment::colData(tcga));pt$Sample_ID<-rownames(pt)
pt$is_primary<-pt$sample_type=="Primary Tumor";pt$is_tumor<-pt$is_primary
pt$histology_group<-ifelse(grepl("adenocarcinoma",pt$primary_diagnosis,ignore.case=TRUE),"Adenocarcinoma",ifelse(grepl("squamous",pt$primary_diagnosis,ignore.case=TRUE),"Squamous","Other/unspecified"))
candidates<-c("DES","CNN1","OGN","LGALS7B")
    assay_names <- SummarizedExperiment::assayNames(tcga)
    counts <- SummarizedExperiment::assay(tcga, assay_names[1])
    rdat <- as.data.frame(SummarizedExperiment::rowData(tcga))
    if (!"gene_name" %in% names(rdat)) stop("TCGA rowData does not contain gene_name.")
    symbols_all <- as.character(rdat$gene_name)
    col_ids <- colnames(counts)
    pt_by_id <- match(col_ids, pt$Sample_ID)
    meta <- pt[pt_by_id, , drop=FALSE]
    keep_samp <- !is.na(pt_by_id) & meta$is_primary & meta$is_tumor & !is.na(meta$histology_group)
    samp <- col_ids[keep_samp]
    meta <- meta[keep_samp, , drop=FALSE]
    if (length(samp) < 100) stop("Fewer than 100 primary tumours with matched metadata for GSEA.")
    countmat <- as.matrix(counts[, samp, drop=FALSE])
    storage.mode(countmat) <- "numeric"
    if (any(!is.finite(countmat)) || any(countmat < 0)) stop("Counts contain invalid or negative values.")
    countmat <- round(countmat)
    keep_gene <- rowSums(countmat >= 10) >= max(10, floor(0.10 * ncol(countmat)))
    countmat <- countmat[keep_gene, , drop=FALSE]
    cd_gsea <- data.frame(row.names=samp, dummy=rep(1, length(samp)))
    dds <- DESeq2::DESeqDataSetFromMatrix(countData=countmat, colData=cd_gsea, design=~1)
    vs <- DESeq2::vst(dds, blind=TRUE)
    vmat <- SummarizedExperiment::assay(vs)
    sym <- symbols_all[keep_gene]
    valid <- !is.na(sym) & nzchar(sym)
    vmat <- vmat[valid, , drop=FALSE]; sym <- sym[valid]
    sm <- rowsum(vmat, group=sym, reorder=FALSE)
    sc <- table(factor(sym, levels=rownames(sm)))
    sm <- sweep(sm, 1, as.numeric(sc), "/")
    hist <- droplevels(factor(meta$histology_group))
    design <- model.matrix(~ hist)
    ranked <- t(apply(sm, 1, rank, ties.method="average"))
    # apply() orientation is normalized to samples x genes.
    if (nrow(ranked) == nrow(sm) && ncol(ranked) == ncol(sm)) ranked <- t(ranked)
    if (nrow(ranked) != ncol(sm)) stop("Unexpected rank-matrix shape during GSEA.")
    colnames(ranked) <- rownames(sm)
    resid_rank <- qr.resid(qr(design), ranked)
    for (g in candidates) {
      if (!g %in% colnames(resid_rank)) stop("Candidate symbol absent from aggregated expression: ", g)
      v <- as.numeric(resid_rank[, g])
      rho <- apply(resid_rank, 2, function(y) suppressWarnings(cor(y, v, method="pearson", use="pairwise.complete.obs")))
      stats_vec <- rho[is.finite(rho) & names(rho) != g]
      stats_vec <- sort(stats_vec, decreasing=TRUE)
      write.csv(data.frame(symbol=names(stats_vec), rho=unname(stats_vec)),file.path(out_dir,paste0("ranks_",g,".csv")),row.names=FALSE)
    }
