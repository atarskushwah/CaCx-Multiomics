# =============================================================================
# Recompute_ESTIMATE_All304_TME_SAMPLE_ID_FIX.R
# Purpose:
#   Recalculate ESTIMATE scores and candidate-gene/TME associations using ALL
#   available TCGA-CESC primary tumours (target n=304), rather than reusing the
#   historical survival-valid subset (n=291).
#
#   Uses the same new TCGA-primary-only DESeq2 VST approach as the corrected
#   FIGO reanalysis: unstranded STAR counts, count >=10 in >=3 primary samples,
#   design=~1, vst(blind=TRUE).
#
#   Outputs are written to a NEW folder beside the project. Original project
#   files are never overwritten. No original analysis scripts are executed.
#
# IMPORTANT:
#   - This is a new, explicitly documented reanalysis, not an exact reproduction
#     of the older combined TCGA/GTEx ComBat-seq pipeline.
#   - It requires the R package 'estimate' already to be installed.
#   - It preserves the historical platform argument 'illumina' for comparability.
#   - Review the score-availability report: do not claim n=304 if ESTIMATE does
#     not return scores for all 304 primary tumours.
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------ USER SETTINGS -------------------------------
PROJECT_ROOT <- ""  # Leave blank to use the active RStudio project / working directory.
PREFERRED_ASSAY <- "unstranded"
ESTIMATE_PLATFORM <- "illumina"  # Kept consistent with the original script 08.
CANDIDATE_GENES <- c("DES", "CNN1", "OGN", "LGALS7B")

# ------------------------------ HELPERS --------------------------------------
msg <- function(...) cat(..., "\n", sep = "")

resolve_project_root <- function() {
  candidate <- PROJECT_ROOT
  if (!nzchar(candidate)) {
    candidate <- tryCatch({
      if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
        p <- rstudioapi::getActiveProject()
        if (!is.null(p) && length(p) == 1 && nzchar(p)) p else getwd()
      } else getwd()
    }, error = function(e) getwd())
  }
  candidate <- normalizePath(candidate, winslash = "/", mustWork = TRUE)
  if (file.exists(candidate) && grepl("\\.Rproj$", candidate, ignore.case = TRUE)) {
    candidate <- dirname(candidate)
  }
  if (!file.exists(file.path(candidate, "data", "TCGA_CESC_raw.rds")) &&
      file.exists(file.path(getwd(), "data", "TCGA_CESC_raw.rds"))) {
    candidate <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  }
  if (!file.exists(file.path(candidate, "data", "TCGA_CESC_raw.rds"))) {
    stop("Cannot locate data/TCGA_CESC_raw.rds under: ", candidate,
         "\nOpen the Cervical_Cancer_Project .Rproj or set PROJECT_ROOT at the top.")
  }
  candidate
}

as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

safe_write_csv <- function(x, path) {
  x <- as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
  invisible(path)
}

spearman_one <- function(x, y) {
  x <- as_num(x); y <- as_num(y)
  ok <- is.finite(x) & is.finite(y)
  n <- sum(ok)
  if (n < 5) return(c(N = n, Rho = NA_real_, P = NA_real_))
  z <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(N = n, Rho = unname(z$estimate), P = z$p.value)
}

partial_spearman <- function(x, y, covariates) {
  d <- data.frame(x = as_num(x), y = as_num(y), covariates, check.names = FALSE)
  d <- d[stats::complete.cases(d), , drop = FALSE]
  n <- nrow(d)
  if (n < 8) return(c(N = n, Rho = NA_real_, P = NA_real_))
  covs <- d[, setdiff(names(d), c("x", "y")), drop = FALSE]
  for (nm in names(covs)) {
    if (is.character(covs[[nm]])) covs[[nm]] <- factor(covs[[nm]])
  }
  mm <- tryCatch(stats::model.matrix(~ ., data = covs), error = function(e) NULL)
  if (is.null(mm)) return(c(N = n, Rho = NA_real_, P = NA_real_))
  rank_mm <- qr(mm)$rank
  if (rank_mm >= n - 2) return(c(N = n, Rho = NA_real_, P = NA_real_))
  rx <- rank(d$x, ties.method = "average")
  ry <- rank(d$y, ties.method = "average")
  rx_res <- stats::lm.fit(mm, rx)$residuals
  ry_res <- stats::lm.fit(mm, ry)$residuals
  rho <- suppressWarnings(stats::cor(rx_res, ry_res, method = "pearson"))
  df <- n - rank_mm - 1
  if (!is.finite(rho) || df <= 0 || abs(rho) >= 1) {
    return(c(N = n, Rho = rho, P = NA_real_))
  }
  tval <- rho * sqrt(df / (1 - rho^2))
  pval <- 2 * stats::pt(-abs(tval), df = df)
  c(N = n, Rho = rho, P = pval)
}

# ------------------------------ SETUP ----------------------------------------
root <- resolve_project_root()
raw_path <- file.path(root, "data", "TCGA_CESC_raw.rds")
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
out_dir <- file.path(dirname(root), paste0("TCGA_CESC_TME_All304_Reanalysis_", stamp))
if (dir.exists(out_dir)) stop("Refusing to overwrite existing output folder: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (d in c("01_inputs", "02_estimate", "03_correlations", "04_provenance")) {
  dir.create(file.path(out_dir, d), showWarnings = FALSE)
}

required_packages <- c("SummarizedExperiment", "DESeq2", "estimate")
missing <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Required packages not installed: ", paste(missing, collapse = ", "),
       ". Install them manually, then rerun. This script will not install packages automatically.")
}

msg("Project root: ", root)
msg("Output directory: ", out_dir)
msg("Reading original TCGA-CESC RangedSummarizedExperiment...")
se <- readRDS(raw_path)
assay_names <- SummarizedExperiment::assayNames(se)
assay_name <- if (PREFERRED_ASSAY %in% assay_names) {
  PREFERRED_ASSAY
} else {
  hits <- grep("unstranded", assay_names, value = TRUE, ignore.case = TRUE)
  if (length(hits) == 1) hits else stop("Cannot identify unstranded assay. Available: ", paste(assay_names, collapse = ", "))
}
counts_all <- SummarizedExperiment::assay(se, assay_name)
cd <- as.data.frame(SummarizedExperiment::colData(se), check.names = FALSE)
ids <- colnames(counts_all)
if (is.null(ids) || is.null(rownames(cd)) || !all(ids %in% rownames(cd))) {
  stop("Count columns and colData rownames do not align exactly; refusing to guess sample mapping.")
}
cd <- cd[match(ids, rownames(cd)), , drop = FALSE]

if (!"sample_type" %in% names(cd)) stop("colData lacks sample_type; cannot safely define primary tumours.")
primary_flag <- !is.na(cd$sample_type) & as.character(cd$sample_type) == "Primary Tumor"
primary_ids <- ids[primary_flag]
if (length(primary_ids) != 304L) {
  warning("Expected 304 primary tumours based on the previous cohort audit, but found ", length(primary_ids), ". The actual denominator will be reported.")
}
if (length(primary_ids) < 100) stop("Unexpectedly small primary-tumour cohort; inspect sample_type values.")

# Prepare histology and ABSOLUTE purity from the same raw colData.
get_col <- function(nm) if (nm %in% names(cd)) cd[[nm]] else rep(NA, nrow(cd))
primary_cd <- cd[primary_flag, , drop = FALSE]
primary_meta <- data.frame(
  Sample_ID = primary_ids,
  primary_diagnosis = as.character(get_col("primary_diagnosis")[primary_flag]),
  absolute_purity = as_num(get_col("paper_SAMP.Purity_Absolute")[primary_flag]),
  stringsAsFactors = FALSE
)
primary_meta$histology_group <- NA_character_
primary_meta$histology_group[grepl("adenocarcinoma", primary_meta$primary_diagnosis, ignore.case = TRUE) &
                               !grepl("squamous", primary_meta$primary_diagnosis, ignore.case = TRUE)] <- "Adenocarcinoma"
primary_meta$histology_group[grepl("squamous", primary_meta$primary_diagnosis, ignore.case = TRUE)] <- "Squamous/adenosquamous"
primary_meta$histology_group <- factor(primary_meta$histology_group,
                                       levels = c("Squamous/adenosquamous", "Adenocarcinoma"))

# Export denominator/missingness before doing any statistical analysis.
cohort_flow <- data.frame(
  Quantity = c("Primary tumours in raw GDC object", "Primary tumours with complete histology",
               "Primary tumours with ABSOLUTE purity", "Primary tumours with both histology and purity"),
  N = c(nrow(primary_meta), sum(!is.na(primary_meta$histology_group)),
        sum(is.finite(primary_meta$absolute_purity)),
        sum(!is.na(primary_meta$histology_group) & is.finite(primary_meta$absolute_purity)))
)
safe_write_csv(cohort_flow, file.path(out_dir, "01_inputs", "TME_Cohort_Flow.csv"))
safe_write_csv(primary_meta, file.path(out_dir, "01_inputs", "TCGA_Primary_Tumour_TME_Metadata.csv"))

# ------------------------------ TCGA-ONLY VST -------------------------------
msg("Creating TCGA-primary-only VST (blind=TRUE) for all primary tumours...")
counts_primary <- round(as.matrix(counts_all[, primary_ids, drop = FALSE]))
storage.mode(counts_primary) <- "integer"
coldata_dds <- data.frame(row.names = colnames(counts_primary))
dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts_primary,
                                      colData = coldata_dds,
                                      design = ~ 1)
keep <- rowSums(DESeq2::counts(dds) >= 10, na.rm = TRUE) >= 3
dds <- dds[keep, ]
if (nrow(dds) < 1000) stop("Unexpectedly few genes remain after low-count filtering.")
vsd <- DESeq2::vst(dds, blind = TRUE)
vst_mat <- SummarizedExperiment::assay(vsd)

rd <- as.data.frame(SummarizedExperiment::rowData(se), check.names = FALSE)
if (!"gene_name" %in% names(rd)) stop("rowData has no gene_name column; cannot create ESTIMATE gene-symbol input.")
rd_gene_id <- if ("gene_id" %in% names(rd)) as.character(rd$gene_id) else rownames(rd)
rd_clean_id <- sub("\\.[0-9]+$", "", rd_gene_id)
rd_symbols <- as.character(rd$gene_name)
vst_clean_id <- sub("\\.[0-9]+$", "", rownames(vst_mat))
map_idx <- match(vst_clean_id, rd_clean_id)
symbols <- rd_symbols[map_idx]
map_audit <- data.frame(Feature_ID = rownames(vst_mat), Clean_Ensembl_ID = vst_clean_id,
                        Gene_Symbol = symbols,
                        Included_In_ESTIMATE_GCT = !is.na(symbols) & nzchar(symbols) & !duplicated(symbols),
                        stringsAsFactors = FALSE)
safe_write_csv(map_audit, file.path(out_dir, "01_inputs", "Full_VST_Gene_Symbol_Mapping_Audit.csv"))

valid_gene <- !is.na(symbols) & nzchar(symbols) & !duplicated(symbols)
expr_symbol <- vst_mat[valid_gene, , drop = FALSE]
rownames(expr_symbol) <- symbols[valid_gene]
if (anyDuplicated(rownames(expr_symbol))) stop("Duplicate gene symbols remain after mapping; refusing to build GCT.")

# ------------------------------ ESTIMATE -------------------------------------
msg("Building GCT input and running ESTIMATE for all primary tumours...")
gct_in <- file.path(out_dir, "02_estimate", "TCGA_CESC_Primary304_VST.gct")
gct_out <- file.path(out_dir, "02_estimate", "TCGA_CESC_Primary304_ESTIMATE_Scores.gct")
gct_df <- data.frame(NAME = rownames(expr_symbol), Description = rownames(expr_symbol),
                     as.data.frame(expr_symbol, check.names = FALSE),
                     check.names = FALSE, stringsAsFactors = FALSE)
cat("#1.2\n", file = gct_in)
cat(nrow(gct_df), "\t", ncol(expr_symbol), "\n", file = gct_in, append = TRUE, sep = "")
utils::write.table(gct_df, file = gct_in, append = TRUE, quote = FALSE,
                   sep = "\t", row.names = FALSE, col.names = TRUE, na = "")

# Load ESTIMATE's required internal gene-set object into the global environment.
if (!exists("SI_geneset", envir = .GlobalEnv, inherits = FALSE)) {
  utils::data("SI_geneset", package = "estimate", envir = .GlobalEnv)
}
if (!exists("SI_geneset", envir = .GlobalEnv, inherits = FALSE)) {
  stop("SI_geneset could not be loaded from the estimate package.")
}

# Run ESTIMATE scoring.
estimate::estimateScore(
  input.ds = gct_in,
  output.ds = gct_out,
  platform = ESTIMATE_PLATFORM
)
if (!file.exists(gct_out)) {
  stop("ESTIMATE did not create the expected score file: ", gct_out)
}

# IMPORTANT:
# estimate::estimateScore() reads GCT input with read.delim()'s default
# check.names=TRUE. Consequently TCGA barcodes containing hyphens are converted
# to syntactic R names containing periods. We preserve those output names here
# and map them back to the original TCGA sample IDs using a punctuation-insensitive
# key. See the package source: https://github.com/r-forge/estimate/blob/master/pkg/estimate/R/estimateScore.R
score_tab <- utils::read.delim(
  gct_out,
  skip = 2,
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!all(c("StromalScore", "ImmuneScore") %in% rownames(score_tab))) {
  stop(
    "Expected StromalScore and ImmuneScore rows were not found. Actual rows: ",
    paste(rownames(score_tab), collapse = ", ")
  )
}

score_tab <- score_tab[, setdiff(colnames(score_tab), "Description"), drop = FALSE]
score_mat <- as.matrix(score_tab)
storage.mode(score_mat) <- "numeric"
score_samples <- colnames(score_mat)

# Normalise only barcode punctuation/case; do not truncate patient/sample IDs.
normalise_tcga_barcode <- function(x) {
  toupper(gsub("[^A-Za-z0-9]", "", trimws(as.character(x))))
}

primary_keys <- normalise_tcga_barcode(primary_ids)
estimate_keys <- normalise_tcga_barcode(score_samples)

if (anyDuplicated(primary_keys)) {
  stop("Primary TCGA IDs are not unique after barcode normalisation; inspect source IDs.")
}
if (anyDuplicated(estimate_keys)) {
  dup <- unique(score_samples[duplicated(estimate_keys)])
  stop("ESTIMATE output contains duplicate sample IDs after normalisation: ",
       paste(dup, collapse = ", "))
}

score_column_index <- match(primary_keys, estimate_keys)
matched_primary_index <- which(!is.na(score_column_index))
matched_ids <- primary_ids[matched_primary_index]
matched_score_columns <- score_samples[score_column_index[matched_primary_index]]

# Save a complete sample-ID reconciliation audit before using the scores.
sample_id_audit <- data.frame(
  Primary_Sample_ID = primary_ids,
  Normalised_Primary_ID = primary_keys,
  ESTIMATE_Output_Column = ifelse(
    is.na(score_column_index), NA_character_, score_samples[score_column_index]
  ),
  Normalised_ESTIMATE_ID = ifelse(
    is.na(score_column_index), NA_character_, estimate_keys[score_column_index]
  ),
  Matched = !is.na(score_column_index),
  stringsAsFactors = FALSE
)
safe_write_csv(
  sample_id_audit,
  file.path(out_dir, "02_estimate", "ESTIMATE_Sample_ID_Matching_Audit.csv")
)

if (length(matched_ids) == 0L) {
  stop(
    "No primary sample IDs matched the ESTIMATE output even after barcode normalisation. ",
    "Inspect 02_estimate/ESTIMATE_Sample_ID_Matching_Audit.csv and the GCT headers."
  )
}
if (length(matched_ids) != length(primary_ids)) {
  warning(
    "ESTIMATE returned scores for ", length(matched_ids), " of ",
    length(primary_ids), " primary tumours. Unmatched IDs are listed in ",
    "02_estimate/ESTIMATE_Sample_ID_Matching_Audit.csv."
  )
}

score_df <- data.frame(
  Sample_ID = matched_ids,
  StromalScore = as.numeric(score_mat["StromalScore", matched_score_columns]),
  ImmuneScore = as.numeric(score_mat["ImmuneScore", matched_score_columns]),
  stringsAsFactors = FALSE
)
if ("ESTIMATEScore" %in% rownames(score_mat)) {
  score_df$ESTIMATEScore <- as.numeric(score_mat["ESTIMATEScore", matched_score_columns])
}
if ("TumorPurity" %in% rownames(score_mat)) {
  score_df$ESTIMATE_TumorPurity <- as.numeric(score_mat["TumorPurity", matched_score_columns])
}
safe_write_csv(
  score_df,
  file.path(out_dir, "02_estimate", "ESTIMATE_Scores_All_Matched_Primary_Tumours.csv")
)


# ------------------------------ CANDIDATE EXPRESSION -------------------------
expr_idx <- match(CANDIDATE_GENES, rownames(expr_symbol))
if (anyNA(expr_idx)) {
  stop("Missing candidate gene symbols in mapped expression matrix: ",
       paste(CANDIDATE_GENES[is.na(expr_idx)], collapse = ", "))
}
expr_candidates <- expr_symbol[expr_idx, matched_ids, drop = FALSE]
expr_df <- data.frame(Sample_ID = matched_ids,
                      as.data.frame(t(expr_candidates), check.names = FALSE),
                      check.names = FALSE, stringsAsFactors = FALSE)
meta_idx <- match(matched_ids, primary_meta$Sample_ID)
analysis <- cbind(expr_df, primary_meta[meta_idx, c("histology_group", "absolute_purity"), drop = FALSE],
                  score_df[match(matched_ids, score_df$Sample_ID), c("StromalScore", "ImmuneScore"), drop = FALSE])
safe_write_csv(analysis, file.path(out_dir, "03_correlations", "TCGA_TME_Candidate_Analysis_Matrix.csv"))

# ------------------------------ ASSOCIATION TESTS ----------------------------
results <- list()
for (gene in CANDIDATE_GENES) {
  x <- analysis[[gene]]
  for (metric in c("StromalScore", "ImmuneScore")) {
    z <- spearman_one(x, analysis[[metric]])
    results[[length(results) + 1]] <- data.frame(Gene = gene, Metric = metric,
      N = unname(z["N"]), Rho = unname(z["Rho"]), P = unname(z["P"]),
      Adjustment = "Unadjusted", stringsAsFactors = FALSE)
    h <- partial_spearman(x, analysis[[metric]], data.frame(Histology = analysis$histology_group))
    results[[length(results) + 1]] <- data.frame(Gene = gene, Metric = metric,
      N = unname(h["N"]), Rho = unname(h["Rho"]), P = unname(h["P"]),
      Adjustment = "Histology-adjusted partial Spearman", stringsAsFactors = FALSE)
  }
  if (sum(is.finite(analysis$absolute_purity)) >= 20) {
    p0 <- spearman_one(x, analysis$absolute_purity)
    results[[length(results) + 1]] <- data.frame(Gene = gene, Metric = "ABSOLUTE_Purity",
      N = unname(p0["N"]), Rho = unname(p0["Rho"]), P = unname(p0["P"]),
      Adjustment = "Unadjusted", stringsAsFactors = FALSE)
    p1 <- partial_spearman(x, analysis$absolute_purity, data.frame(Histology = analysis$histology_group))
    results[[length(results) + 1]] <- data.frame(Gene = gene, Metric = "ABSOLUTE_Purity",
      N = unname(p1["N"]), Rho = unname(p1["Rho"]), P = unname(p1["P"]),
      Adjustment = "Histology-adjusted partial Spearman", stringsAsFactors = FALSE)
    pa <- partial_spearman(x, analysis$StromalScore,
                           data.frame(Histology = analysis$histology_group,
                                      ABSOLUTE_Purity = analysis$absolute_purity))
    results[[length(results) + 1]] <- data.frame(Gene = gene, Metric = "StromalScore",
      N = unname(pa["N"]), Rho = unname(pa["Rho"]), P = unname(pa["P"]),
      Adjustment = "Histology + ABSOLUTE-purity-adjusted partial Spearman", stringsAsFactors = FALSE)
  }
}
res <- do.call(rbind, results)
res$BH_FDR_within_metric_adjustment <- ave(
  res$P, interaction(res$Metric, res$Adjustment, drop = TRUE),
  FUN = function(x) stats::p.adjust(x, method = "BH")
)
res$Expression_Source <- "New TCGA-primary-only VST, blind=TRUE; ESTIMATE recomputed on same 304-primary matrix"
safe_write_csv(res, file.path(out_dir, "03_correlations", "TME_ABSOLUTE_Correlations_All_Primary_Tumours.csv"))

# ------------------------------ PROVENANCE -----------------------------------
flow <- data.frame(
  Quantity = c("Primary tumour samples in raw GDC object", "Samples with ESTIMATE scores",
               "Samples with both ESTIMATE score and ABSOLUTE purity",
               "Samples with ESTIMATE score, histology and ABSOLUTE purity"),
  N = c(length(primary_ids), length(matched_ids),
        sum(matched_ids %in% primary_meta$Sample_ID[is.finite(primary_meta$absolute_purity)]),
        sum(matched_ids %in% primary_meta$Sample_ID[!is.na(primary_meta$histology_group) & is.finite(primary_meta$absolute_purity)]))
)
safe_write_csv(flow, file.path(out_dir, "01_inputs", "ESTIMATE_Score_Availability.csv"))
writeLines(c(
  "TCGA-CESC ALL-PRIMARY TME REANALYSIS",
  "====================================",
  paste("Run time:", Sys.time()),
  paste("Project root:", root),
  paste("Raw source:", raw_path),
  paste("Assay used:", assay_name),
  paste("Primary tumour count:", length(primary_ids)),
  paste("Expression matrix:", nrow(vst_mat), "genes x", ncol(vst_mat), "primary tumours"),
  "VST: DESeq2::vst on TCGA primary tumours only; design=~1; blind=TRUE.",
  "Low-count filter: count >=10 in at least 3 primary tumours.",
  paste("ESTIMATE platform argument:", ESTIMATE_PLATFORM),
  "ESTIMATE input: gene-symbol mapped full VST matrix from the same primary-only analysis.",
  paste("Samples with ESTIMATE scores:", length(matched_ids)),
  "This is a new reanalysis and is not an exact reproduction of the earlier n=291 combined TCGA/GTEx workflow.",
  "ESTIMATE and ABSOLUTE denominators are reported separately. No survival eligibility filter is applied.",
  "No original source files were modified.",
  paste("R version:", R.version.string),
  paste("DESeq2 version:", as.character(utils::packageVersion("DESeq2"))),
  paste("estimate package version:", as.character(utils::packageVersion("estimate"))),
  "",
  capture.output(utils::sessionInfo())
), con = file.path(out_dir, "04_provenance", "TME_Reanalysis_Provenance.txt"))

msg("Completed. Original project files were not modified.")
msg("Primary tumours: ", length(primary_ids))
msg("Primary tumours with ESTIMATE scores: ", length(matched_ids))
msg("Output folder: ", out_dir)
msg("Review 01_inputs/ESTIMATE_Score_Availability.csv and the provenance file before interpreting results.")
