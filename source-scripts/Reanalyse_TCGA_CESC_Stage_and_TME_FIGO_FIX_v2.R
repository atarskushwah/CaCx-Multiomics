# =============================================================================
# Reanalyse_TCGA_CESC_Stage_and_TME.R — FIGO mapping corrected (v2)
# Purpose:
#   1) Rebuild a TCGA-only VST matrix from original STAR unstranded counts.
#   2) Analyse the full FIGO-mapped primary-tumour cohort independently of OS.
#   3) Reconcile stage, OS, and stage+OS denominators.
#   4) Re-export selected clinical/ABSOLUTE-purity fields safely.
#   5) Recalculate ESTIMATE/ABSOLUTE associations for the four prioritised genes.
#   6) Compare the historical saved-expression TME associations with a new,
#      clearly labelled TCGA-only VST (blind=TRUE) reanalysis.
#
# This script does NOT load the 1.1 GB phase1_bulk_tme_complete.RData file.
# It reads only data/TCGA_CESC_raw.rds and the small saved patient-level export.
# It does NOT modify or overwrite original project files.
#
# IMPORTANT:
#   The new TCGA-only VST analysis is a new, explicit reanalysis. It must not be
#   misrepresented as an exact reproduction of the older combined TCGA/GTEx
#   ComBat-seq pipeline (which the archived 05_FIGO script runs with blind=FALSE).
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------ USER SETTINGS -------------------------------
# Leave PROJECT_ROOT <- "" to use the current RStudio project / working folder.
# If automatic detection fails, enter the full path to Cervical_Cancer_Project.
PROJECT_ROOT <- ""

# STAR-Counts assay used by the TCGA GDC RangedSummarizedExperiment.
PREFERRED_ASSAY <- "unstranded"

# Genes in the archived 25-gene panel (from S5_Combined_Results.csv).
PANEL25 <- c(
  "SFN", "KRT5", "PITX1", "KRT6A", "S100A8", "S100A9", "MYBL2", "CDKN2A",
  "CSTA", "KRT15", "PKP1", "SERPINB5", "CDC20", "CALML5", "LGALS7B", "DES",
  "CNN1", "ACTG2", "MYH11", "CHRDL1", "LMOD1", "PGM5", "OGN", "ACTA2", "PLN"
)

# The 16 pathway-context genes used in the candidate-correlation network.
CONTEXT16 <- c(
  "STING1", "CGAS", "IRF3", "TBK1", "TP53", "BRCA1", "ATM", "PARP1",
  "MKI67", "CDK2", "CCND1", "CDKN2A", "VEGFA", "KDR", "PECAM1", "CD34"
)

PRIORITISED4 <- c("DES", "CNN1", "OGN", "LGALS7B")
TARGET_GENES <- unique(c(PANEL25, CONTEXT16))

# ------------------------------ HELPERS --------------------------------------
message0 <- function(...) cat(..., "\n", sep = "")

resolve_project_root <- function() {
  if (nzchar(PROJECT_ROOT)) {
    candidate <- PROJECT_ROOT
  } else {
    candidate <- tryCatch({
      if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
        p <- rstudioapi::getActiveProject()
        if (!is.null(p) && length(p) == 1 && nzchar(p)) p else getwd()
      } else {
        getwd()
      }
    }, error = function(e) getwd())
  }

  candidate <- normalizePath(candidate, winslash = "/", mustWork = TRUE)
  # RStudio APIs may return either the project directory or the .Rproj file.
  if (file.exists(candidate) && grepl("\\.Rproj$", candidate, ignore.case = TRUE)) {
    candidate <- dirname(candidate)
  }

  # If a project file path was not returned but the working directory is the
  # active project directory, use the current directory as a safe fallback.
  if (!file.exists(file.path(candidate, "data", "TCGA_CESC_raw.rds")) &&
      file.exists(file.path(getwd(), "data", "TCGA_CESC_raw.rds"))) {
    candidate <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  }

  if (!file.exists(file.path(candidate, "data", "TCGA_CESC_raw.rds"))) {
    stop(
      "Could not find data/TCGA_CESC_raw.rds under: ", candidate,
      "\nOpen the Cervical_Cancer_Project .Rproj in RStudio, or set PROJECT_ROOT at the top of this script."
    )
  }
  candidate
}

safe_scalar <- function(x) {
  if (is.factor(x)) return(as.character(x))
  if (inherits(x, "Date")) return(as.character(x))
  if (is.list(x) && !is.data.frame(x)) {
    return(vapply(x, function(z) {
      if (is.null(z) || length(z) == 0) return(NA_character_)
      zz <- unlist(z, recursive = TRUE, use.names = FALSE)
      if (length(zz) == 0) return(NA_character_)
      paste(as.character(zz), collapse = ";")
    }, character(1)))
  }
  if (is.atomic(x)) return(x)
  as.character(x)
}

safe_write_csv <- function(x, path) {
  x <- as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
  for (nm in names(x)) x[[nm]] <- safe_scalar(x[[nm]])
  utils::write.csv(x, path, row.names = FALSE, na = "")
  invisible(path)
}

as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

normalise_figo <- function(x) {
  # Strip one or more leading labels, then extract the longest Roman numeral
  # first. This prevents Stage I from incorrectly matching Stage II/III/IV.
  s <- toupper(trimws(as.character(x)))
  s <- sub("^(?:(?:STAGE|FIGO)\\s*)+", "", s, perl = TRUE)
  roman <- rep(NA_character_, length(s))
  ok <- !is.na(s) & grepl("^(IV|III|II|I)", s, perl = TRUE)
  roman[ok] <- sub("^(IV|III|II|I).*$", "\\1", s[ok], perl = TRUE)
  out <- rep(NA_character_, length(s))
  out[!is.na(roman) & roman == "I"] <- "Stage I"
  out[!is.na(roman) & roman == "II"] <- "Stage II"
  out[!is.na(roman) & roman == "III"] <- "Stage III"
  out[!is.na(roman) & roman == "IV"] <- "Stage IV"
  out
}

# Partial Spearman correlation: rank both variables, regress both rank vectors
# on the supplied covariates, then correlate residuals. P-value uses the
# partial-correlation t approximation with df = n - rank(X) - 1.
partial_spearman <- function(x, y, covariates) {
  d <- data.frame(x = as_num(x), y = as_num(y), covariates, check.names = FALSE)
  keep <- stats::complete.cases(d)
  d <- d[keep, , drop = FALSE]
  n <- nrow(d)
  if (n < 8) return(c(n = n, rho = NA_real_, p = NA_real_))

  covariates <- d[, setdiff(names(d), c("x", "y")), drop = FALSE]
  if (ncol(covariates) == 0) {
    z <- suppressWarnings(stats::cor.test(d$x, d$y, method = "spearman", exact = FALSE))
    return(c(n = n, rho = unname(z$estimate), p = z$p.value))
  }

  # Ensure categorical variables remain factors and numeric variables numeric.
  for (nm in names(covariates)) {
    if (is.character(covariates[[nm]])) covariates[[nm]] <- factor(covariates[[nm]])
  }
  mm <- tryCatch(stats::model.matrix(~ ., data = covariates), error = function(e) NULL)
  if (is.null(mm) || qr(mm)$rank >= n - 2) return(c(n = n, rho = NA_real_, p = NA_real_))

  rx <- rank(d$x, ties.method = "average")
  ry <- rank(d$y, ties.method = "average")
  rx_res <- stats::lm.fit(mm, rx)$residuals
  ry_res <- stats::lm.fit(mm, ry)$residuals
  rho <- suppressWarnings(stats::cor(rx_res, ry_res, method = "pearson"))
  df <- n - qr(mm)$rank - 1
  if (!is.finite(rho) || df <= 0 || abs(rho) >= 1) {
    return(c(n = n, rho = rho, p = NA_real_))
  }
  tval <- rho * sqrt(df / (1 - rho^2))
  pval <- 2 * stats::pt(-abs(tval), df = df)
  c(n = n, rho = rho, p = pval)
}

spearman_result <- function(x, y) {
  x <- as_num(x); y <- as_num(y)
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5) return(c(n = sum(ok), rho = NA_real_, p = NA_real_))
  z <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(n = sum(ok), rho = unname(z$estimate), p = z$p.value)
}

# ------------------------------ SETUP ----------------------------------------
root <- resolve_project_root()
raw_path <- file.path(root, "data", "TCGA_CESC_raw.rds")
if (!file.exists(raw_path)) stop("Missing input: ", raw_path)

stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
out_dir <- file.path(dirname(root), paste0("TCGA_CESC_Scientific_Reanalysis_", stamp))
if (dir.exists(out_dir)) stop("Output directory already exists; refusing to overwrite: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "01_cohort"), showWarnings = FALSE)
dir.create(file.path(out_dir, "02_expression"), showWarnings = FALSE)
dir.create(file.path(out_dir, "03_stage_analysis"), showWarnings = FALSE)
dir.create(file.path(out_dir, "04_tme_purity"), showWarnings = FALSE)
dir.create(file.path(out_dir, "05_provenance"), showWarnings = FALSE)

message0("Project root: ", root)
message0("Output directory: ", out_dir)
message0("Reading original TCGA-CESC RangedSummarizedExperiment...")

required_packages <- c("SummarizedExperiment", "DESeq2", "S4Vectors")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Required R packages are missing: ", paste(missing_packages, collapse = ", "),
       ". Install them manually, then rerun this script.")
}

se <- readRDS(raw_path)
assays_available <- SummarizedExperiment::assayNames(se)
assay_name <- if (PREFERRED_ASSAY %in% assays_available) {
  PREFERRED_ASSAY
} else {
  hit <- grep("unstranded", assays_available, value = TRUE, ignore.case = TRUE)
  if (length(hit) == 1) hit else stop("Could not identify a unique unstranded count assay. Available: ", paste(assays_available, collapse = ", "))
}

counts_all <- SummarizedExperiment::assay(se, assay_name)
cd_all <- as.data.frame(SummarizedExperiment::colData(se), check.names = FALSE)
sample_ids <- colnames(counts_all)
if (is.null(sample_ids) || is.null(rownames(cd_all))) {
  stop("Sample identifiers are missing from assay column names or colData row names; refusing to guess alignment.")
}
if (!all(sample_ids %in% rownames(cd_all))) {
  stop("Assay and colData sample identifiers do not match exactly. Inspect colnames(counts) and rownames(colData) before proceeding.")
}
cd_all <- cd_all[match(sample_ids, rownames(cd_all)), , drop = FALSE]

# Export a safe, focused set of clinical columns. This avoids the previous
# incomplete CSV problem caused by writing the full list-column-rich DataFrame.
clinical_fields <- c(
  "barcode", "patient", "sample", "shortLetterCode", "definition", "sample_type",
  "specimen_type", "figo_stage", "ajcc_pathologic_stage", "primary_diagnosis",
  "tumor_grade", "age_at_index", "age_at_diagnosis", "vital_status", "days_to_death",
  "days_to_last_follow_up", "days_to_last_followup", "cause_of_death",
  "paper_SAMP.Purity_Absolute", "paper_SAMP.Ploidy_Absolute",
  "paper_CLIN.age_at_initial_pathologic_diagnosis", "paper_CLIN.vital_status",
  "paper_CLIN.days_to_last_followup", "paper_CLIN.days_to_last_known_alive",
  "paper_CLIN.days_to_death", "paper_CLIN.HPV_status", "paper_CLIN.HPV_Hcall",
  "paper_CLIN.HPV_Hclade", "paper_CLIN.HPV_clade_4", "paper_CLIN.clinStage"
)
fields_found <- intersect(clinical_fields, names(cd_all))
meta <- data.frame(Sample_ID = sample_ids, stringsAsFactors = FALSE)
for (nm in fields_found) meta[[nm]] <- safe_scalar(cd_all[[nm]])

if (!"sample_type" %in% names(meta)) stop("colData has no sample_type field; cannot define primary-tumour cohort safely.")
meta$sample_type <- as.character(meta$sample_type)
meta$definition <- if ("definition" %in% names(meta)) as.character(meta$definition) else NA_character_
meta$primary_diagnosis <- if ("primary_diagnosis" %in% names(meta)) as.character(meta$primary_diagnosis) else NA_character_
meta$figo_stage <- if ("figo_stage" %in% names(meta)) as.character(meta$figo_stage) else NA_character_
meta$stage_clean <- normalise_figo(meta$figo_stage)
meta$stage_numeric <- match(meta$stage_clean, c("Stage I", "Stage II", "Stage III", "Stage IV"))
meta$histology_group <- NA_character_
meta$histology_group[grepl("adenocarcinoma", meta$primary_diagnosis, ignore.case = TRUE) &
                       !grepl("squamous", meta$primary_diagnosis, ignore.case = TRUE)] <- "Adenocarcinoma"
meta$histology_group[grepl("squamous", meta$primary_diagnosis, ignore.case = TRUE)] <- "Squamous/adenosquamous"
meta$histology_group <- factor(meta$histology_group,
                               levels = c("Squamous/adenosquamous", "Adenocarcinoma"))

# Keep primary-tumour definition anchored to sample_type. Also export a check
# against the definition field rather than silently substituting one for another.
meta$is_primary_tumor <- !is.na(meta$sample_type) & meta$sample_type == "Primary Tumor"
if ("definition" %in% names(meta)) {
  meta$definition_primary_flag <- !is.na(meta$definition) & meta$definition == "Primary solid Tumor"
  n_discordant <- sum(meta$is_primary_tumor != meta$definition_primary_flag, na.rm = TRUE)
} else {
  meta$definition_primary_flag <- NA
  n_discordant <- NA_integer_
}

meta$age_for_models <- if ("age_at_index" %in% names(meta)) as_num(meta$age_at_index) else NA_real_
if (all(is.na(meta$age_for_models)) && "age_at_diagnosis" %in% names(meta)) {
  meta$age_for_models <- as_num(meta$age_at_diagnosis)
}
meta$vital_status <- if ("vital_status" %in% names(meta)) as.character(meta$vital_status) else NA_character_
meta$days_to_death_num <- if ("days_to_death" %in% names(meta)) as_num(meta$days_to_death) else NA_real_
meta$days_to_followup_num <- if ("days_to_last_follow_up" %in% names(meta)) as_num(meta$days_to_last_follow_up) else NA_real_
if (all(is.na(meta$days_to_followup_num)) && "days_to_last_followup" %in% names(meta)) {
  meta$days_to_followup_num <- as_num(meta$days_to_last_followup)
}
meta$OS_event <- ifelse(tolower(meta$vital_status) == "dead", 1L,
                        ifelse(tolower(meta$vital_status) == "alive", 0L, NA_integer_))
meta$OS_time_days <- ifelse(meta$OS_event == 1L, meta$days_to_death_num,
                            ifelse(meta$OS_event == 0L, meta$days_to_followup_num, NA_real_))
meta$OS_valid <- !is.na(meta$OS_event) & is.finite(meta$OS_time_days) & meta$OS_time_days > 0
meta$absolute_purity <- if ("paper_SAMP.Purity_Absolute" %in% names(meta)) {
  as_num(meta$paper_SAMP.Purity_Absolute)
} else {
  rep(NA_real_, nrow(meta))
}

primary_meta <- meta[meta$is_primary_tumor, , drop = FALSE]
stage_meta <- primary_meta[!is.na(primary_meta$stage_numeric), , drop = FALSE]
os_meta <- primary_meta[primary_meta$OS_valid, , drop = FALSE]
stage_os_meta <- stage_meta[!is.na(stage_meta$OS_valid) & stage_meta$OS_valid, , drop = FALSE]

# Mandatory mapping audit: export every original FIGO string and its mapped group.
figo_map_audit <- as.data.frame(
  table(Original_FIGO = as.character(stage_meta$figo_stage),
        Mapped_FIGO = as.character(stage_meta$stage_clean)),
  stringsAsFactors = FALSE
)
figo_map_audit <- figo_map_audit[figo_map_audit$Freq > 0, , drop = FALSE]
names(figo_map_audit)[names(figo_map_audit) == "Freq"] <- "N"
safe_write_csv(figo_map_audit, file.path(out_dir, "01_cohort", "FIGO_Raw_to_Mapped_Audit.csv"))

stage_level_counts <- table(factor(stage_meta$stage_clean,
  levels = c("Stage I", "Stage II", "Stage III", "Stage IV")))
if (length(stage_level_counts) != 4L || any(stage_level_counts == 0L)) {
  stop(
    "FIGO mapping validation failed: all four FIGO groups must be represented before analysis. Counts: ",
    paste(names(stage_level_counts), as.integer(stage_level_counts), collapse = "; "),
    ". Inspect 01_cohort/FIGO_Raw_to_Mapped_Audit.csv. No stage statistics should be interpreted."
  )
}

cohort_flow <- data.frame(
  Cohort = c("All TCGA-CESC records in raw object", "Primary tumours by sample_type",
             "Primary tumours with mapped FIGO I-IV stage",
             "Primary tumours with valid positive OS follow-up",
             "Primary tumours with both mapped FIGO stage and valid OS follow-up"),
  N = c(nrow(meta), nrow(primary_meta), nrow(stage_meta), nrow(os_meta), nrow(stage_os_meta)),
  Definition = c("All columns in original GDC object", "sample_type == Primary Tumor",
                 "Primary Tumor with FIGO mapped to I-IV", "Primary Tumor with event status and OS time > 0",
                 "Intersection of stage-mapped and OS-valid primary tumours"),
  stringsAsFactors = FALSE
)
safe_write_csv(cohort_flow, file.path(out_dir, "01_cohort", "TCGA_Cohort_Flow.csv"))
safe_write_csv(meta, file.path(out_dir, "01_cohort", "TCGA_All_309_Clinical_Selected.csv"))
safe_write_csv(primary_meta, file.path(out_dir, "01_cohort", "TCGA_Primary_Tumour_Cohort.csv"))
safe_write_csv(stage_meta, file.path(out_dir, "01_cohort", "TCGA_Stage_Mapped_Cohort.csv"))
safe_write_csv(os_meta, file.path(out_dir, "01_cohort", "TCGA_OS_Valid_Cohort.csv"))
safe_write_csv(stage_os_meta, file.path(out_dir, "01_cohort", "TCGA_Stage_OS_Overlap_Cohort.csv"))

stage_counts <- as.data.frame(table(factor(stage_meta$stage_clean,
                                            levels = c("Stage I", "Stage II", "Stage III", "Stage IV"))),
                               stringsAsFactors = FALSE)
names(stage_counts) <- c("FIGO_Group", "N")
safe_write_csv(stage_counts, file.path(out_dir, "01_cohort", "TCGA_Stage_Distribution_Eligible_Primary_Tumours.csv"))

message0("Cohort flow: ")
print(cohort_flow, row.names = FALSE)
message0("Definition/sample_type discordant records: ", n_discordant)

# ------------------------------ GENE ANNOTATION ------------------------------
rd <- as.data.frame(SummarizedExperiment::rowData(se), check.names = FALSE)
if (!"gene_name" %in% names(rd)) stop("rowData has no gene_name column; cannot map candidate genes safely.")
if ("gene_id" %in% names(rd)) {
  rd_gene_id <- as.character(rd$gene_id)
} else {
  rd_gene_id <- rownames(rd)
}
rd_gene_symbol <- as.character(rd$gene_name)
rd_clean_id <- sub("\\.[0-9]+$", "", rd_gene_id)

# ------------------------------ TCGA-ONLY VST --------------------------------
message0("Preparing a new TCGA-primary-only VST (blind=TRUE). This is a new reanalysis, not an exact reproduction of the historical combined TCGA/GTEx object.")
primary_ids <- primary_meta$Sample_ID
counts_primary <- counts_all[, primary_ids, drop = FALSE]
counts_primary <- round(as.matrix(counts_primary))
storage.mode(counts_primary) <- "integer"

if (ncol(counts_primary) != nrow(primary_meta)) {
  stop("Primary sample count and metadata rows do not align.")
}
coldata_dds <- data.frame(row.names = colnames(counts_primary))
dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = counts_primary,
  colData = coldata_dds,
  design = ~ 1
)
keep_genes <- rowSums(DESeq2::counts(dds) >= 10, na.rm = TRUE) >= 3
dds <- dds[keep_genes, ]
if (nrow(dds) < 1000) stop("Unexpectedly few genes remain after low-count filtering; inspect count assay.")
vsd <- DESeq2::vst(dds, blind = TRUE)
vst_mat <- SummarizedExperiment::assay(vsd)

vst_clean_ids <- sub("\\.[0-9]+$", "", rownames(vst_mat))
map_idx <- match(vst_clean_ids, rd_clean_id)
gene_symbols_vst <- rd_gene_symbol[map_idx]

# Export gene-to-feature mapping for all requested panel/context genes.
map_table <- data.frame(
  Feature_ID = rownames(vst_mat),
  Clean_Ensembl_ID = vst_clean_ids,
  Gene_Symbol = gene_symbols_vst,
  Requested_Gene = gene_symbols_vst %in% TARGET_GENES,
  stringsAsFactors = FALSE
)
safe_write_csv(map_table[map_table$Requested_Gene, , drop = FALSE],
               file.path(out_dir, "02_expression", "TCGA_Target_Gene_Feature_Mapping.csv"))

missing_genes <- setdiff(TARGET_GENES, unique(gene_symbols_vst))
duplicate_requested <- names(which(table(gene_symbols_vst[gene_symbols_vst %in% TARGET_GENES]) > 1))

sel_idx <- which(!is.na(gene_symbols_vst) & gene_symbols_vst %in% TARGET_GENES)
if (length(sel_idx) == 0) stop("No requested gene symbols matched the VST rowData mapping.")
sel_expr <- vst_mat[sel_idx, , drop = FALSE]
sel_symbols <- gene_symbols_vst[sel_idx]
sel_df <- data.frame(Feature_ID = rownames(sel_expr), Gene_Symbol = sel_symbols,
                     as.data.frame(sel_expr, check.names = FALSE),
                     check.names = FALSE, stringsAsFactors = FALSE)
safe_write_csv(sel_df, file.path(out_dir, "02_expression", "TCGA_Primary_304_VST_Panel25_Context16.csv"))

# Keep duplicate mappings visible. No duplicate symbols are averaged or collapsed.
if (length(duplicate_requested)) {
  dup_df <- map_table[map_table$Gene_Symbol %in% duplicate_requested, , drop = FALSE]
  safe_write_csv(dup_df, file.path(out_dir, "02_expression", "DUPLICATE_GENE_SYMBOL_MAPPINGS_REVIEW.csv"))
}

# ------------------------------ STAGE ANALYSIS -------------------------------
message0("Recomputing stage associations in all eligible primary tumours with mapped FIGO stage, independently of survival-data availability.")
stage_ids <- stage_meta$Sample_ID
stage_ids <- intersect(stage_ids, colnames(vst_mat))
stage_meta2 <- stage_meta[match(stage_ids, stage_meta$Sample_ID), , drop = FALSE]
if (length(stage_ids) != nrow(stage_meta)) {
  warning("Some stage-mapped clinical samples were not found in the VST matrix. See the cohort-flow and sample-alignment output.")
}

sample_alignment <- data.frame(
  Stage_Metadata_Sample = stage_meta$Sample_ID,
  Present_In_TCGA_VST = stage_meta$Sample_ID %in% colnames(vst_mat),
  stringsAsFactors = FALSE
)
safe_write_csv(sample_alignment, file.path(out_dir, "03_stage_analysis", "Stage_Cohort_Expression_Alignment.csv"))

get_gene_row <- function(gene) {
  ix <- which(gene_symbols_vst == gene)
  if (length(ix) == 1) return(ix)
  NA_integer_
}

unadjusted_results <- list()
adjusted_results <- list()
sensitivity_results <- list()

for (gene in PANEL25) {
  ix <- get_gene_row(gene)
  if (is.na(ix)) {
    unadjusted_results[[gene]] <- data.frame(Gene = gene, N = 0, Spearman_rho = NA_real_,
      P = NA_real_, Status = if (gene %in% duplicate_requested) "Duplicate gene-symbol mapping; not collapsed" else "Gene symbol not found")
    adjusted_results[[gene]] <- data.frame(Gene = gene, N = 0, Partial_Spearman_rho = NA_real_,
      P = NA_real_, Status = if (gene %in% duplicate_requested) "Duplicate gene-symbol mapping; not collapsed" else "Gene symbol not found")
    next
  }

  x <- as.numeric(vst_mat[ix, stage_ids])
  y <- as.numeric(stage_meta2$stage_numeric)
  u <- spearman_result(x, y)
  stage_means <- vapply(1:4, function(s) mean(x[y == s], na.rm = TRUE), numeric(1))
  stage_ns <- vapply(1:4, function(s) sum(y == s & is.finite(x)), integer(1))
  unadjusted_results[[gene]] <- data.frame(
    Gene = gene, N = unname(u["n"]), Spearman_rho = unname(u["rho"]), P = unname(u["p"]),
    Mean_Stage_I = stage_means[1], Mean_Stage_II = stage_means[2],
    Mean_Stage_III = stage_means[3], Mean_Stage_IV = stage_means[4],
    N_Stage_I = stage_ns[1], N_Stage_II = stage_ns[2], N_Stage_III = stage_ns[3], N_Stage_IV = stage_ns[4],
    Status = "Recomputed from original TCGA unstranded counts; primary-only VST blind=TRUE"
  )

  cov <- data.frame(Histology = droplevels(stage_meta2$histology_group))
  a <- partial_spearman(x, y, cov)
  adjusted_results[[gene]] <- data.frame(
    Gene = gene, N = unname(a["n"]), Partial_Spearman_rho = unname(a["rho"]), P = unname(a["p"]),
    Status = "Rank both expression and stage; residualise both on histology; correlate residuals"
  )

  # Legacy sensitivity matching the older approach: residualise raw expression
  # on histology, then correlate those residuals with ordered stage by Spearman.
  ok <- complete.cases(x, y, cov$Histology)
  if (sum(ok) >= 8 && nlevels(droplevels(cov$Histology[ok])) >= 2) {
    xr <- stats::residuals(stats::lm(x[ok] ~ cov$Histology[ok]))
    zz <- suppressWarnings(stats::cor.test(xr, y[ok], method = "spearman", exact = FALSE))
    sensitivity_results[[gene]] <- data.frame(Gene = gene, N = sum(ok),
      Legacy_Expression_Residual_Spearman_rho = unname(zz$estimate),
      Legacy_Expression_Residual_Spearman_P = zz$p.value,
      Status = "Sensitivity only; not the primary partial-Spearman estimator")
  } else {
    sensitivity_results[[gene]] <- data.frame(Gene = gene, N = sum(ok),
      Legacy_Expression_Residual_Spearman_rho = NA_real_,
      Legacy_Expression_Residual_Spearman_P = NA_real_,
      Status = "Insufficient complete histology cases")
  }
}

unadj_df <- do.call(rbind, unadjusted_results)
adj_df <- do.call(rbind, adjusted_results)
sens_df <- do.call(rbind, sensitivity_results)
unadj_df$BH_FDR_25 <- stats::p.adjust(unadj_df$P, method = "BH")
adj_df$BH_FDR_25 <- stats::p.adjust(adj_df$P, method = "BH")
combined_stage <- merge(unadj_df, adj_df, by = "Gene", all = TRUE, suffixes = c("_Unadjusted", "_HistologyAdjusted"))
stage_n_label <- paste0("n", length(stage_ids))
safe_write_csv(unadj_df, file.path(out_dir, "03_stage_analysis", paste0("Stage_25Gene_Unadjusted_", stage_n_label, ".csv")))
safe_write_csv(adj_df, file.path(out_dir, "03_stage_analysis", paste0("Stage_25Gene_Histology_Adjusted_PartialSpearman_", stage_n_label, ".csv")))
safe_write_csv(sens_df, file.path(out_dir, "03_stage_analysis", "Stage_25Gene_Legacy_Adjustment_Sensitivity.csv"))
safe_write_csv(combined_stage, file.path(out_dir, "03_stage_analysis", "Stage_25Gene_Combined_Results.csv"))

# Copy the older 238-sample reconstruction for direct comparison if present.
old_s5 <- file.path(root, "results", "phase2_reconstruction", "S5_Combined_Results.csv")
if (file.exists(old_s5)) {
  file.copy(old_s5, file.path(out_dir, "03_stage_analysis", "PREVIOUS_S5_238_SAMPLE_RESULTS_FOR_COMPARISON.csv"), overwrite = FALSE)
}

# ------------------------------ TME / PURITY -------------------------------
message0("Recalculating ESTIMATE and ABSOLUTE correlations where input columns are available.")
tme_path <- file.path(root, "results", "for_claude", "patient_level_export.csv")
tme_out <- list()

# Create lookup for the new TCGA-only VST values.
expr_lookup <- list()
for (gene in PRIORITISED4) {
  ix <- get_gene_row(gene)
  if (!is.na(ix)) {
    expr_lookup[[gene]] <- data.frame(Sample_ID = colnames(vst_mat),
      New_TCGA_VST = as.numeric(vst_mat[ix, ]), stringsAsFactors = FALSE)
  }
}

if (file.exists(tme_path)) {
  pt <- utils::read.csv(tme_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (all(c("Sample_ID", "StromalScore", "ImmuneScore") %in% names(pt))) {
    pt <- pt[pt$Group == "Tumor" | is.na(pt$Group), , drop = FALSE]
    purity_meta <- meta[, c("Sample_ID", "histology_group", "absolute_purity"), drop = FALSE]
    tme_dat <- merge(pt, purity_meta, by = "Sample_ID", all.x = TRUE, sort = FALSE)

    for (gene in PRIORITISED4) {
      old_col <- paste0("vst_", gene)
      if (!old_col %in% names(tme_dat)) next
      new_lookup <- expr_lookup[[gene]]
      if (is.null(new_lookup)) next
      d <- merge(tme_dat, new_lookup, by = "Sample_ID", all.x = TRUE, sort = FALSE)

      for (expr_source in c("Saved_patient_level_VST", "New_TCGA_only_VST_blind_TRUE")) {
        expr_vec <- if (expr_source == "Saved_patient_level_VST") as_num(d[[old_col]]) else as_num(d$New_TCGA_VST)

        for (metric in c("StromalScore", "ImmuneScore")) {
          rr <- spearman_result(expr_vec, d[[metric]])
          tme_out[[length(tme_out) + 1]] <- data.frame(
            Gene = gene, Expression_Source = expr_source, Metric = metric,
            N = unname(rr["n"]), Rho = unname(rr["rho"]), P = unname(rr["p"]),
            Adjustment = "Unadjusted", Status = "ESTIMATE scores from saved patient_level_export.csv"
          )
        }

        # Stromal score adjusted for histology + ABSOLUTE purity.
        cov_stroma <- data.frame(Histology = d$histology_group, ABSOLUTE_Purity = d$absolute_purity)
        aa <- partial_spearman(expr_vec, d$StromalScore, cov_stroma)
        tme_out[[length(tme_out) + 1]] <- data.frame(
          Gene = gene, Expression_Source = expr_source, Metric = "StromalScore",
          N = unname(aa["n"]), Rho = unname(aa["rho"]), P = unname(aa["p"]),
          Adjustment = "Partial Spearman adjusted for histology + ABSOLUTE purity",
          Status = "Rank both variables; residualise both on histology and purity"
        )

        # ABSOLUTE purity association adjusted for histology.
        pp <- spearman_result(expr_vec, d$absolute_purity)
        tme_out[[length(tme_out) + 1]] <- data.frame(
          Gene = gene, Expression_Source = expr_source, Metric = "ABSOLUTE_Purity",
          N = unname(pp["n"]), Rho = unname(pp["rho"]), P = unname(pp["p"]),
          Adjustment = "Unadjusted", Status = "Purity sourced from paper_SAMP.Purity_Absolute in TCGA colData"
        )
        ap <- partial_spearman(expr_vec, d$absolute_purity, data.frame(Histology = d$histology_group))
        tme_out[[length(tme_out) + 1]] <- data.frame(
          Gene = gene, Expression_Source = expr_source, Metric = "ABSOLUTE_Purity",
          N = unname(ap["n"]), Rho = unname(ap["rho"]), P = unname(ap["p"]),
          Adjustment = "Partial Spearman adjusted for histology",
          Status = "Rank both variables; residualise both on histology"
        )
      }
    }
  } else {
    writeLines("patient_level_export.csv exists but lacks Sample_ID, StromalScore or ImmuneScore; ESTIMATE recalculation skipped.",
               file.path(out_dir, "04_tme_purity", "TME_EXPORT_STATUS.txt"))
  }
} else {
  writeLines(paste0("Could not find saved ESTIMATE score export: ", tme_path,
                    "\nESTIMATE correlations were not recalculated."),
             file.path(out_dir, "04_tme_purity", "TME_EXPORT_STATUS.txt"))
}

if (length(tme_out)) {
  tme_df <- do.call(rbind, tme_out)
  tme_df$BH_FDR_within_gene_metric_source_adjustment <- ave(
    tme_df$P,
    interaction(tme_df$Expression_Source, tme_df$Metric, tme_df$Adjustment, drop = TRUE),
    FUN = function(z) stats::p.adjust(z, method = "BH")
  )
  safe_write_csv(tme_df, file.path(out_dir, "04_tme_purity", "TME_ABSOLUTE_Purity_Correlations.csv"))
}

# Export explicit purity denominator and missingness summary.
purity_summary <- data.frame(
  Quantity = c("Primary tumours", "Primary tumours with non-missing ABSOLUTE purity",
               "Stage-mapped primary tumours", "Stage-mapped primary tumours with non-missing ABSOLUTE purity",
               "OS-valid primary tumours", "Stage+OS overlap"),
  N = c(nrow(primary_meta), sum(is.finite(primary_meta$absolute_purity)),
        nrow(stage_meta), sum(is.finite(stage_meta$absolute_purity)),
        nrow(os_meta), nrow(stage_os_meta)),
  stringsAsFactors = FALSE
)
safe_write_csv(purity_summary, file.path(out_dir, "04_tme_purity", "ABSOLUTE_Purity_Availability.csv"))

# ------------------------------ PROVENANCE -----------------------------------
source_scripts <- c(
  "scripts/03_GTEX_MERGE_.R",
  "scripts/04_Differential_Expression.R",
  "scripts/05_FIGO_Stage_Analysis_.R",
  "scripts/Phase2_Reconstruction_S5.R"
)
prov_lines <- c(
  "TCGA-CESC SCIENTIFIC REANALYSIS PROVENANCE",
  "===========================================",
  paste0("Run time: ", Sys.time()),
  paste0("Project root: ", root),
  paste0("Raw input: ", raw_path),
  paste0("Raw RDS class: ", paste(class(se), collapse = "; ")),
  paste0("Assay used: ", assay_name),
  paste0("Raw assay dimensions: ", paste(dim(counts_all), collapse = " x ")),
  paste0("Primary-tumour samples used for new VST: ", length(primary_ids)),
  "New VST: DESeq2::vst on TCGA primary tumours only; design=~1; blind=TRUE.",
  "Low-count filter: retain rows with count >=10 in at least 3 primary-tumour samples.",
  "This is a new TCGA-only reanalysis, not an exact reproduction of the historical combined TCGA/GTEx analysis.",
  "Historical scripts inspected:",
  source_scripts,
  "Historical pipeline found in source scripts:",
  "- scripts/03_GTEX_MERGE_.R combines TCGA counts with GTEx cervix counts and applies ComBat_seq.",
  "- TCGA Group is assigned as Tumor only when definition == 'Primary solid Tumor'; other TCGA samples are assigned Normal.",
  "- scripts/04_Differential_Expression.R builds DESeqDataSet with design=~Group from ComBat-seq-adjusted counts and runs DESeq.",
  "- scripts/05_FIGO_Stage_Analysis_.R calls vst(dds, blind=FALSE), then selects TCGA Tumor samples with mapped FIGO stage.",
  "- scripts/04_Differential_Expression.R defines the four prioritised candidates (DES, CNN1, OGN, LGALS7B); the historical scripts/05_FIGO_Stage_Analysis_.R therefore tests that four-gene set, not the full 25-gene panel.",
  "- The saved Phase2 S5 output tests the 25-gene panel in a different 238-sample cohort that intersects stage availability with positive OS follow-up.",
  "- This script adds a new 25-gene stage analysis in all eligible FIGO-mapped primary tumours, independent of OS availability.",
  "Current reanalysis separates stage eligibility from survival eligibility.",
  paste0("DESeq2 version: ", as.character(utils::packageVersion("DESeq2"))),
  paste0("SummarizedExperiment version: ", as.character(utils::packageVersion("SummarizedExperiment"))),
  paste0("Missing requested genes: ", if (length(missing_genes)) paste(missing_genes, collapse = ", ") else "none"),
  paste0("Duplicate requested gene symbols: ", if (length(duplicate_requested)) paste(duplicate_requested, collapse = ", ") else "none"),
  paste0("Output directory: ", out_dir)
)
writeLines(prov_lines, file.path(out_dir, "05_provenance", "VST_and_Cohort_Provenance.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "05_provenance", "R_sessionInfo.txt"))
writeLines(capture.output(str(SummarizedExperiment::rowData(se)[1:5, ])),
           file.path(out_dir, "05_provenance", "RowData_Structure_Example.txt"))

readme <- c(
  "TCGA-CESC SCIENTIFIC REANALYSIS OUTPUT",
  "======================================",
  "This folder contains a new TCGA-only VST reanalysis and a stage cohort reconstruction.",
  "No original project files were modified.",
  "Key outputs:",
  "01_cohort/TCGA_Cohort_Flow.csv: primary, stage-mapped, OS-valid and stage+OS denominators.",
  "01_cohort/TCGA_Stage_Mapped_Cohort.csv: all primary tumours with mapped FIGO stage.",
  "01_cohort/FIGO_Raw_to_Mapped_Audit.csv: original FIGO strings cross-tabulated against mapped groups.",
  "The script stops if any of FIGO stages I-IV is absent after mapping; inspect the mapping audit before analysis.",
  "02_expression/TCGA_Primary_304_VST_Panel25_Context16.csv: selected gene expression only.",
  "03_stage_analysis/Stage_25Gene_Combined_Results.csv: new 25-gene stage analysis on all eligible stage samples.",
  paste0("Actual stage-analysis sample count: ", length(stage_ids)),
  "04_tme_purity/TME_ABSOLUTE_Purity_Correlations.csv: saved and new VST correlation comparisons.",
  "05_provenance/VST_and_Cohort_Provenance.txt: exact transformation and cohort details.",
  "The old 238-sample S5 table is copied only for comparison; it is not used to define the new stage cohort.",
  "Check missing/duplicate gene mappings and sample-alignment reports before interpreting results.",
  "This output requires scientific review before manuscript use."
)
writeLines(readme, file.path(out_dir, "00_README.txt"))

message0("Completed. No original project files were changed.")
message0("Output folder: ", out_dir)
message0("Please inspect 00_README.txt and the cohort/stage/expression outputs before sharing.")
message0("The original RData file was not loaded; the fresh VST was generated from the raw TCGA unstranded counts.")
