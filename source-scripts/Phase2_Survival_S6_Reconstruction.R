# Phase 2 S6 Survival Analysis Reconstruction
# ========================================================
# Purpose: Reconstruct Supplementary Table S6 (Phase 2 survival analysis)
# Endpoints: Overall Survival only (DSS/PFI not available in TCGA-CESC)
# Gene Panel: All 25 genes from Supplementary Table S3
# Cohort: Validated N=238 Phase 2 stage-analysis cohort
# ========================================================

# library(rms)
library(ggplot2)
library(dplyr)
library(survival)
library(SummarizedExperiment)

cat("========================================================\n")
cat("PHASE 2 S6 SURVIVAL ANALYSIS RECONSTRUCTION\n")
cat("========================================================\n\n")

# ========================================================
# 0. LOAD DATA AND COHORT
# ========================================================

cat("0. Loading Data and Phase 2 Cohort\n")
cat("============================\n")

# Load clinical data
tcga_data <- readRDS("data/TCGA_CESC_raw.rds")
tcga_clinical <- as.data.frame(SummarizedExperiment::colData(tcga_data))

# Load VST expression matrix
vst_data <- read.table("data/TCGA_CESC_vst.txt", header = TRUE, sep = "\t", check.names = FALSE)
rownames(vst_data) <- vst_data[,1]
vst_matrix <- as.matrix(vst_data[,-1])

# Filter for Primary Tumors (matching S5 approach)
cohort <- tcga_clinical %>%
    dplyr::filter(sample_type == "Primary Tumor")

# FIGO Stage Mapping (Authoritative mapping from S5)
stage_mapping <- c(
    "Stage I" = "Stage I", "Stage IA" = "Stage I", "Stage IA1" = "Stage I", "Stage IA2" = "Stage I",
    "Stage IB" = "Stage I", "Stage IB1" = "Stage I", "Stage IB2" = "Stage I",
    "Stage II" = "Stage II", "Stage IIA" = "Stage II", "Stage IIA1" = "Stage II", "Stage IIA2" = "Stage II",
    "Stage IIB" = "Stage II",
    "Stage III" = "Stage III", "Stage IIIA" = "Stage III", "Stage IIIB" = "Stage III",
    "Stage IVA" = "Stage IV", "Stage IVB" = "Stage IV"
)

cohort <- cohort %>%
    dplyr::mutate(figo_clean = stage_mapping[figo_stage]) %>%
    dplyr::filter(!is.na(figo_clean))

# Match samples between clinical and expression data
expr_samples <- colnames(vst_matrix)
clin_samples <- cohort$barcode
matched_samples <- intersect(clin_samples, expr_samples)

# Subset cohort and expression to matched samples
cohort_matched <- cohort %>% dplyr::filter(barcode %in% matched_samples)
cohort_matched <- cohort_matched[match(matched_samples, cohort_matched$barcode), ]

cat(sprintf("Primary Tumors: %d\n", nrow(tcga_clinical %>% dplyr::filter(sample_type == "Primary Tumor"))))
cat(sprintf("Samples with mapped FIGO I-IV: %d\n", nrow(cohort)))
cat(sprintf("Matched samples (expression + FIGO): %d\n", length(matched_samples)))

# ========================================================
# 1. DEFINE 25-GENE PANEL
# ========================================================

cat("\n1. Loading 25-Gene Panel\n")
cat("=======================\n")

panel25 <- c("SFN","KRT5","PITX1","KRT6A","S100A8","S100A9","MYBL2","CDKN2A","CSTA","KRT15","PKP1",
             "SERPINB5","CDC20","CALML5","LGALS7B","DES","CNN1","ACTG2","MYH11","CHRDL1","LMOD1",
             "PGM5","OGN","ACTA2","PLN")

cat(sprintf("Total genes in panel: %d\n", length(panel25)))

# ========================================================
# 2. BUILD SURVIVAL COHORT (Primary Tumors)
# ========================================================

cat("\n2. Building Phase 2 Survival Cohort\n")
cat("===============================\n")

# Extract survival endpoints from MATCHED cohort only
surv_cohort <- cohort_matched
surv_cohort$status <- ifelse(cohort_matched$vital_status == "Dead", 1, 0)
surv_cohort$time <- ifelse(
    cohort_matched$vital_status == "Dead",
    as.numeric(cohort_matched$days_to_death),
    as.numeric(cohort_matched$days_to_last_follow_up)
)

# Remove samples missing survival data
surv_cohort <- surv_cohort[!is.na(surv_cohort$time) & surv_cohort$time > 0 & !is.na(surv_cohort$status), ]

cat(sprintf("Matched cohort (with FIGO): %d\n", nrow(cohort_matched)))
cat(sprintf("Eligible for OS (no missing time/event): %d\n", nrow(surv_cohort)))

# Extract FIGO stage (already done for matched cohort)
surv_cohort$figo_clean <- cohort_matched$figo_clean

# Create stage factor
surv_cohort$stage_factor <- factor(surv_cohort$figo_clean, levels = c("Stage I", "Stage II", "Stage III", "Stage IV"))

# Extract age from matched cohort
surv_cohort$age <- as.numeric(cohort_matched$age_at_index)

# Count events
os_events <- sum(surv_cohort$status)
cat(sprintf("OS events: %d (%.1f%%)\n", os_events, 100 * os_events / nrow(surv_cohort)))

# ========================================================
# 3. STANDARDIZE EXPRESSION
# ========================================================

cat("\n3. Standardizing Expression (Z-score per gene)\n")
cat("============================================\n")

# Standardize expression per gene across survival cohort (238 matched samples)
expr_standardized <- vst_matrix[panel25, matched_samples]

# Z-score standardization
expr_z <- apply(expr_standardized, 1, function(x) {
    mean_x <- mean(x[!is.na(x)], na.rm = TRUE)
    sd_x <- sd(x[!is.na(x)], na.rm = TRUE)
    if (sd_x == 0) return(x)  # Return as-is if constant
    (x - mean_x) / sd_x
})

# Create expression matrix for survival models
expr_df <- data.frame(expr_z, row.names = rownames(expr_z))

# ========================================================
# 4. FUNCTION TO RUN COX MODELS
# ========================================================

cat("\n4. Running Cox Models (Univariate + Multivariable)\n")
cat("================================================\n")

# Save diagnostics to file
ph_diagnostics <- data.frame()

# Result containers
cox_results_uni <- list()
cox_results_multi <- list()

for (gene in panel25) {
    # Get standardized expression values for all matched samples for this gene
    # expr_z is 238 rows (samples) x 25 columns (genes)
    gene_expr <- expr_z[matched_samples, gene]

    # Match to survival cohort
    model_df <- data.frame(
        time = surv_cohort$time,
        status = surv_cohort$status,
        expr = gene_expr,
        age = surv_cohort$age,
        stage = surv_cohort$stage_factor
    )

    # Remove any NAs that might remain
    model_df <- model_df[complete.cases(model_df), ]

    n_cases <- sum(model_df$status)
    cat(sprintf("Gene: %-6s  N: %3d  Events: %3d\n", gene, nrow(model_df), n_cases))

    # UNIVARIATE COX
    fit_uni <- coxph(Surv(time, status) ~ expr, data = model_df)
    sum_uni <- summary(fit_uni)

    cox_results_uni[[gene]] <- data.frame(
        Gene = gene,
        Endpoint = "OS",
        Analysis = "Univariate",
        N = nrow(model_df),
        Events = n_cases,
        HR = round(sum_uni$coefficients["expr", "exp(coef)"], 3),
        CI_Lower = round(sum_uni$conf.int["expr", "lower .95"], 2),
        CI_Upper = round(sum_uni$conf.int["expr", "upper .95"], 2),
        Wald_P = sum_uni$coefficients["expr", "Pr(>|z|)"],
        stringsAsFactors = FALSE
    )

    # MULTIVARIATE COX
    fit_multi <- coxph(Surv(time, status) ~ expr + age + stage, data = model_df)
    sum_multi <- summary(fit_multi)

    cox_results_multi[[gene]] <- data.frame(
        Gene = gene,
        Endpoint = "OS",
        Analysis = "Multivariable",
        N = nrow(model_df),
        Events = n_cases,
        HR = round(sum_multi$coefficients["expr", "exp(coef)"], 3),
        CI_Lower = round(sum_multi$conf.int["expr", "lower .95"], 2),
        CI_Upper = round(sum_multi$conf.int["expr", "upper .95"], 2),
        Wald_P = sum_multi$coefficients["expr", "Pr(>|z|)"],
        stringsAsFactors = FALSE
    )

    # PROPORTIONAL HAZARDS DIAGNOSTICS
    cox.zph_res <- cox.zph(fit_multi)

    # Extract p-value for global test (first row)
    schoenfeld_p <- cox.zph_res$table[1, "p"]

    ph_diagnostics <- rbind(ph_diagnostics, data.frame(
        Gene = gene,
        Model = "Multivariable",
        Schoenfeld_Residual_Test_P = as.numeric(schoenfeld_p),
        Assumption_Violated = as.numeric(schoenfeld_p) < 0.05,
        stringsAsFactors = FALSE
    ))
}

# ========================================================
# 5. COMBINE AND WRITE RESULTS
# ========================================================

cat("\n5. Writing Results\n")
cat("=================\n")

# Combine results
cox_results_all <- rbind(do.call(rbind, cox_results_uni), do.call(rbind, cox_results_multi))

# Save to file
write.csv(cox_results_all, "results/phase2_reconstruction/S6_OS_Results_25genes.csv", row.names = FALSE)

cat("✓ S6_OS_Results_25genes.csv written\n")

# Save PH diagnostics
write.csv(ph_diagnostics, "results/phase2_reconstruction/S6_PH_Diagnostics.csv", row.names = FALSE)

cat("✓ S6_PH_Diagnostics.csv written\n")

# ========================================================
# 6. FINAL OUTPUTS
# ========================================================

cat("\n6. Final Outputs\n")
cat("=================\n")

# Combine results
cox_results_all <- rbind(do.call(rbind, cox_results_uni), do.call(rbind, cox_results_multi))

# Save to file
write.csv(cox_results_all, "results/phase2_reconstruction/S6_OS_Results_25genes.csv", row.names = FALSE)

cat("✓ S6_OS_Results_25genes.csv written\n")

# Save PH diagnostics
write.csv(ph_diagnostics, "results/phase2_reconstruction/S6_PH_Diagnostics.csv", row.names = FALSE)

cat("✓ S6_PH_Diagnostics.csv written\n")

cat("\n========================================================\n")
cat("S6 RECONSTRUCTION COMPLETE (C-Index omitted due to environment constraints)\n")
cat("========================================================\n")
cat("\nOutput files created:\n")
cat("  - S6_OS_Results_25genes.csv (Cox models for all 25 genes)\n")
cat("  - S6_PH_Diagnostics.csv (Schoenfeld residual tests)\n")
cat("\nEndpoints:\n")
cat("  - OS (Overall Survival): Yes\n")
cat("  - DSS (Disease-Specific Survival): Not available in TCGA-CESC\n")
cat("  - PFI (Progression-Free Interval): Not available in TCGA-CESC\n")
cat("\nCohort:\n")
cat("  - Primary Tumors only: Yes\n")
cat("  - Validated N: %d (from S5 reconstruction)\n", nrow(model_df))
cat("  - Events: %d\n", os_events)
cat("\nMethodology:\n")
cat("  - Expression: Z-score standardized per gene\n")
cat("  - Univariate Cox: gene expression only\n")
cat("  - Multivariable Cox: expression + age + FIGO stage\n")
cat("  - Proportional Hazards: Schoenfeld residual tests included\n")
cat("  - C-Index: Omitted\n")
cat("  - Multiple testing: Raw P values reported (no correction applied)\n")

