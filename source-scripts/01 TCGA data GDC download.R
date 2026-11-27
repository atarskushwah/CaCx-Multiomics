library(TCGAbiolinks)
library(SummarizedExperiment)

# 1. Query the GDC Database for Cervical Cancer raw RNA-seq counts
query_tcga <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

# 2. Download the files to your MacBook 
GDCdownload(query_tcga, files.per.chunk = 50)

# 3. Prepare the data into a usable object
tcga_data <- GDCprepare(query_tcga)

# 4. Save the file to your computer so we don't have to download it again
saveRDS(tcga_data, file = "TCGA_CESC_raw.rds")