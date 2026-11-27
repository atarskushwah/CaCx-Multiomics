library(TCGAbiolinks)
library(maftools)

print("1. Querying TCGA-CESC Somatic Mutation Data (SNPs)...")
query_mut <- GDCquery(
  project = "TCGA-CESC", 
  data.category = "Simple Nucleotide Variation", 
  access = "open", 
  data.type = "Masked Somatic Mutation", 
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)

print("2. Downloading Mutation Files...")
GDCdownload(query_mut)

print("3. Preparing MAF (Mutation Annotation Format) Object...")
maf_prep <- GDCprepare(query_mut)
cesc_maf <- read.maf(maf = maf_prep)

print("4. Analyzing Candidate Gene Mutations...")
candidates <- c("DES", "CNN1", "OGN", "LGALS7B")

# Extract mutation summary for our specific genes
mut_summary <- getGeneSummary(cesc_maf)
my_mutations <- mut_summary[mut_summary$Hugo_Symbol %in% candidates, ]

print("--- CANDIDATE GENE MUTATION FREQUENCIES ---")
print(my_mutations)

print("5. Generating Oncoplot for Candidates...")
# Plot the mutational landscape if mutations exist
if(nrow(my_mutations) > 0) {
  oncoplot(
    maf = cesc_maf, 
    genes = candidates, 
    titleText = "TCGA-CESC: Somatic Mutations in Candidate Genes"
  )
} else {
  print("No somatic mutations found in the candidate genes across this cohort.")
}