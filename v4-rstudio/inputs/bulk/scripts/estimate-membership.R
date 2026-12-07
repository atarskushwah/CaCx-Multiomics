# Check direct membership by HGNC symbol in the two signature sets used by ESTIMATE.
# Rscript scripts/estimate-membership.R ESTIMATE-signature-membership.csv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the path for the output CSV.")
version <- as.character(packageVersion("estimate"))
stopifnot(version == "1.0.13")
data("SI_geneset", package = "estimate")
markers <- c("DES", "CNN1", "OGN", "LGALS7B")
rows <- lapply(rownames(SI_geneset), function(signature) {
  # The first column is the source label. The remaining columns contain symbols.
  symbols <- as.character(unlist(SI_geneset[signature, -1], use.names = FALSE))
  stopifnot(length(unique(symbols)) == 141L)
  data.frame(Estimate_version = version, Signature = signature, Signature_genes = length(symbols),
             Candidate = markers, Direct_member = markers %in% symbols)
})
write.csv(do.call(rbind, rows), args[1], row.names = FALSE)
