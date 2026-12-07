# Run from the repository root: Rscript scripts/network.R
d <- read.csv("analysis-data/network.csv", check.names=FALSE)
pairs <- read.csv("analysis-data/network-pairs.csv")
models <- list(Raw=character(0),Histology_Adjusted="hist",Histology_Stromal_Adjusted=c("hist","stromal"),Histology_Stromal_Purity_Adjusted=c("hist","stromal","purity"))
out <- pairs
for (model in names(models)) {
  covars <- models[[model]]
  draws <- t(vapply(seq_len(nrow(pairs)),function(i){
    sub <- na.omit(d[,c(pairs$Candidate[i],pairs$Marker_Gene[i],covars),drop=FALSE])
    design <- if(length(covars)) model.matrix(reformulate(covars),sub) else matrix(1,nrow(sub),1)
    Q <- qr(design)
    rho <- cor(qr.resid(Q,rank(sub[[1]])),qr.resid(Q,rank(sub[[2]])))
    df <- nrow(sub)-Q$rank-1
    c(n=nrow(sub),rank=Q$rank,df=df,rho=rho,p=2*pt(-abs(rho)*sqrt(df/(1-rho^2)),df))
  }, numeric(5)))
  for (j in seq_len(5)) out[[paste0(model,c("_N","_Design_Rank","_df","_Rho","_P")[j])]] <- draws[,j]
  out[[paste0(model,"_BH_FDR")]] <- p.adjust(draws[,5],"BH")
}
dir.create("reproduced", showWarnings=FALSE)
write.csv(out,"reproduced/S11.csv",row.names=FALSE)
