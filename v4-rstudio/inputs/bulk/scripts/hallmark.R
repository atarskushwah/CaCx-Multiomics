# Run in the repository root. Requires the 2026.1 human Hallmark release.
dir.create("reproduced",showWarnings=FALSE)
set.seed(20261011)
# Advance the historical RNG stream past four 999-permutation scans in each cohort.
for(n in rep(c(291L,300L),each=4L))for(b in 1:999)invisible(sample.int(n,n))
msig <- msigdbr::msigdbr(species="Homo sapiens",collection="H")
stopifnot(all(msig$db_version=="2026.1.Hs"))
pathways <- split(as.character(msig$gene_symbol),as.character(msig$gs_name))
out<-list()
for (gene in c("DES","CNN1","OGN","LGALS7B")) {
 r<-read.csv(file.path("analysis-data",paste0("ranks_",gene,".csv")))
 z<-fgsea::fgsea(pathways=pathways,stats=setNames(r$rho,r$symbol),minSize=15,maxSize=500,nperm=2000)
 z$leadingEdge<-vapply(z$leadingEdge,paste,collapse=";",FUN.VALUE=character(1))
 z$Candidate<-gene;out[[gene]]<-z
}
write.csv(do.call(rbind,out),"reproduced/hallmark.csv",row.names=FALSE)
