# Check all reported families from the portable analysis, using published precision.
tab <- function(sh)read.csv(file.path("tables",paste0(sh,".csv")),check.names=FALSE)
res <- function(sh)read.csv(file.path("reproduced",paste0(sh,".csv")),check.names=FALSE)
same <- function(a,b,atol=1e-10,rtol=1e-9)stopifnot(length(a)==length(b),all(is.finite(a)),all(is.finite(b)),all(abs(a-b)<=atol+rtol*abs(b)))
prob <- function(a,b)same(log(a),log(b))
s<-tab("S5a");r<-res("stage")
for(adj in c(FALSE,TRUE)){
 k<-r[r$adjusted==adj,];k<-k[match(s$Gene,k$Gene),]
 same(k$rho,if(adj)s$Partial_Spearman_rho else s$Spearman_rho)
 prob(k$P,if(adj)s$P_HistologyAdjusted else s$P_Unadjusted)
 prob(k$q,if(adj)s$BH_FDR_25_HistologyAdjusted else s$BH_FDR_25_Unadjusted)
}
s<-tab("S9");r<-res("tme")
for(i in seq_len(nrow(s))){
 adj<-if(s$Adjustment[i]=="Unadjusted")0 else if(grepl("purity-adjusted",s$Adjustment[i]))2 else 1
 k<-subset(r,Gene==s$Gene[i]&metric==ifelse(s$Metric[i]=="ABSOLUTE_Purity","absolute_purity",s$Metric[i])&adjustment==adj)
 same(k$rho,s$Rho[i]);prob(k$P,s$P[i]);prob(k$q,s$BH_FDR_within_metric_adjustment[i]);same(k$N,s$N[i])
}
s<-tab("S6a"); r<-res("survival")
for(i in seq_len(nrow(s))){
 k<-subset(r,cohort=="TCGA_OS"&Gene==s$Gene[i]&adjusted==(s$Analysis[i]=="Multivariable"))
 same(round(k$HR,3),s$HR[i]);same(round(k$low,2),s$CI_Lower[i]);same(round(k$high,2),s$CI_Upper[i]);prob(k$P,s$Wald_P[i]);prob(k$q_TCGA,s$BH_q_25[i]);same(c(k$N,k$Events),c(s$N[i],s$Events[i]))
}
s<-tab("S6b");k<-subset(r,cohort=="TCGA_OS"&adjusted);prob(k$PH_P[match(s$Gene,k$Gene)],s$Schoenfeld_Residual_Test_P)
s<-tab("S8");for(i in seq_len(nrow(s))){
 k<-subset(r,cohort==ifelse(s$Endpoint[i]=="DFS","GSE44001","CGCI")&Gene==s$Gene[i]&adjusted==(s$Model[i]!="Unadjusted"))
 same(c(k$HR,k$low,k$high),c(s$HR[i],s$CI_Lower[i],s$CI_Upper[i]),atol=3e-5);prob(k$P,s$P[i]);same(c(k$N,k$Events),c(s$N[i],s$Events[i]))
}
c1<-res("concordance");c2<-tab("S6c");c1<-c1[match(c2$Gene,c1$Gene),];for(nm in setdiff(names(c1),"Gene"))same(c1[[nm]],c2[[nm]])
s<-tab("S7");k<-res("S7");same(k$chisq,s$LogRank_ChiSq);same(k$search_p,s$MaxStatistic_Permutation_P)
g<-res("hallmark");h<-tab("S10");g<-g[match(paste(h$Candidate,h$pathway),paste(g$Candidate,g$pathway)),];for(nm in c("NES","ES","size","nMoreExtreme","pval","padj"))same(g[[nm]],h[[nm]])
stopifnot(identical(g$leadingEdge,h$leadingEdge))
n1<-res("S11");n2<-tab("S11");stopifnot(identical(n1[,1:3],n2[,1:3]));for(j in 4:ncol(n1))same(n1[[j]],n2[[j]])
p<-res("shared_probe");s<-tab("S13b");for(j in 2:ncol(p))same(p[[j]],s[[j]])
cat("PASS: stage, TME, survival, PH, concordance, cutpoint searches, external cohorts, enrichment, network and shared-probe outputs.\n")
