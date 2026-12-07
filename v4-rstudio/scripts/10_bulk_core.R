# Refit the archived bulk core models and run their published numerical checks.
run_bulk_core <- function() {
  project <- getwd()
  bundle <- normalizePath(file.path("inputs",
    "bulk"), mustWork=TRUE)
  work <- tempfile("bulk_core_")
  dir.create(work)
  for (dir in c("analysis-data","tables")) {
    stopifnot(file.copy(file.path(bundle,dir), work, recursive=TRUE))
  }
  setwd(work)
  on.exit(setwd(project), add=TRUE)
  source(file.path(bundle,"scripts/core.R"), local=TRUE)

  # Comparisons from the accompanying scripts/check.R (core outputs only).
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
  p<-res("shared_probe");s<-tab("S13b");for(j in 2:ncol(p))same(p[[j]],s[[j]])

  stage_results <- res("stage")
  stopifnot(nrow(stage_results)==50, nrow(res("tme"))==28, nrow(res("survival"))==62)
  output <- file.path(project,"results","10_bulk_core")
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  stopifnot(all(file.copy(list.files("reproduced",full.names=TRUE), output, overwrite=TRUE)))
  capture.output(sessionInfo(), file=file.path(output,"sessionInfo.txt"))
  cat("Stage associations at 5% FDR: unadjusted", sum(stage_results$q[!stage_results$adjusted]<0.05),
      "of 25; histology-adjusted", sum(stage_results$q[stage_results$adjusted]<0.05), "of 25\n")
  cat("Minimum histology-adjusted q:", round(min(stage_results$q[stage_results$adjusted]),3), "\n")
  cat("Verified 28 microenvironment comparisons, 50 TCGA survival fits, 25 proportional-hazards checks,",
      "12 external survival fits and 2 shared-probe contrasts.\n")
}
run_bulk_core()
