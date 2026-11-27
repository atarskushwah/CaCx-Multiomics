# Reproduce the exploratory, within-cohort cutpoint scan.
# Evaluate all thresholds jointly. Subjects at tied event times share a risk set.
grid_function <- function(d,cuts) {
  ord <- order(d$time,decreasing=TRUE)
  t <- d$time[ord]; e <- d$event[ord]
  ends <- cumsum(rle(t)$lengths)
  nevent <- as.numeric(rowsum(e, cumsum(!duplicated(t)),reorder=FALSE))
  keep <- nevent>0 & ends>1
  at <- ends[keep]; deaths <- nevent[keep]
  members <- outer(d$expr,cuts,"<=")*1L
  function(idx) {
    low <- members[idx[ord],,drop=FALSE]
    frac <- matrixStats::colCumsums(low)[at,,drop=FALSE]/at
    # The last subject alone, when at risk at an event, contributes zero.
    obs <- colSums(low*e)
    if(ends[1]==1 && nevent[1]>0)obs <- obs-low[1,]
    expected <- colSums(frac*deaths)
    variance <- colSums(frac*(1-frac)*(deaths*(at-deaths)/(at-1)))
    (obs-expected)^2/variance
  }
}
set.seed(20261011)
out <- list()
for(cohort in c("TCGA","GSE44001")) for(gene in c("DES","CNN1","OGN","LGALS7B")){
 d <- read.csv(file.path("analysis-data",paste0("scan_",cohort,"_",gene,".csv")))
 cuts <- quantile(d$expr,probs=seq(.10,.90,.01),type=7,names=FALSE)
 calc <- grid_function(d,cuts)
 obs <- calc(seq_len(nrow(d)))
 null <- replicate(999,{
    idx <- sample.int(nrow(d),nrow(d)); inverse <- order(idx)
    max(calc(inverse),na.rm=TRUE)
 })
 out[[length(out)+1L]]<-data.frame(cohort,gene,percentile=10:90,cutpoint=cuts,n=nrow(d),events=sum(d$event),chisq=obs,nominal_p=pchisq(obs,1,lower.tail=FALSE),search_p=vapply(obs,function(x)(1+sum(null>=x))/1000,numeric(1)))
}
dir.create("reproduced",showWarnings=FALSE)
write.csv(do.call(rbind,out),"reproduced/S7.csv",row.names=FALSE)
