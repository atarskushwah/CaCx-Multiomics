# Run from the repository root with the survival package installed.
library(survival)
dir.create("reproduced",showWarnings=FALSE)
read_input <- function(name) read.csv(file.path("analysis-data",paste0(name,".csv")),check.names=FALSE,na.strings=c("","NA"))
save_table <- function(df,name) write.csv(df,file.path("reproduced",paste0(name,".csv")),row.names=FALSE)
genes <- c("DES","CNN1","OGN","LGALS7B")
partial <- function(x,y,covariates) {
 d <- na.omit(data.frame(x,y,covariates))
 design <- if(ncol(d)==2) matrix(1,nrow(d),1) else model.matrix(reformulate(names(d)[-(1:2)]),d)
 qrX <- qr(design); rho <- cor(qr.resid(qrX,rank(d$x)),qr.resid(qrX,rank(d$y)))
 df <- nrow(d)-qrX$rank-1
 data.frame(N=nrow(d),rho=rho,P=2*pt(-abs(rho)*sqrt(df/(1-rho^2)),df))
}
stage <- read_input("stage")
out <- do.call(rbind,lapply(names(stage)[-(1:2)],function(g) do.call(rbind,lapply(c(FALSE,TRUE),function(adj){
 cov <- stage[,if(adj)"hist" else character(),drop=FALSE]
 data.frame(Gene=g,adjusted=adj,partial(stage$stage,stage[[g]],cov))
}))))
out$q <- ave(out$P,out$adjusted,FUN=function(p)p.adjust(p,"BH"))
save_table(out,"stage")
h <- read_input("tme")
out <- list()
for(m in c("StromalScore","ImmuneScore","absolute_purity")) for(adj in c(0L,1L,if(m=="StromalScore")2L)) for(g in genes){
 cov <- h[,c(if(adj>0)"histology_group",if(adj==2)"absolute_purity"),drop=FALSE]
 out[[length(out)+1L]]<-data.frame(Gene=g,metric=m,adjustment=adj,partial(h[[g]],h[[m]],cov))
}
out <- do.call(rbind,out)
out$q <- ave(out$P,out$metric,out$adjustment,FUN=function(p)p.adjust(p,"BH"))
save_table(out,"tme")
survfitrow <- function(d,terms) {
 fit <- coxph(reformulate(terms,"Surv(time,event)"),data=d,ties="efron")
 sm <- summary(fit); ci <- sm$conf.int[1,]
 data.frame(N=fit$n,Events=fit$nevent,HR=ci[1],low=ci[3],high=ci[4],P=sm$coefficients[1,5],PH_P=cox.zph(fit)$table[1,3],row.names=NULL)
}
out <- list()
for(co in c("TCGA_OS","GSE44001","CGCI")){
 d <- read_input(co)
 cohort_genes <- if(co=="TCGA_OS") setdiff(names(d),c("time","event","stage","age")) else genes
 for(g in cohort_genes) {
   d$expression <- if(co=="CGCI") as.numeric(scale(d[[g]])) else d[[g]]
   for(adj in if(co=="CGCI")FALSE else c(FALSE,TRUE)){
    terms <- c("expression",if(adj)c("stage",if(co=="TCGA_OS")"age" else "diam"))
    out[[length(out)+1L]]<-data.frame(cohort=co,Gene=g,adjusted=adj,survfitrow(d,terms))
   }
 }
}
out <- do.call(rbind,out);sel <- out$cohort=="TCGA_OS";out$q_TCGA <- NA_real_
out$q_TCGA[sel] <- ave(out$P[sel],out$adjusted[sel],FUN=function(p)p.adjust(p,"BH"))
save_table(out,"survival")
pts <- read_input("GSE63514");grades<-c("Normal","CIN1","CIN2","CIN3","Cancer")
out <- do.call(rbind,lapply(c("All specimens","Laser capture"),function(label){
 d<-if(label=="Laser capture")subset(pts,Preparation==label) else pts
 a<-subset(d,Grade=="Cancer")$Signal;b<-subset(d,Grade=="Normal")$Signal
 z<-cor.test(match(d$Grade,grades),d$Signal,method="spearman",exact=FALSE)
 data.frame(Specimens=label,N=nrow(d),Normal=length(b),Cancer=length(a),Difference=mean(a)-mean(b),Welch_P=t.test(a,b)$p.value,Rho=unname(z$estimate),Trend_P=z$p.value)
}))
save_table(out,"shared_probe")
a<-read.csv("tables/S3.csv");a$q_recomputed<-p.adjust(a$Nominal_P,"BH")
stopifnot(max(abs(a$q_recomputed-a$BH_q_FDR_25))<1e-8)
save_table(a,"archived_stage_BH")
