# Rebuild the compact GEO inputs from public series matrices.
# The columns in the example GSE44001 probe map follow the project annotation.
dir.create("reproduced",showWarnings=FALSE)
x<-GEOquery::getGEO("GSE63514",GSEMatrix=TRUE)[[1]]
ph<-Biobase::pData(x)
signal<-Biobase::exprs(x)["206400_at",ph$geo_accession]
labels<-c("normal cervical epithelium","cervical intraepithelial neoplasm, low grade lesion","cervical intraepithelial neoplasm, moderate grade lesion","cervical intraepithelial neoplasm, high grade lesion","cervical squamous epithelial cancer")
grade<-match(ph[["tissue type:ch1"]],labels);stopifnot(!anyNA(grade),length(grade)==128)
write.csv(data.frame(Grade=c("Normal","CIN1","CIN2","CIN3","Cancer")[grade],Preparation=ifelse(ph[["dissection:ch1"]]=="whole section","Whole section","Laser capture"),Signal=unname(signal)),"reproduced/GSE63514_input.csv",row.names=FALSE)
x<-GEOquery::getGEO("GSE44001",GSEMatrix=TRUE)[[1]]
ph<-Biobase::pData(x);probe_map<-read.csv("provenance/GSE44001-probe-map.csv")
d<-data.frame(time=ph[["disease_free_survival_(dfs)_(months):ch1"]],event=ph[["status_of_dfs:ch1"]],stage=ifelse(grepl("^II",ph[["Stage:ch1"]]),"II","I"),diam=ph[["largest diameter:ch1"]])
for(g in unique(probe_map$analysis_target)){
 z<-Biobase::exprs(x)[probe_map$probe[probe_map$analysis_target==g],ph$geo_accession,drop=FALSE]
 d[[g]]<-as.numeric(scale(colMeans(z,na.rm=TRUE)))
}
write.csv(d,"reproduced/GSE44001_input.csv",row.names=FALSE)
