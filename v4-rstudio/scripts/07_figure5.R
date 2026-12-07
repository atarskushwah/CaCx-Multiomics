# Figure 5: specimen-weighted expression and within-specimen contrasts.
# Rerun from the project root after scripts 01, 03 and 06.
local({
  library(grid)
  qc <- read.csv("results/01_single_cell_qc/qc_comparison.csv")
  d <- read.csv("results/03_specimen_expression/summary_min20.csv")
  effects <- read.csv("results/06_paired_sensitivity/paired_specimen_effects.csv")
  effects <- subset(effects, MinCells == 20 & Method %in% c("cell_score","cluster_k25"))
  genes <- c("DES","CNN1","OGN","KRT5","KRT6A","PKP1","S100A8","S100A9","LGALS7","LGALS7B")
  populations <- c("Contractile","Fibroblast","Epithelial","Endothelial","Myeloid",
                   "Neutrophil","T_NK","B_plasma","Mast","Unassigned")
  samples <- paste0("T",1:4)
  stopifnot(all(qc$Match),setequal(qc$Sample,samples),!anyNA(d),
            !anyDuplicated(d[c("CellType","Gene")]), nrow(d)==100,
            setequal(d$Gene,genes),setequal(d$CellType,populations),
            !anyNA(effects),!anyDuplicated(effects[c("Method","Sample","Gene")]))
  ink <- "#172D37"
  label <- function(x,y,s,size=9,bold=FALSE,just="left",col=ink,rot=0) {
    grid.text(s,x,y,just=just,rot=rot,gp=gpar(fontfamily="Helvetica",fontsize=size,
              fontface=if (bold) "bold" else "plain",col=col))
  }
  tile <- function(x,y,w,h,fill) {
    grid.rect(x,y,w,h,gp=gpar(fill=fill,col="white",lwd=.65))
  }
  legend_scale <- function(x,y,text,pal,high) {
    label(x,y,text,8)
    left <- x+.15
    for (i in seq_along(pal)) tile(left+(i-.5)*.10/length(pal),y,.10/length(pal)+.0004,.012,pal[i])
    label(left-.006,y,"0",8,just="right")
    label(left+.105,y,high,8)
  }
  abundance <- colorRampPalette(c("#F4F7FA","#AECDE3","#487F9E","#113B5A"))(80)
  detection <- colorRampPalette(c("#FAF7EF","#EFD8A4","#CF8D53","#773E2C"))(80)
  heatmap <- function(x,values,upper,pal,show_rows) {
    dx <- .0345
    dy <- .027
    for (i in seq_along(populations)) {
      y <- .795-(i-1)*dy
      if (show_rows) label(x-.022,y,chartr("_","/",populations[i]),9,just="right")
      for (j in seq_along(genes)) {
        v <- values[match(paste(populations[i],genes[j]),paste(d$CellType,d$Gene))]
        tile(x+(j-1)*dx,y,dx,dy,pal[1+floor(79*v/upper)])
      }
    }
    for (j in seq_along(genes)) label(x+(j-1)*dx,.82,genes[j],8,just="left",rot=62)
  }
  draw <- function() {
    grid.newpage()
    label(.02,.963,"a",16,TRUE)
    label(.052,.962,"Mean expression",13,TRUE)
    label(.515,.963,"b",16,TRUE)
    label(.548,.962,"Detection frequency",13,TRUE)
    upper <- ceiling(max(log1p(d$MeanCP10K)))
    legend_scale(.052,.919,"log(1 + mean CP10K)",abundance,upper)
    legend_scale(.548,.919,"Cells expressing gene",detection,"100%")
    heatmap(.163,log1p(d$MeanCP10K),upper,abundance,TRUE)
    heatmap(.595,d$PercentExpressing,100,detection,FALSE)
    label(.052,.514,sprintf("Equal weight per eligible specimen. At least 20 cells per population. QC retained %s of %s barcodes.",
      format(sum(qc$QCPass),big.mark=","),format(sum(qc$InputCells),big.mark=",")),8.8)
    label(.02,.449,"c",16,TRUE)
    label(.052,.448,"Within-specimen expression differences",13,TRUE)
    label(.052,.41,"Target minus reference, in mean counts per 10,000 (CP10K)",9)
    xs <- c(.40,.473,.546,.619,.708,.781,.854,.927)
    label(mean(xs[1:4]),.355,"Individual-cell labels",10,TRUE,"centre")
    label(mean(xs[5:8]),.355,"Cluster labels (k = 25)",10,TRUE,"centre")
    for (j in 1:8) label(xs[j],.32,samples[(j-1)%%4+1],9,just="centre")
    label(.052,.32,"Gene",9,TRUE)
    label(.14,.32,"Target vs reference",9,TRUE)
    focal <- c("DES","CNN1","OGN","LGALS7","LGALS7B")
    methods <- rep(c("cell_score","cluster_k25"),each=4)
    for (i in seq_along(focal)) {
      y <- .278-(i-1)*.044
      sub <- effects[effects$Gene==focal[i],]
      label(.052,y,focal[i],10,TRUE)
      label(.14,y,paste(unique(sub$Target),"vs",unique(sub$Reference)),8)
      for (j in 1:8) {
        v <- sub$Difference[sub$Method==methods[j] & sub$Sample==samples[(j-1)%%4+1]]
        tile(xs[j],y,.072,.043,if(length(v)) "#EBF2F3" else "#F3F3F3")
        label(xs[j],y,if(length(v)) sprintf("%.3f",v) else "-",9,just="centre",
              col=if(length(v)) ink else "#707B7F")
      }
    }
    label(.052,.049,"Positive values indicate higher expression in the target population. A dash marks a pair below the 20-cell minimum.",8.8)
  }
  out <- "results/07_figure5_revised"
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  export <- function(ext) {
    path <- file.path(out,paste0("Figure_5.",ext))
    switch(ext,pdf=pdf(path, width=10,height=7.6,useDingbats=FALSE),
           png=png(path,width=10,height=7.6,units="in",res=300),
           tiff=tiff(path,width=10,height=7.6,units="in",res=600,type="cairo",compression="lzw"))
    on.exit(dev.off())
    draw()
  }
  for (ext in c("pdf","png","tiff")) export(ext)
  files <- file.path(out,paste0("Figure_5.",c("pdf","png","tiff")))
  stopifnot(all(file.size(files)>0))
  print(data.frame(File=files,MiB=round(file.size(files)/1024^2,2)),row.names=FALSE)
})
