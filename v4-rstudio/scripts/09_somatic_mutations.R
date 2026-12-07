# Recount TCGA-CESC candidate-gene MAF calls (Supplementary Table S12).
local({
  bundle <- file.path("inputs", "bulk")
  cache <- file.path("inputs","mutations")
  manifest <- read.delim(file.path(bundle,"provenance","GDC-mutations-manifest.tsv"))
  paths <- file.path(cache, manifest$id, manifest$filename)
  stopifnot(nrow(manifest)==289L, !anyDuplicated(paths), all(file.exists(paths)),
            all(file.size(paths)==manifest$size), all(tools::md5sum(paths)==manifest$md5))
  cat("Manifest verified:", length(paths), "MAF files\n")
  genes <- c("DES","CNN1","OGN","LGALS7B")
  classes <- c("Frame_Shift_Del","Frame_Shift_Ins","In_Frame_Del","In_Frame_Ins",
               "Missense_Mutation","Nonsense_Mutation","Nonstop_Mutation","Splice_Site",
               "Translation_Start_Site")
  fields <- c("Hugo_Symbol","Tumor_Sample_Barcode","Variant_Classification","Chromosome",
              "Start_Position","Reference_Allele","Tumor_Seq_Allele2")
  read_calls <- function(path) {
    con <- gzfile(path,"rt")
    on.exit(close(con))
    lines <- readLines(con, warn=FALSE)
    lines <- lines[nzchar(lines) & !startsWith(lines,"#")]
    header <- strsplit(lines[1],"\t",fixed=TRUE)[[1]]
    stopifnot(all(fields %in% header))
    types <- ifelse(header %in% fields,"character","NULL")
    all_calls <- read.delim(text=paste(lines,collapse="\n"),colClasses=types,quote="",
                            na.strings=character(),comment.char="",check.names=FALSE)
    hits <- all_calls$Hugo_Symbol %in% genes & all_calls$Variant_Classification %in% classes
    list(samples=unique(all_calls$Tumor_Sample_Barcode), events=all_calls[hits,fields])
  }
  parsed <- lapply(paths,read_calls)
  samples <- unique(unlist(lapply(parsed,"[[","samples"),use.names=FALSE))
  events <- unique(do.call(rbind,lapply(parsed,"[[","events")))
  events <- events[do.call(order,c(as.list(events),list(method="radix"))),]
  recount <- do.call(rbind,lapply(genes,function(g) {
    z <- events[events$Hugo_Symbol==g,]
    data.frame(Gene=g, MAF_files=length(paths), Observed_tumour_barcodes=length(samples),
               Mutated_tumour_barcodes=length(unique(z$Tumor_Sample_Barcode)),
               Distinct_nonsynonymous_events=nrow(z), Variant_classes=paste(z$Variant_Classification,collapse=" | "))
  }))
  ref <- read.csv(file.path(bundle,"provenance","mutation-recount.csv"),na.strings=character())
  stopifnot(identical(ref$Gene,genes), all(recount==ref))
  s12 <- read.csv(file.path(bundle,"tables","S12.csv"))
  freq <- table(factor(events$Hugo_Symbol,levels=genes),factor(events$Variant_Classification,levels=classes))
  stopifnot(identical(s12$Hugo_Symbol,genes), all(freq==as.matrix(s12[classes])),
            all(recount$Distinct_nonsynonymous_events==s12$total),
            all(recount$Mutated_tumour_barcodes==s12$MutatedSamples),
            all(recount$Mutated_tumour_barcodes==s12$AlteredSamples))
  out <- "results/09_somatic_mutations"
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write.csv(recount,file.path(out,"mutation_recount.csv"),row.names=FALSE)
  write.csv(events,file.path(out,"candidate_events.csv"),row.names=FALSE)
  print(recount[c("Gene","Observed_tumour_barcodes","Mutated_tumour_barcodes","Distinct_nonsynonymous_events")],row.names=FALSE)
  cat("All four genes match the archived recount and Table S12.\n")
})
