"""Recount the four candidates from cached open TCGA-CESC masked mutation MAF files."""
import csv,gzip,sys
from pathlib import Path
def main(folder,output):
 genes=['DES','CNN1','OGN','LGALS7B']
 classes={'Frame_Shift_Del','Frame_Shift_Ins','Splice_Site','Translation_Start_Site','Nonsense_Mutation','Nonstop_Mutation','In_Frame_Del','In_Frame_Ins','Missense_Mutation'}
 calls=set();samples=set();files=sorted(Path(folder).rglob('*.maf.gz'))
 for path in files:
  with gzip.open(path,'rt') as f:
   header=next(v for v in f if not v.startswith('#')).rstrip('\r\n').split('\t')
   ix=[header.index(key) for key in ['Hugo_Symbol','Tumor_Sample_Barcode','Variant_Classification','Chromosome','Start_Position','Reference_Allele','Tumor_Seq_Allele2']]
   for line in f:
    row=line.rstrip('\n').split('\t');sym,barcode,kind,chrom,pos,ref,alt=(row[i] for i in ix)
    samples.add(barcode)
    if sym in genes and kind in classes:calls.add((sym,barcode,kind,chrom,pos,ref,alt))
 with Path(output).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['Gene','MAF_files','Observed_tumour_barcodes','Mutated_tumour_barcodes','Distinct_nonsynonymous_events','Variant_classes'])
  for g in genes:
   ca=[c for c in calls if c[0]==g];w.writerow([g,len(files),len(samples),len({c[1] for c in ca}),len(ca),' | '.join(c[2] for c in sorted(ca))])
if __name__=='__main__':main(*sys.argv[1:])
