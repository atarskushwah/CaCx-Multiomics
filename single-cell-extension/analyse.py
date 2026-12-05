"""Exploratory marker-based analysis of complete E-MTAB-12305 10x matrices.
No published cell annotations are assumed; samples are not called donors.
"""
import argparse, pathlib, gzip
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import sparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=argparse.ArgumentParser()
p.add_argument("data",type=pathlib.Path)
p.add_argument("out",type=pathlib.Path)
p.add_argument("--samples",nargs="+",default=["T1","T2","T3","T4"])
a=p.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
genes="DES CNN1 OGN LGALS7B LGALS7 KRT5 KRT6A PKP1 S100A8 S100A9".split()
markers={"Epithelial":"EPCAM KRT8 KRT18 KRT19 KRT14","Fibroblast":"COL1A1 COL1A2 DCN LUM PDGFRA","Contractile":"ACTA2 TAGLN MYH11 RGS5 CSPG4","Endothelial":"PECAM1 VWF KDR CLDN5","Myeloid":"LST1 TYROBP CD68 FCER1G","Neutrophil":"FCGR3B CSF3R CXCR2 FPR1","T_NK":"CD3D CD3E NKG7 TRAC","B_plasma":"MS4A1 CD79A MZB1 JCHAIN","Mast":"TPSAB1 TPSB2 KIT"}
rows=[]; qc=[]; cell_tables=[]; availability=[]
for sample in a.samples:
    paths=[a.data/(sample+x) for x in ["features.tsv.gz","barcodes.tsv.gz","matrix.mtx.gz"]]
    if not all(x.exists() for x in paths): raise FileNotFoundError(paths)
    f=pd.read_csv(paths[0],sep="\t",header=None); b=pd.read_csv(paths[1],header=None)[0]
    with gzip.open(paths[2],"rb") as handle: x=mmread(handle).tocsc()
    assert x.shape==(len(f),len(b))
    names=f[1].astype(str).to_numpy(); index={g:np.flatnonzero(names==g) for g in set(genes+sum([v.split() for v in markers.values()],[]))}
    for g in genes: availability.append((sample,g,len(index[g])))
    total=np.asarray(x.sum(0)).ravel(); nf=np.diff(x.indptr); mt=np.asarray(x[np.char.startswith(names.astype(str),"MT-"),:].sum(0)).ravel()
    keep=(total>=200)&(nf>=200)&(mt/np.maximum(total,1)<=.1)
    qc.append((sample,len(b),int(keep.sum())))
    x=x[:,keep]; total=total[keep]; b=b[keep]
    def get(g):
        i=index[g]
        if len(i)!=1:return np.full(x.shape[1],np.nan)
        return x[i[0],:].toarray().ravel()*10000/total
    scores=np.stack([np.nanmean(np.stack([np.log1p(get(g)) for g in v.split()]),axis=0) for v in markers.values()])
    order=np.argsort(scores,axis=0); best=order[-1]; second=order[-2]; ix=np.arange(len(best))
    label=np.array(list(markers),dtype=object)[best]
    label[(scores[best,ix]<.25)|(scores[best,ix]-scores[second,ix]<.15)]="Unassigned"
    cell_tables.append(pd.DataFrame({"sample":sample,"barcode":b.to_numpy(),"marker_label":label}))
    for g in genes:
        y=get(g)
        for c in sorted(set(label)):
            z=y[label==c]; valid=np.isfinite(z)
            rows.append((sample,c,g,len(z),float(np.mean(z[valid])) if valid.any() else np.nan,float(100*np.mean(z[valid]>0)) if valid.any() else np.nan))
d=pd.DataFrame(rows,columns=["Sample","CellType","Gene","CellCount","MeanCP10K","PercentExpressing"]); d.to_csv(a.out/"sample_expression.csv",index=False)
pd.DataFrame(qc,columns=["Sample","InputCells","QCPass"]).to_csv(a.out/"qc.csv",index=False)
pd.DataFrame(availability,columns=["Sample","Gene","FeatureMatches"]).to_csv(a.out/"gene_availability.csv",index=False)
pd.concat(cell_tables).to_csv(a.out/"marker_labels.csv.gz",index=False)
for n in [10,20,30]:
    z=d[d.CellCount>=n].groupby(["CellType","Gene"]).agg(MeanCP10K=("MeanCP10K","mean"),PercentExpressing=("PercentExpressing","mean"),Samples=("MeanCP10K","count")).reset_index()
    z.to_csv(a.out/f"summary_min{n}.csv",index=False)
    if n==20:
        fig,ax=plt.subplots(figsize=(10,5)); types=sorted(z.CellType.unique()); xx=z.Gene.map({g:i for i,g in enumerate(genes)}); yy=z.CellType.map({c:i for i,c in enumerate(types)}); sc=ax.scatter(xx,yy,s=z.PercentExpressing*2,c=np.log1p(z.MeanCP10K),cmap="viridis"); ax.set_xticks(range(len(genes)),genes,rotation=45);ax.set_yticks(range(len(types)),types);fig.colorbar(sc,label="log1p(mean sample CP10K)");fig.tight_layout();fig.savefig(a.out/"exploratory_dotplot.pdf");plt.close(fig)
